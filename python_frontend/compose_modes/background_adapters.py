"""Immutable imported KEH backgrounds (G22), not an elliptic solver.

Native packet units G=c=M_unit=1; public lengths km, time ct in km.
Only cold n=1 rest-density polytrope; uniform or KEH j-law. Coordinates
s=rbar/(rbar+re), mu=cos(theta) on northern hemisphere. Metric is
quasi-isotropic, NOT Hartle's areal gauge. No outside-grid extrapolation.
"""
from pathlib import Path
from types import MappingProxyType
import hashlib,json,math
import numpy as np
from scipy.interpolate import RectBivariateSpline, PchipInterpolator
from scipy.optimize import brentq
from .operators import C_KM

SCHEMA="ns_cowling.axisymmetric_background.v1"
FIELDS=("rho_metric","gamma","alpha","omega","energy","pressure","enthalpy","v2","Omega_local")
UNIT="G=c=M_unit=1"
GAUGE="quasi_isotropic_stationary_axisymmetric"
class EquilibriumError(ValueError):pass
def need(ok,msg):
    if not ok:raise EquilibriumError(msg)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def readonly(a):
    a=np.ascontiguousarray(a,dtype=np.float64)
    return np.frombuffer(a.tobytes(),dtype=np.float64).reshape(a.shape)
def freeze(x):
    if isinstance(x,dict):return MappingProxyType({k:freeze(v) for k,v in x.items()})
    if isinstance(x,list):return tuple(freeze(v) for v in x)
    return x

class EquilibriumAdapter:
    @staticmethod
    def load(manifest,*,interpolation='all'):
        p=Path(manifest)
        m=json.loads(p.read_text())
        need(m.get("schema")==SCHEMA and m.get("units")==UNIT and m.get("gauge")==GAUGE,"INVALID_SCHEMA_OR_UNITS")
        rel=Path(m["packet"])
        need(rel.name==str(rel) and not rel.is_absolute(),"INVALID_PACKET_PATH")
        q=p.parent/rel
        need(sha(q)==m["packet_sha256"],"PACKET_HASH_MISMATCH")
        with np.load(q,allow_pickle=False) as f:
            need(set(f.files)==set(FIELDS)|{"s","mu"},"MISSING_OR_EXTRA_FIELDS")
            arrays={k:readonly(f[k]) for k in f.files}
        return AxisymmetricBackground(m,arrays,interpolation=interpolation)

class AxisymmetricBackground:
    """Immutable source arrays; interpolation and constrained matter reconstruction."""
    def __init__(self,m,arrays,*,interpolation='all'):
        self.manifest=freeze(m);self.data=MappingProxyType({k:readonly(a) for k,a in arrays.items()})
        self.s=self.data["s"];self.mu=self.data["mu"]
        self.re=float(m["globals"]["re"]);self.L=float(m["length_unit_km"]);self.K=float(m["K"])
        self.Oc=float(m["globals"]["Omega_c"]);self.hc=float(m["central_h"]);self.law=m["law"]
        self.A=None if self.law=="uniform" else float(m["Ahat"])*self.re
        need(self.law in ("uniform","keh_j"),"UNSUPPORTED_ROTATION_LAW")
        need(self.law=="uniform" or self.A>0,"INVALID_A")
        need(all(math.isfinite(v) for v in (self.K,self.L,self.re,self.hc,self.Oc)) and self.K==100 and self.L>0 and self.re>0 and self.hc>0 and self.Oc>=0,"INVALID_MODEL")
        need(m.get("radius_definition")=="isotropic_equatorial_coordinate_radius","RADIUS_DEFINITION")
        need(self.s.ndim==self.mu.ndim==1 and len(self.s)>=8 and len(self.mu)>=8,"INVALID_GRID")
        need(self.s[0]==0 and 0.5<self.s[-1]<1 and self.mu[0]==0 and self.mu[-1]==1 and np.all(np.diff(self.s)>0) and np.all(np.diff(self.mu)>0),"INVALID_COORDINATES")
        for k in FIELDS:
            need(self.data[k].shape==(len(self.s),len(self.mu)) and np.isfinite(self.data[k]).all(),"INVALID_FIELD "+k)
        need(self.manifest["shape"]==(len(self.s),len(self.mu)),"SHAPE_MISMATCH")
        need(interpolation in ("all","parity_even"),"UNSUPPORTED_INTERPOLATION")
        need(interpolation!="parity_even" or len(self.s)%2==1,"PARITY_GRID_ENDPOINTS")
        self.interpolation=interpolation
        self.identity=hashlib.sha256(json.dumps(dict(manifest=m,interpolation=interpolation),sort_keys=True,separators=(",",":")).encode()).hexdigest()
        ix=slice(None) if interpolation=="all" else slice(0,None,2)
        self._spl={k:RectBivariateSpline(self.s[ix],self.mu,self.data[k][ix],kx=3,ky=3,s=0) for k in FIELDS[:4]}
        self.Ce=self.hc+.5*(self.data["rho_metric"][0,0]+self.data["gamma"][0,0])
        # Raw source validation is not a check of the reconstructed EOS.
        self.raw=self.raw_diagnostics()
        need(self.raw["law_rel"]<1e-5,"ROTATION_LAW_MISMATCH")
        need(self.raw["first_integral_abs"]<1e-6,"FIRST_INTEGRAL_MISMATCH")
        need(self.raw["EOS_abs"]<1e-8 and self.raw["v2_abs"]<1e-6 and self.raw["central_density_rel"]<1e-8,"MATTER_MISMATCH")
        ms=np.linspace(0,1,129);rs=np.array([self.surface_root(float(u)) for u in ms])
        self._surface=PchipInterpolator(ms,rs,extrapolate=False)
        self.surface_mu=readonly(ms);self.surface_r=readonly(rs)

    def _check(self,s,mu):
        s,mu=np.broadcast_arrays(np.asarray(s,float),np.asarray(mu,float))
        need(np.isfinite(s).all() and np.isfinite(mu).all() and np.all((s>=0)&(s<=self.s[-1])) and np.all(abs(mu)<=1),"OUTSIDE_SOURCE_GRID")
        return s,abs(mu)
    def potentials(self,s,mu,ds=0,dm=0):
        orig=np.asarray(mu);s,mu=self._check(s,mu)
        v=[p.ev(s,mu,dx=ds,dy=dm) for p in self._spl.values()]
        if dm%2:v=[a*np.where(orig<0,-1.,1.) for a in v]
        return tuple(v)
    def radius(self,s):return self.re*np.asarray(s)/(1-np.asarray(s))
    def _rotation(self,r,mu,rho,omega):
        r,mu,rho,omega=np.broadcast_arrays(r,mu,rho,omega)
        f=r*np.sqrt(np.maximum(0,1-mu*mu))*np.exp(-rho)
        if self.law=="uniform":
            O=np.full(r.shape,self.Oc);v=(O-omega)*f
        else:
            # On the branch Omega>=omega, Omega<=Omega_c, j(Omega)
            # increases monotonically. Solve the subluminal root by bisection.
            lo=np.minimum(omega,self.Oc);hi=np.minimum(self.Oc,omega+.999999/np.maximum(f,1e-300))
            need(np.all(hi>=lo),"ROTATION_ROOT_NOT_BRACKETED")
            for _ in range(50):
                O=(lo+hi)/2;v=(O-omega)*f
                fun=f*v/np.maximum(1-v*v,1e-30)-self.A*self.A*(self.Oc-O)
                hi=np.where(fun>0,O,hi);lo=np.where(fun<=0,O,lo)
            O=(lo+hi)/2;v=(O-omega)*f
        need(np.all(abs(v)<1),"SUPERLUMINAL_ROTATION")
        return O,v
    def enthalpy_at(self,s,mu):
        rho,gamma,a,omega=self.potentials(s,mu);O,v=self._rotation(self.radius(s),mu,rho,omega)
        h=self.Ce-(rho+gamma)/2-.5*np.log1p(-v*v)
        if self.A is not None:h+=.5*self.A*self.A*(O-self.Oc)**2
        return h,O,v
    def raw_diagnostics(self):
        d=self.data;ss,mm=np.meshgrid(self.s,self.mu,indexing="ij");r=self.radius(ss)
        p=d["pressure"];e=d["energy"];mask=p>0
        need(mask.any() and np.all(p>=0) and np.all(e>=0),"INVALID_MATTER")
        rho=d["rho_metric"];omega=d["omega"];O=d["Omega_local"];v2=d["v2"]
        f=r*np.sqrt(np.maximum(0,1-mm*mm))*np.exp(-rho);v=(O-omega)*f
        need(np.all((v2[mask]>=0)&(v2[mask]<1)),"INVALID_VELOCITY")
        j=f[mask]*v[mask]/(1-v2[mask])
        E=d["enthalpy"][mask]+(rho[mask]+d["gamma"][mask])/2+.5*np.log1p(-v2[mask])
        if self.A is None:law=float(np.max(abs(O[mask]-self.Oc))/max(self.Oc,1e-12))
        else:
            E-=.5*self.A*self.A*(O[mask]-self.Oc)**2
            law=float(np.max(abs(j-self.A*self.A*(self.Oc-O[mask])))/max(self.A*self.A*self.Oc,1e-12))
        rho0=np.expm1(d["enthalpy"][mask])/(2*self.K)
        return dict(first_integral_abs=float(np.max(abs(E-self.Ce))),law_rel=law,
            EOS_abs=float(max(np.max(abs(p[mask]-self.K*rho0*rho0)),np.max(abs(e[mask]-p[mask]-rho0)))),
            v2_abs=float(np.max(abs(v[mask]**2-v2[mask]))),
            central_density_rel=float(abs((e[0,0]-p[0,0])/self.manifest["rho0_c"]-1)),
            axis_flatness_abs=float(np.max(abs(d["alpha"][:,-1]-(d["gamma"][:,-1]-rho[:,-1])/2))),
            positive_pressure_nodes=int(mask.sum()))
    def surface_root(self,mu):
        # The physical surface is the first zero; search only near the
        # source's compact star, not the second root beyond the light cylinder.
        # RNS compacts the equator at s=1/2, axis at rp/(rp+re).
        u=float(mu);need(0<=u<=1,"INVALID_ANGLE")
        sgrid=np.linspace(0,.54,109)
        h,_,_=self.enthalpy_at(sgrid,np.full(sgrid.shape,u))
        idx=np.flatnonzero(h<=0)
        need(len(idx)>0 and idx[0]>0,"SURFACE_NOT_BRACKETED")
        j=int(idx[0]);s0=brentq(lambda t:float(self.enthalpy_at(t,u)[0]),sgrid[j-1],sgrid[j],xtol=1e-13)
        return float(self.radius(s0))
    def surface(self,mu):
        mu=np.asarray(mu,float);need(np.all(np.isfinite(mu)&(abs(mu)<=1)),"INVALID_ANGLE")
        return self._surface(abs(mu))
    def matter(self,s,mu):
        s,mu=self._check(s,mu);r=self.radius(s);inside=r<=self.surface(mu)
        shape=s.shape
        h=np.zeros(shape);O=np.zeros(shape);v=np.zeros(shape)
        if inside.any():
            h0,OO,vv=self.enthalpy_at(s[inside],mu[inside])
            h[inside]=np.maximum(h0,0);O[inside]=OO;v[inside]=vv
        rho0=np.expm1(h)/(2*self.K);p=self.K*rho0*rho0
        return dict(h=h,rho0=rho0,p=p,e=rho0+p,Omega=O,v=v,inside=inside)
    def metric_mass_units(self,r,theta):
        s=r/(self.re+r);mu=math.cos(theta);rho,g,a,w=map(float,self.potentials(s,mu))
        N2=math.exp(g+rho);B2=math.exp(g-rho);A2=math.exp(2*a);pp=B2*r*r*math.sin(theta)**2
        return np.array([[-N2+pp*w*w,0,0,-pp*w],[0,A2,0,0],[0,0,A2*r*r,0],[-pp*w,0,0,pp]])
    def evaluate(self,r_km,theta,*,derivatives=False):
        need(math.isfinite(r_km) and r_km>=0 and 0<=theta<=math.pi,"INVALID_POINT")
        r=r_km/self.L;s=r/(r+self.re);mu=math.cos(theta)
        pot=self.potentials(s,mu);M=self.matter(s,mu);g=self.metric_mass_units(r,theta)
        D=np.diag([1,1,self.L,self.L]);g=D@g@D
        out=dict(metric=g,nu=float((pot[0]+pot[1])/2),alpha=float(pot[2]),beta=float((pot[1]-pot[0])/2),
            omega_rad_s=float(pot[3]*C_KM/self.L),Omega_rad_s=float(M["Omega"]*C_KM/self.L) if M["inside"] else None,
            h=float(M["h"]),p_geom_km2=float(M["p"]/self.L**2),e_geom_km2=float(M["e"]/self.L**2),inside=bool(M["inside"]),
            radius_definition="isotropic",source_sha256=self.manifest["packet_sha256"],interpolation=self.interpolation,interpolation_identity=self.identity)
        if derivatives:
            dr=(1-s)**2/(self.re*self.L);dt=-math.sin(theta)
            ps=np.asarray(self.potentials(s,mu,ds=1));pm=np.asarray(self.potentials(s,mu,dm=1))
            out["potential_dr_per_km"]=ps*dr
            out["potential_dtheta"]=pm*dt
            out["potential_drr_per_km2"]=np.asarray(self.potentials(s,mu,ds=2))*dr*dr-2*ps*(1-s)**3/(self.re*self.L)**2
            out["potential_dr_dtheta"]=np.asarray(self.potentials(s,mu,ds=1,dm=1))*dr*dt
            out["potential_dtheta2"]=np.asarray(self.potentials(s,mu,dm=2))*dt*dt-mu*pm
            out["potential_order"]=("rho_metric","gamma","alpha","omega_mass_unit")
            out["gradient_coordinates"]="fixed_isotropic_r_and_theta"
            # One-sided matter gradients only away from the center and free
            # surface. Avoid pretending a derivative through the vacuum jump.
            step=1e-5*self.re*self.L
            need(r_km>step and step<abs(r_km-self.surface(mu)*self.L) and 1e-5<theta<math.pi-1e-5,"DERIVATIVE_BOUNDARY")
            p1=self.evaluate(r_km+step,theta);p0=self.evaluate(r_km-step,theta)
            t1=self.evaluate(r_km,theta+1e-5);t0=self.evaluate(r_km,theta-1e-5)
            need(all(x["inside"]==out["inside"] for x in (p1,p0,t1,t0)),"DERIVATIVE_BOUNDARY")
            out["matter_gradients"]={k:((p1[k]-p0[k])/(2*step),(t1[k]-t0[k])/2e-5) for k in ("h","p_geom_km2","e_geom_km2")}
            out["derivative_steps"]=(step,1e-5)
        return out
    def surface_fitted(self,z,theta,**kw):
        need(math.isfinite(z) and z>=0,"INVALID_SURFACE_COORDINATE")
        return self.evaluate(float(z*self.surface(math.cos(theta))*self.L),theta,**kw)

    def surface_diagnostics(self):
        # Polar coordinate radius is NOT a circumferential radius.
        q,w=np.polynomial.legendre.leggauss(96);th=(q+1)*math.pi/4;mu=np.cos(th);r=self.surface(mu)
        s=r/(self.re+r);rho,g,a,om=self.potentials(s,mu)
        drdt=-np.sin(th)*self._surface.derivative()(mu)
        meridian=float(.5*np.dot(w,np.exp(a)*np.sqrt(r*r+drdt*drdt)))
        req=float(self.surface(0));rp=float(self.surface(1));s0=req/(req+self.re)
        rr,gg,_,_=self.potentials(s0,0.)
        reqc=req*math.exp(float((gg-rr)/2))
        points=(self.surface_mu[:-1]+self.surface_mu[1:])/2
        interpolation=max(abs(float(self.surface(u))-self.surface_root(float(u))) for u in points)/self.re
        return dict(re_coordinate=req,rp_coordinate=rp,axis_ratio=rp/req,Re_circ=reqc,Rmer_circ=meridian,
                    surface_interp_rel=float(interpolation))
