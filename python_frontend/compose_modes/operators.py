"""G04 local linearized Einstein--matter operator.

All jets use coordinates (ct in km, r in km, theta, phi); stress/energy in
geometric km^-2; lower-index metric and stress. Time harmonics exp(-i omega t).
Pointwise smooth bulk only; not a surface, eigenvalue or gauge-fixing solver.
"""
from dataclasses import dataclass
from pathlib import Path
import ctypes as ct
import hashlib, math
import numpy as np
from .conventions import CANONICAL, convert, route_sector, complex_value, ConventionError
from .background import Background, BackgroundError
from .material import digest

VERSION="ns_cowling.full_gr.linearized.v1"
KAPPA=8*math.pi
C_KM=299792.458
class EquationError(ValueError):
    def __init__(self,code,detail):
        self.code=code;super().__init__(f"{code}: {detail}")
def need(test,msg,code="INVALID_INPUT"):
    if not test:raise EquationError(code,msg)
def arr(a,shape,name,*,real=False):
    x=np.asarray(a)
    need(x.shape==shape and x.dtype.kind in "fci" and np.isfinite(x).all(),name+" invalid shape/value")
    need(not real or not np.iscomplexobj(x),name+" must be real")
    return np.asarray(x,dtype=np.float64 if real else np.complex128)
def sym(a,axis1,axis2):
    return np.array_equal(a,np.swapaxes(a,axis1,axis2))
@dataclass(frozen=True)
class Jet:
    value:object
    first:object
    second:object
    def checked(self,real=False):
        a=arr(self.value,(4,4),"metric",real=real)
        b=arr(self.first,(4,4,4),"first",real=real)
        c=arr(self.second,(4,4,4,4),"second",real=real)
        need(sym(a,0,1) and sym(b,1,2) and sym(c,2,3) and sym(c,0,1),"metric/commuting partial symmetry")
        return a,b,c

def metric_inverse(g):
    # The admitted coordinate chart must be nondegenerate Lorentzian.
    v=np.linalg.eigvalsh(g)
    need(np.count_nonzero(v<0)==1 and np.count_nonzero(v>0)==3,"metric signature -+++ required")
    inv=np.linalg.inv(g)
    need(np.isfinite(inv).all(),"singular metric")
    return inv

def _connection(g1,g2,inv):
    # C[d,b,c]=partial_b g_dc + partial_c g_db - partial_d g_bc.
    C=g1.transpose(1,0,2)+g1.transpose(1,2,0)-g1
    C1=g2.transpose(0,2,1,3)+g2.transpose(0,2,3,1)-g2
    i1=-np.einsum("ab,kbc,cd->kad",inv,g1,inv)
    gamma=.5*np.einsum("ad,dbc->abc",inv,C)
    dg=.5*(np.einsum("kad,dbc->kabc",i1,C)+np.einsum("ad,kdbc->kabc",inv,C1))
    return gamma,dg,C,C1,i1
def _ricci(G,D):
    return (np.einsum("aabc->bc",D)-np.einsum("caba->bc",D)
          +np.einsum("aad,dbc->bc",G,G)-np.einsum("acd,dba->bc",G,G))
def nonlinear_einstein(g,dg,ddg):
    """Nonlinear reference at a metric jet; permits complex-step analytic inputs."""
    inv=np.linalg.inv(g)
    G,D,*_=_connection(dg,ddg,inv)
    R=_ricci(G,D)
    return R-.5*g*np.einsum("ab,ab->",inv,R)

def linearize(metric,perturbation):
    g,dg,ddg=metric.checked(True);h,dh,ddh=perturbation.checked()
    inv=metric_inverse(g);di=-inv@h@inv
    G,D,C,C1,i1=_connection(dg,ddg,inv)
    _,_,H,H1,_=_connection(dh,ddh,inv)
    di1=-np.einsum("kab,bc,cd->kad",i1,h,inv)-np.einsum("ab,kbc,cd->kad",inv,dh,inv)-np.einsum("ab,bc,kcd->kad",inv,h,i1)
    A=.5*(np.einsum("ad,dbc->abc",di,C)+np.einsum("ad,dbc->abc",inv,H))
    A1=.5*(np.einsum("kad,dbc->kabc",di1,C)+np.einsum("kad,dbc->kabc",i1,H)+np.einsum("ad,kdbc->kabc",di,C1)+np.einsum("ad,kdbc->kabc",inv,H1))
    R=_ricci(G,D)
    dR=(np.einsum("aabc->bc",A1)-np.einsum("caba->bc",A1)
       +np.einsum("aad,dbc->bc",A,G)+np.einsum("aad,dbc->bc",G,A)
       -np.einsum("acd,dba->bc",A,G)-np.einsum("acd,dba->bc",G,A))
    Rs=np.einsum("ab,ab->",inv,R)
    dRs=np.einsum("ab,ab->",inv,dR)+np.einsum("ab,ab->",di,R)
    out=dict(G=R-.5*g*Rs,delta_G=dR-.5*h*Rs-.5*g*dRs,Gamma=G,delta_Gamma=A)
    need(all(np.isfinite(v).all() for v in out.values()),"nonfinite curvature","NUMERICAL_UNRESOLVED")
    return out

class NativeOperator:
    """Native real point ABI, called twice for complex perturbation. No fallback."""
    def __init__(self,path):
        self.path=str(Path(path).resolve());self.sha256=hashlib.sha256(Path(path).read_bytes()).hexdigest()
        self.lib=ct.CDLL(self.path)
        ptr=np.ctypeslib.ndpointer(dtype=np.float64,flags=("F_CONTIGUOUS","ALIGNED"))
        self.lib.gr_linearize_point.argtypes=[ptr]*11+[ct.POINTER(ct.c_int)]
        self.lib.gr_linearize_point.restype=None
    def evaluate(self,metric,perturbation):
        g,dg,ddg=metric.checked(True);h,dh,ddh=perturbation.checked()
        inv=metric_inverse(g)
        def run(a,b,c):
            G=np.empty((4,4),order="F");D=np.empty_like(G,order="F")
            A=np.empty((4,4,4),order="F");S=ct.c_int(-1)
            data=[np.asfortranarray(x,dtype=np.float64) for x in (g,inv,dg,ddg,a,b,c)]
            # Gamma is returned separately from its perturbation.
            gamma=np.empty((4,4,4),order="F")
            self.lib.gr_linearize_point(*data,G,D,gamma,A,ct.byref(S))
            need(S.value==0,"native point rejected","NUMERICAL_UNRESOLVED")
            return G,D,gamma,A
        G,D,Gam,A=run(h.real,dh.real,ddh.real)
        _,I,_,AI=run(h.imag,dh.imag,ddh.imag)
        return dict(G=G,delta_G=D+1j*I,Gamma=Gam,delta_Gamma=A+1j*AI)

def tensor_residual(metric,perturbation,T,delta_T,*,native=None):
    """Generic lower-index Einstein--matter residual, no on-shell assumption."""
    t=arr(T,(4,4),"stress");dt=arr(delta_T,(4,4),"delta stress")
    need(sym(t,0,1) and sym(dt,0,1),"stress symmetry")
    need(native is None or isinstance(native,NativeOperator),"explicit native type")
    z=native.evaluate(metric,perturbation) if native else linearize(metric,perturbation)
    return dict(**z,E=z["G"]-KAPPA*t,delta_E=z["delta_G"]-KAPPA*dt)

def sector_dimensions(ell,m,parity,*,omega):
    """Source-chart finite-frequency count, smooth single-fluid isolated
    model. A count is not an implementation or a mode-existence theorem.
    Stationary charges/current/gauge quotient handled by G05/G06/G12.
    """
    route=route_sector("spherical",ell,m,parity);key=route.sector.value
    base=dict(sector=key,owner=route.owner,sector_BVP_implemented=False,
              scope="smooth spherical adiabatic isolated model, source-chart count; sharp boundary and stationary quotient separate")
    if complex_value(omega)==0:
        return dict(**base,status="UNRESOLVED_NULLSPACE",radial_order=None,regular_dimension=None,independent_boundary_conditions=None)
    counts={"radial_l0":(2,1,1,"areal radial; Delta P=0"),
        "dipole_polar_l1":(4,2,2,"CT 1970 origin-dependent chart, COM fixed by surface rows 21b/21e"),
        "dipole_axial_l1":(0,0,0,"nonzero frequency odd perfect-fluid current excluded, no radiation"),
        "polar_l_ge_2":(4,2,2,"DL85 RW chart: Delta P and outgoing gravitational subspace"),
        "axial_l_ge_2":(2,1,1,"RW wave: one regular center solution, one outgoing condition")}
    n,c,b,chart=counts[key]
    return dict(**base,status="SOURCE_CHART_COUNT",radial_order=n,regular_dimension=c,
                independent_boundary_conditions=b,chart=chart)

def mixed_divergence(S,dS,G):
    return np.einsum("aan->n",dS)+np.einsum("aal,ln->n",G,S)-np.einsum("lan,al->n",G,S)
def varied_divergence(S,dS_delta,S_delta,G,A):
    """Variation of divergence of mixed tensor, with both connection terms.
    S_delta includes raising-index variation. dS_delta=partial of S_delta.
    """
    S=arr(S,(4,4),"mixed S");Sd=arr(S_delta,(4,4),"mixed delta S")
    d=arr(dS_delta,(4,4,4),"mixed delta S derivatives")
    return mixed_divergence(Sd,d,G)+np.einsum("aal,ln->n",A,S)-np.einsum("lan,al->n",A,S)

def varied_current_divergence(J,dJ_delta,J_delta,G,A):
    """delta(nabla_a J^a) at a point; partial derivative index first."""
    j=arr(J,(4,),"current");dj=arr(J_delta,(4,),"delta current")
    d=arr(dJ_delta,(4,4),"delta current derivatives")
    return np.trace(d)+np.einsum("aal,l->",G,dj)+np.einsum("aal,l->",A,j)

def matter_perturbation_map(metric,perturbation,u,du,n,e,p,B,grad_n,grad_e,grad_p,displacement,displacement_first):
    """Conserved baryon current + comoving displacement, cold adiabatic closure.
    Delta g=h+Lie_xi g, Delta n/n=-q^{ab}Delta g_ab/2.
    No perturbative reaction, entropy source, or interface distribution.
    """
    g,dg,_=metric.checked(True);h,_,_=perturbation.checked()
    inv=metric_inverse(g);u=arr(u,(4,),"u",real=True);du=arr(du,(4,4),"du",real=True)
    x=arr(displacement,(4,),"xi");dx=arr(displacement_first,(4,4),"dxi")
    need(abs(u@g@u+1)<2e-12,"unnormalized four velocity")
    need(all(math.isfinite(v) for v in (n,e,p,B)) and n>0 and e>0 and p>0 and 0<B<=e+p,"invalid material closure")
    H=e+p;ul=g@u
    Lg=np.einsum("k,kab->ab",x,dg)+dx@g+g@dx.T
    Dg=h+Lg
    comp=-.5*np.einsum("ab,ab->",inv+np.outer(u,u),Dg)
    dn=n*comp-x@arr(grad_n,(4,),"grad n",real=True)
    de=H*comp-x@arr(grad_e,(4,),"grad e",real=True)
    dp=B*comp-x@arr(grad_p,(4,),"grad p",real=True)
    Lu=x@du-u@dx
    duv=.5*(u@Dg@u)*u-Lu
    dul=h@u+g@duv
    T=H*np.outer(ul,ul)+p*g
    dT=(de+dp)*np.outer(ul,ul)+H*(np.outer(dul,ul)+np.outer(ul,dul))+dp*g+p*h
    normalization=2*ul@duv+u@h@u
    return dict(T=T,delta_T=dT,delta_n=dn,delta_epsilon=de,delta_pressure=dp,
        Delta_pressure=B*comp,Delta_epsilon=H*comp,Delta_n=n*comp,delta_u=duv,
        delta_J=dn*u+n*duv,compression=comp,normalization_residual=normalization)

def spherical_metric_jet(q,theta):
    """G03 one-sided bulk state; no center/pole/surface distribution."""
    r=q.r_km;g=q.dPhi_dr;L=q.dLambda_dr;gp=q.d2Phi_dr2
    need(r>0 and 0<theta<math.pi and abs(math.sin(theta))>1e-6,"singular chart")
    need(q.de_dr is not None,"background derivative missing","INPUT_UNDERSPECIFIED")
    m=q.m_geom_km;mp=q.dm_dr;e=q.epsilon
    f=1-2*m/r;fp=-2*mp/r+2*m/r**2;mpp=8*math.pi*r*e+4*math.pi*r*r*q.de_dr
    fpp=-2*mpp/r+4*mp/r**2-4*m/r**3
    Lp=-.5*(fpp/f-(fp/f)**2)
    sn=math.sin(theta);cs=math.cos(theta)
    z=np.diag([-math.exp(2*q.Phi),math.exp(2*q.Lambda),r*r,r*r*sn*sn])
    d=np.zeros((4,4,4));dd=np.zeros((4,4,4,4))
    d[1]=np.diag([2*g*z[0,0],2*L*z[1,1],2*r,2*r*sn*sn])
    d[2,3,3]=2*r*r*sn*cs
    dd[1,1]=np.diag([(2*gp+4*g*g)*z[0,0],(2*Lp+4*L*L)*z[1,1],2.,2*sn*sn])
    dd[1,2,3,3]=dd[2,1,3,3]=4*r*sn*cs
    dd[2,2,3,3]=2*r*r*(cs*cs-sn*sn)
    return Jet(z,d,dd)
def zero_jet():
    return Jet(np.zeros((4,4)),np.zeros((4,4,4)),np.zeros((4,4,4,4)))

@dataclass(frozen=True)
class RadialData:
    xi_km:complex
    Delta_pressure:complex
    delta_phi:complex=0j

def radial_reduced(q,closure,data,omega):
    """Local finite-frequency radial solution jet. D=Delta P; geometric units.
    omega in rad/s, x0=ct in km. No surface division, no omega=0 charge claim.
    """
    need(isinstance(data,RadialData),"typed radial data")
    w=complex_value(omega)/C_KM
    need(w!=0,"zero-frequency charge sector belongs to G05/G06","UNSUPPORTED_SECTOR")
    r=q.r_km;H=q.epsilon+q.pressure;g=q.dPhi_dr;L=q.dLambda_dr
    chi=q.chi_eq if closure=="equilibrated" else q.chi_frozen
    need(q.scope=="MATERIAL" and q.pressure>0 and q.n is not None and q.n>0 and chi is not None and chi>0
        and q.de_dr is not None and q.dn_dr is not None,"bulk response/gradient unavailable","INPUT_UNDERSPECIFIED")
    B=H*chi;x=complex_value(data.xi_km);D=complex_value(data.Delta_pressure);a=complex_value(data.delta_phi)
    el=math.exp(2*q.Lambda);k=KAPPA/2*r*el*H
    x1=-D/B-(2/r-g)*x
    V=g*g+4*g/r-KAPPA*el*q.pressure+w*w*math.exp(2*(q.Lambda-q.Phi))
    D1=-(L+2*g)*D+H*V*x
    Hp=q.de_dr+q.dP_dr;pp=q.dP_dr;pp1=-Hp*g-H*q.d2Phi_dr2
    b=-k*x;b1=-k*x1-k*(1/r+2*L+Hp/H)*x
    dp=D-pp*x;dp1=D1-pp*x1-pp1*x
    a1=(2*g+1/r)*b+KAPPA/2*r*el*dp
    a2=(2*q.d2Phi_dr2-1/r**2)*b+(2*g+1/r)*b1+KAPPA/2*el*((1+2*r*L)*dp+r*dp1)
    # delta Lambda'' drops identically out of spherical Einstein equations;
    # local jet can be extended with arbitrary b2. Not a profile derivative.
    return dict(x=x,x1=x1,D=D,D1=D1,a=a,a1=a1,a2=a2,b=b,b1=b1,b2=0j,dp=dp,dp1=dp1,B=B,w=w)

def radial_metric_jet(metric,z):
    g,dg,ddg=metric.checked(True)
    h=np.zeros((4,4),complex);dh=np.zeros((4,4,4),complex);ddh=np.zeros((4,4,4,4),complex)
    w=z["w"]
    for i,f in ((0,"a"),(1,"b")):
        u,u1,u2=z[f],z[f+"1"],z[f+"2"]
        h[i,i]=2*g[i,i]*u
        dh[0,i,i]=-1j*w*h[i,i]
        dh[1,i,i]=2*(dg[1,i,i]*u+g[i,i]*u1)
        ddh[0,0,i,i]=-w*w*h[i,i]
        ddh[0,1,i,i]=ddh[1,0,i,i]=-1j*w*dh[1,i,i]
        ddh[1,1,i,i]=2*(ddg[1,1,i,i]*u+2*dg[1,i,i]*u1+g[i,i]*u2)
    return Jet(h,dh,ddh)

def orthonormal(A,g):
    d=np.sqrt(np.abs(np.diag(g)))
    return A/np.outer(d,d)

class EquationContract:
    """G04 scoped point evaluator. General jet operator; radial reduced
    on-shell adapter only. Not a full sector BVP or installed distribution.
    """
    def __init__(self,background,closure,ell,m,parity,conventions=CANONICAL,native=None):
        need(isinstance(background,Background) and background.vacuum_matched,"physical G03 background required")
        need(conventions==CANONICAL,"exact G01 convention required")
        need(closure in ("equilibrated","frozen_composition"),"conservative closure required","INPUT_UNDERSPECIFIED")
        self.route=route_sector("spherical",ell,m,parity)
        self.background=background;self.closure=closure;self.native=native
        need(native is None or isinstance(native,NativeOperator),"native operator type")
        self.identity=digest(dict(schema=VERSION,background=background.identity,closure=closure,
            sector=self.route.sector.value,ell=ell,m=m,convention=CANONICAL.fingerprint(),
            source=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),native=None if native is None else native.sha256))
    def constraint_residual(self,state,omega,r,*,theta=1.1):
        need(self.route.sector.value=="radial_l0","reduced sector not implemented; general tensor jet evaluator available","UNSUPPORTED_SECTOR")
        need(0<r<self.background.radius_km,"smooth interior point required")
        try:q=self.background.state_at_radius(r)
        except BackgroundError as exc:raise EquationError(exc.code,str(exc)) from exc
        z=radial_reduced(q,self.closure,state,omega)
        g=spherical_metric_jet(q,theta);h=radial_metric_jet(g,z)
        u=np.array([math.exp(-q.Phi),0,0,0]);du=np.zeros((4,4));du[1,0]=-q.dPhi_dr*u[0]
        grad=lambda a:np.array([0.,a,0.,0.])
        x=np.array([0,z["x"],0,0],complex);dx=np.zeros((4,4),complex);dx[0,1]=-1j*z["w"]*z["x"];dx[1,1]=z["x1"]
        mat=matter_perturbation_map(g,h,u,du,q.n,q.epsilon,q.pressure,z["B"],grad(q.dn_dr),grad(q.de_dr),grad(q.dP_dr),x,dx)
        cur=self.native.evaluate(g,h) if self.native else linearize(g,h)
        E=orthonormal(cur["delta_G"]-KAPPA*mat["delta_T"],g.value)
        base=orthonormal(cur["G"]-KAPPA*mat["T"],g.value)
        scale=max(np.max(abs(orthonormal(cur["delta_G"],g.value))),KAPPA*np.max(abs(orthonormal(mat["delta_T"],g.value))),1e-300)
        Euler=z["dp1"]+(mat["delta_epsilon"]+mat["delta_pressure"])*q.dPhi_dr+(q.epsilon+q.pressure)*(z["a1"]-z["w"]**2*math.exp(2*(q.Lambda-q.Phi))*z["x"])
        # For a radial harmonic, only the time derivative of delta J^t
        # and the radial derivative of delta J^r enter the partial trace.
        dj=np.zeros((4,4),complex);dj[0,0]=-1j*z["w"]*mat["delta_J"][0]
        dj[1,1]=-1j*z["w"]*u[0]*(q.n*z["x1"]+(q.dn_dr-q.n*q.dPhi_dr)*z["x"])
        baryon=varied_current_divergence(q.n*u,dj,mat["delta_J"],cur["Gamma"],cur["delta_Gamma"])
        return dict(identity=self.identity,background_residual=float(np.max(abs(base))),einstein_residual=E,
            baryon_residual=baryon,
            max_scaled_einstein_residual=float(np.max(abs(E))/scale),euler_residual=Euler,normalization_residual=mat["normalization_residual"],
            metric_variations=dict(delta_lambda=z["b"],delta_phi=z["a"],delta_phi_prime=z["a1"]),
            matter_variations=mat,metric=g,perturbation=h,reduced=z)

def cowling_rhs(q,ell,W,V,omega):
    """Explicit fixed-metric limit, barotropic bulk only; unscaled W,V.
    This is not obtained by setting compactness to zero in full GR.
    """
    need(type(ell) is int and ell>=1 and q.r_km>0 and q.chi_eq is not None and q.chi_eq>0,"Cowling bulk inputs")
    w=complex_value(omega)/C_KM;r=q.r_km;g=q.dPhi_dr;el=math.exp(q.Lambda)
    return ((w*w*r*r*math.exp(q.Lambda-2*q.Phi)*V+g*W)/q.chi_eq-ell*(ell+1)*el*V,
            2*g*V-el*W/r**2)

def vacuum_axial_potential(q,ell):
    need(type(ell) is int and ell>=2 and q.scope=="VACUUM","radiative vacuum axial sector only")
    r=q.r_km;M=q.m_geom_km
    return (1-2*M/r)*(ell*(ell+1)/r**2-6*M/r**3)
