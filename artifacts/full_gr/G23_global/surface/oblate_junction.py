"""Moving timelike material surface in actual G22 rotating-star coordinates.

All length/time scales are r_e and r_e/c. Real Fourier test functions
exercise the signed azimuthal/time derivatives, and do not solve a mode.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/"G23_development/exterior"))
from rotating_shell import load_packet

OFFSET=np.arange(-2,3)
D1=np.array([1.,-8.,0.,8.,-1.])/12
D2=np.array([-1.,16.,-30.,16.,-1.])/12
TAN=(0,2,3)
W=.73


def gradient(f,Y,step):
    Y=np.asarray(Y,float)
    basis=np.eye(len(Y))
    return np.array([sum(c*f(Y+k*step*e) for k,c in zip(OFFSET,D1) if c)/step
                     for e in basis])


def metric_primitive(p,x,theta):
    rho,gamma,alpha,w=p
    N2=np.exp(gamma+rho)
    pp=np.exp(gamma-rho)*x*x*np.sin(theta)**2
    A2=np.exp(2*alpha)
    return np.array([[-N2+pp*w*w,0.,0.,-pp*w],
                     [0.,A2,0.,0.],
                     [0.,0.,x*x*A2,0.],
                     [-pp*w,0.,0.,pp]])


class Geometry:
    def __init__(self,bg):
        self.bg=bg
        self.K=bg.K/bg.re**2

    def primitive(self,Y):
        _,x,theta,_=Y
        s=x/(1+x)
        mu=np.cos(theta)
        p=np.array(self.bg.potentials(s,mu))
        p[3]*=self.bg.re
        return p

    def metric(self,Y):
        return metric_primitive(self.primitive(Y),Y[1],Y[2])

    def metric_jet(self,Y):
        # Coordinate derivative via chain rule in compactified r and mu.
        _,x,theta,_=Y
        s=x/(1+x)
        mu=np.cos(theta)
        p=self.primitive(Y)
        dp_dx=np.array(self.bg.potentials(s,mu,ds=1))/(1+x)**2
        dp_dt=-np.sin(theta)*np.array(self.bg.potentials(s,mu,dm=1))
        dp_dx[3]*=self.bg.re
        dp_dt[3]*=self.bg.re
        # Analytic primitive derivatives via complex step, independent of
        # the finite differences in the material trace.
        z=1.e-28j
        g=metric_primitive(p,x,theta)
        dg=np.zeros((4,4,4))
        dg[1]=metric_primitive(p+z*dp_dx,x+z,theta).imag/z.imag
        dg[2]=metric_primitive(p+z*dp_dt,x,theta+z).imag/z.imag
        return g,dg

    def enthalpy(self,x,theta):
        return float(self.bg.enthalpy_at(x/(1+x),np.cos(theta))[0])

    def pressure(self,x,theta):
        H=self.enthalpy(x,theta)
        return max(np.expm1(H),0.)**2/(4*self.K)

    def radius(self,theta):
        return self.bg.surface_root(float(np.cos(theta)))/self.bg.re

    def shape(self,theta,step):
        values=np.array([self.radius(theta+k*step) for k in OFFSET])
        return np.array([values[2],D1@values/step,D2@values/(step*step)])


def christoffel(g,dg):
    # Gamma^a_bc: derivative-first ordering dg[b,c,e]=partial_b g_ce.
    return np.einsum("ae,bce->abc",np.linalg.inv(g),
        (dg.transpose(0,2,1)+dg.transpose(2,0,1)-dg.transpose(1,2,0))/2)


def connection_variation(g,dg,H,dH):
    inv=np.linalg.inv(g)
    dinv=-inv@H@inv
    def first_derivatives(t):
        return (t.transpose(0,2,1)+t.transpose(2,0,1)-t.transpose(1,2,0))/2
    return (np.einsum("ae,bce->abc",dinv,first_derivatives(dg))
           +np.einsum("ae,bce->abc",inv,first_derivatives(dH)))


def modejet(Y,m,phase,amplitude):
    """xi^r=A sin^2(theta) cos(m phi-W t+phase), independent of r."""
    t,_,theta,phi=Y
    z=m*phi-W*t+phase
    k=np.array([-W,0.,0.,m])
    f=amplitude*np.sin(theta)**2
    fp=amplitude*np.sin(2*theta)
    fpp=2*amplitude*np.cos(2*theta)
    e=np.eye(4)[2]
    val=f*np.cos(z)
    grad=e*fp*np.cos(z)-k*f*np.sin(z)
    hess=(np.outer(e,e)*fpp*np.cos(z)
          -(np.outer(e,k)+np.outer(k,e))*fp*np.sin(z)
          -np.outer(k,k)*f*np.cos(z))
    return val,grad,hess


def lie_radial(geo,Y,mode):
    value,deriv,_=mode(Y)
    g,dg=geo.metric_jet(Y)
    return value*dg[1]+np.outer(deriv,g[1])+np.outer(g[:,1],deriv)


def metric_perturbation(Y,m):
    """Manufactured smooth symmetric perturbation with all ten entries."""
    t,x,theta,phi=Y
    amp=(.027+.009*x+.004*x*x)*np.sin(theta)**2
    z=m*phi-W*t
    H=np.zeros((4,4))
    for i,(a,b) in enumerate((a,b) for a in range(4) for b in range(a,4)):
        H[a,b]=H[b,a]=amp*(1+.11*i)*np.cos(z+.29*i)
    return H


def embedding(Y,shape,mode,lam):
    radius,Rt,Rtt=shape
    X=np.array(Y)
    X[1]=radius
    a,da,dda=mode(X)
    X[1]+=lam*a
    slope=np.array([0.,Rt,0.])+lam*da[list(TAN)]
    second=np.zeros((3,3))
    second[1,1]=Rtt
    second+=lam*dda[np.ix_(TAN,TAN)]
    e=np.eye(4)[:,TAN]
    e[1,:]=slope
    raw=np.array([-slope[0],1.,-slope[1],-slope[2]])
    return X,e,raw,second


def traces(g,dg,e,raw,second):
    inv=np.linalg.inv(g)
    normal=raw/np.sqrt(raw@inv@raw)
    G=christoffel(g,dg)
    q=e.T@g@e
    K=-np.einsum("a,abc,bI,cJ->IJ",normal,G,e,e)-normal[1]*second
    if not (np.linalg.eigvalsh(q)[0]<0 and np.linalg.eigvalsh(q)[1]>0):
        raise ValueError("worldtube is not timelike")
    return q,K,normal


def direct(geo,Y,shape,mode,hfun,lam,step):
    X,e,raw,second=embedding(Y,shape,mode,lam)
    g,dg=geo.metric_jet(X)
    g=g+lam*hfun(X)
    dg=dg+lam*gradient(hfun,X,step)
    q,K,n=traces(g,dg,e,raw,second)
    return q,K


def material(geo,Y,shape,mode,hfun,step):
    X,e,raw,second=embedding(Y,shape,mode,0.)
    g,dg=geo.metric_jet(X)
    q,K,n=traces(g,dg,e,raw,second)
    Hfun=lambda Z:hfun(Z)+lie_radial(geo,Z,mode)
    H=Hfun(X)
    dH=gradient(Hfun,X,step)
    C=connection_variation(g,dg,H,dH)
    nup=np.linalg.solve(g,n)
    normal_variation=.5*(nup@H@nup)*K
    connection_part=-np.einsum("a,abc,bI,cJ->IJ",n,C,e,e)
    return (e.T@H@e,normal_variation+connection_part),normal_variation,H


def centered(geo,Y,shape,mode,hfun,lam,step):
    plus=direct(geo,Y,shape,mode,hfun,lam,step)
    minus=direct(geo,Y,shape,mode,hfun,-lam,step)
    return tuple((p-m)/(2*lam) for p,m in zip(plus,minus))


def relative(a,b):
    return float(np.linalg.norm(a-b)/max(1.e-30,np.linalg.norm(b)))


def free_surface(geo,Y,shape,mode):
    _,_,theta,_=Y
    x=shape[0]
    point=np.array(Y);point[1]=x
    a=mode(point)[0]
    step=2.e-4
    dg=gradient(lambda z:np.array(geo.enthalpy(z[1],z[2])),point,step)
    # Level-set tangency derived independently from enthalpy gradients.
    tangency=dg[2]+shape[1]*dg[1]
    delta_H=-a*dg[1]
    # Finite exact advection under radial map. H_lam(X)=H_0(X^r-lam*xi).
    secants=[]
    for lam in (1.e-3,5.e-4,2.5e-4):
        root=brentq(lambda r:geo.enthalpy(r-lam*a,theta),x-.03,x+.03,xtol=1e-14)
        shift=(root-x)/lam
        dp=geo.pressure(x-lam*a,theta)/lam
        secants.append(dict(lam=lam,root_shift=shift,
            root_shift_error=float(abs(shift-a)),advected_eulerian_p_over_lam=float(dp),
            advected_enthalpy_at_surface=geo.enthalpy(root-lam*a,theta)))
    eps=[.008,.004,.002,.001]
    slope=[]
    for dr in eps:
        p=geo.pressure(x-dr,theta)
        slope.append(dict(inner_distance=dr,p=p,p_over_distance_squared=p/dr**2,
                          p_over_distance=p/dr))
    g=geo.metric(point)
    normal_raw=np.array([0.,1.,-shape[1],0.])
    normal=np.linalg.solve(g,normal_raw)/np.sqrt(normal_raw@np.linalg.solve(g,normal_raw))
    return dict(surface_enthalpy=geo.enthalpy(x,theta),
        enthalpy_proper_normal_slope=float(normal@dg),
        pressure_quadratic_prediction=float(dg[1]**2/(4*geo.K)),
        pressure_quadratic_ratio_error=float(abs(slope[-1]["p_over_distance_squared"]/(dg[1]**2/(4*geo.K))-1)),
        enthalpy_normal_radial=float(dg[1]),enthalpy_surface_tangent_defect=float(abs(tangency)),
        displacement=a,eulerian_delta_enthalpy=float(delta_H),
        physical_vacuum_pressure=slope,advected_level_set=secants)


def extrapolated_junction(geo,Y,shape,inner,outer,h_inner,h_outer,step,delta):
    # Distinct side samples, extrapolated in a common worldtube parametrization.
    # The archived background interpolant is shared, rather than independent
    # interior and exterior metrics. This checks the limit of side traces.
    def from_side(side,mode,hfun):
        rows=[]
        for factor in (1.,.5):
            moved=shape.copy()
            moved[0]+=side*delta*factor
            X,e,n,second=embedding(Y,moved,mode,0.)
            g,dg=geo.metric_jet(X)
            q,K,_=traces(g,dg,e,n,second)
            pert,_,_=material(geo,Y,moved,mode,hfun,step)
            rows.append(np.stack([q,K,*pert]))
        return 2*rows[1]-rows[0]
    left=from_side(-1.,inner,h_inner)
    right=from_side(1.,outer,h_outer)
    return [relative(a,b) for a,b in zip(right,left)]


def run_point(geo,theta,m,step,difference):
    Y=np.array([.17,0.,theta,.31])
    shape=geo.shape(theta,step)
    Y[1]=shape[0]
    inner=lambda X:modejet(X,m,.22,.11)
    gauge=lambda X:modejet(X,m,-.41,.07)
    outer=lambda X:tuple(a+b for a,b in zip(inner(X),gauge(X)))
    h_inner=lambda X:metric_perturbation(X,m)
    h_outer=lambda X:h_inner(X)-lie_radial(geo,X,gauge)
    mi,normal_term,H=material(geo,Y,shape,inner,h_inner,step)
    mo,_,_=material(geo,Y,shape,outer,h_outer,step)
    # Finite gauge change also on its own: the metric perturbation cancels
    # the displacement, leaving zero induced/extrinsic variations.
    h_pure=lambda X:-lie_radial(geo,X,gauge)
    pure,_,_=material(geo,Y,shape,gauge,h_pure,step)
    pure_direct=centered(geo,Y,shape,gauge,h_pure,difference,step)
    di=centered(geo,Y,shape,inner,h_inner,difference,step)
    do=centered(geo,Y,shape,outer,h_outer,difference,step)
    # Controls for incorrect Eulerian-only and fixed radial surface rows.
    no_move=lambda X:modejet(X,m,0.,0.)
    wrong,_,_=material(geo,Y,shape,no_move,h_inner,step)
    wrong_o,_,_=material(geo,Y,shape,no_move,h_outer,step)
    radial=shape.copy();radial[1:]=0.
    radial_only,_,_=material(geo,Y,radial,inner,h_inner,step)
    return dict(theta=theta,m=m,step=step,difference=difference,
        shape=shape.tolist(),material_inner_q=mi[0].tolist(),material_inner_K=mi[1].tolist(),
        direct_q_error=relative(di[0],mi[0]),direct_K_error=relative(di[1],mi[1]),
        direct_exterior_gauge_q_error=relative(do[0],mo[0]),direct_exterior_gauge_K_error=relative(do[1],mo[1]),
        gauge_matched_q_jump=relative(mo[0],mi[0]),gauge_matched_K_jump=relative(mo[1],mi[1]),
        gauge_direct_q_jump=relative(do[0],di[0]),gauge_direct_K_jump=relative(do[1],di[1]),
        pure_gauge_material_abs=max(float(np.linalg.norm(a)) for a in pure),
        pure_gauge_direct_abs=max(float(np.linalg.norm(a)) for a in pure_direct),
        omit_normal_term_fraction=float(np.linalg.norm(normal_term)/np.linalg.norm(mi[1])),
        eulerian_only_q_jump=relative(wrong_o[0],wrong[0]),eulerian_only_K_jump=relative(wrong_o[1],wrong[1]),
        radial_surface_wrong_q=relative(radial_only[0],mi[0]),radial_surface_wrong_K=relative(radial_only[1],mi[1]),
        extrapolated_side_jumps=extrapolated_junction(geo,Y,shape,inner,outer,h_inner,h_outer,step,delta=step*4),
        free_surface=free_surface(geo,Y,shape,inner))


def main(packets,output):
    rows=[]
    for name in ("id_BU0_401","id_BU4_201","id_BU4_401","id_BU8_201","id_BU8_401"):
        bg=load_packet(packets,name)
        geo=Geometry(bg)
        for theta in (.42,.83,1.24):
            for m in (0,1,2):
                for step,lam in ((.002,.002),(.001,.001),(.0005,.0005)):
                    row=run_point(geo,theta,m,step,lam)
                    row.update(model=name,packet_sha256=bg.manifest["packet_sha256"])
                    rows.append(row)
    finest=[r for r in rows if r["step"]==.0005]
    assert max(r["direct_K_error"] for r in finest)<3.e-5
    assert max(r["direct_exterior_gauge_K_error"] for r in finest)<3.e-5
    assert max(r["gauge_matched_K_jump"] for r in finest)<1.e-9
    assert max(r["pure_gauge_material_abs"] for r in finest)<1.e-12
    assert max(r["free_surface"]["pressure_quadratic_ratio_error"] for r in finest)<.01
    assert max(r["free_surface"]["enthalpy_surface_tangent_defect"] for r in finest)<1.e-8
    assert min(-r["free_surface"]["enthalpy_proper_normal_slope"] for r in finest)>.01
    output.write_text(json.dumps(dict(schema="G23.oblate_surface.v1",
        scope="local manufactured moving timelike surfaces in actual oblate background; shared metric and gauge-related test perturbations",
        phase="cos(m phi-W tprime+phase); W=.73",units="r_e and r_e/c",rows=rows),
        indent=2,allow_nan=False)+"\n")
    print(len(rows), "checks")
    for key in ("direct_q_error","direct_K_error","direct_exterior_gauge_q_error",
                "direct_exterior_gauge_K_error","gauge_matched_K_jump",
                "gauge_direct_K_jump","pure_gauge_direct_abs"):
        print(key,max(r[key] for r in finest))
    print("finest extrapolated q,K,dq,dK",np.max([r["extrapolated_side_jumps"] for r in finest],axis=0))
    print("pressure limit relative",max(r["free_surface"]["pressure_quadratic_ratio_error"] for r in finest))
    for key in ("omit_normal_term_fraction","eulerian_only_q_jump","eulerian_only_K_jump",
                "radial_surface_wrong_q","radial_surface_wrong_K"):
        print(key,min(r[key] for r in finest if "BU8" in r["model"]),max(r[key] for r in finest if "BU8" in r["model"]))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("packets",type=Path);p.add_argument("output",type=Path)
    a=p.parse_args();main(a.packets,a.output)
