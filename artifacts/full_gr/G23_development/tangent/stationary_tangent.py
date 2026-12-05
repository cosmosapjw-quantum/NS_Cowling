"""Stationary m=0 linearized Hamiltonian/Euler on a rapid BU4 family."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import RectBivariateSpline

BASE=.8
STEPS=(.008,.004,.002)
POINTS=((.32,.65),(.52,1.05),(.68,.88),(1.45,.72))


class Model:
    def __init__(self,scratch,ns,ratio,base_re):
        d=np.load(scratch/f"BU4_{ns}_{ratio:.3f}/mesh.npz")
        self.globals=d["globals"]
        self.re=self.globals[3];self.r0=base_re
        self.spl=[RectBivariateSpline(d["s"][::2],d["mu"],field[::2,:])
                  for field in np.moveaxis(d["fields"],2,0)]
    def fields(self,x,theta):
        x,theta=np.broadcast_arrays(x,theta)
        r=x*self.r0
        s=r/(self.re+r)
        rho,gamma,alpha,w,e,p,h,v2,omega=[fn.ev(s,np.cos(theta)) for fn in self.spl]
        # v and u^t only on matter support; observer uses raw enthalpy.
        return np.array([(gamma+rho)/2,alpha,(gamma-rho)/2,w*self.r0,
                          e*self.r0**2,p*self.r0**2,h,v2,omega*self.r0])
    def center(self):
        return self.fields(0.,0.)[0]
    def charges(self):
        return self.globals[[3,4,5,6,7,8]]


OFF=np.array([-2,-1,0,1,2]);D1=np.array([1,-8,0,8,-1])/12
D2=np.array([-1,16,-30,16,-1])/12


def stencil(model,x,theta,dx):
    return np.array([model.fields(x+OFF*dx,theta),model.fields(x,theta+OFF*dx)])


def constraint(fields,x,theta,dx):
    """Return R(3), K_ij K^ij, 16*pi*E. All scale as r0^-2."""
    nlog,alpha,beta,w,e,p,_,v2,_=np.moveaxis(fields,1,0)
    def at(f):return f[0,2]
    xvals=np.array([x+OFF*dx,np.full(5,x)])
    tvals=np.array([np.full(5,theta),theta+OFF*dx])
    orbit=np.exp(beta)*xvals*np.sin(tvals)
    d=lambda f,axis: f[axis]@D1/dx
    def lap(f):
        return (f[0]@D2 + f[1]@D2/x**2)/dx**2+d(f,0)/x
    invA2=np.exp(-2*at(alpha))
    R=-2*invA2*(lap(alpha)+lap(orbit)/at(orbit))
    K=at(orbit)**2*np.exp(-2*at(nlog))*invA2*(d(w,0)**2+d(w,1)**2/x**2)/2
    E=(at(e)+at(p))/(1-at(v2))-at(p)
    return np.array([R,K,16*np.pi*E])


def matter_geometry(model,x,t):
    nu,alpha,beta,w,e,p,h,v2,om=model.fields(x,t)
    n2=np.exp(2*nu); a2=np.exp(2*alpha);pp=np.exp(2*beta)*x*x*np.sin(t)**2
    # In the vacuum the circular fluid velocity and enthalpy are undefined.
    interior=e>1e-7
    out=[-n2+pp*w*w,-pp*w,a2,a2*x*x,pp,e,p,h,
          np.where(interior,1/np.sqrt(n2*(1-v2)),0.),
          np.where(interior,om/np.sqrt(n2*(1-v2)),0.)]
    return np.stack(out)


def cov_metric(fields,x,theta):
    nu,a,b,w=fields[:4]
    pp=np.exp(2*b)*(x*np.sin(theta))**2
    return np.array([[-np.exp(2*nu)+pp*w*w,0.,0.,-pp*w],
        [0.,np.exp(2*a),0.,0.],[0.,0.,np.exp(2*a)*x*x,0.],[-pp*w,0.,0.,pp]])


def lorenz(base,plus,minus,h,x,t,dx):
    def at(x,t):
        fs=base.fields(x,t)
        G=cov_metric(fs,x,t);inv=np.linalg.inv(G)
        H=(cov_metric(plus.fields(x,t),x,t)-cov_metric(minus.fields(x,t),x,t))/(2*h)
        bar=H-.5*G*np.trace(inv@H)
        vol=np.sqrt(-np.linalg.det(G))
        return G,vol*(inv@bar),inv@bar@inv,vol
    g0,j0,raised,vol=at(x,t);C=np.zeros(4)
    for ax,xt in ((1,[(x+i*dx,t) for i in OFF]),(2,[(x,t+i*dx) for i in OFF])):
        vals=[at(*v) for v in xt]
        derivative_G=sum(c*v[0] for c,v in zip(D1,vals))/dx
        C += sum(c*v[1][ax,:] for c,v in zip(D1,vals))/(dx*vol)
        C[ax] -= .5*np.sum(raised*derivative_G)
    return C.tolist()


def komar(model,x):
    u,wg=np.polynomial.legendre.leggauss(40)
    mu=(u+1)/2;theta=np.arccos(mu);weights=wg/2
    dx=.012
    vals=[model.fields(x+i*dx,theta) for i in OFF]
    nu,a,b,w=vals[2][:4]
    dN=sum(c*np.exp(v[0]) for c,v in zip(D1,vals))/dx
    dw=sum(c*v[3] for c,v in zip(D1,vals))/dx
    kk=-np.exp(2*b-nu)*x*x*(1-mu*mu)*dw/2
    area=np.exp(b)*x*x
    return np.array([model.r0*weights@(area*(dN+w*kk)),
                     .5*model.r0**2*weights@(area*kk)])


def main(scratch,output):
    rows=[];fields_out={}
    for ns in (201,401):
        r0=np.load(scratch/f"BU4_{ns}_0.800/mesh.npz")["globals"][3]
        models={round(q,3):Model(scratch,ns,q,r0) for q in [BASE,*[BASE+sign*h for sign in (-1,1) for h in STEPS]]}
        base=models[BASE]
        for h in STEPS:
            plus=models[round(BASE+h,3)];minus=models[round(BASE-h,3)]
            d=lambda a,b:(a-b)/(2*h)
            cases=[]
            for x,t in POINTS:
                active=x<1
                for dx in (.012,.025,.035):
                    f0=stencil(base,x,t,dx);fp=stencil(plus,x,t,dx);fm=stencil(minus,x,t,dx)
                    df=d(fp,fm)
                    # Fréchet derivative of the independent constraint at fixed coordinates.
                    coeff=constraint(f0+1e-20j*df,x,t,dx).imag/1e-20
                    sec=d(constraint(fp,x,t,dx),constraint(fm,x,t,dx))
                    deltaH=coeff[0]-coeff[1]-coeff[2]
                    err=abs(deltaH)/max(np.max(abs(coeff)),1e-12)
                    nu,a,b,w,e,p,enthalpy,v2,om=f0[0,:,2]
                    dn,da,db,dw,de,dp,dh,dv2,dom=df[0,:,2]
                    # v^2 from stored matter; independent metric and angular velocity.
                    vs=(om-w)**2*x*x*np.sin(t)**2*np.exp(2*(b-nu))
                    dvs=2*(om-w)*x*x*np.sin(t)**2*np.exp(2*(b-nu))*(dom-dw)
                    dvs+=2*vs*(db-dn)
                    dC=d(plus.center(),minus.center())
                    dI=dh+dn-.5*dv2/(1-v2)-dC
                    cases.append(dict(x=x,theta=t,dx=dx,inside=active,
                        delta_R3_K2_16piE=coeff.tolist(),hamiltonian_residual=float(deltaH),
                        relative_residual=float(err),nonlinear_secant=sec.tolist(),
                        lorenz_covector=lorenz(base,plus,minus,h,x,t,dx),
                        euler_integral_residual=float(dI) if active else None,
                        velocity_squared_derivative_discrepancy=float(dv2-dvs) if active else None))
            global_slope=d(plus.charges(),minus.charges())
            muinf=np.exp(base.globals[1]+base.center())
            firstlaw=global_slope[2]-base.globals[8]*global_slope[4]-muinf*global_slope[3]
            rows.append(dict(ns=ns,step=h,mu_infinity=float(muinf),first_law_residual=float(firstlaw),ref_radius_mass_units=float(r0),charges=global_slope.tolist(),
                komar_M_J=[dict(x=xx,slopes=d(komar(plus,xx),komar(minus,xx)).tolist()) for xx in (3.,5.,8.)],samples=cases))
            if ns==401 and h==STEPS[-1]:
                # Separate interior and exterior support avoids the moving interface.
                xx=np.r_[np.linspace(.1,.67,48),np.linspace(1.15,2.,32)]
                tt=np.linspace(.14,np.pi/2-.03,45)
                x,t=np.meshgrid(xx,tt,indexing="ij")
                fields_out=dict(x=xx,theta=tt,inside=x<1,axis_ratio_step=h,reference_re=r0,
                    field_names=["gtt","gtphi","gxx","gthetatheta","gphiphi","energy","pressure","enthalpy","ut","uphi"],
                    derivative=d(matter_geometry(plus,x,t),matter_geometry(minus,x,t)))
    np.savez_compressed(output/"stationary_fields.npz",**fields_out)
    results=dict(schema="ns_cowling.G23.stationary_tangent.v1",
        axis_ratio=BASE,charge_order=["re","circumferential_Re","M","Mb","J","Omega"],
        rows=rows,raw_runs=json.loads((scratch/"runs.json").read_text()))
    (output/"tangent.json").write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scratch",type=Path);parser.add_argument("output",type=Path)
    args=parser.parse_args();main(args.scratch,args.output)
