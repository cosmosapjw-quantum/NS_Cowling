"""Local 13-field Einstein--fluid Fourier operator on imported rotating stars."""
import argparse
import json
from functools import lru_cache
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "G23_development/exterior"))
from rotating_shell import load_packet

D1 = np.array([1., -8., 0., 8., -1.])/12
D2 = np.array([-1., 16., -30., 16., -1.])/12
OFF = np.arange(-2, 3)


def jets(fun, x, step, phase):
    """First/second coordinate derivatives; exact Fourier t,phi derivatives."""
    cache = {(i,j):fun(x+step*np.array([i,j])) for i in OFF for j in OFF}
    val = cache[0,0]
    grad = np.zeros((4,*val.shape),complex)
    hess = np.zeros((4,4,*val.shape),complex)
    for a in (1,2):
        for i,c,d in zip(OFF,D1,D2):
            key = (i,0) if a==1 else (0,i)
            grad[a] += c*cache[key]/step
            hess[a,a] += d*cache[key]/step**2
    for i,c in zip(OFF,D1):
        for j,d in zip(OFF,D1):
            hess[1,2] += c*d*cache[i,j]/step**2
    hess[2,1] = hess[1,2]
    for a in (0,3):
        grad[a] = phase[a]*val
    for a in (0,3):
        for b in range(4):
            hess[a,b] = hess[b,a] = phase[a]*grad[b]
    return val,grad,hess


def first(fun, x, step, phase):
    val = fun(x)
    grad = np.zeros((4,*val.shape),complex)
    for a in (1,2):
        for i,c in zip(OFF,D1):
            if c:
                shift=np.zeros(2); shift[a-1]=step*i
                grad[a] += c*fun(x+shift)/step
    grad[0]=phase[0]*val
    grad[3]=phase[3]*val
    return val,grad


def connection(g,dg,ddg):
    inv = np.linalg.inv(g)
    dinv = -np.einsum("ab,kbc,cd->kad",inv,dg,inv)
    low = (dg.transpose(0,2,1)+dg.transpose(2,0,1)-dg.transpose(1,2,0))/2
    dlow = (ddg.transpose(0,1,3,2)+ddg.transpose(0,3,1,2)-ddg.transpose(0,2,3,1))/2
    G = np.einsum("ae,bce->abc",inv,low)
    dG = np.einsum("kae,bce->kabc",dinv,low)+np.einsum("ae,kbce->kabc",inv,dlow)
    return inv,dinv,G,dG


def ricci(G,dG):
    return (np.einsum("aabc->bc",dG)-np.einsum("caab->bc",dG)
            +np.einsum("aad,dbc->bc",G,G)-np.einsum("acd,dab->bc",G,G))


def einstein(g,dg,ddg):
    inv,_,G,dG = connection(g,dg,ddg)
    R = ricci(G,dG)
    return R-g*np.einsum("ij,ij->",inv,R)/2


def linear_gravity(g,dg,ddg,h,dh,ddh):
    inv,dinv,G,dG = connection(g,dg,ddg)
    R = ricci(G,dG)
    inv_h = -inv@h@inv
    d_inv_h = -(np.einsum("kab,bc,cd->kad",dinv,h,inv)
                +np.einsum("ab,kbc,cd->kad",inv,dh,inv)
                +np.einsum("ab,bc,kcd->kad",inv,h,dinv))
    def low(q):
        return (q.transpose(0,2,1)+q.transpose(2,0,1)-q.transpose(1,2,0))/2
    def dlow(q):
        return (q.transpose(0,1,3,2)+q.transpose(0,3,1,2)-q.transpose(0,2,3,1))/2
    C = np.einsum("ae,bce->abc",inv,low(dh))+np.einsum("ae,bce->abc",inv_h,low(dg))
    dC = (np.einsum("kae,bce->kabc",dinv,low(dh))
          +np.einsum("ae,kbce->kabc",inv,dlow(ddh))
          +np.einsum("kae,bce->kabc",d_inv_h,low(dg))
          +np.einsum("ae,kbce->kabc",inv_h,dlow(ddg)))
    dR = (np.einsum("aabc->bc",dC)-np.einsum("caab->bc",dC)
          +np.einsum("aad,dbc->bc",C,G)+np.einsum("aad,dbc->bc",G,C)
          -np.einsum("acd,dab->bc",C,G)-np.einsum("acd,dab->bc",G,C))
    dscal = np.einsum("ij,ij->",inv_h,R)+np.einsum("ij,ij->",inv,dR)
    return dR-h*np.einsum("ij,ij->",inv,R)/2-g*dscal/2,C


class Background:
    def __init__(self, bg):
        self.bg=bg
        self.O=bg.Oc*bg.re
        self.K=bg.K/bg.re**2

    def fields(self,x):
        return self.cached_fields(tuple(x))

    @lru_cache(maxsize=8192)
    def cached_fields(self, x):
        r,t=x
        s=r/(1+r)
        mu=np.cos(t)
        rho,gamma,a,w=self.bg.potentials(s,mu)
        N=np.exp((rho+gamma)/2)
        pp=np.exp(gamma-rho)*r*r*np.sin(t)**2
        w*=self.bg.re
        g=np.array([[-N*N+pp*w*w,0.,0.,-pp*w],[0.,np.exp(2*a),0.,0.],
                    [0.,0.,r*r*np.exp(2*a),0.],[-pp*w,0.,0.,pp]])
        H,_,_=self.bg.enthalpy_at(s,mu)
        if H<=0 or r<=0 or t<=0:
            raise ValueError("interior patch points only")
        n=np.expm1(H)/(2*self.K)
        p=self.K*n*n
        u=np.array([1.,0.,0.,self.O])/np.sqrt(-(g[0,0]+2*self.O*g[0,3]+self.O**2*g[3,3]))
        return g,n,p,u

    def stress(self,x):
        g,n,p,u=self.fields(x)
        return (n+2*p)*np.outer(g@u,g@u)+p*g


def variation(bg,x,step,phase,hfun,xifun):
    g,dg=first(lambda X:bg.fields(X)[0],x,step,np.zeros(4))
    n,dn=first(lambda X:np.array(bg.fields(X)[1]),x,step,np.zeros(4))
    p,dp=first(lambda X:np.array(bg.fields(X)[2]),x,step,np.zeros(4))
    u,du=first(lambda X:bg.fields(X)[3],x,step,np.zeros(4))
    h,dh=first(hfun,x,step,phase)
    xi,dxi=first(xifun,x,step,phase)
    inv=np.linalg.inv(g)
    H=h+np.einsum("a,aij->ij",xi,dg)+dxi@g+g@dxi.T
    U=u@H@u
    frac=-np.sum((inv+np.outer(u,u))*H)/2
    eps=n+p
    dE=(n+2*p)*frac-xi@(dn+dp)
    dP=2*p*frac-xi@dp
    dU=u*U/2-xi@du+u@dxi
    dUc=h@u+g@dU
    uc=g@u
    dT=(dE+dP)*np.outer(uc,uc)+(eps+p)*(np.outer(dUc,uc)+np.outer(uc,dUc))+dP*g+p*h
    return dT, dU, frac


def nonlinear_stress(bg,x,h,xi,dxi,lam):
    # Independent finite material map y=X-lambda xi, with exact current pushforward.
    g=bg.fields(x)[0]+lam*h
    old,n,_,u=bg.fields(x-lam*xi[1:3])
    A=np.eye(4)-lam*dxi.T
    J=np.linalg.det(A)*np.linalg.solve(A,np.sqrt(-np.linalg.det(old))*n*u)
    n_new=np.sqrt(-J@g@J)/np.sqrt(-np.linalg.det(g))
    u_new=J/np.sqrt(-J@g@J)
    p=bg.K*n_new*n_new
    return (n_new+2*p)*np.outer(g@u_new,g@u_new)+p*g


def basis(i,X):
    r,t=X
    fac=(1+.3*r+.2*r*r)*np.sin(t)**2
    h=np.zeros((4,4))
    xi=np.zeros(4)
    pairs=[(a,b) for a in range(4) for b in range(a,4)]
    if i<10:
        a,b=pairs[i]
        h[a,b]=h[b,a]=fac*(1+.07*i)
    else:
        xi[i-9]=fac*(1+.04*i)
    return h,xi


def conservation(bg,x,step,phase,hfun,xifun,C):
    g,dg,ddg=jets(lambda X:bg.fields(X)[0],x,step,np.zeros(4))
    inv,_,G,_=connection(g,dg,ddg)
    T=bg.stress(x)
    def mixed(X):
        gi=np.linalg.inv(bg.fields(X)[0])
        return gi@variation(bg,X,step,phase,hfun,xifun)[0]-gi@hfun(X)@gi@bg.stress(X)
    dm,ddm=first(mixed,x,step,phase)
    tm=inv@T
    F=(np.einsum("aab->b",ddm)+np.einsum("aad,db->b",G,dm)-np.einsum("dab,ad->b",G,dm)
       +np.einsum("aad,db->b",C,tm)-np.einsum("dab,ad->b",C,tm))
    return F


def gauge_control(bg,x,step,phase):
    # Compact patch coordinate displacement with xi^t=0.
    def v(X):
        r,t=X
        return np.array([0.,r*np.sin(t)**2,np.cos(t)*r,.4*np.sin(t)**2])
    def hfun(X):
        g,dg=first(lambda Y:bg.fields(Y)[0],X,step,np.zeros(4))
        V,dV=first(v,X,step,phase)
        return np.einsum("a,aij->ij",V,dg)+dV@g+g@dV.T
    def xifun(X):
        return -v(X)
    g,dg,ddg=jets(lambda X:bg.fields(X)[0],x,step,np.zeros(4))
    h,dh,ddh=jets(hfun,x,step,phase)
    dG,C=linear_gravity(g,dg,ddg,h,dh,ddh)
    dT,_,frac=variation(bg,x,step,phase,hfun,xifun)
    F=conservation(bg,x,step,phase,hfun,xifun,C)
    def defect(X):
        gg,dgg,ddgg=jets(lambda Y:bg.fields(Y)[0],X,step,np.zeros(4))
        return einstein(gg,dgg,ddgg)-8*np.pi*bg.stress(X)
    E,dE=first(defect,x,step,np.zeros(4))
    V,dV=first(v,x,step,phase)
    lie=np.einsum("a,aij->ij",V,dE)+dV@E+E@dV.T
    scale=max(np.linalg.norm(dG),8*np.pi*np.linalg.norm(dT))
    return dict(gauge_einstein_scaled=float(np.linalg.norm(dG-8*np.pi*dT)/scale),
                gauge_ward_discrete_scaled=float(np.linalg.norm(dG-8*np.pi*dT-lie)/scale),
                gauge_baryon_lagrangian_abs=float(abs(frac)),
                gauge_conservation_abs=float(np.linalg.norm(F)))


def lorenz(bg,x,step,phase,hfun):
    g,dg,ddg=jets(lambda X:bg.fields(X)[0],x,step,np.zeros(4))
    inv,_,G,_=connection(g,dg,ddg)
    h,dh=first(hfun,x,step,phase)
    cov=dh-np.einsum("dak,db->akb",G,h)-np.einsum("dab,kd->akb",G,h)
    Z=np.einsum("ak,akb->b",inv,cov)-.5*np.einsum("ak,bak->b",inv,cov)
    return Z


def gauge_row(bg,x,step,phase,hfun):
    g,dg,ddg=jets(lambda X:bg.fields(X)[0],x,step,np.zeros(4))
    inv,_,G,_=connection(g,dg,ddg)
    Z,dZ=first(lambda Y:lorenz(bg,Y,step,phase,hfun),x,step,phase)
    cov=dZ-np.einsum("dab,d->ab",G,Z)
    correction=-(cov+cov.T)/2+g*np.einsum("ab,ab->",inv,cov)/2
    return Z,correction


def run_point(bg,x,step,m,W):
    phase=np.array([-1j*W,0.,0.,1j*m])
    g,dg,ddg=jets(lambda X:bg.fields(X)[0],x,step,np.zeros(4))
    T=bg.stress(x)
    scale=max(np.linalg.norm(einstein(g,dg,ddg)),8*np.pi*np.linalg.norm(T))
    residual=np.linalg.norm(einstein(g,dg,ddg)-8*np.pi*T)/scale
    columns=[]
    reduced=[]
    gauges=[]
    grav_errors=[]
    matter_errors=[]
    energy_errors=[]
    for i in range(13):
        hfun=lambda X:basis(i,X)[0]
        xifun=lambda X:basis(i,X)[1]
        h,dh,ddh=jets(hfun,x,step,phase)
        xi,dxi=first(xifun,x,step,phase)
        dT,_,_=variation(bg,x,step,phase,hfun,xifun)
        dG,C=linear_gravity(g,dg,ddg,h,dh,ddh)
        e=dG-8*np.pi*dT
        F=conservation(bg,x,step,phase,hfun,xifun,C)
        # The four conservation components include the energy identity.
        energy_errors.append(abs(bg.fields(x)[3]@F)/max(1.,np.linalg.norm(F)))
        columns.append(np.r_[e[np.triu_indices(4)],F[1:]])
        Z,adjust=gauge_row(bg,x,step,phase,hfun)
        reduced.append(np.r_[(e+adjust)[np.triu_indices(4)],F[1:]])
        gauges.append(Z)
        # Independent nonlinear secants, split real/imag since coordinates real.
        for part in (np.real,np.imag):
            lam=1e-5
            dGn=(einstein(g+lam*part(h),dg+lam*part(dh),ddg+lam*part(ddh))
                 -einstein(g-lam*part(h),dg-lam*part(dh),ddg-lam*part(ddh)))/(2*lam)
            dTn=(nonlinear_stress(bg,x,part(h),part(xi),part(dxi),lam)
                 -nonlinear_stress(bg,x,part(h),part(xi),part(dxi),-lam))/(2*lam)
            grav_errors.append(np.linalg.norm(dGn-part(dG))/max(1.,np.linalg.norm(dG)))
            matter_errors.append(np.linalg.norm(dTn-part(dT))/max(1.,np.linalg.norm(dT)))
    return (np.array(columns).T,np.array(reduced).T,np.array(gauges).T),dict(background_einstein_rel=float(residual),
                                    gravity_secant_abs_scaled=float(max(grav_errors)),
                                    material_secant_abs_scaled=float(max(matter_errors)),
                                    conservation_energy_scaled=float(max(energy_errors)))


def main(packet_dir,output):
    rows=[]
    for name in ("id_BU0_401","id_BU4_201","id_BU4_401","id_BU8_201","id_BU8_401"):
        bg=Background(load_packet(packet_dir,name))
        for X in ([.32,.65],[.48,1.05]):
            for step in (.025,.0125):
                m=2
                zero,e0=run_point(bg,np.array(X),step,m,0.)
                plus,ep=run_point(bg,np.array(X),step,m,1.)
                minus,em=run_point(bg,np.array(X),step,m,-1.)
                W=.73+.12j
                target,et=run_point(bg,np.array(X),step,m,W)
                blocks=[[a,(b-c)/2,(b+c)/2-a] for a,b,c in zip(zero,plus,minus)]
                coeff,red,zblocks=blocks
                diffs=[np.linalg.norm(b[0]+W*b[1]+W*W*b[2]-a)/max(1.,np.linalg.norm(a))
                       for b,a in zip(blocks,target)]
                diff=max(diffs)
                s=np.linalg.svd(coeff[2],compute_uv=False)
                row=dict(packet=name,x=X,step=step,frequency=[W.real,W.imag],
                    **{k:max(e[k] for e in (e0,ep,em,et)) for k in e0},
                    quadratic_reconstruction_rel=float(diff),quadratic_singular_values=s.tolist(),
                    coefficient_frobenius=[float(np.linalg.norm(c)) for c in coeff],
                    reduced_mass_singular_values=np.linalg.svd(red[2],compute_uv=False).tolist(),
                    lorenz_quadratic_coefficient_norm=float(np.linalg.norm(zblocks[2])),
                    reconstruction_by_block=diffs,
                    **gauge_control(bg,np.array(X),step,np.array([-1j*W,0.,0.,1j*m])))
                row["qep_real"]=[c.real.tolist() for c in coeff]
                row["qep_imag"]=[c.imag.tolist() for c in coeff]
                row["reduced_real"]=[c.real.tolist() for c in red]
                row["reduced_imag"]=[c.imag.tolist() for c in red]
                row["lorenz_real"]=[c.real.tolist() for c in zblocks]
                row["lorenz_imag"]=[c.imag.tolist() for c in zblocks]
                if not (diff < 1e-12 and row["gravity_secant_abs_scaled"] < 1e-7
                        and row["material_secant_abs_scaled"] < 3e-6
                        and row["gauge_ward_discrete_scaled"] < 1e-3
                        and sum(s>1e-10)==9 and row["reduced_mass_singular_values"][-1]>1e-4
                        and row["lorenz_quadratic_coefficient_norm"]<1e-12):
                    raise ValueError(("local operator check",name,X,step))
                rows.append(row)
                print({k:v for k,v in row.items() if not k.endswith(("_real","_imag"))},flush=True)
    output.write_text(json.dumps({"schema":"G23.interior_local_qep.v1",
        "scope":"local Fourier collocation on smooth interior patches; ten independent metric columns and three displacement columns, original Einstein and spatial Euler rows",
        "units":"equatorial isotropic radius and time r_e/c; eps and p in 1/r_e^2 geometric units",
        "rows":rows},indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("packets",type=Path);p.add_argument("output",type=Path)
    a=p.parse_args();main(a.packets,a.output)
