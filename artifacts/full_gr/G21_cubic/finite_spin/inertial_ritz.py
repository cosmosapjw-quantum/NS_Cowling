"""Uniform-rotation isentropic Cowling eigenproblem with exp(i m phi - i omega t).

The corotating angular frequency is sigma=-kappa*Omega.  Integrate in
cylindrical isotropic coordinates (R,z); azimuthal coordinate displacement is i*f.
"""
from functools import lru_cache

import numpy as np
from numpy.polynomial.legendre import leggauss, legvander
from scipy.linalg import eig, svd

from compose_modes.background_adapters import EquilibriumAdapter


@lru_cache(maxsize=2)
def points(path, q, interpolation="parity_even"):
    bg = EquilibriumAdapter.load(path, interpolation=interpolation)
    return geometry(bg, q)


def geometry(bg, q):
    x,w = leggauss(q)
    th = (x+1)*np.pi/4
    surf = np.array([bg.surface_root(float(u)) for u in np.cos(th)])
    r = (x[:,None]+1)/2*surf[None,:]
    weight = (np.outer(w,w)*np.pi/8*surf*r).ravel()
    R,z = (r*np.sin(th)).ravel(), (r*np.cos(th)).ravel()
    r = r.ravel()
    s = r/(bg.re+r)
    mu = z/r
    rho,gamma,alpha,frame = bg.potentials(s,mu)
    ds = np.array(bg.potentials(s,mu,ds=1))
    dm = np.array(bg.potentials(s,mu,dm=1))
    lapse = np.exp((rho+gamma)/2)
    gpp = R**2*np.exp(gamma-rho)
    angular = bg.Oc-frame
    v2 = gpp*(angular/lapse)**2
    ut = 1/(lapse*np.sqrt(1-v2))
    H = bg.Ce+np.log(ut)
    h = np.exp(H)
    cs2 = -np.expm1(-H)
    if np.any(cs2<=0):
        raise ValueError("physical vacuum boundary not resolved")
    n = np.expm1(H)/(2*bg.K)
    gmer = np.exp(2*alpha)
    V = lapse*gmer*np.sqrt(gpp)*ut
    D = n*V
    up = gpp*angular*ut
    ell = h*up
    B = h*ut*(gpp+up**2)
    t = ut*up
    C = ut/h/cs2
    gradh, gradell, gradv = [],[],[]
    for a,(dr, dmu) in enumerate(((R/r,-R*mu/r**2), (z/r,R**2/r**3))):
        drho,dg,da,dw = ds*(1-s)**2/bg.re*dr + dm*dmu
        dN = (drho+dg)/2
        dpp = dg-drho+(2/R if a==0 else 0)
        dv2 = v2*(dpp-2*dN)-2*gpp*angular*dw/lapse**2
        du = -dN+dv2/(2*(1-v2))
        gradh.append(du)
        gradell.append(ell*(2*du+dpp)-h*gpp*ut*dw)
        gradv.append(dN+2*da+dpp/2+du)
    return dict(R=R,z=z,re=bg.re,weightD=weight*D,Om=bg.Oc,
                g=h*ut*gmer,B=B,t=t,C=C,H=H,cs2=cs2,
                gradH=gradh,gradell=gradell,gradV=gradv)


def leg(x, d):
    v=legvander(x,d)
    dv=np.zeros_like(v)
    for j in range(1,d+1):
        dv[:,j]=j*v[:,j-1]+x*dv[:,j-1]
    return v,dv


def columns(pt, degree, m=2, flux=False):
    R,z,re=pt["R"],pt["z"],pt["re"]
    X,Z=R/re,z/re
    hR,hz=pt["gradH"]; vR,vz=pt["gradV"]; ellR,ellz=pt["gradell"]
    cs2,H=pt["cs2"],pt["H"]
    A,dA=leg(2*X**2-1,degree)
    E,dE=leg(2*Z**2-1,degree)
    bR,bz,bphi,bdiv=[],[],[],[]
    def add(ur,uz,fp,div):
        bR.append(ur);bz.append(uz);bphi.append(fp);bdiv.append(div)
    for l in range(degree+1):
        for j in range(l+1):
            k=l-j
            P=A[:,j]*E[:,k]
            Px=4*X/re*dA[:,j]*E[:,k]
            Pz=4*Z/re*A[:,j]*dE[:,k]
            for power,sign in ((m-1,1),(m+1,-1)):
                ur=X**power*Z*P
                duy= X**power*Z*Px+power*ur/R
                fp=sign*ur/R
                add(ur,np.zeros_like(R),fp,duy+ur*(vR+hR/cs2)-m*fp)
            uz=X**m*P
            add(np.zeros_like(R),uz,np.zeros_like(R),X**m*Pz+uz*(vz+hz/cs2))
            if flux:
                # A meridional field tangent to every H isosurface. The
                # two mixed derivatives cancel in its divergence.
                a=X**(m-1)*P*re
                ax=(m-1)*a/R+X**(m-1)*Px*re
                az=X**(m-1)*Pz*re
                ur=-hz*a; uz=hR*a
                fp=(-hz*ax+hR*az+vR*ur+vz*uz)/m
                add(ur,uz,fp,np.zeros_like(R))
                # Normal meridional functions vanish at the physical vacuum.
                for axis in range(2):
                    if axis==0:
                        f=X**(m-1)*Z*P
                        df=(m-1)*f/R+X**(m-1)*Z*Px
                        ur,uz=H*f,np.zeros_like(z)
                        fp=(hR*f+H*df+ur*vR+f*(H/cs2)*hR)/m
                    else:
                        f=X**m*P
                        ur,uz=np.zeros_like(R),H*f
                        fp=(hz*f+H*X**m*Pz+uz*vz+f*(H/cs2)*hz)/m
                    add(ur,uz,fp,np.zeros_like(R))
    return tuple(np.array(a).T for a in (bR,bz,bphi,bdiv))


def calc(pt, degree, flux=False, m=2, *, return_mode=False, template_fields=None):
    ur,uz,fp,div=columns(pt,degree,m,flux)
    w,g,B,t,C,Omega=[pt[k] for k in ("weightD","g","B","t","C","Om")]
    if Omega<=0: raise ValueError("positive rotation required")
    # sigma^2 coefficient after pressure elimination is negative definite.
    mer=np.sqrt(w*g)
    az=np.sqrt(w*(B-t**2/C))
    kinetic=np.vstack((mer[:,None]*ur,mer[:,None]*uz,az[:,None]*fp))
    U,s,Vh=svd(kinetic, full_matrices=False)
    keep=s>s[0]*1e-10
    T=Vh[keep].T/s[keep]
    U=U[:,keep]
    dp=(np.sqrt(w/C)[:,None]*div)@T
    tp=(np.sqrt(w/C)[:,None]*(t[:,None]*fp))@T
    dL=(np.sqrt(w)[:,None]*(pt["gradell"][0][:,None]*ur+pt["gradell"][1][:,None]*uz))@T
    ap=(np.sqrt(w)[:,None]*fp)@T
    stiff=dp.T@dp/Omega**2
    cross=(dp.T@tp - dL.T@ap)/Omega
    gyro=cross+cross.T
    I=np.eye(len(stiff)); O=np.zeros_like(I)
    # K0 - kappa K1 - kappa^2 M = 0.
    vals,vectors=eig(np.block([[O,I],[stiff,-gyro]]))
    mask=(vals.real>0)&(vals.real<1.5)&(abs(vals.imag)<1e-6)
    vals=vals[mask].real; vectors=vectors[:len(I),mask]
    vectors/=np.linalg.norm(vectors,axis=0)
    X,Z=pt["R"]/pt["re"],pt["z"]/pt["re"]
    tor=X**(m-1)*Z
    if template_fields is None:
        template_fields = (tor,-X**m,tor/pt["R"])
    mr,mz,mp = template_fields
    template=np.concatenate((mer*mr,mer*mz,az*mp))
    template/=np.linalg.norm(template)
    overlap=np.abs((template@U)@vectors)**2
    if return_mode:
        i = np.argmax(overlap)
        return vals[i], np.real_if_close(T@vectors[:,i]), float(overlap[i])
    rows=[]
    for i in np.argsort(-overlap)[:4]:
        k=vals[i]; u=vectors[:,i]
        # Natural gyro-scale residual, no division by the huge global norm of K0.
        residual=np.linalg.norm(stiff@u-k*(gyro@u)-k*k*u)/max(1e-12,k**2)
        rows.append(dict(kappa=float(k),overlap_sq=float(overlap[i]),residual=float(residual)))
    return dict(basis=degree,flux_enriched=flux,columns=len(s),retained=int(keep.sum()),
                kinetic_condition=float(s[0]/s[keep][-1]),candidates=rows)
