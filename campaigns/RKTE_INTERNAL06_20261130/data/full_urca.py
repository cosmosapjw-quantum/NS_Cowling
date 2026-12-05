"""Direct Urca at arbitrary momentum magnitudes in mean-field quasiparticle V-A model.
Eq. (A10)-(A12) of Alford et al., Universe 7 (2021) 399, no weak magnetism,
no spectral width, no pairing. Energies/momenta MeV, c=hbar=k_B=1 internally.
Energy windows truncated; resolve quadrature/cutoff before interpreting rate.
"""
import numpy as np
from scipy.special import expit
from numpy.polynomial.legendre import leggauss
from scipy.optimize import brentq
G=(1.1663787e-11*np.cos(np.deg2rad(13.04)))**2
HC=197.3269804; HB=6.582119569e-22; GA=1.26


def angle_weight(pn,pp,pl,k,en,ep,el,mn,mp,sign,order=4,constant=False):
    """(2k)^-1 integral dq of azimuth-averaged rescaled V-A trace.
    q=p_p+p_l=p_n-sign*kvec (sign=+ decay, - capture).
    E_n,p are kinetic, not vector-shifted, energies. Avoid k=0 divisions.
    """
    lo=np.maximum(abs(pn-k),abs(pp-pl)); hi=np.minimum(pn+k,pp+pl)
    width=np.maximum(hi-lo,0.); half=width/2; safe=np.where(k>0,k,1.)
    if constant:return (1+3*GA**2)*half/safe
    out=np.zeros_like(width);g,w=leggauss(order);xi=-sign
    for a,b in zip(g,w):
        q=np.maximum((lo+hi)/2+half*a,1e-100)
        pz=(q*q+pp*pp-pl*pl)/(2*q); lz=q-pz
        nz=(q*q+pn*pn-k*k)/(2*q); kz=xi*(q-nz)
        # Avoid cancellation in neutrino z component for k << p: formula using (q-pn)(q+pn).
        kz=xi*((q-pn)*(q+pn)+k*k)/(2*q)
        pt2=np.maximum(pp*pp-pz*pz,0.);nt2=np.maximum(k*k-kz*kz,0.)
        # products of Minkowski (+---) dots; equivalent with (-+++) when both dots change sign;
        # use +--- in trace convention, including the mass term.
        lp=el*ep-(q*q-pl*pl-pp*pp)/2
        kn=k*en-(nz*kz-xi*nt2)
        ln=el*en-lz*nz;pk=ep*k-pz*kz;lk=el*k-lz*kz
        tr=(1+GA)**2*lp*kn+(1-GA)**2*(ln*pk+xi*pt2*nt2/2)+(GA*GA-1)*mn*mp*lk
        out+=b*tr/(en*ep*el*safe)
    return out*half/(2*safe)


def quadrature(T,masses,mustar,eta,sign,order=8,cutoff=40.,constant=False):
    """Return phase integrals [rate/(G/(4pi^5)*T^5), emissivity/(G/(4pi^5)*T^6)] in MeV^3.
    Occupancy transformed to f(u) f(v) f(b), neutrino z=u+v+b+sign eta.
    Exact momentum geometry, no Fermi DOS replacement. Tensor Gauss panels.
    """
    T=float(T);m=np.asarray(masses,float);mu=np.asarray(mustar,float)
    if T<=0 or np.any(m<=0) or np.any(mu<=0) or sign not in (-1,1):raise ValueError('invalid state')
    edges=np.unique(np.r_[-cutoff,[-32,-24,-16,-12,-8,-4,-2,0,2,4,8,12,16,24,32],cutoff]);edges=edges[(edges>=-cutoff)&(edges<=cutoff)]
    x,w=leggauss(order);a=((edges[:-1,None]+edges[1:,None])/2+(edges[1:,None]-edges[:-1,None])*x/2).ravel();wa=((edges[1:,None]-edges[:-1,None])*w/2).ravel()*expit(-a)
    V,B=np.meshgrid(a,a,indexing='ij');W=wa[:,None]*wa[None,:];ep=mu[1]-sign*T*V;el=mu[2]-sign*T*B
    pp=np.sqrt(np.maximum((ep-m[1])*(ep+m[1]),0.));pl=np.sqrt(np.maximum((el-m[2])*(el+m[2]),0.))
    good=(ep>m[1])&(el>m[2]);res=np.zeros(2);neg=0.
    for u,wu in zip(a,wa):
        en=mu[0]+sign*T*u
        if en<=m[0]:continue
        pn=np.sqrt((en-m[0])*(en+m[0]));z=u+V+B+sign*eta;valid=good&(z>0)
        if not valid.any():continue
        k=T*z[valid]; ang=angle_weight(pn,pp[valid],pl[valid],k,en,ep[valid],el[valid],m[0],m[1],sign,constant=constant)
        if np.min(ang)<-1e-9:raise ArithmeticError('negative matrix element')
        v=wu*W[valid]*en*ep[valid]*el[valid]*z[valid]**2*np.maximum(ang,0)
        res+=np.array([np.sum(v),np.sum(v*z[valid])])
    return res


def rates(T,masses,mustar,eta,**kwargs):
    a=quadrature(T,masses,mustar,eta,1,**kwargs);b=quadrature(T,masses,mustar,eta,-1,**kwargs)
    pref=G/(4*np.pi**5)*T**5/(HC**3*HB)
    return np.array([a[0]*pref,b[0]*pref,(a[1]+b[1])*pref*T])
