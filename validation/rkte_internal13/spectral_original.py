"""Energy-resolved direct-Urca emission and inverse collision coefficient.
Inherited mean-field V-A trace, normal quasiparticles; no MU, pairing,
weak magnetism, scattering or antilepton capture. T,E in MeV.
j and chi are per occupied phase-space state per proper second.
"""
import numpy as np
from scipy.special import expit
from .rkte_urca_full import angle_weight,G,HC,HB
from .rkte_multilepton import gauss
CK=299792.458

def panels(cutoff):
    return np.unique(np.clip(np.r_[-cutoff,-32,-24,-16,-12,-8,-4,-2,0,2,4,8,12,16,24,32,cutoff],-cutoff,cutoff))
def nodes(edges,order):
    x,w=gauss(order)
    a,b=edges[..., :-1,None],edges[...,1:,None]
    return ((a+b)/2+(b-a)/2*x).reshape(edges.shape[:-1]+(-1,)),((b-a)/2*w).reshape(edges.shape[:-1]+(-1,))

def spectral(T,masses,mustar,affinity,energy,sign,order=4,cutoff=48.,inverse_check=False):
    if T<=0 or energy<=0 or sign not in (-1,1):raise ValueError("bad spectral state")
    m=np.array(masses,float);mu=np.array(mustar,float);z=energy/T;eta=affinity/T
    e=panels(cutoff);u,wu=nodes(e,order)
    # Split the remaining v integral at all breakpoints of both v and b=z-u-v-sign eta.
    shift=z-u-sign*eta
    ed=np.sort(np.concatenate([np.broadcast_to(e,(len(u),len(e))),np.clip(shift[:,None]-e,-cutoff,cutoff)],axis=1),axis=1)
    v,wv=nodes(ed,order);b=shift[:,None]-v
    en=np.broadcast_to(mu[0]+sign*T*u[:,None],v.shape);ep=mu[1]-sign*T*v;el=mu[2]-sign*T*b
    ok=(en>m[0])&(ep>m[1])&(el>m[2])&(abs(b)<=cutoff)
    if not np.any(ok):return 0.,0.,0.
    pn=np.sqrt((en[ok]-m[0])*(en[ok]+m[0]));pp=np.sqrt((ep[ok]-m[1])*(ep[ok]+m[1]));pl=np.sqrt((el[ok]-m[2])*(el[ok]+m[2]))
    ang=angle_weight(pn,pp,pl,np.full_like(pn,energy),en[ok],ep[ok],el[ok],m[0],m[1],sign,order=4)
    if np.min(ang)<-1e-9:raise ArithmeticError('negative trace')
    weights=(wu[:,None]*wv)[ok]*en[ok]*ep[ok]*el[ok]*np.maximum(ang,0)
    us=np.broadcast_to(u[:,None],v.shape)[ok];vs=v[ok];bs=b[ok]
    # j = (dGamma/dE)/g(E); g(E)=E^2/(2*pi^2*(hbar c)^3), one helicity.
    pref=G*T**2/(2*np.pi**3*HB)
    j=float(pref*np.dot(weights,expit(-us)*expit(-vs)*expit(-bs)))
    chi=float(j*np.exp(z-sign*eta))
    err=0.
    if inverse_check:
        direct=float(pref*np.dot(weights,expit(us)*expit(vs)*expit(bs)))
        err=abs(chi-direct)/max(abs(chi),abs(direct),1e-250)
    return j,chi,err

def phase_density(E):return np.asarray(E)**2/(2*np.pi**2*HC**3)

def segment(f,j,chi,length):
    """Exact constant-coefficient transfer along proper path [km]."""
    k=j+chi
    eq=np.divide(j,k,out=np.zeros_like(k),where=k>0)
    a=-np.expm1(-k*length/CK)
    return f+a*(eq-f)

def ray_shells(x,geom,j,chi,b2):
    """x=r exp(-nu) edges, geom=dr/dx/sqrt(B) at shell representative.
    Coefficients at fixed E_inf, shape (shell,...). Both directions,
    vacuum incoming boundary, tangent continuation. Return escaping
    occupancy and per-shell net occupation increment.
    """
    s=np.sqrt(np.maximum(np.asarray(x)**2-b2,0.));length=np.diff(s)*geom
    f=np.zeros_like(j[0]);net=np.zeros_like(j)
    for i in range(len(geom)-1,-1,-1):
        y=segment(f,j[i],chi[i],length[i]);net[i]+=y-f;f=y
    for i in range(len(geom)):
        y=segment(f,j[i],chi[i],length[i]);net[i]+=y-f;f=y
    return f,net

def mobility(omega,j,chi,E,w,T,escape):
    """Linear fixed-T equilibrium bath closure, not vacuum steady state.
    j,chi at thermodynamic beta equilibrium. w energy quadrature weights.
    Positive Stieltjes-type relaxation correction; escape in proper s^-1.
    """
    k=np.asarray(j)+np.asarray(chi);f=expit(-np.asarray(E)/T)
    base=np.asarray(w)*phase_density(E)*k*f*(1-f)/T
    z=1j*omega
    factor=np.divide(z+escape,z+escape+k,out=np.zeros_like(k,dtype=complex),where=abs(z+escape+k)>0)
    return np.sum(base*factor),np.sum(base)
