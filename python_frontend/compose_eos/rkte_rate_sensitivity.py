"""Positive, local subthermal rate diagnostics for cold npe-mu backgrounds.
Pairing: Haensel et al. A&A 357, 1157 (2000), Eqs 41,51;
A&A 372, 130 (2001), Eqs 24,34 (neutron branch only).
Logistic momentum margin is a diagnostic, NOT a finite-T phase-space rate.
Temperatures and margins in MeV, mobility in (MeV s)^-1.
"""
import numpy as np
from scipy.special import expit

def proton_reduction(T, Tc):
    T=np.asarray(T,dtype=float)
    if not np.all(np.isfinite(T)) or np.any(T<=0) or not np.isfinite(Tc) or Tc<0: raise ValueError('invalid temperatures')
    if Tc==0: return np.ones_like(T),np.ones_like(T)
    tau=np.minimum(T/Tc,1.)
    v=np.sqrt(1-tau)*(1.456-.157/np.sqrt(tau)+1.764/tau)
    a=.1863+np.hypot(.8137,.1310*v); b=.1863+np.hypot(.8137,.1437*v)
    du=(.2787+np.hypot(.7213,.1564*v))**3.5*np.exp(2.9965-np.hypot(2.9965,v))
    mu=(a**5.5+b**3.5)/2*np.exp(3.245-np.hypot(3.245,v))
    return du,mu

def mobilities(q,Tinf,width=0.,Tc=0.):
    if not np.isfinite(Tinf) or Tinf<=0 or not np.isfinite(width) or width<0: raise ValueError('invalid rate parameters')
    T=Tinf*np.exp(-q['nu']); theta=Tinf/.1
    d,m=proton_reduction(T,Tc)
    if width==0: e,mu=q['DUe'],q['DUmu']
    else:
        e=q['DUe0']*expit(q['margin_e']/(width*T)); mu=q['DUmu0']*expit(q['margin_mu']/(width*T))
    return np.stack([e*theta**4*d,mu*theta**4*d,q['MUe']*theta**6*m,q['MUmu']*theta**6*m],axis=-1)

def modulus(q,sigma,rates):
    """Positive-real response with scale-safe 2x2 analytic inverse.
    sigma [s^-1] at infinity. True absent degrees stay absent.
    No numerical rank cutoff; determinant uses sums of nonnegative terms.
    """
    if not np.isfinite(sigma) or sigma<=0: raise ValueError('positive real sigma required')
    if np.any(~np.isfinite(rates)) or np.any(rates<0): raise ValueError('nonnegative finite rates required')
    me=rates[:,0]+rates[:,2];mm=rates[:,1]+rates[:,3];z=sigma*np.exp(-q['nu'])
    # Divide by a local common rate scale; avoid product of tiny rates.
    scl=np.maximum.reduce([z,me*q['H11'],mm*q['H22']]);z=z/scl;me=me/scl;mm=mm/scl
    h1=q['H11'];h2=q['H22'];h12=q['H12'];d1=q['d1'];d2=q['d2']
    det=z*z+z*(me*h1+mm*h2)+me*mm*(h1*h2-h12*h12)
    x=me*(z*d1+mm*(h2*d1-h12*d2))/det
    y=mm*(z*d2+me*(h1*d2-h12*d1))/det
    return q['Kf']-q['n']*(d1*x+d2*y)
