"""Research-only local polar solid block, Krueger--Sotani (2025) Appendix A.

Unstrained single-current barotrope, dimensionless G07 variables.
No certified interface spectrum; elastic stresses not strain amplitudes.
The two extra solid degrees of freedom make the zero-mu chart singular:
use G07/G12 fluid algebraic reduction at mu=0, not a tiny shear floor.
"""
import math
import numpy as np
from .polar import need

def polar_solid_block(l,w,q,ratio,y):
    """x*d/dx, X and T1, H2; T2=ratio*y[5], X unscaled by Hc.

    q=G07 dimensionless (x,m/r,e,p,Phi,Lambda,g/x,g',Lambda_x,chi).
    y=(H1,K,H0,W,V,T2/ratio), mu=ratio*(e+p).
    Eq.(40) determines the *total* normal traction combination
    x^2 exp(-Phi) X+T1, not X separately.
    """
    x,u,e,p,phi,la,gx,gp,L,chi=q; H=e+p
    need(type(l) is int and l>=2 and 0<x<1 and H>0 and chi>0 and 0<ratio<1 and chi+4*ratio/3<=1,"polar solid domain")
    y=np.asarray(y,complex);need(y.shape[0]==6 and np.isfinite(y).all(),"polar solid state")
    H1,K,H0,W,V,t=y
    A=math.exp(2*phi);B=math.exp(2*la);bl=math.exp(la);g=x*gx
    n=(l-1)*(l+2)/2;J=l*(l+1);mu=ratio*H;T2=ratio*t;qm=u+4*math.pi*x*x*p
    H2=H0+32*math.pi*mu*V
    rhs=(2*u+qm+n)*H0+16*math.pi/B*T2+((n+1)*qm-w*w*x*x/(A*B))*H1-(n-w*w*x*x/A-B*qm*(2*u+qm-1))*K
    S=W/bl-x*x*K/2+(n+1)*V
    X=(rhs+32*math.pi*mu*S)/(8*math.pi*x*x*math.exp(-phi)*(1+4*ratio/(3*chi)))
    T1=4*mu*(x*x*math.exp(-phi)*X/(3*H*chi)-S)
    f1=(x*(L-g)-l-1)*H1+B*(H2+K-16*math.pi*H*V)
    f2=H2+(n+1)*H1+(x*g-l-1)*K-8*math.pi*H*bl*W
    f0=f2-x*x*w*w/A*H1-(x*g+l-1)*H0-(x*g+1)*H2+l*K-16*math.pi*T2
    fW=-(l+1)*W+bl*(x*x*(math.exp(-phi)*X/(H*chi)+H2/2+K)-J*V)
    fV=t/H+bl*W+(2-l)*V
    fT=(-x*x*B*H*H0/2+x*x*B*math.exp(-phi)*X-B*T1/2+
         (x*(L-g)-l-1)*T2+(2*n*mu*B-x*x*B/A*w*w*H)*V-x*bl*H*g*W)/ratio
    return np.array([f1,f2,f0,fW,fV,fT]),X,T1,H2
