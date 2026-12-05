"""Independent high precision point chain-rule and local IVP checks.
G03 background coefficients are binary64 samples: no mp TOV claim.
Use original LD equations, reconstruct TOV derivatives in mp at each
point. Distinguish quadrature, background consistency and cancellation.
"""
import math
import mpmath as mp
import numpy as np
from compose_modes.lowfreq import low_coefficients
from compose_modes.polar import coefficients
from compose_modes.operators import C_KM

def m(v):
    return mp.mpf(str(v))
def mc(v):
    z=complex(v);return mp.mpc(str(z.real),str(z.imag))
def geom(q,R,closure):
    return tuple(m(v) for v in (q.r_km/R,q.m_geom_km/q.r_km,q.epsilon*R*R,q.pressure*R*R,
        q.Phi,q.chi_eq,q.chi_eq if closure=="equilibrated" else q.chi_frozen))
def data(t):
    x,u,e,p,phi,ce,chi=t
    H=e+p;B=1/(1-2*u);bl=mp.sqrt(B);A=mp.exp(2*phi)
    g=B*(u/x+4*mp.pi*x*p);L=B*(4*mp.pi*x*e-u/x)
    gp=8*mp.pi*B*p-g*g+g*L-(g-L)/x
    return x,u,e,p,phi,ce,chi,H,A,B,bl,g,L,gp
def low_h0(t,w,l,y):
    x,u,e,p,phi,ce,chi,H,A,B,bl,g,L,gp=data(t);n=mp.mpf((l-1)*(l+2))/2;J=l*(l+1)
    h,K,W,V=y;qm=u+4*mp.pi*x*x*p
    h0=(-(J*qm/2-w*w*x*x/(A*B))*h+(n-w*w*x*x/A-B*qm*(3*u-1+4*mp.pi*x*x*p))*K+
        8*mp.pi*x*x*H*(g/(x*bl)*W+w*w/A*V))/(n+3*u-4*mp.pi*x*x*e)
    return h0
def to_ld(t,w,l,Hc,y):
    x,u,e,p,phi,ce,chi,H,A,B,bl,g,L,gp=data(t)
    h0=low_h0(t,w,l,y);h,K,W,V=y
    X=H*mp.exp(phi)*(w*w/A*V+g/(x*bl)*W+h0/2)
    return mp.matrix([h,K,W,X/Hc])
def ld_ref(t,w,l,Hc,y):
    x,u,e,p,phi,ce,chi,H,A,B,bl,g,L,gp=data(t);J=l*(l+1);n=mp.mpf((l-1)*(l+2))/2
    h,K,W,Xs=y;X=Xs*Hc;qm=u+4*mp.pi*x*x*p
    h0=(8*mp.pi*x*x*mp.exp(-phi)*X-(J*qm/2-w*w*x*x/(A*B))*h+
        (n-w*w*x*x/A-B*qm*(3*u-1+4*mp.pi*x*x*p))*K)/(n+3*u+4*mp.pi*x*x*p)
    V=(mp.exp(phi)*X/H-g/x*A/bl*W-A*h0/2)/(w*w)
    f1=-(l+1+2*u*B+4*mp.pi*x*x*B*(p-e))*h+B*(h0+K-16*mp.pi*H*V)
    f2=h0+J*h/2-(l+1-x*g)*K-8*mp.pi*H*bl*W
    f3=-(l+1)*W+bl*(x*x*(mp.exp(-phi)*X/(H*chi)+h0/2+K)-J*V)
    grav=(gp-L*g-2*g/x)/bl
    f4=(-l*X+H*mp.exp(phi)*((1-x*g)*h0/2+(x*x*w*w/A+J/2)*h/2+
        (3*x*g-1)*K/2-J*g/x*V-(4*mp.pi*H*bl+w*w*bl/A-grav)*W))/Hc
    return mp.matrix([f1,f2,f3,f4]),h0,V
def low_ref(t,w,l,Hc,y):
    x,u,e,p,phi,ce,chi,H,A,B,bl,g,L,gp=data(t);J=l*(l+1)
    h,K,W,V=y;h0=low_h0(t,w,l,y)
    U=w*w/A*V+g/(x*bl)*W+h0/2
    # independent formulation B1--B4 in unscaled radial derivatives.
    b=g*(chi-ce)/(chi*ce)
    term=mp.mpc(0) if w==0 and ce==chi else A*b/(2*w*w)*(h0+2*g/(x*bl)*W)
    return mp.matrix([(L-g-(l+1)/x)*h+B/x*(h0+K-16*mp.pi*H*V),
        h0/x+J*h/(2*x)+(g-(l+1)/x)*K-8*mp.pi*H*bl*W/x,
        -(l+1)*W/x+bl*(x*(U/chi+h0/2+K)-J*V/x),
        (b+2*g-l/x)*V+term+x*h-bl*W/x])
def ascomplex(a):return np.array([complex(v) for v in a])
def point_probe(op,q,w,y,dps):
    with mp.workdps(dps):
        t=geom(q,op.R,op.closure);z=mp.matrix([mc(a) for a in y]);k=mc(w);Hc=m(op.Hc)
        x,u,e,p,phi,ce,chi,H,A,B,bl,g,L,gp=data(t)
        yl=to_ld(t,k,op.ell,Hc,z);r=low_ref(t,k,op.ell,Hc,z)
        fd,h0,V=ld_ref(t,k,op.ell,Hc,yl)
        # chain rule through exact TOV jet: chi_eq/chi derivatives not
        # needed by map, which depends only on equilibrium e,p,Phi,u.
        tprime=(1,4*mp.pi*x*e-u/x,-H*g/ce,-H*g,g,0,0)
        deriv=mp.matrix([mp.diff(lambda s: to_ld(tuple(a+s*b for a,b in zip(t,tprime)),k,op.ell,Hc,z+s*r)[i],0) for i in range(4)])
        chain=mp.norm(x*deriv-fd)/max(mp.norm(fd),mp.mpf("1e-80"))
        return dict(ld_state=ascomplex(yl),V=complex(V),H0=complex(h0),
            rhs=ascomplex(r)*float(x),chain_error=mp.nstr(chain,12),dps=dps,
            V_mp=mp.nstr(V,dps-5))
def local_ivp(op,w,y,a,b,steps,dps,chart):
    """RK4 with independent mp arithmetic and real G03 coefficients."""
    with mp.workdps(dps):
        k=mc(w);Hc=m(op.Hc);l=op.ell
        nodes=np.linspace(a,b,2*steps+1)
        qs=[geom(op.background.state_at_radius(float(x*op.R)),op.R,op.closure) for x in nodes]
        dt=(m(b)-m(a))/steps;u=mp.matrix([mc(v) for v in y])
        if chart=="ld":u=to_ld(qs[0],k,l,Hc,u)
        def fun(q,z):
            return ld_ref(q,k,l,Hc,z)[0]/q[0] if chart=="ld" else low_ref(q,k,l,Hc,z)
        for i in range(steps):
            t0,t1,t2=qs[2*i:2*i+3];k1=fun(t0,u);k2=fun(t1,u+dt*k1/2)
            k3=fun(t1,u+dt*k2/2);k4=fun(t2,u+dt*k3)
            u+=dt*(k1+2*k2+2*k3+k4)/6
        if chart=="ld":
            f,h0,V=ld_ref(qs[-1],k,l,Hc,u);u[3]=V
        return dict(state=ascomplex(u),mp_state=[mp.nstr(v,dps-5) for v in u],
            steps=steps,dps=dps,chart=chart,counted_rhs=4*steps,background_samples=len(qs))
