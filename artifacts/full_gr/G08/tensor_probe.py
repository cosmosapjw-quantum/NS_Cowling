"""Independent G04 axial metric and matter tensor probes.
Local RK4 reconstructs derivatives of h0,h1 from master evolution,
not from the first-order metric identities tested by this audit.
"""
import math
import numpy as np
from numpy.polynomial.legendre import Legendre
from compose_modes.operators import Jet,spherical_metric_jet,tensor_residual,orthonormal,KAPPA,C_KM

def axial_harmonic(ell,theta):
    p=Legendre.basis(ell).deriv()
    a,b=math.cos(theta),math.sin(theta)
    S=(1-a*a)*p(a)
    Sa=-2*a*p(a)+(1-a*a)*p.deriv()(a)
    Saa=-2*p(a)-4*a*p.deriv()(a)+(1-a*a)*p.deriv(2)(a)
    return S,-b*Sa,b*b*Saa-a*Sa

def jets(ell,theta,s,amps,first,second):
    h=np.zeros((4,4),complex);dh=np.zeros((4,4,4),complex);dd=np.zeros((4,4,4,4),complex)
    Y,Y1,Y2=axial_harmonic(ell,theta)
    for k,(i,j) in enumerate(((0,3),(1,3))):
        a,ar,arr=amps[k],first[k],second[k]
        for m,n in ((i,j),(j,i)):
            h[m,n]=a*Y
            dh[:,m,n]=[s*a*Y,ar*Y,a*Y1,0]
            dd[:,:,m,n]=[[s*s*a*Y,s*ar*Y,s*a*Y1,0],
                [s*ar*Y,arr*Y,ar*Y1,0],[s*a*Y1,ar*Y1,a*Y2,0],[0,0,0,0]]
    return Jet(h,dh,dd)

def evaluate(q,jet,theta,du,native):
    met=spherical_metric_jet(q,theta);g=met.value
    u=np.array([math.exp(-q.Phi),0.,0.,0.]);ul=g@u
    H=q.epsilon+q.pressure;dl=jet.value@u+g@du
    T=H*np.outer(ul,ul)+q.pressure*g
    dt=H*(np.outer(dl,ul)+np.outer(ul,dl))+q.pressure*jet.value
    out=tensor_residual(met,jet,T,dt,native=native)
    E=orthonormal(out["delta_E"],g);dG=orthonormal(out["delta_G"],g)
    dT=orthonormal(KAPPA*dt,g)
    # Vacuum residual normalized to metric perturbation / r^2, not to
    # the vanishing Einstein RHS. Interior same norm prevents blowup.
    hn=np.max(abs(orthonormal(jet.value,g)))/q.r_km**2
    scale=max(float(np.max(abs(dT))),float(hn),1e-300)
    return dict(relative=float(np.max(abs(E))/scale),absolute=float(np.max(abs(E))),
        covariant_velocity=float(abs(dl[3])),normalization=float(abs(2*ul@du+u@jet.value@u)),
        component=str(np.unravel_index(np.argmax(abs(E)),E.shape)))

def probe(op,omega,x,state,native,*,step=4e-4,theta=1.1,mutation=None):
    R=op.R;w=complex(omega)*R/C_KM;s=-1j*w/R
    def rhs(x,y):
        c=op.coeff(x)
        if mutation=="EPSILON_PRESSURE_SWAP":
            q=op.q(x);c[1]+=math.exp(2*q.Phi)*8*math.pi*(q.pressure-q.epsilon)*R**2
        elif mutation=="MASS_FACTOR":
            q=op.q(x);c[1]-=math.exp(2*q.Phi)*6*q.m_geom_km/q.r_km/x**2
        elif mutation=="TORTOISE_INVERSE":
            c[0]=1/c[0]
        return op.rhs(x,omega,y,coeff=c)
    def rk(x,y,h):
        k1=rhs(x,y);k2=rhs(x+h/2,y+h*k1/2);k3=rhs(x+h/2,y+h*k2/2);k4=rhs(x+h,y+h*k3)
        return y+h*(k1+2*k2+2*k3+k4)/6
    vals=[]
    for i in (-2,-1,0,1,2):
        y=np.asarray(state,complex).copy()
        sg=1 if i>0 else -1
        for j in range(abs(i)):y=rk(x+sg*j*step,y,sg*step)
        v=op.reconstruct(x+i*step,omega,y)
        vals.append([v["h0"],v["h1"]])
    a=np.array(vals);h=step*R
    first=(a[0]-8*a[1]+8*a[3]-a[4])/(12*h)
    second=(-a[0]+16*a[1]-30*a[2]+16*a[3]-a[4])/(12*h*h)
    jet=jets(op.ell,theta,s,a[2],first,second)
    q=op.q(x)
    met=spherical_metric_jet(q,theta)
    u=np.array([math.exp(-q.Phi),0.,0.,0.])
    du=-np.linalg.solve(met.value,jet.value@u)
    if mutation=="ZERO_CONTRAVARIANT":du*=0
    out=evaluate(q,jet,theta,du,native)
    v=op.reconstruct(x,omega,state)
    expected=np.array([v["h0_prime"],v["h1_prime"]])
    out["metric_derivative_relative"]=float(np.linalg.norm(first-expected)/max(np.linalg.norm(expected),1e-300))
    return out

def stationary_probe(op,row,native,*,theta=1.1):
    x=row["x"];r=x*op.R;q=op.q(x);f=row["drag"];fp=row["drag_x"]/op.R;fpp=row["drag_xx"]/op.R**2
    jet=jets(op.ell,theta,0j,[-r*r*f,0],[-2*r*f-r*r*fp,0],[-2*f-4*r*fp-r*r*fpp,0])
    dp=Legendre.basis(op.ell).deriv()(math.cos(theta))
    du=np.array([0.,0.,0.,math.exp(-q.Phi)*row["Omega"]*dp])
    return evaluate(q,jet,theta,du,native)

def jump(op,omega,j):
    x=j["x"];a=op.reconstruct(x,omega,j["inner"],side="interior" if x==1. else "high")
    b=op.reconstruct(x,omega,j["outer"],side="exterior" if x==1. else "low")
    return dict(x=x,master=j["relative"],
        metric_jump=float(max(abs(a[k]-b[k]) for k in ("h0","h1","h0_prime","extrinsic_tA"))/
                          max(abs(a["h0"]),abs(a["h1"]),abs(a["h0_prime"]),1e-300)),
        h1_prime_jump=abs(a["h1_prime"]-b["h1_prime"]),
        potential_jump=op.axial_potential(x*op.R,side="exterior" if x==1. else "low")-
                       op.axial_potential(x*op.R,side="interior" if x==1. else "high"))
