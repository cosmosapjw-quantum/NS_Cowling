"""Independent tensor/matter probe of the LD85 differential chart.
Metric/displacement jets are constructed from local evolved profiles;
not from the reduced Einstein residual identities.
"""
import math
import numpy as np
from numpy.polynomial.legendre import Legendre
from compose_modes.operators import (Jet,spherical_metric_jet,matter_perturbation_map,
    tensor_residual,orthonormal,KAPPA,C_KM,varied_current_divergence)

def sample_local(op,omega,r,y,step):
    """Local fourth-order independent integration over r±2 step."""
    b=op.background
    def rhs(r,y):
        q=b.state_at_radius(float(r))
        return op.bulk(q,omega,y)["rhs"]
    def rk(r,y,h):
        k1=rhs(r,y);k2=rhs(r+h/2,y+h*k1/2)
        k3=rhs(r+h/2,y+h*k2/2);k4=rhs(r+h,y+h*k3)
        return y+h*(k1+2*k2+2*k3+k4)/6
    out=[]
    for i in (-2,-1,0,1,2):
        z=np.asarray(y,dtype=complex)
        for k in range(abs(i)):
            s=1 if i>0 else -1
            z=rk(r+s*k*step,z,s*step)
        q=b.state_at_radius(float(r+i*step))
        out.append((q,z,op.bulk(q,omega,z)))
    return out

def differentiate(a,step):
    return (a[2],(a[0]-8*a[1]+8*a[3]-a[4])/(12*step),
        (-a[0]+16*a[1]-30*a[2]+16*a[3]-a[4])/(12*step*step))

def harmonic(ell,theta):
    cs=math.cos(theta);sn=math.sin(theta);p=Legendre.basis(ell)
    Y=p(cs);Y1=-sn*p.deriv()(cs);Y2=-cs*p.deriv()(cs)+sn*sn*p.deriv(2)(cs)
    return float(Y),float(Y1),float(Y2)

def probe(op,omega,r,y,native,*,theta=1.1,step_fraction=2e-4,mutation=None):
    R=op.R;ell=op.ell;step=R*step_fraction
    rows=sample_local(op,omega,r,y,step)
    w=complex(omega)/C_KM;s=-1j*w
    vals=[];disp=[];pressure=[];energy=[]
    for q,z,v in rows:
        x=q.r_km/R;H0=v["H0"];V=v["V"]
        if mutation=="H0_SIGN":H0=-H0
        fac=x**ell
        vals.append(np.array([-math.exp(2*q.Phi)*fac*H0,
           -s*q.r_km*fac*z[0],-math.exp(2*q.Lambda)*fac*H0,
           -q.r_km**2*fac*z[1]]))
        u=R*x**(ell-1)*math.exp(-q.Lambda)*z[2]
        t=-x**(ell-2)*V
        disp.append(np.array([u,t]))
        D=v["DeltaP"];dp=D-q.dP_dr*u
        de=D/op.chi(q)-q.de_dr*u
        pressure.append(dp);energy.append(de)
    a,ap,app=differentiate(vals,step)
    uv,uvp,_=differentiate(disp,step)
    dp,dpp,_=differentiate(pressure,step)
    de,_,_=differentiate(energy,step)
    q=rows[2][0];z=rows[2][1];rec=rows[2][2]
    Y,Y1,Y2=harmonic(ell,theta);sn=math.sin(theta);cs=math.cos(theta)
    h=np.zeros((4,4),complex);dh=np.zeros((4,4,4),complex);dd=np.zeros((4,4,4,4),complex)
    for k,(i,j) in enumerate(((0,0),(0,1),(1,1),(2,2),(3,3))):
        fac=1 if i!=3 else sn*sn
        dy=0 if i!=3 else 2*sn*cs
        ddy=0 if i!=3 else 2*(cs*cs-sn*sn)
        k=min(k,3)
        ang=fac*Y;ang1=fac*Y1+dy*Y;ang2=fac*Y2+2*dy*Y1+ddy*Y
        for i,j in {(i,j),(j,i)}:
            h[i,j]=a[k]*ang
            dh[:,i,j]=[s*a[k]*ang,ap[k]*ang,a[k]*ang1,0]
            dd[:,:,i,j]=[[s*s*a[k]*ang,s*ap[k]*ang,s*a[k]*ang1,0],
                [s*ap[k]*ang,app[k]*ang,ap[k]*ang1,0],
                [s*a[k]*ang1,ap[k]*ang1,a[k]*ang2,0],[0,0,0,0]]
    met=spherical_metric_jet(q,theta);jet=Jet(h,dh,dd)
    xi=np.array([0.,uv[0]*Y,uv[1]*Y1,0.],complex)
    dx=np.zeros((4,4),complex);dx[0]=s*xi
    dx[1,1]=uvp[0]*Y;dx[1,2]=uvp[1]*Y1
    dx[2,1]=uv[0]*Y1;dx[2,2]=uv[1]*Y2
    uu=np.array([math.exp(-q.Phi),0.,0.,0.]);duu=np.zeros((4,4));duu[1,0]=-q.dPhi_dr*uu[0]
    gr=lambda a:np.array([0.,a,0.,0.])
    mapped=matter_perturbation_map(met,jet,uu,duu,q.n,q.epsilon,q.pressure,
         (q.epsilon+q.pressure)*op.chi(q),gr(q.dn_dr),gr(q.de_dr),gr(q.dP_dr),xi,dx)
    v=tensor_residual(met,jet,mapped["T"],mapped["delta_T"],native=native)
    g=met.value
    res=np.max(abs(orthonormal(v["delta_E"],g)))
    scale=max(np.max(abs(orthonormal(v["delta_G"],g))),KAPPA*np.max(abs(orthonormal(mapped["delta_T"],g))),1e-300)
    dp_error=abs(mapped["delta_pressure"]-dp*Y)/max(abs(dp*Y),abs(rec["DeltaP"]*Y),1e-30)
    de_error=abs(mapped["delta_epsilon"]-de*Y)/max(abs(de*Y),1e-30)
    # Euler check independent of reduced X differential equation.
    # delta a_r = (1/2)(x^ell H0)' + s^2*(B xi^r - r*x^ell*H1)/A.
    a00=-a[0]/math.exp(2*q.Phi)
    a00p=(-ap[0]+2*q.dPhi_dr*a[0])/math.exp(2*q.Phi)
    H=q.epsilon+q.pressure
    euler=dpp+q.dPhi_dr*(de+dp)+H*(a00p/2+s*s*(math.exp(2*q.Lambda)*uv[0]-r*(r/R)**ell*z[0])*math.exp(-2*q.Phi))
    escale=max(abs(dpp),abs(q.dPhi_dr*(de+dp)),abs(H*a00p/2),abs(H*s*s*math.exp(2*(q.Lambda-q.Phi))*uv[0]),1e-30)
    return dict(tensor_relative=float(res/scale),tensor_absolute=float(res),
        pressure_relative=float(dp_error),energy_relative=float(de_error),
        radial_euler_relative=float(abs(euler)/escale),step_fraction=step_fraction,
        max_tensor_component=np.unravel_index(np.argmax(abs(orthonormal(v["delta_E"],g))),(4,4)).__str__(),
        normalization=float(abs(mapped["normalization_residual"])))
