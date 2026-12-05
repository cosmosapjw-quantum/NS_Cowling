"""Two internal coordinates in local proper-time units. K=Kf+g^T(sI+L)^-1 B."""
import numpy as np
def coefficients(L,B,g):
    L=np.asarray(L,float);B=np.asarray(B,float);g=np.asarray(g,float)
    if L.shape!=(2,2) or B.shape!=(2,) or g.shape!=(2,) or not all(np.all(np.isfinite(x)) for x in (L,B,g)):
        raise ValueError('finite 2-state real system required')
    t=np.trace(L);d=np.linalg.det(L)
    if t<=0 or d<=0:raise ValueError('L not Hurwitz in xdot=-Lx')
    U=-np.linalg.solve(L,B)
    return t,d,g@U,g@((t*np.eye(2)-L)@U)
def diagnostic(L,B,g):
    t,d,a,b=coefficients(L,B,g);p=np.linalg.eigvals(L)
    r=dict(trace=float(t),det=float(d),a=float(a),b=float(b),at_minus_b=float(a*t-b),positive_real=bool(b>=0 and a*t-b>=0),strict_boundary=bool(b>0 and a*t-b>0),rates=[[float(x.real),float(x.imag)] for x in p],high_frequency_coefficient=float(a),zero_frequency_viscosity=float(b/d))
    if np.max(abs(p.imag))<1e-13*max(abs(p)) and abs(p[0]-p[1])>1e-12*max(abs(p)):
        l1,l2=sorted(p.real);w1=(b-a*l1)/(l2-l1);w2=(a*l2-b)/(l2-l1)
        r.update(weights=[float(w1),float(w2)],stieltjes=bool(min(w1,w2)>=0))
    else:r.update(weights=None,stieltjes=None)
    return r
def impedance(L,B,g,s):
    t,d,a,b=coefficients(L,B,g);s=np.asarray(s,complex)
    return (a*s+b)/(s*s+t*s+d)
def closed_matrix(M,A0,L,B,g):
    L=np.asarray(L,float);B=np.asarray(B,float);g=np.asarray(g,float);U=-np.linalg.solve(L,B)
    return np.block([[np.zeros((1,1)),np.ones((1,1)),np.zeros((1,2))],[np.array([[-A0/M]]),np.zeros((1,1)),-g[None,:]/M],[np.zeros((2,1)),U[:,None],-L]])
