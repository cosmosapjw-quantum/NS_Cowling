"""Independent embedded-hypersurface pullback. No LD jump equations used."""
import numpy as np
import math
from numpy.polynomial.legendre import Legendre
from compose_modes.interfaces import _h0_prime, geometry_trace

def numerical_trace(op,q,omega,y,eta,*,theta=1.1,step=1e-4):
    # All metric jets in x=r/R, t=ct/R. Use Taylor extension on the
    # SAME side of the background, so no finite difference through a jump.
    x=q.r_km/op.R;w=op.frequency(omega);s=-1j*w;R=op.R
    A=math.exp(2*q.Phi);B=math.exp(2*q.Lambda);g=R*q.dPhi_dr;L=R*q.dLambda_dr
    gp=R**2*q.d2Phi_dr2
    v,H0p=_h0_prime(op,q,omega,y)
    a=x**op.ell*v["H0"];k=x**op.ell*y[1]
    ap=x**op.ell*H0p+op.ell*a/x
    kp=x**op.ell*v["rhs"][1]*R+op.ell*k/x
    Htx=1j*w*x**(op.ell+1)*y[0]
    Htxp=1j*w*x**(op.ell+1)*(v["rhs"][0]*R+(op.ell+1)*y[0]/x)
    cs=math.cos(theta);sn=math.sin(theta);p=Legendre.basis(op.ell)
    Y=p(cs);Y1=-sn*p.deriv()(cs);Y2=-cs*p.deriv()(cs)+sn*sn*p.deriv(2)(cs)
    def pull(alpha):
        dx=alpha*eta*Y;r=x+dx
        Ar=A*(1+2*g*dx+(gp+2*g*g)*dx*dx);Br=B*(1+2*L*dx)
        Arp=A*(2*g+2*(gp+2*g*g)*dx);Brp=2*B*L
        h=np.diag([-Ar,Br,r*r,r*r*sn*sn]).astype(complex)
        D=np.zeros((4,4,4),complex);D[1]=np.diag([-Arp,Brp,2*r,2*r*sn*sn]);D[2,3,3]=2*r*r*sn*cs
        # h_ab perturbations and their one-sided radial slopes.
        h0=np.array([-A*a,Htx,-B*a,-x*x*k])
        h1=np.array([-A*(ap+2*g*a),Htxp,-B*(ap+2*L*a),-x*x*kp-2*x*k])
        for i,j,k0 in ((0,0,0),(0,1,1),(1,1,2),(2,2,3),(3,3,3)):
            f=sn*sn if i==3 else 1.;fp=2*sn*cs if i==3 else 0.
            for m,n in {(i,j),(j,i)}:
                zz=h0[k0]+dx*h1[k0]
                h[m,n]+=alpha*zz*f*Y
                D[0,m,n]+=alpha*s*zz*f*Y
                D[1,m,n]+=alpha*h1[k0]*f*Y
                D[2,m,n]+=alpha*zz*(f*Y1+fp*Y)
        inv=np.linalg.inv(h)
        conn=np.empty((4,4,4),complex)
        for i in range(4):
            for j in range(4):
                conn[:,i,j]=inv@(D[i,:,j]+D[j,:,i]-D[:,i,j])/2
        T=np.eye(4,dtype=complex)[:,[0,2,3]]
        T[1]=alpha*eta*np.array([s*Y,Y1,0])
        acc=np.zeros((3,3),complex);acc[0,0]=alpha*s*s*eta*Y
        acc[0,1]=acc[1,0]=alpha*s*eta*Y1;acc[1,1]=alpha*eta*Y2
        normal=np.array([-alpha*s*eta*Y,1.,-alpha*eta*Y1,0.],complex)
        normal/=np.sqrt(normal@inv@normal)
        K=-np.einsum("m,mij,ia,jb->ab",normal,conn,T,T)-normal[1]*acc
        Q=T.T@h@T
        return np.array([Q[0,0],Q[1,1],Q[2,2]/sn**2,K[0,0],K[0,1],K[1,1],K[2,2]/sn**2])
    val=(pull(step)-pull(-step))/(2*step)
    ref=geometry_trace(op,q,omega,y,eta,theta)
    a=np.concatenate([ref["induced"],ref["extrinsic"]])
    return dict(numerical=val,analytic=a,relative=float(np.linalg.norm(val-a)/max(np.linalg.norm(a),1e-15)))
