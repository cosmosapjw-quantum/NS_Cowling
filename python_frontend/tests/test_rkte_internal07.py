import numpy as np
from scipy.integrate import solve_ivp
from compose_eos.rkte_nonauto import GAMMA,sdirk2_step,cone_certificate,quasistatic_hessian
from compose_eos.rkte_cooling_propagator import RadialSystem,tridot,C
def test_open_nonauto():
    S=np.diag([-1.,2.]);R=lambda t:np.array([[1+t,.3*np.sin(t)],[.3*np.sin(t),2-t/2]])
    y0=np.array([1.,.1]);ref=solve_ivp(lambda t,y:-R(t)@S@y,(0,1),y0,rtol=1e-12,atol=1e-14,method='DOP853').y[:,-1]
    err=[]
    for n in [32,64,128]:
        z=(y0.copy(),);h=1/n
        for j in range(n):
            def solve(t):return lambda rhs,h:(np.linalg.solve(np.eye(2)+h*R(t)@S,rhs[0]),)
            _,z=sdirk2_step(z,solve((j+GAMMA)*h),solve((j+1)*h),h)
            sig,c=cone_certificate(S,R(j*h));assert sig>0 and c>=-1e-12
        err.append(np.linalg.norm(z[0]-ref))
    assert err[2]<err[1]/3.7 and err[1]<err[0]/3.7
def test_radial_stage():
    # Manufactured one-element quadrature; no stellar accuracy claim.
    q=np.zeros(1,dtype=[(k,float) for k in 'i g0 g1 g01 H11 H12 H22 n kg Kf Ke d1 d2 Q m0 m1 m01 nu DUe0 DUmu0 MUe MUmu margin_e margin_mu'.split()])
    for k,v in dict(g0=1,g1=1,g01=-1,H11=3,H22=4,H12=.7,n=1,kg=1,Kf=3,Ke=2.8,d1=.2,d2=.5,Q=-.2,m0=1,m1=1,m01=0,DUe0=1,DUmu0=.5,MUe=.01,MUmu=.02,margin_e=3,margin_mu=-2).items():q[k]=v
    m=np.zeros(2,dtype=[('Md',float),('Mo',float)]);m['Md']=1
    ker=np.array([(-100.,1e-20),(0.,.5)],dtype=[('margin',float),('slope',float)])
    o=RadialSystem(q,m,[ker,ker]);R=o.rates(.1);L=np.array([[R[0][0],R[1][0]],[R[1][0],R[2][0]]])
    D=np.array([[-1.,1.]]);B=D.T@o.k;A=np.diag(o.af[0])+np.diag(o.af[1],1)+np.diag(o.af[1],-1)
    Z=np.zeros((2,2));M=np.eye(2)/C**2;G=np.block([[Z,np.eye(2),Z],[-np.linalg.solve(M,A),Z,np.linalg.solve(M,B)],[L@B.T,Z,-L]])
    h=1e-6;state=(np.array([1.,2.]),np.array([.1,.2]),np.array([[.1,.5]]))
    a=o.stage(state,R,h);v=np.concatenate([x.ravel() for x in a]);ref=np.linalg.solve(np.eye(6)-h*G,np.concatenate([x.ravel() for x in state]))
    np.testing.assert_allclose(v,ref,rtol=2e-8,atol=2e-8)
