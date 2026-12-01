"""Static GR pulsation and transported baryon-label projection.
Finite-inertia model: instantaneous mass Hessian and kinetic metric on a prescribed
quasi-static sequence. Radiation stress/flux perturbations and background velocity
terms beyond the kinetic metric are not included.
r,m,a km; local T in MeV; time in seconds at infinity.
"""
import numpy as np
from scipy.integrate import solve_ivp,cumulative_trapezoid
from scipy.interpolate import PchipInterpolator
from scipy.linalg import eigh
from numpy.polynomial.legendre import leggauss,legval,legder
from compose_eos.rkte_lagrangian_star import CONV,MN,MSKM
CK=299792.458

def background(eos,nc,x,s,Y,mb=2.1,rtol=8e-10):
    A=mb*MSKM;sf=PchipInterpolator(x,s);yf=PchipInterpolator(x,Y)
    def internal(a):
        u=np.clip(a/A,0.,1.);return float(sf(u)),float(yf(u))
    r0=1e-5;s0,y0=internal(0.);e,p,*_=eos.scalar(nc,s0,y0)
    z0=[4*np.pi*r0**3*nc*e*CONV/3,p**.25,4*np.pi*r0**3*nc*MN*CONV/3,0.]
    def rhs(r,z):
        m,w,a,nu=z;B=1-2*m/r;p=max(w,0.)**4;v=(m+4*np.pi*r**3*p*CONV)/(r*r*B)
        if w<=0:return [0.,-eos.evac*eos.nmin/eos.pmin**.75*v/4,0.,v]
        S,Y=internal(a);n=eos.density(p,S,Y);e,*_=eos.scalar(n,S,Y)
        return [4*np.pi*r*r*n*e*CONV,-(n*e+p)*v/(4*w**3),4*np.pi*r*r*n*MN*CONV/np.sqrt(B),v]
    def event(r,z):return z[1]
    event.terminal=True;event.direction=-1
    sol=solve_ivp(rhs,(r0,60.),z0,method='DOP853',rtol=rtol,atol=np.full(4,rtol*1e-3),max_step=.09,events=event,dense_output=True)
    if not sol.success or len(sol.t_events[0])!=1:raise ValueError(sol.message)
    R=sol.t[-1];M,w,Aactual,nu=sol.y[:,-1];shift=.5*np.log(1-2*M/R)-nu
    if abs(Aactual/MSKM-mb)>5e-7:raise ValueError(('baryon mismatch',Aactual/MSKM))
    def eval(r):
        r=np.asarray(r,float)
        m,w,a,nu=sol.sol(r);p=np.maximum(w,0.)**4;nu+=shift
        s=sf(np.clip(a/A,0.,1.));Y=yf(np.clip(a/A,0.,1.))
        n=np.array([eos.density(float(q),float(S),float(y)) for q,S,y in zip(p,s,Y)])
        e,T,mu=[],[],[]
        for nn,S,y in zip(n,s,Y):
            E,_,t,u,_=eos.scalar(nn,S,y);e.append(E);T.append(t);mu.append(u)
        e,T,mu=map(np.asarray,(e,T,mu));B=1-2*m/r;g=(m+4*np.pi*r**3*p*CONV)/(r*r*B)
        ar=4*np.pi*r*r*n*MN*CONV/np.sqrt(B)
        return dict(r=np.asarray(r),m=m,a=a/Aactual,p=p,n=n,s=s,Y=Y,e=e,T=T,mu=mu,nu=nu,B=B,g=g,ar=ar)
    # Reference inverse mapping: resolve central r^3 and tail (R-r)^4.
    rr=R*np.linspace(1e-6,1-1e-6,12001);aa=sol.sol(np.maximum(rr,r0))[2]/Aactual
    ok=(aa>1e-13)&(aa<1-1e-10)
    aa=aa[ok];rr=rr[ok];ok=np.r_[True,np.diff(aa)>0];aa=aa[ok];rr=rr[ok]
    inv=PchipInterpolator(aa,rr);lo,hi=aa[0],aa[-1];rl,rh=rr[0],rr[-1]
    def inverse(z):
        z=np.asarray(z);v=inv(np.clip(z,lo,hi))
        return np.where(z<lo,rl*np.cbrt(np.maximum(z,0.)/lo),np.where(z>hi,R-(R-rh)*(np.maximum(1-z,0.)/(1-hi))**.25,v))
    return dict(R=float(R),M=float(M/MSKM),Mb=float(Aactual/MSKM),A=Aactual,eval=eval,inverse=inverse)

def quad_grid(R,N):
    z,w=leggauss(4);dr=R/N;r=(np.arange(N)[:,None]+(1+z)/2)*dr
    return r.ravel(),np.tile(w*dr/2,N)
def reverse_integral(r,f):
    # Include center/surface only through the exponentially small missing quadrature tails.
    f=np.asarray(f);v=cumulative_trapezoid(f,r,axis=0,initial=0.)
    return v[-1]-v

def properties(eos,b):
    n,s,Y=b['n'],b['s'],b['Y'];h=2e-5
    ep=np.array(eos.state(n*np.exp(h),s,Y));em=np.array(eos.state(n*np.exp(-h),s,Y))
    b['K']=(ep[1]-em[1])/(2*h);b['ux']=np.stack([(ep[2]-em[2])/(2*h),(ep[3]-em[3])/(2*h)],1)
    for j in range(2):
        p=np.array(eos.state(n,s+(h if j==0 else 0),Y+(h if j==1 else 0)))
        m=np.array(eos.state(n,s-(h if j==0 else 0),Y-(h if j==1 else 0)))
        b.setdefault('pu',[]).append((p[1]-m[1])/(2*h))
    b['pu']=np.array(b['pu']).T
    b['h']=(n*b['e']+b['p'])*CONV
    b['Pi']=b['K']*CONV*np.exp(3*b['nu'])/np.sqrt(b['B'])/b['r']**2
    b['W']=b['h']*np.exp(b['nu'])/b['B']**1.5/b['r']**2
    b['Q']=b['h']*np.exp(3*b['nu'])/np.sqrt(b['B'])/b['r']**2*(b['g']**2+4*b['g']/b['r']-8*np.pi*b['p']*CONV/b['B'])
    return b
def hats(x,knots):
    j=np.clip(np.searchsorted(knots,x,side='right')-1,0,len(knots)-2)
    z=(x-knots[j])/(knots[j+1]-knots[j]);a=np.zeros((len(x),len(knots)));i=np.arange(len(x))
    a[i,j]=1-z;a[i,j+1]=z;return a
def modal_basis(ref,b,k):
    r=b['r'];r0=ref['inverse'](b['a']);u=r0/ref['R']
    rr=ref['eval'](np.clip(r0,1.01e-5,ref['R']*(1-1e-7)))
    ratio=(b['ar']/b['A'])/(rr['ar']/ref['A'])
    ratio=np.where((b['a']<1e-12)|(b['a']>1-1e-9),ref['R']/b['R'],ratio)
    z=2*u*u-1
    vals=[];der=[]
    for j in range(k):
        c=np.eye(k)[j];f=legval(z,c);d=legval(z,legder(c)) if j else np.zeros_like(z)
        vals.append(u*f);der.append((f+4*u*u*d)*ratio/ref['R'])
    return np.array(vals).T,np.array(der).T
def blocks(eos,bg,ref,N,k,knots):
    r,w=quad_grid(bg['R'],N);b=bg['eval'](r);b['A']=bg['A'];b['R']=bg['R'];properties(eos,b)
    U,Ur=modal_basis(ref,b,k);J=r*r*np.exp(-b['nu']);Z=J[:,None]*U
    D=b['g'][:,None]*U-2*U/r[:,None]-Ur;Zr=-J[:,None]*D
    def gram(A,B,v):return A.T@(v[:,None]*B)
    M=4*np.pi*gram(Z,Z,w*b['W'])
    K=4*np.pi*(gram(Zr,Zr,w*b['Pi'])-gram(Z,Z,w*b['Q']))
    # Lagrangian lapse variation for frozen displacement. delta nu(R)=0 (Eulerian).
    h,p,B,g=b['h'],b['p']*CONV,b['B'],b['g']
    dnup=4*np.pi*r[:,None]/B[:,None]*(b['K'][:,None]*CONV*D-h[:,None]*(U/r[:,None]+g[:,None]*U))
    V=g[:,None]*U-reverse_integral(r,dnup)
    H=hats(b['a'],knots);measure=w*b['ar']
    A=gram(H,H,measure)
    en=np.stack([b['T'],b['mu']],1);eu=b['ux']
    C=np.concatenate([gram(eu[:,j,None]*D+en[:,j,None]*V,H,measure*np.exp(b['nu'])/MN) for j in range(2)],1)
    Cp=np.concatenate([gram(eu[:,j,None]*D,H,measure*np.exp(b['nu'])/MN) for j in range(2)],1)
    # Metric feedback due to entropy/composition at fixed displacement. Linearized mass constraint.
    ufield=np.zeros((len(r),2,2*len(knots)));ufield[:,0,:len(knots)]=H;ufield[:,1,len(knots):]=H
    enu=np.einsum('qi,qij->qj',en,ufield);pu=np.einsum('qi,qij->qj',b['pu'],ufield)*CONV
    f=-4*np.pi*r*h/B;F=cumulative_trapezoid(f,r,initial=0.)
    m0=np.exp(F)[:,None]*cumulative_trapezoid(np.exp(-F)[:,None]*4*np.pi*r[:,None]**2*b['n'][:,None]*CONV*enu,r,axis=0,initial=0.)
    Du=-m0/(r*B)[:,None]
    dpu=b['K'][:,None]*CONV*Du+pu
    nup=(m0+4*np.pi*r[:,None]**3*dpu)/(r*r*B)[:,None]+2*g[:,None]*m0/(r*B)[:,None]
    Vu=-m0[-1]/(bg['R']*(1-2*bg['M']*MSKM/bg['R']))-reverse_integral(r,nup)
    return dict(b=b,w=w,measure=measure,U=U,D=D,V=V,H=H,ufield=ufield,Du=Du,Vu=Vu,M=M,K=K,C=C,Cp=Cp,A=A)
def frozen_fem(eos,bg,N):
    r,w=quad_grid(bg['R'],N);b=bg['eval'](r);properties(eos,b);dr=bg['R']/N
    i=np.repeat(np.arange(N),4);z=(r-i*dr)/dr
    v=np.stack([1-z,z],1);dv=np.tile([-1/dr,1/dr],(len(r),1))
    v[:4,0]=0;v[:4,1]=(r[:4]/dr)**3;dv[:4,0]=0;dv[:4,1]=3*r[:4]**2/dr**3
    def make(w0,w1=None):
        A=np.zeros((N+1,N+1))
        for j in range(2):
            for k in range(2):
                y=w*w0*v[:,j]*v[:,k]
                if w1 is not None:y+=w*w1*dv[:,j]*dv[:,k]
                np.add.at(A,(i+j,i+k),y)
        return A[1:,1:]
    M=make(b['W']);K=make(-b['Q'],b['Pi'])
    v=eigh(K,M,subset_by_index=(0,3),eigvals_only=True)
    return np.sign(v)*np.sqrt(abs(v))*CK/(2*np.pi)
