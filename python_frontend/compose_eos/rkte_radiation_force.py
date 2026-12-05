"""Lab-grid collision four-force and velocity port.
Static spacetime, local orthonormal lab frame; beta=v/c.
Full azimuthal NC kernel of inherited independent-quasiparticle static
weak-vertex model. Energy and polar directions are point quadratures.
No full relativistic medium corrections or metric/thermodynamic tangent.
"""
import numpy as np
from scipy.special import expit
from scipy import sparse
from scipy.sparse.linalg import spsolve
from scipy.linalg import eigh
from .rkte_neutrino_kinetics import response,GF,GA,SW,HC,muf
from .rkte_multilepton import gauss
from .rkte_spectral_urca import phase_density,CK
from .rkte_nc_transport import streaming,angular_matrix,scatter

def polar(nmu):
    return (np.arange(nmu)+.5)*2/nmu-1

def boost(E,mu,beta):
    if abs(beta)>=1:raise ValueError('subluminal beta required')
    D=(1-beta*mu)/np.sqrt(1-beta*beta)
    return D*E,(mu-beta)/(1-beta*mu),D

def angular_kernel(n,Yp,T,masses,E,w,nmu,beta=0.,az_order=12,response_order=20,chunk=8):
    """Lab out rates K[i,j] in local lab seconds.
    Invariant d^3p/E gives D_i D_j multiplying the comoving differential
    kernel with respect to lab phase weights. Azimuth integration uses
    Gauss-Legendre over [0,pi] and reflection. Same-state self term cancels.
    """
    mu=np.tile(polar(nmu),len(E));en=np.repeat(E,nmu);W=np.repeat(w*E**2/nmu,nmu)
    ec,mc,D=boost(en,mu,beta);N=len(en)
    a,aw=gauss(az_order);phi=np.pi*(1+a)/2;cp=np.cos(phi)
    out=np.zeros((N,N));d0=np.sqrt(np.maximum(0.,1-mu*mu));mus=[muf(n*(1-Yp),masses[0],T),muf(n*Yp,masses[1],T)]
    for l in range(0,N,chunk):
        idx=slice(l,min(l+chunk,N));ui=mu[idx,None,None];uj=mu[None,:,None]
        # invariant massless-pair momentum transfer d=q'^2-omega'^2
        cost=ui*uj+d0[idx,None,None]*d0[None,:,None]*cp
        inv=2*en[idx,None,None]*en[None,:,None]*(1-cost)
        inv=np.maximum(inv,1e-20)
        omega=ec[idx,None,None]-ec[None,:,None]
        q=np.sqrt(inv+omega*omega)
        cosc=np.clip(1-inv/(2*ec[idx,None,None]*ec[None,:,None]),-1,1)
        R=np.zeros_like(q)
        for n0,m,cv,ca,mchem in [(n*(1-Yp),masses[0],-.5,-GA/2,mus[0]),(n*Yp,masses[1],.5-2*SW,GA/2,mus[1])]:
            S=response(n0,m,T,q,omega,response_order,mchem)
            R+=n0*GF**2*HC**2/(2*np.pi)*((1+cosc)*cv**2+(3-cosc)*ca**2)*S*1e18*CK
        out[idx]=2*(R@ (aw/2))*D[idx,None]*D[None,:]*W[None,:]
    np.fill_diagonal(out,0.)
    f0=expit(-ec/T)
    P=W[:,None]*f0[:,None]*(1-f0[None,:])*out
    db=float(np.max(abs(P-P.T))/max(np.max(P),1e-300))
    P=(P+P.T)/2
    out=P/(W[:,None]*f0[:,None]*(1-f0[None,:]))
    return out,db

def collision(f,j,chi,K,W,der=False):
    """C per lab second, analytic occupation Jacobian."""
    f=np.asarray(f);G=K.T*W[None,:]/W[:,None]
    gain=G@f;loss=K@(1-f)
    C=j*(1-f)-chi*f+(1-f)*gain-f*loss
    if not der:return C
    J=(1-f)[:,None]*G+f[:,None]*K
    J.flat[::len(f)+1]-=j+chi+gain+loss
    return C,J

def four_force(f,j,chi,K,E,w,nmu):
    """Radiation gains: local orthonormal energy and c*p_r densities/s.
    All energy in MeV, volume fm^3. Matter receives negatives.
    """
    en=np.repeat(E,nmu);mu=np.tile(polar(nmu),len(E));W=np.repeat(w*phase_density(E)/nmu,nmu)
    C=collision(np.ravel(f),np.repeat(j,nmu) if len(j)==len(E) else j,np.repeat(chi,nmu) if len(chi)==len(E) else chi,K,W)
    cc=(np.repeat(j,nmu) if len(j)==len(E) else j)*(1-np.ravel(f))-(np.repeat(chi,nmu) if len(chi)==len(E) else chi)*np.ravel(f)
    return np.array([W@(en*C), W@(en*mu*C)]),np.array([W@(en*cc),W@(en*mu*cc)]),float(W@C)

def stationary(A,V,alpha,E,w,j,chi,K,nmu,tol=3e-13,initial=None):
    """Stationary nonlinear lab-grid FV solution. K already angle resolved."""
    N,ne=j.shape;d=ne*nmu;S,mu=streaming(A,V,nmu,ne)
    W=np.repeat(w*phase_density(E)/nmu,nmu)
    J=np.repeat(j,nmu,axis=1);X=np.repeat(chi,nmu,axis=1)
    scale=1/(S.diagonal().reshape(N,d)+alpha[:,None]*(J+X+K.sum(2)+1))
    if initial is None:
        f=spsolve(S+sparse.diags((alpha[:,None]*(J+X)).ravel()),(alpha[:,None]*J).ravel()).reshape(N,d)
    else:f=np.array(initial).reshape(N,d)
    def calc(v,der):
        a=[collision(v[i],J[i],X[i],K[i],W,der) for i in range(N)]
        cc=np.array([x[0] for x in a]) if der else np.array(a)
        R=(S@v.ravel()).reshape(N,d)-alpha[:,None]*cc
        if der:
            L=S+sparse.block_diag([-alpha[i]*a[i][1] for i in range(N)],format='csr')
            return R,L
        return R
    hist=[]
    for it in range(24):
        R,L=calc(f,True);err=float(np.max(abs(R*scale)));hist.append(err)
        if err<tol:break
        step=spsolve(sparse.diags(scale.ravel())@L,-(R*scale).ravel()).reshape(N,d)
        for b in [1.,.5,.25,.125,.0625,.03125,.015625]:
            y=np.clip(f+b*step,0,1)
            if np.max(abs(calc(y,False)*scale))<err:f=y;break
        else:raise ValueError(('stationary Newton failure',it,err))
    if err>=tol:raise ValueError(('stationary residual',err))
    f=f.reshape(N,ne,nmu)
    F=4*np.pi*1e54*CK*A[-1]*w*phase_density(E)*np.mean(np.maximum(mu,0)*f[-1],axis=1)
    return f,F,hist

def closed_port(E,w,nmu,T,h,j,chi,K):
    """Local equilibrium velocity-only port with conserved total radial
    momentum at linear order. h is material enthalpy density in MeV/fm^3.
    Radiation state whitened by sqrt(W*T/F); matter beta by sqrt(h).
    """
    en=np.repeat(E,nmu);mu=np.tile(polar(nmu),len(E));W=np.repeat(w*phase_density(E)/nmu,nmu)
    F0=expit(-en/T);F=F0*(1-F0)
    k=np.repeat(j+chi,nmu)
    # exact thermal reference; symmetrisation of NC equilibrium flux already done
    jj=k*F0;xx=k*(1-F0)
    C,J=collision(F0,jj,xx,K,W,True)
    d=np.sqrt(W*T/F);A=-(d[:,None]*J/d[None,:]);asym=np.linalg.norm(A-A.T)/np.linalg.norm(A)
    A=(A+A.T)/2
    g=en*mu*np.sqrt(W*F/T)/np.sqrt(h)
    ev,U=eigh(A);pr=U.T@g
    # no null division; self-consistent motion null vector (1,g).
    B=np.block([[np.array([[g@A@g]]),-(g@A)[None,:]],[-(A@g)[:,None],A]])
    null=np.r_[1.,g];e=np.linalg.norm(B@null)/max(np.linalg.norm(B)*np.linalg.norm(null),1e-300)
    return dict(ev=ev,pr=pr,g=g,A=A,block=B,asym=asym,null=e,eq=float(np.max(abs(C))/max(np.max(k),np.max(K),1e-300)),rho=float(W@(en*F0)),rad_inertia=float(h*(g@g)),bare=float(g@A@g))

def port_response(ev,pr,z):
    # exact scalar mechanical correction in proper s^-1
    ev=np.asarray(ev,dtype=float);pr=np.asarray(pr);z=complex(z);den=ev.astype(complex)+z
    v=np.divide(ev.astype(complex)*z,den,out=np.zeros(ev.shape,dtype=complex),where=den!=0)
    return np.sum(pr**2*v)
