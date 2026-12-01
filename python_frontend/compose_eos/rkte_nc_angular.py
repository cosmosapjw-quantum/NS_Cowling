"""Positive finite-angle projection of the inherited NC quasiparticle kernel.

Rate units s^-1, local energies MeV; equal-width mu bins, azimuth symmetry.
This is not a new nuclear response model. The reversible correction is measured.
"""
import numpy as np
from numpy.polynomial.legendre import leggauss, legval
from scipy.special import expit
from .rkte_nc_transport import response,GF,GA,SW,HC,muf,CK

def rotation_projection(c,nmu,order=96):
    """Integrate conditional arcsine CDF over each incoming mu control volume.
    Preserve positivity, reciprocal pairs and uniform angular marginals.
    The diagonal repair vanishes with quadrature error."""
    c=np.atleast_1d(c).astype(float)
    if np.any(abs(c)>1) or nmu<1 or order<1: raise ValueError("projection inputs")
    ed=np.linspace(-1,1,nmu+1);x,w=leggauss(order)
    u=(ed[1:]+ed[:-1])[:,None]/2+np.diff(ed)[:,None]*x/2
    out=[];repair=[]
    for z in c:
        if z==1: out.append(np.eye(nmu));repair.append(0.);continue
        if z==-1: out.append(np.eye(nmu)[:,::-1]);repair.append(0.);continue
        a=z*u;b=np.sqrt((1-z*z)*(1-u*u))
        F=1-np.arccos(np.clip((ed[None,None,:]-a[:,:,None])/b[:,:,None],-1,1))/np.pi
        P=np.einsum('q,aqb->ab',w/2,np.diff(F,axis=2))
        S=(P+P.T)/2
        S=S/max(1.,S.sum(1).max())
        S+=np.diag(np.maximum(0.,1-S.sum(1)))
        out.append(S);repair.append(float(np.max(np.sum(abs(S-P),axis=1))))
    return np.array(out),np.array(repair)

def differential(n,Yp,T,masses,E,w,angle_order=16,response_order=20):
    """Angle-resolved target-weighted rate; symmetrise equilibrium pair flux."""
    E=np.asarray(E);w=np.asarray(w);c,wc=leggauss(angle_order)
    Ei=E[:,None,None];Ej=E[None,:,None]
    q=np.sqrt((Ei-Ej)**2+2*Ei*Ej*(1-c));om=np.broadcast_to(Ei-Ej,q.shape)
    raw=np.zeros_like(q)
    for n0,m,cv,ca in [(n*(1-Yp),masses[0],-.5,-GA/2),(n*Yp,masses[1],.5-2*SW,GA/2)]:
        S=response(n0,m,T,q,om,response_order,muf(n0,m,T))
        raw+=n0*GF**2*HC**2/(2*np.pi)*((1+c)*cv**2+(3-c)*ca**2)*S*1e18*CK
    W=w*E**2;f0=expit(-E/T)
    pre=W[:,None]*f0[:,None]*(1-f0[None,:])
    raw=raw*wc*W[None,:,None]
    A=pre[:,:,None]*raw
    db=float(np.max(abs(A-A.transpose(1,0,2)))/max(A.max(),1e-300))
    A=(A+A.transpose(1,0,2))/2
    return c,A/pre[:,:,None],db

def blocks(Kc,P):
    """Rows (incoming energy, mu), columns (outgoing energy, mu)."""
    return np.einsum('ijq,qab->iajb',Kc,P,optimize=True).reshape(Kc.shape[0]*P.shape[1],-1)

def multipoles(c,Kc,lmax=6):
    k=Kc.sum(-1)
    return np.stack([np.divide(Kc@legval(c,[0]*l+[1]),k,out=np.zeros_like(k),where=k>0) for l in range(lmax+1)])

def source_moments(f,KB,j,chi,E,w,alpha):
    """Local source to matter (energy per volume/proper second and c*momentum
    per volume/proper second). Negative sign is radiation-to-matter exchange.
    E,w are Killing energies; convert both to local quantities."""
    from .rkte_nc_transport import scatter,phase_density
    ne,nmu=f.shape
    mu=(np.arange(nmu)+.5)*2/nmu-1
    El=E/alpha;W=w/alpha*phase_density(El);Wa=np.repeat(W,nmu)
    G=KB.T*Wa[None,:]/Wa[:,None]
    sc=scatter(f.ravel(),KB,G).reshape(ne,nmu)
    cc=j[:,None]*(1-f)-chi[:,None]*f
    q=-(W*El)@(cc+sc).mean(1)
    p=-(W*El)@((cc+sc)@mu/nmu)
    pnc=-(W*El)@(sc@mu/nmu)
    return np.array([q,p,pnc])

def angular_generator(Kc,c,E,w,T,l,matched=False):
    """Symmetric fixed-matter NC relaxation generator in angular harmonic l.
    Exact continuous-angle quadrature, not the angular-bin streaming operator.
    Perturbation norm uses W*f0*(1-f0); positive in each l sector."""
    E=np.asarray(E);W=np.asarray(w)*E**2;f0=expit(-E/T)
    K=Kc.sum(-1);A=W[:,None]*f0[:,None]*(1-f0[None,:])*K
    A=(A+A.T)/2
    z=multipoles(c,Kc,max(1,l))
    if matched and l>0: p=z[1] if l%2 else abs(z[1])
    else: p=z[l]
    s=np.sqrt(W*f0*(1-f0))
    H=(np.diag(A.sum(1))-A*p)/s[:,None]/s[None,:]
    return (H+H.T)/2
