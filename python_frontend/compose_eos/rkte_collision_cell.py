"""Closed matter-neutrino collision cell and exact entropy identities.
Each bin i has a flavor, sign (+ antineutrino, - neutrino), energy E_i,
a_i states per baryon, and per-state j_i, chi_i.
For linearisation at thermodynamic beta equilibrium and f0=FD(E/T),
use entropy s and Ye,Ymu as matter coordinates.
"""
import numpy as np
from scipy.special import expit,xlogy
from scipy.linalg import eigh

def balances(T,mu,E,a,flavor,sign,j,chi,f):
    """Exact nonlinear collision balance at fixed density.
    mu = (partial e / partial Ye,Ymu)_s, in MeV.
    ds in k_B/baryon/s; matter e in MeV/baryon/s.
    Interior occupations required for entropy expression.
    """
    E,a,sign,j,chi,f=map(np.asarray,(E,a,sign,j,chi,f));flavor=np.asarray(flavor,int)
    if np.any((f<=0)|(f>=1)) or np.any(j<0) or np.any(chi<0):raise ValueError("interior f and nonnegative rates")
    J=j*(1-f)-chi*f
    dy=np.bincount(flavor,weights=sign*a*J,minlength=2)
    de=-np.dot(a*E,J);ds=(de-np.dot(mu,dy))/T
    rad_s=-np.dot(a*J,np.log(f/(1-f)))
    active=(j>0)&(chi>0)
    entropy_prod=np.dot(a[active]*J[active],np.log(j[active])-np.log(chi[active])+np.log((1-f[active])/f[active]))
    return dict(dy=dy,de=de,ds=ds,df=J,energy_res=float(de+np.dot(a*E,J)),lepton_res=dy-np.bincount(flavor,weights=sign*a*J,minlength=2),entropy=float(ds+rad_s),entropy_from_rates=float(entropy_prod))

def gram_generator(T,H,E,a,flavor,sign,j,chi,escape=0.):
    """Whitened quadratic storage generator around beta equilibrium.
    Exact Gram construction and conservation covectors. Rate units s^-1.
    escape is loss to a FIXED equilibrium reservoir, not free-space transport.
    """
    E,a,sign,j,chi=map(np.asarray,(E,a,sign,j,chi));flavor=np.asarray(flavor,int)
    if np.any(a<=0) or np.any(j<0) or np.any(chi<0) or escape<0:raise ValueError('domain')
    l,V=eigh(H)
    if l[0]<=0:raise ValueError('matter Hessian not SPD')
    Q=(V*np.sqrt(l))@V.T;Qi=(V/np.sqrt(l))@V.T
    f0=expit(-E/T);F=f0*(1-f0);k=j+chi;N=len(E)
    v=np.zeros((3,N));v[0]=-E/T;v[1+flavor,np.arange(N)]=sign
    b=np.vstack([Q@v*np.sqrt(a*k*F/T),np.diag(np.sqrt(k))])
    G=b@b.T
    if escape:G[3:,3:]+=np.eye(N)*escape
    # Covectors for energy (MeV/baryon) and two flavor lepton fractions.
    c=np.zeros((3,N+3));c[:,:3]=np.diag([T,1.,1.])@Qi
    den=np.sqrt(a*T/F)
    c[0,3:]=a*E/den;c[1+flavor,np.arange(N)+3]=-sign*a/den
    return G,b,c,Q,Qi,den

def effective_matter(G,omega):
    """Exact frequency-dependent radiation elimination on a prescribed cell.
    This returns a 3x3 whitened matter operator, not an EOS or full transport.
    """
    A=G[:3,:3];B=G[:3,3:];C=G[3:,3:]
    # Radiation block diagonal for the independent-bin cell.
    v=np.diag(C)+1j*omega
    inv=np.divide(1.,v,out=np.zeros_like(v),where=v!=0)
    return A-(B*inv)@B.T

def stable_effective(b,omega,escape):
    # Factorised Schur complement, avoiding A-B C^-1 B.T cancellation.
    k=np.sum(b[3:,:]**2,axis=0);z=1j*omega
    f=np.divide(z+escape,z+escape+k,out=np.zeros_like(k,dtype=complex),where=abs(z+escape+k)>0)
    m=b[:3,:]
    return (m*f)@m.T
