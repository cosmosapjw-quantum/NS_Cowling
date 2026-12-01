"""Conservative static spherical transport with Pauli-blocked NC redistribution.
E_inf groups; static metric lapse alpha, B=1-2m/r. Proper rates s^-1.
NC uses inherited independent-quasiparticle response and static weak vertices.
Angular closures: isotropic, or positive forward/reverse/isotropic mixture
matching the zeroth and first scattering moments. Not full angular kernel.
"""
import numpy as np
from scipy.special import expit
from scipy import sparse
from scipy.sparse.linalg import spsolve
from .rkte_neutrino_kinetics import response,GF,GA,SW,HC,muf
from .rkte_multilepton import gauss
from .rkte_urca_full import G,HB,GA as GADU
from .rkte_spectral_urca import phase_density,CK

def mu_spectrum(n,T,Yp,Yl,masses,El,affinity,E,sign,proton=True):
    """Inherited neutron-spectator FSA with lepton v_F and optional standard
    proton-branch angular ratio. E,T in MeV. No pairing or in-medium enhancement.
    Uses Fermi energies in the DOS prefactor as in Internal10.
    """
    pn,pp,pl=HC*np.cbrt(3*np.pi**2*n*np.array([1-Yp,Yp,Yl]))
    en,ep=np.hypot([pn,pp],masses[:2]);vl=pl/np.hypot(pl,El)
    mpi=139.57039
    th=1. if pn>=pp+pl else max(0.,1-3*(pp+pl-pn)**2/(8*pp*pl))
    pref=21/(16*np.pi**9)*G*GADU**2*(en**3*ep/mpi**4)*pn**4*pp/(pn**2+mpi**2)**2*T**7*th/(HC**3*HB)*vl
    ratio=(ep/en)**2*max(3*pp+pl-pn,0.)**2/(8*pp*pl)
    x=(np.asarray(E)-sign*affinity)/T
    base=pref*2*np.pi**2*HC**3/T**3*(x*x+np.pi**2)*(x*x+9*np.pi**2)/24
    return base*expit(-x)*(1+ratio if proton else 1),base*expit(x)*(1+ratio if proton else 1),pref,ratio

def nc_kernel(n,Yp,T,masses,E,w,angle_order=16,response_order=20):
    """K_ij: rate from energy i to quadrature state j, integrated over angle.
    g_ij: mean scattering cosine. Enforce reciprocity by averaging bare kernels
    in logarithmic equilibrium-weighted form; report raw pair imbalance.
    Energy weights w are local dE; the phase measure is w E^2.
    """
    E=np.asarray(E);w=np.asarray(w);c,wc=gauss(angle_order)
    Ei=E[:,None,None];Ej=E[None,:,None]
    q=np.sqrt((Ei-Ej)**2+2*Ei*Ej*(1-c));om=np.broadcast_to(Ei-Ej,q.shape)
    raw=np.zeros_like(q)
    for n0,m,cv,ca in [(n*(1-Yp),masses[0],-.5,-GA/2),(n*Yp,masses[1],.5-2*SW,GA/2)]:
        mu=muf(n0,m,T)
        S=response(n0,m,T,q,om,response_order,mu)
        raw+=n0*GF**2*HC**2/(2*np.pi)*((1+c)*cv**2+(3-c)*ca**2)*S*1e18*CK
    R=raw@wc;R1=raw@(wc*c)
    W=w*E*E
    K=R*W[None,:]
    f0=expit(-E/T)
    A=W[:,None]*f0[:,None]*(1-f0[None,:])*K
    den=max(float(np.max(A)),1e-300)
    db=float(np.max(abs(A-A.T))/den)
    A=(A+A.T)*.5
    K=A/(W[:,None]*f0[:,None]*(1-f0[None,:]))
    g=np.divide(R1,R,out=np.zeros_like(R1),where=R>0)
    g=(g+g.T)/2
    if np.max(abs(g))>1+1e-10:raise ValueError('angular moment')
    return K,np.clip(g,-1,1),db

def angular_matrix(K,g,nmu,mode):
    # Equal-width angular control volumes. Each block is row stochastic
    # after dividing by K_ij. The mixture has exact first moment g*mu.
    iso=np.ones((nmu,nmu))/nmu;I=np.eye(nmu);rev=I[:,::-1]
    if mode=='iso':return np.kron(K,iso)
    if mode!='matched':raise ValueError('angular closure')
    return np.kron(K*(1-abs(g)),iso)+np.kron(K*np.maximum(g,0),I)+np.kron(K*np.maximum(-g,0),rev)

def streaming(A,V,nmu,ne):
    """Finite-volume static Killing-energy transport.
    A at radial faces = r^2/alpha^2, V=int r^2/(alpha^3 sqrt(B)) dr.
    Cell averages in equal mu intervals; vacuum incoming boundary.
    Matrix in inverse coordinate seconds. Exact constant-state divergence
    cancellation except physical inflow boundary.
    """
    N=len(V);mf=np.linspace(-1,1,nmu+1);mu=(mf[1:]+mf[:-1])/2;dmu=2/nmu
    ii=[];jj=[];vv=[]
    def add(row,col,val):
        if val:ii.append(row);jj.append(col);vv.append(val)
    for r in range(N):
      for a,m in enumerate(mu):
        k=r*nmu+a
        div=V[r]*dmu
        # Flux at outer face, positive is outward.
        z=CK*A[r+1]*m*dmu/div
        if z>=0:add(k,k,z)
        elif r+1<N:add(k,k+nmu,z)
        z=-CK*A[r]*m*dmu/div
        if z>=0:add(k,k,z)
        elif r>0:add(k,k-nmu,z)
        # angular velocity positive for monotone optical radius A.
        if A[r+1]<A[r]:raise ValueError("nonmonotone optical radius")
        fac=CK*(A[r+1]-A[r])/2/div
        add(k,k,fac*(1-mf[a+1]**2))
        if a>0:add(k,k-1,-fac*(1-mf[a]**2))
    ii=np.array(ii);jj=np.array(jj);vv=np.array(vv)
    def lift(x,e):return ((x//nmu)*ne+e)*nmu+x%nmu
    mat=sparse.coo_matrix((np.tile(vv,ne),(np.concatenate([lift(ii,e) for e in range(ne)]),np.concatenate([lift(jj,e) for e in range(ne)]))),shape=(N*ne*nmu,)*2).tocsr()
    return mat,mu

def scatter(f,K,G):
    gain=G@f;loss=K@(1-f)
    return (1-f)*gain-f*loss

def solve(A,V,alpha,E,w,j,chi,K,g,nmu,mode='iso',tol=2e-11,initial=None,old=None,dt=None,angular_blocks=None):
    """Nonlinear stationary solve using exact analytic Jacobian and damped Newton.
    j,chi proper per-state rates, shape (N,ne). K (N,ne,ne).
    Final residual/flux/occupation checks independent of line search.
    """
    N,ne=j.shape;d=ne*nmu;S,mu=streaming(A,V,nmu,ne)
    W=w*phase_density(E);Wa=np.repeat(W,nmu)
    J=np.repeat(j,nmu,axis=1);X=np.repeat(chi,nmu,axis=1)
    KB=[angular_matrix(k,z,nmu,mode) for k,z in zip(K,g)] if angular_blocks is None else [np.asarray(b,float) for b in angular_blocks]
    if len(KB)!=N or any(b.shape!=(d,d) or not np.all(np.isfinite(b)) or np.any(b<0) for b in KB):raise ValueError("angular blocks")
    GB=[k.T*Wa[None,:]/Wa[:,None] for k in KB]
    transient=old is not None
    if transient:
        if dt is None or dt<=0:raise ValueError("positive time step")
        old=np.asarray(old).reshape(N,d)
        if np.any((old<0)|(old>1)):raise ValueError("initial occupation")
        S=S+sparse.eye(N*d,format='csr')/dt
        initial=old
    scale=1/(S.diagonal().reshape(N,d)+alpha[:,None]*(J+X+np.array([k.sum(1) for k in KB])+1))
    def fun(f,der=False):
      out=[];blocks=[]
      for r in range(N):
        v=f[r];k=KB[r];h=GB[r];gain=h@v;loss=k@(1-v)
        out.append(J[r]*(1-v)-X[r]*v+(1-v)*gain-v*loss)
        if der:
          D=(1-v)[:,None]*h+v[:,None]*k
          D.flat[::d+1]-=J[r]+X[r]+gain+loss
          blocks.append(-alpha[r]*D)
      residual=(S@f.ravel()).reshape(N,d)-alpha[:,None]*np.array(out)
      if transient:residual-=old/dt
      if der:return residual,sparse.diags(scale.ravel())@(S+sparse.block_diag(blocks,format='csr'))
      return residual
    if initial is None:
      # Positive linear emission/absorption starting solution, then full Newton.
      f=spsolve(S+sparse.diags((alpha[:,None]*(J+X)).ravel()),(alpha[:,None]*J).ravel()).reshape(N,d)
    else:f=np.array(initial).reshape(N,d)
    f=np.clip(f,0,1);hist=[]
    for it in range(24):
      R,D=fun(f,True);z=R*scale;err=np.max(abs(z));hist.append(float(err))
      if err<tol:break
      step=spsolve(D,-z.ravel()).reshape(N,d)
      if not np.all(np.isfinite(step)):raise ValueError('nonfinite step')
      accepted=False
      for a in [1.,.5,.25,.125,.0625,.03125,.015625,.0078125]:
        trial=np.clip(f+a*step,0,1);e=np.max(abs(fun(trial)*scale))
        if e<err:
          f=trial;accepted=True;break
      if not accepted:raise ValueError(('Newton failed',it,err))
    R=fun(f);err=float(np.max(abs(R*scale)))
    if err>=tol:raise ValueError(('unconverged',err,hist))
    f=f.reshape(N,ne,nmu)
    sc=np.array([scatter(v.ravel(),k,h).reshape(ne,nmu) for v,k,h in zip(f,KB,GB)])
    cc=j[:,:,None]*(1-f)-chi[:,:,None]*f
    flux=4*np.pi*1e54*CK*A[-1]*W*np.mean(np.maximum(mu,0)[None,:]*f[-1],axis=1)
    weight=4*np.pi*1e54*V[:,None]*alpha[:,None]*W[None,:]
    ccnum=weight*np.mean(cc,axis=2);scnum=weight*np.mean(sc,axis=2)
    # Exchange to matter is negative of radiation source (energy at infinity).
    nflux=float(sum(flux));eflux=float(E@flux)
    eqnum=float(abs(np.sum(scnum))/max(np.sum(abs(scnum)),1e-300))
    sc_per_shell=np.sum(scnum,axis=1);sc_norm=np.sum(abs(scnum),axis=1)
    dn=de=0.
    if transient:
        storage=4*np.pi*1e54*V[:,None]*W[None,:]
        chg=storage*np.mean((f-old.reshape(N,ne,nmu))/dt,axis=2)
        dn=float(chg.sum());de=float(np.sum(chg*E[None,:]))
    out=dict(radiation_number_rate=dn,radiation_energy_rate=de,iterations=len(hist)-1,residual=err,history=hist,min_f=float(f.min()),max_f=float(f.max()),number=nflux,energy=eflux,cc_energy=float(np.sum(ccnum*E[None,:])),nc_energy=float(np.sum(scnum*E[None,:])),cc_number=float(np.sum(ccnum)),nc_number_relative=eqnum,nc_shell_number_relative=float(np.max(abs(sc_per_shell)/np.maximum(sc_norm,1e-300))),energy_balance_relative=float(abs(eflux+de-np.sum((ccnum+scnum)*E[None,:]))/max(abs(eflux),1e-300)),number_balance_relative=float(abs(nflux+dn-np.sum(ccnum+scnum))/max(abs(nflux),1e-300)))
    return f,flux,ccnum,scnum,out

def pair_entropy(K,W,E,T,f):
    """Exact pairwise NC number/energy and total entropy production in a cell.
    W is local states per volume (or baryon); K out rates include target W.
    No boundary or streaming terms. All occupations strictly between 0 and 1.
    """
    f=np.asarray(f);A=W[:,None]*K*f[:,None]*(1-f[None,:]);J=A-A.T
    x=np.triu_indices(len(f),1);u,v=A[x],A.T[x];mask=(u>0)&(v>0)
    sd=np.sum((u[mask]-v[mask])*(np.log(u[mask])-np.log(v[mask])))
    dn=-J.sum(1);qm=-E@dn
    ent=-np.dot(dn,np.log(f/(1-f)))+qm/T
    return dict(number=float(dn.sum()),energy_to_matter=float(qm),entropy=float(ent),pair_entropy=float(sd))
