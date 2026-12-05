"""Source-backed independent quasiparticle NC isoenergetic diagnostic.
Static Fermi blocking only; NOT full dynamical Reddy opacity or a bound.
Muon share: ideal zero-T leptons at fixed total charge, not a new EOS.
"""
import numpy as np,json,time
from scipy.special import expit
from scipy.integrate import simpson
from scipy.optimize import brentq
from numpy.polynomial.legendre import leggauss
from scipy.interpolate import RegularGridInterpolator
from compose_eos.rkte_helmholtz_fast import FastHelmholtzEOS
from validation.rkte_internal08.sfho_isochore import muf
from rkte_transported_radial import background,quad_grid
HC=197.3269804;GF=1.1663787e-11;GA=1.2723;SW=.23129;MMU=105.6583755
E=FastHelmholtzEOS(json.load(open('beta_slices.json')),np.load('sfho_slices.npy'),degree=9)
v=np.load('micro_slice.npy');t=np.unique(v[:,0]);n=np.unique(v[:,1]);y=np.unique(v[:,2]);v=v[np.lexsort((v[:,2],v[:,1],v[:,0]))]
MI=RegularGridInterpolator((t,np.log(n),y),v[:,3:].reshape(len(t),len(n),len(y),2))
def blocking(n,m,T,q,order=48):
    """Static structure factor S(q), finite T, includes spin in density.
    Normalize by the same quadrature density, separately verify exact density.
    """
    pf=HC*np.cbrt(3*np.pi**2*n);mu=muf(n,m,T);vf=pf/np.hypot(pf,m)
    a,w=leggauss(order);b,v=leggauss(order)
    pmax=np.sqrt(max((mu+40*T)**2-m*m,1e-20))
    edges=np.unique(np.clip([0,pf-16*T/vf,pf,pf+16*T/vf,pmax],0,pmax))
    p=np.concatenate([(l+r)/2+(r-l)/2*a for l,r in zip(edges[:-1],edges[1:])])
    w=np.concatenate([(r-l)/2*w for l,r in zip(edges[:-1],edges[1:])])
    occ=expit((mu-np.hypot(p,m))/T);base=w*p*p*occ;norm=base.sum()
    q=np.atleast_1d(q);p2=p[None,:,None]**2+q[:,None,None]**2+2*p[None,:,None]*q[:,None,None]*b[None,None,:]
    out=expit((np.sqrt(np.maximum(p2,0.)+m*m)-mu)/T)
    s=np.einsum('p,qpz,z->q',base,out,v/2)/norm
    return s,float(norm/(np.pi**2*HC**3)/n-1)
def opacity(n,Y,T,Ee,masses,order=32):
    a,w=leggauss(24);q=Ee*np.sqrt(2*(1-a))
    sig=[];free=[];err=[]
    for d,m,CV,CA in [(n*(1-Y),masses[0],-.5,-GA/2),(n*Y,masses[1],.5-2*SW,GA/2)]:
        S,e=blocking(d,m,T,q,order)
        ds=GF*GF*Ee*Ee*HC*HC/(2*np.pi)*((1+a)*CV**2+(3-a)*CA**2)*(1-a)
        sig.append(float(d*np.dot(w,ds*S)*1e18))
        free.append(float(d*np.dot(w,ds)*1e18));err.append(abs(e))
    return sum(sig),sum(free),max(err)
def muons(n,Y):
    b=3*np.pi**2*HC**3*n*Y
    f=lambda mu:mu**3+max(mu*mu-MMU*MMU,0.)**1.5-b
    z=brentq(f,0,np.cbrt(b));nm=max(z*z-MMU*MMU,0.)**1.5/(3*np.pi**2*HC**3)
    return np.cbrt(b),z,nm/(n*Y)
def main():
    z=np.load('path17.npz');out=[]
    for j in [0,8]:
        s,Y=np.split(z['states'][j],2);bg=background(E,float(z['profiles'][j,0,3]),z['x'],s,Y)
        cen=bg['eval']([1.01e-5]);ei=3.151*cen['T'][0]*np.exp(cen['nu'][0])
        rec=dict(t=j*.005,Eref=float(ei),M=bg['M'],R=bg['R'],curves=[])
        for N in [48,96]:
            # integrate only validated homogeneous core, ending at density 0.20.
            rc=brentq(lambda r:bg['eval']([r])['n'][0]-.2,.1,bg['R']*.99)
            rr,w=quad_grid(rc,N);b=bg['eval'](rr);mi=MI(np.c_[b['T'],np.log(b['n']),b['Y']]);mu=np.array([muons(n,y) for n,y in zip(b['n'],b['Y'])])
            op=[]
            for factor in [1/3,1,2.]:
                z0=np.array([opacity(n,y,t,ei*factor*np.exp(-nu),m,32) for n,y,t,nu,m in zip(b['n'],b['Y'],b['T'],b['nu'],mi)])
                tau=np.dot(w,z0[:,0]/np.sqrt(b['B']));tau0=np.dot(w,z0[:,1]/np.sqrt(b['B']))
                op.append(dict(factor=factor,tau=float(tau),tau_unblocked=float(tau0),density_err=float(max(z0[:,2])),central_mfp_km=float(1/z0[0,0])))
                if N==96 and factor==1:
                    ii=np.unique(np.r_[np.arange(0,len(rr),12),len(rr)-1]);rec['curves']=np.column_stack([rr,b['n'],b['T'],mu,z0[:,0],z0[:,1]])[ii].tolist()
            rec.setdefault('runs',[]).append(dict(N=N,rc=float(rc),tau=op,muon_share_min=float(mu[:,2].min()),muon_share_max=float(mu[:,2].max()),muon_share_baryon_weight=float(np.dot(w*b['ar']*b['Y'],mu[:,2])/np.dot(w*b['ar'],b['Y'])),mu_e_center=float(mu[0,0])))
        # same finite-temperature blocking calculation at center for order refinement and small-q control
        n=cen['n'][0];Y=cen['Y'][0];T=cen['T'][0];m=MI([T,np.log(n),Y]).ravel()[0];q=np.array([0.,10.,30.])
        c,er=blocking(n*(1-Y),m,T,q,48);d,ef=blocking(n*(1-Y),m,T,q,96)
        rec['blocking_check']=dict(q=q.tolist(),S48=c.tolist(),S96=d.tolist(),max_abs=float(max(abs(c-d))),density_err48=er,density_err96=ef)
        out.append(rec);print('OPACITY',json.dumps({k:v for k,v in rec.items() if k!='curves'}),flush=True)
    open('opacity_results.json','w').write(json.dumps(out,indent=2))
if __name__=='__main__':main()
