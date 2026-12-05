"""Independent quasiparticle NC dynamical phase-space diagnostic.
Retains E' != E and relativistic quasiparticle dispersion, but static weak
vertices (no recoil/velocity corrections, correlations, axial renormalization,
charged-current absorption or neutrino occupation). Not full transport.
"""
import numpy as np,json
from scipy.special import expit
from numpy.polynomial.legendre import leggauss
from scipy.optimize import brentq
from opacity_diagnostic import E,MI,muons,GF,GA,SW,HC,background,quad_grid,muf
def response(n,m,T,q,omega,order=24,mu=None):
    q,omega=np.broadcast_arrays(q,omega);d=q*q-omega*omega
    if np.any(d<=0):raise ValueError('strict spacelike q required')
    lo=.5*(-omega+q*np.sqrt(1+4*m*m/d))
    mu=muf(n,m,T) if mu is None else mu
    hi=np.maximum(lo+40*T,mu+np.maximum(0.,-omega)+40*T)
    ends=np.sort(np.stack([lo,hi,np.clip(mu-16*T,lo,hi),np.clip(mu+16*T,lo,hi),np.clip(mu-omega-16*T,lo,hi),np.clip(mu-omega+16*T,lo,hi)]),axis=0)
    x,w=leggauss(order);ans=np.zeros_like(q)
    for a,b in zip(ends[:-1],ends[1:]):
        e=(a+b)[...,None]/2+(b-a)[...,None]*x/2
        v=e*(e+omega[...,None])*expit((mu-e)/T)*expit((e+omega[...,None]-mu)/T)
        ans+=(b-a)/2*np.sum(v*w,axis=-1)
    return ans/(2*np.pi**2*HC**3*n*q)
def transport(n,Y,T,Ein,masses,order=24):
    x,w=leggauss(order);c,wa=leggauss(order)
    # split outgoing energy around elastic point and thermal scale;
    # upscattering tail cut at E+35T; inspect cutoff by convergence.
    ends=np.unique(np.clip([0.,Ein-6*T,Ein,Ein+6*T,Ein+16*T,Ein+35*T],0,Ein+35*T))
    Ep=np.concatenate([(a+b)/2+(b-a)/2*x for a,b in zip(ends[:-1],ends[1:])]);we=np.concatenate([(b-a)/2*w for a,b in zip(ends[:-1],ends[1:])])
    q=np.sqrt(Ein**2+Ep[:,None]**2-2*Ein*Ep[:,None]*c);om=Ein-Ep[:,None];total=0.
    for n0,m,CV,CA in [(n*(1-Y),masses[0],-.5,-GA/2),(n*Y,masses[1],.5-2*SW,GA/2)]:
        S=response(n0,m,T,q,om,order)
        ds=GF**2*HC**2*Ep[:,None]**2/(2*np.pi)*((1+c)*CV**2+(3-c)*CA**2)*(1-c)
        total+=n0*np.einsum('i,j,ij->',we,wa,ds*S)*1e18
    return float(total)
def main():
    z=np.load('path17.npz');out=[]
    for j in [0,8]:
        s,Y=np.split(z['states'][j],2);bg=background(E,float(z['profiles'][j,0,3]),z['x'],s,Y)
        cen=bg['eval']([1.01e-5]);ei=3.151*cen['T'][0]*np.exp(cen['nu'][0])
        rc=brentq(lambda r:bg['eval']([r])['n'][0]-.2,.1,bg['R']*.99)
        rec=dict(t=j*.005,Eref=float(ei),runs=[])
        for N,O in [(8,16),(16,24),(24,32)]:
            rr,w=quad_grid(rc,N);b=bg['eval'](rr);mi=MI(np.c_[b['T'],np.log(b['n']),b['Y']])
            vals=[]
            for factor in [1/3,1.,2.]:
                op=np.array([transport(n,y,t,ei*factor*np.exp(-nu),m,O) for n,y,t,nu,m in zip(b['n'],b['Y'],b['T'],b['nu'],mi)])
                vals.append(dict(factor=factor,tau=float(np.dot(w,op/np.sqrt(b['B']))),central_mfp_km=float(1/op[0])))
                if N==24 and factor==1:rec['curve']=np.column_stack([rr,op]).tolist()
            rec['runs'].append(dict(N=N,order=O,results=vals));print('DYNAMIC',j,N,O,vals,flush=True)
        # Reciprocity and static sum rule for the same independent quasiparticle gas.
        from opacity_diagnostic import blocking
        n=cen['n'][0]*(1-cen['Y'][0]);T=cen['T'][0];m=MI([T,np.log(cen['n'][0]),cen['Y'][0]]).ravel()[0]
        q=20.;om=np.array([1.,3.,8.,15.]);mu=muf(n,m,T)
        r=response(n,m,T,q,om,48,mu);a=response(n,m,T,q,-om,48,mu)
        err=np.max(abs(a/np.maximum(r*np.exp(-om/T),1e-300)-1))
        x,w=leggauss(160);v=response(n,m,T,np.full_like(x,q),x*q,48,mu);integral=q*np.dot(w,v)
        static=float(blocking(n,m,T,[q],96)[0][0])
        rec['checks']=dict(detailed_balance_rel=float(err),sum_rule=float(integral),static=static,relative=float(abs(integral/static-1)))
        out.append(rec);open('dynamic_opacity_results.json','w').write(json.dumps(out,indent=2));print('CHECKS',rec['checks'],flush=True)
if __name__=='__main__':main()
