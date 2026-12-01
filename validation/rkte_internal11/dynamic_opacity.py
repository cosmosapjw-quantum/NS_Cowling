"""Independent quasiparticle NC dynamical phase-space diagnostic.
Retains E' != E and relativistic quasiparticle dispersion, but static weak
vertices (no recoil/velocity corrections, correlations, axial renormalization,
charged-current absorption or neutrino occupation). Not full transport.
"""
import numpy as np,json
from scipy.special import expit
from numpy.polynomial.legendre import leggauss
from scipy.optimize import brentq
from validation.rkte_internal11.opacity_diagnostic import E,MI,background,quad_grid
from compose_eos.rkte_neutrino_kinetics import response,transport,muf,blocking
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
        n=cen['n'][0]*(1-cen['Y'][0]);T=cen['T'][0];m=MI([T,np.log(cen['n'][0]),cen['Y'][0]]).ravel()[0]
        q=20.;om=np.array([1.,3.,8.,15.]);mu=muf(n,m,T)
        r=response(n,m,T,q,om,48,mu);a=response(n,m,T,q,-om,48,mu)
        err=np.max(abs(a/np.maximum(r*np.exp(-om/T),1e-300)-1))
        x,w=leggauss(160);v=response(n,m,T,np.full_like(x,q),x*q,48,mu);integral=q*np.dot(w,v)
        static=float(blocking(n,m,T,[q],96)[0][0])
        rec['checks']=dict(detailed_balance_rel=float(err),sum_rule=float(integral),static=static,relative=float(abs(integral/static-1)))
        out.append(rec);open('dynamic_opacity_results.json','w').write(json.dumps(out,indent=2));print('CHECKS',rec['checks'],flush=True)
if __name__=='__main__':main()
