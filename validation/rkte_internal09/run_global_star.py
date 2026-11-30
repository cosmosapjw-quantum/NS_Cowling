import json, numpy as np,time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from scipy.interpolate import PchipInterpolator
from compose_eos.rkte_lagrangian_star import *
ROWS=json.load(open('beta_slices.json'));RAW=np.load('sfho_slices.npy')
E=EOS(ROWS,RAW)
def small(z):return {k:v for k,v in z.items() if k!='profile'}
def seq(job):
 s,nc=job;r=star(E,nc,lambda a:s,rtol=2e-8,max_step=.2,nprofile=3);return dict(s=s,**small(r))
def main():
 t=time.perf_counter()
 # avoid high-density acausal table region; stable branch only, no stability certification.
 with ProcessPoolExecutor(max_workers=6) as p:seqs=list(p.map(seq,[(s,float(nc)) for s in [0,.04,.08,.10] for nc in np.linspace(.24,.9,19)]))
 Path('mr_sequence.json').write_text(json.dumps(seqs,indent=2));print('SEQUENCE',len(seqs),time.perf_counter()-t,flush=True)
 out=[]
 for mb in [1.6,2.1]:
    for s in [0,.04,.08,.10]:
       z=match(E,mb,lambda a:s,rtol=2e-9,max_step=.13,nprofile=801)
       np.savez_compressed(f'profile_{mb}_{s}.npz',profile=z['profile'])
       rec=dict(s=s,**small(z));out.append(rec);print('FIXED_MB',json.dumps(rec),flush=True)
 Path('fixed_mb.json').write_text(json.dumps(out,indent=2))
 # same central density compared with fixed baryon mass and cold tail.
 base=match(E,2.1,lambda a:.08,rtol=3e-10,max_step=.08,nprofile=1601);A=base['A'];Yb=PchipInterpolator(base['profile'][:,0],base['profile'][:,5])
 def frac(a):return np.clip(np.asarray(a)/A,0,1)
 def ss(a):return 1-.3*frac(a)**2
 def yy(a):return (1-frac(a))**2
 def Yfun(a,eta=.003):return Yb(np.clip(a,0,A))+eta*yy(a)
 def calc(s,eta,rtol=3e-10,pp=0.,N=1601):
    return match(E,2.1,lambda a:s*ss(a),lambda a:Yfun(a,eta),rtol=rtol,max_step=.08,nprofile=N,pstop=pp)
 z=calc(.08,.003);np.savez_compressed('nonbarotropic_base.npz',profile=z['profile'])
 p=z['profile'];a,r,m,n,T,Y,S,mu,nu,P,e=p.T
 # Fixed s,Y pressure paths at each profile point.
 mask=n>0
 n2=n[mask];s2=S[mask];y2=Y[mask]
 ehi,phi,*_=E.state(n2*np.exp(1e-5),s2,y2);elo,plo,*_=E.state(n2*np.exp(-1e-5),s2,y2)
 cs=(phi-plo)/(n2*np.exp(1e-5)*ehi-n2*np.exp(-1e-5)*elo)
 # pressure inversion check and thermodynamic derivative check
 er=[];inv=[]
 for N,si,yi,pi in zip(n2[::8],s2[::8],y2[::8],P[mask][::8]):
    v=E.scalar(N,si,yi);d=(E.scalar(N*np.exp(1e-5),si,yi)[0]-E.scalar(N*np.exp(-1e-5),si,yi)[0])/2e-5
    er.append(abs(d-v[1]/N)/max(abs(d),abs(v[1]/N),1e-8));inv.append(abs(E.density(pi,si,yi)/N-1))
 first=[]
 for key in ['s','Y','both']:
    ds=ss if key in ['s','both'] else lambda a:0*a
    dy=(lambda a:.1*yy(a)) if key in ['Y','both'] else lambda a:0*a
    pred=energy_variation(z,ds,dy)
    for h in [.004,.002,.001]:
       dS=h if key in ['s','both'] else 0.;dY=.1*h if key in ['Y','both'] else 0.
       zp=calc(.08+dS,.003+dY,N=3);zm=calc(.08-dS,.003-dY,N=3)
       fd=(zp['M']-zm['M'])/(2*h)
       rec=dict(key=key,h=h,pred=float(pred),fd=float(fd),relative=float(abs(fd-pred)/max(abs(pred),1e-15)),Mplus=zp['M'],Mminus=zm['M'],Mb_error=max(abs(zp['Mb']-2.1),abs(zm['Mb']-2.1)))
       first.append(rec);Path('first_law_partial.json').write_text(json.dumps(first,indent=2));print('FIRSTLAW',json.dumps(rec),flush=True)
 # Finite pressure surface: same prescribed profiles, hold baryon mass, fixed external wall pressure.
 cut=.3;zcut=calc(.08,.003,pp=cut,N=1601);h=.002
 zp=calc(.08+h,.003,pp=cut,N=3);zm=calc(.08-h,.003,pp=cut,N=3)
 dr=(zp['R']-zm['R'])/(2*h);fd=(zp['M']-zm['M'])/(2*h);pred=energy_variation(zcut,ss,lambda a:0*a)
 wall=-4*np.pi*zcut['R']**2*cut*CONV*dr/MSKM
 bound=dict(cut=cut,pred=float(pred),wall=float(wall),fd=float(fd),rel=float(abs(pred+wall-fd)/abs(fd)),relative_without_wall=float(abs(pred-fd)/abs(fd)),dr=float(dr),**small(zcut))
 print('WALL',json.dumps(bound),flush=True)
 # matched cold tail sensitivity, alternate join at 1e-5 using same high density anchor.
 tail=EOS(ROWS,RAW,cut=1e-5);ta=match(tail,2.1,lambda a:.08,rtol=2e-9,max_step=.13,nprofile=401)
 # fixed nc variation from the same high-entropy reference.
 zs=star(E,base['nc'],lambda a:0,rtol=3e-10,max_step=.08,nprofile=401)
 # equilibrium first-law differential of M vs s on fixed Mb for comparison.
 eqpred=energy_variation(base,lambda a:np.ones_like(a),lambda a:0*a)
 eplus=match(E,2.1,lambda a:.082,rtol=3e-10,max_step=.08,nprofile=3);eminus=match(E,2.1,lambda a:.078,rtol=3e-10,max_step=.08,nprofile=3)
 eqfd=(eplus['M']-eminus['M'])/.004
 out=dict(audit=E.audit(),sequence_count=len(seqs),fixed_mb=out,base=small(base),nonbarotropic=small(z),first_law=first,wall=bound,tail=small(ta),fixed_nc_cold=small(zs),eq_derivative=dict(pred=float(eqpred),fd=float(eqfd)),max_pressure_inverse_rel=float(max(inv)),max_pressure_energy_derivative_rel=float(max(er)),cs2_path=[float(cs.min()),float(cs.max())],runtime_s=time.perf_counter()-t)
 Path('stellar_results.json').write_text(json.dumps(out,indent=2));print('COMPLETE',json.dumps({k:v for k,v in out.items() if k not in ['first_law','fixed_mb']}),flush=True)
if __name__=='__main__':main()
