"""Source-calibrated instantaneous cooling/reaction direction on a fixed-Mb star.
Uses local V-A DU and neutron-spectator FSA MU on homogeneous-density support.
No neutrino opacity, transport, crust cooling, or full dynamic GR.
"""
import sys,json,numpy as np,time
from pathlib import Path
from scipy.interpolate import PchipInterpolator,RegularGridInterpolator
from concurrent.futures import ProcessPoolExecutor
from compose_eos.rkte_lagrangian_star import *
from compose_eos.rkte_urca_full import rates, G as GF, GA, HB
from compose_eos.rkte_urca_shell import mu_net,MREF
from validation.rkte_internal08.sfho_isochore import muf,lepton
MP=938.27201
I0=11513*np.pi**8/60480
def micro(source):
    ts={1,26,38,43};T=np.loadtxt(source/'eos.t',skiprows=2);n=np.loadtxt(source/'eos.nb',skiprows=2);Y=np.loadtxt(source/'eos.yq',skiprows=2)
    ns={i+1 for i,x in enumerate(n) if .1584<=x<=1.0};ys=set(range(2,16));rows=[]
    with (source/'eos.micro').open() as f:
        for l in f:
            z=l.split();i,j,k=map(int,z[:3])
            if i in ts and j in ns and k in ys:
                if len(z)!=8 or int(z[4])!=10041 or int(z[6])!=11041:raise ValueError('micro schema')
                rows.append([T[i-1],n[j-1],Y[k-1],float(z[5])*MN,float(z[7])*MP])
    a=np.array(sorted(rows));t=np.unique(a[:,0]);n=np.unique(a[:,1]);y=np.unique(a[:,2])
    assert len(a)==len(t)*len(n)*len(y)
    np.save('micro_slice.npy',a)
    return RegularGridInterpolator((t,np.log(n),y),a[:,3:].reshape(len(t),len(n),len(y),2))
def source(n,T,Y,aff,order=6,cut=48):
    m=np.r_[MI([T,np.log(n),Y]).ravel(),1e-12]
    pf=HC*np.cbrt(3*np.pi**2*n*np.array([1-Y,Y,Y]));ef=np.hypot(pf,m)
    mus=np.array([muf(n*(1-Y),m[0],T),muf(n*Y,m[1],T),lepton(n,Y,T)[0]])
    eta=aff/T;d,c,q=rates(T,m,mus,eta,order=order,cutoff=cut)
    th=1 if pf[0]>=pf[1]+pf[2] else max(0,1-3*(pf[1]+pf[2]-pf[0])**2/(8*pf[1]*pf[2]))
    mpi=139.57039
    pref=21/(16*np.pi**9)*GF*GA**2*(ef[0]**3*ef[1]/mpi**4)*pf[0]**4*pf[1]/(pf[0]**2+mpi**2)**2*T**7*th/(HC**3*HB)
    x=eta/np.pi
    gm=pref*MREF*mu_net(eta)
    qm=pref*T*I0*(1+(22020*x*x+5670*x**4+420*x**6+9*x**8)/11513)
    return np.array([d,c,q,gm,qm])
def task(arg):
    n,T,Y,aff=arg;return source(n,T,Y,aff)
def main():
    t0=time.perf_counter()
    raw=np.load('sfho_slices.npy');rows=json.load(open('beta_slices.json'));E=EOS(rows,raw)
    global MI;MI=micro(Path(sys.argv[1]))
    a=raw[(raw[:,1]>=.1584)&(raw[:,1]<=1.0)&(raw[:,2]>=.02)&(raw[:,2]<=.15)]
    a=a[np.lexsort((a[:,2],a[:,1],a[:,0]))];ts=np.unique(a[:,0]);ns=np.unique(a[:,1]);ys=np.unique(a[:,2])
    afftab=RegularGridInterpolator((ts,np.log(ns),ys),a[:,6].reshape(len(ts),len(ns),len(ys)))
    base=match(E,2.1,lambda a:.08,rtol=3e-10,max_step=.08,nprofile=1201);A=base['A']
    Yb=PchipInterpolator(base['profile'][:,0],base['profile'][:,5])
    def ac(a):return np.clip(a,0,A)
    def s0(a):return .08*(1-.15*(ac(a)/A)**2)
    def y0(a):return Yb(ac(a))+.001*(1-ac(a)/A)**2
    z=match(E,2.1,s0,y0,rtol=3e-10,max_step=.08,nprofile=1201);pr=z['profile']
    a,r,m,n,T,Y,s,mu,nu,p,e=pr.T
    # Gate at 0.16 to 0.20, zero source outside; a>=0. Use 81 uniform mass nodes plus the gate crossing.
    gate=lambda n: (lambda x:x*x*(3-2*x))(np.clip((n-.16)/.04,0,1))
    ind=np.unique(np.r_[np.arange(0,len(a),15),len(a)-1,np.where((n>.16)&(n<.2))[0][::3]])
    ind=ind[gate(n[ind])>0];args=[(float(n[j]),float(T[j]),float(Y[j]),float(-mu[j])) for j in ind]
    with ProcessPoolExecutor(max_workers=6) as pool:vals=np.array(list(pool.map(task,args)))
    # Resolve active source on tested points, compare actual tabulated affinity.
    sample=[]
    for k in np.unique(np.linspace(0,len(ind)-1,9).astype(int)):
        j=ind[k];arg=args[k];fine=source(*arg,order=10,cut=64);co=vals[k]
        aff=-MN*float(afftab([T[j],np.log(n[j]),Y[j]]).item())-lepton(n[j],Y[j],T[j])[0]
        alt=source(n[j],T[j],Y[j],aff,order=8,cut=48)
        def net(x):return x[0]-x[1]+x[3]
        def Q(x):return x[2]+x[4]
        sample.append(dict(a=float(a[j]/A),n=float(n[j]),T=float(T[j]),Y=float(Y[j]),aff_model=float(-mu[j]),aff_table=float(aff),quad_net_error=float(abs(net(co)-net(fine))/max(fine[0]+fine[1]+abs(fine[3]),1e-300)),quad_Q_error=float(abs(Q(co)/Q(fine)-1)),alt_net_fraction=float((net(alt)-net(co))/max(co[0]+co[1]+abs(co[3]),1e-300)),alt_Q_rel=float(Q(alt)/Q(co)-1)))
    Gnet=vals[:,0]-vals[:,1]+vals[:,3];Q=vals[:,2]+vals[:,4]
    # Add exact zero at first inactive shell and at surface, interpolate nonnegative Q/n.
    # Multiply rate by gate at all dense profile nodes; no extrapolation outside active interval.
    ai=a[ind];g0=PchipInterpolator(ai,Gnet/n[ind],extrapolate=True);q0=PchipInterpolator(ai,Q/n[ind],extrapolate=True)
    weight=gate(n);aa=np.clip(a,ai[0],ai[-1]);gp=g0(aa)*weight;qp=np.maximum(q0(aa),0)*weight
    lapse=np.exp(nu);dy=lapse*gp;ds=np.divide(-mu*dy-lapse*qp,T,out=np.zeros_like(T),where=T>0)
    sf=PchipInterpolator(a,ds);yf=PchipInterpolator(a,dy)
    direct=-simpson(lapse*lapse*qp,x=a)/(MN*MSKM)
    first=energy_variation(z,lambda a:sf(ac(a)),lambda a:yf(ac(a)))
    dt=min(.02*np.min(s[ds!=0]/abs(ds[ds!=0])),.0002/max(abs(dy)))
    # Keep both signs within EOS validity. h is in distant-observer seconds.
    out=[]
    for h in [dt,dt/2,dt/4]:
        zp=match(E,2.1,lambda a:s0(a)+h*sf(ac(a)),lambda a:y0(a)+h*yf(ac(a)),rtol=3e-10,max_step=.08,nprofile=401)
        zm=match(E,2.1,lambda a:s0(a)-h*sf(ac(a)),lambda a:y0(a)-h*yf(ac(a)),rtol=3e-10,max_step=.08,nprofile=401)
        fd=(zp['M']-zm['M'])/(2*h);fw=(zp['M']-z['M'])/h
        rr=(zp['R']-zm['R'])/(2*h)
        rec=dict(dt=float(h),Mplus=zp['M'],Mminus=zm['M'],Rplus=zp['R'],Rminus=zm['R'],ncplus=zp['nc'],ncminus=zm['nc'],deriv=float(fd),forward=float(fw),Rderiv=float(rr),relative=float(abs(fd-direct)/abs(direct)),Mb_error=float(max(abs(zp['Mb']-2.1),abs(zm['Mb']-2.1))))
        out.append(rec);print('REACTION_STEP',json.dumps(rec),flush=True)
        np.savez_compressed(f'reaction_step_{h:.9g}.npz',plus=zp['profile'],minus=zm['profile'])
    tau_s=float(np.min(s[ds!=0]/abs(ds[ds!=0])));tau_y=float(.01/max(abs(dy)))
    result=dict(scope='fixed-density source evaluated on one nonbarotropic quasistatic background, fixed baryon label directional derivative, not a time-dependent GR solution',base={k:v for k,v in z.items() if k!='profile'},direct=float(direct),first_law=float(first),quadrature_count=len(ind),sample=sample,min_entropy_time_s=tau_s,charge_001_time_s=tau_y,light_crossing_s=float(z['R']*1000/C),max_abs_affinity=float(max(abs(mu))),max_abs_ds=float(max(abs(ds))),max_abs_dY=float(max(abs(dy))),steps=out,runtime_s=time.perf_counter()-t0)
    Path('reaction_results.json').write_text(json.dumps(result,indent=2))
    np.savez_compressed('reaction_source.npz',profile=pr,ds=ds,dy=dy,qp=qp,gp=gp,inds=ind,raw_rates=vals)
    print('REACTION_COMPLETE',json.dumps(result),flush=True)
if __name__=='__main__':main()
