"""Finite data, positive relaxation measures, and continuous-rate dual bounds.

Run from any directory with Python/Numpy/Scipy/mpmath. No network access.
"""
from pathlib import Path
import json, math, hashlib, time
import numpy as np
from scipy.optimize import linprog, minimize_scalar
from mpmath import mp, iv

ROOT = Path(__file__).resolve().parent
DATA = ROOT/'data/gfz_fs1.json'

def load_data():
    a=json.loads(DATA.read_text());w,gp,gpp=np.array(a['data']).T
    if len(w)!=17: raise ValueError('This constructor is locked to the17-row G30M case; the verifier supports general finite dimensions.')
    return a,w,gp,gpp,float(a['eta'][0]),float(a['eta'][1])

def matrix(lam):
    a,w,gp,gpp,lo,hi=load_data()
    z=np.asarray(lam,float)
    A1=hi/gp[:,None]*z*w[:,None]**2/(z*z+w[:,None]**2)
    A2=hi/gpp[:,None]*w[:,None]*z*z/(z*z+w[:,None]**2)
    return np.r_[A1,A2]

def solve_grid(t=1000.,N=4096,inward=0.):
    a,w,gp,gpp,lo,hi=load_data()
    lam=np.geomspace(1e-10,1e8,N)
    A=np.c_[matrix(lam),np.r_[np.zeros(len(w)),hi*w/gpp],np.zeros(2*len(w))]
    c=np.r_[t*lam*np.exp(-t*lam),0.,0.]
    B=np.r_[A,-A,np.ones((1,N+2)),-np.ones((1,N+2))]
    b=np.r_[np.full(2*len(w),1.02),np.full(2*len(w),-.98),1.,-lo/hi]
    r=linprog(-c,A_ub=B,b_ub=b-inward,bounds=(0,None),method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
    assert r.success,r.message
    y=-r.ineqlin.marginals
    return lam,r,y,b

def potential(lam,y,t=1000.):
    m=34
    lam=np.atleast_1d(lam)
    return y[-2]-y[-1]+(y[:m]-y[m:2*m])@matrix(lam)-t*lam*np.exp(-t*lam)

def explore():
    a,w,gp,gpp,lo,hi=load_data()
    lam,r,y,b=solve_grid()
    x=np.linspace(-30,25,100001)
    g=potential(np.exp(x),y)
    ii=np.flatnonzero((g[1:-1]<g[:-2])&(g[1:-1]<g[2:]))+1
    opt=[]
    for i in ii:
        q=minimize_scalar(lambda s:potential(np.exp(s),y)[0],bounds=(x[i-1],x[i+1]),method='bounded',options={'xatol':1e-14})
        opt.append((q.x,q.fun))
    coef=y[:34]-y[34:68]
    M=np.sum(np.abs(coef[:17])*hi*w/(2*gp))+np.sum(np.abs(coef[17:])*hi*w/gpp*2/(3*np.sqrt(3)))+1/math.e+12/math.e**2+27/math.e**3
    out={'data_sha256':hashlib.sha256(DATA.read_bytes()).hexdigest(),'time_s':1000,'dual':y.tolist(),'raw_dual_bound':float(y@b*hi/1000),'grid_primal':float(-r.fun*hi/1000),'curvature_bound_float':M,'minima':opt,'active_dual':[(int(i),float(v)) for i,v in enumerate(y) if v>0], 'support':[[float(lam[i]),float(hi*r.x[i])] for i in range(len(lam)) if r.x[i]>1e-10]}
    (ROOT/'explore.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))

def interval_certificate(delta='0.000002'):
    """Proof-producing continuum repair of an arbitrary nonnegative LP dual.

    Coefficients are the exact decimals serialised from the solver output.
    Interval arithmetic encloses their rational/exponential evaluation. A
    global second-derivative estimate certifies every interval, not just nodes.
    """
    start=time.perf_counter()
    mp.dps=80;iv.dps=50
    dat,w,gp,gpp,lo,hi=load_data()
    raw=json.loads((ROOT/'explore.json').read_text())
    assert raw['data_sha256']==hashlib.sha256(DATA.read_bytes()).hexdigest()
    assert dat['eta']==[23100.,23400.] and len(w)==17 and raw['time_s']==1000
    yy=[iv.mpf(str(v)) for v in raw['dual']]
    assert all(mp.mpf(y._mpi_[0])>=0 for y in yy)
    ww=[iv.mpf(str(v)) for v in w]
    pp=[iv.mpf(str(v)) for v in gp]
    qq=[iv.mpf(str(v)) for v in gpp]
    H=iv.mpf('23400');T=iv.mpf('1000');D=iv.mpf(delta)
    a=[yy[i]-yy[34+i] for i in range(34)]
    const=yy[-2]-yy[-1]
    active=[i for i,v in enumerate(raw['dual'][:34]) if v or raw['dual'][34+i]]
    def low(v):return mp.mpf(v._mpi_[0])
    def high(v):return mp.mpf(v._mpi_[1])
    def hs(x):
        lam=iv.exp(iv.mpf(x));s=const-T*lam*iv.exp(-T*lam)
        for i in active:
            j=i%17;wj=ww[j]
            k=H/pp[j]*lam*wj**2/(lam**2+wj**2) if i<17 else H/qq[j]*wj*lam**2/(lam**2+wj**2)
            s+=a[i]*k
        return s
    # Global curvature of sech, logistic and z exp(-z).
    curvature=iv.mpf(0)
    for j in range(17):
        curvature+=abs(a[j])*H*ww[j]/(2*pp[j])+abs(a[17+j])*H*ww[j]/qq[j]*2/(3*iv.sqrt(3))
    curvature+=iv.exp(-1)+12*iv.exp(-2)+27*iv.exp(-3)
    assert high(curvature)<4
    M=iv.mpf(4)
    left,right=-30,25
    # Every recursive endpoint is a dyadic rational and exactly represented.
    cache={}
    def at(x):
        if x not in cache:cache[x]=hs(x)
        return cache[x]
    stack=[(mp.mpf(left),mp.mpf(right))];leaves=[];count=0;worst=mp.inf
    while stack:
        l,r=stack.pop();fl,fr=at(l),at(r)
        # The entire margin arithmetic remains outward rounded.
        lb=low(iv.mpf(min(low(fl),low(fr)))+D-M*iv.mpf(r-l)**2/8)
        if lb>=0:
            leaves.append((str(l),str(r),mp.nstr(lb,24)));worst=min(worst,lb)
        else:
            assert r-l>mp.mpf('1e-12'),'Cannot certify requested repair'
            mid=(l+r)/2;stack.extend([(l,mid),(mid,r)])
        count+=1
    # Analytic end intervals: zero rate and arbitrarily high rate included.
    ell=iv.exp(left);upper=iv.exp(right)
    left_lb=const+D-T*ell
    for j in range(17):
        left_lb-=abs(a[j])*H/pp[j]*ell+abs(a[17+j])*H/(qq[j]*ww[j])*ell**2
    right_limit=const+sum((a[17+j]*H*ww[j]/qq[j] for j in range(17)),iv.mpf(0))
    right_lb=right_limit+D-T*upper*iv.exp(-T*upper)
    for j in range(17):
        right_lb-=abs(a[j])*H*ww[j]**2/(pp[j]*upper)+abs(a[17+j])*H*ww[j]**3/(qq[j]*upper**2)
    assert low(left_lb)>0 and low(right_lb)>0
    bb=[iv.mpf('1.02')]*34+[iv.mpf('-.98')]*34+[iv.mpf(1),-iv.mpf(23100)/H]
    obj=(sum((yy[i]*bb[i] for i in range(70)),iv.mpf(0))+D)*H/T
    # Strictly feasible, interior-tolerance grid solution, independently evaluated.
    lam,r,y,b=solve_grid(inward=1e-8)
    supp=[(str(lam[i]),str(r.x[i])) for i in range(len(lam)) if r.x[i]>0]
    assert r.x[-1]==0,'A zero-rate viscosity atom is not a regular positive-rate witness'
    solvent=iv.mpf(str(r.x[-2]));eta=sum((iv.mpf(v) for l,v in supp),solvent)
    residuals=[]
    vals=[]
    for j in range(17):
        vs=iv.mpf(0);vl=solvent*H*ww[j]/qq[j]
        for l,v in supp:
            L=iv.mpf(l);V=iv.mpf(v)
            vs+=V*H/pp[j]*L*ww[j]**2/(L**2+ww[j]**2)
            vl+=V*H/qq[j]*ww[j]*L**2/(L**2+ww[j]**2)
        vals.extend([vs,vl])
        residuals.extend([vs-iv.mpf('1.02'),iv.mpf('.98')-vs,vl-iv.mpf('1.02'),iv.mpf('.98')-vl])
    residuals.extend([eta-1,iv.mpf(23100)/H-eta])
    max_violation=max(high(v) for v in residuals)
    assert max_violation<0
    primal=sum((H*iv.mpf(v)*iv.mpf(l)*iv.exp(-T*iv.mpf(l)) for l,v in supp),iv.mpf(0))
    out={'method':'Outward-rounded 50-decimal interval evaluation; analytic global log-rate curvature M=4; chord remainder and two analytic tails',
         'time_s':1000,'delta_dimensionless':delta,'curvature_upper':mp.nstr(high(curvature),30),'curvature_used':'4',
         'x_domain':[left,right],'accepted_intervals':len(leaves),'evaluated_nodes':len(cache),
         'min_interval_margin':mp.nstr(worst,30),'left_tail_margin':mp.nstr(low(left_lb),30),'right_tail_margin':mp.nstr(low(right_lb),30),
         'continuum_upper_Pa':[mp.nstr(low(obj),45),mp.nstr(high(obj),45)],
         'published_upper_ceiling_Pa':'1.824603',
         'regular_witness_Pa':[mp.nstr(low(primal),45),mp.nstr(high(primal),45)],
         'witness_max_normalized_constraint_violation':mp.nstr(max_violation,30),
         'witness_support_lambda_normalized_viscosity':supp,'witness_solvent_normalized':str(r.x[-2]),'witness_eta_Pas':[mp.nstr(low(eta*H),30),mp.nstr(high(eta*H),30)],
         'absolute_gap_Pa':mp.nstr(high(obj)-low(primal),30),'relative_gap':mp.nstr((high(obj)-low(primal))/low(primal),30),
         'data_sha256':hashlib.sha256(DATA.read_bytes()).hexdigest(),'dual_decimal':raw['dual'],
         'runtime_s':time.perf_counter()-start,'precision_decimal':50,'scope':'Conditional on positive relaxation spectrum, finite viscosity and the specified deterministic engineering intervals; no long-time measurement or confidence claim.'}
    (ROOT/'certificate.json').write_text(json.dumps(out,indent=2))
    (ROOT/'interval_partition.json').write_text(json.dumps(leaves,separators=(',',':')))
    print(json.dumps({k:v for k,v in out.items() if not k.startswith('dual') and not k.startswith('witness_support')},indent=2))

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data',type=Path,default=DATA)
    parser.add_argument('--output',type=Path,default=ROOT)
    parser.add_argument('--certify',action='store_true')
    args=parser.parse_args();DATA=args.data.resolve();ROOT=args.output.resolve();ROOT.mkdir(parents=True,exist_ok=True)
    if args.certify:interval_certificate()
    else:explore()
