"""SFHo npe constant local-temperature hydrostatic *core* slices.
Fixed cutoff n>=0.158 fm^-3. No crust, no Tolman equilibrium, no stability claim.
"""
import sys,json
import numpy as np
from pathlib import Path
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
from sfho_isochore import lepton,HC,MN
G=6.67430e-11;C=299792458.;MS=1.98847e30
conv=G/C**4*1.602176634e32*1e6
ms_km=G*MS/C**2/1000
def extract(p):
    T=np.loadtxt(p/'eos.t',skiprows=2);n=np.loadtxt(p/'eos.nb',skiprows=2);Y=np.loadtxt(p/'eos.yq',skiprows=2)
    ts={1,38,43};ns={i+1 for i,x in enumerate(n) if .15<=x<=1.8}
    rows=[]
    with (p/'eos.thermo').open() as f:
        next(f)
        for l in f:
            z=l.split();i,j,k=map(int,z[:3])
            if i in ts and j in ns:rows.append([T[i-1],n[j-1],Y[k-1],*map(float,[z[3],z[4],z[6],z[9]])])
    return np.array(rows)
def model(rows,T):
    a=rows[rows[:,0]==T];out=[]
    for n in np.unique(a[:,1]):
        z=a[a[:,1]==n];z=z[z[:,2].argsort()];p=PchipInterpolator(z[:,2],z[:,3:],axis=0)
        def fun(y):return -MN*p(y)[2]-lepton(n,y,T)[0]
        y=brentq(fun,z[0,2],z[-1,2]);pb,ent,Q4,Q7=p(y);mu,f,s=lepton(n,y,T);pe=mu*n*y-n*f;ee=n*(f+T*s)
        out.append([n,y,n*pb+pe,n*MN*(1+Q7)+ee,fun(y)])
    return np.array(out)
def integrate(a,nc,ncut,rtol=1e-9,max_step=.05):
    n,y,p,e,aff=a.T;P=p*conv;E=e*conv
    if np.any(np.diff(P)<=0) or np.any(np.diff(E)<=0):raise ValueError('nonmonotone slice')
    pc=float(PchipInterpolator(n,P)(nc));ps=float(PchipInterpolator(n,P)(ncut))
    en=PchipInterpolator(P,E,extrapolate=False);nb=PchipInterpolator(P,n,extrapolate=False)
    ec=float(en(pc));r0=1e-5;m0=4*np.pi/3*ec*r0**3
    def rhs(r,x):
        m,P=x;P=np.clip(P,ps,pc);rho=float(en(P));return [4*np.pi*r*r*rho,-(rho+P)*(m+4*np.pi*r**3*P)/(r*(r-2*m))]
    def event(r,x):return x[1]-ps
    event.terminal=True;event.direction=-1
    s=solve_ivp(rhs,(r0,40),[m0,pc],events=event,rtol=rtol,atol=[1e-11,1e-13],max_step=max_step,dense_output=True)
    if not s.success or len(s.t_events[0])!=1:raise RuntimeError(s.message)
    r=s.t[-1];m=s.y[0,-1];rr=np.linspace(r0,r,81);v=s.sol(rr);nn=nb(np.clip(v[1],ps,pc))
    return dict(nc=float(nc),ncut=float(ncut),M_core=float(m/ms_km),R_core=float(r),Pcut_MeVfm3=float(ps/conv),profile=np.column_stack([rr,nn,v[0]/ms_km]).tolist())
def main():
    a=extract(Path(sys.argv[1]));np.save('sfho_core_table_raw.npy',a);out=[]
    for T in np.unique(a[:,0]):
        b=model(a,T);ncut=b[0,0];ncut2=b[2,0];runs=[]
        for nc in np.geomspace(.24,1.5,32):
            r=integrate(b,nc,ncut);r.pop('profile');runs.append(r)
        sel=integrate(b,.9,ncut);ref=integrate(b,.9,ncut,1e-11,.025);cut=integrate(b,.9,ncut2)
        d=dict(T=float(T),rows=b.tolist(),sequence=runs,anchor=sel,anchor_fine=ref,inner_cutoff=cut,affinity_max=float(np.max(abs(b[:,-1]))))
        out.append(d);print('TOV',T,[(x['M_core'],x['R_core'],x['ncut']) for x in [sel,ref,cut]],'maxM',max(x['M_core'] for x in runs),flush=True)
    Path('sfho_core_tov.json').write_text(json.dumps(out,indent=2))
if __name__=='__main__':main()
