"""Fixed-density SFHo npe evolution, T in MeV, time in local seconds.
No muons, photons added externally, trapping, pairing, hydrostatic change.
Electron gas massless in f and m=1e-12 MeV in legacy DU quadrature.
Cubic f interpolation defines all thermodynamic derivatives.
"""
import numpy as np
from scipy.interpolate import RectBivariateSpline
from scipy.optimize import brentq
from scipy.integrate import quad, solve_ivp
from scipy.special import expit
from pathlib import Path
import json,sys,hashlib,time
from concurrent.futures import ProcessPoolExecutor
from compose_eos.rkte_urca_full import rates,HC,HB,G,GA
from compose_eos.rkte_urca_shell import f5,mu_net,MREF
MN=939.56535; MP=938.27201; ML=1e-12
def lepton(n,y,T):
    ne=n*y
    mu=brentq(lambda m:(m**3+np.pi**2*m*T*T)/(3*np.pi**2*HC**3)-ne,0,HC*np.cbrt(3*np.pi**2*ne))
    pe=(mu**4/(12*np.pi**2)+mu*mu*T*T/6+7*np.pi**2*T**4/180)/HC**3
    se=(mu*mu*T/3+7*np.pi**2*T**3/45)/HC**3/n
    return mu,(mu*ne-pe)/n,se
def muf(d,m,t):
    pF=HC*np.cbrt(3*np.pi**2*d);ef=np.hypot(pF,m)
    def density(mu):
        base=max(mu*mu-m*m,0)**1.5/(3*np.pi**2*HC**3) if mu>m else 0
        def dos(x):
            e=mu+t*x
            return e*np.sqrt(max((e-m)*(e+m),0)) if e>m else 0.
        c=quad(lambda x:expit(-x)*(dos(x)-dos(-x)),0,48,epsabs=1e-7,points=[min(48,max(0,(mu-m)/t))])[0]*t/(np.pi**2*HC**3)
        return base+c
    return brentq(lambda mu:density(mu)-d,m-50*t,ef+50*t,xtol=1e-10)
def extract(source):
    T=np.loadtxt(source/'eos.t',skiprows=2);n=np.loadtxt(source/'eos.nb',skiprows=2);Y=np.loadtxt(source/'eos.yq',skiprows=2)
    ts=set(range(23,46));ns={289,296};ys=set(range(3,12));a={}
    for f in ['eos.thermo','eos.micro','eos.compo']:
        with (source/f).open() as g:
            if f=='eos.thermo':next(g)
            for line in g:
                z=line.split();i,j,k=map(int,z[:3])
                if i in ts and j in ns and k in ys:
                    v=a.setdefault((i,j,k),[float(T[i-1]),float(n[j-1]),float(Y[k-1])])
                    if f=='eos.thermo':v.extend(map(float,[z[3],z[4],z[5],z[6],z[8],z[9]]))
                    elif f=='eos.micro':v.extend(map(float,[z[5],z[7]]))
                    else:v.append(int(z[3]))
    rows=sorted(a.values());assert len(rows)==23*2*9 and all(len(r)==12 and r[-1]==3 for r in rows)
    Path('sfho_isochore_rows.json').write_text(json.dumps(rows,separators=(',',':')))
    return np.array(rows)
class EOS:
    def __init__(self,rows,n):
        self.n=n;z=rows[rows[:,1]==n];self.T=np.unique(z[:,0]);self.Y=np.unique(z[:,2]);A=z.reshape(len(self.T),len(self.Y),12)
        self.data=A
        f=A[:,:,7]*MN # remove constant rest mass to improve derivatives
        for i,T in enumerate(self.T):
            for j,y in enumerate(self.Y): f[i,j]+=lepton(n,y,T)[1]
        self.f=RectBivariateSpline(self.T,self.Y,f,kx=3,ky=3,s=0)
        self.mn=RectBivariateSpline(self.T,self.Y,A[:,:,9]*MN)
        self.mp=RectBivariateSpline(self.T,self.Y,A[:,:,10]*MP)
    def state(self,T,y):
        if not (self.T[0]<=T<=self.T[-1] and self.Y[0]<=y<=self.Y[-1]):raise ValueError(('EOS domain',T,y))
        f=self.f.ev(T,y);ft=self.f.ev(T,y,dx=1);fy=self.f.ev(T,y,dy=1);fty=self.f.ev(T,y,dx=1,dy=1)
        c=-T*self.f.ev(T,y,dx=2);e=f-T*ft
        if c<=0:raise ArithmeticError(('nonpositive heat capacity',T,y,c))
        return np.array([e,c,-fy,fy-T*fty,-ft,fty])
    def direct(self,T,y,order=6,cutoff=48):
        e,c,delta,ey,s,fty=self.state(T,y);eta=delta/T;n=self.n
        m=np.array([self.mn.ev(T,y),self.mp.ev(T,y),ML])
        den=n*np.array([1-y,y,y]);mu=np.array([muf(den[0],m[0],T),muf(den[1],m[1],T),lepton(n,y,T)[0]])
        pf=HC*np.cbrt(3*np.pi**2*den);ef=np.hypot(pf,m)
        theta=1. if pf[0]>=pf[1]+pf[2] else max(0,1-3*(pf[1]+pf[2]-pf[0])**2/(8*pf[1]*pf[2]))
        mpi=139.57039
        pref=21/(16*np.pi**9)*G*GA**2*(ef[0]**3*ef[1]/mpi**4)*pf[0]**4*pf[1]/(pf[0]**2+mpi**2)**2*T**7*theta/(HC**3*HB)
        dn,cap,Q=rates(T,m,mu,eta,order=order,cutoff=cutoff)
        mnet=pref*MREF*mu_net(eta)
        mq=pref*T*quad(lambda z:z**3*(f5(z-eta)+f5(z+eta)),0,100+abs(eta),epsabs=1e-7)[0]
        return np.array([dn,cap,Q,mnet,mq])
    def audit(self):
        z=[]
        for i,T in enumerate(self.T[1:-1],1):
            for j,y in enumerate(self.Y[1:-1],1):
                a=self.data[i,j];st=self.state(T,y);mu,fe,se=lepton(self.n,y,T)
                z.append([st[0]-(MN*a[8]+fe+T*se),st[2]-(-MN*a[6]-mu),st[4]-(a[4]+se),st[1]])
        z=np.array(z)
        return dict(max_energy_MeV=float(np.max(abs(z[:,0]))),max_affinity_MeV=float(np.max(abs(z[:,1]))),max_entropy=float(np.max(abs(z[:,2]))),min_cv=float(z[:,3].min()))
def task(a):
    n,T,y,order,cut=a
    return n,T,y,order,cut,*MODELS[n].direct(T,y,order,cut)
def get_table(rows,ns,Ts,Ys,order,cut):
    tasks=[(n,T,y,order,cut) for n in ns for T in Ts for y in Ys]
    with ProcessPoolExecutor(max_workers=4) as pool: result=list(pool.map(task,tasks))
    return np.array(result)
def main():
    source=Path(sys.argv[1]);rows=extract(source);ns=np.unique(rows[:,1])
    global MODELS
    MODELS={n:EOS(rows,n) for n in ns}
    for n,m in MODELS.items():print('EOS_AUDIT',n,json.dumps(m.audit()),flush=True)
    # 9x9 rate grid for each density. Nested 5x5 coarse uses identical domain.
    Ts=np.geomspace(1.45,5.24,9);Ys=np.linspace(.04,.08,9)
    t=time.perf_counter()
    a=get_table(rows,ns,Ts,Ys,6,48);np.save('sfho_rates_grid.npy',a)
    print('GRID_DONE',len(a),time.perf_counter()-t,flush=True)
    # At independent interleaved points, refine the original quadrature.
    val=[(n,T,y,10,64) for n in ns for T in np.sqrt(Ts[:-1]*Ts[1:])[::2] for y in [.0475,.0575,.0675,.0775]]
    with ProcessPoolExecutor(max_workers=4) as pool:b=np.array(list(pool.map(task,val)))
    np.save('sfho_rates_validation.npy',b);print('VALIDATION_DONE',len(b),time.perf_counter()-t,flush=True)
if __name__=='__main__': main()
