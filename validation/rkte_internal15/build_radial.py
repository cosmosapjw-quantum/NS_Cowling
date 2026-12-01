"""Reuse G05 conforming radial FEM on the source-locked Internal13 star.
Frozen s,Ye,Ymu core n>=.22; effective equilibrium crust compressibility.
No radiation stress in background or mode stiffness. Signed omega^2 retained.
"""
import numpy as np,json,time
from pathlib import Path
from scipy.interpolate import PchipInterpolator
from scipy.linalg import eigh
from concurrent.futures import ProcessPoolExecutor
from compose_eos.rkte_multilepton import BaryonFit,EquilibriumBarotrope
from compose_eos.rkte_transported_radial import background
from compose_eos.rkte_lagrangian_star import CONV,MSKM
from compose_modes.radial import RadialProblem,C_KM
ROWS=json.load(open('beta_slices.json'));RAW=np.load('sfho_slices.npy');M=BaryonFit(ROWS,RAW)
core=json.load(open('npemu_129_core.json'))
S=.08
def job(q):
    n,T,Ye,Ymu=[q[k] for k in ['n','T','Ye','Ymu']];Y=[Ye,Ymu]
    def ev(h):
        p=M.matter(n*np.exp(h),T,*Y);m=M.matter(n*np.exp(-h),T,*Y)
        t=M.matter(n,T+h,*Y);b=M.matter(n,T-h,*Y)
        pn=(p['p']-m['p'])/(2*h);sn=(p['s']-m['s'])/(2*h)
        pt=(t['p']-b['p'])/(2*h);st=(t['s']-b['s'])/(2*h)
        return pn-pt*sn/st,pn,st
    a=ev(1e-4);b=ev(5e-5)
    return [n,a[0],b[0],abs(a[0]-b[0])/abs(b[0]),b[2]]
class Radius:
    def __init__(self,R):self.R=R
    def state_at_radius(self,r):return r
class Assembly:
    assemble=RadialProblem.assemble
    def __init__(self,bg,bar,K):self.R=bg['R'];self.background=Radius(self.R);self.bg=bg;self.bar=bar;self.K=K
    def coeff(self,r):
        # lookup of batched actual background at identical G05 quadrature nodes
        a=self.points[r]
        return a
    def matrix(self,N,k):
        t,w=np.polynomial.legendre.leggauss(4)
        rr=np.array([((i+(1+v)*.5)/N)*self.R for i in range(N) for v in t])
        a=self.bg['eval'](rr);n=a['n'];P=a['p'];h=n*a['e']+P;B=a['B'];nu=a['nu'];g=a['g'];x=rr/self.R
        kap=np.empty(len(n))
        for i,z in enumerate(n):
            if z>=.22:kap[i]=self.K(np.log(z))
            else:
                d=1e-5;kap[i]=(self.bar.scalar(z*np.exp(d),S)[1]-self.bar.scalar(z*np.exp(-d),S)[1])/(2*d)
        chi=kap/h
        if np.min(chi)<=0 or np.max(chi)>=1:raise ValueError(('frozen sound speed',min(chi),max(chi)))
        self.points={float(r):(float(p),float(q),float(w0)) for r,p,q,w0 in zip(rr,kap*CONV*np.exp(3*nu)/np.sqrt(B)/x**2,h*CONV*np.exp(3*nu)/np.sqrt(B)/x**2*self.R**2*(g*g+4*g/rr-8*np.pi*P*CONV/B),h*CONV*np.exp(nu)/B**1.5/x**2)}
        # G05 uses x=(i+a)*dx, multiplication rounding may differ from division.
        self.points={float((i+(1+v)*.5)*(1./N)*self.R):self.points[float(((i+(1+v)*.5)/N)*self.R)] for i in range(N) for v in t}
        K,M=self.assemble(N,k)
        lam,U=eigh(K,M,subset_by_index=(0,k-1),driver='gvx')
        f=np.sign(lam)*np.sqrt(abs(lam))*C_KM/self.R/(2*np.pi)
        err=[float(np.linalg.norm(K@u-l*M@u)/max(np.linalg.norm(K@u)+abs(l)*np.linalg.norm(M@u),1e-300)) for l,u in zip(lam,U.T)]
        return f,U,chi,err
def main():
 start=time.perf_counter()
 bar=EquilibriumBarotrope(ROWS,RAW,core,S,True)
 with ProcessPoolExecutor(max_workers=8) as p:a=np.array(list(p.map(job,[q for q in core if q['n']>=.20])))
 np.save('frozen_K.npy',a)
 k=PchipInterpolator(np.log(a[:,0]),a[:,2]);p=np.load('npemu_129.npz')['profile'];nc=float(p[0,3]);x=p[:,0]/p[-1,0]
 bg=background(bar,nc,x,np.full(len(x),S),p[:,5],rtol=1e-9)
 obj=Assembly(bg,bar,k);out=[]
 for N in [96,192,384]:
    f,U,c,err=obj.matrix(N,4);r=np.linspace(0,bg['R'],N+1)
    # zeta=x^3*y; xi=e^nu*zeta/r^2 up to common constant; physical
    # proper velocity beta = exp(-nu)/sqrt(B) * dot xi / c.
    z=r/bg['R'];v=U[:,0];v=v if v[1]>0 else -v
    b=bg['eval'](np.clip(r[1:-1],1.01e-5,bg['R']*(1-1e-7)))
    shape=np.r_[0.,z[1:-1]*v[1:-1]/np.sqrt(b['B']),v[-1]/np.sqrt(1-2*bg['M']*MSKM/bg['R'])]
    shape/=np.max(abs(shape))
    # accurate kinetic inertia integral for unit max beta using same quadrature nodes
    t,w=np.polynomial.legendre.leggauss(4);rq=((np.arange(N)[:,None]+(1+t)/2)/N*bg['R']).ravel()
    b=bg['eval'](rq);xq=rq/bg['R'];beta=xq*np.interp(xq,z,v)/np.sqrt(b['B']);beta/=np.max(abs(np.r_[z[1:-1]*v[1:-1]/np.sqrt(bg['eval'](r[1:-1])['B']),v[-1]/np.sqrt(1-2*bg['M']*MSKM/bg['R'])]))
    wt=np.tile(w*bg['R']/(2*N),N)*4*np.pi*1e54*rq**2/np.sqrt(b['B'])
    I=float(wt@((b['n']*b['e']+b['p'])*np.exp(b['nu'])*beta**2))
    rec=dict(N=N,f=f.tolist(),residual=err,chi_min=float(min(c)),chi_max=float(max(c)),I=I,shape=np.column_stack([r,shape]).tolist())
    out.append(rec);print('RADIAL',N,f,'I',I,'res',max(err),flush=True)
    np.savez_compressed(f'radial_{N}.npz',r=r,beta=shape,f=f)
 obj=dict(M=bg['M'],R=bg['R'],Mb=bg['Mb'],runs=out,K_max_halving=float(max(a[:,3])),K_min_sT=float(min(a[:,4])),runtime=time.perf_counter()-start)
 Path('radial_results.json').write_text(json.dumps(obj,indent=2))
if __name__=='__main__':main()
