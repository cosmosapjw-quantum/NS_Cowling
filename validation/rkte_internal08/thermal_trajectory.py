"""Thermo-chemical trajectory, fixed density, proper time. Internal08.
Independent variables T= k_B temperature [MeV], Y charge fraction.
Energy e excludes common neutron rest mass; rate per volume / n.
"""
import numpy as np, json
from scipy.interpolate import RectBivariateSpline
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from pathlib import Path
from sfho_isochore import EOS,HC,HB,G,GA,MN,MP,ML
from compose_eos.rkte_urca_shell import mu_net, MREF, f5
from scipy.integrate import quad
from compose_eos.rkte_thermochemical import thermal_rhs
I0=11513*np.pi**8/60480
def mu_terms(eos,T,Y):
    n=eos.n;eta=eos.state(T,Y)[2]/T
    m=np.array([eos.mn.ev(T,Y),eos.mp.ev(T,Y),ML])
    pf=HC*np.cbrt(3*np.pi**2*n*np.array([1-Y,Y,Y]));ef=np.hypot(pf,m)
    th=1 if pf[0]>=pf[1]+pf[2] else max(0,1-3*(pf[1]+pf[2]-pf[0])**2/(8*pf[1]*pf[2]))
    mpi=139.57039
    pref=21/(16*np.pi**9)*G*GA**2*(ef[0]**3*ef[1]/mpi**4)*pf[0]**4*pf[1]/(pf[0]**2+mpi**2)**2*T**7*th/(HC**3*HB)
    x=eta/np.pi
    q=I0*(1+(22020*x*x+5670*x**4+420*x**6+9*x**8)/11513)
    g=I0*(44040*x+22680*x**3+2520*x**5+72*x**7)/(34539*np.pi)
    return pref*g,pref*T*q,pref*MREF
class Source:
    def __init__(self,eos,a,step=1):
        self.eos=eos;self.n=eos.n
        a=a[a[:,0]==self.n];t=np.unique(a[:,1]);y=np.unique(a[:,2]);r=a[:,5:].reshape(len(t),len(y),5)
        t=t[::step];y=y[::step];r=r[::step,::step]
        dn,cap,q,_,_=r.transpose(2,0,1)
        # Fitted quantities: total DU rate, decay fraction, emissivity. Tiny
        # unresolved branch remains a bounded diagnostic; no log(0).
        N=dn+cap
        if np.any(N<=0) or np.any(q<=0):raise ValueError('unresolved total DU integral')
        self.N=RectBivariateSpline(np.log(t),y,np.log(N))
        self.fr=RectBivariateSpline(np.log(t),y,dn/N)
        self.Q=RectBivariateSpline(np.log(t),y,np.log(q))
        self.domain=(t[0],t[-1],y[0],y[-1])
    def vals(self,T,Y):
        tl,th,yl,yh=self.domain
        if not (tl<=T<=th and yl<=Y<=yh):raise ValueError(('rate domain',T,Y))
        t=np.log(T);N=np.exp(self.N.ev(t,Y));f=np.clip(self.fr.ev(t,Y),0.,1.)
        g,mq,scale=mu_terms(self.eos,T,Y)
        return N*(2*f-1)+g,np.exp(self.Q.ev(t,Y))+mq,N,scale
    def stationary(self,T):
        yl,yh=self.domain[2:];return brentq(lambda y:self.vals(T,y)[0],yl,yh,xtol=1e-13)
    def rhs(self,t,z,feedback=True):
        T,Y=z[0],z[1];e,c,delta,ey,entropy,_=self.eos.state(T,Y);g,Q,_,_=self.vals(T,Y);dy=g/self.n
        if feedback:return thermal_rhs(T,self.n,c,ey,delta,g,Q)
        return np.array([(-Q/self.n-ey*dy*feedback)/c,dy,Q/self.n,(delta*dy-Q/self.n)/T])
    def rhs_scaled(self,t,x):
        z=np.array([x[0]*5,x[1]*.01,0.,0.]);r=self.rhs(t,z);return r[:2]/np.array([5,.01])
    def jac(self,t,x,h=1e-5):
        J=np.empty((2,2))
        for k in range(2):
            v=np.eye(2)[k]*h;J[:,k]=(self.rhs_scaled(t,x+v)-self.rhs_scaled(t,x-v))/(2*h)
        return J
def evolution(s,T0,y0,rtol=1e-9,feedback=True):
    def event(t,z):return z[0]-1.6
    event.terminal=True;event.direction=-1
    r=solve_ivp(lambda t,z:s.rhs(t,z,feedback),(0,1e7),[T0,y0,0.,0.],method='Radau',rtol=rtol,atol=[rtol*1e-2,rtol*1e-3,rtol*1e-3,rtol*1e-3],events=event,dense_output=True)
    if not r.success or len(r.t_events[0])!=1:raise RuntimeError(r.message)
    t=r.t[-1];z=r.y[:,-1];e0,c0,del0,ey0,ss0,_=s.eos.state(T0,y0);e1,c1,del1,ey1,ss1,_=s.eos.state(*z[:2])
    # log-spaced time samples plus zero; endpoint diagnostics.
    tt=np.r_[0.,np.geomspace(max(t*1e-6,1e-9),t,120)]
    zz=r.sol(tt).T
    diag=[]
    for row in zz:
        T,Y=row[:2];g,Q,N,scale=s.vals(T,Y);es,c,delta,ey,entropy,_=s.eos.state(T,Y)
        diag.append([s.stationary(T),delta,ey*g/Q,delta*g/Q,c])
    ar=np.column_stack([tt,zz,np.array(diag)])
    return r,ar,dict(time_s=float(t),Y_final=float(z[1]),energy_res=float(e1-e0+z[2]),entropy_res=float(ss1-ss0-z[3]),energy_loss=float(z[2]),Y_lag_max=float(np.max(abs(ar[:,2]-ar[:,5]))),max_abs_feedback=float(np.max(abs(ar[:,7]))),min_Tdot=float(min(s.rhs(t,z) [0] for t,z in zip(tt,zz))),max_Tdot=float(max(s.rhs(t,z)[0] for t,z in zip(tt,zz))))
def tangent(s,r,T0,Y0):
    t=r.t[-1];x0=np.array([T0/5,Y0/.01])
    def f(t,z):
        x=z[:2];J=s.jac(t,x);P=z[2:6].reshape(2,2);return np.r_[s.rhs_scaled(t,x),(J@P).ravel(),np.max(np.linalg.eigvals(J).real)]
    sol=solve_ivp(f,(0,t),np.r_[x0,np.eye(2).ravel(),0.],method='Radau',rtol=1e-9,atol=1e-11)
    assert sol.success
    P=sol.y[2:6,-1].reshape(2,2);errors=[]
    for h in [1e-4,3e-5,1e-5]:
        F=[]
        for i in range(2):
            v=np.eye(2)[i]*h
            a=solve_ivp(s.rhs_scaled,(0,t),x0+v,method='Radau',rtol=1e-12,atol=1e-13)
            b=solve_ivp(s.rhs_scaled,(0,t),x0-v,method='Radau',rtol=1e-12,atol=1e-13)
            assert a.success and b.success;F.append((a.y[:,-1]-b.y[:,-1])/(2*h))
        errors.append(float(np.linalg.norm(np.array(F).T-P)/np.linalg.norm(P)))
    # Independent energy coordinates: evolve e and Y; infer T from monotonic e(T,Y).
    e0=s.eos.state(T0,Y0)[0]
    def energy_rhs(t,z):
        e,y=z;T=brentq(lambda T:s.eos.state(T,y)[0]-e,s.eos.T[0],s.eos.T[-1],xtol=1e-11)
        g,Q,*_=s.vals(T,y);return [-Q/s.n,g/s.n]
    en=solve_ivp(energy_rhs,(0,t),[e0,Y0],method='Radau',rtol=2e-10,atol=1e-11,first_step=min(t/10000,1e-8))
    assert en.success
    Ef,Yf=en.y[:,-1];Tf=brentq(lambda T:s.eos.state(T,Yf)[0]-Ef,s.eos.T[0],s.eos.T[-1],xtol=1e-11)
    return dict(P=P.tolist(),singular_values=np.linalg.svd(P,compute_uv=False).tolist(),instant_abscissa_exp=float(np.exp(sol.y[-1,-1])),finite_difference_relative_errors=errors,energy_coordinate_T_error=float(abs(Tf-r.y[0,-1])),energy_coordinate_Y_error=float(abs(Yf-r.y[1,-1])))
def main():
    rows=np.array(json.loads(Path('sfho_isochore_rows.json').read_text()));a=np.load('sfho_rates_grid.npy');v=np.load('sfho_rates_validation.npy');res=[]
    max_pol=0.
    for eta in [0.,.1,1.,3.,6.,10.]:
        q=quad(lambda z:z**3*(f5(z-eta)+f5(z+eta)),0,100+eta)[0];x=eta/np.pi
        qa=I0*(1+(22020*x*x+5670*x**4+420*x**6+9*x**8)/11513)
        ga=I0*(44040*x+22680*x**3+2520*x**5+72*x**7)/(34539*np.pi)
        max_pol=max(max_pol,abs(qa/q-1),abs(ga-MREF*mu_net(eta))/max(abs(ga),1.))
    print('MU_POLY',max_pol,flush=True)
    for n in np.unique(rows[:,1]):
        eos=EOS(rows,n);s=Source(eos,a);co=Source(eos,a,2)
        errs=[]
        for z in v[v[:,0]==n]:
            _,T,y,_,_,dn,cap,Q,gm,qm=z;g,q,N,scale=s.vals(T,y)
            errs.append([abs(g-(dn-cap+gm))/max(dn+cap+abs(gm)+scale,1e-300),abs(q/(Q+qm)-1)])
        T0=4.7863009;ythermo=brentq(lambda y:eos.state(T0,y)[2],.04,.08);ykin=s.stationary(T0)
        rec=dict(n=float(n),eos=eos.audit(),validation_max=np.max(errs,axis=0).tolist(),T0=T0,Y_thermo=float(ythermo),Y_stationary=float(ykin),runs=[])
        for key,y0 in [('stationary',ykin),('thermodynamic',ythermo),('neutron_rich',ykin-.006)]:
            rr,ar,ss=evolution(s,T0,y0);rc,ac,sc=evolution(co,T0,y0);rt,at,st=evolution(s,T0,y0,rtol=1e-7);rn,an,sn=evolution(s,T0,y0,feedback=False)
            ss.update(key=key,Y0=float(y0),coarse=sc,tolerance=st,no_feedback=sn,tangent=tangent(s,rr,T0,y0))
            rec['runs'].append(ss);np.savez_compressed(f'trajectory_{n}_{key}.npz',full=ar,coarse=ac,no_feedback=an)
            # 5 independent direct points along the fine trajectory
            ve=[]
            for i in [0,30,60,90,120]:
                T,y=ar[i,1:3];dn,cap,Q,gm,qm=eos.direct(T,y,10,64);g,q,N,scale=s.vals(T,y)
                ve.append([abs(g-(dn-cap+gm))/max(dn+cap+abs(gm)+scale,1e-300),abs(q/(Q+qm)-1)])
            ss['path_validation_max']=np.max(ve,axis=0).tolist()
            print(n,key,json.dumps(ss),flush=True)
        res.append(rec);Path('sfho_trajectories.json').write_text(json.dumps(dict(mu_poly_error=max_pol,rows=res),indent=2))
if __name__=='__main__':main()
