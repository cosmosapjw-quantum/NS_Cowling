"""Finite-T ideal e+/e-/mu+/mu- mixture on the same SFHo baryonic scalar fit.
Thermodynamic beta equilibrium at mu_nu=0 only. Not kinetic stationarity.
No full stellar re-shooting or trapped lepton constraint in this diagnostic.
"""
import numpy as np,json
from scipy.optimize import brentq
from scipy.special import expit
from numpy.polynomial.legendre import leggauss
from compose_eos.rkte_helmholtz import HelmholtzEOS,electron,HC
Mmu=105.6583755
def mu_gas(T,mu,m=Mmu,order=64):
    # number, pressure, energy, susceptibility in MeV/fm units.
    x,w=leggauss(order);pm=np.sqrt(max((abs(mu)+40*T)**2-m*m,0.));pF=np.sqrt(max(mu*mu-m*m,0.))
    vf=max(pF/max(abs(mu),m),.03)
    edges=np.unique(np.clip([0.,pF-16*T/vf,pF,pF+16*T/vf,pm],0.,pm));v=np.zeros(4)
    for a,b in zip(edges[:-1],edges[1:]):
        p=(a+b)/2+(b-a)/2*x;en=np.hypot(p,m);f=expit((mu-en)/T);g=expit((-mu-en)/T)
        v+=(b-a)/2*np.array([np.dot(w,p*p*(f-g)),np.dot(w,p**4/(3*en)*(f+g)),np.dot(w,p*p*en*(f+g)),np.dot(w,p*p*(f*(1-f)+g*(1-g))/T)])
    return v/(np.pi**2*HC**3)
def electron_mu(T,mu):
    n=(mu**3+np.pi**2*mu*T*T)/(3*np.pi**2*HC**3)
    P=(mu**4/(12*np.pi**2)+mu*mu*T*T/6+7*np.pi**2*T**4/180)/HC**3
    return n,P,3*P,(3*mu**2+np.pi**2*T*T)/(3*np.pi**2*HC**3)
def share(n,Y,T,order=64):
    mu0=electron(n,Y,T)[0]
    def f(m):return electron_mu(T,m)[0]+mu_gas(T,m,order=order)[0]-n*Y
    mu=brentq(f,0.,float(mu0),xtol=1e-10)
    ne,pe,ee,ce=electron_mu(T,mu);nm,pm,em,cm=mu_gas(T,mu,order=order)
    return dict(mu=float(mu),Ye=float(ne/n),Ymu=float(nm/n),P=float(pe+pm),E=float(ee+em),s=float((ee+em+pe+pm-mu*(ne+nm))/(T*n)),charge_error=float(abs(ne+nm-n*Y)),sharing_hessian=float(n*(1/ce+1/cm)))
def main():
    m=HelmholtzEOS(json.load(open('beta_slices.json')),np.load('sfho_slices.npy'),degree=9);z=np.load('path17.npz');out=[]
    for j in [0,8]:
      p=z['profiles'][j];ids=np.flatnonzero(p[:,3]>=.201)[::39]
      for i in ids:
        n,T,Y=p[i,[3,4,5]]
        def b(Y):
            f,P,s,cv,muy=m.helm(n,T,Y);mu,fe,pe,se=electron(n,Y,T)
            return f-fe,P-pe,s-se,muy-mu
        y0=brentq(lambda y:m.helm(n,T,y)[4],.035,.125)
        y1=brentq(lambda y:b(y)[3]+share(n,y,T)['mu'],.035,.125)
        f0,P0,s0,cv0,_=m.helm(n,T,y0);sh=share(n,y1,T);bb=b(y1);P1=bb[1]+sh['P'];s1=bb[2]+sh['s']
        f1=bb[0]+sh['E']/n+sh['P']/n-sh['P']/n-T*sh['s'] # e_lepton - T*s
        fix=share(n,Y,T);fine=share(n,y1,T,order=96)
        out.append(dict(t=j*.005,n=float(n),T=float(T),Y_path=float(Y),Y_beta_npe=float(y0),Y_beta_npemu=float(y1),Ymu_beta=sh['Ymu'],Ye_beta=sh['Ye'],mu_beta=sh['mu'],muon_fraction_fixedY=float(fix['Ymu']/Y),p_rel=float(P1/P0-1),energy_rel=float((f1+T*s1)/(f0+T*s0)-1),s_ratio=float(s1/s0),charge_error=sh['charge_error'],sharing_H=sh['sharing_hessian'],mu_refine_abs=float(abs(fine['mu']-sh['mu']))))
    Path=None
    open('muon_equilibrium_results.json','w').write(json.dumps(out,indent=2));print(json.dumps(out))
if __name__=='__main__':main()
