"""Finite-T ideal e+/e-/mu+/mu- mixture on the same SFHo baryonic scalar fit.
Thermodynamic beta equilibrium at mu_nu=0 only. Not kinetic stationarity.
No full stellar re-shooting or trapped lepton constraint in this diagnostic.
"""
import numpy as np,json
from scipy.optimize import brentq
from scipy.special import expit
from numpy.polynomial.legendre import leggauss
from compose_eos.rkte_helmholtz import HelmholtzEOS,electron,HC
from compose_eos.rkte_neutrino_kinetics import share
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
        f1=bb[0]+sh['E']/n-T*sh['s'] # e_lepton - T*s
        fix=share(n,Y,T);fine=share(n,y1,T,order=96)
        out.append(dict(t=j*.005,n=float(n),T=float(T),Y_path=float(Y),Y_beta_npe=float(y0),Y_beta_npemu=float(y1),Ymu_beta=sh['Ymu'],Ye_beta=sh['Ye'],mu_beta=sh['mu'],muon_fraction_fixedY=float(fix['Ymu']/Y),p_rel=float(P1/P0-1),energy_rel=float((f1+T*s1)/(f0+T*s0)-1),s_ratio=float(s1/s0),charge_error=sh['charge_error'],sharing_H=sh['sharing_hessian'],mu_refine_abs=float(abs(fine['mu']-sh['mu']))))
    open('muon_equilibrium_results.json','w').write(json.dumps(out,indent=2));print(json.dumps(out))
if __name__=='__main__':main()
