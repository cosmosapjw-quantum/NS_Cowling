"""Separate scalar approximation controls (not solutions of Einstein-fluid PDE)."""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.special import iv,eval_legendre
from numpy.polynomial.chebyshev import chebmul,chebval,chebder,chebfit
from numpy.polynomial.legendre import leggauss,legval

def run(out):
    # z=(r/R)^2, x=2z-1.  (1-z)^2 exp(4(z-1)).
    # exp(2x-2)=exp(-2)[I0(2)+2 sum I_n(2) T_n(x)].
    coeff=np.exp(-2)*iv(np.arange(65),2.);coeff[1:]*=2
    f=chebmul(coeff,[.375,-.5,.125])
    t=np.linspace(-1,1,1001)
    e=np.exp(2*t-2);v=(1-t)**2*e/4
    d=e*((1-t)**2-(1-t))/2
    dd=e*((1-t)**2-2*(1-t)+.5)
    # Independent Gauss-Chebyshev projection of the explicit scalar function.
    z=np.cos(np.pi*(np.arange(256)+.5)/256)
    v0=(1-z)**2*np.exp(2*z-2)/4
    f0=chebfit(z,v0,24)
    radial=[]
    for p in (3,4,5,6,8,12):
        c=f[:p]
        radial.append(dict(p=p,tail_l2=float(np.linalg.norm(f[p:])),value_error=float(max(abs(chebval(t,c)-v))),
                           first_error=float(max(abs(chebval(t,chebder(c))-d))),
                           second_error=float(max(abs(chebval(t,chebder(c,2))-dd)))))
    a=[]
    mu,w=leggauss(80);q=np.linspace(-1,1,401)
    for r in (.4,.8,1.1):
        s=2.5*(r/1.25)**2
        ff=np.exp(s*mu**2)
        c=np.array([(2*l+1)/2*np.dot(w,ff*eval_legendre(l,mu)) for l in range(25)])
        for L in (2,4,6,8,12):
            a.append(dict(r=r,L=L,error=float(max(abs(legval(q,c[:L+1])-np.exp(s*q*q)))),
                           tail=float(np.linalg.norm(c[L+1:])),first_omitted_even=float(c[L+2])))
    data=dict(scope="Analytic scalar spectral tail controls independent of PDE fit",coefficient_crosscheck=float(max(abs(f0-f[:25]))),radial=radial,angular=a)
    out.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")
    print(json.dumps(data,indent=2))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("out",type=Path);run(p.parse_args().out)
