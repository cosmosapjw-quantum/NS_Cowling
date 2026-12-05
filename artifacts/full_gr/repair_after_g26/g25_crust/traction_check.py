"""Independent flux shooting for the same SA Table 1(b) inferred crusts."""
import argparse
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy.optimize import brentq

from envelope_probe import C, P_SCALE, inverse, read_sources, tables


def cells(regions,n):
    out=[]
    for hi,lo,bg,density,mu_hi,mu_lo in reversed(regions):
        width=(hi-lo)/n
        t=lo+width*(np.arange(n)+.5)
        r,m,phi=bg(t)
        p=np.exp(t)
        e=density(t)
        mu=np.exp(mu_lo+(t-lo)/(hi-lo)*(mu_hi-mu_lo))
        la=-.5*np.log1p(-2*m/r)
        dr=-width*r*(r-2*m)*p/((e+p)*(m+4*np.pi*r**3*p))
        elastic=mu*r**4*np.exp(phi-la)
        restoring=4*mu*r**2*np.exp(phi+la)
        inertia=(e+p)*r**4*np.exp(la-phi)
        out.append(np.column_stack([dr/elastic,dr*restoring,dr*inertia]))
    return np.concatenate(out).T


def terminal_flux(coefs,f):
    # Midpoint exponential of the real traceless flux generator.
    # Use cos/cosh in propagation or evanescence intervals, respectively.
    a,q,w=coefs
    b=q-(2*np.pi*f*1e5/C)**2*w
    ab=a*b
    s=np.sqrt(np.abs(ab))
    c=np.empty_like(s)
    sc=np.ones_like(s)
    neg=ab<0
    pos=ab>0
    c[neg]=np.cos(s[neg])
    c[~neg]=np.cosh(s[~neg])
    sc[neg]=np.sin(s[neg])/s[neg]
    sc[pos]=np.sinh(s[pos])/s[pos]
    y=1.
    flux=0.
    for u,v,z in zip(c,sc*a,sc*b):
        y,flux=u*y+v*flux,z*y+u*flux
    return flux


def main():
    p=argparse.ArgumentParser()
    p.add_argument("inputdir",type=Path)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    reconstruction=json.loads((args.out.parent/"envelope_results.json").read_text())
    unit=reconstruction["geometric_solar_mass_km"]["midpoint"]
    src=args.inputdir
    models=tables(src/"sa.pdf")
    table,mu,_,_=read_sources(SimpleNamespace(thesis=src/"thesis.full.pdf",dh=src/"dh.pdf",rns=src/"eosA"))
    data=inverse(table,mu,list(models.values()),unit)
    results={}
    for (name,star),(_,regions) in zip(models.items(),data):
        approx=reconstruction["models"][name]["torsion"][-1]["Hz"]
        rows=[]
        for n in (8,16,32,64):
            coefs=cells(regions,n)
            roots=[brentq(lambda f:terminal_flux(coefs,f),f*.998,f*1.002,xtol=1e-9) for f in approx]
            rows.append(dict(subdivisions=n,Hz=roots,relative_to_FEM=(np.array(roots)/approx-1).tolist(),
                             relative_to_SA=(np.array(roots)/star["f_cowling"]-1).tolist()))
        results[name]=rows
        print(name,"flux vs FE",rows[-1]["relative_to_FEM"],flush=True)
    args.out.write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
