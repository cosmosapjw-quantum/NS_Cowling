"""Pressure and chemical-potential splice diagnostic, using only printed input values."""
import argparse
import json
from pathlib import Path
import re

import numpy as np
from scipy.optimize import brentq
from reference_probe import C, IDENTITIES, pages, read_sources

MEV = 1.602176634e-6  # erg


def higher_precision_dh(path):
    # DH Table 3 has two aligned halves n_b,rho,P,Gamma; use both halves.
    groups = [[], []]
    for line in pages(path,6,6):
        parts = line.split()
        if len(parts)==14 and all(re.fullmatch(r"E-?\d+",parts[k]) for k in (1,3,5,8,10,12)):
            for side, k in enumerate((0,7)):
                nb, rho, p = [float(parts[j]+parts[j+1]) for j in (k,k+2,k+4)]
                groups[side].append([rho,p,nb*1e39])
    inside = np.array(groups[0]+groups[1])
    assert len(inside)==40 and np.all(np.diff(inside[:,1])>0)
    return inside


def exponential_zeros(k, coeffs, lo, hi):
    # On one common knot interval the difference is a finite sum of real exponentials.
    # Divide out the first positive exponential; derivative has one fewer distinct term.
    # Its recursively isolated stationary points give the monotonic brackets for this sum.
    k, inv = np.unique(k,return_inverse=True)
    merged = np.zeros_like(k)
    np.add.at(merged,inv,coeffs)
    keep = merged!=0
    k, merged = k[keep],merged[keep]
    if len(k)<2:
        return []
    k = k-k[0]
    crit = exponential_zeros(k[1:], k[1:]*merged[1:],lo,hi)
    def value(x):
        return float(np.sum(merged.astype(np.longdouble)*np.exp(k.astype(np.longdouble)*x)))
    edges = [lo,*crit,hi]
    roots = []
    for a,b in zip(edges[:-1],edges[1:]):
        if value(a)==0:
            roots.append(a)
        if value(a)*value(b)<0:
            roots.append(brentq(value,a,b,xtol=1e-14))
    if value(hi)==0:
        roots.append(hi)
    return sorted(set(roots))


def inspect(crust, core):
    cs = crust[:,[0,1,2]]
    co = core[:,[0,1,3]]
    assert np.all(np.diff(co[:,1])>0) and np.all(np.diff(cs[:,1])>0)
    def eos(tab, ln_p):
        return np.exp([np.interp(ln_p,np.log(tab[:,1]),np.log(tab[:,j])) for j in (0,2)])
    def vals(lp):
        rho_s, ns = eos(cs,lp)
        rho_c, nc = eos(co,lp)
        ms = (rho_s*C*C+np.exp(lp))/ns/MEV
        mc = (rho_c*C*C+np.exp(lp))/nc/MEV
        return dict(pressure_dyn_cm2=float(np.exp(lp)), delta_mu_MeV=float(mc-ms),
                    core_over_crust_nb_minus_one=float(nc/ns-1),core_over_crust_rho_minus_one=float(rho_c/rho_s-1))
    log_p = np.log(np.unique(np.r_[cs[:,1],co[(co[:,1]>cs[0,1]) & (co[:,1]<cs[-1,1]),1]]))
    roots = []
    for l,h in zip(log_p[:-1],log_p[1:]):
        slopes, coefficients = [], []
        for sign,t in ((1,co),(-1,cs)):
            e0,n0 = eos(t,l)
            e1,n1 = eos(t,h)
            r = np.log(e1/e0)
            n = np.log(n1/n0)
            slopes += [r-n,h-l-n]
            coefficients += [sign*e0*C*C/n0/MEV,sign*np.exp(l)/n0/MEV]
        for x in exponential_zeros(slopes,coefficients,0.,1.):
            lp = l+x*(h-l)
            v = vals(lp)
            nearby = min(1.e-5,(h-l)*.02)
            v["crust_favored_below_core_favored_above"] = bool(vals(lp-nearby)["delta_mu_MeV"]>0>vals(lp+nearby)["delta_mu_MeV"])
            assert abs(v["delta_mu_MeV"])<3e-10
            roots.append(v)
    return dict(inner_crust_domain_cgs=cs[[0,-1],1].tolist(), pbase_test=vals(log_p[-1]),
                roots=roots, physical_orientation_candidates=sum(r["crust_favored_below_core_favored_above"] and
                r["core_over_crust_nb_minus_one"]>0 and r["core_over_crust_rho_minus_one"]>0 for r in roots))


def main():
    p=argparse.ArgumentParser()
    for name in IDENTITIES:
        p.add_argument("--"+name,required=True,type=Path)
    args=p.parse_args()
    crust,_,core,_=read_sources(args)
    inner_higher=higher_precision_dh(args.dh)
    out = dict(thesis_printed=inspect(crust[-40:,:],core), dh_printed=inspect(inner_higher,core))
    print(json.dumps(out,indent=2,allow_nan=False))


if __name__=="__main__":
    main()
