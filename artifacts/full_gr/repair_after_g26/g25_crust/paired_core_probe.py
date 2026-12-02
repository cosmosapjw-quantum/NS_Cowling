"""Independent common-core consistency and fixed-enthalpy alternative on A/B pairs."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
from types import SimpleNamespace

import numpy as np
from scipy.optimize import brentq
from envelope_probe import C, MSUN_KM, inverse, read_sources, tables
from reference_probe import tov


def low_table(table,pbase):
    lo=table[table[:,1]<pbase]
    assert len(lo)>2 and pbase<table[-1,1]
    rho=np.exp(np.interp(np.log(pbase),np.log(table[:,1]),np.log(table[:,0])))
    return np.vstack([lo[:,:2],[rho,pbase]])


def enthalpy(table):
    # Exact integral of dp/(epsilon+p) for e=e0*(p/p0)^q. P/e at
    # the first crust row approximates the negligible surface tail.
    t=np.log(table[:,1])
    v=np.log(table[:,1]/(table[:,0]*C*C))
    denom=np.diff(v)
    d=np.divide(np.diff(np.logaddexp(0.,v)),denom,out=np.exp(v[:-1])/(1+np.exp(v[:-1])),where=abs(denom)>1e-12)
    return float(np.exp(v[0])+np.sum(np.diff(t)*d))


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("inputdir",type=Path)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    inv=json.loads((args.out.parent/"envelope_results.json").read_text())
    unit=inv["geometric_solar_mass_km"]["midpoint"]
    physical=tables(args.inputdir/"sa.pdf")
    text=subprocess.check_output(["pdftotext","-layout",str(args.inputdir/"sa.pdf"),"-"],text=True)
    orig={}
    for row in text.splitlines():
        q=re.fullmatch(r"\s*([AB][12])\(a\)\s+[AB]\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+-\s+-\s+([\d.]+)\s*",row)
        if q:
            orig[q[1]]=dict(zip(("rho15","M","R","beta"),map(float,q.groups()[1:])))
    assert len(orig)==4
    crust,mu,_,_=read_sources(SimpleNamespace(thesis=args.inputdir/"thesis.full.pdf",dh=args.inputdir/"dh.pdf",rns=args.inputdir/"eosA"))
    assert hashlib.sha256((args.inputdir/"eosB").read_bytes()).hexdigest()=="cc4c559d9f384481b78021ce2c16d847241b82d476bc63631367aa5b8ec69d04"
    reports={}
    pbase=crust[-1,1]
    for name,a in orig.items():
        b=physical[name]
        assert a["rho15"]==b["rho15"]
        old=np.loadtxt(args.inputdir/("eos"+name[0]),skiprows=1)
        lt=low_table(old,pbase)
        # The fluid (a) table has no declared material boundary. Locate the
        # mass and radius where this table actually reaches the DH pressure.
        within,_=inverse(lt,np.ones(len(lt)),[dict(a,Rc=b["Rc"],Mc=b["Mc"])],unit)[0]
        h_delta=enthalpy(crust)-enthalpy(lt)
        nrho=a["rho15"]*1e15
        logrho,logp=np.log(old[:,0]),np.log(old[:,1])
        pc=np.exp(np.interp(np.log(nrho),logrho,logp))
        hc=enthalpy(low_table(old,pc))
        def solve_pc(h):
            return np.exp(brentq(lambda x:enthalpy(low_table(old,np.exp(x)))-h,np.log(pc)-.06,np.log(pc)+.06))
        pc_h=solve_pc(hc-h_delta)
        r_h=np.exp(np.interp(np.log(pc_h),logp,logrho))
        bg_a=tov(lt,np.ones(len(lt)),old,nrho)[0]
        bg_b=tov(crust,mu,old,nrho)[0]
        bg_h=tov(crust,mu,old,r_h)[0]
        for row in (bg_a,bg_b,bg_h):
            row[0]*=MSUN_KM/unit
            row[2]*=MSUN_KM/unit
        target=np.array([b["M"]-a["M"],b["R"]-a["R"]])
        fixed_density=np.array(bg_b[:2])-bg_a[:2]
        fixed_enthalpy=np.array(bg_h[:2])-bg_a[:2]
        reports[name]=dict(surface_a=a,surface_b=b,inferred_core_a_at_DH_pressure=within,
            core_difference_a_minus_b=dict(mass_solar=within["predicted"]["Mc_solar"]-b["Mc"],
                                          radius_km=within["predicted"]["Rc_km"]-b["Rc"]),
            surface_to_base_enthalpy_a=enthalpy(lt),surface_to_base_enthalpy_b=enthalpy(crust),delta_h=h_delta,
            fixed_h_center_density_ratio=r_h/nrho,forward_a=bg_a,forward_b_density=bg_b,forward_b_enthalpy=bg_h,
            DH_minus_a_M_R=dict(table=target.tolist(),fixed_central_density=fixed_density.tolist(),fixed_central_enthalpy=fixed_enthalpy.tolist()))
        print(name,reports[name]["core_difference_a_minus_b"],"table",target,"fixed rho",fixed_density,"fixed h",fixed_enthalpy,flush=True)
    args.out.write_text(json.dumps(dict(models=reports,scope="fixed printed RNS-A/B, local segment log interpolation; enthalpy choice diagnostic only"),
                                    indent=2,allow_nan=False)+"\n")

if __name__=="__main__":
    main()
