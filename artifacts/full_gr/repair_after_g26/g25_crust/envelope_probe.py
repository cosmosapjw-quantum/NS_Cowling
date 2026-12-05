"""Inverse TOV crust test and held-out SA Table 4 quadrupole frequencies.

Run from the repository root with INPUTDIR containing the four original files.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
import sys
from types import SimpleNamespace

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
sys.path.insert(0,str(ROOT/"artifacts/full_gr/followup_20261202/g25_reference"))
from reference_probe import C, P_SCALE, MSUN_KM, IDENTITIES, frequencies, read_sources


def tables(pdf):
    if hashlib.sha256(pdf.read_bytes()).hexdigest()!="65b29f3493e6258f73d5bc92ab2f1fe7052b4e5755865f254471ef565e578a6a":
        raise ValueError("unexpected SA primary PDF")
    text=subprocess.check_output(["pdftotext","-layout",str(pdf),"-"],text=True)
    models={}
    for line in text.splitlines():
        bg=re.fullmatch(r"\s*((?:A|B|APR)[12])\(b\)\s+(?:A|B|APR)\s*\+\s*DH\s+([\d. ]+)",line)
        if bg:
            columns=bg[2].split()
            models[bg[1]]=dict(zip(("rho15","M","R","Mc","Rc","beta"),map(float,columns)))
            models[bg[1]]["rounding"]={k:.5*10**(-len(v.partition(".")[2])) for k,v in zip(("rho15","M","R","Mc","Rc","beta"),columns)}
        freq=re.fullmatch(r"\s*((?:A|B|APR)[12])\(b\)\s+([\d.]+)\s+\(([\d.]+)\)\s+([\d.]+)\s+\(([\d.]+)\)\s+([\d.]+)\s+\(([\d.]+)\)\s*",line)
        if freq:
            models[freq[1]]["f_cowling"]=list(map(float,freq.group(3,5,7)))
            models[freq[1]]["f_gr"]=list(map(float,freq.group(2,4,6)))
    assert len(models)==6 and all("f_cowling" in v for v in models.values())
    return models


def inverse(crust,mu,stars,mass_unit,*,rtol=2e-11,method="DOP853"):
    # d(r,m,Phi)/d ln(p) in km. Match metric to exterior at infinity,
    # integrate inward using the observed surface data alone.
    lp=np.log(crust[:,1]*P_SCALE)
    le=np.log(crust[:,0]*C*C*P_SCALE)
    lm=np.log(mu*P_SCALE)
    R=np.array([v["R"] for v in stars])
    M=np.array([v["M"] for v in stars])*mass_unit
    phi=.5*np.log1p(-2*M/R)
    enthalpy_tail=np.exp(lp[0]-le[0])
    dr=R*(R-2*M)/M*enthalpy_tail
    state=np.column_stack([R-dr,M-4*np.pi*R**2*np.exp(le[0])*dr,phi-enthalpy_tail]).ravel()
    blocks=[]
    for i in range(len(lp)-1):
        lo,hi=lp[i:i+2]
        if hi==lo:
            continue
        slope=(le[i+1]-le[i])/(hi-lo)
        def dens(t,left=lo,start=le[i],s=slope):
            return np.exp(start+(t-left)*s)
        def rhs(t,y):
            r,m,_=y.reshape(-1,3).T
            pressure=np.exp(t)
            e=dens(t)
            gp=-pressure/(e+pressure)
            gr=gp*r*(r-2*m)/(m+4*np.pi*r**3*pressure)
            return np.column_stack([gr,4*np.pi*r*r*e*gr,np.broadcast_to(gp,r.shape)]).ravel()
        sol=solve_ivp(rhs,(lo,hi),state,method=method,rtol=rtol,atol=rtol*1e-3,dense_output=True)
        if not sol.success:
            raise RuntimeError(sol.message)
        state=sol.y[:,-1]
        blocks.append((hi,lo,sol.sol,dens,lm[i+1],lm[i]))
    final=state.reshape(-1,3)
    output=[]
    for ix,star in enumerate(stars):
        regions=[]
        for hi,lo,sol,density,mu_hi,mu_lo in reversed(blocks):
            def one(t,sol=sol,idx=ix):
                return sol(t)[3*idx:3*idx+3]
            regions.append((hi,lo,one,density,mu_hi,mu_lo))
        def pressure_for(idx,value):
            for high,low,sol,*_ in regions:
                if sol(low)[idx]>=value>=sol(high)[idx]:
                    if sol(low)[idx]==value:
                        return math.exp(low)/P_SCALE
                    if sol(high)[idx]==value:
                        return math.exp(high)/P_SCALE
                    return math.exp(brentq(lambda x:sol(x)[idx]-value,low,high))/P_SCALE
            return None
        r,m,_=final[ix]
        output.append((dict(predicted=dict(Rc_km=r,Mc_solar=m/mass_unit),
            residual=dict(Rc_m=(r-star["Rc"])*1000,Mc_solar=m/mass_unit-star["Mc"]),
            base_pressure_by_radius=pressure_for(0,star["Rc"]),
            base_pressure_by_mass=pressure_for(1,mass_unit*star["Mc"])),regions))
    return output


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("inputdir",type=Path)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    models=tables(args.inputdir/"sa.pdf")
    stars=list(models.values())
    crust,mu,_,ion_err=read_sources(SimpleNamespace(thesis=args.inputdir/"thesis.full.pdf",dh=args.inputdir/"dh.pdf",rns=args.inputdir/"eosA"))
    raw=[v["beta"]*v["R"]/v["M"] for v in stars]
    ranges=[]
    for s in stars:
        e=s["rounding"]
        ranges.append(((s["R"]-e["R"])*(s["beta"]-e["beta"])/(s["M"]+e["M"]),
                       (s["R"]+e["R"])*(s["beta"]+e["beta"])/(s["M"]-e["M"])))
    domain=max(v[0] for v in ranges),min(v[1] for v in ranges)
    assert domain[0]<domain[1]
    unit=sum(domain)/2
    out=dict(inputs=dict(IDENTITIES,sa=hashlib.sha256((args.inputdir/"sa.pdf").read_bytes()).hexdigest()),
        tables=models,printed_base_pressure=crust[-1,1],ion_density_crosscheck=ion_err,
        geometric_solar_mass_km=dict(by_star=raw,rounding_compatible_intersection=domain,midpoint=unit,IAU_nominal=MSUN_KM),
        models={})
    primary=inverse(crust,mu,stars,unit)
    modern=inverse(crust,mu,stars,MSUN_KM)
    check=inverse(crust,mu,stars,unit,method="RK45",rtol=1e-10)
    corners=[]
    for mass_sign in (-1,1):
        for rad_sign in (-1,1):
            for scale in domain:
                altered=[dict(s,M=s["M"]+mass_sign*s["rounding"]["M"],R=s["R"]+rad_sign*s["rounding"]["R"]) for s in stars]
                corners.append(inverse(crust,mu,altered,scale))
    for i,(name,s) in enumerate(models.items()):
        main,regions=primary[i]
        checked=check[i][0]["predicted"]
        delta=dict(Rc_m=1000*(checked["Rc_km"]-main["predicted"]["Rc_km"]),Mc_solar=checked["Mc_solar"]-main["predicted"]["Mc_solar"])
        assert abs(delta["Rc_m"])<1e-3 and abs(delta["Mc_solar"])<1e-9
        ref=np.array(s["f_cowling"])
        freq=[]
        for divisions in (4,8,16,32,64):
            f,n=frequencies(regions,0.,divisions,crust[0,1])
            freq.append(dict(divisions=divisions,Hz=f.tolist(),nodes=n,relative=(f/ref-1).tolist()))
        ranges={}
        for field,key,factor in (("Rc_m","Rc",1000),("Mc_solar","Mc",1)):
            vals=[v[i][0]["residual"][field] for v in corners]
            rounding=s["rounding"][key]*factor
            ranges[field]=[min(vals)-rounding,max(vals)+rounding]
        out["models"][name]=dict(inverse=main,alt_IAU_geometry=modern[i][0],independent_integrator_delta=delta,
            residual_printing_corner_range=ranges,torsion=freq)
        print(name,main["residual"],main["base_pressure_by_radius"],main["base_pressure_by_mass"],freq[-1]["relative"],flush=True)
    args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
