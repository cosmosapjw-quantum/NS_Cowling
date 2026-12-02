"""Compare actual finite-spin eigenvalues as resolution, spin and basis vary."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from inertial_ritz import calc,points

HERE=Path(__file__).resolve().parent
RATIOS=(978000,989000,994500,997250,998500,999250,999600)


def main(packets):
    index={r["model"]:r for r in json.loads((HERE.parent/"equilibria/index.json").read_text())}
    rows=[]
    for C in (150,165):
        for grid in (101,201,401):
            for ratio in RATIOS:
                name=f"C{C}_N{grid}_q{ratio:06}"
                if name not in index:
                    continue
                rec=index[name]
                if rec["eta"]<=0: continue
                path=packets/(name+".json")
                if hashlib.sha256(path.read_bytes()).hexdigest()!=rec["manifest"]:
                    raise ValueError("background manifest digest mismatch")
                ctrls=[(4,32,True)]
                if grid==401:
                    ctrls += [(2,32,True),(5,38,True),(6,44,True),(5,38,False)]
                for deg,q,flux in ctrls:
                    run=calc(points(path,q),deg,flux)
                    row=dict(model=name,C=C/1000,grid=grid,ratio=ratio/1e6,
                             q=q,eta=rec["eta"],packet=rec["packet"],**run)
                    rows.append(row)
    groups=[]
    for key in sorted(set((r["C"],r["grid"],r["basis"],r["q"],r["flux_enriched"]) for r in rows)):
        cs,ns,d,q,flux=key
        batch=[r for r in rows if (r["C"],r["grid"],r["basis"],r["q"],r["flux_enriched"])==key]
        batch.sort(key=lambda r:r["eta"])
        for limit in (0.003,0.009,.018,.04):
            selected=[r for r in batch if r["eta"]<limit]
            if len(selected)<2: continue
            e=np.array([r["eta"] for r in selected])
            k=np.array([r["candidates"][0]["kappa"] for r in selected])
            for order in (1,2):
                if len(selected)<order+1: continue
                coef=np.polynomial.polynomial.polyfit(e,k,order)
                diff=k-np.polynomial.polynomial.polyval(e,coef)
                groups.append(dict(C=cs,grid=ns,degree=d,quadrature=q,flux_enriched=flux,eta_limit=limit,
                            etas=e.tolist(),coefficients=coef.tolist(),
                            max_abs_kappa_fit_residual=float(np.max(abs(diff)))))
    result=dict(scope="finite-C m=2 sectoral mode, relativistic Cowling at fixed central enthalpy",
          phase="exp(im*phi-i*omega*t), kappa=-(omega-m*Omega)/Omega",
          sequence="eta = Omega^2*R_spherical^3/(G*M_spherical); nonrotating reference defined by G21",
          rows=rows,fits=groups)
    (HERE/"spin_sequence.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    for r in groups:
        if r["grid"]==401 and r["degree"]==6:
            print(r["C"],r["eta_limit"],r["coefficients"],r["max_abs_kappa_fit_residual"])


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("packets",type=Path)
    main(p.parse_args().packets)
