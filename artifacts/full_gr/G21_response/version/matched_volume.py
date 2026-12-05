"""Direct RNS/Cowling sequences at fixed M/Rv, rescaled to Rv=14.15 km."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy.interpolate import PchipInterpolator

from volume_sequence import CUBIC, FULL, EquilibriumAdapter, density_model, k2_reference, load_json, volumes
import sys
sys.path.insert(0, str(CUBIC/"equilibria"))
from build_fields import run as run_star
from compose_modes.background_adapters import sha
from inertial_ritz import calc, geometry

K=160.7001460058232
R_KM=14.15
C_KM_S=299792.458


@lru_cache(maxsize=96)
def spherical(h):
    bg, Q = density_model(h,K)
    return dict(h=h, compactness=bg.compactness, radius_km=bg.radius_km), Q


def solve_one(case, work, exes, matrix_sha):
    h0, kind, ns, target_ratio, target_C = case
    # Hold compactness at this mesh's spherical value, cancelling its zero-spin bias.
    with TemporaryDirectory(dir=work) as tmp:
        directory=Path(tmp)
        h=h0
        residual_prev=None
        for iteration in range(9):
            sph,_=spherical(h)
            receipt=run_star((sph,ns,target_ratio),directory,exes,math.sqrt(K/100),matrix_sha)
            path=directory/(receipt["model"]+".json")
            bg=EquilibriumAdapter.load(path,interpolation="parity_even")
            Rvol=volumes(bg)[kind]
            C=bg.manifest["globals"]["M"]/Rvol
            resid=C-target_C
            if abs(resid)<1e-9:
                break
            if residual_prev is None:
                a,b=spherical(h0-.0004)[1],spherical(h0+.0004)[1]
                deriv=(b[kind]-a[kind])/.0008
            else:
                deriv=(resid-residual_prev)/(h-last_h)
            last_h, residual_prev = h,resid
            h=float(h-resid/deriv)
        else:
            raise RuntimeError(f"compactness match failed at {case}: {resid}")
        eta=(bg.Oc*Rvol)**2/C
        freq=bg.Oc*Rvol*C_KM_S/(2*np.pi*R_KM)
        modes=[]
        for degree,q in ((4,36),(6,44)):
            mode=calc(geometry(bg,q),degree,True)["candidates"][0]
            modes.append(dict(degree=degree,quad=q,**mode))
        return dict(radius=kind,ns=ns,q=target_ratio,iterations=iteration+1,
                    Hc=h,compactness=C,target_C=target_C,eta_V=eta,f_Hz=freq,modes=modes,
                    packet_hash=receipt["packet"],raw_hash=receipt["raw"])


def compare(series):
    rows=sorted(series,key=lambda r:r["eta_V"])
    fits=[]
    if len(rows)<5:
        return []
    for degree in (4,6):
        freqs=np.array([r["f_Hz"] for r in rows])
        k=np.array([next(m["kappa"] for m in r["modes"] if m["degree"]==degree) for r in rows])
        eta=np.array([r["eta_V"] for r in rows])
        # The published estimator fits at equal frequencies rather than equal eta.
        # Interpolate within the sampled interval, with no frequency extrapolation.
        smooth=PchipInterpolator(freqs**2,k,extrapolate=False)
        for maximum in (400,500):
            sample=np.arange(100,maximum+1,100,dtype=float)
            if sample.min()<freqs.min() or sample.max()>freqs.max():
                raise ValueError((freqs,maximum))
            e=(2*np.pi*R_KM*sample/C_KM_S)**2/rows[0]["target_C"]
            a,b=np.polynomial.polynomial.polyfit(e,smooth(sample**2),1)
            fits.append(dict(basis=degree,window_Hz=[100,maximum],k0=a,k2=.75*b,
                             max_abs_fit_residual=float(max(abs(a+b*e-smooth(sample**2))))))
        a,b,c=np.polynomial.polynomial.polyfit(eta[:3],k[:3],2)
        fits.append(dict(basis=degree,window_Hz=[float(freqs[0]),float(freqs[2])],
                         k0=a,k2=.75*b,number=3))
    return fits


def main(generated,output,work):
    work.mkdir(exist_ok=True,parents=True)
    matrix_sha=sha(FULL.parents[1]/"specs/full_gr/rotating_mode_matrix.json")
    manifests=load_json(FULL/"G22/run_receipts.json")["rows"]
    exes={}
    for ns in (201,401):
        exe=generated/f"rnsid_{ns}"
        expected=next(r["binary_sha256"] for r in manifests if r["id"]==f"id_BU4_{ns}")
        if sha(exe)!=expected: raise ValueError("RNS binary changed")
        exes[ns]=(exe,expected)
    tasks=[]
    # Both compactnesses use a small-spin interpolation and a finite-frequency comparison.
    for cs in (150,165):
        for ns in (201,401):
            base=generated/"packets"/f"C{cs}_N{ns}_q1000000.json"
            bg=EquilibriumAdapter.load(base,interpolation="parity_even")
            rv=volumes(bg)
            for kind,Rvol in rv.items():
                target=bg.manifest["globals"]["M"]/Rvol
                ratios=(.9992,.996,.988,.972,.95,.91,.855,.81) if ns==201 else (.996,.91)
                tasks.extend((bg.hc,kind,ns,q,target) for q in ratios)
    with ThreadPoolExecutor(max_workers=3) as pool:
        out=list(pool.map(lambda task:solve_one(task,work,exes,matrix_sha),tasks))
    groups=[]
    for h,kind,ns,_,target in dict.fromkeys((h,kind,ns,0,t) for h,kind,ns,q,t in tasks):
        rows=[r for r in out if r["radius"]==kind and r["ns"]==ns and r["target_C"]==target]
        groups.append(dict(h0=h,radius=kind,ns=ns,target_C=target,
                           JC18_k2=k2_reference(target),fits=compare(rows),rows=rows))
    output.write_text(json.dumps(groups,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("generated",type=Path)
    cli.add_argument("work",type=Path)
    cli.add_argument("output",type=Path)
    args=cli.parse_args()
    main(args.generated,args.output,args.work)
