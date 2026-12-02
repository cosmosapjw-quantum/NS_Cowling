"""Source-directed boundary sensitivity, no Table I values are used."""
from argparse import ArgumentParser
import json
from pathlib import Path
import numpy as np
from scipy.interpolate import PchipInterpolator
from compose_modes.superfluid_radial import CounterflowProfile,counterflow_fem


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("coefficients_R122",type=Path)
    ap.add_argument("output",type=Path)
    args=ap.parse_args()
    rows=[]
    for T in (0,31600000):
        with np.load(args.coefficients_R122/f"model_A_T{T}.npz") as a:
            x=a["x"]
            rho=a["rho_cgs"]
            # The manuscript prose gives a crust edge at 2e14 g/cm^3.
            # Permit clipping only when it lies inside the plotted support.
            take=np.flatnonzero(rho>=2e14)
            if not 0<len(take)<len(x):
                raise ValueError("density marker outside source h coverage")
            j=take[-1]
            end=np.interp(2e14,rho[j:j+2][::-1],x[j:j+2][::-1])
            xx=np.r_[x[take],end]
            p=CounterflowProfile(xx,*(np.r_[a[key][take],PchipInterpolator(x,a[key])(end)]
                                      for key in ("h","B","Phi","Lambda")))
        res=counterflow_fem(p,2,cells=192,modes=3)
        rows.append(dict(T=T,cells=192,x_outer=end,outer="crust",R_km=12.2,k=res["k"].tolist()))
    # Thermal h=0 edge: extend its plotted last-positive segment to a
    # least-squares root from the final 32 nonzero digitized values.
    with np.load(args.coefficients_R122/"model_A_T60000000.npz") as a:
        x=a["x"]
        h=a["h"]
        last=np.flatnonzero(h>0)[-32:]
        slope,intercept=np.polyfit(x[last],h[last],1)
        end=-intercept/slope
        keep=x<end
        xx=np.r_[x[keep],end]
        p=CounterflowProfile(xx,np.r_[h[keep],0.],
                             *(np.r_[a[key][keep],PchipInterpolator(x,a[key])(end)]
                               for key in ("B","Phi","Lambda")),outer="thermal")
    res=counterflow_fem(p,2,cells=96,modes=3)
    rows.append(dict(T=60000000,cells=96,x_outer=end,outer="thermal",R_km=12.2,k=res["k"].tolist(),
                     scope="combined thermal-edge and lower mesh resolution screen"))
    args.output.write_text(json.dumps(dict(cases=rows,quadrature_points=2880),indent=2,allow_nan=False)+"\n")
    for row in rows:print(row)


if __name__=="__main__":
    main()
