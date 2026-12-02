"""Paired hypothesis test on Eq.19; the production pencil remains canonical.

Compare the printed d(epsilon+p)/dx to dropping only dp/dx in this single row.
The opposite perturbation supplies a sign control. No coefficient is fitted.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize_scalar
from figure_pencil import (
    Pencil, RestMassPolytrope, SlowRotationBackground, compare, read_figure,
    sample_background, solve_background,
)


class ContinuityTestPencil(Pencil):
    def __init__(self, *args, pressure_shift, **kwargs):
        self.pressure_shift = pressure_shift
        super().__init__(*args, **kwargs)

    def assemble(self):
        # Only the mass-flux row uses Hprime. TOV gives p'=-Hg.
        self.samples["Hprime"] = self.samples["Hprime"] + self.pressure_shift*self.samples["H"]*self.samples["g"]
        return super().assemble()


def projection_bounds(x, fig, bg, extra_lapse):
    # Window of possible surface defects if each V vertex is perturbed
    # independently by at most one plotted half-stroke in the y direction;
    # propagated conservatively as a uniform bound across every pixel/segment.
    weight = bg["H"] * np.exp((1+extra_lapse)*bg["phi"]+bg["la"])
    out = {}
    for l in (3,5):
        ell = l*(l+1)
        flux_scale = float(np.max(np.abs(x*weight*fig[f"W{l}"])))
        raw = float(ell*np.trapezoid(weight*fig[f"V{l}"],x))
        y_halfstroke = .3*(3.94191/2)/(7349.492188-6659.648438)/(10 if l==5 else 1)
        bound = ell*y_halfstroke*np.trapezoid(weight,x)
        out[str(l)] = dict(relative_surface_defect=raw/flux_scale,
                           relative_halfstroke_sensitivity=bound/flux_scale)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-pdf", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args=parser.parse_args()
    x=np.linspace(0,1,1001)
    fig,_,_=read_figure(args.source_pdf,x)
    data = {"source": "LFA arXiv:gr-qc/0210102v1, Eqs.5,19,21; Fig.7 and Table IV",
            "treatment": "Hprime <- Hprime + a*H*g in Eq.19 only; a=0 source; +1 omits dp/dx; -1 doubles dp/dx",
            "cases": []}
    for h, anchors in ((.23802194607133678,(.4313,.5907)),(.28028507245107614,(.4206,.5796))):
        b=solve_background(RestMassPolytrope(160.7001460058232),central_h=h,rtol=1e-11,max_step_h=.002)
        c=SlowRotationBackground.solve(b,rtol=2e-11,step=.02)
        bg=sample_background(c,x)
        for shift in (0,1,-1):
            if h<.25:
                data.setdefault("figure_eq19_bound",{})[str(shift)] = projection_bounds(x,fig,bg,shift)
            for cutoff,n,m in ((10,16,32),(14,16,40)):
                fitx=.5*(1-np.cos(np.pi*(np.arange(m)+.5)/m))
                p=ContinuityTestPencil(c,2,cutoff,n,fitx,pressure_shift=shift)
                for branch, ref in zip(("secondary","sectoral"),anchors):
                    width=.006
                    opt=minimize_scalar(lambda k:p.fit(k)[0],bounds=(ref-width,ref+width),
                                        method="bounded",options={"xatol":2e-12})
                    if not opt.success or abs(opt.x-ref) >= width-1e-5:
                        raise RuntimeError("unresolved bracket")
                    err,v,rank=p.fit(opt.x)
                    row=dict(branch=branch,lmax=cutoff,n=n,shift=shift,compactness=b.compactness,
                             kappa=float(opt.x),reference=ref,relative_error=abs(opt.x/ref-1),
                             local_residual=err,rank=rank)
                    if h<.25 and branch=="secondary":
                        fields={f"{typ}{ell}":z for (typ,ell),z in p.profile(v,x).items()}
                        row["figure_comparison"]=compare(fields,fig,x,bg)
                    data["cases"].append(row)
    args.output.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
