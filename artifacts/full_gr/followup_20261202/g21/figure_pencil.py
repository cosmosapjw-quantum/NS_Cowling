"""Read the byte-locked LFA preprint Fig.7 and compare fresh near-zone solves.

Use --source-pdf for arXiv:gr-qc/0210102v1. Keep third-party bytes off Git.
"""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory
from xml.etree import ElementTree

import numpy as np
from scipy.optimize import minimize_scalar

from compose_modes.background import solve_background
from compose_modes.rotating_modes import (
    Pencil, RestMassPolytrope, SlowRotationBackground, q_lm, sample_background,
)


def read_figure(pdf, x):
    if sha256(pdf.read_bytes()).hexdigest() != "6b3e160c044b67c32703989a8f15a4d68760fdd31daa97ad769ae2ed66069e83":
        raise ValueError("wrong LFA PDF")
    with TemporaryDirectory() as temp:
        svg = Path(temp) / "page.svg"
        subprocess.run(["pdftocairo", "-f", "26", "-l", "26", "-svg", pdf, svg], check=True)
        root = ElementTree.parse(svg)
        svg_sha = sha256(svg.read_bytes()).hexdigest()
    # Calibration uses printed coordinate ticks. Blue W3/W5 both
    # vanish at the surface; labels distinguish their sign (Fig.7).
    curves = {}
    counts = {}
    for path in root.iter():
        d = path.get("d", "")
        if path.get("stroke-dasharray") or len(d) < 1000 or not re.fullmatch(r"[ML0-9. -]+", d):
            continue
        pts = np.array(re.findall(r"-?\d+(?:\.\d+)?", d), float).reshape(-1, 2)
        xx, yy = pts.T
        if np.any(np.diff(xx) <= 0):
            continue
        w = path.get("stroke-width")
        if w == "3.94204" and abs(xx[0]-1384.6875) < .01:
            y = (yy-6430.039062)/(7349.53125-6430.039062)
            key = "U2" if y[-1] > .9 else "U4" if y[-1] < 0 else "U6"
            xx = (xx-1384.6875)/(3040.351562-1384.6875)
        elif w == "3.94191" and abs(xx[0]-3319.335938) < .01:
            y = .3*(yy-6659.648438)/(7349.492188-6659.648438)
            if path.get("stroke") == "rgb(100%, 0%, 0%)":
                key = "V3" if y[-1] < 0 else "V5"
            else:
                key = "W3" if max(y) > .03 else "W5"
            xx = (xx-3319.335938)/(4974.960938-3319.335938)
        elif w == "3.94357" and abs(xx[0]-1427.851562) < .01:
            y = .025*(yy-4488.4375)/(5638.984375-4488.4375)
            key = "h2" if max(y) > .005 else "h4" if max(y) > .001 else "h6"
            xx = 2*(xx-1427.851562)/(3084.140625-1427.851562)
        else:
            continue
        if key in curves or xx[0] > 0 or xx[-1] < 1:
            raise ValueError("ambiguous or incomplete curve " + key)
        scale = 10 if key in ("W5", "V5", "U6", "h6") else 1
        curves[key] = np.interp(x, xx, y / scale)
        counts[key] = len(xx)
    assert set(curves) == set("U2 U4 U6 W3 W5 V3 V5 h2 h4 h6".split())
    return curves, counts, svg_sha


def physical_dot(a, b, x, bg):
    den = np.exp(bg["la"]-bg["phi"]) * bg["H"]
    z = np.zeros_like(x)
    for key in ("U2", "U4", "U6", "W3", "V3", "W5", "V5"):
        ell = int(key[1:])
        weight = bg["e2l"] if key[0] == "W" else ell*(ell+1)
        z += weight * a[key] * b[key]
    return float(np.trapezoid(z*den, x))


def compare(a, b, x, bg):
    aa, bb, ab = physical_dot(a,a,x,bg), physical_dot(b,b,x,bg), physical_dot(a,b,x,bg)
    by_field = {}
    for key in b:
        v, r = a[key], b[key]
        by_field[key] = dict(signed_cosine=float(v@r/(np.linalg.norm(v)*np.linalg.norm(r))),
                             relative_l2=float(np.linalg.norm(v-r)/np.linalg.norm(r)))
    return dict(signed_fluid_overlap=ab/(aa*bb)**.5,
                relative_fluid_norm=(max(0,aa+bb-2*ab)/bb)**.5, by_field=by_field)


def continuity_defect(data, x, bg):
    # (x H exp(nu+lambda) W_l)' = l(l+1) H exp(nu+lambda) V_l.
    # Integrating avoids numerical derivatives of digitised paths.
    from scipy.integrate import cumulative_trapezoid
    weight = bg["H"] * np.exp(bg["phi"]+bg["la"])
    result = {}
    for ell in (3,5):
        flux = x*weight*data[f"W{ell}"]
        integral = ell*(ell+1)*cumulative_trapezoid(weight*data[f"V{ell}"], x, initial=0)
        scale = np.max(np.abs(flux))
        result[f"l{ell}"] = dict(max_fraction=float(np.max(np.abs(flux-integral))/scale),
                                  surface_fraction=float(integral[-1]/scale))
    return result


def theta_phi_defect(data, x, bg):
    # Eq.21 includes no derivatives of perturbations. Figure 7 includes
    # both adjacent polar multipoles for l=4; l=2 has q_2=0 exactly.
    out = {}
    for ell in (2,4):
        w = bg["w"]
        xT = x*bg["wp"] + 2*w-2*x*bg["g"]*w
        b = ell*(ell+1)*(data[f"U{ell}"]+data[f"h{ell}"])
        y = 4*w*data[f"U{ell}"] + ell*q_lm(ell+1,2)*(
            xT*data[f"W{ell+1}"]+2*(ell+2)*w*data[f"V{ell+1}"])
        if ell > 2:
            y -= (ell+1)*q_lm(ell,2)*(xT*data[f"W{ell-1}"]-2*(ell-1)*w*data[f"V{ell-1}"])
        k = float((b@y)/(b@b))
        out[f"l{ell}"] = dict(fitted_kappa=k, rms_at_fitted=float(np.sqrt(np.mean((k*b-y)**2))),
                               rms_at_preprint=float(np.sqrt(np.mean((.4313*b-y)**2))))
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-pdf", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    x = np.linspace(0, 1, 201)
    fig, counts, svg_sha = read_figure(args.source_pdf, x)
    b = solve_background(RestMassPolytrope(160.7001460058232),
                         central_h=.23802194607133678, rtol=1e-11,max_step_h=.002)
    c = SlowRotationBackground.solve(b,rtol=2e-11,step=.02)
    bg = sample_background(c, x)
    data = dict(compactness=b.compactness, fignum=7, arxiv="gr-qc/0210102v1",
                pdf_sha256=sha256(args.source_pdf.read_bytes()).hexdigest(),
                svg_sha256=svg_sha, samples=len(x), path_vertices=counts,
                preprint_kappa=.4313, independent_r_mode_Idrisy_2015_sec_VA=.5902,
                reference_eq21=theta_phi_defect(fig,x,bg), reference_eq19=continuity_defect(fig,x,bg), cases=[])
    for cutoff, n, m in ((10,16,32), (14,16,40), (18,18,44)):
        fitx=.5*(1-np.cos(np.pi*(np.arange(m)+.5)/m))
        p=Pencil(c,2,cutoff,n,fitx)
        for branch, bracket in (("secondary",(.430,.435)), ("sectoral_control",(.587,.593))):
            opt=minimize_scalar(lambda k:p.fit(k)[0],bounds=bracket,method="bounded",
                                options={"xatol":2e-12})
            if not opt.success or not bracket[0]+1e-5 < opt.x < bracket[1]-1e-5:
                raise ValueError("unresolved branch minimum")
            err,v,rank=p.fit(opt.x)
            prof={f"{typ}{ell}":z for (typ,ell),z in p.profile(v,x).items()}
            data["cases"].append(dict(branch=branch,lmax=cutoff,degree=n-1,fitpoints=m,
                                      kappa=opt.x,residual=err,rank=rank,
                                      independent_eq21=theta_phi_defect(prof,x,bg), independent_eq19=continuity_defect(prof,x,bg),
                                      figure_comparison=compare(prof,fig,x,bg)))
    args.output.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
