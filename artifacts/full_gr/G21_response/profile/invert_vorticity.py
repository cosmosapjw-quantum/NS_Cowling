"""Infer frequencies from LFA v1 vector drawings, without solving a mode equation."""
import argparse
import hashlib
import io
import itertools
import json
import sys
import tarfile
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator

from compose_modes.rotating_modes import sample_background

HERE = Path(__file__).resolve().parent
ART = HERE.parents[1]
sys.path.insert(0, str(ART / "G21_cubic/sensitivity"))
sys.path.insert(0, str(ART / "G21_cubic/profile"))
sys.path.insert(0, str(ART / "G23_development/g21_bridge"))
from figure_continuity import TAR_SHA, load_paths
from third_harmonic import make_background
from hybrid_dual import assemble

# Xmgr axes have 1400 ordinate units between the lowest and highest labelled
# ticks. Fluid panels use 1680 abscissa units per R, metric panels use 840.
# Each tuple gives panel, ordered solid trace, min/max tick and label gain.
AXIAL = {
    "U2": (8, 0, -.5, 1, 1), "h2": (9, 0, -.005, .025, 1),
    "U4": (8, 1, -.5, 1, 1), "h4": (9, 1, -.005, .025, 1),
    "V3": (10, 0, -.3, .3, 1), "W3": (10, 1, -.3, .3, 1),
    "V5": (10, 2, -.3, .3, 10), "W5": (10, 3, -.3, .3, 10),
}
POLAR = {
    "U3": (13, 0, -1, 1, 1), "h3": (14, 0, -.04, .02, 1),
    "V2": (15, 0, -2, 2, 1), "W2": (15, 1, -2, 2, 1),
    "V4": (15, 2, -2, 2, 10), "W4": (15, 3, -2, 2, 10),
}


def q(l):
    return np.sqrt((l*l-4)/(4*l*l-1))


def read_panel(archive, name, which, x, nominal):
    fields, units = {}, {}
    for key, (panel, path, low, high, gain) in which.items():
        raw = load_paths(archive, f"f{panel}{name}")[path]
        xx = (raw[:, 0]-434)/(840 if key.startswith("h") else 1680)
        if nominal:
            rounded = np.rint(xx*100)/100
            xx = np.where(abs(xx-rounded) <= 1.01/(840 if key.startswith("h") else 1680), rounded, xx)
        if x.min() < xx[0] or x.max() > xx[-1]:
            raise ValueError(f"clipped trace {key}")
        units[key] = (high-low)/1400/gain
        yy = ((raw[:, 1]-375)*(high-low)/1400+low)/gain
        fields[key] = PchipInterpolator(xx, yy)(x)
    return fields, units


def coefficients(l, x, bg):
    w = bg["w"]
    t = x*bg["wp"]+2*w-2*x*bg["g"]*w
    numerator = {f"U{l}": 4*w, f"W{l+1}": l*q(l+1)*t,
                 f"V{l+1}": 2*l*(l+2)*q(l+1)*w}
    if l > 2:
        numerator.update({f"W{l-1}": -(l+1)*q(l)*t,
                          f"V{l-1}": 2*(l+1)*(l-1)*q(l)*w})
    denominator = {f"U{l}": l*(l+1), f"h{l}": l*(l+1)}
    return numerator, denominator


def combine(coeff, fields):
    return sum(v*fields[k] for k, v in coeff.items())


def fit_frequency(archive, suffix, panel, l, x, bg, nominal):
    f, units = read_panel(archive, suffix, panel, x, nominal)
    a, b = coefficients(l, x, bg)
    y, g = combine(a, f), combine(b, f)
    # Weight each node equally in the vorticity equation before taking the
    # quotient. This avoids ill-conditioned frequency ratios at radial nodes.
    frequency = float(g@y/(g@g))
    residual = y-frequency*g
    ymax = max(abs(g))
    return dict(kappa=frequency, normalized_rms=float(np.sqrt(np.mean(residual**2))/ymax),
                max_absolute_row_per_max_denominator=float(max(abs(residual))/ymax))


def moments(l, x, data, fields, weights, psi, dpsi):
    n = data["e2nu"]
    w = data["w"]
    nt = n*(data["wp"]+2*w/x-2*data["g"]*w)*psi
    dn = -dpsi*n
    dw = dn*w
    plus, low = q(l+1), q(l)
    L = l*(l+1)
    a = {f"U{l}": 2*((l+1)*low**2-l*plus**2)*dw
         + (4+L*(plus**2+low**2-1))*nt,
         f"V{l+1}": -plus*(4*dw+2*(l+2)*nt),
         f"U{l+2}": (l+3)*plus*q(l+2)*(2*dw+(l+2)*nt)}
    b = {f"U{l}": 2*dn, f"h{l}": 2*dn, f"V{l+1}": -plus*(l+2)*dn}
    for ll, factor in ((l-1,(l-1)*low),(l+1,-(l+2)*plus)):
        if factor:
            b[f"W{ll}"] = factor*psi*n*data["e2l"]*(16*np.pi*x*data["H"]/(ll*(ll+1))-1/x)
    if low:
        a[f"V{l-1}"] = low*(-4*dw+2*(l-1)*nt)
        b[f"V{l-1}"] = (l-1)*low*dn
    scale = sum(float(weights@abs(v*fields[k])) for group in (a,b) for k,v in group.items())
    integral_a = weights@combine(a,fields)
    integral_b = weights@combine(b,fields)
    return integral_a, integral_b, scale


def weak_vorticity(archive, suffix, which, l, bg):
    # LFA Eq. (22), integrated against psi. Both derivative terms (w N f)'
    # and (N f)' act on psi after integration by parts. No plotted data are
    # differenced. The lowest axial harmonic closes on the published fields.
    panel = which.copy()
    if l == 3:
        panel["U5"] = (13, 1, -1, 1, 5)
    records = []
    nodes, gauss = np.polynomial.legendre.leggauss(5)
    for lo, hi in ((.25,.65),(.40,.80),(.55,.90),(.65,.95),(.25,.95)):
        edges = np.arange(round(100*lo),round(100*hi)+1)/100
        x = ((edges[1:,None]+edges[:-1,None])/2+np.diff(edges)[:,None]*nodes/2).ravel()
        weights = (np.diff(edges)[:,None]*gauss/2).ravel()
        z = (2*x-lo-hi)/(hi-lo)
        psi = (1-z*z)**3
        dpsi = -12*z*(1-z*z)**2/(hi-lo)
        data = sample_background(bg, x)
        fields, _ = read_panel(archive, suffix, panel, x, True)
        integral_a, integral_b, scale = moments(l,x,data,fields,weights,psi,dpsi)
        records.append(dict(shell=[lo,hi],a=integral_a/scale,b=integral_b/scale,
                            kappa=-integral_a/integral_b))
    a = np.array([r["a"] for r in records])
    b = np.array([r["b"] for r in records])
    k = -(a@b)/(b@b)
    return dict(l=l, kappa=k, normalized_rms=float(np.mean((a+k*b)**2)**.5), shells=records)


def surface(archive, suffix, bg, physical, printed):
    # Use exact x=1 path vertices, the dimensionless normalization U_2(R)=1
    # and the regular free-surface W_3(R)=0. The h path continues into vacuum.
    x = np.array([1.])
    w = float(bg.raw(1.)[0]/bg.normalizer)
    fields, units = read_panel(archive, suffix,
        {k: AXIAL[k] for k in ("V3","h2","U2","W3")}, x, True)
    v, h = float(fields["V3"][0]), float(fields["h2"][0])
    assert abs(fields["U2"][0]-1) < 1.e-9 and abs(fields["W3"][0]) < 1.e-9

    def kappa(v, h, w):
        return w*(4+16*q(3)*v)/(6*(1+h))

    def bounds(n):
        values = [kappa(v+sv*n*units["V3"],h+sh*n*units["h2"],w)
                  for sv, sh in itertools.product((-1, 1), repeat=2)]
        return [min(values), max(values)]

    # Conversely the printed kappa and the physical candidate each predict a
    # unique V3(R) at the measured h_2.
    v_needed = lambda k: (6*k*(1+h)/w-4)/(16*q(3))
    predicted = {}
    for kind, k in (("preprint", printed), ("conserved", physical)):
        predicted[kind] = dict(kappa=k, V3_surface=v_needed(k),
                            difference_in_V3_drawing_units=(v_needed(k)-v)/units["V3"],
                            required_w_surface=6*k*(1+h)/(4+16*q(3)*v))
    return dict(w_surface=w, V3_surface=v, h2_surface=h, kappa=kappa(v,h,w),
                kappa_interval_ordinate_half_unit=bounds(.5),
                kappa_interval_ordinate_one_unit=bounds(1),
                kappa_interval_ordinate_three_units=bounds(3), comparisons=predicted)


def manufactured(bg, kind, l):
    # An arbitrary regular polynomial vector exercises every retained term.
    # Compare our moments to the existing unintegrated differential rows.
    lo, hi = .25, .93
    nodes, gauss = np.polynomial.legendre.leggauss(40)
    x = (hi+lo)/2+(hi-lo)/2*nodes
    w = gauss*(hi-lo)/2
    psi = (1-nodes**2)**3
    dpsi = -12*nodes*(1-nodes**2)**2/(hi-lo)
    p, _, _, _, _ = assemble(bg, 2, kind, 3, 3, x)
    A, B, labels, scales = p.assemble()
    vec = np.sin(np.arange(1,p.cols+1))
    fields = {f"{k}{j}": p.basis[k,j][0]@vec[p.sl[k,j]] for k,j in p.fields}
    a, b, scale = moments(l,x,p.samples,fields,w,psi,dpsi)
    mask = np.array(labels)==f"rtheta:{l}"
    ref = [w@(psi*scales[mask]*(row[mask]@vec)) for row in (A,B)]
    ac, bc = coefficients(l,x,p.samples)
    raw = [combine(ac,fields),combine(bc,fields)]
    mask = np.array(labels)==f"theta_phi:{l}"
    delta = max(max(abs((row[mask]@vec)*scales[mask]-entry))
                for row,entry in zip((A,B),(-raw[0],raw[1])))
    return dict(algebraic_max_point_error=delta, weak_max_relative_error=max(abs(a-ref[0]),abs(b-ref[1]))/scale)


def main(archive_path, output):
    data = archive_path.read_bytes()
    if hashlib.sha256(data).hexdigest() != TAR_SHA:
        raise ValueError("wrong LFA source")
    profile = json.loads((ART/"G21_cubic/sensitivity/results.json").read_text())
    results = []
    with tarfile.open(fileobj=io.BytesIO(data)) as archive:
        for index, suffix in ((0, "a"), (1, "b")):
            bg = make_background(.15, index)
            rows = []
            for kind, panel, degrees, printed in [
                ("axial", AXIAL, (2,4), (.3879,.4313)[index]),
                ("polar", POLAR, (3,), (1.028,.9068)[index]),
            ]:
                histories = [s for s in profile["continuation"] if s["parity"]==kind
                             and s["m"]==2 and s["polytropic_index"]==index]
                if histories:
                    history = max(histories, key=lambda s: s["pairs"])
                    anchor = next(r for r in history["branches"][0] if r["C"]==.15)
                else:
                    uniform = json.loads((ART/"G23_development/g21_bridge/uniform_bridge.json").read_text())
                    anchor = next(r for r in uniform["raw"] if r["c"] == .15 and r["branch"] == "secondary"
                                  and r["model"] == "Pencil" and r["lmax"] == 16)
                fits = []
                for lo, hi in ((.15,.93),(.4,.93),(.65,.95)):
                    x = np.arange(int(round(100*lo)),int(round(100*hi))+1)/100
                    bgx = sample_background(bg, x)
                    for l, nominal in itertools.product(degrees, (True, False)):
                        fits.append(dict(l=l, shell=[lo,hi], nominal_x=nominal,
                                         **fit_frequency(archive,suffix,panel,l,x,bgx,nominal)))
                rows.append(dict(parity=kind, preprint=printed,
                                 conserved_coarse_continuation=anchor["kappa"],
                                 diagnostic_coarse_continuation=(anchor["kappa_alpha1"] if index else anchor["kappa"]), fits=fits,
                                 weak_rtheta=weak_vorticity(archive,suffix,panel,degrees[0],bg),
                                 manufactured=manufactured(bg,kind,degrees[0])))
                if kind == "axial":
                    rows[-1]["surface"] = surface(archive,suffix,bg,anchor["kappa"],printed)
            results.append(dict(n=index, cases=rows))
    output.write_text(json.dumps(dict(schema=1,compactness=.15,m=2,archive_sha256=TAR_SHA,
                                      measurements=results),indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    main(args.archive, args.output)
