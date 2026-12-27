"""Fixed-star control with coincident frozen gap and first kinetic moment."""
import argparse
import math
from pathlib import Path

import numpy as np

from compose_cowling._run_io import digest, read_json, write_json
from compose_eos.artifact import digest as hash_value
from compose_modes import continue_matrix, prepare_joined
from compose_modes.cowling_cli import _runtime


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def moment_control(profile):
    a = np.asarray(profile, float)
    if (a.ndim != 2 or a.shape[1] != 5 or len(a) < 2 or not np.isfinite(a).all()
            or np.any(a[:, 1:] < 0) or np.any(np.diff(a[:, 0]) <= 0)):
        raise ValueError("invalid response")
    d, b = a[:, 1:3], a[:, 3:]
    if np.any(np.any((d > 0) & (b == 0), axis=1) & np.any((d > 0) & (b > 0), axis=1)):
        raise ValueError("finite and conserved weights cannot be combined")
    out = np.zeros_like(a)
    out[:, 0] = a[:, 0]
    out[:, 2] = d.sum(axis=1)
    first = (d*b).sum(axis=1)
    np.divide(first, out[:, 2], out=out[:, 4], where=out[:, 2] > 0)
    require(np.allclose(first, out[:, 2]*out[:, 4], atol=0., rtol=5e-15), "moment mismatch")
    return out.tolist()


def partition(prob, b, radial, omega):
    """Positive frequency, all rates already in the same time coordinate."""
    if not (0 < omega < math.inf and np.all(np.isfinite(b)) and np.all(b >= 0)
            and np.all(prob >= 0) and np.all(radial >= 0) and prob.shape == b.shape
            and np.allclose(prob.sum(axis=1), 1., rtol=0., atol=1e-14)
            and abs(radial.sum()-1.) < 1e-14):
        raise ValueError("invalid positive measure")
    t = b/(b-1j*omega)
    mean = (prob*t).sum(axis=1)
    intrinsic = (prob*abs(t-mean[:, None])**2).sum(axis=1)
    pooled = radial@mean
    inside = float(radial@intrinsic)
    between = float(radial@abs(mean-pooled)**2)
    total = float(pooled.real-abs(pooled)**2)
    require(np.max(abs(mean.real-abs(mean)**2-intrinsic)) < 3e-15
            and abs(total-inside-between) < 3e-15, "relaxation variance identity")
    return dict(omega_s_inv=omega, within=inside, between=between, total=total)


def mixtures(bg, profile, density_grid):
    h, u, v, a, b = np.asarray(profile)[1:].T
    n = np.asarray(density_grid)
    ix = (n >= .22) & (u+v > 0)
    # Diagnostic quadrature across the active core, independent of any mode.
    delta = np.diff(np.log(n[ix]))
    radial = .5*(np.r_[0., delta]+np.r_[delta, 0.])
    radial /= radial.sum()
    lapse = np.sqrt(1-2*bg.mass_geom_km/bg.radius_km)*np.exp(bg.surface_h-h[ix])
    d = np.column_stack((u[ix], v[ix]))
    p = d/d.sum(axis=1)[:, None]
    rates = np.column_stack((a[ix], b[ix]))*lapse[:, None]
    require(np.all(rates > 0.), "inactive pole in the supported core")
    single = (p*rates).sum(axis=1, keepdims=True)
    b1, b2 = rates.T
    peak = p[:, 0]*p[:, 1]*((b2-b1)/(b1+b2))**2
    k = int(np.argmax(peak))
    optimum = float(np.sqrt(b1[k]*b2[k]))
    check = partition(p[k:k+1], rates[k:k+1], np.ones(1), optimum)
    require(abs(check["within"]-peak[k]) < 1e-15, "peak identity")
    trials = []
    for omega in (1., optimum, math.tau*50., math.tau*170.):
        one = partition(np.ones_like(single), single, radial, omega)
        two = partition(p, rates, radial, omega)
        require(one["within"] == 0. and one["between"] > 0. and two["within"] > 0.,
                "local and pooled mechanisms not separated")
        trials.append(dict(two=two, one=one))
    return dict(samples=len(radial), max_shell_defect=float(peak[k]),
                density_at_max_fm3=float(n[ix][k]), omega_at_max_s_inv=optimum,
                weighting="normalized trapezoid in log n, n >= 0.22 fm^-3", trials=trials)


def run(directory, key):
    runtime = _runtime()
    identity = digest(__file__)
    source = directory/(key+".json")
    before = digest(source)
    original = read_json(source)
    require(original["runtime"] == runtime and original["status"] == "LOCAL_REACTION_PATH_CHECKED",
            "incompatible inputs")
    model = original["source_model"]
    bg, profile, meta = prepare_joined(.55, response_points=model["response_points"])
    require(meta == model and profile == original["response"]["profile"], "material mismatch")
    controls = moment_control(profile)
    result = continue_matrix(bg, [44., 190.], profile=controls, interpolation="measure")
    require(result["status"] == "LOCAL_REACTION_PATH_CHECKED" and
            result["seed_window"] == original["seed_window"], "different frozen branches")
    shifts = []
    for a,b in zip(original["modes"], result["modes"], strict=True):
        require(a["frozen_label"] == b["frozen_label"] and a["frozen_hz"] == b["frozen_hz"],
                "lost ancestor")
        shifts.append(dict(label=a["frozen_label"], control_hz=[b["real_hz"], b["imag_hz"]],
                           real_hz=a["real_hz"]-b["real_hz"], imag_hz=a["imag_hz"]-b["imag_hz"]))
    require(len(shifts) == 3, "unexpected root count")
    summary = mixtures(bg, profile, meta["density_grid_fm3"])
    require(before == digest(source) and runtime == _runtime() and identity == digest(__file__),
            "inputs changed")
    return dict(model="nodal_first_moment_control", parent_sha256=before, script_sha256=identity,
                control_sha256=hash_value(controls), shifts=shifts, partition=summary,
                seed=None, window_hz=[44.,190.], ell=2, m=0)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("key", choices=("ref", "fine", "finer"))
    args = parser.parse_args()
    path = args.directory/("matched_"+args.key+".json")
    if path.is_symlink() or path.exists():
        parser.error("choose a new control path")
    report = run(args.directory, args.key)
    print(report["shifts"], flush=True)
    write_json(path, report)
