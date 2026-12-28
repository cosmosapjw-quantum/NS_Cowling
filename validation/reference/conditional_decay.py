"""Bound g5 decay at fixed first moment and lower-mode tangents."""
import numpy as np
from scipy.optimize import linprog

from validation.reference.modal_kernel import require


def constraints(projection, *, lower=4, frequency=True):
    p = np.asarray(projection["budget"])
    f = np.asarray(projection["frequency"])
    d = np.asarray(projection["decay"])
    require(p.ndim == 1 and f.shape == d.shape == (5, len(p)) and 1 <= lower <= 4
            and np.isfinite([f, d]).all() and np.isfinite(p).all() and np.all(p > 0),
            "invalid tangent rows")
    return np.vstack([p, d[:lower], f[:lower if frequency else 0]]), d[4]


def bound(projection, **kwargs):
    """Maximize t u with A u = 0 and |u_i| <= 1. Retain both witnesses."""
    a, t = constraints(projection, **kwargs)
    scales = np.linalg.norm(a, axis=1)
    norm = np.linalg.norm(t)
    require(min(scales) > 0 and norm > 0, "empty constraint or target")
    a = a/scales[:, None]
    result = linprog(-t/norm, A_eq=a, b_eq=np.zeros(len(a)), bounds=(-1., 1.),
                     method="highs-ds", options={"primal_feasibility_tolerance": 1e-10,
                                                "dual_feasibility_tolerance": 1e-10})
    require(result.success, "linear optimization failed")
    u, dual = result.x, -norm*result.eqlin.marginals
    witness = dict(u=u.tolist(), dual=dual.tolist(), maximum=float(t@u),
                   upper=float(np.linalg.norm(t-dual@a, ord=1)),
                   singular_values=np.linalg.svd(a, compute_uv=False).tolist())
    verify(projection, witness, **kwargs)
    return witness


def verify(projection, witness, **kwargs):
    raw, t = constraints(projection, **kwargs)
    a = raw/np.linalg.norm(raw, axis=1)[:, None]
    u = np.asarray(witness["u"])
    dual = np.asarray(witness["dual"])
    require(u.shape == t.shape and dual.shape == (len(a),) and np.max(abs(u)) <= 1+1e-10
            and np.max(abs(a@u)) < 2e-10, "infeasible primal")
    lo, hi = t@u, np.linalg.norm(t-dual@a, ord=1)
    require(abs(lo-witness["maximum"]) < 1e-12 and abs(hi-witness["upper"]) < 1e-12
            and abs(hi-lo) < 1e-9 and lo > -1e-10, "inconsistent dual or gap")
    sv = np.linalg.svd(a, compute_uv=False)
    require(np.allclose(witness["singular_values"], sv, atol=1e-12, rtol=1e-10),
            "inconsistent singular values")


def drift(primary, other):
    """Keep row weights fixed when measuring a change of discretization."""
    def stack(p):
        a, t = constraints(p)
        return np.vstack([a, t])
    a, b = stack(primary), stack(other)
    scale = np.linalg.norm(a, axis=1)[:, None]
    return dict(norm=float(np.linalg.norm((b-a)/scale, ord=2)),
                smallest=float(np.linalg.svd(a/scale, compute_uv=False)[-1]))
