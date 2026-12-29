"""One kinetic law for several stars, with a verifiable worst-star upper bound."""
import numpy as np
from scipy.optimize import linprog

from validation.reference.kernel_experiment import require


def system(projections):
    """One (design, refined) tuple per star. Rows predict plus-minus differences."""
    equality, bounded, targets = [], [], []
    for pair in projections:
        require(len(pair) == 2, "two material grids required")
        for j, p in enumerate(pair):
            b = np.asarray(p["budget"], float)
            f = np.asarray(p["frequency"], float)
            d = np.asarray(p["decay"], float)
            require(b.shape == (16,) and f.shape == d.shape == (5, 16)
                    and np.isfinite([f, d]).all() and np.isfinite(b).all()
                    and np.all(b >= 0) and not f[:, b == 0].any() and not d[:, b == 0].any(),
                    "invalid shell or response")
            # A shell above a star's central density remains in the physical
            # coordinate system. Its entire column is zero for that star.
            (bounded if j else equality).append(b)
            bounded.extend(f[:4])
            bounded.extend(d[:4])
            targets.append(d[4])
    blocks = tuple(.1*np.asarray(a) for a in (equality, bounded, targets))
    require(len(equality) and all(np.all(np.linalg.norm(a, axis=1) > 0) for a in blocks),
            "empty response")
    return blocks


def verify(blocks, limit, w):
    """Reconstruct the feasible value and the dual bound in unscaled units."""
    e, b, t = blocks
    u, y, z, alpha = [np.asarray(w[k]) for k in ("u", "y", "z", "alpha")]
    require(np.isfinite(limit) and 0 < limit < 1 and limit == w["limit"]
            and u.shape == (t.shape[1],) and y.shape == (len(e),)
            and z.shape == (len(b),) and alpha.shape == (len(t),), "wrong LP dimensions")
    require(max(abs(u)) <= 1+1e-10 and max(abs(e@u)) < 1e-11
            and max(abs(b@u)) < limit+1e-11, "infeasible shared law")
    require(min(alpha) >= 0 and abs(sum(alpha)-1) < 1e-10, "invalid target weights")
    lower = min(t@u)
    upper = sum(abs((alpha/sum(alpha))@t-y@e-z@b))+limit*sum(abs(z))
    require(abs(w["lower"]-lower) < 1e-12 and abs(w["upper"]-upper) < 1e-12
            and abs(lower-upper) < 1e-9 and lower >= -1e-10, "dual mismatch")
    return dict(moment=(e@u).tolist(), max_bounded=float(max(abs(b@u))), targets=(t@u).tolist())


def solve(blocks, limit):
    e, b, t = blocks
    es = np.linalg.norm(e, axis=1)
    bs = np.linalg.norm(b, axis=1)
    ts = np.max(np.linalg.norm(t, axis=1))
    q = b/bs[:, None]
    rhs = limit/bs
    # z0 is the epigraph variable in units of the common target scale.
    eq = np.column_stack((e/es[:, None], np.zeros(len(e))))
    ub = np.vstack([np.column_stack((np.vstack([q, -q]), np.zeros(2*len(b)))),
                    np.column_stack((-t/ts, np.ones(len(t))))])
    r = linprog(np.r_[np.zeros(t.shape[1]), -1.], A_eq=eq, b_eq=np.zeros(len(e)),
                A_ub=ub, b_ub=np.r_[rhs, rhs, np.zeros(len(t))],
                bounds=[(-1., 1.)]*t.shape[1]+[(None, None)], method="highs-ds",
                options={"primal_feasibility_tolerance": 1e-10,
                         "dual_feasibility_tolerance": 1e-10})
    require(r.success, "joint LP failed")
    u = r.x[:-1]
    y = -ts*r.eqlin.marginals/es
    top, bottom, alpha = np.split(-r.ineqlin.marginals, [len(b), 2*len(b)])
    z = ts*(top-bottom)/bs
    upper = sum(abs((alpha/sum(alpha))@t-y@e-z@b))+limit*sum(abs(z))
    w = dict(limit=limit, u=u.tolist(), y=y.tolist(), z=z.tolist(), alpha=alpha.tolist(),
             lower=float(min(t@u)), upper=float(upper))
    verify(blocks, limit, w)
    return w
