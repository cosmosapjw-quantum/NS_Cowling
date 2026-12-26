"""Local polar comparison on the same pinned, cold SFHo material and central density."""
from __future__ import annotations

import math

import numpy as np

from .background import BackgroundEOS, EOSPoint, FAC, sha, solve_background
from .buoyancy import identify_stratified, _transport
from .contours import SpectralWindow, root_count
from .exterior import ExteriorProblem, line_distance
from .frozen_eos import prepare_sfho
from .material import digest
from .operators import C_KM
from .polar import PolarOperator, coefficients
from .lowfreq import LowFrequencyPolar, low_coefficients
from .radiative_check import _moment


def _require(value, reason):
    if not value:
        raise ArithmeticError(reason)


class _SFHo(BackgroundEOS):
    """Vacuum completion of the exact pressure-integrated Cowling model."""

    kind = "sfho_npe"
    h_min = 0.
    model = None
    css = None
    completion = "gamma_4/3"
    complete = True
    transitions = bands = ()

    def __init__(self, bg, gap, meta):
        self.source = bg.eos
        _require(self.source.base.gamma == 4/3 and gap[0][1] == 0 and
                 gap[1][1] == 0, "unsupported surface law")
        self.h_max = bg.h_c
        self.h, self.d = np.asarray(gap).T
        self.breaks = tuple(float(h) for h in self.source.hnodes if h < self.h_max)
        self.identity = digest(dict(source=sha(__file__), inputs=meta["inputs_sha256"],
                                    gap=meta["response_sha256"], hc=bg.h_c))

    def enthalpy_at_density(self, n):
        return self.source.enthalpy_at_density(n)

    def point(self, h, phase=None):
        if phase not in (0, None) or not 0 <= h <= self.h_max:
            raise ValueError("outside SFHo background")
        if h == 0:
            return EOSPoint(0., 0., 0., self.source.base.evac, 0., 0., 0., 0.,
                            "VANISHING_DENSITY_LIMIT")
        s = self.source.state_at_enthalpy(h)
        n, p, e, c = s["n"], s["p"], s["epsilon"], s["cs2_over_c2"]
        inv = 1/c - float(np.interp(h, self.h, self.d))
        _require(inv >= 1, "acausal response")
        return EOSPoint(p*FAC, e*FAC, n, (e+p)/n, c, 1/inv, (p+e)*FAC/c, n/c, "MATERIAL")


def _surface(op, omega, hs):
    """Regular LD surface columns for H ~ (1-x)^3, in Q=X/H variables."""
    b = op.background
    _require(0 < hs < b.eos.breaks[0] and b.eos.source.base.gamma == 4/3,
             "cutoff outside index-three surface chart")
    q = op.q(b.state_at_enthalpy(hs))
    dx = 1 - q[0]
    raw = np.eye(4, 3, dtype=complex)
    y = raw.copy()
    # With H as the local scale, the last point equation returns x X'/H.
    # Sampling its regular part at hs gives the exact O(dx) correction
    # up to O(dx^2). X vanishes one power faster than H.
    args = (op.ell, op.frequency(omega), q[2]+q[3], q)
    y[3] = -dx*coefficients(*args, raw)[0][3]/4
    y[:3] -= dx*coefficients(*args, y)[0][:3]
    master = np.column_stack([op.surface_state_to_master(v, omega) for v in raw.T])
    return y, master


def _matrix(op, state, w):
    """Return d/dt, t=log((hc-h)/h), with Q replacing X/Hc."""
    q = op.q(state)
    xg = q[0]**2*q[6]
    if isinstance(op, LowFrequencyPolar):
        matrix = low_coefficients(op.ell, w, op.Hc, q, state.chi_eq, np.eye(4))[0]
    else:
        matrix = coefficients(op.ell, w, q[2]+q[3], q, np.eye(4))[0]
        matrix[3, 3] += xg*(1+1/state.chi_eq)
    return matrix * (state.h*(1-state.h/op.background.central_h)/xg)


class _Grid:
    """Precompute the three Laurent coefficients on a fixed, knot-aligned mesh."""

    def __init__(self, op, h0, h1, cells, subdivisions):
        b = op.background
        hc = b.central_h
        table = np.array(b.eos.breaks)
        sub = np.linspace(table[:-1], table[1:], subdivisions, endpoint=False)
        knots = np.r_[sub.ravel(), table[-1], b.eos.h]
        extra = np.unique(knots[(min(h0, h1) < knots) & (knots < max(h0, h1))])
        t0, t1 = np.log((hc-np.array([h0, h1]))/[h0, h1])
        edges = np.unique(np.r_[np.linspace(t0, t1, cells+1), np.log((hc-extra)/extra)])
        if t0 > t1:
            edges = edges[::-1]
        t = np.empty(len(edges)*2-1)
        t[::2] = edges
        t[1::2] = (edges[1:]+edges[:-1])/2
        h = hc/(1+np.exp(t))
        h[0], h[-1] = h0, h1
        states = [b.state_at_enthalpy(float(v)) for v in h]
        # At the pressure-law join chi_eq may jump. Use one-sided values.
        join = b.eos.breaks[0]
        self.dt = np.diff(edges)[:, None, None]
        self.x = np.array([q.r_km/op.R for q in states[::2]])
        self.weight = np.sqrt([(q.epsilon+q.pressure)*math.exp(q.Lambda-q.Phi)
                               for q in states[::2]])
        self.powers = []
        for w in (.25, .5, 1.):
            a = np.array([_matrix(op, q, w) for q in states])
            triples = np.stack((a[:-1:2], a[1::2], a[2::2]), axis=1)
            if min(h0, h1) < join < max(h0, h1):
                j = int(np.argmin(abs(h[::2]-join)))
                for i, side in ((j-1, 2), (j, 0)):
                    hq = np.nextafter(join, h[2*i+1])
                    triples[i, side] = _matrix(op, b.state_at_enthalpy(float(hq)), w)
            self.powers.append(triples*self.dt[:, None])
        basis = np.array([[1., w*w, 1/(w*w)] for w in (.25, .5, 1.)])
        self.powers = np.einsum("ij,jklmn->iklmn", np.linalg.inv(basis), self.powers)

    def advance(self, y, w, trace=None):
        c, p, m = self.powers
        a, b, d = (c + w*w*p + m/(w*w)).transpose(1, 0, 2, 3)
        k2 = b + .5*(b @ a)
        k3 = b + .5*(b @ k2)
        k4 = d + d @ k3
        transfer = np.eye(4) + (a+2*(k2+k3)+k4)/6
        if trace is not None:
            trace.append(y)
        for mat in transfer:
            y = mat @ y
            if trace is not None:
                trace.append(y)
        return y


class _Disk:
    def __init__(self, star, closure, cells, method, center, surface, match, chart, subdivisions):
        if chart not in ("Q", "V") or method not in ("collocation", "ray"):
            raise ValueError("unsupported chart or exterior")
        cls = LowFrequencyPolar if chart == "V" else PolarOperator
        self.op = op = cls(star, closure, 2)
        self.ext = ExteriorProblem.from_background(star, 2, "polar")
        self.method = method
        self.center = center*op.R
        self.hs = surface*star.central_h
        q = star.state_at_radius(self.center)
        self.hratio = op.Hc/((q.epsilon+q.pressure)*op.R**2)
        hm = star.central_h*match
        self.left = _Grid(op, q.h, hm, cells, subdivisions)
        self.right = _Grid(op, self.hs, hm, cells, subdivisions)
        self.scale = C_KM/star.mass_geom_km
        self.cache = {}
        self.k0 = None

    def _frames(self, k):
        op = self.op
        omega = self.scale*k
        w = op.frequency(omega)
        outer, master = _surface(op, omega, self.hs)
        if isinstance(op, LowFrequencyPolar):
            y = op.low_center_basis(omega, self.center)
            q = op.q(op.background.state_at_enthalpy(self.hs))
            outer[3] = coefficients(op.ell, w, q[2]+q[3], q, outer)[2]
        else:
            y = op.regular_basis(omega, self.center)
            y[3] *= self.hratio
        return y, outer, master

    def _profile(self, k, coef):
        op = self.op
        w = op.frequency(self.scale*k)
        y, outer, _ = self._frames(k)
        left, right = [], []
        self.left.advance(y @ coef[:2], w, left)
        self.right.advance(outer @ coef[2:], w, right)
        mismatch = np.linalg.norm(left[-1]-right[-1])/np.linalg.norm(left[-1])
        _require(mismatch < 1e-5, "interior profile mismatch")
        # Use the same positive kinetic weighting as Cowling, in LD gauge.
        x = np.r_[self.left.x, self.right.x[-2::-1], 1.]
        weight = np.r_[self.left.weight, self.right.weight[-2::-1], 0.]
        profile = np.vstack([left, right[-2::-1], np.zeros(4)])[:, 2:]
        return _transport(x, weight, profile, 2, 2049)

    def matrix(self, k):
        if self.k0 is None:
            raise ValueError("disk not configured")
        if k in self.cache:
            return self.cache[k][0]
        op = self.op
        omega = self.scale*k
        w = op.frequency(omega)
        y, outer, master = self._frames(k)
        if self.method == "ray":
            ext = self.ext.contour(omega, op.R, theta=.55, endpoint=30./self.k0)
        else:
            ext = self.ext.collocation(omega, op.R, theta=.55, scale=2./self.k0, points=96)
        v = ext["state"].copy()
        v[1] /= op.background.compactness
        a = np.zeros((5, 5), complex)
        a[:4, :2] = self.left.advance(y, w)
        a[:4, 2:] = -self.right.advance(outer, w)
        a[4, 2:] = master[0]*v[1] - master[1]*v[0]
        _require(np.isfinite(a).all(), "nonfinite matching matrix")
        self.cache[k] = a, master, v
        return a

    def determinant(self, k):
        return complex(np.linalg.det(self.matrix(k)))

    def locate(self, center_hz, radius_hz, profiles=None, *, empty=False):
        """Use one fixed analytic exterior frame throughout each disk."""
        self.cache.clear()
        hz = self.scale/math.tau
        self.k0 = center_hz/hz
        window = SpectralWindow(complex(self.k0), radius_hz/hz, 2, "polar")
        report = root_count(self.determinant, window, n=4, budget=24)
        _require(report["status"] == "COUNT_STABLE_NUMERICALLY" and
                 report["zero_count"] == int(not empty), report.get("reason") or "disk count differs")
        if empty:
            return dict(count=report["zero_count"], disk_center_hz=center_hz, radius_hz=radius_hz,
                        max_phase_rad=max(q["max_phase"] for q in report["levels"]))
        first = _moment(self.matrix, window, 8)
        last = _moment(self.matrix, window, 16)
        k = last[0]
        margin = window.radius-abs(k-window.center)
        spread = abs(k-first[0])
        _require(margin > 0 and spread < 1e-5*margin, "unstable pole moments")
        a = self.matrix(k)
        scales = np.linalg.norm(a, axis=0)
        _, master, v = self.cache[k]
        u, s, vh = np.linalg.svd(a/scales)
        coef = vh[-1].conj()/scales
        mismatch = line_distance(master @ coef[2:], v)
        step = margin/32
        lhs = u[:, -1].conj()
        slope = lhs @ (self.matrix(k+step)-self.matrix(k-step)) @ coef/(2*step)
        _require(abs(slope) > 0, "vanishing projected slope")
        correction = abs((lhs @ a @ coef)/slope)
        floor = np.finfo(float).eps*s[0]/abs(slope)
        overlaps = {}
        if profiles is not None and isinstance(self.op, LowFrequencyPolar):
            vec = self._profile(k, coef)
            overlaps = {label: float(abs(np.vdot(vec, p))) for label, p in profiles.items()}
        return dict(kinetic_overlap=overlaps, frequency_hz=float(k.real*hz), omega_imag_rad_s=float(k.imag*self.scale),
                    count=report["zero_count"], disk_center_hz=center_hz, radius_hz=radius_hz,
                    frequencies=len(self.cache), max_phase_rad=max(q["max_phase"] for q in report["levels"]),
                    moment_rank_ratio=last[1], moment_defect=last[2],
                    moment_spread_hz=float(spread*hz), svd_relative=float(s[-1]/s[0]),
                    outgoing_mismatch=mismatch, correction_hz=float(correction*hz),
                    roundoff_indicator_hz=float(floor*hz))

# Local disks in cyclic Hz, chosen by pilot scans for n_c=0.55 fm^-3.
_DISKS = {
    "equilibrated": {"f": (1948., 30.), "p1": (6217., 30.), "p2": (9231., 20.)},
    "frozen_composition": {"g2": (36.82, .65), "g1": (105., 3.), "f": (1948., 30.),
                           "p1": (6232., 30.), "p2": (9265., 20.)},
}
_CONTROLS = (
    dict(cells=768, subdivisions=4, method="collocation", chart="Q", center=.003, surface=1e-4, match=.45),
    dict(cells=1280, subdivisions=8, method="ray", chart="V", center=.002, surface=3e-5, match=.38),
    dict(cells=2048, subdivisions=16, method="collocation", chart="V", center=.0015, surface=1e-5, match=.5),
)


def _level(level, closure):
    bg, gap, meta = prepare_sfho(.55, response_points=513+512*level,
                                  native_samples=8193+8192*level)
    eos = _SFHo(bg, gap, meta)
    star = solve_background(eos, central_h=bg.h_c, rtol=1e-10/(level+1),
                            max_step_h=.003/(level+1), r0_km=.001/(level+1))
    _require(abs(star.mass_geom_km/bg.mass_geom_km-1) < 2e-7 and
             abs(star.radius_km/bg.radius_km-1) < 2e-7, "TOV backgrounds differ")
    frozen = closure == "frozen_composition"
    modes = {}
    windows = [([1900., 10500.], 100.)]
    if frozen:
        windows.append(([34., 110.], 4.))
    for window, step in windows:
        result = identify_stratified(bg, window, inverse_gap=gap if frozen else 0.,
                                     step_hz=step, keep_profiles=True, base_intervals=4096)
        _require(result["status"] == "SIGNED_WINDOW_CHECKED", result["reason"])
        modes.update({m["label"]: m for m in result["modes"]})
    _require(modes.keys() == _DISKS[closure].keys(), "unexpected Cowling orders")
    profiles = {k: q.pop("profile") for k, q in modes.items()}
    disk = _Disk(star, closure, **_CONTROLS[level])
    poles = {k: disk.locate(*spec, profiles) for k, spec in _DISKS[closure].items()}
    negative = {} if frozen else {
        k: disk.locate(*spec, empty=True) for k, spec in _DISKS["frozen_composition"].items()
        if k.startswith("g")}
    return dict(equilibrated_controls=negative, source=meta, gr_mass_geom_km=star.mass_geom_km, gr_radius_km=star.radius_km,
                gr_identity=star.identity, gr_controls=star.controls, interior=_CONTROLS[level],
                cowling=modes, windows=windows, poles=poles)

def _assess(levels, label):
    """Compare like-for-like local poles and suppress weak damping estimates."""
    _require(len(levels) == 3 and [q["interior"] for q in levels] == list(_CONTROLS),
             "three prescribed refinements required")
    poles = [level["poles"][label] for level in levels]
    cowling = [level["cowling"][label] for level in levels]
    _require(all(p["count"] == 1 and 0 <= p["svd_relative"] < 1e-7 and
                 0 <= p["outgoing_mismatch"] < 2e-6 for p in poles), "matching check failed")
    for row in poles[1:]:
        ov = row["kinetic_overlap"]
        _require(.99 < ov[label] <= 1+1e-13 and
                 all(0 <= v < .2 for k,v in ov.items() if k != label), "ambiguous displacement match")
    f = [p["frequency_hz"] for p in poles]
    g = [c["frequency_hz"] for c in cowling]
    im = [p["omega_imag_rad_s"] for p in poles]
    errors = [p[tag] for p in poles for tag in
              ("moment_spread_hz", "correction_hz", "roundoff_indicator_hz")]
    _require(np.isfinite(f+g+im+errors).all() and min(errors) >= 0 and min(f+g) > 0,
             "invalid sensitivity data")
    gr_shift = max(f)-min(f)+sum(errors)
    cow_shift = max(g)-min(g)+max(abs(q["shift_hz"]) for q in cowling)
    _require(gr_shift <= max(.001, 1e-5*f[-1]) and cow_shift <= max(.001, 1e-5*g[-1]),
             "frequency sensitivity exceeds target")
    im_shift = max(im)-min(im)+math.tau*sum(errors)
    damped = bool(im[-1] < 0 and 0 < im_shift <= .001*(-im[-1]))
    return dict(cowling_hz=g[-1], gr_hz=f[-1], cowling_sensitivity_hz=cow_shift,
                gr_sensitivity_hz=gr_shift, cowling_minus_gr_fraction=(g[-1]-f[-1])/f[-1],
                minimum_overlap=min(q["kinetic_overlap"][label] for q in poles[1:]),
                imaginary_sensitivity_rad_s=im_shift,
                rate_status="SAMPLED_DRIFT_CHECKED" if damped else "UNRESOLVED",
                omega_imag_rad_s=im[-1] if damped else None,
                amplitude_time_s=-1/im[-1] if damped else None)


def compare_sfho_poles(closure):
    """Local l=2 displacement comparisons, pinned n_c=0.55 fm^-3, no family proof."""
    if closure not in _DISKS:
        raise ValueError("equilibrated or frozen_composition required")
    report = dict(schema="ns_cowling.same_star.v1", closure=closure, ell=2, m=0,
                  density_fm3=.55, levels=[], status="UNRESOLVED", comparisons={},
                  completeness="NOT_CERTIFIED", reason=None)
    try:
        for level in range(3):
            report["levels"].append(_level(level, closure))
        rows = {label: _assess(report["levels"], label) for label in _DISKS[closure]}
        report.update(comparisons=rows, status="LOCAL_FREQUENCIES_CHECKED")
    except (ValueError, ArithmeticError, RuntimeError, np.linalg.LinAlgError) as exc:
        report["reason"] = str(exc)
    return report
