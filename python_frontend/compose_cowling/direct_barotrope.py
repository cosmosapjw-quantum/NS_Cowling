"""Direct source-knot EOS provider: monotone PCHIP g(log P), first-law n reconstruction.

The original pressure and energy-density knots are never modified.  Baryon
number density and chemical potential are derived from the cold first law.
"""
from __future__ import annotations
import math
import hashlib
import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
from scipy.interpolate import PchipInterpolator

_GL_X, _GL_W = np.polynomial.legendre.leggauss(16)


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


@dataclass(frozen=True)
class EOSState:
    pressure: float
    energy: float
    number_density: float
    chemical_potential: float
    sound_speed_sq: float


class DirectBarotrope:
    """A causal, thermodynamically closed continuous curve through raw P-epsilon knots."""

    def __init__(self, pressure: np.ndarray, energy: np.ndarray, number_density: np.ndarray,
                 chemical_potential: np.ndarray, *, anchor: str = "first"):
        """``anchor`` selects the knot whose n_B fixes the first-law integration
        d ln n = d eps/(eps + P): "first" (lowest pressure) or "last".  A phase
        branch that ends at a coexistence point is anchored there so the
        interface state is reproduced exactly; any knot-level first-law
        inconsistency of the table then appears at the opposite end."""
        if anchor not in ("first", "last"):
            raise ValueError("anchor must be 'first' or 'last'")
        self.anchor = anchor
        p = np.asarray(pressure, dtype=float)
        e = np.asarray(energy, dtype=float)
        n = np.asarray(number_density, dtype=float)
        mu_source = np.asarray(chemical_potential, dtype=float)
        if any(a.ndim != 1 for a in (p, e, n, mu_source)) or len(p) < 2 or not (len(p) == len(e) == len(n) == len(mu_source)):
            raise ValueError("P, epsilon and n_B must be equally sized one-dimensional arrays (N>=2)")
        if any(not np.all(np.isfinite(a)) for a in (p, e, n, mu_source)):
            raise ValueError("EOS arrays contain non-finite values")
        if np.any(p <= 0) or np.any(e <= 0) or np.any(n <= 0) or np.any(mu_source <= 0):
            raise ValueError("P, epsilon and n_B must be positive")
        if np.any(np.diff(p) <= 0) or np.any(np.diff(e) <= 0) or np.any(np.diff(n) <= 0):
            raise ValueError("P, epsilon and n_B must be strictly increasing")
        with np.errstate(over="ignore", invalid="ignore"):
            closure = np.abs(e + p - mu_source*n) / (e + p)
        if not np.all(np.isfinite(closure)):
            raise ValueError("source Euler closure is not representable")
        self.raw_first_law_max_relative_residual = float(np.max(closure))
        if self.raw_first_law_max_relative_residual > 2e-12:
            raise ValueError("source knot first-law identity exceeds 2e-12 relative tolerance")
        if np.any(np.diff(mu_source) <= 0):
            raise ValueError("source chemical potential must be strictly increasing")
        g = e - p
        if np.any(g <= 0) or np.any(np.diff(g) <= 0):
            raise ValueError("g=epsilon-P must be positive and strictly increasing")
        self.pressure = p.copy()
        self.energy = e.copy()
        self.number_density_source = n.copy()
        self.u = np.log(p)
        width = np.diff(self.u)
        # Require at least half the mantissa to resolve the local coordinate.
        # Distinct log knots alone do not guarantee a resolvable interior.
        log_scale = np.maximum(1., np.maximum(abs(self.u[1:]), abs(self.u[:-1])))
        if np.any(width <= np.sqrt(np.finfo(float).eps)*log_scale):
            raise ValueError("pressure knots are unresolved in log-pressure coordinates")
        self.g = g
        self._g_of_u = PchipInterpolator(self.u, g, extrapolate=False)
        self._dg_du = self._g_of_u.derivative()
        # The derivative of a cubic has at most one interior minimum. Check
        # the whole piece, independently of the samples recorded in audit().
        a, b, c = self._dg_du.c
        # SciPy evaluates the last knot from the left-hand polynomial. A
        # cancellation residual there can dominate P, even when the PCHIP
        # endpoint limiter gives exactly zero. Recover the limited slope.
        self._last_slope = c[-1]
        if len(p) > 2:
            h0, h1 = width[-2:]
            d0, d1 = np.diff(g[-3:])/width[-2:]
            self._last_slope = max(0., ((2*h1+h0)*d1-h1*d0)/(h0+h1))
        vertex = np.divide(-b, 2*a, out=np.zeros_like(b), where=a > 0)
        vertex = np.clip(vertex, 0., width)
        minimum = np.minimum.reduce([c, c+width*(b+a*width), c+vertex*(b+a*vertex)])
        scale = np.maximum.reduce([np.abs(c), np.abs(b*width), np.abs(a*width**2)])
        if np.any(~np.isfinite(minimum)) or np.any(minimum < -512*np.finfo(float).eps*scale):
            raise ValueError("negative or nonfinite PCHIP derivative")
        self._min_dg_du = max(0., float(minimum.min()))

        # d ln(mu)/du = P/W, W = epsilon + P. This bounded integrand does
        # not contain g_u. Subdivide both broad P ranges and sharp changes
        # in W, including cells with tiny P but rapidly increasing g.
        edges = self.u
        for _ in range(64):
            w = 2*np.exp(edges) + self._g_of_u(edges)
            if not np.all(np.isfinite(w)) or np.any(w <= 0):
                raise ValueError("invalid enthalpy density on integration panel")
            split = (np.diff(edges) > 1.) | (w[1:]*.5 > w[:-1])
            if not np.any(split):
                break
            left, right = edges[:-1][split], edges[1:][split]
            mid = (left+right)*.5
            if np.any((mid <= left) | (mid >= right)):
                raise ValueError("first-law density panel is unresolved")
            edges = np.sort(np.r_[edges, mid])
        else:
            raise ValueError("first-law density subdivision limit")
        self._edges = edges
        self._indices = np.searchsorted(edges, self.u)
        increments = self._integrate_mu(edges[:-1], edges[1:])
        # Sum small dimensionless increments before applying the dimensional
        # anchor. Do not repeatedly add them to a large log of an SI value.
        if anchor == "first":
            k = 0
            delta = np.r_[0., np.cumsum(increments, dtype=np.longdouble)]
        else:
            k = -1
            delta = np.r_[-np.cumsum(increments[::-1], dtype=np.longdouble)[::-1], 0.]
        mu0 = (e[k]+p[k])/n[k]
        self._panel_mu = np.asarray(mu0*np.exp(delta), dtype=float)
        self.mu_knots = self._panel_mu[self._indices]
        self.number_density_knots = (e+p)/self.mu_knots
        self.number_density_knots[k] = n[k]
        self.logn_knots = np.log(self.number_density_knots)
        if (not np.all(np.isfinite(self.mu_knots)) or np.any(self.mu_knots <= 0)
                or np.any(np.diff(self.mu_knots) <= 0) or not np.all(np.isfinite(self.logn_knots))
                or np.any(np.diff(self.number_density_knots) <= 0)):
            raise ValueError("first-law state is not finite, positive and strictly increasing")

    def _integrate_mu(self, left, right):
        """Integrate d ln(mu) over one bounded panel (or a batch of panels)."""
        half = .5*(right-left)
        u = np.expand_dims(left, -1) + np.expand_dims(half, -1)*(1.+_GL_X)
        p = np.exp(u)
        return half*((p/(2*p+self._g_of_u(u))) @ _GL_W)

    def _density_residual(self):
        # Independent differential identity, not the algebraic Euler closure.
        left, right = self._edges[:-1], self._edges[1:]
        half = .5*(right-left)
        u = left[:, None] + half[:, None]*(1.+_GL_X)
        p = np.exp(u)
        f = (p+self._dg_du(u))/(2*p+self._g_of_u(u))
        integral = np.add.reduceat(half*(f @ _GL_W), self._indices[:-1])
        return float(np.max(np.abs(integral-np.diff(self.logn_knots))))

    def evaluate(self, pressure: float) -> EOSState:
        p = float(pressure)
        if not np.isfinite(p) or p < self.pressure[0] or p > self.pressure[-1]:
            raise ValueError("pressure query outside original table domain")
        u = float(np.log(p))
        j = int(np.searchsorted(self.pressure, p))
        # Whole-cell derivative admission above bounds endpoint roundoff.
        gu = self._last_slope if u == self.u[-1] else max(0., float(self._dg_du(u)))
        if p == self.pressure[j]:
            eps = self.energy[j]
            n = self.number_density_knots[j]
            mu = self.mu_knots[j]
        else:
            eps = p + float(self._g_of_u(u))
            i = max(0, int(np.searchsorted(self._edges, u))-1)
            mu = self._panel_mu[i]*math.exp(self._integrate_mu(self._edges[i], u))
            n = (eps+p)/mu
        chi = p / (p + gu)
        if not np.all(np.isfinite([eps, n, mu, chi])) or min(eps, n, mu, chi) <= 0 or chi > 1 + 2e-12:
            raise ArithmeticError("interpolated EOS violates positive causal thermodynamics")
        return EOSState(p, float(eps), float(n), float(mu), min(chi, 1.0))

    def evaluate_mu(self, chemical_potential: float) -> EOSState:
        mu = float(chemical_potential)
        if not np.isfinite(mu) or mu < self.mu_knots[0] or mu > self.mu_knots[-1]:
            raise ValueError("chemical-potential query outside original table domain")
        j = int(np.searchsorted(self.mu_knots, mu))
        if mu == self.mu_knots[j]:
            return self.evaluate(self.pressure[j])
        # In very dilute matter d ln(mu)/du can be tiny. Compare log
        # increments directly, and preserve exact cached knot queries above.
        i = int(np.searchsorted(self._panel_mu, mu))-1
        lo, hi = self._edges[i:i+2]
        left = lo
        target = math.log1p((mu-self._panel_mu[i])/self._panel_mu[i])
        for _ in range(80):
            mid = lo + .5*(hi-lo)
            if mid == lo or mid == hi:
                break
            if self._integrate_mu(left, mid) < target:
                lo = mid
            else:
                hi = mid
        p = np.clip(math.exp(lo+.5*(hi-lo)), self.pressure[j-1], self.pressure[j])
        state = self.evaluate(p)
        if abs(state.chemical_potential-mu) > 2e-12*mu:
            raise ArithmeticError("chemical-potential inverse is unresolved")
        return state

    def audit(self) -> dict[str, Any]:
        chi_samples = []
        max_first_law = 0.0
        max_n_rel = float(np.max(np.abs(self.number_density_knots / self.number_density_source - 1.0)))
        for i in range(len(self.pressure) - 1):
            u = np.linspace(self.u[i], self.u[i + 1], 65)
            p = np.exp(u)
            gu = np.maximum(0., self._dg_du(u))
            if i == len(self.pressure)-2:
                gu[-1] = self._last_slope
            chi = p / (p + gu)
            chi_samples.extend(chi.tolist())
        for p, e, n, mu in zip(self.pressure, self.energy, self.number_density_knots, self.mu_knots):
            max_first_law = max(max_first_law, abs(e + p - mu * n) / max(abs(e + p), 1e-300))
        return {
            "rows": int(len(self.pressure)),
            "intervals": int(len(self.pressure) - 1),
            "pressure_knots_preserved": True,
            "energy_knots_preserved": True,
            "source_number_density_max_relative_change": max_n_rel,
            "first_law_max_relative_residual": float(max_first_law),
            "raw_knot_first_law_max_relative_residual": self.raw_first_law_max_relative_residual,
            "min_chi_sampled": float(np.min(chi_samples)),
            "max_chi_sampled": float(np.max(chi_samples)),
            "g_strictly_increasing": bool(np.all(np.diff(self.g) > 0)),
            "min_dg_du": self._min_dg_du,
            "max_abs_log_density_integral_residual": self._density_residual(),
            "quadrature_panels": len(self._edges)-1,
            "quadrature": "GL16 d ln(mu), panel delta ln(P) <= 1 and W_right/W_left <= 2",
        }


def audit_csv(source: Path) -> dict[str, Any]:
    source = Path(source)
    raw = np.genfromtxt(source, delimiter=",", names=True, dtype=None, encoding="utf-8")
    model = DirectBarotrope(
        raw["pressure_mev_fm3"], raw["energy_mev_fm3"], raw["n_b_fm3"], raw["mu_b_mev"]
    )
    return {
        "schema": "direct-source-knot-p-epsilon-pchip-v1",
        "source_path": str(source.resolve()),
        "source_sha256": sha256(source),
        "representation": "PCHIP(g=epsilon-P versus ln(P)); n_B from cold first-law quadrature; mu_B=(epsilon+P)/n_B",
        "source_mutated": False,
        "metrics": model.audit(),
    }


def audit_directory(source_dir: Path, output_dir: Path) -> dict[str, Any]:
    source_dir, output_dir = Path(source_dir), Path(output_dir)
    files = [p for p in sorted(source_dir.glob("*.csv")) if p.name != "spectrum_summary_234.csv"]
    if not files:
        raise FileNotFoundError(f"no source EOS CSV files found in {source_dir}")
    receipts = []
    for source in files:
        receipt = audit_csv(source)
        target = output_dir / f"{source.stem}.direct_eos.json"
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
        receipts.append(receipt)
    manifest = {
        "schema": "direct-source-knot-eos-audit-manifest-v1",
        "n_tables": len(receipts),
        "source_tables_modified": 0,
        "provider": "monotone_PCHIP_epsilon_minus_pressure_of_logP_with_firstlaw_density_v1",
        "all_admissible": all(
            r["metrics"]["min_chi_sampled"] > 0
            and r["metrics"]["max_chi_sampled"] <= 1 + 2e-12
            and r["metrics"]["first_law_max_relative_residual"] < 5e-14
            and r["metrics"]["max_abs_log_density_integral_residual"] <= 2e-12
            for r in receipts
        ),
        "receipts": receipts,
    }
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "direct_eos_audit_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )
    return manifest
