"""Local linear beta-equilibration rates on the cold SFHo npe background.

Use proper seconds. A table of net *slopes* or an explicit normal-fluid
modified-Urca approximation is required. See docs/production/BETA_RATES.md.
"""
from __future__ import annotations

import hashlib
import io
import math
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

from compose_eos.artifact import digest
from compose_eos.rkte_lagrangian_star import HC, ME, MN
from compose_eos.rkte_nc_transport import mu_spectrum
from compose_eos.rkte_urca_shell import MREF
from .frozen_eos import _ColdNPE, _PINS

_MP = 938.27201
_GATE = (.16, .20)  # RKTE_INTERNAL09 homogeneous core support, fm^-3


def _grid(bg, points, extra=()):
    if not isinstance(bg.eos, _ColdNPE):
        raise ValueError("requires the cold SFHo npe background from prepare_sfho")
    if type(points) is not int or not 33 <= points <= 4097:
        raise ValueError("points must be an integer in 33..4097")
    nc = bg.central_density_fm3
    if not (_GATE[0] < nc <= 1. and 0 < bg.surface_h < bg.h_start < bg.h_c
            and bg.eos.enthalpy_at_density(nc) == bg.h_c):
        raise ValueError("inconsistent background or outside tested core range (0.16,1] fm^-3")
    knots = np.r_[np.geomspace(.08, nc, points), bg.eos.base.rawcold[:, 1],
                  _GATE, extra]
    n = np.unique(knots[(knots >= _GATE[0]) & (knots <= nc)])
    h = np.array([bg.eos.enthalpy_at_density(float(x)) for x in n])
    if not (bg.surface_h < h[0] and np.all(np.diff(h) > 0)):
        raise ValueError("unresolved rate knots")
    return n, h


def _profile(bg, n, h, slope, **source):
    # dY/dtau = lambda * (mu_n - mu_p - mu_e) / n.
    # The cold base stores d e/dY = -affinity, H = d² e/dY² in MeV.
    H = bg.eos.base.props(n)[7]
    t = np.clip((n-_GATE[0])/(_GATE[1]-_GATE[0]), 0., 1.)
    with np.errstate(over="ignore", invalid="ignore"):
        nu = (t*t*(3-2*t)) * H * slope/n
    if not (np.isfinite(nu).all() and np.all(H > 0) and np.all(nu >= 0)):
        raise ValueError("invalid proper-time rate")
    rows = [[float(bg.surface_h), 0.]] + np.column_stack((h, nu)).tolist()
    return rows, dict(schema="ns_cowling.sfho_beta_rates.v1", inputs_sha256=dict(_PINS),
                      density_fm3=bg.central_density_fm3, gate_fm3=list(_GATE),
                      frame="proper_time", units="s^-1", rate_sha256=digest(rows),
                      peak_s_inv=float(nu.max()), knots=len(rows), **source)


def sfho_beta_rates(bg, samples, *, points=513):
    """Map [n, Y_beta, dGamma_net/dAffinity] rows to ([h,nu] rows, metadata).

    Slopes are local fm^-3 s^-1 MeV^-1 at kinetic balance on the cold
    electron-only beta line. Cover [0.16, n_c] without extrapolation.
    The INTERNAL09 core gate is applied here, once, after interpolation.
    """
    a = np.asarray(samples)
    if (a.ndim != 2 or a.shape[1] != 3 or not 2 <= len(a) <= 4097
            or a.dtype.kind not in "iuf" or not np.isfinite(a).all()
            or (not isinstance(samples, np.ndarray) and any(
                isinstance(v, (bool, np.bool_)) for row in samples for v in row))):
        raise ValueError("expected 2..4097 finite real [n,Y_beta,slope] rows")
    ns, y, slope = a.astype(float).T
    n, h = _grid(bg, points, ns)
    if not (np.all(np.diff(ns) > 0) and np.all(slope >= 0)
            and np.log(ns[0]) >= bg.eos.base.x0 and ns[0] <= n[0]
            and n[-1] <= ns[-1] <= 1.):
        raise ValueError("increasing calibrated density coverage and nonnegative slopes required")
    if not np.allclose(y, bg.eos.base.Y(np.log(ns)), rtol=0., atol=1e-9):
        raise ValueError("composition differs from the cold SFHo beta line")
    return _profile(bg, n, h, np.interp(n, ns, slope), source="supplied_net_slope",
                    samples_sha256=digest(a.astype(float).tolist()), points=points)


def _mass_curve(eos, source_dir):
    """Invert the leading degenerate baryon entropy at fixed, cold Y_beta."""
    source = (Path(source_dir) if source_dir is not None else
              Path(__file__).resolve().parents[2]/"package_inputs"/"sfho")
    raw = (source/"sfho_slices.npy").read_bytes()
    if hashlib.sha256(raw).hexdigest() != _PINS["sfho_slices.npy"]:
        raise ValueError("SFHo entropy SHA-256 mismatch")
    a = np.load(io.BytesIO(raw), allow_pickle=False)
    cold = a[(a[:, 0] == .1) & (a[:, 1] >= .1584) & (a[:, 1] <= 1.)]
    nodes = np.unique(cold[:, 1])
    mn = []
    for n in nodes:
        y = float(eos.base.Y(np.log(n)))
        block = cold[cold[:, 1] == n]
        s = PchipInterpolator(block[:, 2], block[:, 4], extrapolate=False)(y)
        pf = HC*np.cbrt(3*np.pi**2*n*np.array([1-y, y]))

        def residual(m):
            ef = np.hypot(pf, [m, m-(MN-_MP)])
            return np.dot(pf, ef)*.1/(3*n*HC**3) - s

        mn.append(brentq(residual, MN-_MP, MN))
    return PchipInterpolator(np.log(nodes), mn, extrapolate=False)


def sfho_modified_urca(bg, *, kbt_infinity_mev, points=513, source_dir=None):
    """Return ([h,nu] rows, metadata) for neutron-spectator modified Urca.

    Temperature enters only the local Fermi-surface rate. The background
    stays cold. The INTERNAL09 core gate is part of this diagnostic model.
    """
    temp = kbt_infinity_mev
    if type(temp) not in (int, float) or not math.isfinite(temp) or temp < 0:
        raise ValueError("nonnegative finite redshifted k_B T in MeV required")
    n, h = _grid(bg, points)
    y = bg.eos.base.Y(np.log(n))
    mn = _mass_curve(bg.eos, source_dir)(np.log(n))
    masses = np.column_stack((mn, mn-(MN-_MP)))
    pf = HC*np.cbrt(3*np.pi**2*n[:, None]*np.column_stack((1-y, y)))
    phi = .5*math.log1p(-2*bg.mass_geom_km/bg.radius_km) + bg.surface_h - h
    local = temp*np.exp(-phi)
    fraction = local/np.min(np.hypot(pf, masses)-masses, axis=1)
    if not (np.all(fraction <= .1) and np.all(pf[:, 0] > 2*pf[:, 1])):
        raise ValueError("outside degenerate, direct-Urca-forbidden diagnostic domain")
    # The RKTE prefactor includes T^7. Evaluate it at 1 MeV and use
    # d/dAffinity = (k_B T)^-1 d/deta, including the exact cold limit.
    pref = np.array([mu_spectrum(d, 1., u, u, m, ME, 0., 1., 1, proton=False)[2]
                     for d, u, m in zip(n, y, masses, strict=True)])
    slope = pref*MREF*local**6
    if not np.all(slope > 0) and temp != 0:
        raise ValueError("modified Urca slope underflow")
    return _profile(bg, n, h, slope, source="RKTE_neutron_spectator_MU_FSA",
                    points=points, kbt_infinity_mev=temp, peak_kbt_local_mev=float(local.max()),
                    max_kbt_over_kinetic_fermi=float(fraction.max()),
                    min_direct_deficit_mev=float((pf[:, 0]-2*pf[:, 1]).min()),
                    effective_mass="leading_baryon_entropy_0.1_MeV_common_scalar_shift",
                    background="cold_npe", pairing=False, neutrino_blocking=False)
