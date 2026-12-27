"""Nucleon-spectator modified Urca on the normal SFHo npe-muon core.

Input states are local beta equilibria. Rates use the neutron spectator
only, in the repository's degenerate, neutrino-transparent approximation.
See docs/production/MUON_RATES.md for units, limits and the sign convention.
"""
from __future__ import annotations

import hashlib
import io
import numbers
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

from compose_eos.artifact import digest
from compose_eos.rkte_lagrangian_star import HC, ME, MN
from compose_eos.rkte_multilepton import MMU
from compose_eos.rkte_nc_transport import mu_spectrum
from compose_eos.rkte_urca_shell import MREF
from .beta_rates import _MP
from .frozen_eos import _PINS


def _effective_masses(n, yp):
    """Leading degenerate entropy inversion at the *total* proton fraction."""
    name = "sfho_slices.npy"
    path = Path(__file__).resolve().parents[2]/"package_inputs"/"sfho"/name
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != _PINS[name]:
        raise ValueError("SFHo entropy source mismatch")
    table = np.load(io.BytesIO(raw),allow_pickle=False)
    cold = table[(table[:,0]==.1) & (table[:,1]>=.1584) & (table[:,1]<=1.)
                 & (table[:,2]>=.02) & (table[:,2]<=.13)]
    cold = cold[np.lexsort((cold[:,2],cold[:,1]))]
    ns, ys = np.unique(cold[:,1]), np.unique(cold[:,2])
    grid = cold[:,4].reshape(len(ns),len(ys))
    entropy = PchipInterpolator(np.log(ns),grid,axis=0,extrapolate=False)(np.log(n))
    dm = MN-_MP
    out = []
    for d,y,row in zip(n,yp,entropy,strict=True):
        s = float(PchipInterpolator(ys,row,extrapolate=False)(y))
        pf = HC*np.cbrt(3*np.pi**2*d*np.array([1-y,y]))

        def residual(m):
            ef = np.hypot(pf,[m,m-dm])
            return .1*np.dot(pf,ef)/(3*d*HC**3)-s

        mn = brentq(residual,dm,MN)
        out.append((mn,mn-dm))
    return np.asarray(out)


def _slope(n, t, yp, yl, masses, ml):
    # mu_spectrum returns its prefactor at k_B T = 1 MeV. The net
    # imbalance derivative supplies one inverse thermal energy.
    pref = mu_spectrum(n,1.,yp,yl,masses,ml,0.,1.,1,proton=False)[2]
    return pref*MREF*t**6/n


def npemu_mobility(rows):
    """Return local L in (MeV s)^-1 and a diagnostic record.

    rows contain n in fm^-3, T = local k_B T in MeV, Ye and Ymu. The
    caller supplies beta equilibrium. This routine checks the Fermi
    surfaces and the domain of the rate approximation. The kinetic law
    is dY/dtau = -L @ (mu_p + mu_l - mu_n), ordered as electron, muon.
    """
    return _mobility(rows, .22)


def _mobility(rows, lower):
    """Apply the same local checks on a caller's calibrated homogeneous domain."""
    if lower not in (.16,.22):
        raise ValueError("unknown core domain")
    try:
        raw = [[row[k] for k in ("n","T","Ye","Ymu")] for row in rows]
    except (TypeError, KeyError) as exc:
        raise ValueError("expected n,T,Ye,Ymu in each row") from exc
    if not raw or any(isinstance(x,bool) or not isinstance(x,numbers.Real)
                      for row in raw for x in row):
        raise ValueError("expected nonempty, real local states")
    states = np.asarray(raw,dtype=float)
    n,t,ye,ym = states.T
    if not (np.isfinite(states).all() and np.all((lower <= n)&(n <= .55))
            and np.all((0 <= t)&(t <= 4.95)) and np.all((ye > 0)&(ym > 0))
            and np.all((ye <= .13)&(ym <= .13))):
        raise ValueError("outside SFHo local rate domain")
    yp = ye+ym
    if not np.all((.02 <= yp)&(yp <= .13)):
        raise ValueError("proton fraction outside entropy table")
    masses = _effective_masses(n,yp)
    pf = HC*np.cbrt(3*np.pi**2*n[:,None]*np.column_stack((1-yp,yp,ye,ym)))
    deficit = pf[:,0,None]-pf[:,1,None]-pf[:,2:]
    if not np.all(deficit>0):
        raise ValueError("a direct Urca channel opens")
    m = np.column_stack((masses,np.full_like(n,ME),np.full_like(n,MMU)))
    # p^2/(E+m) avoids cancellation at small lepton fraction.
    kinetic = pf**2/(np.hypot(pf,m)+m)
    if not np.all(t[:,None] <= .1*kinetic):
        raise ValueError("insufficient degeneracy for modified Urca")
    L = np.zeros((len(n),2,2))
    for j,(yl,ml) in enumerate(((ye,ME),(ym,MMU))):
        L[:,j,j] = [_slope(*args,ml) for args in zip(n,t,yp,yl,masses,strict=True)]
    if not np.isfinite(L).all() or not np.all(L[t>0].diagonal(axis1=1,axis2=2)>0):
        raise ValueError("invalid or underflowed mobility")
    return L, dict(schema="ns_cowling.npemu_mobility.v1",basis=["Ye","Ymu"],
                   source="RKTE_neutron_spectator_MU_FSA",frame="proper_time",
                   units="MeV^-1 s^-1",entropy_sha256=_PINS["sfho_slices.npy"],
                   states_sha256=digest(states.tolist()),mobility_sha256=digest(L.tolist()),
                   mass_model="SFHo_entropy_0.1_MeV_common_scalar_shift_at_Yp",
                   lepton_mass_mev=[ME,MMU],pairing=False,neutrino_blocking=False,
                   max_kbt_over_kinetic=float(np.max(t[:,None]/kinetic)),
                   min_direct_deficit_mev=deficit.min(axis=0).tolist(),
                   peak_mobility=L.diagonal(axis1=1,axis2=2).max(axis=0).tolist())
