"""Cold npe equilibrium and frozen response from the pinned RKTE SFHo slices.

The model reconstructs e(n) from beta pressure at k_B T=0.1 MeV and uses
a quadratic composition extension at s=0. The crust taper and analytic
low-density continuation belong to rkte_lagrangian_star.EOS.
"""
from __future__ import annotations

import hashlib
import io
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from compose_eos.artifact import build_key, digest, sha256
from compose_eos.rkte_lagrangian_star import EOS
from compose_eos.stellar_cowling_native import _native_library
from compose_eos.stellar_cowling_tov_native import solve_background_native


_PINS = {
    "beta_slices.json": "61fbf5c3593262b8983f7334af387f3d52801ea3f767c80ad434cdbaaa6be283",
    "sfho_slices.npy": "6071336ea164e63a2689a414aa5e8911e6fead20cfc6d4cf45212959d1cfb63f",
}


def _positive(x, name):
    if type(x) not in (float, int) or not math.isfinite(x) or x <= 0:
        raise ValueError(f"positive finite {name} required")
    return float(x)


class _ColdNPE:
    def __init__(self, eos):
        self.base = eos
        x = eos.q.x
        mu = eos.eanchor - eos.Ianchor + eos.I(x) + eos.q(x)
        self.hnodes = np.log(mu/eos.evac)
        if not np.all(np.diff(self.hnodes) > 0):
            raise ValueError("nonmonotone SFHo enthalpy")
        # The analytic gamma=4/3 tail meets the tabulated P continuously.
        # Its derivative can change at n_min.
        self.break_h = [float(self.hnodes[0])]

    def _mu(self, x):
        b = self.base
        return b.eanchor - b.Ianchor + b._I(x) + b._q(x)

    def enthalpy_at_density(self, n):
        n = _positive(n, "density")
        b = self.base
        if n > b.nmax:
            raise ValueError("density outside pinned SFHo source")
        if n < b.nmin:
            q = b.qmin * (n/b.nmin)**(b.gamma-1)
            return math.log1p(b.gamma*q/((b.gamma-1)*b.evac))
        return math.log(self._mu(math.log(n))/b.evac)

    def state_at_enthalpy(self, h):
        h = _positive(h, "enthalpy")
        b = self.base
        if h < self.hnodes[0]:
            q = b.evac * math.expm1(h) * ((b.gamma-1)/b.gamma)
            n = b.nmin * (q/b.qmin)**(1/(b.gamma-1))
            e = b.evac + q/(b.gamma-1)
            chi = b.gamma*q/(e+q)
        else:
            if h > self.hnodes[-1]:
                raise ValueError("enthalpy outside pinned SFHo source")
            target = b.evac * math.exp(h)
            i = min(len(self.hnodes)-2, int(np.searchsorted(self.hnodes,h,side="right"))-1)
            lo,hi = b.q.x[i:i+2]
            if target <= self._mu(lo):
                x = lo
            elif target >= self._mu(hi):
                x = hi
            else:
                x = brentq(lambda z: self._mu(z)-target,lo,hi,xtol=1e-13)
            n, q = math.exp(x), b._q(x)
            e = b.eanchor - b.Ianchor + b._I(x)
            chi = (q+b._qd(x))/(e+q)
        if not 0 < chi <= 1:
            raise ValueError("unstable or acausal equilibrium SFHo state")
        return dict(n=float(n),p=float(n*q),epsilon=float(n*e),cs2_over_c2=float(chi))

    def sound_speed2_grid(self, enthalpy):
        """Invert mu=mu_vac exp(h) in each original SFHo pressure interval.

        Re-interpolating tabulated equilibrium derivatives on the TOV grid
        smears rapid subnuclear structure. Safeguard Newton with the original
        knot bounds and verify the residual even after convergence.
        """
        b = self.base
        h = np.asarray(enthalpy,dtype=float)
        if not np.all((h>0)&(h<=self.hnodes[-1])):
            raise ValueError("enthalpy outside SFHo sound-speed grid")
        chi = np.array(-(b.gamma-1)*np.expm1(-h),copy=True)
        active = h>=self.hnodes[0]
        target = b.evac*np.exp(h[active])
        i = np.clip(np.searchsorted(self.hnodes,h[active],side="right")-1,0,len(self.hnodes)-2)
        lo,hi = b.q.x[i],b.q.x[i+1]
        x = np.interp(h[active],self.hnodes,b.q.x)
        for _ in range(20):
            q = b.q(x)
            diff = b.eanchor-b.Ianchor+b.I(x)+q-target
            done = np.abs(diff)<=1e-15*target
            if np.all(done):
                break
            lo = np.where(diff<0,x,lo)
            hi = np.where(diff>0,x,hi)
            trial = x-diff/(q+b.qd(x))
            x = np.where(done,x,np.where((lo<trial)&(trial<hi),trial,.5*(lo+hi)))
        if np.any(abs(b.eanchor-b.Ianchor+b.I(x)+b.q(x)-target)>2e-14*target):
            raise ArithmeticError("unconverged SFHo enthalpy inversion")
        chi[active] = (b.q(x)+b.qd(x))/target
        if not np.all((chi>0)&(chi<=1)):
            raise ValueError("nonphysical direct SFHo derivative")
        return chi

    def response(self, n):
        """Return dimensionless equilibrium and fixed-Y sound speeds squared."""
        b = self.base
        ns = np.asarray(n)
        if (ns.dtype.kind not in "iuf" or not np.isfinite(ns).all() or
                np.any(ns<=0) or np.any(ns>b.nmax)):
            raise ValueError("invalid SFHo response density")
        e,q,qd,_,yd,_,_,H,_ = b.props(ns)
        ce = (q+qd)/(e+q)
        cf = ce + H*yd**2/(e+q)
        if not np.all((0 < ce) & (ce <= cf) & (cf <= 1)):
            raise ValueError("unstable or acausal SFHo response")
        return ce,cf


def load_sfho_response(source_dir=None):
    """Verify bytes before parsing. Both files must belong to the same lock."""
    source = (Path(source_dir) if source_dir is not None else
              Path(__file__).resolve().parents[2]/"package_inputs"/"sfho")
    data = {}
    for name, pin in _PINS.items():
        raw = (source/name).read_bytes()
        if hashlib.sha256(raw).hexdigest() != pin:
            raise ValueError(f"SFHo SHA-256 mismatch for {name}")
        data[name] = raw
    return _ColdNPE(EOS(json.loads(data["beta_slices.json"]),
                        np.load(io.BytesIO(data["sfho_slices.npy"]), allow_pickle=False)))


def prepare_sfho(density_fm3, *, surface_h=3e-8, response_points=513,
                 native_samples=4097, source_dir=None):
    """Return (native background, [(h, D)], provenance) for survey_stratified."""
    nc = _positive(density_fm3,"central density")
    surface_h = _positive(surface_h,"surface_h")
    if type(response_points) is not int or not 33 <= response_points <= 4097:
        raise ValueError("response_points must be an integer in 33..4097")
    if type(native_samples) is not int or not 1025 <= native_samples <= 32769:
        raise ValueError("native_samples must be an integer in 1025..32769")
    eos = load_sfho_response(source_dir)
    b = eos.base
    if math.log(nc) < b.x0 or nc > b.nmax:
        raise ValueError("central density must include the calibrated SFHo core")
    if surface_h >= eos.enthalpy_at_density(.08):
        raise ValueError("surface must lie below the composition taper")
    # Scan the entire material interval used by the star, since part of the
    # original table above neutron-star densities can be acausal.
    eos.response(np.geomspace(b.nmin,nc,8193))
    source_n = b.rawcold[:,1]
    ns = np.unique(np.r_[np.geomspace(.08,nc,response_points),
                         source_n[(source_n > .08) & (source_n < nc)]])
    ce,cf = eos.response(ns)
    h = [eos.enthalpy_at_density(float(n)) for n in ns]
    d = (cf-ce)/(ce*cf)
    gap = [[surface_h,0.]] + [[hi,float(di)] for hi,di in zip(h,d)]
    tov = dict(r0_km=.001,surface_h=surface_h,rtol=1e-10,atol=1e-12,max_step_h=.001,
               method="adams",native_samples=native_samples,source_backend="python_reference")
    bg = solve_background_native(eos,nc,**tov)
    lib = Path(_native_library()._name)
    metadata = dict(kind="SFHo_RKTE_cold_npe_v1", inputs_sha256=dict(_PINS),
                    model="pressure_integrated_0.1_MeV_quadratic_npe", entropy_kB=0.,
                    muons=False, taper_fm3=[.08,float(math.exp(b.x0))],
                    density_fm3=nc, surface_h=surface_h, response_points=response_points,
                    knots=len(gap), response_sha256=digest(gap), inverse_gap_max=float(d.max()),
                    tov=tov, equilibrium_derivative="direct_pressure_pchip", native=build_key(lib), native_sha256=sha256(lib),
                    solar_mass_unit="IAU nominal GM", mass_geom_km=float(bg.mass_geom_km),
                    mass_msun=float(bg.mass_msun), radius_km=float(bg.radius_km))
    return bg,gap,metadata
