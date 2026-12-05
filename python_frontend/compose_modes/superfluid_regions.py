"""Sharp thermal contacts of a comoving normal fluid and a neutron superfluid.

Use x=r/R and temperatures redshifted to infinity.  The radial state is
(H1,K,W_b,X,D,D_x), with D the scaled chemical imbalance of Gualtieri
et al. 2014 Eq. (66).  No neutron-current variable exists in normal matter.
"""
from dataclasses import dataclass
from hashlib import sha256
import json
import math

import numpy as np


@dataclass(frozen=True)
class SuperfluidRegionMap:
    background_id: str
    radius_fraction: tuple
    critical_redshifted_K: tuple
    temperature_redshifted_K: tuple
    intervals: tuple
    identity: str

    @classmethod
    def from_profile(cls, background_id, radius_fraction, critical_redshifted_K, temperature_redshifted_K):
        x = np.asarray(radius_fraction, float)
        tc = np.asarray(critical_redshifted_K, float)
        temp = np.asarray(temperature_redshifted_K, float)
        if temp.ndim == 0:
            temp = np.full(x.shape, temp)
        if not isinstance(background_id, str) or not background_id or x.ndim != 1 or x.size < 2:
            raise ValueError("background identity and sampled radial domain required")
        if tc.shape != x.shape or temp.shape != x.shape or not all(np.isfinite(v).all() for v in (x, tc, temp)):
            raise ValueError("temperature/radius shape or nonfinite input")
        if x[0] != 0 or x[-1] != 1 or np.any(np.diff(x) <= 0) or np.any(tc < 0) or np.any(temp < 0):
            raise ValueError("ordered whole-star radius and nonnegative Kelvin temperatures required")
        contrast = tc-temp
        regions = []
        for i, (left, right) in enumerate(zip(x[:-1], x[1:])):
            dl, dr = contrast[i:i+2]
            if max(dl, dr) <= 0:
                continue
            start, stop = left, right
            if dl < 0 or dr < 0:
                crossing = left - (right-left)*dl/(dr-dl)
                if dl < 0:
                    start = crossing
                else:
                    stop = crossing
            # An exact zero between positive segments is a contact, not an
            # active point. Equality plateaux remain normal.
            if regions and start == regions[-1][1] and dl > 0:
                regions[-1] = (regions[-1][0], stop)
            else:
                regions.append((start, stop))
        payload = (background_id, x.tolist(), tc.tolist(), temp.tolist())
        fingerprint = sha256(json.dumps(payload, separators=(",", ":"), allow_nan=False).encode()).hexdigest()
        return cls(background_id, tuple(x), tuple(tc), tuple(temp), tuple(regions), fingerprint)

    def dimension(self, x):
        """Number of first-order bulk equations at x; equality is the normal chart."""
        if not math.isfinite(x) or not 0 <= x <= 1:
            raise ValueError("outside star")
        inside = any(a < x < b for a,b in self.intervals)
        if x in (0, 1):
            i = 0 if x == 0 else -1
            inside = self.critical_redshifted_K[i] > self.temperature_redshifted_K[i]
        return 6 if inside else 4


def thermal_contact_matrix(x, ell, omega_R_over_c, *, phi, lam, mobility_slope,
                           chemical_derivative, pressure_coupling):
    """Five rows on (H1,K,Wb,X,D,D_x)_S plus (H1,K,W,X)_N at h=0.

    mobility_slope is dh/dx on the S side. chemical_derivative is B
    in matching normalization. pressure_coupling times X has units of D.
    Both interior and exterior use increasing radius derivatives.
    """
    vals = (x, phi, lam, mobility_slope, chemical_derivative, pressure_coupling)
    if not all(math.isfinite(v) for v in vals) or not np.isfinite(omega_R_over_c):
        raise ValueError("nonfinite contact coefficient")
    if not 0 < x < 1 or type(ell) is not int or ell < 2 or mobility_slope == 0 or chemical_derivative == 0:
        raise ValueError("simple interior thermal contact and finite chemical response required")
    if omega_R_over_c == 0:
        raise ValueError("stationary perturbations require a separate chart")
    beta = math.exp(2*lam-phi)*complex(omega_R_over_c)**2/(mobility_slope*chemical_derivative)
    rows = np.zeros((5,10), dtype=complex)
    rows[:4,:4] = np.eye(4)
    rows[:4,6:] = -np.eye(4)
    rows[4,3:6] = [-beta*pressure_coupling, ell/x-beta, 1.]
    return rows
