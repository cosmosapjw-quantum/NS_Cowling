"""Passive local chemical response, separate from the barotropic Cowling solver.

Conventions: e(n,x) is energy per baryon, H=e_xx is SPD and
d=-n*e_nx is the frozen-composition beta-imbalance derivative [energy].
For a fractional density perturbation u=delta(n)/n,
    delta(P)=Kf*u-n*d.T*delta(x),
    d(delta(x))/d(tau)=M_c*(d*u-H*delta(x)).
M_c is a symmetric positive-semidefinite mobility [1/(energy*local-time)].
Thus K(s)=Kf-n*d.T*(s/lapse I+M_c H)^(-1)*M_c*d.

All energies and densities must use one consistent system. For H,d in MeV
and n in fm^-3, Kf and all returned moduli are MeV fm^-3. s is in inverse
physical time at infinity; lapse=d(tau)/d(t_infinity)>0. There is no implicit
c factor. geometric_response supplies an explicit inverse-km conversion.
No finite-rate stellar eigenproblem is solved by this local response module.
"""
from __future__ import annotations

import numpy as np

DEFAULT_RANK_RTOL = 64 * np.finfo(float).eps


def _matrix(value, name, size=None):
    a = np.asarray(value, dtype=float)
    if a.ndim == 0:
        a = a.reshape(1, 1)
    if a.ndim != 2 or a.shape[0] != a.shape[1] or (size is not None and a.shape != (size, size)):
        raise ValueError(f"{name} must be a square matrix of the active dimension")
    return a


def _symmetric(a, name):
    if not np.all(np.isfinite(a)):
        raise ValueError(f"{name} must be finite on the active tangent space")
    scale = max(float(np.max(np.abs(a))), np.finfo(float).tiny)
    if np.max(np.abs(a - a.T)) > 128 * np.finfo(float).eps * scale:
        raise ValueError(f"{name} must be symmetric")
    return (a + a.T) / 2


def _active_inputs(H, d, mobility, active):
    H = _matrix(H, "H")
    dimension = len(H)
    d = np.asarray(d, dtype=float).reshape(-1)
    mobility = _matrix(mobility, "mobility", dimension)
    if len(d) != dimension:
        raise ValueError("d must match H")
    mask = np.ones(dimension, dtype=bool) if active is None else np.asarray(active)
    if mask.dtype.kind != "b" or mask.shape != (dimension,) or not np.any(mask):
        raise ValueError("active must be a nonempty Boolean tangent-space mask")
    indices = np.flatnonzero(mask)
    # An inactive muon coordinate may have an infinite formal susceptibility.
    # It is removed explicitly, before checking the constrained physical space.
    H = _symmetric(H[np.ix_(mask, mask)], "H")
    mobility = _symmetric(mobility[np.ix_(mask, mask)], "mobility")
    d = d[mask]
    if not np.all(np.isfinite(d)):
        raise ValueError("d must be finite on the active tangent space")
    h_eigenvalues = np.linalg.eigvalsh(H)
    if h_eigenvalues[0] <= 0:
        raise ValueError("H must be positive definite on the active tangent space")
    return H, d, mobility, mask, indices, h_eigenvalues


def _mobility_range(mobility, rank_rtol):
    if not np.isfinite(rank_rtol) or rank_rtol < 0 or rank_rtol >= 1:
        raise ValueError("rank_rtol must lie in [0,1)")
    values, vectors = np.linalg.eigh(mobility)
    scale = max(float(np.max(np.abs(values))), np.finfo(float).tiny)
    negative_allowance = 128 * np.finfo(float).eps * scale
    if values[0] < -negative_allowance:
        raise ValueError("mobility must be positive semidefinite")
    threshold = rank_rtol * scale
    keep = values > threshold
    Q = vectors[:, keep]
    eigenvalues = values[keep]
    resolved = (Q * eigenvalues) @ Q.T
    return Q, eigenvalues, resolved, {
        "rank": int(np.sum(keep)),
        "rank_rtol": float(rank_rtol),
        "rank_threshold": float(threshold),
        "input_eigenvalues": values,
        "discarded_positive_eigenvalues": values[(values > 0) & ~keep],
        "mobility_projection_relative_change": float(np.max(np.abs(resolved - mobility)) / scale),
    }


def _constrained_reduction(H, d, Q, n):
    if Q.shape[1] == 0:
        return 0.0
    g = Q.T @ d
    return float(n * (g @ np.linalg.solve(Q.T @ H @ Q, g)))


def passive_response(H, mobility, d, n, s, Kf, *, lapse=1.0,
                     du_mobility=None, active=None,
                     rank_rtol=DEFAULT_RANK_RTOL):
    """Return modulus, resolved relaxation spectrum and original-coordinate check.

    ``s`` can be a scalar or complex array. Singular relaxation poles raise an
    error; the imaginary axis and Re(s)>=0 are regular. ``K_equilibrium`` is
    full thermodynamic equilibration on the active tangent space. ``K_zero``
    equilibrates only range(mobility). They differ for blocked channels.
    ``K_DU`` equilibrates only range(du_mobility), when supplied, and does not
    add or replace reaction channels in the main response.

    Numerical rank is explicit: positive mobility eigenvalues <= rank_rtol
    times the matrix spectral scale are omitted and returned in diagnostics.
    A physically relevant rate below that resolution requires a better-scaled
    channel representation or a deliberate smaller rank_rtol, not an inferred
    claim that the physical channel is absent.
    """
    if not np.isfinite(n) or n <= 0 or not np.isfinite(Kf):
        raise ValueError("n must be positive and Kf finite")
    if not np.isfinite(lapse) or lapse <= 0:
        raise ValueError("lapse must be positive and finite")
    H, d, M, mask, indices, h_eigenvalues = _active_inputs(H, d, mobility, active)
    frequencies = np.asarray(s, dtype=complex)
    if not np.all(np.isfinite(frequencies)):
        raise ValueError("s must be finite")
    z = frequencies / lapse
    Q, m_rates, resolved_M, diagnostics = _mobility_range(M, rank_rtol)
    reduction_zero = _constrained_reduction(H, d, Q, n)
    reduction_equilibrium = float(n * (d @ np.linalg.solve(H, d)))
    if len(m_rates):
        L = Q * np.sqrt(m_rates)
        # This reduced symmetric problem excludes true null channels before
        # diagonalization, avoiding a spurious near-zero relaxation pole.
        B = L.T @ H @ L
        gamma, U = np.linalg.eigh((B + B.T) / 2)
        if np.any(gamma <= 0):
            raise ArithmeticError("positive rate subspace is numerically unresolved")
        projections = U.T @ (L.T @ d)
        residues = n * projections**2 / gamma
        denominator = z[..., None] + gamma
        pole_resolution = 64 * np.finfo(float).eps * np.maximum(np.abs(z[..., None]), gamma)
        if np.any(np.abs(denominator) <= pole_resolution):
            raise ValueError("s is at a relaxation pole within floating-point resolution")
        reduction = np.sum(residues * gamma / denominator, axis=-1)
        viscosity_local = np.sum(residues / denominator, axis=-1)
    else:
        gamma, residues = np.empty(0), np.empty(0)
        reduction = np.zeros(z.shape, dtype=complex)
        viscosity_local = np.zeros(z.shape, dtype=complex)
    original = np.empty(z.size, dtype=complex)
    for i, zi in enumerate(z.reshape(-1)):
        if zi == 0:
            original[i] = reduction_zero
        else:
            try:
                original[i] = n * (d @ np.linalg.solve(zi * np.eye(len(H)) + resolved_M @ H, resolved_M @ d))
            except np.linalg.LinAlgError as exc:
                raise ValueError("original-coordinate response is unresolved near a relaxation pole") from exc
    original = original.reshape(z.shape)
    K_DU = None
    du_diagnostics = None
    if du_mobility is not None:
        full_du = _matrix(du_mobility, "du_mobility", len(mask))
        du = _symmetric(full_du[np.ix_(mask, mask)], "du_mobility")
        Qdu, _, _, du_diagnostics = _mobility_range(du, rank_rtol)
        K_DU = float(Kf - _constrained_reduction(H, d, Qdu, n))
    return {
        "K": Kf - reduction,
        "K_original": Kf - original,
        "relaxation_spectral": reduction,
        "relaxation_original": original,
        "K_frozen": float(Kf),
        "K_equilibrium": float(Kf - reduction_equilibrium),
        "K_zero": float(Kf - reduction_zero),
        "K_DU": K_DU,
        "rates_local": gamma,
        "rates_at_infinity": lapse * gamma,
        "residues": residues,
        "viscosity_kernel_local": viscosity_local,
        "s_local": z,
        "lapse": float(lapse),
        "active_indices": indices,
        "hessian_eigenvalues": h_eigenvalues,
        "mobility_diagnostics": diagnostics,
        "du_diagnostics": du_diagnostics,
        "spectral_sum_rule_absolute_error": float(abs(np.sum(residues) - reduction_zero)),
        "original_spectral_max_absolute_error": float(np.max(np.abs(original - reduction), initial=0.0)),
        "convention": "d=-n e_nx; deltaP=Kf delta(n)/n-n d^T delta(x)",
        "scope": "local passive chemical response; no nonradial chemical eigenmodes",
    }


def geometric_response(H, mobility, d, n, s_inverse_km, Kf, *,
                       c_km_s=299792.458, **kwargs):
    """Explicit s[km^-1] -> s[s^-1] conversion; mobility uses local seconds."""
    if not np.isfinite(c_km_s) or c_km_s <= 0:
        raise ValueError("c_km_s must be positive and finite")
    return passive_response(H, mobility, d, n,
                            c_km_s * np.asarray(s_inverse_km), Kf, **kwargs)
