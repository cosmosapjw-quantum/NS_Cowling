"""Positive interpolation of the local inverse-compressibility spectrum."""
import numpy as np

from .matrix_response import _real


def interpolate_measure(h, table):
    """Return weights, proper rates with trailing axis (left pair, right pair).

    Each row is (enthalpy, D1, D2, b1, b2). Interpolate the two positive
    atomic measures, keeping atoms separate. No pairing across knots or
    sorting within a row is needed. See docs/production/CAUSAL_RESPONSE.md.
    """
    x = _real(h, "query enthalpy")
    a = _real(table, "two-pole table")
    if (a.ndim != 2 or a.shape[1] != 5 or len(a) < 2 or
            np.any(a[1:, 0] <= a[:-1, 0]) or np.any(a[:, 1:] < 0)):
        raise ValueError("expected increasing enthalpy and nonnegative weights and rates")
    knots = a[:, 0]
    # Permit roundoff in constructing the two integration endpoints.
    tol = 32 * np.finfo(float).eps * max(abs(knots[0]), abs(knots[-1]))
    if np.any(x < knots[0] - tol) or np.any(x > knots[-1] + tol):
        raise ValueError("query outside the material table")
    x = np.clip(x, knots[0], knots[-1])
    j = np.clip(np.searchsorted(knots, x, side="right"), 1, len(a)-1)
    left, right = a[j-1], a[j]
    with np.errstate(invalid="raise", divide="raise", over="raise"):
        t = ((x-left[..., 0]) / (right[..., 0]-left[..., 0]))[..., None]
        weights = np.concatenate(((1-t)*left[..., 1:3], t*right[..., 1:3]), axis=-1)
    rates = np.concatenate((left[..., 3:], right[..., 3:]), axis=-1)
    return weights, rates
