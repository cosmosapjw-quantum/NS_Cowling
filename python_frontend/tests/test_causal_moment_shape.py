"""Controls for the post-fit sound-speed diagnostics."""
from decimal import Decimal, localcontext
import math
from pathlib import Path

import pytest


def decimal_bound(n1, n2, mu1, mu2, dp):
    # Reference solution for the actual binary64 inputs. Raising endpoint
    # ratios to powers also checks the log1p/expm1 form used in the script.
    with localcontext() as ctx:
        ctx.prec = 64
        a, b, x, y, work = map(Decimal.from_float, (n1, n2, mu1, mu2, dp))
        lo, hi = (y/x).ln()/(b/a).ln(), Decimal(1)
        for _ in range(80):
            s = (lo+hi)/2
            r = 1+1/s
            if a*x*((y/x)**r-1)/r <= work <= b*y*(1-(x/y)**r)/r:
                hi = s
            else:
                lo = s
        return float(lo)


def test_constant_speed_work_bound(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[2]/"scripts"))
    from analyze_causal_moment_shape import necessary_peak
    for s in (.001, .01, .03, .1, 1/3, .8, .9999):
        for y in (.01, .1, .5, 1.):
            n, mu = .07, 950.
            inputs = n, n*math.exp(y), mu, mu*math.exp(s*y), mu*n*math.expm1((1+s)*y)/(1+1/s)
            calculated = necessary_peak(*inputs)
            assert abs(calculated-decimal_bound(*inputs)) < 2e-12
            # A narrow interval amplifies endpoint rounding by inverse powers
            # of its span. The analytical speed uses the unrounded inputs.
            assert abs(decimal_bound(*inputs)-s) < 1e-10


def test_conformal_extrema_and_interior_stationary_point(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[2]/"scripts"))
    from analyze_causal_moment_shape import extrema
    x, y = 900., 1010.
    bounds = extrema(6e-11*x**3, 6e-11*y**3, x, y, dict(u=[0., 1/3, 2/3, 1.], g=[1.]*4))
    assert bounds == pytest.approx((1/3, 1/3), abs=2e-14)
    # q=1+u/2+u^2/2, mu^2=10+2u. d(mu^2 q'/q)/du changes sign inside.
    a, b = math.sqrt(10.), math.sqrt(12.)
    low, high = extrema(a, 2*b, a, b, dict(u=[0., 1.], g=[.5, 1.5]))
    assert low < min(1/6, 1/10)
    assert high == pytest.approx(1/6)
