"""Exact local bulk checks on a rotating chart of an isothermal GR solution."""
import argparse
import json
from functools import lru_cache
from pathlib import Path

import sympy as sp


def main():
    t, r, z, phi = sp.symbols("t r z phi", real=True, positive=True)
    coords = (t, r, z, phi)
    idx = range(4)
    rot = sp.Rational(1, 5)
    m = 2
    omega = sp.Rational(7, 5)
    # Fourier amplitudes with exp(i m phi - i omega t) removed.
    def diff(value, i, wave=False):
        if i in (0, 3):
            return (sp.I * (-omega if i == 0 else m) * value) if wave else sp.S.Zero
        return sp.diff(value, coords[i])

    reduce = sp.cancel
    A = r**2 * (1 - z**2)
    g = sp.diag(-r, sp.Rational(7, 4), r**2 / (1-z**2), A)
    g[0, 0] += A * rot**2
    g[0, 3] = g[3, 0] = A * rot
    inv = g.inv().applyfunc(reduce)
    u = sp.Matrix([1, 0, 0, -rot]) / sp.sqrt(r)
    u_cov = (g*u).applyfunc(reduce)
    eps = 3 / (7*r**2)
    pr = eps/3
    T = (eps+pr)*u_cov*u_cov.T+pr*g
    # Spatial gauge vector preserves the representative xi^t=0.
    v = sp.Matrix([0, r*(1-z**2), z/r, 1/r])
    def lie_cov2(tensor):
        return sp.Matrix(4,4,lambda a,b: reduce(sum(
            v[j]*diff(tensor[a,b],j)
            + tensor[j,b]*diff(v[j],a,True) + tensor[a,j]*diff(v[j],b,True)
            for j in idx)))
    h = lie_cov2(g)
    xi = -v
    dT_ref = lie_cov2(T)
    @lru_cache(None)
    def gamma(a,b,c):
        return reduce(sum(inv[a,d]*(diff(g[c,d],b)+diff(g[b,d],c)-diff(g[b,c],d))
                          for d in idx)/2)
    @lru_cache(None)
    def ricci(a,b):
        return reduce(sum(diff(gamma(d,a,b),d)-diff(gamma(d,d,a),b)
                    +sum(gamma(d,d,e)*gamma(e,a,b) - gamma(d,b,e)*gamma(e,d,a)
                         for e in idx) for d in idx))
    R = sp.Matrix(4,4,ricci)
    scal = reduce(sp.trace(inv*R))
    G = (R-g*scal/2).applyfunc(reduce)
    assert (G-T).applyfunc(reduce) == sp.zeros(4)
    assert reduce((u.T*g*u)[0]) == -1

    # Explicit metric derivative of Christoffel symbols, coordinates held fixed.
    dinv = -(inv*h*inv).applyfunc(reduce)
    @lru_cache(None)
    def C(a,b,c):
        return reduce(sum(inv[a,d]*(diff(h[c,d],b,True)+diff(h[b,d],c,True)-diff(h[b,c],d,True))
            + dinv[a,d]*(diff(g[c,d],b)+diff(g[b,d],c)-diff(g[b,c],d)) for d in idx)/2)
    @lru_cache(None)
    def dRicci(a,b):
        return reduce(sum(diff(C(d,a,b),d,True)-diff(C(d,d,a),b,True)
                +sum(C(d,d,e)*gamma(e,a,b)+gamma(d,d,e)*C(e,a,b)
                 - C(d,b,e)*gamma(e,d,a)-gamma(d,b,e)*C(e,d,a) for e in idx)
                for d in idx))
    dR = sp.Matrix(4,4,dRicci)
    dscal = reduce(sp.trace(dinv*R+inv*dR))
    dG = (dR-h*scal/2-g*dscal/2).applyfunc(reduce)

    # Independent Lagrangian matter construction, not a derivative of Einstein.
    H = (h-lie_cov2(g)).applyfunc(reduce)  # xi=-v
    U = (u.T*H*u)[0]
    P = inv+u*u.T
    dn = -reduce(sp.trace(P*H))/2
    de = reduce((eps+pr)*dn-sum(xi[a]*diff(eps,a) for a in idx))
    dp = reduce((eps+pr)*dn/3-sum(xi[a]*diff(pr,a) for a in idx))
    du = sp.Matrix([reduce(u[a]*U/2-sum(xi[j]*diff(u[a],j)-u[j]*diff(xi[a],j,True)
                                         for j in idx)) for a in idx])
    d_l = (h*u+g*du).applyfunc(reduce)
    dT = ((de+dp)*u_cov*u_cov.T+(eps+pr)*(d_l*u_cov.T+u_cov*d_l.T)
          +dp*g+pr*h).applyfunc(reduce)
    assert (dG-dT).applyfunc(reduce) == sp.zeros(4)
    assert (dT-dT_ref).applyfunc(reduce) == sp.zeros(4)
    assert reduce(2*(u_cov.T*du)[0]+(u.T*h*u)[0]) == 0
    nonzero = sum(dT[a,b] != 0 for a in idx for b in range(a,4))
    assert nonzero >= 5
    # Euler residual, using the mixed stress and varying both connection terms.
    mixed, dmix = (inv*T).applyfunc(reduce), (dinv*T+inv*dT).applyfunc(reduce)
    div, coordinate_only = [], []
    for b in idx:
        base = reduce(sum(diff(dmix[a,b],a,True)
            +sum(gamma(a,a,j)*dmix[j,b]-gamma(j,a,b)*dmix[a,j] for j in idx) for a in idx))
        corr = reduce(sum(C(a,a,j)*mixed[j,b]-C(j,a,b)*mixed[a,j] for a in idx for j in idx))
        div.append(reduce(base+corr))
        coordinate_only.append(base)
    assert all(q == 0 for q in div)
    assert any(q != 0 for q in coordinate_only)
    # A general gauge displacement obeys Einstein before imposing Lorenz gauge.
    hbar = h - g*sp.trace(inv*h)/2
    def Z(b):
        return reduce(sum(inv[a,c]*(diff(hbar[a,b],c,True)
             -sum(gamma(j,c,a)*hbar[j,b]+gamma(j,c,b)*hbar[a,j] for j in idx))
             for a in idx for c in idx))
    z_nonzero = sum(Z(b) != 0 for b in idx)
    assert z_nonzero > 0
    return {
        "sympy": sp.__version__,
        "fixture": "isothermal p=epsilon/3; spherical star patch in rotating coordinates",
        "units": "8 pi G/c^4 = 1; coordinate length scaled by fixed L",
        "harmonic": {"m": m, "omega_scaled": str(omega), "rotation_scaled": str(rot)},
        "independent_symmetric_components": 10,
        "nonzero_source_components_control": nonzero,
        "lorenz_components_nonzero_for_generic_gauge": z_nonzero,
        "conservation_components": 4,
        "conservation_failures_if_connection_variation_omitted": sum(q != 0 for q in coordinate_only),
        "background_Einstein_residual": 0, "linearized_Einstein_residual": 0,
        "matter_Lie_identity_residual": 0, "linearized_conservation_residual": 0,
        "domain": "r>0, |z|<1, local smooth patch"
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = json.dumps(main(), indent=2) + "\n"
    if args.output:
        args.output.write_text(result)
    print(result, end="")
