"""Transform the n=1 Cowling sectoral spin derivative to fixed volume compactness."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
from numpy.polynomial import Chebyshev
from numpy.polynomial.legendre import leggauss
from scipy.optimize import minimize_scalar

HERE = Path(__file__).resolve().parent
FULL = HERE.parents[1]
CUBIC = FULL / "G21_cubic"
sys.path.insert(0, str(CUBIC / "finite_spin"))
from inertial_ritz import EquilibriumAdapter
from spherical_limit import RestMassPolytrope, SlowRotationBackground, pencil, solve_background


def load_json(file):
    return json.loads(file.read_text())


def volumes(star, order=48):
    """R^3 for spatial proper volume and for the Euclidean isometric embedding."""
    x, w = leggauss(order)
    mu, w = (x + 1) / 2, w / 2
    surface = np.array([star.surface_root(float(m)) for m in mu])
    r = mu[:, None] * surface
    rho, gamma, alpha, _ = star.potentials(r / (star.re + r), mu)
    proper = 3 * np.sum(np.outer(w, w) * r**2 * surface * np.exp(2*alpha + (gamma-rho)/2))

    # Use smooth even-in-mu representations for the surface derivatives at the pole.
    s = surface / (surface + star.re)
    rho, gamma, alpha, _ = star.potentials(s, mu)
    B = np.exp((gamma-rho)/2)
    radius = Chebyshev.fit(mu**2, np.log(surface), 12, domain=[0., 1.])
    orbit = Chebyshev.fit(mu**2, np.log(surface*B), 12, domain=[0., 1.])
    sine = np.sqrt(1-mu*mu)
    dr_dtheta = -2*mu*sine*surface*radius.deriv()(mu**2)
    varpi = surface * B * sine
    dvarpi_dtheta = surface*B*mu*(1-2*sine**2*orbit.deriv()(mu**2))
    meridian = np.exp(2*alpha) * (surface**2 + dr_dtheta**2)
    dz2 = meridian - dvarpi_dtheta**2
    if np.any(dz2 < 0):
        raise ValueError("convex surface embedding failed")
    embedded = 1.5 * np.dot(w, varpi**2 * np.sqrt(dz2) / sine)
    return dict(proper=float(proper**(1/3)), embedded=float(embedded**(1/3)))


def density_model(h, K):
    star = solve_background(RestMassPolytrope(K), central_h=h, rtol=2e-11, max_step_h=.003)
    u, weights = leggauss(48)
    x = (u+1)/2
    e_lambda = np.exp([star.state_at_radius(float(t*star.radius_km)).Lambda for t in x])
    rv_ratio = (1.5*np.dot(weights, x**2*e_lambda))**(1/3)
    return star, dict(proper=star.compactness/rv_ratio, embedded=star.compactness)


def leading(star, seed, n, L):
    rot = SlowRotationBackground.solve(star, rtol=3e-11, step=.02)
    x = (1-np.cos(np.pi*(np.arange(3*n)+.5)/(3*n)))/2
    modes = pencil(rot, n, L, x)
    k = minimize_scalar(lambda q: modes.fit(q)[0], bounds=(seed-.0012,seed+.0012),
                        method="bounded", options={"xatol":1e-13}).x
    return dict(k=float(k), residual=float(modes.fit(k)[0]))


def stationary(generated, cs, ns):
    indexed = load_json(CUBIC / "equilibria/index.json")
    from compose_modes.background_adapters import sha
    out = []
    for record in indexed:
        if not record["model"].startswith(f"C{cs}_N{ns}_") or record["eta"]>.036:
            continue
        file = generated / "packets" / (record["model"] + ".json")
        if sha(file)!=record["manifest"]:
            raise ValueError("source manifest changed")
        bg = EquilibriumAdapter.load(file, interpolation="parity_even")
        radii = volumes(bg)
        fine = volumes(bg, 60)
        out.append(dict(eta=record["eta"], radii=radii, mass=bg.manifest["globals"]["M"],
                        surface_areal=bg.manifest["globals"]["Re"],
                        quad_check=max(abs(fine[k]/radii[k]-1) for k in radii)))
    return sorted(out, key=lambda r:r["eta"])


def k2_reference(C):
    # Chirenti and Jasiulek 2018, MNRAS, Fig. 2, dimensionless.
    return .466 - 1.93*C + 2.98*C*C


def run(generated):
    models = load_json(FULL / "G23_development/spin/sequence_response.json")["models"]
    modes = load_json(CUBIC / "finite_spin/matched_branches.json")
    K = load_json(FULL.parents[1]/"specs/full_gr/rotating_mode_matrix.json")["model"]["K_km2"]
    result = []
    for model, solved in zip(models, modes):
        h = model["background"]["h"]
        star, Qs = density_model(h,K)
        cs = round(1000*star.compactness)
        selected = [z for z in solved["rows"] if z["family"]=="sectoral" and z["axial_sign"]==1 and z["degree"]==6]
        b_fixed_h = np.polynomial.polynomial.polyfit([row["eta"] for row in selected],
                                      [row["top"][0]["kappa"] for row in selected], 2)[1]
        seed = .54582 if cs==150 else .53128
        tangent = []
        for dh,n,L in [(.0008,15,12),(.0004,17,16),(.0008,17,16)]:
            pair=[]
            for hi in (h-dh,h+dh):
                bg, Q = density_model(hi,K)
                pair.append(dict(h=hi, Q=Q, **leading(bg,seed,n,L)))
            tangent.append(dict(dh=dh,n=n,L=L,pair=pair,dk_dQ={
                key:(pair[1]["k"]-pair[0]["k"])/(pair[1]["Q"][key]-pair[0]["Q"][key]) for key in Qs}))
        rows = []
        for ns in (201,401):
            seq = stationary(generated,cs,ns)
            for key, Q0 in Qs.items():
                for max_eta in (.017,.035):
                    fit = [row for row in seq if row["eta"]<=max_eta]
                    q = [r["mass"]/r["radii"][key] for r in fit]
                    a,q_eta,_ = np.polynomial.polynomial.polyfit([r["eta"] for r in fit], q, 2)
                    dkind = tangent[1]["dk_dQ"][key]
                    b_fixed_Q = b_fixed_h - dkind*q_eta
                    ratio = (star.compactness/Q0)**3
                    k2 = .75*b_fixed_Q/ratio
                    rows.append(dict(radius=key,grid=ns,max_eta=max_eta,Q0=Q0,
                                     Q_intercept=float(a),Q_eta=float(q_eta),
                                     Rv_over_Rareal=ratio**(1/3), b_fixed_Q_areal_eta=float(b_fixed_Q),
                                     k2=float(k2),JC18_k2=k2_reference(Q0),
                                     JC18_k0=.644-.385*Q0-1.84*Q0**2,
                                     max_quad_relative=max(r["quad_check"] for r in fit)))
        result.append(dict(C_areal=star.compactness,h=h,b_fixed_h=float(b_fixed_h),
                           leading_k=leading(star,seed,17,16)["k"],tangent=tangent,rows=rows))
    return result


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("generated",type=Path)
    cli.add_argument("output",type=Path)
    args=cli.parse_args()
    result=run(args.generated)
    args.output.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
