"""Independent tridiagonal radial weak form and Fig. 1 neutron-thermometry inversion.

Inputs come from the archived G26 upstream evidence. No target frequency enters a solve.
"""
import argparse
import hashlib
import json
import sys
import tarfile
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import PchipInterpolator
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh

ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(ROOT / "artifacts/full_gr/G26/reference"))
import model_A_source as primary


def spectrum(profile, cells, graded):
    """P1 Ritz on mapped radial cells with a tridiagonal generalized eigenproblem."""
    x0, h0, B0, phi0, lam0 = profile
    xi = np.linspace(0., 1., cells + 1)
    x = x0[-1] * (1 - (1 - xi)**1.7 if graded else xi)
    width = np.diff(x)
    u, w = np.polynomial.legendre.leggauss(8)
    t = (1 + u) / 2
    at = x[:-1, None] + width[:, None] * t
    h, B, phi, lam = PchipInterpolator(
        x0, np.stack((h0, B0, phi0, lam0), axis=-1), axis=0
    )(at).transpose(2, 0, 1)
    p = at**2 * h * np.exp(-lam)
    q = 6 * h * np.exp(lam)
    weight = -at**2 * np.exp(lam - phi) / B

    def integrate(value):
        return (value @ w) * width / 2

    def matrix(left, middle, right):
        diagonal = np.r_[left[0], left[1:] + right[:-1], right[-1]]
        # U(0)=0 for l=2. At both possible outer edges enforce natural vanishing flux.
        return diags((middle[1:], diagonal[1:], middle[1:]), (-1, 0, 1), format="csc")

    grad = integrate(p) / width**2
    stiffness = matrix(grad + integrate(q*(1-t)**2),
                       -grad + integrate(q*t*(1-t)), grad + integrate(q*t**2))
    mass = matrix(integrate(weight*(1-t)**2), integrate(weight*t*(1-t)), integrate(weight*t**2))
    vals, modes = eigsh(stiffness, k=3, M=mass, sigma=0., which="LM", tol=1e-12,
                        v0=np.linspace(.125, 1., cells))
    k = np.sqrt(vals)
    residual = [float(np.linalg.norm(stiffness @ v - z*(mass @ v)) /
                      np.linalg.norm(z*(mass @ v))) for z, v in zip(vals, modes.T)]
    return k.tolist(), residual


def temperature_y(y):
    return (7 + 3*(y-1)/7) * np.log(10.)


def neutron_background(eps, radius):
    local = primary.read_paths(eps, 1840, 4588)[::-1]
    red = primary.read_paths(eps, 7745, 10433)
    proton = primary.read_paths(eps, 4593, 6483)
    ln_rho = np.log(1e14) + (local[:, 0]-1.7) * np.log(5.) / (6.7618-1.7)
    ln_local = temperature_y(local[:, 1])
    vals, index = np.unique(ln_local, return_index=True)
    rho_inv = PchipInterpolator(vals, ln_rho[index])
    rx = (red[:, 0]-10.7)/7
    ln_tred = PchipInterpolator(rx, temperature_y(red[:, 1]))
    phi0 = float(ln_tred(0) - ln_local[-1])
    # Extension of the last printed critical temperature points, up to Fig. 3's edge.
    # Keep its small radial support visible in the receipt.
    radius_grid = np.geomspace(.045, .95, 600)
    energy, pressure, b, _ = np.array([primary.eos(n) for n in radius_grid]).T
    rho_grid = energy * primary.ERG * 1e39 / primary.C**2
    pressure_at = PchipInterpolator(np.log(rho_grid), pressure * primary.FAC)
    b_at = PchipInterpolator(np.log(rho_grid), -b * primary.ERG)
    rho_c = float(np.exp(ln_rho[-1]))
    rho_to_geom = primary.G * primary.KM**2 / primary.C**2
    r0 = 1e-5
    pc = pressure_at(np.log(rho_c))

    def rho(x, phi):
        lnt = ln_tred(x) - phi
        return np.exp(rho_inv(np.clip(lnt, vals[0], vals[-1])))

    def rhs(r, state):
        m, p, phi = state
        energy = rho(r/radius, phi) * rho_to_geom
        g = (m + 4*np.pi*r**3*p) / (r*(r-2*m))
        return 4*np.pi*r**2*energy, -(energy+p)*g, g

    result = solve_ivp(rhs, (r0, .8931*radius), (4*np.pi*r0**3*rho_c*rho_to_geom/3, pc, phi0),
                       method="DOP853", rtol=2e-9, atol=[1e-12, 1e-15, 1e-11],
                       max_step=.04, dense_output=True)
    if not result.success:
        raise RuntimeError(result.message)

    def sample(x):
        r = np.maximum(r0, x*radius)
        m, p, phi = result.sol(r)
        density = rho(x, phi)
        lam = -.5 * np.log1p(-2*m/r)
        return b_at(np.log(density)), phi, lam, density, p/pressure_at(np.log(density))-1

    proton_phi = np.log(5.e9) - temperature_y(proton[[0, -1], 1])
    return sample, {"TOV_RHS": result.nfev, "x_last_Fig1": float(rx[-1]),
                    "central_rho_plot": rho_c, "Phi_center_neutron": phi0,
                    "Phi_proton_outer_center": proton_phi.tolist()}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("reference", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    archive = args.reference / "main-src.tar"
    digest = hashlib.sha256(archive.read_bytes()).hexdigest()
    if digest != "3a23be0bf81f9c831cc25891f6f4d70787a6ba8f16ac23e26b0553642f4fcf09":
        raise ValueError("unexpected source archive")
    with tarfile.open(archive) as tar:
        eps = tar.extractfile("FIG1.eps").read().decode("latin1")
    cases = []
    diagnostics = {}
    quad_count = 0
    for folder in ("coefficients", "coefficients_R122"):
        for temperature in primary.TEMPS:
            src = args.reference / folder / f"model_A_T{temperature}.npz"
            with np.load(src) as arr:
                x, h, b, phi, lam, rho = (arr[key] for key in ("x", "h", "B", "Phi", "Lambda", "rho_cgs"))
                radius = float(arr["R_km"])
            if temperature == 0:
                sample, diagnostic = neutron_background(eps, radius)
                diagnostics[radius] = diagnostic
            new_b, new_phi, new_lam, new_rho, p_error = sample(x)
            if temperature == 0:
                audit_x = np.array([0., .3, .6, .8, .88, .892])
                diagnostics[radius]["profiles"] = [
                    dict(x=float(ax), **{k: float(np.interp(ax, x, v)) for k, v in
                         dict(rho_TOV=rho, rho_inverted=new_rho, Phi_TOV=phi, Phi_inverted=new_phi,
                              lambda_half_TOV=lam, lambda_half_inverted=new_lam,
                              pressure_residual_fraction=p_error).items()})
                    for ax in audit_x]
            for model, prof in (("HHJ", (x, h, b, phi, lam)),
                                ("neutron_figure_inversion", (x, h, new_b, new_phi, new_lam))):
                for n, graded in ([(256, False), (512, True), (1024, True), (2048, True)]
                                  if model == "HHJ" else [(1024, True)]):
                    k, resid = spectrum(prof, n, graded)
                    quad_count += 8*n
                    cases.append(dict(radius_km=radius, T_K=temperature, model=model,
                                      cells=n, graded=graded, k=k, normalized_residual=resid,
                                      coefficient_sha256=hashlib.sha256(src.read_bytes()).hexdigest()))
    args.output.write_text(json.dumps(dict(archive_sha256=digest, instrumentation=
        dict(quadrature_samples=quad_count, generalized_eigensolves=len(cases)),
        diagnostics=diagnostics, cases=cases), indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
