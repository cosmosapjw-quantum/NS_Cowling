"""Outgoing scalar impedance through a measured rotating stellar exterior."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import solve_ivp
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from scipy.special import obl_cv, spherical_jn, spherical_yn

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "G23_development" / "exterior"))
from rotating_shell import INNER, angular, load_packet, metric, solve_shell


def spectrum(m, bands, aw):
    """Spheroidal angular operator in an orthonormal Legendre basis."""
    mu, weights, degrees, p, _ = angular(m, bands)
    mu2 = (p * (weights * mu**2)) @ p.T
    operator = np.diag(degrees * (degrees + 1)) - aw**2 * mu2
    if abs(aw.imag) < 1e-15:
        values, vectors = np.linalg.eigh(operator.real)
    else:
        values, vectors = np.linalg.eig(operator)
        order = np.argsort(values.real)
        values, vectors = values[order], vectors[:, order]
    return values, vectors


def parameters(bg, family):
    if family not in ("kerr", "schwarzschild"):
        raise ValueError(f"Unrecognized analytic exterior: {family}")
    glob = bg.manifest["globals"]
    mass = glob["M"] / bg.re
    spin = glob["J"] / (glob["M"] * bg.re)
    return mass, spin if family == "kerr" else 0.0


def radial_tail(x, mass, spin, w, m, eigenvalue, length, angle, rtol):
    """Outgoing BL conormal, evaluated through a decaying complex ray."""
    rm = mass**2 - spin**2
    rbase = x + mass + rm / (4*x)
    ray = np.exp(1j * np.copysign(angle, w.real))
    if (w * ray).imag <= 0:
        raise ValueError("Outgoing harmonic must decay along the ray")
    spin_sq = spin**2

    # R = e^(i w r_*) u/r, dr_*/dr = (r^2+a^2)/Delta.  u has finite
    # outgoing asymptote.  Start the finite contour with (u,du/dr)=(1,0).
    def rhs(s, state):
        r = rbase + s*ray
        delta = r*r - 2*mass*r + spin_sq
        p = r*r + spin_sq
        first = 2*mass - 2*spin_sq/r + 2j*w*p
        # Algebraically combine the far cancellation between K^2/Delta
        # and lambda before evaluation.
        second = (-2*mass/r + 2*spin_sq/r**2 - 2j*w*spin_sq/r
                  + ((spin*m)**2 - 4*spin*m*w*mass*r)/delta
                  - eigenvalue - spin_sq*w*w)
        u, v = state
        return ray*np.array((v, -(first*v + second*u)/delta))
    sol = solve_ivp(rhs, (length, 0.0), [1+0j, 0j], method="DOP853",
                    rtol=rtol, atol=rtol/16)
    if not sol.success:
        raise RuntimeError(sol.message)
    u, v = sol.y[:, -1]
    delta0 = rbase**2 - 2*mass*rbase + spin_sq
    return 1j*w*(rbase*rbase+spin_sq) + delta0*(v/u - 1/rbase)


def outgoing(x, mass, spin, w, m, bands, extra=4, length=46., angle=.72, rtol=2e-11):
    eigen, vectors = spectrum(m, bands+extra, spin*w)
    tail = np.array([radial_tail(x, mass, spin, w, m, l, length, angle, rtol)
                     for l in eigen])
    angular_inverse = np.linalg.inv(vectors)
    conormal = (vectors * tail) @ angular_inverse
    return conormal[:bands, :bands]


def shell(bg, interior_family, w, m, bands, cells, outer, condition, **ray_options):
    mu, wg, ls, p, dp = angular(m, bands)
    z, wz = leggauss(4)
    vals = np.stack((z*(z-1)/2, 1-z*z, z*(z+1)/2), axis=1)
    dvals = np.stack((z-.5, -2*z, z+.5), axis=1)
    h = (outer - INNER) / cells
    x = INNER + h*(np.arange(cells)[:, None] + (1+z)/2)
    x = x[:, :, None]
    n, a, b, drag = metric(bg, x, mu, interior_family)

    def gram(left, weight, right):
        return np.einsum("lj,...j,kj->...lk", left, wg*weight, right, optimize=True)

    kr = gram(p, n*b*x*x, p)
    kv = gram(dp, n*b*(1-mu**2), dp) + gram(
        p, a*a*n*m*m/(b*(1-mu**2)) - a*a*b*x*x*(w-m*drag)**2/n, p)
    elem = (np.einsum("g,gi,gj,cgkl->cikjl", wz*2/h, dvals, dvals, kr)
            + np.einsum("g,gi,gj,cgkl->cikjl", wz*h/2, vals, vals, kv))
    indices = (((2*np.arange(cells)[:, None]+np.arange(3))[:, :, None])*bands
               + np.arange(bands)).reshape(cells, -1)
    dofs = (2*cells+1)*bands
    rr = np.broadcast_to(indices[:, :, None], (cells, 3*bands, 3*bands)).ravel()
    cc = np.broadcast_to(indices[:, None, :], (cells, 3*bands, 3*bands)).ravel()
    if condition == "sommerfeld":
        n, a, b, drag = metric(bg, outer, mu, interior_family)
        boundary = gram(p, n*b*outer**2*(1j*(w-m*drag)*a/n-1/outer), p)
    else:
        boundary = outgoing(outer, *parameters(bg, condition), w, m, bands, **ray_options)
    ix = np.arange(dofs-bands, dofs)
    system = coo_matrix((np.r_[elem.ravel(), -boundary.ravel()],
                         (np.r_[rr, np.repeat(ix, bands)], np.r_[cc, np.tile(ix, bands)])),
                        shape=(dofs, dofs)).tocsc()
    u = np.vstack((np.eye(bands), splu(system[bands:, bands:]).solve(-system[bands:, :bands].toarray())))
    response = (system @ u)[:bands]
    n, a, b, drag = metric(bg, outer, mu, interior_family)
    if condition != "sommerfeld":
        nt, at, bt, dt = metric(bg, outer, mu, condition)
        # Actual one-sided metric jump in original scalar weak-form coefficients.
        pairs = {"radial_and_polar": (n*b, nt*bt), "time": (a*a*b/n, at*at*bt/nt),
                 "azimuth": (a*a*n/b, at*at*nt/bt), "frame_dragging": (drag, dt)}
        mismatch = {key: (float(np.linalg.norm(v1-v2)/np.linalg.norm(v1))
                          if np.linalg.norm(v1) > 0 else None) for key, (v1, v2) in pairs.items()}
    else:
        mismatch = None
    anti = (response-response.conj().T)/(2j)
    u_outer = u[-bands:]
    outward = u_outer.conj().T @ ((boundary-boundary.conj().T)/(2j)) @ u_outer
    flux = float(np.linalg.norm(anti+outward)/np.linalg.norm(outward)) if w.imag == 0 else None
    return response, dict(angular_degrees=list(map(int, ls)),
        source_packet=bg.manifest["model_id"], shell_metric=interior_family,
        m=m, cells=cells, bands=bands, outer=outer, condition=condition,
        W=[w.real, w.imag], diagonal=[response[0, 0].real, response[0, 0].imag],
        inner_conormal_real=response.real.tolist(), inner_conormal_imag=response.imag.tolist(),
        harmonic_mixing_relative=float(abs(response[1, 0]/response[0, 0])),
        complex_symmetry_relative=float(np.linalg.norm(response-response.T)/np.linalg.norm(response)),
        real_flux_rel=flux,
        smallest_eigenvalue_of_outgoing_flux=float(np.linalg.eigvalsh(-np.sign(w.real)*anti)[0]) if w.imag == 0 else None,
        interface_coefficient_relative_jumps=mismatch)


def relative(a, b):
    return float(np.linalg.norm(a-b)/np.linalg.norm(b))


def main(packets, output):
    models = {name: load_packet(packets, name) for name in ("id_BU8_201", "id_BU8_401")}
    bg = models["id_BU8_401"]
    data = []
    by_key = {}
    def save(star, family, w, m, bands, cells, outer, condition, **options):
        q, row = shell(star, family, w, m, bands, cells, outer, condition, **options)
        data.append(row)
        return q, row

    controls = []
    # Independent Hankel solution of the flat radial equation.
    for w in (1.15, 1.15-.08j):
        x = 2.7
        for l in (2, 4, 8):
            z = w*x
            h = spherical_jn(l, z) + 1j*spherical_yn(l, z)
            hp = spherical_jn(l, z, True) + 1j*spherical_yn(l, z, True)
            exact = x*x*w*hp/h
            got = radial_tail(x, 0., 0., w, 2, l*(l+1), 46., .72, 2e-11)
            controls.append(dict(case="flat Hankel", W=[w.real, w.imag], ell=l, relative=relative(got, exact)))
    aw = parameters(bg, "kerr")[1]*1.15
    eig, _ = spectrum(2, 9, aw)
    for j, l in enumerate((2, 4, 6, 8)):
        controls.append(dict(case="independent oblate characteristic value", ell=l,
                             relative=relative(eig[j], obl_cv(2, l, aw))))
    q, _ = save(bg, "star", 1.15, 2, 5, 96, 6., "sommerfeld")
    reference = complex(*solve_shell(bg, "star", 2, 96, 5)["diag"])
    controls.append(dict(case="preceding Sommerfeld assembly", relative=relative(q[0, 0], reference)))
    for family in ("schwarzschild", "kerr"):
        for w in (1.15, 1.15-.08j):
            q, _ = save(bg, family, w, 2, 5, 160, 6., family)
            ref = -outgoing(INNER, *parameters(bg, family), w, 2, 5)
            controls.append(dict(case="analytic inner DtN", family=family, W=[w.real, w.imag],
                relative=relative(q, ref), diagonal_relative=relative(q[0, 0], ref[0, 0])))
    for w in (1.15, 1.15-.08j):
        # Hold the element size fixed at 0.04 to separate join-radius and
        # tail sensitivity from radial discretization effects.
        for border, N in ((4., 70), (6., 120), (8., 170)):
            for condition in ("sommerfeld", "schwarzschild", "kerr"):
                q, _ = save(bg, "star", w, 2, 5, N, border, condition)
                by_key[w, border, condition] = q
        q, _ = save(bg, "star", w, -2, 5, 120, 6., "kerr")
        controls.append(dict(case="signed m reflection at fixed W", W=[w.real, w.imag],
            relative=relative(q, by_key[w, 6., "kerr"])))
        ref = by_key[w, 6., "kerr"]
        for n, N in ((5, 60), (5, 180), (7, 120)):
            q, _ = save(bg, "star", w, 2, n, N, 6., "kerr")
            controls.append(dict(case="spatial refinement vs 5x120", W=[w.real, w.imag],
                cells=N, bands=n, relative=relative(q[:5, :5], ref),
                diagonal_relative=relative(q[0, 0], ref[0, 0])))
        q, _ = save(models["id_BU8_201"], "star", w, 2, 5, 120, 6., "kerr")
        controls.append(dict(case="G22 201 vs 401", W=[w.real, w.imag],
            relative=relative(q, ref), diagonal_relative=relative(q[0, 0], ref[0, 0])))
        # Same physical response at negative complex conjugate frequency and m.
        q, _ = save(bg, "star", -complex(w).conjugate(), -2, 5, 120, 6., "kerr")
        controls.append(dict(case="frequency-azimuth reversal", W=[w.real, w.imag],
            relative=relative(q, ref.conj())))
        for length, angle, extra in ((36., .64, 4), (64., .95, 4), (46., .72, 7)):
            rt = outgoing(6., *parameters(bg, "kerr"), w, 2, 5,
                length=length, angle=angle, extra=extra)
            rt0 = outgoing(6., *parameters(bg, "kerr"), w, 2, 5)
            controls.append(dict(case="Kerr tail variation", W=[w.real, w.imag], length=length,
                angle=angle, extra=extra, relative=relative(rt, rt0)))
    bias = []
    for w in (1.15, 1.15-.08j):
        target = by_key[w, 8., "kerr"]
        for outer in (4., 6., 8.):
            for condition in ("sommerfeld", "schwarzschild", "kerr"):
                q = by_key[w, outer, condition]
                bias.append(dict(W=[w.real, w.imag], outer=outer, condition=condition,
                    relative_to_Kerr8=relative(q, target),
                    diagonal_relative_to_Kerr8=relative(q[0, 0], target[0, 0])))
    assert max(q["relative"] for q in controls if q["case"] == "flat Hankel") < 1e-8
    assert max(q["relative"] for q in controls if q["case"] == "independent oblate characteristic value") < 1e-12
    assert max(q["relative"] for q in controls if q["case"] == "preceding Sommerfeld assembly") < 1e-11
    assert max(q["relative"] for q in controls if q["case"] == "analytic inner DtN") < 6e-6
    assert max(q["relative"] for q in controls if q["case"] == "Kerr tail variation") < 1e-9
    assert max(q["relative"] for q in controls if q["case"] == "frequency-azimuth reversal") < 1e-8
    assert max(r["real_flux_rel"] for r in data if r["real_flux_rel"] is not None) < 1e-10
    assert min(r["smallest_eigenvalue_of_outgoing_flux"] for r in data
               if r["smallest_eigenvalue_of_outgoing_flux"] is not None) > -1e-10
    output.write_text(json.dumps(dict(
        schema="ns_cowling.G23.transmission.scalar_radiation.v1",
        scope="massless scalar actual G22 real shell joined to an analytic exterior proxy",
        inner=INNER, radial_and_time_unit="r_e and r_e/c",
        inputs={n: dict(packet_sha256=star.manifest["packet_sha256"],
                         manifest_sha256=hashlib.sha256((packets/(n+".json")).read_bytes()).hexdigest())
                for n, star in models.items()},
        controls=controls, rows=data, radius_and_boundary_sensitivity=bias),
        indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("packets", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    main(args.packets, args.output)
