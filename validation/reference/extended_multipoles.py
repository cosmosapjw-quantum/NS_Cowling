"""Independent smooth Cowling multipoles via a quadratic Galerkin pencil.

The radial DOP853 equilibrium is shared with the analytic reference. No shooting
trajectory, frequency prediction, eigenfunction or native solver enters the
assembly. With x=r/R, U=exp(-2 Phi) V=x**ell F, the weak equation is

  integral [A U' T' + D U T] dx = lambda (integral B U T dx + S U(1) T(1))

for test functions T=x**ell G. Primes denote x derivatives, lambda=(omega R/c)^2.
The free-surface condition gives S=n exp(Lambda)/(R dPhi/dr). This matters for
both a finite pressure cutoff and the singular incompressible mass matrix.
F and G use continuous quadratic elements on the radial interval.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import tempfile

import numpy as np
import scipy
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import eigsh, spsolve

if __package__:
    from . import independent_cowling as ref
else:
    import independent_cowling as ref


def _pencil(bg, ell, cells):
    # Integrate even the x**(2 ell+4) factors in the regular basis.
    z, w = np.polynomial.legendre.leggauss(ell + 4)
    t = (z + 1) / 2
    weight = w / (2*cells)
    x = (np.arange(cells)[:, None] + t) / cells
    state = bg.state((bg.R*x).ravel())
    n, nq, phi, lam = (state[k].reshape(x.shape) for k in ("n", "nq", "Phi", "Lambda"))
    A = x*x*n*np.exp(2*phi - lam)
    D = ell*(ell+1)*n*np.exp(2*phi + lam)
    B = x*x*nq*np.exp(lam)
    basis = np.column_stack(((1-t)*(1-2*t), 4*t*(1-t), t*(2*t-1)))
    grad = cells*np.column_stack((4*t-3, 4-8*t, 4*t-1))
    powers = x[:, :, None]
    u = powers**ell * basis
    du = powers**(ell-1)*(ell*basis + powers*grad)
    indices = 2*np.arange(cells)[:, None] + np.arange(3)
    shape = (2*cells+1,)*2

    def blocks(density, values):
        return np.einsum("eg,egi,egj->eij", density*weight, values, values)

    def assemble(local):
        row = np.repeat(indices, 3, axis=1)
        col = np.tile(indices, (1, 3))
        local = .5*(local + local.transpose(0, 2, 1))
        return coo_matrix((local.ravel(), (row.ravel(), col.ravel())), shape=shape).tocsc()

    edge = bg.state(np.array([bg.R]))
    surface = float(edge["n"][0]*np.exp(edge["Lambda"][0])/(bg.R*edge["g"][0]))
    inertia = blocks(B, u)
    inertia[-1, 2, 2] += surface
    K = assemble(blocks(A, du) + blocks(D, u))
    M = assemble(inertia)
    # Symmetric diagonal scaling protects the very small central regular hats.
    if not np.all(K.diagonal() > 0) or not np.all(np.isfinite(K.data)) or not np.all(np.isfinite(M.data)):
        raise ArithmeticError("unresolved radial basis")
    scale = 1 / np.sqrt(K.diagonal())
    P = diags(scale)
    return (P @ K @ P).tocsc(), (P @ M @ P).tocsc(), scale, surface


def _index(K, M, shift):
    """Negative inertia of the scaled pentadiagonal K-shift*M via band LDL^T.

    In exact arithmetic this counts finite eigenvalues below the shift. Here
    it is a floating-point check on the discrete spectrum. Reject any pivot
    too small for an unpivoted factorization rather than guessing its sign.
    """
    diag, sub, lower = (K.diagonal(-i).astype(np.longdouble) -
                        np.longdouble(shift)*M.diagonal(-i) for i in range(3))
    tolerance = 128*np.finfo(float).eps*max(1., np.max(np.abs(diag)))
    count = 0
    previous = np.longdouble(0)
    for i in range(len(diag)):
        if i:
            coupling = sub[i-1]
            if i >= 2:
                coupling -= lower[i-2]*previous
                diag[i] -= lower[i-2]**2/diag[i-2]
            previous = coupling/diag[i-1]
            diag[i] -= previous*coupling
        if not np.isfinite(diag[i]) or abs(diag[i]) <= tolerance:
            raise ArithmeticError("ambiguous shifted inertia")
        if diag[i] < 0:
            count += 1
    return count


def spectrum(bg, ell, cells, *, max_order=4):
    """Compute f through p[max_order]. Check mesh convergence before using a root."""
    if type(ell) is not int or not 2 <= ell <= 20:
        raise ValueError("supported angular degrees are integers 2 through 20")
    if type(cells) is not int or not 16 <= cells <= 16384:
        raise ValueError("expected 16 through 16384 radial cells")
    if type(max_order) is not int or not 0 <= max_order < cells//8:
        raise ValueError("use at least eight radial cells per requested eigenpair")
    K, M, scale, surface = _pencil(bg, ell, cells)
    if bg.eos.kind == "constant_energy":
        if max_order != 0 or surface <= 0:
            raise ValueError("incompressibility permits only the surface fundamental")
        rhs = np.zeros(K.shape[0])
        rhs[-1] = 1.
        v = spsolve(K, rhs)
        eigenvalues = np.array([1/(M[-1, -1]*v[-1])])
        vectors = v[:, None]
    else:
        eigenvalues, vectors = eigsh(K, M=M, k=max_order+1, sigma=0., which="LM",
                                     tol=2e-13, v0=np.linspace(1., 2., K.shape[0]), maxiter=5000)
    order = np.argsort(eigenvalues)
    if (not np.all(np.isfinite(eigenvalues)) or np.any(eigenvalues <= 0)
            or np.any(np.diff(eigenvalues[order]) <= 0)):
        raise ArithmeticError("invalid positive spectrum")
    # A midpoint in each gap and one point just above the last root
    # independently check that the eigensolver skipped no discrete order.
    values = eigenvalues[order]
    edges = [0., *(.5*(values[1:]+values[:-1])), values[-1]*(1+1e-4)]
    indices = [_index(K, M, shift) for shift in edges]
    if indices != list(range(len(values)+1)):
        raise ArithmeticError("discrete eigenpair index mismatch")
    x = np.linspace(0., 1., 2*cells+1)
    middle = x[1::2]
    rows = []
    for j, col in enumerate(order):
        eigenvalue = eigenvalues[col]
        v = vectors[:, col]
        kv, mv = K @ v, eigenvalue*(M @ v)
        residual = np.linalg.norm(kv-mv)/(np.linalg.norm(kv)+np.linalg.norm(mv))
        F = scale*v
        # Positive metric and radius factors cannot change interior signs.
        U = x**ell*F
        dU = middle**(ell-1)*(ell*F[1::2]+middle*cells*np.diff(F[::2]))
        w_nodes, v_nodes = ref.nodes(-middle**2*dU), ref.nodes(U)
        if w_nodes != j or v_nodes != j or not math.isfinite(residual) or residual > 1e-6:
            raise ArithmeticError(f"unresolved order {j}, W/V nodes {w_nodes}/{v_nodes}, residual {residual}")
        rows.append(dict(order=j, label="f" if j == 0 else f"p{j}",
                         frequency_hz=ref.C_KM_S*math.sqrt(eigenvalue)/(2*math.pi*bg.R*bg.eos.length_km),
                         sigma_bar=math.sqrt(eigenvalue*bg.R/bg.M),
                         W_nodes=w_nodes, V_nodes=v_nodes, scaled_matrix_residual=float(residual)))
    return dict(ell=ell, cells=cells, dof=K.shape[0], gauss=ell+4, surface_inertia=surface,
                inertia_counts=indices, modes=rows)


DEGREES = (2, 3, 4, 6, 8, 12, 20)
MESHES = (512, 1024, 2048)


def benchmark():
    """A fixed smooth cold-star experiment. No archive of large profiles."""
    bg = ref.compactness_background(ref.energy_eos(), .1, hcut=3e-8)
    levels = {}
    for ell in DEGREES:
        results = [spectrum(bg, ell, n, max_order=8) for n in MESHES]
        freqs = np.array([[m["frequency_hz"] for m in r["modes"]] for r in results])
        diffs = np.abs(np.diff(freqs, axis=0))
        if np.any(diffs[-1] > np.maximum(.1, 1e-4*freqs[-1])) or np.any(diffs[-1] > diffs[0]+1e-6):
            raise ArithmeticError(f"radial refinement failed at ell={ell}")
        levels[str(ell)] = results
    sources = (Path(__file__), Path(ref.__file__))
    return dict(schema="smooth_cowling_p2.v1", background=bg.summary(),
                eos_scale_J_m3=1e35, G_SI=ref.G_SI, c_m_s=ref.C_SI, seed=None,
                controls=dict(degrees=DEGREES, meshes=MESHES, max_order=8),
                method="radial DOP853 equilibrium and regularized quadratic Galerkin pencil",
                scope="static spherical energy-density n=1 Cowling. Finite-cutoff, discrete indices only.",
                source_sha256={p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sources},
                dependencies=dict(numpy=np.__version__, scipy=scipy.__version__), multipoles=levels)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", required=True, type=Path, help="new receipt path")
    output = p.parse_args().output
    if output.exists():
        p.error("Use a fresh destination to preserve prior evidence")
    payload = json.dumps(benchmark(), indent=2, sort_keys=True, allow_nan=False) + "\n"
    output.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=output.parent, prefix=".multipoles-")
    try:
        with os.fdopen(fd, "w") as f:
            f.write(payload)
            f.flush()
            os.fsync(f.fileno())
        if Path(tmp).read_text() != payload:
            raise IOError("receipt write failed")
        os.link(tmp, output)
    finally:
        Path(tmp).unlink(missing_ok=True)


if __name__ == "__main__":
    main()
