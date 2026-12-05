"""Finite, real-radius scalar wave response on a G22 quasi-isotropic exterior.

Run from repo root with PYTHONPATH=python_frontend and an original G22 packets
directory. Only the principal wave operator is shared with Lorenz-gauge GR.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import solve_ivp
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from scipy.special import gammaln, lpmv

from compose_modes.background_adapters import EquilibriumAdapter

FREQ = 1.15  # omega * r_e / c
INNER = 1.20
OUTER = 6.0
HERE = Path(__file__).resolve().parent


def load_packet(packet_dir, name):
    entry = next(e for e in json.loads((HERE.parents[1] / "G22" / "packet_index.json").read_text())
                 if e["model_id"] == name)
    manifest = packet_dir / entry["manifest"]
    assert hashlib.sha256(manifest.read_bytes()).hexdigest() == entry["manifest_sha256"]
    bg = EquilibriumAdapter.load(manifest, interpolation="parity_even")
    assert bg.manifest["packet_sha256"] == entry["packet_sha256"]
    assert np.max(bg.surface_r) < INNER * bg.re
    return bg


def metric(bg, x, mu, family):
    """Return lapse, radial conformal factor, azimuthal factor and r_e * drag."""
    if np.iscomplexobj(x) or np.iscomplexobj(mu):
        raise ValueError("Only the real G22 annulus is qualified")
    x, mu = np.broadcast_arrays(x, mu)
    if np.any(x < INNER) or np.any(x > 8.0) or np.any(np.abs(mu) > 1):
        raise ValueError("Outside the qualified real annulus")
    if family == "star":
        rho, gamma, alpha, w = bg.potentials(x / (1 + x), mu)
        return np.exp((gamma + rho) / 2), np.exp(alpha), np.exp((gamma-rho) / 2), w*bg.re
    if family not in ("schwarzschild", "kerr"):
        raise ValueError(family)
    glob = bg.manifest["globals"]
    mass = glob["M"] / bg.re
    spin_length = glob["J"] / glob["M"] / bg.re if family == "kerr" else 0.
    bl = x + mass + (mass**2 - spin_length**2) / (4*x)
    sigma = bl**2 + (spin_length*mu)**2
    delta = bl**2 - 2*mass*bl + spin_length**2
    large_a = (bl**2 + spin_length**2)**2 - spin_length**2 * delta * (1-mu*mu)
    return (np.sqrt(sigma*delta/large_a), np.sqrt(sigma)/x,
            np.sqrt(large_a/sigma)/x, 2*mass*spin_length*bl/large_a)


def angular(m, n):
    mu, weights = leggauss(max(28, 4*n+8))
    ls = abs(m) + 2*np.arange(n)
    p, dp = [], []
    for ell in ls:
        a = abs(m)
        norm = np.sqrt((2*ell+1)/2 * np.exp(gammaln(ell-a+1)-gammaln(ell+a+1)))
        p.append(norm*lpmv(a, ell, mu))
        lower = norm*lpmv(a, ell-1, mu) if ell > a else np.zeros_like(mu)
        dp.append((ell*mu*p[-1]-(ell+a)*lower)/(mu*mu-1))
    return mu, weights, ls, np.array(p), np.array(dp)


def solve_shell(bg, family, m, cells, bands, outer=OUTER):
    mu, wg, ls, p, dp = angular(m, bands)
    z, wz = leggauss(4)
    shape = np.array([z*(z-1)/2, 1-z*z, z*(z+1)/2]).T
    dshape = np.array([z-.5, -2*z, z+.5]).T
    ends = np.linspace(INNER, outer, cells+1)
    h = (outer-INNER)/cells
    xs = ends[:-1, None] + h*(1+z[None, :])/2
    n, a, b, w = metric(bg, xs[:, :, None], mu, family)
    def gram(left, weight, right):
        return np.einsum("lj,...j,kj->...lk", left, wg*weight, right, optimize=True)
    kr = gram(p, n*b*xs[:,:,None]**2, p)
    kv = gram(dp, n*b*(1-mu**2), dp) + gram(
        p, a*a*n/b*m*m/(1-mu**2) - a*a*b/n*xs[:,:,None]**2*(FREQ-m*w)**2, p)
    elem = (np.einsum("g,gi,gj,cgkl->cikjl", wz*2/h, dshape, dshape, kr)
            + np.einsum("g,gi,gj,cgkl->cikjl", wz*h/2, shape, shape, kv))
    idx = (((2*np.arange(cells)[:,None]+np.arange(3))[:,:,None])*bands
           + np.arange(bands)).reshape(cells,-1)
    ndof = (2*cells+1)*bands
    rr = np.broadcast_to(idx[:,:,None], (cells,3*bands,3*bands)).ravel()
    cc = np.broadcast_to(idx[:,None,:], (cells,3*bands,3*bands)).ravel()
    n, a, b, w = metric(bg, outer, mu, family)
    robin = gram(p, n*b*outer**2*(1j*(FREQ-m*w)*a/n-1/outer), p)
    outer_ix = np.arange(ndof-bands, ndof)
    system = coo_matrix((np.r_[elem.ravel(), -robin.ravel()],
        (np.r_[rr, np.repeat(outer_ix,bands)], np.r_[cc,np.tile(outer_ix,bands)])),
        shape=(ndof,ndof)).tocsc()
    u = np.vstack([np.eye(bands), splu(system[bands:,bands:]).solve(-system[bands:,:bands].toarray())])
    dtn = (system@u)[:bands]
    boundary_factor = u[-bands:].conj().T @ robin @ u[-bands:]
    flux_error = np.linalg.norm((dtn - dtn.conj().T + boundary_factor-boundary_factor.conj().T)/(2j))
    flux_scale = np.linalg.norm((boundary_factor-boundary_factor.conj().T)/(2j))
    n, a, b, w = metric(bg, INNER, mu, family)
    trace = -gram(p, n*b*INNER**2, p) @ ((-3*u[:bands]+4*u[bands:2*bands]-u[2*bands:3*bands])/h)
    seed = list(ls).index(2 if m == 0 else abs(m))
    v = dtn[:,seed]
    return dict(diag=[v[seed].real,v[seed].imag],
        next=[v[seed+1].real,v[seed+1].imag],
        mixing_abs_ratio=float(abs(v[seed+1]/v[seed])),
        flux_rel=float(flux_error/flux_scale),
        strong_inner_trace_rel=float(np.linalg.norm((trace-dtn)[:,seed])/np.linalg.norm(v)),
        reciprocity_rel=float(np.linalg.norm(dtn-dtn.T)/np.linalg.norm(dtn)),
        minimum_outgoing_flux_eigenvalue=float(np.linalg.eigvalsh(-(dtn-dtn.conj().T)/(2j))[0]),
        seed_l=int(ls[seed]), frequency_re=FREQ, inner=INNER, outer=outer,
        m=int(m), cells=int(cells), bands=int(bands), family=family)


def schwarzschild_reference(bg, ell, outer=OUTER):
    def terms(x):
        n, a, b, _ = metric(bg,x,0., "schwarzschild")
        return n*b*x*x, n*b*ell*(ell+1)-a*a*b/n*x*x*FREQ**2
    n, a, _, _ = metric(bg,outer,0., "schwarzschild")
    y0 = [1+0j, terms(outer)[0]*(1j*FREQ*a/n-1/outer)]
    def rhs(x,y):
        kr, kv = terms(x)
        return [y[1]/kr, kv*y[0]]
    ivp = solve_ivp(rhs,(outer,INNER),y0,method="DOP853",atol=1e-12,rtol=2e-12)
    assert ivp.success
    return -ivp.y[1,-1]/ivp.y[0,-1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("packets",type=Path)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    bg_cache = {}
    rows = []
    def bg(name):
        if name not in bg_cache:
            bg_cache[name]=load_packet(args.packets,name)
        return bg_cache[name]
    def run(name, family, m, cells, bands, outer=OUTER):
        row = solve_shell(bg(name),family,m,cells,bands,outer)
        row["packet"]=name
        rows.append(row)
        return row
    for name in ("id_BU0_401","id_BU8_401"):
        for m in (0,1,2,-2):
            for cells,bands in ((24,3),(48,4),(96,5)):
                run(name,"star",m,cells,bands)
            run(name,"schwarzschild",m,96,5)
            if name == "id_BU8_401":
                run(name,"kerr",m,96,5)
    for outer in (4.,8.):
        run("id_BU8_401","star",2,96,5,outer)
    for name in ("id_BU8_101","id_BU8_201"):
        run(name,"star",2,96,5)
    for cells, bands in ((48,5),(96,4),(144,5),(96,6)):
        run("id_BU8_401","star",2,cells,bands)
    controls=[]
    for row in rows:
        if row["family"]!="schwarzschild":
            continue
        ref=schwarzschild_reference(bg(row["packet"]), row["seed_l"])
        controls.append(dict(packet=row["packet"],m=row["m"],value=[ref.real,ref.imag],
            diff_rel=float(abs(complex(*row["diag"])-ref)/abs(ref))))
    amp=[]
    # |T_d(t)| <= 1 for -1 <= t <= 1; complex displacement from the outer half.
    for angle in (10,20):
        t=0.5*np.exp(1j*np.deg2rad(angle))+0.5
        for degree in (12,24,48):
            amp.append(dict(degree=degree,angle_deg=angle,t=[t.real,t.imag],
                amplification=float(abs(np.cos(degree*np.arccos(t))))))
    result=dict(schema="ns_cowling.G23.development.exterior.v1",rows=rows,
        schwarzschild_ivp=controls,analytic_ambiguity=amp,
        inputs={k:dict(packet_sha256=v.manifest["packet_sha256"],
                       manifest_sha256=hashlib.sha256((args.packets/(k+".json")).read_bytes()).hexdigest())
                for k,v in bg_cache.items()})
    assert len(rows)==44 and all(x["diff_rel"]<5e-7 for x in controls)
    assert max(r["flux_rel"] for r in rows)<2e-11
    args.output.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")

if __name__=="__main__":
    main()
