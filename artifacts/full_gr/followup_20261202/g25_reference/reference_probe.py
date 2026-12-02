"""Source-locked Samuelsson--Andersson A+crust comparison. Run with three local source paths."""
import argparse
import hashlib
import json
import re
import subprocess
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline, PchipInterpolator
from scipy.optimize import brentq
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh

C = 29979245800.0  # cm/s
G = 6.67430e-8  # cgs
KM = 1.e5
GM_SUN = 1.3271244e26  # IAU nominal solar mass parameter, cm^3/s^2
MSUN_KM = GM_SUN / (C*C*KM)
P_SCALE = G * KM**2 / C**4  # dyn/cm^2 -> km^-2
E2 = 1.43996454784255 * 1.602176634e-6 * 1.e-13  # e^2 in erg cm
PI = np.pi
IDENTITIES = {
    "thesis": "c2f7282fbb76224602ac4959ef496a777c6edaa147d6123fc6b71d0c5f3ed1e7",
    "dh": "3d23f03f841142a7923e870ff18b344a9ef56629b513c4bf94db7a469c7fbd6b",
    "rns": "1fd515a5d8c3c39f678c27fc76b5762a30c15e56fbc4b2ddfccfdef2ea0fef86",
}
# Columns: central density, M, R, Mcore, Rcore, SA Table 4 (Cowling).
REF = {
    "A1b": [1.259e15, 1.04806, 9.90598, 1.03690, 8.99246, [31.069, 881.15, 1449.4]],
    "A2b": [4.110e15, 1.65019, 8.37450, 1.64746, 8.10619, [27.160, 1794.2, 2963.3]],
}


def pages(path, first, last):
    return subprocess.check_output(
        ["pdftotext", "-layout", "-f", str(first), "-l", str(last), str(path), "-"],
        text=True,
    ).splitlines()


def read_sources(args):
    for name, expected in IDENTITIES.items():
        if hashlib.sha256(getattr(args, name).read_bytes()).hexdigest() != expected:
            raise ValueError(f"wrong source bytes for {name}")
    rows = []
    for line in pages(args.thesis, 38, 40):
        parts = line.split()
        if len(parts) == 6 and all("×10" in s for s in parts[:3]):
            rows.append([float(s.replace("×10", "e")) for s in parts])
    crust = np.array(rows)
    assert len(crust) == 149 and np.all(np.diff(crust[:, 0]) > 0)
    assert np.all(np.diff(crust[:, 1]) >= 0)
    comp = []
    for line in pages(args.dh, 5, 6):
        parts = line.split()
        if len(parts) == 9 and re.fullmatch(r"E-\d+", parts[1]):
            comp.append([float(parts[0]+parts[1]), *map(float, parts[2:])])
    comp = np.array(comp)
    # Last 40 DH rows are the published inner-crust grid starting at neutron drip.
    use = crust[:, 3] % 1 != 0
    inner = comp[3:]
    assert len(inner) == use.sum() == 40
    assert np.allclose(inner[:, 1], crust[use, 4], atol=0.001, rtol=0.)
    assert np.max(abs(inner[:, 0]*1.e39 / crust[use, 2]-1)) < .0005
    ni = crust[:, 2] / crust[:, 3]
    ni[use] = 3 / (4*PI*(inner[:, 6]*1.e-13)**3)
    # Independent geometric/composition check on the printed DH cell.
    alt = inner[:, 0]*1.e39*(1-inner[:, 3])/inner[:, 2]
    assert np.max(abs(alt / ni[use]-1)) < .0006
    a = (3 / (4*PI*ni))**(1/3)
    mu = .1194 * ni * crust[:, 4]**2 * E2 / a
    return crust, mu, np.loadtxt(args.rns, skiprows=1), float(np.max(abs(alt/ni[use]-1)))


def tov(crust, mu, core, central_density, core_samples=None, core_interpolation="piecewise_log_linear"):
    # Integrate r, m, Phi in ln(p), r and m in km. Core central expansion is O(r^2).
    lp = np.log(core[:, 1]*P_SCALE)
    le = np.log(core[:, 0]*C*C*P_SCALE)
    ec = central_density*C*C*P_SCALE
    lc = np.interp(np.log(ec), le, lp)
    if core_interpolation == "piecewise_log_linear":
        core_density = lambda x: np.interp(x,lp,le)
    else:
        interpolators = {"pchip_log":PchipInterpolator, "cubic_log":CubicSpline}
        core_density = interpolators[core_interpolation](lp,le)
        lc = brentq(lambda x:core_density(x)-np.log(ec), lp[0],lp[-1])
    pc = np.exp(lc)
    r0 = .0002
    pstart = pc-2*PI*(ec+pc)*(ec/3+pc)*r0*r0
    state = np.array([r0, 4*PI*ec*r0**3/3, 0.])
    intervals = []

    def advance(lo, hi, e_lo, e_hi, state, *, core_eos=False):
        def density(l):
            if core_eos:
                return np.exp(core_density(l))
            return np.exp(e_lo + (l-lo)/(hi-lo)*(e_hi-e_lo))

        def deriv(l, y):
            r, m, _ = y
            p, e = np.exp(l), density(l)
            dphi = -p/(e+p)
            dr = r*(r-2*m)/(m+4*PI*r**3*p)*dphi
            return [dr, 4*PI*r**2*e*dr, dphi]
        sol = solve_ivp(deriv, (hi, lo), state, method="DOP853",
                        rtol=3e-10, atol=[2e-12, 2e-13, 2e-13], dense_output=True)
        if not sol.success:
            raise RuntimeError(sol.message)
        return sol, density

    lcrust = np.log(crust[:, 1]*P_SCALE)
    base = lcrust[-1]
    boundaries = np.r_[base, lp[(lp>base) & (lp<np.log(pstart))], np.log(pstart)]
    for hi, lo in zip(boundaries[:0:-1], boundaries[-2::-1]):
        sol, density = advance(lo, hi, np.interp(lo, lp, le), np.interp(hi, lp, le), state, core_eos=True)
        if core_samples is not None:
            # Central pressure produces r ~ sqrt(pc-p), use the native IVP knots.
            sample = np.unique(np.r_[sol.t, np.linspace(lo,hi,65)])[::-1][:-1]
            core_samples.extend(np.column_stack((*sol.sol(sample), density(sample), np.exp(sample))))
        state = sol.y[:, -1]
    rcore, mcore = state[:2]
    if core_samples is not None:
        core_samples.append([*state, np.exp(core_density(base)), np.exp(base)])
    jump = np.exp(core_density(base))/(crust[-1, 0]*C*C*P_SCALE)-1
    lc_energy = np.log(crust[:, 0]*C*C*P_SCALE)
    for i in reversed(range(len(crust)-1)):
        hi, lo = lcrust[i+1], lcrust[i]
        if hi == lo:  # printed material interface at constant P, no radial extent
            continue
        sol, density = advance(lo, hi, lc_energy[i], lc_energy[i+1], state)
        intervals.append((hi, lo, sol.sol, density, np.log(mu[i+1]*P_SCALE), np.log(mu[i]*P_SCALE)))
        state = sol.y[:, -1]
    r, m, phi = state
    # Last tabulated pressure -> zero at near-constant iron density. Thickness bound ~cm or less.
    htail = np.exp(lcrust[0]-lc_energy[0])
    dr = r*(r-2*m)/m*htail
    r_surface = r+dr
    m_surface = m+4*PI*r*r*crust[0, 0]*C*C*P_SCALE*dr
    shift = .5*np.log1p(-2*m_surface/r_surface) - (phi + htail)
    return [m_surface/MSUN_KM, r_surface, mcore/MSUN_KM, rcore], intervals, shift, jump, dr


def frequencies(intervals, shift, subdivisions, cutoff):
    # Galerkin weak form for l=2 at infinity, natural zero tangential traction at ends.
    # P=mu*r^4 exp(Phi-Lambda), Q=4*mu*r^2 exp(Phi+Lambda), W=(eps+p)*r^4 exp(Lambda-Phi).
    # Avoid subtracting nearly equal radii by evaluating dr/d(log p) analytically at quadrature.
    q, weights = np.polynomial.legendre.leggauss(4)
    indices, columns, kvals, wvals = [], [], [], []
    ncell = 0
    Lcut = np.log(cutoff * P_SCALE)
    for hi, lo, bg, density, mu_hi, mu_lo in intervals:
        if hi <= Lcut:
            break
        limits = np.linspace(hi, max(lo,Lcut), subdivisions+1)
        for left, right in zip(limits[:-1], limits[1:]):
            l = (left+right)/2+(right-left)*q/2
            r, m, phi = bg(l)
            phi += shift
            e, p = density(l), np.exp(l)
            mu = np.exp(mu_lo+(l-lo)/(hi-lo)*(mu_hi-mu_lo))
            lam = -.5*np.log1p(-2*m/r)
            jac = r*(r-2*m)*p/((e+p)*(m+4*PI*r**3*p))*(left-right)/2
            D, V, W = mu*r**4*np.exp(phi-lam), 4*mu*r*r*np.exp(phi+lam), (e+p)*r**4*np.exp(lam-phi)
            N = np.array([(1-q)/2,(1+q)/2])
            for i, di in enumerate([-.5,.5]):
                for j, dj in enumerate([-.5,.5]):
                    indices.append(ncell+i)
                    columns.append(ncell+j)
                    kvals.append(np.dot(weights, D*di*dj/jac+V*N[i]*N[j]*jac))
                    wvals.append(np.dot(weights, W*N[i]*N[j]*jac))
            ncell += 1
    shape = (ncell+1, ncell+1)
    K = coo_matrix((kvals, (indices,columns)), shape=shape).tocsc()
    W = coo_matrix((wvals, (indices,columns)), shape=shape).tocsc()
    eig, vec = eigsh(K, k=3, M=W, sigma=0, which="LM", v0=np.ones(ncell+1))
    order = np.argsort(eig)
    nodes = [int(np.count_nonzero(np.diff(np.sign(v)))) for v in vec[:,order].T]
    assert nodes == [0,1,2] and np.all(eig>0)
    return np.sqrt(eig[order])*C/(KM*2*PI), nodes


def main():
    p = argparse.ArgumentParser()
    for name in IDENTITIES:
        p.add_argument("--"+name, type=Path, required=True)
    args = p.parse_args()
    crust, mu, core, discrepancy = read_sources(args)
    out = dict(source_sha256=IDENTITIES, thesis_crust_rows=len(crust),
               constant_pressure_transitions=int(sum(np.diff(crust[:,1])==0)),
               max_cell_density_crosscheck_relative=discrepancy, models={})
    for label, (rhoc, mass, radius, mcore, rcore, reference) in REF.items():
        bg, intervals, shift, jump, tail = tov(crust, mu, core, rhoc)
        target = [mass, radius, mcore, rcore]
        rows = []
        for subdivisions, cutoff in [(1,crust[0,1]),(2,crust[0,1]),(4,crust[0,1]),(8,crust[0,1]),(8,crust[20,1])]:
            f,nodes = frequencies(intervals, shift, subdivisions, cutoff)
            rows.append(dict(subdivisions=subdivisions, pmin_cgs=float(cutoff), Hz=f.tolist(),
                             relative_to_SA_cowling=(f/reference-1).tolist(), nodes=nodes))
        out["models"][label] = dict(bg_M_R_Mcore_Rcore=bg, relative_to_Table1=(np.array(bg)/target-1).tolist(),
                                   reference_Cowling_Hz=reference, core_plus_over_crust_density_minus_one=jump,
                                   extrapolated_surface_thickness_km=tail, rows=rows)
        # Same unmodified sources and splice pressure, compare alternatives in log space.
        variants = {}
        for kind in ("pchip_log", "cubic_log"):
            b, regions, offset, dj, _ = tov(crust,mu,core,rhoc,core_interpolation=kind)
            f, counts = frequencies(regions,offset,8,crust[0,1])
            variants[kind] = dict(bg_M_R_Mcore_Rcore=b, relative_to_Table1=(np.array(b)/target-1).tolist(),
                                  Hz=f.tolist(), relative_to_SA_cowling=(f/reference-1).tolist(),
                                  nodes=counts, core_plus_over_crust_density_minus_one=dj)
        out["models"][label]["log_interpolation_sensitivity"] = variants
    print(json.dumps(out, ensure_ascii=False, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
