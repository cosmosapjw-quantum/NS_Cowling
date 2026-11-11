"""Local LA11 verification runner (research only, M1). Synthetic regular-center fixture.

zeta := omega^2 is the declared complex spectral parameter (NOT metric lambda).
Native/Python source evaluate real omega only; complex zeta here is a FORMAL continuation of the
source formulas, executed in Python by this runner, not by the native code.
Usage: PYTHONPATH=<alias dir>:<repo root> python run_la11_local_validation.py OUTDIR
"""
from __future__ import annotations
import csv, json, math, sys
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from research.maxwell_mode_identity.analytic_matching import (
    interface_matching_form, implicit_interface_determinant, transfer_matching_determinant,
    dimensionless_interpolation_transfer, transfer_condition_number_diagnostic)

C = 299792458.0
R0, RT, RS = 60.0, 4200.0, 7200.0
CHI, H0 = 0.37, 1.2e35
AN, BL = 1.0e-9, 2.0e-9          # nu = AN r^2, lambda = BL r^2 : regular center
KAPPA = 1.15                     # h_inner/h_outer


def nu(r): return 0.08 + AN * r * r
def lam(r): return BL * r * r
def dnu(r): return 2 * AN * r
def cj(z): return {"real": float(np.real(z)), "imag": float(np.imag(z)), "abs": float(abs(z))}


def A_of(zeta, r): return zeta * (r / C) ** 2 * math.exp(lam(r) - 2 * nu(r))


def M(r, zeta):
    a = A_of(zeta, r)
    return np.array([[dnu(r) / CHI, a / CHI - 6 * math.exp(lam(r))],
                     [-math.exp(lam(r)) / r ** 2, 2 * dnu(r)]], dtype=complex)


def center_vec(r0=R0):   # native cowling_center_state, ell=2, amplitude=+1
    return np.array([r0 ** 3, -r0 ** 2 / 2], dtype=complex)


def surf_vec(zeta, R=RS):  # native surface line, b=[R nu', A-like], z=[W/R^3,V/R^2] orthogonal-bilinear line
    b1 = R * dnu(R); b2 = zeta * (R / C) ** 2 * math.exp(lam(R) - 2 * nu(R))
    return np.array([-b2 / R ** 2, b1 / R ** 3], dtype=complex)


def integ(y0, ra, rb, zeta, rtol, G=None, Mfun=None):
    f = Mfun or (lambda r: M(r, zeta))
    s = solve_ivp(lambda r, y: f(r) @ y, (ra, rb), np.asarray(y0, complex), method="DOP853",
                  rtol=rtol, atol=1e-30, dense_output=True)
    assert s.success
    return s


def graph_T(zeta, theta):
    A = A_of(zeta, RT)
    f = interface_matching_form(theta, KAPPA, A, dnu(RT))
    return f


def D_graph(zeta, theta=0.0, rtol=1e-11, r0=R0, rm=None, parts=False):
    """Raw bilinear D at match radius rm (default just outside interface) using graph T."""
    f = graph_T(zeta, theta)
    if f.T is None: raise ArithmeticError("no graph transfer")
    sc = integ(center_vec(r0), r0, RT, zeta, rtol)
    yi = sc.y[:, -1]; yo = f.T @ yi
    rm = RT if rm is None else rm
    ss = integ(surf_vec(zeta), RS, RT, zeta, rtol)
    ysO = ss.y[:, -1]
    if rm == RT:
        return complex(np.linalg.det(np.column_stack((yo, ysO))))
    so = integ(yo, RT, rm, zeta, rtol)
    sso = integ(surf_vec(zeta), RS, rm, zeta, rtol)
    return complex(np.linalg.det(np.column_stack((so.y[:, -1], sso.y[:, -1]))))


def E_implicit(zeta, theta, rtol=1e-11, r0=R0):
    f = graph_T(zeta, theta)
    if f.C_inner is None: raise ArithmeticError("no implicit blocks")
    yi = integ(center_vec(r0), r0, RT, zeta, rtol).y[:, -1]
    yo = integ(surf_vec(zeta), RS, RT, zeta, rtol).y[:, -1]
    return complex(implicit_interface_determinant(f, yi, yo)), f


def dump(path, obj):
    with open(path, "w") as fh: json.dump(obj, fh, indent=2, allow_nan=False)


def winding(fun, center, rad, n=720):
    th = np.linspace(0, 2 * np.pi, n + 1)
    v = np.array([fun(center + rad * np.exp(1j * t)) for t in th])
    ph = np.unwrap(np.angle(v))
    return (ph[-1] - ph[0]) / (2 * np.pi), float(np.min(np.abs(v)))


def main(out):
    conv = []
    # ---------------- S1: symbolic interface identities
    th, ka, A, nup, u1, u2, v1, v2 = sp.symbols("theta kappa A nu_prime u1 u2 v1 v2")
    T = sp.Matrix([[1 + th * (ka - 1), th * (ka - 1) * A / nup],
                   [(1 - th) * (ka - 1) * nup / A, 1 + (1 - th) * (ka - 1)]])
    Ci = sp.Matrix([[-ka * nup, -ka * A], [-(1 - th) * nup, th * A]])
    Co = sp.Matrix([[nup, A], [(1 - th) * nup, -th * A]])
    u, v = sp.Matrix([u1, u2]), sp.Matrix([v1, v2])
    sym = {
        "Co_T_plus_Ci": str(sp.simplify(Co * T + Ci)),
        "det_Ci_minus(-kappa*A*nu')": str(sp.simplify(Ci.det() + ka * A * nup)),
        "det_Co_minus(-A*nu')": str(sp.simplify(Co.det() + A * nup)),
        "det_T_minus_kappa": str(sp.simplify(T.det() - ka)),
        "E_imp_minus_A_nu_prime_det_TuV": str(sp.simplify(sp.Matrix.hstack(Ci * u, Co * v).det()
                                                          - A * nup * sp.Matrix.hstack(T * u, v).det())),
        "T21": str(sp.simplify(T[1, 0])),
    }
    # A=0 ranks (generic theta,kappa symbols; theta<1, kappa!=1)
    Ci0, Co0 = Ci.subs(A, 0), Co.subs(A, 0)
    sym["rank_Co_at_A0_generic"] = int(Co0.rank())
    sym["rank_stacked_[Ci Co]_at_A0_generic"] = int(sp.Matrix.hstack(Ci0, Co0).rank())
    sym["det_Ci_at_A0"] = str(sp.simplify(Ci0.det())); sym["det_Co_at_A0"] = str(sp.simplify(Co0.det()))
    # frame-level gauge identities
    r_, Gs = sp.symbols("r"), None
    g = sp.Function("g")(r_); h2 = sp.Function("h")(r_)
    Gm = sp.Matrix([[sp.exp(g), 0], [0, sp.exp(h2)]])
    Mm = sp.Matrix(2, 2, sp.symbols("m11 m12 m21 m22"))
    Mz = Gm.inv() * Mm * Gm - Gm.inv() * Gm.diff(r_)
    sym["tr_Mz_minus(tr_My-d_r log det G)"] = str(sp.simplify(Mz.trace() - (Mm.trace() - sp.diff(sp.log(Gm.det()), r_))))
    dump(f"{out}/symbolic_identities.json", sym)

    # ---------------- S2: native interface transcription vs research forms
    rng = np.random.default_rng(11)
    nat = []
    for _ in range(6):
        zr = rng.uniform(1e7, 1e8); A_ = A_of(zr, RT); n_ = dnu(RT)
        W, V = rng.normal(size=2) * np.array([RT ** 3, RT ** 2])
        Qin = A_ * V + n_ * W
        # slow: w_out=w_in, v_out=((h_in/h_out) q_in - dnu w_out)/a
        slow = np.array([W, (KAPPA * Qin - n_ * W) / A_])
        # rapid: w_out=w_in+(q_out-q_in)/dnu ; v_out=(q_out-dnu w_out)/a
        qo = KAPPA * Qin; wr = W + (qo - Qin) / n_; rapid = np.array([wr, (qo - n_ * wr) / A_])
        y = np.array([W, V])
        ts = interface_matching_form(0.0, KAPPA, A_, n_).T @ y
        tr_ = interface_matching_form(1.0, KAPPA, A_, n_).T @ y
        nat.append({"slow_rel_diff_theta0": float(np.max(np.abs(ts - slow)) / np.max(np.abs(slow))),
                    "rapid_rel_diff_theta1": float(np.max(np.abs(tr_ - rapid)) / np.max(np.abs(rapid)))})
    nat_max = max(max(d.values()) for d in nat)

    # ---------------- S3: holomorphy (Cauchy-Riemann) raw vs norm-normalized
    z0 = 3e7 + 2e7j; hh = 1e3
    def cr(fun):
        dx = (fun(z0 + hh) - fun(z0 - hh)) / (2 * hh)
        dy = (fun(z0 + 1j * hh) - fun(z0 - 1j * hh)) / (2 * hh)
        return abs(dy - 1j * dx) / max(abs(dx), 1e-300)
    def Draw(z): return D_graph(z, 0.5, 1e-12)
    def Dnorm(z):
        f = graph_T(z, 0.5)
        yi = integ(center_vec(), R0, RT, z, 1e-12).y[:, -1]; yo = f.T @ yi
        ys = integ(surf_vec(z), RS, RT, z, 1e-12).y[:, -1]
        return np.linalg.det(np.column_stack((yo / np.linalg.norm(yo), ys / np.linalg.norm(ys))))
    hol = {"zeta_point": cj(z0), "fd_step": hh,
           "CR_residual_raw_D": cr(Draw), "CR_residual_norm_normalized_D_NEGATIVE_CONTROL": cr(Dnorm)}
    # step refinement of CR residual for raw D
    for h_ in (1e4, 1e3, 1e2):
        dx = (Draw(z0 + h_) - Draw(z0 - h_)) / (2 * h_); dy = (Draw(z0 + 1j * h_) - Draw(z0 - 1j * h_)) / (2 * h_)
        conv.append(["CR_residual_raw_D", "fd_step", h_, float(abs(dy - 1j * dx) / abs(dx))])
    dump(f"{out}/characteristic_determinant_results.json", {"scope": "synthetic regular-center fixture; formal complex-zeta continuation of source formulas", "holomorphy": hol, "_filled_below": True})

    # ---------------- S4: basis and gauge cocycles at complex zeta
    z = 2.5e7 + 1.5e7j
    Dg = D_graph(z, 0.5)
    Ac = np.exp(1e-8 * z) ; As = 1 + 3e-9 * z   # holomorphic units on |zeta|<~3e8
    f = graph_T(z, 0.5)
    yi = integ(center_vec(), R0, RT, z, 1e-12).y[:, -1]; yo = f.T @ yi
    ys = integ(surf_vec(z), RS, RT, z, 1e-12).y[:, -1]
    D_basis = np.linalg.det(np.column_stack((yo * Ac, ys * As)))
    basis = {"basis_multiplier_Ac_As": cj(Ac * As), "D_tilde_over_D_minus_AcAs": float(abs(D_basis / Dg - Ac * As))}
    # state gauge y=G z, G=diag(exp(zeta r s1), exp(zeta r s2)) *(1+small off-diagonal) holomorphic invertible
    s1, s2, e12 = 1e-12, -3e-12, 2e-9
    def G(r, zz): return np.array([[np.exp(zz * r * s1), e12 * zz * r], [0, np.exp(zz * r * s2)]], complex)
    def Gp(r, zz): return np.array([[zz * s1 * np.exp(zz * r * s1), e12 * zz], [0, zz * s2 * np.exp(zz * r * s2)]], complex)
    def Mz(r): return np.linalg.solve(G(r, z), M(r, z) @ G(r, z) - Gp(r, z))
    tr_err = max(abs(np.trace(Mz(r)) - (np.trace(M(r, z)) - zz_d))
                 for r, zz_d in [(r, z * (s1 + s2)) for r in (100.0, 1000.0, 4000.0, 7000.0)])
    # state-gauge determinant relation on a smooth layer: z-frames integrated with Mz, mapped back by G
    zc0 = np.linalg.solve(G(R0, z), center_vec())
    zs0 = np.linalg.solve(G(RS, z), surf_vec(z))
    rm = 3000.0
    zc = integ(zc0, R0, rm, z, 1e-12, Mfun=Mz).y[:, -1]
    zs = integ(zs0, RS, rm, z, 1e-12, Mfun=Mz).y[:, -1]
    yc_m = integ(center_vec(), R0, rm, z, 1e-12).y[:, -1]; ys_m = integ(surf_vec(z), RS, rm, z, 1e-12).y[:, -1]
    Dy = np.linalg.det(np.column_stack((yc_m, ys_m))); Dz = np.linalg.det(np.column_stack((zc, zs)))
    gauge = {"trace_cocycle_max_abs_error": float(tr_err),
             "Dy_over_(detG_at_match*Dz)_minus_1": float(abs(Dy / (np.linalg.det(G(rm, z)) * Dz) - 1)),
             "note": "z-frames started from G^-1 y at the two endpoints; y-frames mapped by G are identical solutions, so Dy=det(G(rm))Dz"}
    # interface gauge T_z = G_o^-1 T G_i
    Gi, Go = G(RT, z), G(RT, z) @ np.array([[1.1, 0.2], [0, 0.9]])
    Tz = np.linalg.solve(Go, f.T @ Gi)
    gauge["interface_gauge_identity_max_abs_error"] = float(np.max(np.abs(Go @ Tz - f.T @ Gi)))
    # match-radius factor across smooth layer and interface (retain det T)
    def dtr(ra, rb): return np.trapezoid([np.trace(M(r, z)) for r in np.linspace(ra, rb, 40001)], np.linspace(ra, rb, 40001))
    rm1, rm2 = 5000.0, 6500.0
    D1, D2 = D_graph(z, 0.5, 1e-12, rm=rm1), D_graph(z, 0.5, 1e-12, rm=rm2)
    pred = np.exp(dtr(rm1, rm2))
    # D(rm)=det(yc, ys); yc'=M yc ; ys'=M ys => dD/dr=tr(M) D
    radius = {"D(rm2)/D(rm1)": cj(D2 / D1), "exp_int_trM": cj(pred), "relative_error": float(abs(D2 / D1 / pred - 1))}
    Dm_in = D_graph(z, 0.5, 1e-12, rm=RT)  # at interface outer side
    # D at inner side rm=RT^- : det(yc(RT^-), ys_in)
    ys_in = np.linalg.solve(f.T, ys)
    D_inner = np.linalg.det(np.column_stack((yi, ys_in)))
    radius["interface_D_outer/D_inner"] = cj(Dm_in / D_inner)
    radius["det_T"] = cj(np.linalg.det(f.T))
    radius["interface_factor_relative_error"] = float(abs(Dm_in / D_inner / np.linalg.det(f.T) - 1))
    dump(f"{out}/basis_gauge_cocycle_results.json", {"scope": "synthetic, complex zeta", "basis": basis, "gauge": gauge, "match_radius_and_interface": radius,
         "exterior_volume_note": "n=2 frames of dimension p=1: exterior-power/Grassmann chart cocycle is the scalar frame multiplier already counted in basis factors; no separate Grassmann computation was run (NOT_RUN)"})
    conv.append(["gauge_trace_cocycle_error", "zeta", 1, float(tr_err)])

    # ---------------- S5: interface chart singularity
    chart = {"scope": "algebraic family; theta is NOT a physical rate", "cases": []}
    for theta in (0.0, 0.5, 0.9, 1.0):
        row = {"theta": theta}
        ratios = []
        for zr in (1e8, 1e6, 1e4, 1e2):
            fm = interface_matching_form(theta, KAPPA, A_of(zr, RT), dnu(RT))
            if fm.T is not None:
                ratios.append({"zeta": zr, "T21_abs": float(abs(fm.T[1, 0])), "det_T": cj(fm.determinant),
                               "implicit_over_graph_factor": cj(fm.implicit_to_transfer_factor)})
        row["graph_samples"] = ratios
        fm0 = interface_matching_form(theta, KAPPA, 0.0, dnu(RT))
        row["at_A_equals_0"] = {"kind": fm0.kind,
            "rank_Co": None if fm0.C_outer is None else int(np.linalg.matrix_rank(fm0.C_outer)),
            "rank_stacked_row_space": None if fm0.C_outer is None else int(np.linalg.matrix_rank(np.hstack((fm0.C_inner, fm0.C_outer))))}
        chart["cases"].append(row)
    # numeric identity E_imp = A nu' det([T u, v]) at complex A
    ident = []
    for theta in (0.0, 0.3, 0.7):
        Ev, fm = E_implicit(2e7 + 1e7j, theta)
        yi_ = integ(center_vec(), R0, RT, 2e7 + 1e7j, 1e-12).y[:, -1]
        yo_ = integ(surf_vec(2e7 + 1e7j), RS, RT, 2e7 + 1e7j, 1e-12).y[:, -1]
        Dg_ = transfer_matching_determinant(fm.T, yi_, yo_)
        ident.append({"theta": theta, "E_imp": cj(Ev), "A_nu_det_TuV": cj(fm.A * fm.nu_prime * Dg_),
                      "relative_error": float(abs(Ev - fm.A * fm.nu_prime * Dg_) / abs(Ev))})
    chart["implicit_vs_graph_identity"] = ident
    # theta<1 low-frequency: E_imp finite & nonzero, D_graph blows up like 1/zeta
    low = []
    for zr in (1e6, 1e4, 1e2, 1.0, 1e-2):
        Ev, _ = E_implicit(zr, 0.5); Dgv = D_graph(zr, 0.5, 1e-12)
        low.append({"zeta": zr, "E_imp": cj(Ev), "D_graph": cj(Dgv), "abs_D_graph_times_zeta": float(abs(Dgv) * zr)})
        conv.append(["low_zeta_|D_graph|*zeta", "theta=0.5", zr, float(abs(Dgv) * zr)])
    chart["low_frequency_scan_theta_0.5"] = low
    # at zeta=0 exactly: E_imp evaluated; graph must refuse
    Ev0, _ = E_implicit(0.0, 0.5)
    try:
        D_graph(0.0, 0.5); g0 = "UNEXPECTEDLY_EVALUATED"
    except ArithmeticError as e:
        g0 = f"REFUSED: {e}"
    chart["zeta_zero"] = {"E_imp": cj(Ev0), "graph_D": g0}
    # condition number scaling
    xs, cs = [], []
    for zr in (1e8, 1e7, 1e6, 1e5):
        fm = interface_matching_form(0.5, KAPPA, A_of(zr, RT), dnu(RT))
        cs.append(transfer_condition_number_diagnostic(fm, RT)); xs.append(A_of(zr, RT) / (dnu(RT) * RT))
    sl = np.polyfit(np.log(xs), np.log(cs), 1)[0]
    chart["cond2_That_loglog_slope_vs_x"] = float(sl)
    chart["cond2_samples"] = [{"x": float(a), "cond2": float(b)} for a, b in zip(xs, cs)]
    chart["kappa_1"] = {"T_is_identity": bool(np.array_equal(interface_matching_form(0.5, 1.0, 0.0, dnu(RT)).T, np.eye(2)))}
    chart["native_interface_transcription_max_rel_diff_theta0_theta1"] = nat_max
    chart["native_A_zero_behavior"] = "native material_interface_transfer/rapid_interface_transfer return NS_INVALID_INPUT when a<=0: no implicit fallback exists in native code"
    dump(f"{out}/interface_chart_singularity_results.json", chart)

    # ---------------- S6: center frame r0 refinement (Frobenius truncation) and contour winding
    cen = []
    zr = 5.7e7
    ref = D_graph(zr, 0.5, 1e-12, r0=7.5)
    for r0 in (120.0, 60.0, 30.0, 15.0):
        d = D_graph(zr, 0.5, 1e-12, r0=r0)
        rel = abs(d / ref - 1); cen.append({"r0_m": r0, "D": cj(d), "rel_diff_vs_r0_7.5": float(rel)}); conv.append(["D_vs_center_start_r0", "ref_r0=7.5", r0, float(rel)])
    # winding negative controls
    cz = 0.0; rad = 1.2e8
    w_imp, m_imp = winding(lambda q: E_implicit(q, 0.5, 1e-10)[0], cz, rad, 360)
    w_gr, m_gr = winding(lambda q: D_graph(q, 0.5, 1e-10), cz, rad, 360)
    zer = 3e7 + 0j
    w_imp_mult, _ = winding(lambda q: E_implicit(q, 0.5, 1e-10)[0] * (q - zer), cz, rad, 360)
    wind = {"contour": {"center": 0.0, "radius_zeta": rad}, "winding_E_imp": w_imp, "min_abs_E_imp": m_imp,
            "winding_D_graph": w_gr, "min_abs_D_graph": m_gr,
            "winding_difference_graph_minus_implicit": w_gr - w_imp,
            "negative_control_multiplier_zero_inside_contour_changes_winding_by": w_imp_mult - w_imp}
    dump(f"{out}/_winding_tmp.json", wind)
    dump(f"{out}/_center_tmp.json", cen)

    cd = json.load(open(f"{out}/characteristic_determinant_results.json")); cd.pop("_filled_below", None)
    cd["center_start_refinement"] = cen
    cd["winding_numbers_synthetic"] = wind
    dump(f"{out}/characteristic_determinant_results.json", cd)
    import os; os.remove(f"{out}/_winding_tmp.json"); os.remove(f"{out}/_center_tmp.json")
    with open(f"{out}/convergence_matrix.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["metric", "case", "parameter", "value"]); w.writerows(conv)
    print("done")


if __name__ == "__main__":
    main(sys.argv[1])
