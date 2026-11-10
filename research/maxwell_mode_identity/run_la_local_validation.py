"""Local LA2-LA9 synthetic validation runner (research only, M1).

Synthetic analytic two-phase fixture; NOT a stellar model, NOT source-backed.
Usage: PYTHONPATH=<dir containing mode_identity alias> python run_la_local_validation.py OUTDIR
"""
from __future__ import annotations
import csv, json, math, sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from mode_identity.interface_transfer import interface_map
from mode_identity.weighted_wronskian import (
    weighted_wronskian, surface_boundary_basis_wv, two_sided_matching_concomitant)
from mode_identity.compensated_abel import (
    interface_multiplier, compensate_concomitant, integrated_trace_first_drift,
    integrated_closure_drift)
from mode_identity.diagnostics import PhaseProfile, ModeProfile, diagnose_mode

C = 299792458.0
R0, RT, RS = 1200.0, 4200.0, 7200.0
NUP, NU0, H0 = 2.0e-6, 0.08, 1.2e35
ELL = 2


def nu(r): return NU0 + NUP * (r - R0)
def lam(r): return 0.11 + 1.5e-6 * (r - R0)


class Fix:
    def __init__(self, alpha=1.15, chi_i=0.37, chi_o=0.37, chi_eq_i=None, chi_eq_o=None):
        self.alpha, self.chi_i, self.chi_o = alpha, chi_i, chi_o
        self.ceq_i = chi_i if chi_eq_i is None else chi_eq_i
        self.ceq_o = chi_o if chi_eq_o is None else chi_eq_o
        self.h_i_rt = H0 * math.exp(-(1 + 1 / self.ceq_i) * (nu(RT) - NU0))
        self.h_o_rt = self.h_i_rt / alpha

    def h(self, r, side):
        if side == "i":
            return H0 * math.exp(-(1 + 1 / self.ceq_i) * (nu(r) - NU0))
        return self.h_o_rt * math.exp(-(1 + 1 / self.ceq_o) * (nu(r) - nu(RT)))

    def chi(self, side): return self.chi_i if side == "i" else self.chi_o

    def M(self, r, omega, side):
        a = (omega * r / C) ** 2 * math.exp(lam(r) - 2 * nu(r))
        chi = self.chi(side)
        return np.array([[NUP / chi, a / chi - ELL * (ELL + 1) * math.exp(lam(r))],
                         [-math.exp(lam(r)) / r ** 2, 2 * NUP]], dtype=complex)

    def A(self, omega):
        return (omega * RT / C) ** 2 * math.exp(lam(RT) - 2 * nu(RT))

    def T(self, conv, omega):
        return interface_map(conv, self.alpha, float(np.real(self.A(float(np.real(omega))))), NUP)


def integ(fix, side, y0, r_a, r_b, omega, rtol, atol_scale=1e-14, t_eval=None, dense=False):
    y0 = np.asarray(y0, dtype=complex)
    return solve_ivp(lambda r, y: fix.M(r, omega, side) @ y, (r_a, r_b), y0,
                     method="DOP853", rtol=rtol,
                     atol=atol_scale * max(np.max(np.abs(y0)), 1e-300) * np.ones(2) * 1e-3,
                     t_eval=t_eval, dense_output=dense)


def full_pass(fix, ycenter, omega, conv, rtol, direction="out"):
    """Return dense solutions [(side, sol, lo, hi)] for center-outward or surface-inward."""
    if direction == "out":
        s1 = integ(fix, "i", ycenter, R0, RT, omega, rtol, dense=True)
        yo = fix.T(conv, omega).matrix @ s1.y[:, -1]
        s2 = integ(fix, "o", yo, RT, RS, omega, rtol, dense=True)
        return s1, s2, s1.y[:, -1], yo
    ys = surface_boundary_basis_wv(RS, NUP, float(np.real(omega)), nu(RS), lam(RS)).astype(complex)
    s2 = integ(fix, "o", ys, RS, RT, omega, rtol, dense=True)
    y_in = np.linalg.solve(fix.T(conv, omega).matrix, s2.y[:, -1])
    s1 = integ(fix, "i", y_in, RT, R0, omega, rtol, dense=True)
    return s1, s2, y_in, s2.y[:, -1]


YC = np.array([R0 ** 3, 0.2 * R0 ** 2], dtype=complex)  # synthetic center line
MATCH_RADII = [2000.0, 3000.0, 4000.0, 5200.0, 6200.0]


def E_at(fix, omega, conv, rtol, radii=MATCH_RADII):
    s1, s2, _, _ = full_pass(fix, YC, omega, conv, rtol, "out")
    t1, t2, _, _ = full_pass(fix, YC, omega, conv, rtol, "in")
    out = []
    for rm in radii:
        yc = s1.sol(rm) if rm <= RT else s2.sol(rm)
        ys = t1.sol(rm) if rm <= RT else t2.sol(rm)
        side = "i" if rm <= RT else "o"
        h = fix.h(rm, side)
        e = two_sided_matching_concomitant(yc, ys, h, nu(rm))
        out.append({"r_match_m": rm, "side": side, "E": complex(e), "norm_center_col": float(np.linalg.norm(yc)),
                    "norm_surface_col": float(np.linalg.norm(ys))})
    return out


def cj(z): return {"real": float(np.real(z)), "imag": float(np.imag(z)), "abs": float(abs(z))}


def spread(vals):
    v = np.array(vals); return float(np.max(np.abs(v - v[0])) / max(np.max(np.abs(v)), 1e-300))


def dump(path, obj):
    with open(path, "w") as f:
        json.dump(obj, f, indent=2, allow_nan=False)


def main(out):
    res, conv_rows = {}, []
    # ---- LA3/weighted wronskian: smooth-phase invariance, tolerance refinement, real + complex omega
    ww = {"scope": "synthetic", "cases": []}
    rng = np.random.default_rng(20261111)
    for tag, omega in (("real_omega", 2 * np.pi * 1200.0), ("complex_omega", 2 * np.pi * 1200.0 + 300j)):
        fix = Fix()
        y1, y2 = rng.normal(size=2) * np.array([R0 ** 3, R0 ** 2]), rng.normal(size=2) * np.array([R0 ** 3, R0 ** 2])
        for rtol in (1e-6, 1e-8, 1e-10, 1e-12):
            rr = np.linspace(R0, RT, 41)
            a, b = integ(fix, "i", y1, R0, RT, omega, rtol, t_eval=rr), integ(fix, "i", y2, R0, RT, omega, rtol, t_eval=rr)
            om = np.array([weighted_wronskian(a.y[:, k], b.y[:, k], fix.h(r, "i"), nu(r)) for k, r in enumerate(rr)], dtype=complex)
            d = float(np.max(np.abs(om - om[0])) / abs(om[0]))
            ww["cases"].append({"case": tag, "rtol": rtol, "max_relative_drift_core": d})
            conv_rows.append(["weighted_wronskian_core_drift", tag, rtol, d])
    # negative control: chi_ad != chi_eq must drift
    fix = Fix(chi_i=0.37, chi_eq_i=0.5)
    y1, y2 = np.array([R0**3, 0.3*R0**2], complex), np.array([0.5*R0**3, -0.2*R0**2], complex)
    rr = np.linspace(R0, RT, 41); om_ = 2*np.pi*1200.0
    a, b = integ(fix, "i", y1, R0, RT, om_, 1e-12, t_eval=rr), integ(fix, "i", y2, R0, RT, om_, 1e-12, t_eval=rr)
    om = np.array([weighted_wronskian(a.y[:, k], b.y[:, k], fix.h(r, "i"), nu(r)) for k, r in enumerate(rr)])
    ww["negative_control_chi_ad_ne_chi_eq_uncompensated_drift"] = float(abs(om[-1] - om[0]) / abs(om[0]))
    dump(f"{out}/weighted_wronskian_results.json", ww)

    # ---- LA4 two-sided matching at multiple radii; compare to surface shooting residual
    tsm = {"scope": "synthetic center line YC; not source-backed", "cases": []}
    for conv in ("slow", "rapid"):
        for tag, omega in (("real", 2 * np.pi * 1200.0), ("complex", 2 * np.pi * 1200.0 + 300j)):
            fix = Fix()
            for rtol in (1e-8, 1e-10, 1e-12):
                rows = E_at(fix, omega, conv, rtol)
                sp = spread([r["E"] for r in rows])
                s1, s2, _, _ = full_pass(fix, YC, omega, conv, rtol, "out")
                yS = s2.y[:, -1]
                b = surface_boundary_basis_wv(RS, NUP, float(np.real(omega)), nu(RS), lam(RS))
                resid = b[0] * 0 + yS[0] * (RS * NUP) / RS ** 3 + yS[1] * ((float(np.real(omega)) * RS / C) ** 2 * math.exp(lam(RS) - 2 * nu(RS))) / RS ** 2
                ratio = complex(resid) * fix.h(RS, "o") * math.exp(-nu(RS))
                e_surf = complex(two_sided_matching_concomitant(yS, b, fix.h(RS, "o"), nu(RS)))
                tsm["cases"].append({"conversion": conv, "omega": tag, "rtol": rtol, "relative_spread_across_radii": sp,
                    "E_by_radius": [{**{k: v for k, v in r.items() if k != "E"}, "E": cj(r["E"])} for r in rows],
                    "E_surface_vs_weighted_shooting_residual": {"E_surface": cj(e_surf), "h_exp_minus_nu_times_residual": cj(ratio),
                        "relative_difference": float(abs(e_surf - ratio) / max(abs(e_surf), 1e-300))},
                    "column_scale_note": "norms of both columns retained per radius; E is raw (no normalization)"})
                conv_rows.append(["two_sided_spread", f"{conv}_{tag}", rtol, sp])
    dump(f"{out}/two_sided_matching_results.json", tsm)

    # ---- LA5 zero-jump limit: alpha=1, one-sided states must coincide; compare to single smooth integration
    zj = {"scope": "synthetic", "cases": []}
    for conv in ("slow", "rapid"):
        fix = Fix(alpha=1.0)
        omega = 2 * np.pi * 1200.0
        T = fix.T(conv, omega).matrix
        s1, s2, yi, yo = full_pass(fix, YC, omega, conv, 1e-12, "out")
        # independent smooth single-phase reference: one integration over [R0,RS] with phase-i coefficients
        # (chi_o==chi_i and h,nu continuous at alpha=1, so no interface exists)
        dsol = integ(fix, "i", YC, R0, RS, omega, 1e-12, dense=True)
        ysurf = surface_boundary_basis_wv(RS, NUP, float(np.real(omega)), nu(RS), lam(RS)).astype(complex)
        e_direct = complex(two_sided_matching_concomitant(dsol.y[:, -1], ysurf, fix.h(RS, "o"), nu(RS)))
        e_two = complex(two_sided_matching_concomitant(s2.y[:, -1], ysurf, fix.h(RS, "o"), nu(RS)))
        rows = E_at(fix, omega, conv, 1e-12)
        zj["cases"].append({"conversion": conv, "T_minus_identity_max_abs": float(np.max(np.abs(T - np.eye(2)))),
            "one_sided_states_inner": [cj(v) for v in yi], "one_sided_states_outer": [cj(v) for v in yo],
            "max_abs_one_sided_difference": float(np.max(np.abs(yo - yi))),
            "one_sided_states_coincide": bool(np.max(np.abs(yo - yi)) <= 1e-12 * np.max(np.abs(yi))),
            "two_sided_relative_spread": spread([r["E"] for r in rows]),
            "E_surface_interface_pipeline": cj(e_two), "E_surface_single_smooth_phase_reference": cj(e_direct),
            "pipeline_vs_smooth_reference_relative_diff": float(abs(e_two - e_direct) / max(abs(e_direct), 1e-300))})
    dump(f"{out}/zero_jump_limit_results.json", zj)
    zj_pass = all(c["one_sided_states_coincide"] and c["T_minus_identity_max_abs"] == 0.0 for c in zj["cases"])

    # ---- LA6 finite-jump continuation (only if LA5 passed)
    if zj_pass:
        fj = {"scope": "synthetic; branch tracked by root continuity, never by frequency ordering",
              "LA5_gate": "PASSED", "chains": []}
        for conv in ("slow", "rapid"):
            def E_of(w, alpha, conv=conv):
                f = Fix(alpha=alpha)
                return float(np.real(E_at(f, w, conv, 1e-11, [3000.0])[0]["E"]))
            ws = np.linspace(2 * np.pi * 300.0, 2 * np.pi * 4000.0, 400)
            vals = [E_of(w, 1.0) for w in ws]
            roots = [brentq(lambda w: E_of(w, 1.0), ws[k], ws[k + 1], xtol=1e-9) for k in range(len(ws) - 1)
                     if vals[k] * vals[k + 1] < 0]
            chain = {"conversion": conv, "alpha1_roots_rad_s_found_in_scan": roots, "continuations": []}
            alphas = np.linspace(1.0, 1.3, 7)
            for r0 in roots[:3]:
                w, fwd, status = r0, [], "OK"
                for al in alphas[1:]:
                    step = max(1e-3 * w, 1.0)
                    try:
                        w = brentq(lambda x: E_of(x, al), w - 40 * step, w + 40 * step, xtol=1e-9)
                        fwd.append({"alpha": float(al), "root_rad_s": w})
                    except ValueError:
                        status = "BRACKET_LOST_FORWARD"; break
                rev = []
                if status == "OK":
                    for al in alphas[-2::-1]:
                        step = max(1e-3 * w, 1.0)
                        try:
                            w = brentq(lambda x: E_of(x, al), w - 40 * step, w + 40 * step, xtol=1e-9)
                            rev.append({"alpha": float(al), "root_rad_s": w})
                        except ValueError:
                            status = "BRACKET_LOST_REVERSE"; break
                chain["continuations"].append({"start_root_rad_s": r0, "forward": fwd, "reverse": rev, "status": status,
                    "round_trip_root_error_rad_s": (abs(rev[-1]["root_rad_s"] - r0) if status == "OK" and rev else None),
                    "physical_label": "NONE_ASSIGNED"})
            fj["chains"].append(chain)
        dump(f"{out}/finite_jump_continuation_results.json", fj)
    else:
        dump(f"{out}/finite_jump_continuation_results.json", {"status": "NOT_RUN", "reason": "LA5 did not pass"})

    # ---- LA7 cross validation: independent fixed-step RK4 vs DOP853; native comparison NOT_RUN
    def rk4(fix, side, y0, ra, rb, omega, n):
        y = np.array(y0, complex); h = (rb - ra) / n; r = ra
        for _ in range(n):
            f = lambda rr, yy: fix.M(rr, omega, side) @ yy
            k1 = f(r, y); k2 = f(r + h / 2, y + h / 2 * k1); k3 = f(r + h / 2, y + h / 2 * k2); k4 = f(r + h, y + h * k3)
            y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4); r += h
        return y
    fix = Fix(); omega = 2 * np.pi * 1200.0
    ref = integ(fix, "i", YC, R0, RT, omega, 1e-13).y[:, -1]
    cv = {"scope": "Python-internal only: DOP853 vs independent RK4; native Fortran integration NOT_RUN", "native_python_status": "NOT_RUN", "rk4_vs_dop853": []}
    for n in (100, 200, 400, 800, 1600):
        y = rk4(fix, "i", YC, R0, RT, omega, n)
        e = float(np.linalg.norm(y - ref) / np.linalg.norm(ref))
        cv["rk4_vs_dop853"].append({"steps": n, "relative_error": e}); conv_rows.append(["rk4_vs_dop853_core", "real", n, e])
    # RHS transcription check: Fortran cowling_rhs_point formulas transcribed independently
    pts = []
    rngp = np.random.default_rng(1)
    for _ in range(5):
        r = rngp.uniform(1200, 7000); w, v = rngp.normal(size=2); chi = rngp.uniform(0.1, 0.9)
        k = omega / C; term = (k * r) ** 2 * math.exp(lam(r) - 2 * nu(r)) * v; q = term + NUP * w
        f_native = np.array([q / chi - 6 * math.exp(lam(r)) * v, 2 * NUP * v - math.exp(lam(r)) * w / r ** 2])
        f_mat = fix.M(r, omega, "i")[...] @ np.array([w, v])  # chi_i=0.37 -> compare with chi override
        fx = Fix(chi_i=chi); f_mat = fx.M(r, omega, "i") @ np.array([w, v])
        pts.append(float(np.max(np.abs(f_mat.real - f_native)) / np.max(np.abs(f_native))))
    cv["fortran_formula_transcription_vs_matrix_max_rel_diff"] = max(pts)
    cv["note"] = "transcription from ns_cowling.f90 lines read in LA1; compiled native binary was not executed"
    dump(f"{out}/cross_validation_results.json", cv)

    # ---- LA9 closure drift + trace-first, piecewise compensated invariant
    ci, ceq = 0.37, 0.5
    fix = Fix(chi_i=ci, chi_o=ci, chi_eq_i=ceq, chi_eq_o=ceq)
    omega = 2 * np.pi * 1200.0
    rr = np.linspace(R0, RT, 2001)
    y1, y2 = np.array([R0**3, 0.3*R0**2], complex), np.array([0.5*R0**3, -0.2*R0**2], complex)
    a, b = integ(fix, "i", y1, R0, RT, omega, 1e-12, t_eval=rr), integ(fix, "i", y2, R0, RT, omega, 1e-12, t_eval=rr)
    om = np.array([weighted_wronskian(a.y[:, k], b.y[:, k], fix.h(r, "i"), nu(r)) for k, r in enumerate(rr)])
    tr = np.array([np.trace(fix.M(r, omega, "i")).real for r in rr])
    dlogh = np.full(rr.size, -(1 + 1 / ceq) * NUP)
    nup = np.full(rr.size, NUP)
    g_trace = integrated_trace_first_drift(rr, tr, dlogh, nup)
    g_closure = integrated_closure_drift(rr, nup, np.full(rr.size, ci), np.full(rr.size, ceq))
    obs = math.log(abs(om[-1] / om[0]))
    cd = {"scope": "synthetic", "chi_ad": ci, "chi_eq": ceq,
          "source_precondition_tr_M_eq_nu_prime_times_2_plus_inv_chi_ad": float(np.max(np.abs(tr - NUP * (2 + 1 / ci)))),
          "source_precondition_dlogh": "h'/h=-(1+1/chi_eq)nu' by construction of fixture",
          "integral_Gamma_trace_first": g_trace, "integral_closure_formula": g_closure,
          "observed_log_Omega_ratio": obs, "trace_first_abs_error": abs(g_trace - obs),
          "closure_formula_abs_error": abs(g_closure - obs),
          "native_actual_system_note": "native/Python RHS are 2x2 with single chi and no composition variable (LA1); reduction to chi_ad/chi_eq is NOT used for actual star, only synthetic"}
    dump(f"{out}/closure_drift_integral_results.json", cd)
    conv_rows.append(["trace_first_drift_abs_error", "core", 2001, cd["trace_first_abs_error"]])

    # piecewise: core drift + slow/rapid interface + envelope drift
    pw = {"scope": "synthetic", "cases": []}
    for conv in ("slow", "rapid"):
        fx = Fix(alpha=1.15, chi_i=ci, chi_o=ci, chi_eq_i=ceq, chi_eq_o=ceq)
        Ts = fx.T(conv, omega)
        cols = [np.array([R0**3, 0.3*R0**2], complex), np.array([0.5*R0**3, -0.2*R0**2], complex)]
        out_cols = []
        for y in cols:
            s1 = integ(fx, "i", y, R0, RT, omega, 1e-12)
            yo = Ts.matrix @ s1.y[:, -1]
            s2 = integ(fx, "o", yo, RT, RS, omega, 1e-12)
            out_cols.append((s1.y[:, -1], yo, s2.y[:, -1]))
        om0 = weighted_wronskian(cols[0], cols[1], fx.h(R0, "i"), nu(R0))
        om_ri = weighted_wronskian(out_cols[0][0], out_cols[1][0], fx.h(RT, "i"), nu(RT))
        om_ro = weighted_wronskian(out_cols[0][1], out_cols[1][1], fx.h(RT, "o"), nu(RT))
        om_s = weighted_wronskian(out_cols[0][2], out_cols[1][2], fx.h(RS, "o"), nu(RS))
        def drift(side, ra, rb):
            r = np.linspace(ra, rb, 2001); c = fx.chi(side)
            trr = np.array([np.trace(fx.M(x, omega, side)).real for x in r])
            ce_ = fx.ceq_i if side == "i" else fx.ceq_o
            return integrated_trace_first_drift(r, trr, np.full(r.size, -(1 + 1 / ce_) * NUP), np.full(r.size, NUP))
        g1, g2 = drift("i", R0, RT), drift("o", RT, RS)
        J = interface_multiplier(fx.h(RT, "i"), fx.h(RT, "o"), nu(RT), nu(RT), Ts.determinant)
        K_ref = om0
        K_surf = compensate_concomitant(om_s, g1 + g2, [J])
        K_nojac = compensate_concomitant(om_s, g1 + g2, [])
        K_double = compensate_concomitant(om_s, g1 + g2, [J, J])
        pw["cases"].append({"conversion": conv, "det_T": Ts.determinant, "J": cj(J),
            "observed_interface_ratio": cj(om_ro / om_ri),
            "K_surface_over_K_center_minus_1": cj(K_surf / K_ref - 1),
            "negative_control_omit_interface_factor_K_ratio_minus_1": cj(K_nojac / K_ref - 1),
            "negative_control_double_count_interface_factor_K_ratio_minus_1": cj(K_double / K_ref - 1),
            "uncompensated_Omega_ratio_minus_1": cj(om_s / om0 - 1)})
    # J != 1 case: synthetic NON-STANDARD map T=I with h jump alpha (NOT a physical interface law;
    # used only so omit/double-count negative controls are discriminating)
    fx = Fix(alpha=1.15, chi_i=ci, chi_o=ci, chi_eq_i=ceq, chi_eq_o=ceq)
    cols = [np.array([R0**3, 0.3*R0**2], complex), np.array([0.5*R0**3, -0.2*R0**2], complex)]
    fin = []
    for y in cols:
        s1 = integ(fx, "i", y, R0, RT, omega, 1e-12)
        s2 = integ(fx, "o", s1.y[:, -1], RT, RS, omega, 1e-12)
        fin.append(s2.y[:, -1])
    om0 = weighted_wronskian(cols[0], cols[1], fx.h(R0, "i"), nu(R0))
    om_s = weighted_wronskian(fin[0], fin[1], fx.h(RS, "o"), nu(RS))
    g1, g2 = drift("i", R0, RT), drift("o", RT, RS)
    J = interface_multiplier(fx.h(RT, "i"), fx.h(RT, "o"), nu(RT), nu(RT), 1.0)
    pw["cases"].append({"conversion": "SYNTHETIC_NONSTANDARD_T_IDENTITY_NOT_PHYSICAL", "det_T": 1.0, "J": cj(J),
        "K_surface_over_K_center_minus_1": cj(compensate_concomitant(om_s, g1 + g2, [J]) / om0 - 1),
        "negative_control_omit_interface_factor_K_ratio_minus_1": cj(compensate_concomitant(om_s, g1 + g2, []) / om0 - 1),
        "negative_control_double_count_interface_factor_K_ratio_minus_1": cj(compensate_concomitant(om_s, g1 + g2, [J, J]) / om0 - 1),
        "uncompensated_Omega_ratio_minus_1": cj(om_s / om0 - 1)})
    dump(f"{out}/piecewise_compensated_invariant_results.json", pw)

    # ---- complex interface jump diagnostics (strict JSON)
    rc, re_ = np.linspace(0.2, 1.0, 101), np.linspace(1.0, 2.0, 121)
    eps = 1e-14j
    core = PhaseProfile(rc, (rc ** 3 + 0j), 0.2 * rc ** 2 + 0j, np.full(rc.size, 1e35), np.full(rc.size, -0.2), np.full(rc.size, 0.1))
    env = PhaseProfile(re_, (1.0 + 0.1 * (re_ - 1)) + eps, 0.15 * re_ + 2 * eps, np.full(re_.size, 0.8e35), np.full(re_.size, -0.15), np.full(re_.size, 0.08))
    d = diagnose_mode(ModeProfile(core, env, 1800.0, ell=2, conversion="slow", model_id="SYNTH"))
    dump(f"{out}/complex_interface_jump_diagnostics.json", {"scope": "synthetic", "diagnostics": d})

    with open(f"{out}/convergence_matrix.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["metric", "case", "resolution_or_rtol", "value"]); w.writerows(conv_rows)
    print("done; LA5 pass =", zj_pass)


if __name__ == "__main__":
    main(sys.argv[1])
