"""Darmois trace map and worldtube-fixing gauge kernel on G22 metrics."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]/"G23_global/surface"))
from oblate_junction import Geometry, embedding, load_packet, traces

TAN = [0, 2, 3]
NORMAL = 1
SPACETIME = np.triu_indices(4)
SURFACE = np.triu_indices(3)
W = .73


def symmetric(components):
    matrix = np.zeros((4, 4), dtype=np.asarray(components).dtype)
    matrix[SPACETIME] = components
    matrix[(SPACETIME[1], SPACETIME[0])] = components
    return matrix


def relative(x, y):
    return float(np.linalg.norm(x-y)/max(np.linalg.norm(y), 1e-30))


def matrix_rank(matrix):
    sv = np.linalg.svd(matrix, compute_uv=False)
    return int(np.count_nonzero(sv > 1e-11*sv[0])), sv


def flatten(g, dg, shape):
    """Transform metric jets under x=s+R(theta) using the second jet of R."""
    jac = np.eye(4)
    jac[NORMAL, 2] = shape[1]
    d_jac = np.zeros((4, 4, 4))
    d_jac[2, NORMAL, 2] = shape[2]
    pull = np.einsum("ki,kab->iab", jac, dg)
    d_flat = np.array([d_jac[k].T@g@jac + jac.T@pull[k]@jac + jac.T@g@d_jac[k]
                       for k in range(4)])
    return jac.T@g@jac, d_flat


def geometry(g, dg):
    q = g[np.ix_(TAN, TAN)]
    grad_q = dg[np.ix_(TAN, TAN, TAN)]
    inv_q = np.linalg.inv(q)
    beta = g[TAN, NORMAL]
    beta_up = inv_q@beta
    lapse = np.sqrt(g[NORMAL, NORMAL]-beta@beta_up)
    lower = (grad_q.transpose(0, 2, 1)+grad_q.transpose(2, 0, 1)
             - grad_q.transpose(1, 2, 0))/2
    gamma = np.einsum("uv,abv->uab", inv_q, lower)
    partial_beta = dg[np.ix_(TAN, TAN, [NORMAL])][..., 0]
    K = (dg[NORMAL][np.ix_(TAN, TAN)]-partial_beta-partial_beta.T
         + 2*np.einsum("uab,u->ab", gamma, beta))/(2*lapse)
    return q, inv_q, beta, beta_up, lapse, gamma, K


def adm_delta(data, h, dh):
    _, inv_q, beta, beta_up, lapse, gamma, K = data
    hq = h[np.ix_(TAN, TAN)]
    h_beta = h[TAN, NORMAL]
    dlapse = (h[NORMAL, NORMAL]-2*beta_up@h_beta+beta_up@hq@beta_up)/(2*lapse)
    d_hq = dh[np.ix_(TAN, TAN, TAN)]
    d_lower = (d_hq.transpose(0, 2, 1)+d_hq.transpose(2, 0, 1)
               - d_hq.transpose(1, 2, 0))/2
    dgamma = (np.einsum("uv,abv->uab", inv_q, d_lower)
              - np.einsum("uv,vab->uab", inv_q@hq, gamma))
    d_h_beta = dh[np.ix_(TAN, TAN, [NORMAL])][..., 0]
    dK = ((dh[NORMAL][np.ix_(TAN, TAN)]-d_h_beta-d_h_beta.T
           + 2*np.einsum("uab,u->ab", gamma, h_beta)
           + 2*np.einsum("uab,u->ab", dgamma, beta))/(2*lapse) - dlapse/lapse*K)
    return np.r_[hq[SURFACE], dK[SURFACE]]


def trace_jets(vector, m):
    h = symmetric(vector[:10])
    dh = np.empty((4, 4, 4), complex)
    dh[0] = -1j*W*h
    dh[1] = symmetric(vector[10:20])
    dh[2] = symmetric(vector[20:])
    dh[3] = 1j*m*h
    return h, dh


def gauge_jets(g, dg, a, a_theta, b, m):
    """Jets of L_v g for v=s*a(y)+s^2*b(y)/2 at s=0."""
    dv = np.zeros((4, 4), complex)
    dv[1] = a
    ddv = np.zeros((4, 4, 4), complex)
    ddv[1] = ddv[:, 1] = np.array([-1j*W*a, b, a_theta, 1j*m*a])
    h = dv@g+g@dv.T
    dh = np.array([np.einsum("i,iab->ab", dv[k], dg)
                   + ddv[k]@g+g@ddv[k].T+dv@dg[k]+dg[k]@dv.T
                   for k in range(4)])
    return np.r_[h[SPACETIME], dh[1][SPACETIME], dh[2][SPACETIME]]


def direct_delta(flat, grad, h, dh):
    """Differentiate the previous independent nonlinear unit-normal traces."""
    tangents = np.eye(4)[:, TAN]
    conormal = np.eye(4)[NORMAL]
    value = np.zeros(12, complex)
    step = 1e-5
    for coef, part in ((1., np.real), (1j, np.imag)):
        p = [traces(flat+sign*step*part(h), grad+sign*step*part(dh),
                    tangents, conormal, np.zeros((3,3)))[:2]
             for sign in (1., -1.)]
        value += coef*np.r_[(p[0][0]-p[1][0])[SURFACE],
                            (p[0][1]-p[1][1])[SURFACE]]/(2*step)
    return value


def vacuum_limit(astro, theta, radius):
    """Check the physical-vacuum free boundary for bounded compression."""
    step = 2e-4
    slope = sum(c*astro.enthalpy(radius+k*step,theta)
                for c,k in zip((1.,-8.,8.,-1.),(-2,-1,1,2)))/(12*step)
    compression = .23
    imposed_delta_h = .01
    tests = []
    for distance in (.004,.002,.001,.0005,.00025):
        H = astro.enthalpy(radius-distance,theta)
        rest = np.expm1(H)/(2*astro.K)
        pressure = astro.K*rest**2
        inertia = rest + 2*pressure
        delta_h = -np.expm1(-H)*compression
        delta_p = 2*pressure*compression
        tests.append(dict(distance=distance, enthalpy=H,
            regular_delta_h=delta_h, regular_delta_p=delta_p,
            singular_compression=imposed_delta_h/(-np.expm1(-H)),
            singular_delta_p=inertia*imposed_delta_h,
            first_law_rel=abs(delta_p/inertia/delta_h-1),
            regular_h_over_distance=float(delta_h/distance),
            regular_p_over_distance_squared=float(delta_p/distance**2),
            singular_p_over_distance=float(inertia*imposed_delta_h/distance)))
    linear_h = -slope*compression
    quadratic_p = slope**2*compression/(2*astro.K)
    singular_p = -slope*imposed_delta_h/(2*astro.K)
    return dict(radial_enthalpy_slope=slope, tests=tests,
        relative_to_limit=[abs(tests[-1][k]/limit-1) for k,limit in
            (("regular_h_over_distance",linear_h),
             ("regular_p_over_distance_squared",quadratic_p),
             ("singular_p_over_distance",singular_p))])


def row(astro, theta, m):
    shape = astro.shape(theta, 5e-4)
    point, tangents, conormal, second = embedding(
        np.array([0., 0., theta, 0.]), shape,
        lambda _: (0., np.zeros(4), np.zeros((4,4))), 0.)
    background, grad = astro.metric_jet(point)
    q_worldtube, K_worldtube, _ = traces(background, grad, tangents, conormal, second)
    flat, dg = flatten(background, grad, shape)
    data = geometry(flat, dg)
    matrix = np.column_stack([adm_delta(data, *trace_jets(e, m)) for e in np.eye(30)])
    rank_all, sv_all = matrix_rank(matrix)
    spatial_pair = list(zip(*SPACETIME))
    tangential = [i for i, (a,b) in enumerate(spatial_pair) if a in TAN and b in TAN]
    regular = [i for i in range(30) if i-20 not in tangential]
    reduced = matrix[:, regular]
    rank_reg, sv_reg = matrix_rank(reduced)
    gauge = np.column_stack([gauge_jets(flat, dg, *e.reshape(3,4), m) for e in np.eye(12)])
    rank_gauge, sv_gauge = matrix_rank(gauge[regular])
    _, _, right = np.linalg.svd(reduced, full_matrices=True)
    null = right[rank_reg:].conj().T
    Q, _ = np.linalg.qr(gauge[regular])
    kernel_angle = np.linalg.norm(Q@Q.conj().T-null@null.conj().T, 2)
    gauge_res = np.linalg.norm(matrix@gauge)/np.linalg.norm(matrix)/np.linalg.norm(gauge)
    forbidden_jet = np.linalg.norm(np.delete(gauge, regular, axis=0))
    normal_derivative_free = [10+i for i in range(10) if i not in tangential]
    residual_free_derivs = np.linalg.norm(matrix[:, normal_derivative_free])
    q_s = matrix[6:, [10+i for i in tangential]]
    radial_principal = relative(q_s, np.eye(6)/(2*data[4]))
    # Deterministic manufactured non-gauge point probes all trace jets.
    sample = (.02+.001*np.arange(30))*np.exp(.17j*np.arange(30))
    h, dh = trace_jets(sample, m)
    direct = direct_delta(flat, dg, h, dh)
    return dict(theta=theta, m=m, radius=shape[0], slope=shape[1],
                background_q_rel=relative(data[0],q_worldtube),
                background_K_rel=relative(data[-1],K_worldtube),
                independent_direct_rel=relative(matrix@sample,direct),
                rank_full=rank_all, rank_regular=rank_reg, rank_gauge=rank_gauge,
                sigma_min_full=float(sv_all[-1]), sigma_min_regular=float(sv_reg[-1]),
                sigma_min_gauge=float(sv_gauge[-1]),
                gauge_kernel_projector_norm=float(kernel_angle), gauge_relative_defect=float(gauge_res),
                gauge_forbidden_theta_jet_norm=float(forbidden_jet),
                normal_derivative_free_norm=float(residual_free_derivs),
                radius_principal_block_rel=radial_principal,
                vacuum_limit=vacuum_limit(astro, theta, shape[0]))


def main(packets, output):
    rows = []
    for name in ("id_BU0_401", "id_BU4_401", "id_BU8_201", "id_BU8_401"):
        bg = load_packet(packets, name)
        astro = Geometry(bg)
        for theta in (.42, .83, 1.24):
            for m in (0, 1, 2):
                rows.append(dict(model=name, packet_sha256=bg.manifest["packet_sha256"],
                                 **row(astro, theta, m)))
    for r in rows:
        assert (r["rank_full"],r["rank_regular"],r["rank_gauge"]) == (12,12,12)
        assert max(r["background_q_rel"],r["background_K_rel"]) < 1e-11
        assert r["independent_direct_rel"] < 1e-7
        assert max(r["gauge_kernel_projector_norm"],r["gauge_relative_defect"],
                   r["gauge_forbidden_theta_jet_norm"]) < 1e-10
        assert r["normal_derivative_free_norm"] < 1e-12 and r["radius_principal_block_rel"] < 1e-12
        vacuum = r["vacuum_limit"]
        assert vacuum["radial_enthalpy_slope"] < -.01
        assert max(t["first_law_rel"] for t in vacuum["tests"]) < 1e-13
        assert max(vacuum["relative_to_limit"]) < .005
    print("vacuum_limit_relative", max(max(r["vacuum_limit"]["relative_to_limit"]) for r in rows))
    output.write_text(json.dumps(dict(schema="G23.material_trace_rank.v1",
        scope="Darmois jump jets on a common G22 metric interpolant; linearized regular surface and local gauge kernel",
        W=W, phase="exp(im*phi-iW*tprime)", rows=rows), indent=2, allow_nan=False)+"\n")
    for key in ("background_q_rel", "background_K_rel", "independent_direct_rel",
                "gauge_kernel_projector_norm", "gauge_relative_defect",
                "gauge_forbidden_theta_jet_norm", "normal_derivative_free_norm",
                "radius_principal_block_rel"):
        print(key, max(r[key] for r in rows))
    for key in ("sigma_min_full", "sigma_min_regular", "sigma_min_gauge"):
        print(key,min(r[key] for r in rows))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("packets", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    main(args.packets, args.output)
