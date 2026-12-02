"""Local 10-component Lorenz action and independent nonlinear Einstein check."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]/"G23_development"/"exterior"))
from rotating_shell import load_packet, metric

OFFSETS = np.arange(-2, 3)
FIRST = np.array([1., -8., 0., 8., -1.])/12
SECOND = np.array([-1., 16., -30., 16., -1.])/12
SIGN = np.array([-1, 1, 1, 1])


def jets(fn, x, theta, step, omega=0j, m=0):
    """Stencils for amplitudes carrying exp(i m phi - i omega t)."""
    freq = {0: -1j*omega, 3: 1j*m}
    values = np.asarray([[fn(x+i*step, theta+j*step) for j in OFFSETS]
                         for i in OFFSETS])
    base = values[2, 2]
    d = np.zeros((4, *base.shape), dtype=np.result_type(base, complex))
    dd = np.zeros((4, 4, *base.shape), dtype=d.dtype)
    d[1] = np.tensordot(FIRST, values[:, 2], axes=1)/step
    d[2] = np.tensordot(FIRST, values[2], axes=1)/step
    dd[1, 1] = np.tensordot(SECOND, values[:, 2], axes=1)/step**2
    dd[2, 2] = np.tensordot(SECOND, values[2], axes=1)/step**2
    dd[1, 2] = dd[2, 1] = np.tensordot(FIRST, np.tensordot(
        FIRST, values, axes=1), axes=1)/step**2
    for p, f in freq.items():
        d[p] = f*base
    for p, f in freq.items():
        dd[p] = f*d
        dd[:, p] = f*d
    return base, d, dd


def geometry(gjet):
    g, dg, ddg = gjet
    inv = np.linalg.inv(g)
    metric_comb = (dg.transpose(0, 2, 1) + dg.transpose(2, 0, 1)
                   - dg.transpose(1, 2, 0))/2
    gamma = np.einsum("ae,bce->abc", inv, metric_comb)
    inverse_d = -np.einsum("ab,pbc,cd->pad", inv, dg, inv)
    dcomb = (ddg.transpose(0, 1, 3, 2) + ddg.transpose(0, 3, 1, 2)
             - ddg.transpose(0, 2, 3, 1))/2
    dgamma = (np.einsum("pae,bce->pabc", inverse_d, metric_comb)
              + np.einsum("ae,pbce->pabc", inv, dcomb))
    curvature = (dgamma.transpose(1, 3, 0, 2) - dgamma.transpose(1, 3, 2, 0)
                 + np.einsum("ace,edb->abcd", gamma, gamma)
                 - np.einsum("ade,ecb->abcd", gamma, gamma))
    lowered = np.einsum("ae,ebcd->abcd", g, curvature)
    ric = np.einsum("abad->bd", curvature)
    scalar = np.einsum("ab,ab", inv, ric)
    einstein = ric-g*scalar/2
    return inv, gamma, dgamma, lowered, ric, scalar, einstein


def coordinate_metric(bg, x, theta, family):
    if family == "flat":
        n, a, b, w = 1., 1., 1., 0.
    else:
        n, a, b, w = metric(bg, x, np.cos(theta), family)
    pp = (b*x*np.sin(theta))**2
    return np.array([[-n*n+pp*w*w, 0., 0., -pp*w],
                     [0., a*a, 0., 0.], [0., 0., (x*a)**2, 0.],
                     [-pp*w, 0., 0., pp]])


def frame_matrix(bg, x, theta, family):
    if family == "flat":
        n, a, b, w = 1., 1., 1., 0.
    else:
        n, a, b, w = metric(bg, x, np.cos(theta), family)
    frame = np.diag([1/n, 1/a, 1/(x*a), 1/(x*b*np.sin(theta))])
    frame[0, 3] = w/n
    return frame


def covariant_second(psi_jet, gamma, dgamma):
    psi, dpsi, ddpsi = psi_jet
    first = (dpsi-np.einsum("cpa,cb->pab", gamma, psi)
             - np.einsum("cpb,ac->pab", gamma, psi))
    second = (ddpsi
              - np.einsum("qcpa,cb->qpab", dgamma, psi)
              - np.einsum("qcpb,ac->qpab", dgamma, psi)
              - np.einsum("cpa,qcb->qpab", gamma, dpsi)
              - np.einsum("cpb,qac->qpab", gamma, dpsi)
              - np.einsum("cqp,cab->qpab", gamma, first)
              - np.einsum("cqa,pcb->qpab", gamma, first)
              - np.einsum("cqb,pac->qpab", gamma, first))
    return first, second


def reduce_einstein(gjet, psi_jet, geom):
    g = gjet[0]
    inv, gamma, dgamma, riemann, ric, scalar, _ = geom
    psi = psi_jet[0]
    first, second = covariant_second(psi_jet, gamma, dgamma)
    principal = np.einsum("pq,pqab->ab", inv, psi_jet[2])
    box = np.einsum("pq,pqab->ab", inv, second)
    up = inv @ psi @ inv
    tide = 2*np.einsum("acbd,cd->ab", riemann, up)
    z = np.einsum("pa,pab->b", inv, first)
    dz = np.einsum("pa,qpab->qb", inv, second)
    gauge = (dz+dz.T-g*np.einsum("ab,ab", inv, dz))/2
    ric_psi = ric @ inv @ psi
    nonvacuum = ((ric_psi+ric_psi.T)/2-scalar*psi/2
                 + g*np.einsum("ab,ab", ric, up)/2)
    wave = -0.5*(box+tide)
    return dict(reduced=wave, gauge=gauge, nonvacuum=nonvacuum,
                full=wave+gauge+nonvacuum, Z=z,
                principal=-0.5*principal, connection=-0.5*(box-principal),
                curvature=-0.5*tide)


def trace_reverse(g, h):
    return h-g*np.trace(np.linalg.solve(g, h))/2


def gauge_vector(x, th):
    return np.array([.07*x*np.sin(th), .11*(x-1.1)**2,
                     .13*np.sin(th)*np.cos(th), .09*np.cos(th)/x])


def gauge_vector_jet(x, th, omega, m):
    v = gauge_vector(x, th)
    gradient = np.array([
        -1j*omega*v,
        [.07*np.sin(th), .22*(x-1.1), 0., -.09*np.cos(th)/x**2],
        [.07*x*np.cos(th), 0., .13*np.cos(2*th), -.09*np.sin(th)/x],
        1j*m*v], dtype=complex)
    return v, gradient


def gauge_metric(fn, x, th, step, omega, m):
    g = fn(x, th)
    dg = np.zeros((4, 4, 4))
    for i, c in zip(OFFSETS, FIRST):
        dg[1] += c*fn(x+i*step, th)/step
        dg[2] += c*fn(x, th+i*step)/step
    v, dv = gauge_vector_jet(x, th, omega, m)
    term = dv @ g
    return np.einsum("p,pab->ab", v, dg)+term+term.T


def arbitrary_metric(x, th):
    h = np.zeros((4, 4), dtype=complex)
    for a in range(4):
        for b in range(a, 4):
            h[a, b] = h[b, a] = (0.1+0.03j*(a-b))*(
                (1+.1*a*x+.08*b*x*x)*np.sin((1+.1*(a+b))*th)
                +0.1*np.cos((a+1)*th)/x)
    return h


def vector_wave(vjet, geom):
    v, dv, ddv = vjet
    inv, gamma, dgamma, _, ric, _, _ = geom
    first = dv-np.einsum("cpa,c->pa", gamma, v)
    second = (ddv-np.einsum("qcpa,c->qpa", dgamma, v)
              - np.einsum("cpa,qc->qpa", gamma, dv)
              - np.einsum("cqp,ca->qpa", gamma, first)
              - np.einsum("cqa,pc->qpa", gamma, first))
    return np.einsum("pq,pqa->a", inv, second)+ric @ inv @ v


def compare_nonlinear(gjet, hjet, delta):
    """Complex Fourier tangent: differential of G[g+epsilon*h] at a point."""
    gp = tuple(a+delta*b for a, b in zip(gjet, hjet))
    gm = tuple(a-delta*b for a, b in zip(gjet, hjet))
    return (geometry(gp)[-1]-geometry(gm)[-1])/(2*delta)


def evaluate(bg, family, x, mu, step, omega, m):
    th = np.arccos(mu)
    fn = lambda a,b: coordinate_metric(bg, a, b, family)
    frame = frame_matrix(bg, x, th, family)
    f2 = lambda a: frame @ a @ frame.T
    norm = lambda a: float(np.linalg.norm(f2(a)))
    gjet = jets(fn, x, th, step)
    geom = geometry(gjet)
    inv, gamma, dgamma, R, ric, scalar, G = geom
    rf = np.einsum("ia,jb,kc,ld,abcd->ijkl", frame, frame, frame, frame, R, optimize=True)
    row = dict(x=x, mu=mu, step=step, omega=[omega.real, omega.imag], m=m,
               family=family, ricci_rms=norm(ric), riemann_rms=float(np.linalg.norm(rf)),
               frame_check=float(np.linalg.norm(frame @ gjet[0] @ frame.T-np.diag(SIGN))))
    if family != "flat":
        mass = bg.manifest["globals"]["M"]/bg.re
        a = bg.manifest["globals"]["J"]/bg.manifest["globals"]["M"]/bg.re if family=="kerr" else 0.
        if family != "star":
            bl = x+mass+(mass*mass-a*a)/(4*x)
            Kref = 48*mass*mass*np.real((bl+1j*a*mu)**-6)
            K = np.einsum("i,j,k,l,ijkl,ijkl->", SIGN,SIGN,SIGN,SIGN,rf,rf).real
            row["kretschmann_relative_error"] = float(abs(K/Kref-1))
    # Symmetric ten-component field with no constrained ansatz.
    hjet = jets(arbitrary_metric, x, th, step, omega, m)
    psi_jet = jets(lambda a,b: trace_reverse(fn(a,b), arbitrary_metric(a,b)),
                   x, th, step, omega, m)
    action = reduce_einstein(gjet, psi_jet, geom)
    for delta in (1e-3, 3e-4, 1e-4):
        direct = compare_nonlinear(gjet, hjet, delta)
        row[f"nonlinear_agreement_{delta}"] = norm(direct-action["full"])/norm(direct)
    row["arbitrary_norms"] = {name: norm(action[name]) for name in
                              ("principal", "connection", "curvature", "gauge", "nonvacuum", "full")}
    # Pure coordinate perturbation, nonzero residual Lorenz vector generically.
    gauge_fn = lambda a, b: gauge_metric(fn, a, b, step, omega, m)
    gauge_h = jets(gauge_fn, x, th, step, omega, m)
    gauge_psi = jets(lambda a,b: trace_reverse(fn(a,b), gauge_fn(a,b)),
                     x, th, step, omega, m)
    pure = reduce_einstein(gjet, gauge_psi, geom)
    vjet = jets(lambda a,b: fn(a,b) @ gauge_vector(a,b), x, th, step, omega, m)
    expected_z = vector_wave(vjet, geom)
    row["gauge_vector_relative_error"] = float(np.linalg.norm(frame@(pure["Z"]-expected_z))
                                                /np.linalg.norm(frame@expected_z))
    # Differentiate the *background* Einstein tensor, including its tabulation
    # defect. This Lie derivative is not set to zero on a discretized star.
    Gjet = jets(lambda a,b: geometry(jets(fn,a,b,step))[-1], x, th, step)
    v, dv = gauge_vector_jet(x, th, omega, m)
    lie = np.einsum("p,pab->ab", v, Gjet[1])+dv@G+G@dv.T
    scale = norm(pure["reduced"])+norm(pure["gauge"])
    row["gauge_scale"] = scale
    row["gauge_vacuum_defect"] = norm(pure["full"])/scale
    row["gauge_covariance_defect"] = norm(pure["full"]-lie)/scale
    row["gauge_background_lie"] = norm(lie)/scale
    row["gauge_direct_defect"] = norm(compare_nonlinear(gjet,gauge_h,1e-4)-lie)/scale
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("packets", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    rows, inputs = [], {}
    for packet in ("id_BU0_401", "id_BU8_201", "id_BU8_401"):
        bg = load_packet(args.packets, packet)
        inputs[packet] = dict(packet_sha256=bg.manifest["packet_sha256"],
            manifest_sha256=hashlib.sha256((args.packets/(packet+".json")).read_bytes()).hexdigest())
        families = ["star"] if packet!="id_BU8_401" else ["star","kerr","schwarzschild","flat"]
        for family in families:
            for x, mu in ((1.55,.35), (2.1,.65)):
                for step in (.04, .02, .01):
                    for m, omega in ((2, 1.15+0j), (-2, 1.15-.08j)):
                        result = evaluate(bg, family, x, mu, step, omega, m)
                        result["packet"] = packet
                        rows.append(result)
    assert len(rows)==72
    assert max(r["frame_check"] for r in rows)<1e-13
    finest=[r for r in rows if r["step"]==.01]
    assert max(r["nonlinear_agreement_0.0001"] for r in finest)<2e-8
    assert max(r["gauge_vector_relative_error"] for r in finest)<2e-8
    assert max(r["gauge_covariance_defect"] for r in finest)<3e-7
    assert max(r["gauge_direct_defect"] for r in finest)<3e-7
    controls=[r for r in finest if r["family"]!="star"]
    assert max(r["gauge_vacuum_defect"] for r in controls)<1e-8
    assert max(r["kretschmann_relative_error"] for r in controls
               if "kretschmann_relative_error" in r)<1e-7
    for family in ("kerr","schwarzschild","flat"):
        errors=[max(r["gauge_covariance_defect"] for r in rows
                    if r["family"]==family and r["step"]==step)
                for step in (.04,.02,.01)]
        assert all(12<a/b<20 for a,b in zip(errors[:-1],errors[1:]))
    output = dict(schema="ns_cowling.G23.local_lorenz_tensor.v1",
                  units="r_e; frequency omega*r_e/c", inputs=inputs, rows=rows)
    args.output.write_text(json.dumps(output,indent=2,allow_nan=False)+"\n")
    for family in ("star","kerr","schwarzschild","flat"):
        data = [r for r in rows if r["family"]==family and r["step"]==.01]
        for key in ("nonlinear_agreement_0.0001","gauge_vector_relative_error",
                    "gauge_vacuum_defect","gauge_covariance_defect","gauge_background_lie",
                    "gauge_direct_defect"):
            print(family,key,max(r[key] for r in data),flush=True)


if __name__ == "__main__":
    main()
