"""Construct the local coefficient blocks of the tensor and gauge rows."""
import argparse
import json
from pathlib import Path

import numpy as np

from tensor_action import (load_packet, coordinate_metric, jets, geometry,
                           reduce_einstein, arbitrary_metric, trace_reverse)

PAIR = tuple((a,b) for a in range(4) for b in range(a,4))
DERIVATIVE = ((0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2))


def spatial_jet(data, omega, m):
    """Six prescribed spatial jets, Fourier derivatives exact in t, phi."""
    base = data[0]
    d = np.empty((4, 4, 4), complex)
    dd = np.empty((4, 4, 4, 4), complex)
    d[1], d[2] = data[1:3]
    dd[1, 1], dd[1, 2], dd[2, 2] = data[3:6]
    dd[2, 1] = dd[1, 2]
    freq = {0: -1j*omega, 3: 1j*m}
    for p, v in freq.items():
        d[p] = v*base
    for p, v in freq.items():
        dd[p] = v*d
        dd[:, p] = v*d
    return base, d, dd


def columns(gjet, geom, omega, m):
    """Return E_red (10) and Lorenz Z (4), each on six ten-component inputs."""
    wave, gauge = np.empty((10,6,10),complex), np.empty((4,6,10),complex)
    for i, derivative in enumerate(DERIVATIVE):
        for j,(a,b) in enumerate(PAIR):
            data = np.zeros((6,4,4))
            data[i,a,b] = data[i,b,a] = 1.
            op = reduce_einstein(gjet,spatial_jet(data,omega,m),geom)
            wave[:,i,j] = [op["reduced"][k,l] for k,l in PAIR]
            gauge[:,i,j] = op["Z"]
    return wave, gauge


def polynomial(gjet, geom, m):
    """B(W)=B0+W B1+W² B2 on real spatial coordinates."""
    u = columns(gjet,geom,0,m)
    v = columns(gjet,geom,1,m)
    w = columns(gjet,geom,-1,m)
    return tuple(np.array([a,(b-c)/2,(b+c)/2-a]) for a,b,c in zip(u,v,w))


def evaluate(bg, family, x, mu, step, m):
    theta = np.arccos(mu)
    fn = lambda a,b: coordinate_metric(bg,a,b,family)
    gjet = jets(fn,x,theta,step)
    geom = geometry(gjet)
    inv = geom[0]
    p, z = polynomial(gjet,geom,m)
    # Highest time and spatial derivatives have diagonal principal coefficient.
    eye = np.eye(10)
    principal_spatial_error = np.linalg.norm(np.array([
        p[0,:,3]-(-inv[1,1]/2)*eye,
        p[0,:,4]+inv[1,2]*eye,
        p[0,:,5]-(-inv[2,2]/2)*eye]))
    principal_time_error = np.linalg.norm(p[2,:,0]-inv[0,0]*eye/2)
    # Zero frequency on all derivatives except pure t^2 of the base field.
    mixed_time_deriv_error = np.linalg.norm(p[2,:,1:])
    gauge_order_error = np.linalg.norm(z[2])
    # Direct simultaneous evaluation on a complex-frequency arbitrary tensor field.
    omega = 1.15-.08j
    psi_jet = jets(lambda a,b: trace_reverse(fn(a,b),arbitrary_metric(a,b)),
                   x,theta,step,omega,m)
    psi,dpsi,ddpsi = psi_jet
    data = np.array([psi,dpsi[1],dpsi[2],ddpsi[1,1],ddpsi[1,2],ddpsi[2,2]])
    vec = np.array([[v[a,b] for a,b in PAIR] for v in data])
    direct = reduce_einstein(gjet,psi_jet,geom)
    pred = np.einsum("w,wsij,ij->s",[1.,omega,omega**2],p,vec)
    zpred = np.einsum("w,wsij,ij->s",[1.,omega,omega**2],z,vec)
    field = np.array([direct["reduced"][a,b] for a,b in PAIR])
    err = np.linalg.norm(pred-field)/np.linalg.norm(field)
    zerr = np.linalg.norm(zpred-direct["Z"])/np.linalg.norm(direct["Z"])
    # Coordinate-dependent diagnostic of coupling between distinct tensor entries.
    # Off-diagonal entries of the value block are set exclusively by
    # connection and curvature; principal terms are scalar diagonal.
    value = np.einsum("w,wij->ij",[1.,omega,omega**2],p[:,:,0])
    off = value-np.diag(np.diag(value))
    result = dict(family=family,x=x,mu=mu,step=step,m=m,
                  principal_spatial_error=float(principal_spatial_error),
                  principal_time_error=float(principal_time_error),
                  mixed_time_derivative_error=float(mixed_time_deriv_error),
                  gauge_quadratic_error=float(gauge_order_error),
                  relative_wave_reconstruction_error=float(err),
                  relative_gauge_reconstruction_error=float(zerr),
                  value_block_offdiag_norm_fraction=float(np.linalg.norm(off)/np.linalg.norm(value)))
    assert max(err,zerr) < 2e-13
    assert max(principal_spatial_error,principal_time_error,mixed_time_deriv_error,gauge_order_error)<1e-12
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("packets",type=Path)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    rows=[]
    for name in ("id_BU0_401","id_BU8_201","id_BU8_401"):
        bg=load_packet(args.packets,name)
        for family in ("star","kerr") if name=="id_BU8_401" else ("star",):
            for x,mu in ((1.55,.35),(2.1,.65)):
                for m in (-2,0,2):
                    r=evaluate(bg,family,x,mu,.02,m)
                    r["packet"]=name
                    rows.append(r)
    assert len(rows)==24
    args.output.write_text(json.dumps(dict(
        schema="ns_cowling.G23.local_tensor_polynomial.v1",
        coordinate_order="t/r_e, r/r_e, theta, phi",
        spatial_derivative_order=DERIVATIVE,symmetric_component_order=PAIR,
        rows=rows),indent=2,allow_nan=False)+"\n")
    print(max(r["relative_wave_reconstruction_error"] for r in rows),
          max(r["relative_gauge_reconstruction_error"] for r in rows))


if __name__=="__main__":
    main()
