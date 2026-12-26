"""Assemble an entropy-constrained SFHo star and the two beta currents."""
import numpy as np

from compose_eos.artifact import digest
from .matrix_response import continue_matrix, inverse_poles
from .muon_rates import npemu_mobility
from .muon_star import prepare_npemu


def prepare_reactive_npemu(density_fm3, *, core_points=129, native_samples=8193,
                           surface_h=3e-8,response_points=513):
    """Return a stellar equilibrium, inverse-response table and provenance."""
    if type(density_fm3) not in (float,int) or not .25<=density_fm3<=.55:
        raise ValueError("require a supported homogeneous core, 0.25..0.55 fm^-3")
    bg,rows,star = prepare_npemu(density_fm3,core_points=core_points,
                                native_samples=native_samples,surface_h=surface_h,
                                response_points=response_points)
    L,rate = npemu_mobility(rows)
    h,mu,H,d = (np.array([row[name] for row in rows])
                for name in ("h","mu_b","H","yprime"))
    ce = bg.eos.sound_speed2_grid(h)
    D,b = inverse_poles(ce,mu,H,d,L)
    if np.any(D[0]!=0.) or not h[-1]>=bg.h_start:
        raise ValueError("incomplete composition response")
    profile = [[float(surface_h),0.,0.,0.,0.]] + np.column_stack((h,D,b)).tolist()
    G = L@H
    norms = np.linalg.norm(G-G.swapaxes(-1,-2),axis=(1,2))
    meta = dict(star=star,kinetics=rate,profile_sha256=digest(profile),
                matrix_sha256=digest(dict(H=H.tolist(),yprime=d.tolist(),L=L.tolist(),
                                          h=h.tolist(),mu_b=mu.tolist(),chi_eq=ce.tolist())),
                max_commutator_s_inv=float(norms.max()),
                central=dict(**rows[-1],chi_eq=float(ce[-1]),mobility=L[-1].tolist(),
                             generator_s_inv=G[-1].tolist(),weights=D[-1].tolist(),
                             inverse_poles_s_inv=b[-1].tolist()))
    return bg,profile,meta


def npemu_spectrum(density_fm3,window_hz,*,core_points=129,native_samples=8193,
                   surface_h=3e-8,response_points=513,ell=2,m=0,step_hz=2.,base_intervals=2048,steps=2):
    bg,profile,meta = prepare_reactive_npemu(density_fm3,core_points=core_points,
        native_samples=native_samples,surface_h=surface_h,response_points=response_points)
    result = continue_matrix(bg,window_hz,profile=profile,ell=ell,m=m,step_hz=step_hz,
                             base_intervals=base_intervals,steps=steps)
    result.update(source_model=meta,seed=None)
    return result
