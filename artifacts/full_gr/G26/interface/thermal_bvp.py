"""Thermal-collapse sequence on a spherical G03 analytic star; run from repo root."""
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh

from compose_modes.background import BackgroundEOS, solve_background
from compose_modes.exterior import ExteriorProblem, line_distance
from compose_modes.material import MaterialModel
from compose_modes.operators import C_KM
from compose_modes.polar import PolarOperator
from compose_modes.superfluid_regions import SuperfluidRegionMap

HERE = Path(__file__).parent
G25 = Path("artifacts/full_gr/repair_20261202/g25_polar_shell.json")
TC_MAX = 6e8
ELL = 2
C2 = .11


def make_background():
    eos = BackgroundEOS.from_material(MaterialModel.analytic(quartic_mev=0.),
                                      completion="declared_analytic_to_zero")
    return solve_background(eos, central_h=.15, max_step_h=.01)


def region(b, geometry, ratio):
    # A declared thermal test closure, not inferred from the cold p(epsilon).
    x = np.linspace(0., 1., 201)
    peak, width = (0., .74) if geometry == "core" else (.55, .36)
    tc = TC_MAX*np.maximum(0., 1.-((x-peak)/width)**2)
    return SuperfluidRegionMap.from_profile(b.identity, x, tc, ratio*TC_MAX)


def ordinary_sew(b, k, intervals):
    """Independent LD segment amplitudes with real contact radii and an outgoing trace check."""
    R = b.radius_km
    omega = k*C_KM/b.mass_geom_km
    p = PolarOperator(b, "equilibrated", ELL)
    w = p.frequency(omega)
    xi = .002
    hi = b.state_at_radius(xi*R).h
    hs = b.central_h*2e-5
    boundaries = sorted({x for interval in intervals for x in interval if 0 < x < 1})
    matching_points = boundaries or [.55]  # ordinary-star numerical sewing for the no-S case
    edges = [hi] + [b.state_at_radius(float(x*R)).h for x in matching_points] + [hs]
    raw_out, surface_basis = p._surface_basis(omega, hs, 1)
    segments = []
    for i, (high, low) in enumerate(zip(edges, edges[1:])):
        if i == len(edges)-2:
            initial, start, end = raw_out, low, high
        else:
            initial = p.regular_basis(omega, xi*R) if i == 0 else np.eye(4, dtype=complex)
            start, end = high, low
        shape = initial.shape
        def rhs(h, flat):
            q = b.state_at_enthalpy(float(h))
            v = p.q(q)
            F = p._scaled(v, w, flat.reshape(shape))[0]
            return (-F/(v[0]**2*v[6])).ravel()
        ivp = solve_ivp(rhs, (start,end), initial.ravel(), method="DOP853",
                        rtol=2e-8, atol=2e-12, max_step=.035*b.central_h)
        assert ivp.success
        final = ivp.y[:,-1].reshape(shape)
        segments.append((initial, final) if start==high else (final, initial))
    dim = np.cumsum([0]+[A.shape[1] for A,_ in segments])
    mat = np.zeros((4*len(matching_points), dim[-1]), complex)
    for i in range(len(matching_points)):
        mat[4*i:4*i+4,dim[i]:dim[i+1]] = segments[i][1]
        mat[4*i:4*i+4,dim[i+1]:dim[i+2]] = -segments[i+1][0]
    scale = np.linalg.norm(mat, axis=0)
    _, sv, vh = np.linalg.svd(mat/scale)
    assert sv[-1]/sv[0] > 1e-10
    amps = vh[-1].conj()/scale
    residuals = []
    for i, x in enumerate(matching_points):
        a = segments[i][1]@amps[dim[i]:dim[i+1]]
        z = segments[i+1][0]@amps[dim[i+1]:dim[i+2]]
        q = b.state_at_radius(float(x*R))
        def traces(y):
            val = p.bulk(q, omega, y)
            current = q.n*x**(ELL-1)*math.exp(-q.Lambda)*y[2]
            return np.array([y[0],y[1],val["H0"],current,val["DeltaP"]], dtype=complex)
        l,r = traces(a),traces(z)
        rel = np.abs(l-r)/np.maximum(np.maximum(np.abs(l),np.abs(r)),1e-30)
        residuals.append(dict(x=x,physical_contact=x in boundaries, relative=rel.tolist(),
                              trace_magnitudes=np.abs(l).tolist()))
    surface = surface_basis@amps[dim[-2]:]
    m = p.surface_state_to_master(surface, omega)
    ext = ExteriorProblem.from_background(b, ELL, "polar").collocation(
        omega, R, theta=.85, points=96, scale=14.)["state"].copy()
    ext[1] /= b.compactness
    return dict(residuals=residuals, outgoing_line_distance=line_distance(m,ext),
                surface_X=float(abs(surface[3])), constraint_ratio=float(sv[-1]/sv[0]), ld_columns=p.operator_evaluations, exterior_collocation=97)


def counter_solve(b, regions, n):
    """Conforming radial FE for the s=0 scalar equation using psi=x^ell D."""
    results = []
    for lo, hi in regions.intervals:
        if hi == 1:
            raise ValueError("finite-mobility crust/surface needs its own boundary law")
        grid = np.linspace(lo,hi,n+1)
        K = np.zeros((n+1,n+1))
        M = np.zeros_like(K)
        xg, wg = np.polynomial.legendre.leggauss(3)
        def coeff(x):
            q = b.state_at_radius(float(x*b.radius_km))
            tc = np.interp(x, regions.radius_fraction, regions.critical_redshifted_K)
            T = np.interp(x, regions.radius_fraction, regions.temperature_redshifted_K)
            h = math.exp(q.Phi)*C2*(tc-T)/TC_MAX
            return (x*x*h*math.exp(-q.Lambda), ELL*(ELL+1)*h*math.exp(q.Lambda),
                    x*x*math.exp(q.Lambda-q.Phi))
        for i,(left,right) in enumerate(zip(grid,grid[1:])):
            dx=right-left
            deriv=np.array([-1.,1.])/dx
            for u,weight in zip(xg,wg):
                v=np.array([(1-u)/2,(1+u)/2])
                x=left+dx*v[1]
                p,q,m=coeff(x)
                assert p>0 and m>0
                sl=slice(i,i+2)
                K[sl,sl]+=weight*dx/2*(p*np.outer(deriv,deriv)+q*np.outer(v,v))
                M[sl,sl]+=weight*dx/2*m*np.outer(v,v)
        free = slice(1,None) if lo==0 else slice(None)
        eig,V=eigh(K[free,free],M[free,free],subset_by_index=(0,1))
        v=np.zeros(n+1)
        v[free]=V[:,0]
        v/=np.max(abs(v))
        flux = []
        for endpoint,direction,sl in [(lo,1,slice(0,2)),(hi,-1,slice(-2,None))]:
            if endpoint==0:
                continue
            slope=np.diff(v[sl])[0]/np.diff(grid[sl])[0]
            # From (p psi')' + (lambda W - Q)psi=0, p'psi'=-lambda W psi at h=0.
            dx=(hi-lo)/n
            midpoint=endpoint+direction*dx*.001
            pe,_,me=coeff(midpoint)
            pp=pe/(midpoint-endpoint)
            psi=v[0] if direction==1 else v[-1]
            term=pp*slope
            rhs=-eig[0]*me*psi
            err=abs(term-rhs)/max(abs(term),abs(rhs),1e-30)
            flux.append(dict(x=endpoint,derivative_regular_relative=float(err),
                             near_edge_flux=[abs(coeff(endpoint+direction*dx*f)[0]*slope) for f in (.5,.05,.005)]))
        results.append(dict(bounds=[lo,hi], mesh=n, quadrature_coefficient_evaluations=3*n+4*len(flux), lambda_omega_R_c_squared=eig.tolist(),
                            f_hz=(np.sqrt(eig)*C_KM/(2*math.pi*b.radius_km)).tolist(),
                            relative_mode_weight=float(v@M@v),flux=flux))
    return results


def main():
    b = make_background()
    old = json.loads(G25.read_text())
    assert abs(b.radius_km/old["background"]["radius_km"]-1)<1e-9
    k = complex(*old["reference_fluid_k"])
    out=dict(background=b.summary(),tov_rhs=b.nfev,co_frequency_k=old["reference_fluid_k"], rows=[],
             trace_order=["H1","K","H0","normal_baryon_displacement_flux","Lagrangian_pressure"],
             thermal_model="h=e^Phi*0.11*(Tc_inf-T_inf)/6e8 in active intervals, B=-1; ell=2, s=0.")
    for geom in ("core","shell"):
        for ratio in (.5,.98,1.):
            reg=region(b, geom, ratio)
            base=counter_solve(b,reg,32)
            refined=counter_solve(b,reg,80)
            ordinary=None
            if geom == "shell" and ratio == .5:
                ordinary=ordinary_sew(b,k,reg.intervals)
                assert all(max(z["relative"]) < 1e-6 for z in ordinary["residuals"])
                ordinary["inherited_frequency_outgoing_target_met"] = ordinary["outgoing_line_distance"] < 1e-4
                print("LD",ordinary,flush=True)
            for a,z in zip(base,refined):
                assert max(abs(np.array(z["f_hz"])/a["f_hz"]-1)) < .002
                for s in z["flux"]:
                    assert s["near_edge_flux"][-1] < .02*s["near_edge_flux"][0]
            out["rows"].append(dict(geometry=geom, temperature_fraction=ratio, map=reg.identity,
                                    intervals=reg.intervals, ordinary=ordinary,
                                    relative_coarse=base,relative_fine=refined))
            print(geom,ratio,reg.intervals,[z["f_hz"] for z in refined],ordinary and ordinary["outgoing_line_distance"],flush=True)
    (HERE/"thermal_bvp.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
