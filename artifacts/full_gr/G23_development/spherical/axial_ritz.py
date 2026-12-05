"""Independent KR3 axial weak-form exterior-complex-scaled eigensolve.

Run from repository root with PYTHONPATH=python_frontend and one BLAS thread.
No historical frequency is passed to matrix assembly or the generalized solve.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import scipy
from numpy.polynomial import Legendre
from numpy.polynomial.legendre import leggauss
from scipy.sparse import coo_matrix
from scipy.linalg import eig
from scipy.sparse.linalg import spsolve

from compose_modes.background import BackgroundEOS, solve_background
from compose_modes.material import MaterialModel
from compose_modes.radial import KRPolytrope


HERE = Path(__file__).resolve().parent
ARTIFACTS = HERE.parent.parent
ELL = 2
# Centers of finite investigation windows in k = omega M/c (coarse, fixed).
WINDOWS = (0.40 - 0.20j, 0.70 - 0.33j)


def pair(z):
    return [float(z.real), float(z.imag)]


def basis(degree):
    """Cardinal polynomials in a Legendre basis at Lobatto nodes."""
    nodes = np.r_[-1., Legendre.basis(degree).deriv().roots(), 1.]
    return [Legendre.fit(nodes, v, degree, domain=[-1, 1])
            for v in np.eye(degree + 1)]


def sample(polys, t, derivative=0):
    return np.column_stack([p.deriv(derivative)(t) for p in polys])


def coefficients(star, x, interior):
    """F, V, dF/dx, exp(2 Lambda) in x=r/R, all dimensionless."""
    C = star.compactness
    if not interior:
        F = 1 - 2*C/x
        return F, F*(ELL*(ELL+1)/x**2 - 6*C/x**3), 2*C/x**2, 1/F
    R = star.radius_km
    q = star.state_at_radius(float(x.real)*R, side="interior" if x == 1 else None)
    F = np.exp(q.Phi-q.Lambda)
    V = np.exp(2*q.Phi)*(ELL*(ELL+1)/x**2 - 6*q.m_geom_km/(R*x**3)
                          + 4*np.pi*R**2*(q.epsilon-q.pressure))
    return F, V, F*R*(q.dPhi_dr-q.dLambda_dr), np.exp(2*q.Lambda)


def generate_mesh(n, start, angle, length):
    interior = np.linspace(0., 1., n+1)
    vacuum = np.linspace(1., start, max(2, int(np.ceil((start-1)*n)))+1)
    # A small panel next to the ECS kink; mildly graded toward infinity.
    y = np.linspace(0, 1, 3*n+1)
    ray = start + length*(np.expm1(2*y)/np.expm1(2))*np.exp(1j*angle)
    return np.r_[interior, vacuum[1:], ray[1:]]


def matrices(star, edges, degree, n):
    polys = basis(degree)
    u, weights = leggauss(degree+3)
    B, D = sample(polys,u), sample(polys,u,1)
    rows, cols, kvals, mvals = [], [], [], []
    gaugevals, sourcevals = [], []
    for i, (a,b) in enumerate(zip(edges[:-1],edges[1:])):
        jac = (b-a)/2
        z = (a+b)/2+jac*u
        F,V,dF,radial_metric = np.asarray([coefficients(star,x,i<n) for x in z]).T
        K = D.T @ ((weights*F/jac)[:,None]*D) + B.T @ ((weights*jac*V/F)[:,None]*B)
        M = B.T @ ((weights*jac/F)[:,None]*B)
        gauge_V = 2*dF/z + F*(2 + radial_metric*(ELL*(ELL+1)-2))/z**2
        gauge_K = D.T @ ((weights*F/jac)[:,None]*D) + B.T @ ((weights*jac*gauge_V)[:,None]*B)
        source = -2*B.T @ ((weights*jac)[:,None]*B)
        gaugevals.extend(gauge_K.ravel())
        sourcevals.extend(source.ravel())
        ids = i*degree+np.arange(degree+1)
        rows.extend(np.repeat(ids,degree+1))
        cols.extend(np.tile(ids,degree+1))
        kvals.extend(K.ravel())
        mvals.extend(M.ravel())
    size = degree*(len(edges)-1)+1
    def assemble(values):
        # Z(0)=Z(x_end)=0. Shared surface and kink degrees of freedom
        # impose continuity of Z and weak continuity of physical F Z_x.
        mat = coo_matrix((values,(rows,cols)),shape=(size,size)).tocsc()
        return mat[1:-1,1:-1]
    return assemble(kvals), assemble(mvals), assemble(gaugevals), assemble(sourcevals), polys


def physical_defect(star, edges, n, polys, v, chi, w):
    """Strong master-equation residual off quadrature nodes and flux jumps."""
    degree = len(polys)-1
    u, weights = leggauss(degree+5)
    B,D,S = (sample(polys,u,j) for j in range(3))
    ends = sample(polys,np.array([-1.,1.]),1)
    squares = np.zeros(2)
    endpoint_flux = []
    zfull = np.r_[0., v, 0.]
    gaugefull = np.r_[0., chi, 0.]
    gauge_squares = np.zeros(2)
    reconstruction_error = 0.
    for i,(a,b) in enumerate(zip(edges[:-1],edges[1:])):
        jac = (b-a)/2
        z = (a+b)/2+jac*u
        F,V,dF,radial_metric = np.asarray([coefficients(star,x,i<n) for x in z]).T
        coeffs = zfull[i*degree:i*degree+degree+1]
        value,deriv,second = B@coeffs, D@coeffs/jac, S@coeffs/jac**2
        spatial,grav,temporal = F*second+dF*deriv, V*value/F, w*w*value/F
        weight = weights*abs(jac)
        squares += [np.sum(weight*abs(spatial-grav+temporal)**2),
                    np.sum(weight*(abs(spatial)**2+abs(grav)**2+abs(temporal)**2))]
        # Reconstruct the Lorenz metric h_tA,h_rA,h_AB. Evaluate its
        # covariant divergence directly, with no weak-form gauge matrix.
        q = gaugefull[i*degree:i*degree+degree+1]
        g,gp,gpp = B@q, D@q/jac, S@q/jac**2
        h0_RW = 1j*F*(value+z*deriv)/w
        h1_RW = z*value/F
        h0 = h0_RW+1j*w*g
        h1 = h1_RW-gp+2*g/z
        h2 = -2*g
        h1p = (value+z*deriv)/F - h1_RW*dF/F - gpp + 2*gp/z - 2*g/z**2
        T = 1j*w*h0/(F**2*radial_metric)
        R = (h1p+(dF/F+2/z)*h1)/radial_metric
        H = -(ELL*(ELL+1)-2)*h2/(2*z**2)
        gauge_squares += [np.sum(weight*abs(T+R+H)**2),
                          np.sum(weight*(abs(T)**2+abs(R)**2+abs(H)**2))]
        reconstruction_error = max(reconstruction_error, np.max(abs(h0+0.5j*w*h2-h0_RW)),
                                   np.max(abs(h1+gp+h2/z-h1_RW)))
        Fa = (np.exp(star.state_at_radius(0.).Phi) if i==0 else coefficients(star,a,i<n)[0])
        Fb = coefficients(star,b,i<n)[0]
        endpoint_flux.append(np.array([Fa,Fb])*(ends@coeffs)/jac)
    flux = np.array(endpoint_flux)
    jumps = abs(flux[:-1,1]-flux[1:,0])/np.max(abs(flux))
    return {"off_grid_Lorenz_divergence_relative":float(np.sqrt(gauge_squares[0]/gauge_squares[1])),
            "RW_gauge_invariant_roundtrip_max_abs":float(reconstruction_error),
            "off_grid_L2_relative":float(np.sqrt(squares[0]/squares[1])),
            "interface_flux_jump_scaled":float(jumps[n-1]),
            "max_panel_flux_jump_scaled":float(max(jumps)),
            "last_flux_to_peak_ratio":float(abs(flux[-1,1])/np.max(abs(flux))),
            "center_dirichlet":float(abs(zfull[0])),
            "outer_dirichlet":float(abs(zfull[-1]))}


def solve(star, degree, n, start, angle, length, windows=WINDOWS, profile=None):
    edges = generate_mesh(n,start,angle,length)
    K,M,G,S,polys = matrices(star,edges,degree,n)
    out = []
    eigenvalues, vs = eig(K.toarray(),M.toarray())
    roots = star.compactness*np.sqrt(eigenvalues)
    for center in windows:
        j = np.argmin(abs(roots-center))
        k, v = roots[j], vs[:,j]
        w = k/star.compactness
        gauge = spsolve(G-w*w*M,S@v)
        kv, mv = K@v, w*w*(M@v)
        out.append(dict(k=pair(k), normalized_pencil_residual=float(
            np.linalg.norm(kv-mv)/(np.linalg.norm(kv)+np.linalg.norm(mv))),
            values_in_disk_radius_0p025=int(sum(abs(roots-center)<.025)),
            nearest_ritz_values=[pair(r) for r in roots[np.argsort(abs(roots-center))[:4]]],
            **physical_defect(star,edges,n,polys,v,gauge,w)))
        if profile is not None:
            # Reconstruct Z on exactly the historical 129-point areal grid.
            x = np.asarray(profile["x"])
            cell = np.minimum(n-1,np.floor(x*n).astype(int))
            t = 2*(x*n-cell)-1
            full = np.r_[0.,v,0.]
            local = full[cell[:,None]*degree + np.arange(degree+1)]
            Z = np.sum(sample(polys,t)*local,axis=1)
            F = np.array([coefficients(star,r,True)[0] for r in x])
            trapezoid = np.gradient(x)
            trapezoid[[0,-1]] *= .5
            zhalf = Z*np.sqrt(trapezoid/F)
            a = np.asarray(profile["profile"])
            reference = a[:,0]+1j*a[:,1]
            scalar = np.vdot(zhalf,reference)/np.vdot(zhalf,zhalf)
            out[-1]["fitted_profile_relative_difference"] = float(
                np.linalg.norm(scalar*zhalf-reference)/np.linalg.norm(reference))
            out[-1]["master_profile_overlap"] = float(abs(np.vdot(zhalf,reference))/
                (np.linalg.norm(zhalf)*np.linalg.norm(reference)))
    return dict(degree=degree,interior_elements=n,ecs_start_R=start,angle_rad=angle,
                ray_length_R=length,dofs=K.shape[0],roots=out)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    eos = KRPolytrope(100.,1.)
    star = solve_background(eos,central_h=eos.central_h_from_density(3.))
    g15 = ARTIFACTS/"G15/finite_audit.json"
    g16 = ARTIFACTS/"G16/finite_audit.json"
    g14 = ARTIFACTS/"G14/finite_audit.json"
    j15,j16,j14 = [json.loads(p.read_text()) for p in (g15,g16,g14)]
    original = j15["background"]
    current = star.summary()
    def physical_model(summary):
        return {k:v for k,v in summary["model"].items() if k!="identity"}
    assert physical_model(original) == physical_model(current)
    for key in ("central_h","radius_km","mass_geom_km","compactness","center_coefficients"):
        np.testing.assert_allclose(current[key],original[key],rtol=2e-10,atol=1e-15)
    reference = [complex(*j16["spectral"]["KR3_axial_local"]["base"]["k"]),
                 complex(*next(r for r in j14["spectral"] if r["id"]=="spacetime_axial")["candidate"])]
    fits = j15["target_comparison"]["axial_local"]
    configs = [(3,8,1.4,1.15,24),(4,12,1.4,1.15,24),(5,16,1.4,1.15,24),
               (5,16,1.4,1.30,24),(5,16,1.8,1.15,24),(5,16,1.4,1.15,32),
               (7,18,1.4,1.15,24)]
    runs = [solve(star,*params) for params in configs]
    for run in runs:
        for root,ref in zip(run["roots"],reference):
            root["reference_abs_difference"] = float(abs(complex(*root["k"])-ref))
    base = runs[2]["roots"]
    local = complex(*base[0]["k"])
    data = dict(model=star.summary(),sector="nonrotating perfect-fluid axial l=2",
        convention="k=omega Mgeom/c, exp(-i omega t), x=r/R",windows=[pair(w) for w in WINDOWS],
        references=dict(g15_runtime_identity=original["identity"], nearby_k=[pair(w) for w in reference],
            inputs={p.parent.name:sha(p) for p in (g14,g15,g16)},
            g15_IVP_local=dict(n=fits["n"],median=fits["median"],
                real_range=fits["real_range"],imag_range=fits["imag_range"],
                spectral_minus_median=pair(local-complex(*fits["median"])),
                inside_observed_rectangle=bool(fits["real_range"][0]<=local.real<=fits["real_range"][1]
                    and fits["imag_range"][0]<=local.imag<=fits["imag_range"][1])),
            g15_IVP_high=j15["dispositions"]["axial_G14_high"]),
        software=dict(numpy=np.__version__,scipy=scipy.__version__),runs=runs)
    assert data["references"]["g15_IVP_local"]["inside_observed_rectangle"]
    assert all(r["reference_abs_difference"]<1e-6 for run in runs[2:] for r in run["roots"])
    assert all(r["normalized_pencil_residual"]<1e-8 for run in runs for r in run["roots"])
    for j in (0,1):
        for key in ("off_grid_L2_relative","off_grid_Lorenz_divergence_relative",
                    "max_panel_flux_jump_scaled"):
            defects = [runs[i]["roots"][j][key] for i in (0,1,2,6)]
            assert all(a>b for a,b in zip(defects,defects[1:])), (key,defects)
        assert all(run["roots"][j]["values_in_disk_radius_0p025"]==1 for run in runs)
    g13 = ARTIFACTS/"G13/finite_audit.json"
    archived = json.loads(g13.read_text())["physical"]["enthalpy"]
    material = MaterialModel.analytic(quartic_mev=0.,susceptibility_mev=300.)
    eos13 = BackgroundEOS.from_material(material,completion="declared_analytic_to_zero")
    branches = []
    for h,records in archived["roots"].items():
        model = solve_background(eos13,central_h=float(h),max_step_h=.01)
        old = archived["backgrounds"][h]
        np.testing.assert_allclose([model.radius_km,model.mass_geom_km],
                                   [old["radius_km"],old["mass_geom_km"]],rtol=5e-12)
        row = next(r for r in records if r["sample"]["sector"]=="axial")
        x = solve(model,6,18,1.4,1.37,28.,windows=(.235-.235j,),profile=row["fine_profile"])
        difference = abs(complex(*x["roots"][0]["k"])-complex(*row["k"]))
        assert difference<1e-6 and x["roots"][0]["fitted_profile_relative_difference"]<2e-4
        branches.append(dict(h_c=float(h),historical_k=row["k"],historical_id=old["identity"],
                  current_id=model.identity,abs_difference=difference,run=x))
    data["G13_analytic_material_axial_branch"] = dict(source_sha256=sha(g13),
        profile="129 samples on x in [0.01,0.99], Z weighted by sqrt(dx/F), free complex amplitude",
        rows=branches)
    args.output.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
