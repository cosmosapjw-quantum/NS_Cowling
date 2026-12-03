"""Static conformal metric response to the scalar pressure forcing of inertial modes."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import solve_ivp
from scipy.linalg import solve
from scipy.optimize import brentq, minimize_scalar
from scipy.special import eval_jacobi, gammaln, lpmv

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(HERE.parents[1] / "G21_cubic/finite_spin"))
from compose_modes.rotating_modes import Pencil
from spherical_limit import pencil, RestMassPolytrope, SlowRotationBackground, solve_background


def radial_grid(star, rot, count):
    """r is areal and s is isotropic, both in units of the nonrotating areal radius."""
    c = star.compactness
    surface = (1-c+np.sqrt(1-2*c))/2
    def ratio_prime(r, _):
        if r < 1e-8:
            return [0.]
        state = star.state_at_enthalpy(0.) if r == 1. else star.state_at_radius(float(r*star.radius_km))
        return [np.expm1(state.Lambda)/r]
    ratio = solve_ivp(ratio_prime, (1., 0.), [np.log(surface)], dense_output=True,
                      rtol=2e-12, atol=3e-14, max_step=.01)
    if not ratio.success:
        raise RuntimeError(ratio.message)
    x, weights = leggauss(count)
    x, weights = (1+x)/2, weights/2
    r = np.array([brentq(lambda r:r*np.exp(ratio.sol(r)[0])-v*surface,0,1,
                         xtol=1e-14) for v in x])
    states = [star.state_at_radius(float(t*star.radius_km)) for t in r]
    fields = [rot.raw(float(t))[:2]/rot.normalizer for t in r]
    h, alpha, lam, grad = np.array([(np.exp(st.h),np.exp(st.Phi),st.Lambda,
                                    st.dPhi_dr*star.radius_km) for st in states]).T
    psi = np.sqrt(r/(x*surface))
    k = star.eos.K/star.radius_km**2
    n = (h-1)/(2*k)
    p = k*n*n
    w, wp = np.array(fields).T
    return dict(x=x, r=r, weights=weights, surface=surface, psi=psi, h=h, alpha=alpha,
                lam=lam, grad=grad, n=n, p=p, e=n+p, hp=2*k, drag=w, dragp=wp)


def scalar_response(g, ell, forcing, degree):
    """Linearized Hamiltonian and maximal-slice lapse, at prescribed delta(alpha h)."""
    x, psi, a, h, n, p, e = [g[k] for k in ("x","psi","alpha","h","n","p","e")]
    hp, surface = g["hp"], g["surface"]
    v = a*psi
    t, dt = e+6*p, h+6*n*hp
    y = 2*x*x-1
    beta = ell+.5
    polys = np.array([eval_jacobi(j,0,beta,y) for j in range(degree)]).T
    dpolys = np.column_stack([np.zeros_like(x)]+[
        2*x*(j+beta+1)*eval_jacobi(j-1,1,beta+1,y) for j in range(1,degree)])
    basis = x[:,None]**ell*polys
    dbasis = ell/x[:,None]*basis + x[:,None]**ell*dpolys
    weights = g["weights"]
    volume = weights*x*x
    robin = (ell+1)*np.ones((degree,degree))  # each basis function is one at the surface
    lap = dbasis.T@((volume)[:,None]*dbasis) + ell*(ell+1)*basis.T@(weights[:,None]*basis) + robin
    factor = 2*np.pi*surface**2*volume
    local = 1/(a*hp)
    du, dv = h/(psi*hp), -h/(v*hp)
    def mult(z):
        return basis.T@((factor*z)[:,None]*basis)
    system = np.block([[lap-mult(5*psi**4*e+psi**5*h*du), -mult(psi**5*h*dv)],
                       [mult(4*v*psi**3*t+v*psi**4*dt*du), lap+mult(psi**4*t+v*psi**4*dt*dv)]])
    pressures = np.column_stack((forcing, x**ell*(1+.7*x*x)))
    rhs = np.vstack((basis.T@((factor*psi**5*h*local)[:,None]*pressures),
                    -basis.T@((factor*v*psi**4*dt*local)[:,None]*pressures)))
    coeff = solve(system,rhs)
    u, z = (basis@j for j in np.split(coeff,2))
    extra = (psi**6*du+6*psi**5*n)[:,None]*u+(psi**6*dv)[:,None]*z
    bilinear = pressures.T@((volume*surface**3)[:,None]*extra)
    denom = np.sqrt(abs(bilinear[0,0]*bilinear[1,1]))
    reciprocity = abs(bilinear[0,1]-bilinear[1,0])/max(denom,1e-30)
    bare = (volume*surface**3*psi**6*local)@(forcing**2)
    return float(bilinear[0,0]), float(bare), float(reciprocity)


def harmonic(ell, mu):
    m = 2
    norm = np.sqrt((2*ell+1)/2*np.exp(gammaln(ell-m+1)-gammaln(ell+m+1)))
    p = norm*lpmv(m,ell,mu)
    prev = norm*lpmv(m,ell-1,mu) if ell>m else 0.
    return p,(ell*mu*p-(ell+m)*prev)/np.sqrt(1-mu*mu)


def project(g, mode, vec, kappa, degree, leading_gr):
    m = 2
    mu, wg = leggauss(40)
    sn = np.sqrt(1-mu**2)
    r, w, wp, h, a = [g[k] for k in ("r","drag","dragp","h","alpha")]
    fields = mode.profile(vec,r)
    rad, th, az = (np.zeros((len(r),len(mu))) for _ in range(3))
    metric_th = np.zeros_like(th)
    metric_az = np.zeros_like(az)
    correction = np.zeros_like(r)
    shell_grad = 4*np.pi*r*g['n']*h*np.exp(2*g['lam'])  # Phi' + Lambda'
    for ell in range(m,mode.lmax+1):
        y, dy = harmonic(ell,mu)
        if ("U",ell) in fields:
            u = fields["U",ell][:,None]/r[:,None]**2
            if leading_gr:
                metric = fields['h',ell][:,None]/r[:,None]**2
                metric_th += metric*(m*y/sn)
                metric_az += metric*(dy/sn)
                correction += ell*(ell+1)*fields['U',ell]*fields['h',ell]/r**2
            th += u*(m*y/sn)
            az += u*(dy/sn)
        elif ("V",ell) in fields:
            v = fields["V",ell][:,None]/r[:,None]**2
            if leading_gr:
                correction -= 4*r*shell_grad*(fields['W',ell]/r)**2/(ell*(ell+1))
            rad += (fields["W",ell]/r)[:,None]*y
            th += v*dy
            az += v*(m*y/sn**2)
    inertia = np.exp(2*g["lam"])[:,None]*rad**2 + r[:,None]**2*(th**2+sn**2*az**2)
    measure = g["weights"]*g["surface"]**3*g["x"]**2
    mass = float((measure*g["psi"]**6*g["n"]*h/a)@(inertia@wg+correction))
    grad_l = h/a * (r*r*(wp-2*w*g["grad"])+2*r*w)
    l = h/a*r*r*w
    euler = -kappa/m*(-kappa*(h/a*r*r)[:,None]*sn**2*(az+metric_az) + grad_l[:,None]*sn**2*rad
                      +2*l[:,None]*mu*sn*th)
    rows = []
    theta_force = kappa**2*(h/a*r*r)[:,None]*(th+metric_th)-2*kappa*l[:,None]*mu*sn*az
    theta_reconstructed = np.zeros_like(euler)
    reconstructed = np.zeros_like(euler)
    for ell in range(3,mode.lmax+2,2):
        y, dy = harmonic(ell,mu)
        force = euler@(wg*y)
        reconstructed += force[:,None]*y
        theta_reconstructed += force[:,None]*dy
        extra, bare, symmetry = scalar_response(g,ell,force,degree)
        rows.append(dict(ell=ell, compliance_increase=extra, bare_compliance=bare,
                         reciprocity_relative=symmetry))
    err = np.sqrt((measure@((euler-reconstructed)**2@wg))/(measure@(euler**2@wg)))
    theta_error = np.sqrt((measure@((theta_force-theta_reconstructed)**2@wg))/(measure@(theta_force**2@wg)))
    return mass, rows, float(err), float(theta_error)


def measure(hc, centers, trunc, scalar_n, quad, leading_gr):
    star = solve_background(RestMassPolytrope(160.7001460058232),central_h=hc,rtol=2e-11,max_step_h=.003)
    rot = SlowRotationBackground.solve(star,rtol=3e-11,step=.02)
    lmax, nmode = trunc
    grid = (1-np.cos(np.pi*(np.arange(3*nmode)+.5)/(3*nmode)))/2
    mode = Pencil(rot,2,lmax,nmode,grid) if leading_gr else pencil(rot,nmode,lmax,grid)
    bg = radial_grid(star,rot,quad)
    results = []
    for label, center in zip(("secondary","sectoral"),centers,strict=True):
        root = minimize_scalar(lambda t:mode.fit(t)[0],bounds=(center-.0015,center+.0015),
                               method="bounded",options={"xatol":2e-13})
        if not root.success or abs(root.x-center)>.00145:
            raise RuntimeError((center,root.x))
        _, vec, _ = mode.fit(root.x)
        mass, rows, recon, cross = project(bg,mode,vec,root.x,scalar_n,leading_gr)
        extra = sum(j["compliance_increase"] for j in rows)
        bare = sum(j["bare_compliance"] for j in rows)
        b = -star.compactness*extra/(root.x*mass)
        results.append(dict(family=label, kappa0=root.x, mass_norm=mass, harmonics=rows,
                       relative_compliance_increase=extra/bare, delta_b_scalar=b,
                       b_fixed_metric_compliance=-star.compactness*bare/(root.x*mass),
                       pressure_angular_reconstruction=recon,theta_euler_relative=cross))
    return dict(reference='GR' if leading_gr else 'Cowling', C=star.compactness,hc=hc,lmax=lmax,mode_radial=nmode,scalar_radial=scalar_n,
                quadrature=quad,branches=results)


def main(output):
    models = json.loads((ROOT/"artifacts/full_gr/G23_development/spin/sequence_response.json").read_text())["models"]
    inputs = [(.0003,(.5172,.66645),False),(.0001,(.5173,.6666),False)]
    for m, fixed, gr in zip(models,((.41572,.54582),(.40350,.53128)),
                            ((.43319,.59017),(.42265,.57911)),strict=True):
        inputs += [(m["background"]["h"], fixed, False),(m["background"]["h"], gr, True)]
    results = []
    for h, centers, gr in inputs:
        for trunc, order, quad in [((12,14),10,48),((16,17),16,72)]:
            result = measure(h,centers,trunc,order,quad,gr)
            results.append(result)
            print(result["C"],trunc,[(p["delta_b_scalar"],p["pressure_angular_reconstruction"])
                                    for p in result["branches"]],flush=True)
    fine = [r for r in results if r["lmax"]==16]
    weak = [r for r in fine if r["C"]<.001]
    intercept = [float(np.polynomial.polynomial.polyfit([r["C"] for r in weak],
                     [r["branches"][i]["delta_b_scalar"] for r in weak],1)[0]) for i in range(2)]
    # Independent Euler–Poisson minus Cowling secondary and analytic sectoral controls.
    independent = [.379598815-.387999533, .3984339995898256-.4525019892]
    if max(abs(np.array(intercept)-independent))>3e-6:
        raise RuntimeError(("weak-field response",intercept,independent))
    for row in results:
        for branch in row["branches"]:
            if branch["mass_norm"]<=0 or branch["theta_euler_relative"]>.0011:
                raise RuntimeError(("leading angular Euler consistency",row["C"],branch["family"]))
            if max(j["reciprocity_relative"] for j in branch["harmonics"])>1e-10:
                raise RuntimeError("loss of static scalar reciprocity")
    output.write_text(json.dumps(dict(weak_field_intercept=intercept,
                           independent_euler_poisson_minus_cowling=independent,sequence="leading Cowling and GR modes; density-induced polar conformal constraints only",
                           rows=results),indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    args=argparse.ArgumentParser(description=__doc__)
    args.add_argument("output",type=Path)
    main(args.parse_args().output)
