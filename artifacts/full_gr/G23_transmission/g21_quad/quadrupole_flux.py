"""Isobar quadrupole of the baryon measure and its G21 continuity-block response."""
import argparse
import json
from functools import lru_cache
from pathlib import Path
import sys

import numpy as np
from numpy.polynomial.chebyshev import chebvander, Chebyshev
from numpy.polynomial.legendre import leggauss
from scipy.linalg import lstsq, pinv
from scipy.optimize import minimize_scalar
from scipy.special import gammaln, lpmv, spherical_jn

from compose_modes.background import solve_background
from compose_modes.background_adapters import EquilibriumAdapter, sha
from compose_modes.rotating_modes import Pencil, RestMassPolytrope, q_lm
from compose_modes.slow_rotation import SlowRotationBackground, point_rhs, q_at

ROOT = Path(__file__).resolve().parents[4]
EQ = ROOT / "artifacts/full_gr/G21_cubic/equilibria"
sys.path.insert(0, str(ROOT / "artifacts/full_gr/G23_global/g21_link"))
from monopole_flux import reference


def p2(mu):
    return (3 * mu * mu - 1) / 2


def hartle_fields(star, rot, x):
    coordinate_weight, circumferential_shape = [], []
    for r in x:
        u, e, p, phi, g, de = q_at(star, float(r))
        q = (u, e, p, phi, g, de)
        f = rot.fields(float(r))
        yprime = point_rhs(r, q, rot.raw(float(r)))
        h2prime = yprime[4] / rot.normalizer**2 + rot.beta * yprime[6]
        j = f["w"]
        drag_prime = f["d"]
        velocity = r**2 * np.exp(-2 * phi) * j**2 / 3
        velocity_prime = 2 * r * np.exp(-2 * phi) * j * (j + r * (drag_prime - g * j)) / 3
        uprime = 4 * np.pi * r*r * e
        lapse_den = r * (r - 2*u)
        lapse_num = u + 4 * np.pi * r**3 * p
        lapse_num_prime = uprime + 12 * np.pi * r*r*p - 4*np.pi * r**3 * (e+p)*g
        gprime = (lapse_num_prime - lapse_num/lapse_den * (2*r - 2*u - 2*r*uprime))/lapse_den
        lambda_prime = (uprime/r - u/r**2) / (1 - 2*u/r)
        xi = f["xi2"]
        xi_prime = (-h2prime - velocity_prime)/g - f["p2"] * gprime/g**2
        d = xi/r + f["k2"]
        aq = lambda_prime*xi + xi_prime + f["m2"]/(r-2*u) + 2*d - velocity
        coordinate_weight.append(aq)
        circumferential_shape.append(d)
    a, d = star.compactness * np.array([coordinate_weight, circumferential_shape])
    return a - 3*d, a, d


def weak_field_control(K, x):
    """Independent analytic n=1 Lane--Emden isobar deformation."""
    z = np.pi*x
    j0 = spherical_jn(0,z)
    j0p = spherical_jn(0,z,derivative=True)
    j0pp = -2*j0p/z-j0
    j2 = spherical_jn(2,z)
    j2p = spherical_jn(2,z,derivative=True)
    xi = 5/(3*np.pi)*j2/j0p
    xi_prime = 5/3*(j2p*j0p-j2*j0pp)/j0p**2
    predicted = xi_prime-xi/x
    rows = []
    for central_h in (.005,.001,.0003):
        star = solve_background(RestMassPolytrope(K),central_h=central_h,rtol=2e-11,max_step_h=.003)
        rot = SlowRotationBackground.solve(star,rtol=3e-11,step=.02)
        actual,_,_ = hartle_fields(star,rot,x)
        rows.append(dict(C=star.compactness,relative_l2=float(np.linalg.norm(actual-predicted)/np.linalg.norm(predicted)),
                         max_abs=float(max(abs(actual-predicted)))))
    if rows[-1]["relative_l2"] > .004 or not np.all(np.diff([r["relative_l2"] for r in rows]) < 0.):
        raise ValueError(("weak-field quadrupole failed to converge", rows))
    return dict(method="Lane-Emden shift (5/3pi) j2(pi x)/j0prime(pi x)",
                analytic=predicted.tolist(),rows=rows)


def shell_moments(bg, x, enthalpy, g, la, R, angular_nodes):
    mu, weights = leggauss(angular_nodes)
    mu, weights = (mu + 1)/2, weights/2
    # Include the equator explicitly in the same shell search.
    angles = np.r_[0., mu]
    lo = np.zeros((len(x), len(angles)))
    hi = np.broadcast_to(bg.surface(angles), lo.shape).copy()
    for _ in range(47):
        mid = (lo + hi) / 2
        hm = bg.enthalpy_at(mid/(bg.re + mid), angles)[0]
        inside = hm > enthalpy[:,None]
        lo, hi = np.where(inside, mid, lo), np.where(inside, hi, mid)
    r = (hi + lo) / 2
    s = r / (bg.re + r)
    rho, gamma, alpha, omega = bg.potentials(s, angles)
    rhop, gammap, _, omegap = bg.potentials(s, angles, ds=1)
    compactified_jacobian = bg.re / (bg.re + r)**2
    rhop *= compactified_jacobian
    gammap *= compactified_jacobian
    omegap *= compactified_jacobian
    beta = (gamma-rho)/2
    circumference = np.exp(beta)*r*np.sqrt(1-angles**2)
    f = r*np.sqrt(1-angles**2)*np.exp(-rho)
    v = (bg.Oc-omega)*f
    vp = -omegap*f + v*(1/r-rhop)
    hp = -(gammap+rhop)/2 + v*vp/(1-v*v)
    if np.any(hp >= 0.):
        raise ValueError("enthalpy shell map is not radial-monotone")
    measure = np.exp(2*alpha+beta)/np.sqrt(1-v*v)*(r/R)**2 * (-g[:,None]/hp/R)
    measure = measure[:,1:] / (x*x*np.exp(la))[:,None]
    label_squared = 1 - (circumference[:,1:]/circumference[:,:1])**2
    if np.any(label_squared <= 0.) or np.any(label_squared >= 1.) or np.any(np.diff(label_squared,axis=1) <= 0.):
        raise ValueError("circumferential angle label is not monotone")
    monopole = measure @ weights
    raw_quad = 5 * (measure @ (weights*p2(mu))) / monopole
    quad = 5 * ((measure*(3*label_squared-1)/2) @ weights) / monopole
    shape = ((circumference[:,1:]/circumference[:,:1])**2 / (1-mu*mu)-1) / (3*mu*mu)
    shape_moment = shape @ weights
    return quad, raw_quad, shape_moment


def moments(x, y, degree):
    x2 = x*x
    basis = x2[:,None] * chebvander(2*x2-1, degree)
    c, _, _, _ = lstsq(basis, y)
    return Chebyshev(c, domain=(0.,1.)), float(np.max(abs(basis@c-y)))


@lru_cache(maxsize=32)
def angular(pol, ax, m):
    def mu_matrix(l,j):
        return q_lm(max(l,j),m) if abs(l-j)==1 else 0.
    ell = np.array(pol, dtype=float)
    G = np.array([[1.5*sum(mu_matrix(l,k)*mu_matrix(k,j) for k in (j-1,j+1))
                   - 0.5*(l==j) for j in pol] for l in pol])
    grad = (6 + ell[None,:]*(ell[None,:]+1)-ell[:,None]*(ell[:,None]+1))*G/2
    tor = -3*m*np.array([[mu_matrix(l,j) for j in ax] for l in pol])
    return G, grad, tor


def angular_controls(pol, ax, m):
    """Independent associated-Legendre quadrature of all matrix entries."""
    mu, weight = leggauss(76)
    def harmonics(degrees):
        def harmonic(l):
            if l < abs(m):
                return np.zeros_like(mu)
            norm = np.sqrt((2*l+1)/2*np.exp(gammaln(l-m+1)-gammaln(l+m+1)))
            return norm*lpmv(m,l,mu)
        Y = np.array([harmonic(l) for l in degrees])
        previous = np.array([harmonic(l-1)*np.sqrt((2*l+1)*(l-m)/((2*l-1)*(l+m))) for l in degrees])
        l = np.array(degrees)[:,None]
        deriv = (l*mu*Y-(l+m)*previous)/(mu**2-1)
        return Y, deriv
    Yp, dYp = harmonics(pol)
    Ya = harmonics(ax)[0]
    G, grd, tor = angular(tuple(pol), tuple(ax), m)
    test = (Yp@(weight*p2(mu)*Yp).T, Yp@(weight*(1-mu**2)*3*mu*dYp).T,
            Yp@(-3*m*weight*mu*Ya).T)
    errors = [float(np.max(abs(x-y))) for x,y in zip((G,grd,tor),test)]
    if max(errors) > 2e-12:
        raise ValueError(("angular projection mismatch", errors))
    return dict(scalar=errors[0],polar_gradient=errors[1],axial_gradient=errors[2])


class FluxResponse:
    """Solve coupled continuity constraints with the unchanged metric elimination."""
    def __init__(self, rot, L, n):
        x = (1 - np.cos(np.pi*(np.arange(3*n)+.5)/(3*n))) / 2
        xo = (1 - np.cos(np.pi*(np.arange(3*n+3)+.27)/(3*n+3))) / 2
        self.p = Pencil(rot, 2, L, n, x)
        self.off = Pencil(rot, 2, L, n, xo, project=False)
        p = self.p
        self.base = p.A[np.char.startswith(np.asarray(p.blocks), "continuity:")]
        self.v = np.concatenate([np.arange(p.sl["V",l].start,p.sl["V",l].stop) for l in p.pol])
        self.dyn = np.char.startswith(np.asarray(p.blocks),"theta_phi:") | np.char.startswith(np.asarray(p.blocks),"rtheta:")
        self.free = p.T.copy()
        self.free[self.v] = 0
        self.A = p.A[self.dyn]
        self.B = p.B[self.dyn]
        self.invV = pinv(self.base[:,self.v], rtol=1e-13)
        self.constraint_residual = self.base@p.T

    @staticmethod
    def correction(p, poly):
        x = p.x
        a = x*x*poly(x*x)
        radial = 2*x*x*(poly(x*x)+x*x*poly.deriv()(x*x))
        G, gr, tor = angular(p.pol,p.ax,p.m)
        labels = np.asarray(p.blocks)
        H = p.samples["H"]/max(p.samples["H"])
        cols = [[],[],[]]
        for i,l in enumerate(p.pol):
            k = labels==f"continuity:{l}"
            scale = H / p.scales[k]
            values = [np.zeros((len(x),p.cols)) for _ in cols]
            for j,s in enumerate(p.pol):
                values[0][:,p.sl["W",s]] = (scale*radial*G[i,j])[:,None]*p.basis["W",s][0]
                values[1][:,p.sl["V",s]] = (scale*a*gr[i,j])[:,None]*p.basis["V",s][0]
            for j,s in enumerate(p.ax):
                values[2][:,p.sl["U",s]] = (scale*a*tor[i,j])[:,None]*p.basis["U",s][0]
            for col,value in zip(cols,values):
                col.append(value)
        return np.array([np.vstack(col) for col in cols])

    def projected(self, adjustment, eta):
        A = self.base + eta*adjustment
        X, _, rank, _ = lstsq(A[:,self.v],-A@self.free,cond=1e-13,lapack_driver="gelsy")
        if rank != len(self.v):
            raise ValueError("coupled continuity velocity solve lost rank")
        T = self.free.copy()
        T[self.v] = X
        return T

    def root(self, T, seed):
        p = self.p
        D0,D1 = self.A@T,self.B@T
        def fit(k):
            M = D0+k*D1
            z,_,_,_ = lstsq(M@p.reduced_Z,-M@p.reduced_fixed,cond=1e-13,lapack_driver="gelsy")
            z = p.reduced_fixed+p.reduced_Z@z
            return np.linalg.norm(M@z)/np.sqrt(M.shape[0]), z
        k = minimize_scalar(lambda k:fit(k)[0],bounds=(seed-.0015,seed+.0015),
                            method="bounded",options={"xatol":2e-14})
        if not k.success or abs(k.x-seed)>.00145:
            raise ValueError("branch root lies outside local bracket")
        err,z = fit(k.x)
        return float(k.x),z,float(err)

    def response(self, poly, centers, steps):
        p = self.p
        pieces = self.correction(p,poly)
        adjustment = pieces.sum(axis=0)
        off_adjustment = self.correction(self.off,poly).sum(axis=0)
        off_rows = np.char.startswith(np.asarray(self.off.blocks),"continuity:")
        out = []
        for center in centers:
            k,z,err = self.root(p.T,center)
            mode = p.T@z
            jacobian = np.column_stack(((p.D0+k*p.D1)@p.reduced_Z,p.D1@z))
            selector = (self.A+k*self.B)[:,self.v]
            slopes = []
            for d in pieces:
                # Differentiate the normal equations using the pseudoinverse
                # without forming squares of the column condition number.
                rhs = -self.invV@d@mode - self.invV@self.invV.T@(d[:,self.v].T@(self.constraint_residual@z))
                b,_,_,_ = lstsq(jacobian,-selector@rhs,cond=1e-13,lapack_driver="gelsy")
                slopes.append(float(b[-1]))
            checks = []
            for step in steps:
                tp,tm = (self.projected(adjustment,s*step) for s in (1,-1))
                kp,zp,_ = self.root(tp,center)
                km,zm,_ = self.root(tm,center)
                vp,vm = tp@zp,tm@zm
                residual = (self.off.A+kp*self.off.B)@vp
                residual[off_rows] += step*off_adjustment@vp
                overlap = lambda v:float((mode@v)**2/((mode@mode)*(v@v)))
                checks.append(dict(step=step,k_plus=kp,k_minus=km,b_fd=(kp-km)/(2*step),
                    offgrid_plus=float(max(abs(residual))),overlap_plus=overlap(vp),overlap_minus=overlap(vm)))
            out.append(dict(kappa0=k,base_dynamic_fit=err,
                 b_radial_weight=slopes[0],b_polar_angular=slopes[1],b_axial_angular=slopes[2],
                 b_tangent=sum(slopes),finite_step_checks=checks))
        return dict(lmax=p.lmax,radial=p.n,branches=out)


def main(packages, output):
    matrix = json.loads((ROOT/"specs/full_gr/rotating_mode_matrix.json").read_text())
    index = json.loads((EQ/"index.json").read_text())
    ref = json.loads((ROOT/"artifacts/full_gr/G23_development/spin/sequence_response.json").read_text())
    x = np.linspace(.035,.995,56)
    models = []
    angular_errors = angular_controls(tuple(range(3,14,2)),tuple(range(2,15,2)),2)
    for row in ref["models"]:
        C = round(1000*row["background"]["compactness"])
        star = solve_background(RestMassPolytrope(matrix["model"]["K_km2"]), central_h=row["background"]["h"],
                                rtol=2e-11, max_step_h=.003)
        rot = SlowRotationBackground.solve(star,rtol=3e-11,step=.02)
        h,g,la,_,_,_ = reference(star,rot,x)
        hartle,raw,shape = hartle_fields(star,rot,x)
        poly,error = moments(x,hartle,10)
        centers = (.59017,.43319) if C==150 else (.57911,.42265)
        levels = [FluxResponse(rot,L,n) for L,n in ((10,12),(14,16),(18,18))]
        mu, weights = leggauss(32)
        eta_check = .001
        def chart_coefficient(eta):
            label2 = 1-(1-mu**2)*(1+3*eta*shape[:,None]*mu**2)
            return 2.5*np.sum(weights*(1+eta*raw[:,None]*p2(mu))*(3*label2-1)/2,axis=1)
        remap_error = max(abs((chart_coefficient(eta_check)-chart_coefficient(-eta_check))/(2*eta_check)-hartle))
        if remap_error>1e-11:
            raise ValueError("Hartle angular Jacobian mismatch")
        data = dict(C=star.compactness,x=x.tolist(),
            hartle_circumference_quadrupole=hartle.tolist(),hartle_coordinate_quadrupole=raw.tolist(),
            hartle_circumferential_shape=shape.tolist(),hartle_profile_fit_error=error,hartle_remap_error=float(remap_error),
            hartle_responses=[p.response(poly,centers,(.002,.0007)) for p in levels], fits=[])
        for grid,limit,degree,angles in ((401,.035,10,28),(401,.017,8,36),(201,.035,10,28)):
            group = [r for r in index if r["model"].startswith(f"C{C}_N{grid}_") and .00075<r["eta"]<limit]
            eta = np.array([r["eta"] for r in group])
            vals = []
            for r in group:
                path = packages/(r["model"]+".json")
                if sha(path)!=r["manifest"]:
                    raise ValueError("G21 profile manifest identity mismatch")
                b = EquilibriumAdapter.load(path,interpolation="parity_even")
                vals.append(shell_moments(b,x,h,g,la,star.radius_km/b.L,angles))
            scale = max(eta)
            val = np.array(vals).reshape(len(eta),-1)
            coef = np.polynomial.polynomial.polyfit(eta/scale,val,2).reshape(3,3,len(x))
            slope, uncorrected, shape_slope = coef[1]/scale
            poly,err = moments(x,slope,degree)
            difference = float(np.linalg.norm(slope-hartle)/np.linalg.norm(hartle))
            ang_remap = float(np.linalg.norm(slope-(uncorrected-3*shape_slope))/np.linalg.norm(slope))
            data["fits"].append(dict(grid=grid,eta_limit=limit,degree=degree,angles=angles,
                models=[r["model"] for r in group], eta=eta.tolist(),
                intercept_linf=float(np.max(abs(coef[0,0]))),
                profile_slope=slope.tolist(),raw_slope=uncorrected.tolist(),shape_slope=shape_slope.tolist(),
                hartle_rel_l2=difference,remap_REL=ang_remap,profile_fit_linf=err,
                frequency_response=levels[1].response(poly,centers,(.0007,))))
            print(C,grid,limit,difference,ang_remap,flush=True)
        models.append(data)
    output.write_text(json.dumps(dict(scope="circumferential-angle fixed-isobar quadrupole continuity block only",
        m=2,branch_order=["sectoral","secondary"],part_order=["radial weight","polar angular","axial angular"],
        angular_projection_control=angular_errors,weak_field_control=weak_field_control(matrix["model"]["K_km2"],x),models=models),indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("packets",type=Path)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    main(args.packets,args.output)
