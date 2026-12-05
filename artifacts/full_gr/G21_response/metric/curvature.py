"""Exterior spin-frequency susceptibility of the spin -2 stellar curvature trace."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh
from scipy.special import eval_jacobi, hyp2f1, roots_legendre


ROOT = Path(__file__).resolve().parents[4]
SPIN = -2
M = 2
HARMONICS = np.arange(2, 16)


def static(C, ell, r):
    power = -ell-SPIN-1
    a, b, c = -power, -power-SPIN, 2*ell+2
    z = 2*C/r
    return power-z*a*b/c*hyp2f1(a+1,b+1,c+1,z)/hyp2f1(a,b,c,z)


def integrate(rhs, outer, initial, rtol=3e-12):
    sol = solve_ivp(rhs, (np.log(outer), 0), initial, method="DOP853",
                    rtol=rtol, atol=rtol*0.01)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.y[:, -1]


def variations(C, ell, m, outer):
    """Riccati flow for D0, D_a, D_w, D_aw and coefficient of w^2."""
    s = SPIN
    lap = ell*(ell+1)
    sep = lap-s*(s+1)
    sep1 = -2*m*(1+s*s/lap)
    def rhs(t, y):
        r = np.exp(t)
        delta = r*(r-2*C)
        scale = r*r/delta
        coeff = 1-2*(s+1)*r*(r-C)/delta
        p, pa, pw, paw, pww = y
        tangent = coeff-2*p
        va = 2j*s*(r-C)*m/delta
        vw = -2j*s*(r-C)*scale+4j*s*r
        vaw = -2*m*scale-sep1
        return np.array([
            (coeff-p)*p+scale*sep, tangent*pa-scale*va,
            tangent*pw-scale*vw, tangent*paw-2*pa*pw-scale*vaw,
            tangent*pww-pw*pw-scale**2*r*r,
        ])
    return integrate(rhs, outer, np.array([static(C,ell,outer),0,0,0,0],complex))


def angular_element(ell, m):
    """Neighbor entry of cos(theta) between ell and ell+1, Jacobi phase."""
    j = ell+1
    return np.sqrt((j*j-m*m)*(j*j-SPIN**2))/(j*np.sqrt(4*j*j-1))


def angular_basis(m, upper=19):
    # Independent quadrature of the angular potential in a normalized spin
    # Jacobi basis. The last numerical test uses complex spheroidicity.
    ell = np.arange(max(abs(SPIN), abs(m)), upper+1)
    u, weights = roots_legendre(80)
    alpha, beta = abs(m+SPIN), abs(m-SPIN)
    functions = np.array([eval_jacobi(l-ell[0],alpha,beta,u) for l in ell])
    weights = weights*(1-u)**alpha*(1+u)**beta
    functions /= np.sqrt((functions**2@weights))[:,None]
    mu = (functions*(weights*u))@functions.T
    mu2 = (functions*(weights*u*u))@functions.T
    return ell, mu, mu2


def angular_spectrum(m, c, matrices):
    ell, mu, mu2 = matrices
    operator = np.diag(ell*(ell+1)-SPIN*(SPIN+1))+2*c*SPIN*mu-c*c*mu2
    if np.isrealobj(operator):
        eigenvalues, vectors = eigh(operator)
    else:
        eigenvalues, vectors = np.linalg.eig(operator)
        order = np.argsort(eigenvalues.real)
        eigenvalues, vectors = eigenvalues[order], vectors[:,order]
    return eigenvalues+c*c-2*m*c, vectors


def outgoing_trace(C, ell, m, a, w, outer, matrices):
    """Integrate the unexpanded *linear* radial equation from large radius."""
    s = SPIN
    sep = angular_spectrum(m,a*w,matrices)[0][ell-matrices[0][0]]
    def rhs(t, y):
        r = np.exp(t)
        delta = r*(r-2*C)+a*a
        K = (r*r+a*a)*w-a*m
        potential = (K*K-2j*s*(r-C)*K)/delta+4j*s*w*r-sep
        return [y[1], (1-2*(s+1)*r*(r-C)/delta)*y[1]-r*r*potential/delta*y[0]]
    # R_up ~ r^(-2s-1) exp(i*w*r*) at Im(w)>0. At w=0 choose
    # the decaying power; the outer-boundary seed error dies inward.
    initial = -2*s-1+1j*w*(outer+2*C) if w != 0 else -ell-s-1
    y = integrate(rhs,outer,np.array([1,initial],complex),rtol=5e-13)
    return y[1]/y[0]


def independent(C, ell, tangent, matrices):
    # Four small positive imaginary frequencies isolate the retarded branch.
    rows = []
    for h in (.004,.002):
        for extent in (25.,35.):
            qs = np.array([.024,.012,.006,.003])
            def a_odd(q):
                outer = extent/q if q else 2000.
                hi = outgoing_trace(C,ell,M,h,1j*q,outer,matrices)
                lo = outgoing_trace(C,ell,M,-h,1j*q,outer,matrices)
                return (hi-lo)/(2*h)
            intercept = a_odd(0)
            mixed = np.array([((a_odd(q)-intercept)/(1j*q)).real for q in qs])
            # Extrapolate q -> 0 twice, with independently observed step drift.
            q_limit = np.polyfit(qs,mixed,3)[-1]
            q_limit_last3 = np.polyfit(qs[1:],mixed[1:],2)[-1]
            rows.append(dict(a_step=h,extent=extent,mixed=mixed.tolist(),
                             q=qs.tolist(),cubic_q_limit=float(q_limit),
                             quadratic_q_limit_last3=float(q_limit_last3),
                             D_a_imag=float(intercept.imag)))
    finer = rows[-1]["cubic_q_limit"]
    richardson = (4*finer-rows[1]["cubic_q_limit"])/3
    err = abs(richardson-tangent[3].real)
    if err>1e-6:
        raise ValueError(("retarded mixed derivative",C,ell,err))
    return dict(runs=rows,mixed_double_extrapolate=richardson,abs_difference=err)



def weyl_test(C, angular, expected):
    # Use four harmonics and compare the internal 2<->3 and 3<->4 entries.
    # Neighbor coupling is exact at first order in this projection.
    size = 4
    ell, mu, _ = angular
    mu = mu[:size,:size]
    identity = np.eye(size)
    index = ([1,0,2,1],[0,1,1,2])
    checks = []
    for h in (.004,.002):
        def sphere(a,q):
            up = []
            for l in ell[:size]:
                up.append(outgoing_trace(C,l,M,a,1j*q,35/q if q else 2000.,angular))
            spheroid = angular_spectrum(M,1j*q*a,angular)[1][:size,:size]
            inverse_radius = np.linalg.inv(identity-1j*a*mu)
            transform = np.linalg.matrix_power(inverse_radius,4)@spheroid
            return -4*inverse_radius+(transform*up)@np.linalg.inv(transform)
        def odd(q):
            return (sphere(h,q)-sphere(-h,q))/(2*h)
        base = odd(0)
        qs = [.024,.012,.006,.003]
        slopes = [((odd(q)-base)/(1j*q))[index].real for q in qs]
        intercept = np.polyfit(qs,slopes,3)[-1]
        checks.append(dict(a_step=h,extrapolated=intercept.tolist()))
    best = (4*np.array(checks[1]["extrapolated"])-checks[0]["extrapolated"])/3
    error = float(max(abs(best-expected)))
    if error>2e-6:
        raise ValueError(("Weyl trace check",error))
    return dict(output_input=["3,2","2,3","4,3","3,4"],runs=checks,
                double_extrapolate=best.tolist(),max_error=error)


def main(output):
    angular = angular_basis(M)
    eig_checks = []
    for h in (.01,.003):
        ep, vp = angular_spectrum(M,h,angular)
        em, vm = angular_spectrum(M,-h,angular)
        # An arbitrary real diagonal trace tests the basis commutator.
        values = -np.sqrt(angular[0]+.25)
        mixed_num = ((vp*values)@vp.T-(vm*values)@vm.T)/(2*h)
        comparisons=[]
        slopes=[]
        for j,l in enumerate(HARMONICS[:-1]):
            delta = -2*(l+1)
            connection = 2*SPIN*angular_element(l,M)/delta
            exact = connection*(values[j]-values[j+1])
            comparisons.append(abs(exact-mixed_num[j+1,j]))
            slopes.append(abs((ep[j]-em[j])/(2*h)+2*M*(1+SPIN**2/(l*(l+1)))))
        eig_checks.append(dict(step=h,max_neighbor_error=float(max(comparisons)),
                               max_separation_slope_error=float(max(slopes))))
    if max(eig_checks[-1]["max_neighbor_error"],eig_checks[-1]["max_separation_slope_error"])>1e-5:
        raise ValueError("angular sensitivity")
    previous = json.loads((ROOT/"artifacts/full_gr/G23_development/spin/sequence_response.json").read_text())
    leading = json.loads((ROOT/"artifacts/full_gr/G21_cubic/metric_inertia/results.json").read_text())
    flat_error = []
    for l in HARMONICS:
        actual = variations(0,l,M,2000.)
        analytic = [-l-SPIN-1,1j*SPIN*M/(l+1),1j*SPIN/l,0,(1-(SPIN/l)**2)/(2*l-1)]
        flat_error.append(max(abs(actual-analytic)))
    if max(flat_error)>1e-8:
        raise ValueError("flat radial coefficients")
    rows = []
    for seq, modes in zip(previous["models"],leading["models"]):
        bg = seq["background"]
        C = bg["compactness"]
        # .5 Omega J per alpha^2 = I_geom/(2 R0^2).
        inertia = 2*bg["half_OmegaJ_per_alpha2_km"]/bg["radius_km"]
        traces = np.array([variations(C,l,M,2000.) for l in HARMONICS])
        coarse = np.array([variations(C,l,M,700.) for l in HARMONICS])
        static_error = max(abs(traces[:,0]-static(C,HARMONICS,1)))
        extent_difference = np.max(abs(traces-coarse),axis=0)
        if static_error>1e-10 or extent_difference[3]>1e-8:
            raise ValueError(("variational boundary control",static_error,extent_difference))
        diag = traces[:,3].real
        modal = []
        for mode in modes["runs"][-1]["base"]:
            k = mode["kappa"]
            rate = inertia*(M-k)
            modal.append(dict(kappa0=k,a_w_per_eta=rate,D22_eta_mixed=float(rate*diag[0])))
        neighbors = [float(2*SPIN*angular_element(l,M)/(-2*(l+1))*
                           (traces[j,0]-traces[j+1,0]).real) for j,l in enumerate(HARMONICS[:-1])]
        # Apply psi4=(x-i*a*cos(theta))^-4 times the separated field.
        # The commutator with D_w is antisymmetric, unlike spheroidal mixing.
        comm = np.array([-4*angular_element(l,M)*(traces[j,2]-traces[j+1,2]).imag
                         for j,l in enumerate(HARMONICS[:-1])])
        forward = neighbors+comm
        backward = neighbors-comm
        weyl = weyl_test(C,angular,np.ravel(np.column_stack((forward[:2],backward[:2]))))
        parity = variations(C,2,-M,2000.)
        parity_error = max(abs(parity[[1,3]]+traces[0,[1,3]]))
        if parity_error>2e-10:
            raise ValueError("m reversal")
        checks = {str(l):independent(C,l,traces[l-2],angular) for l in (2,3,4)}
        rows.append(dict(compactness=C,I_geom_over_R3=inertia,ell=HARMONICS.tolist(),
                         D0=traces[:,0].real.tolist(),D_a_imag=traces[:,1].imag.tolist(),
                         D_w_imag=traces[:,2].imag.tolist(),D_aw=diag.tolist(),
                         D_w2=traces[:,4].real.tolist(),D_aw_neighbors=neighbors,
                         branch_order=["sectoral","secondary"],branches=modal,
                         max_static_error=float(static_error),extent_absolute_difference=extent_difference.tolist(),
                         psi4_aw_output_ell_plus1_input_ell=forward.tolist(),
                         psi4_aw_output_ell_input_ell_plus1=backward.tolist(),psi4_test=weyl,
                         m_reversal_error=float(parity_error),independent=checks))
    result=dict(variable="D = x R'_{-2}/R_{-2} at x=1 in the exterior Kinnersley radial variable",
                scope="vacuum mixed a*w curvature admittance; frequency b requires interior matching",
                angular_checks=eig_checks,flat_max_error=float(max(flat_error)),models=rows)
    output.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    main(parser.parse_args().output)
