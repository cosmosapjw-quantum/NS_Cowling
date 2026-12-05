"""Conservative Newtonian n=1 inertial branches with exterior-matched Euler--Poisson gravity."""
import argparse
from functools import lru_cache
import json
from pathlib import Path
import sys

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import cholesky, eig, solve_triangular, svd
from scipy.optimize import minimize_scalar
from scipy.special import eval_jacobi, gammaln, lpmv, spherical_jn

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "G21_cubic/finite_spin"))
from inertial_ritz import columns
from newtonian_limit import equilibrium, lmo_cowling
from spherical_limit import pencil, RestMassPolytrope, solve_background, SlowRotationBackground


@lru_cache(maxsize=1)
def harmonic_template():
    # Tiny positive compactness permits use of the independent harmonic pencil.
    star = solve_background(RestMassPolytrope(160.7001460058232), central_h=0.0001,
                            rtol=2e-11, max_step_h=0.000004)
    rotation = SlowRotationBackground.solve(star, rtol=3e-11, step=0.02)
    n = 15
    x = (1 - np.cos(np.pi * (np.arange(3*n) + 0.5)/(3*n))) / 2
    p = pencil(rotation, n, 12, x)
    k = minimize_scalar(lambda v: p.fit(v)[0], method="bounded", bounds=(.516,.519),
                        options={"xatol": 2e-13}).x
    error, vector, _ = p.fit(k)
    return p, vector, dict(C=star.compactness, kappa=k, fit=error)


def templates(pt, q):
    p, vector, _ = harmonic_template()
    radii = (leggauss(q)[0] + 1) / 2
    prof = p.profile(vector, radii)
    R, z = pt["R"], pt["z"]
    r = np.hypot(R, z)
    mu, st = z / r, R / r
    ur, ut, up = np.zeros((3, len(r)))
    for l in range(2, p.lmax+1):
        norm = np.sqrt((2*l+1)/(4*np.pi)*np.exp(gammaln(l-1)-gammaln(l+3)))
        Y = norm*lpmv(2,l,mu)
        prev = norm*lpmv(2,l-1,mu) if l>2 else 0.
        deriv = (l*mu*Y-(l+2)*prev)/st
        if ("U", l) in prof:
            U = np.repeat(prof["U",l]/radii,q)
            ut += U*2*Y/st
            up += U*deriv
        else:
            W = np.repeat(prof["W",l]/radii,q)
            V = np.repeat(prof["V",l]/radii,q)
            ur += W*Y
            ut += V*deriv
            up += V*2*Y/st
    return {"sectoral": (R*z,-R**2,R*z/R),
            "secondary": (ur*st+ut*mu,ur*mu-ut*st,up/R)}


def radial_trial(x, ell, count, derivative=False):
    # Jacobi weights regularize the radial Gram matrix at higher ell.
    t = 2*x*x-1
    a = ell+.5
    polys = np.asarray([eval_jacobi(j,0,a,t) for j in range(count)]).T
    if not derivative:
        return x[:,None]**ell*polys
    deriv = np.zeros_like(polys)
    for j in range(1,count):
        deriv[:, j] = .5*(j+1+a)*eval_jacobi(j-1,1,a+1,t)
    return ell*x[:,None]**(ell-1)*polys + 4*x[:,None]**(ell+1)*deriv


def poisson_blocks(pt, source, lmax, count, cap):
    # The normalized angular harmonics have integral Y_l^2 dmu = 1 on [0,1].
    r = np.hypot(pt["R"],pt["z"])
    mu = pt["z"]/r
    boundary = cap*pt["re"]
    if r.max() >= boundary:
        raise ValueError("vacuum matching sphere crosses matter")
    t,w = leggauss(lmax+2*count+4)
    x,w = (t+1)/2,w/2
    result = []
    for ell in range(3,lmax+1,2):
        norm = np.sqrt((2*ell+1)*np.exp(gammaln(ell-1)-gammaln(ell+3)))
        Y = norm*lpmv(2,ell,mu)
        R = radial_trial(x,ell,count)
        dR = radial_trial(x,ell,count,True)
        # Vacuum harmonic at r>B is (B/r)^(ell+1); its surface energy is B(ell+1).
        gram = boundary*((dR.T*(w*x*x))@dR + ell*(ell+1)*(R.T*w)@R + (ell+1))
        shape = radial_trial(r/boundary,ell,count)
        F = (shape.T*(pt["weightD"]*Y))@source
        result.append(solve_triangular(cholesky(gram,lower=True),F,lower=True))
    return result


def solve(pt, degree, q, flux, lmax, count, cap, fractions):
    ur, uz, az, div = columns(pt, degree, 2, flux)
    R, w, om = pt["R"], pt["weightD"], pt["Om"]
    sw = np.sqrt(w)
    kinetic = np.vstack((sw[:,None]*ur, sw[:,None]*uz, (sw*R)[:,None]*az))
    U, s, Vh = svd(kinetic,full_matrices=False)
    keep = s > s[0]*1e-10
    U = U[:,keep]
    T = Vh[keep].T / s[keep]
    source = div@T
    pressure = np.sqrt(w*pt["cs2"])[:,None]*source
    radial = sw[:,None]*(ur@T)
    azimuthal = (sw*R)[:,None]*(az@T)
    gyro = -2*(radial.T@azimuthal + azimuthal.T@radial)
    Kp = pressure.T@pressure/om**2
    B = poisson_blocks(pt,source,lmax,count,cap)
    G = 4*np.pi*sum(k.T@k for k in B)/om**2
    projected = {}
    for name,(u,v,f) in templates(pt,q).items():
        t = np.concatenate([sw*u,sw*v,sw*R*f])
        projected[name]= (t/np.linalg.norm(t))@U
    rows = []
    I = np.eye(len(Kp))
    for frac in fractions:
        K = Kp-frac*G
        vals, Z = eig(np.block([[np.zeros_like(I),I],[K,-gyro]]))
        mask = (vals.real > .1) & (vals.real < 1.1) & (abs(vals.imag)<1e-7)
        vals = vals[mask].real
        Z = Z[:len(K),mask].real
        Z /= np.linalg.norm(Z,axis=0)
        for name,t in projected.items():
            overlaps = abs(t@Z)**2
            i = np.argmax(overlaps)
            k,u=vals[i],Z[:,i]
            defect=np.linalg.norm(K@u-k*gyro@u-k*k*u)/k**2
            rows.append(dict(branch=name, gravity=frac, kappa=k, template_overlap2=overlaps[i],
                             runner_up=np.sort(overlaps)[-2], residual=defect,
                             density_pressure_norm_per_Omega2=np.linalg.norm(pressure@u)/om**2,
                             dkappa_dgravity_by_l=[-4*np.pi*float(np.linalg.norm(kb@u))**2/
                                                   (om**2*(u@gyro@u+2*k)) for kb in B],
                             multipole_energy_per_Omega4=[4*np.pi*float(np.linalg.norm(kb@u))**2/om**4 for kb in B]))
    return rows


def exact_sectoral():
    # Forced Helmholtz interior with continuity of the Newtonian potential and its
    # radial gradient to the decaying exterior, for the imposed U=r^3 harmonic.
    l = 3
    x, weights = leggauss(72)
    x, weights = (x+1)/2, weights/2
    amplitude = (2*l+1)/(np.pi*spherical_jn(l-1,np.pi))
    enthalpy = amplitude*spherical_jn(l,np.pi*x)
    ratio = (weights @ (x**5 * enthalpy))/(weights @ (x**8))
    inner = 1-amplitude*spherical_jn(l,np.pi)
    slope = l-amplitude*np.pi*spherical_jn(l,np.pi,derivative=True)
    cow = lmo_cowling()
    return dict(enthalpy_amplitude=amplitude, compression_ratio=ratio,
                potential_robin=slope+(l+1)*inner, b=cow["shape"]+cow["compression"]*ratio)


def gravity_continuation():
    nodes, weights = leggauss(6)
    fractions = [0.,*((nodes+1)/2),1.]
    outputs = []
    for eta in (.0005,.002):
        rows = solve(equilibrium(eta,44),6,44,True,11,12,1.,fractions)
        for branch in ("sectoral","secondary"):
            selected = [r for r in rows if r["branch"]==branch]
            partial = weights @ np.array([r["dkappa_dgravity_by_l"] for r in selected[1:-1]]) / 2
            shift = selected[-1]["kappa"] - selected[0]["kappa"]
            outputs.append(dict(eta=eta,branch=branch,frequency_difference=shift,
                                integrated_difference=float(sum(partial)), l=list(range(3,12,2)),
                                b_difference_secant_by_l=(partial/eta).tolist(),
                                squared_overlap_min=min(r["template_overlap2"] for r in selected)))
    return outputs


def verify(result):
    fine = [r for r in result["fits"] if r["quadrature"]==44 and r["flux"] and r["spins"]==3]
    if len(fine)!=4 or len(result["runs"])!=120 or len(result["fits"])!=48:
        raise ValueError("incomplete spin or resolution scan")
    exact = result["analytic_self_gravity"]
    if abs(exact["potential_robin"])>1e-12:
        raise ValueError("Helmholtz surface mismatch")
    for r in fine:
        if r["overlap2_min"] < .99999:
            raise ValueError("branch overlap")
        if r["branch"]=="sectoral":
            benchmark = exact["b"] if r["gravity"] else result["sectoral_cowling_integral"]["b"]
            if abs(r["b"]-benchmark)>2e-6:
                raise ValueError("sectoral integral")
        elif r["gravity"] and abs(r["b"]/.37950-1)>.0004:
            raise ValueError("Yoshida--Lee secondary")
    for r in result["continuation"]:
        if abs(r["integrated_difference"]-r["frequency_difference"])>2e-9:
            raise ValueError("gravity coupling integration")
    return True


def run(cases):
    rows, fits = [], []
    spins = [.0005,.001,.002,.004,.008]
    for degree,q,flux,lmax,count,cap in cases:
        key=dict(fluid_degree=degree, quadrature=q, flux=flux, potential_lmax=lmax,
                 potential_radial=count, matching_radius_over_Re=cap)
        for eta in spins:
            pt=equilibrium(eta,q)
            obs=solve(pt,degree,q,flux,lmax,count,cap,(0.,1.))
            for r in obs:
                rows.append(dict(**key,eta=eta,**r))
        sample = rows[-4*len(spins):]
        for branch in ("sectoral","secondary"):
            for gravity in (0.,1.):
                selected=[r for r in sample if r["branch"]==branch and r["gravity"]==gravity]
                freq=[r["kappa"] for r in selected]
                for nspins in (3,5):
                    c=np.polynomial.polynomial.polyfit(spins[:nspins],freq[:nspins],2)
                    fits.append(dict(**key,branch=branch,gravity=gravity,spins=nspins,
                                     intercept=c[0],b=c[1],
                                     overlap2_min=min(r["template_overlap2"] for r in selected[:nspins])))
        print(key,[(r["branch"],r["gravity"],round(r["b"],8),round(r["overlap2_min"],6))
                   for r in fits[-8:] if r["spins"]==3],flush=True)
    return dict(approximation="Newtonian conservative Euler-Poisson on O(Omega^2) equilibrium",
                sign="kappa=-omega_co/Omega; eta=Omega^2 R0^3/(G M0); fixed central enthalpy",
                equilibrium_units=dict(G=1,R0=1,rho_c=1,K=2/np.pi,M0=4/np.pi),
                template=harmonic_template()[-1],sectoral_cowling_integral=lmo_cowling(),
                analytic_self_gravity=exact_sectoral(), continuation=gravity_continuation(),
                literature=dict(Yoshida_Lee_2000_table1={"doi":"10.1086/308312","sectoral":[.66667,.39827],
                                                         "secondary":[.51734,.37950]},
                                LMO_1999={"doi":"10.1103/PhysRevD.60.064006","sectoral_b":.29882550*4/3}),
                runs=rows,fits=fits)


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output",type=Path,default=HERE/"results.json")
    ap.add_argument("--verify",action="store_true",help="check an existing result file")
    args=ap.parse_args()
    if args.verify:
        verify(json.loads(args.output.read_text()))
        sys.exit(0)
    cases=[(4,36,False,9,9,1.),(6,44,False,11,12,1.),(4,36,True,9,9,1.),
           (6,44,True,11,12,1.),(6,48,True,7,8,1.1),(6,64,True,13,22,1.1)]
    result=run(cases)
    verify(result)
    args.output.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
