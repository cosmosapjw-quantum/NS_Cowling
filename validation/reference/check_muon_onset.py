"""Check muon onset on the homogeneous SFHo fit, independently of the stellar join."""
import argparse
import io
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import expit

from compose_cowling._run_io import write_json
from compose_eos.artifact import digest, python_identity, source_hashes
from compose_eos.rkte_helmholtz import YC, YS
from compose_eos.rkte_multilepton import BaryonFit, HC, MMU, massive

ROOT = Path(__file__).resolve().parents[2]
PINS = {
    "beta_slices.json": "61fbf5c3593262b8983f7334af387f3d52801ea3f767c80ad434cdbaaa6be283",
    "sfho_slices.npy": "6071336ea164e63a2689a414aa5e8911e6fead20cfc6d4cf45212959d1cfb63f",
}
K = 3*math.pi**2*HC**3


def inputs():
    files = {f"package_inputs/sfho/{k}": v for k,v in PINS.items()}
    sources = source_hashes(ROOT, ["python_frontend/compose_eos",
        "python_frontend/compose_cowling/_run_io.py", "validation/reference/check_muon_onset.py",
        *files])
    if any(sources.get(p)!=v for p,v in files.items()):
        raise ValueError("unverified SFHo slices")
    return digest(sources)


def cold(fit, n):
    """Complementarity solve. The unpopulated species has zero susceptibility dn/dmu."""
    def charges(mu):
        p = math.sqrt(max(0.,(mu-MMU)*(mu+MMU)))
        return np.array([mu,p])

    def balance(mu):
        y = (charges(mu)**3).sum()/(K*n)
        return fit.baryon(n,0.,y)[3]+mu

    # At the upper bound the electrons plus the muons carry less than .13.
    mu = brentq(balance,(.021*K*n)**(1/3),(.073*K*n)**(1/3),xtol=1e-12)
    p = charges(mu)
    Y = p**3/(K*n)
    yp = Y.sum()
    e,P,_,_ = fit.baryon(n,0.,yp)
    x = math.log(n)
    poly = np.polynomial.Polynomial(fit.spl(x)[0])
    z = (yp-YC)/YS
    fyy = poly.deriv(2)(z)/YS**2
    fxx = np.polynomial.polynomial.polyval(z,fit.spl(x,2)[0])
    cross = np.polynomial.Polynomial(fit.sd(x)[0]).deriv()(z)/YS
    q = np.sqrt(3*mu*p/(K*n))
    slope = (fyy*yp-cross)/(1+fyy*(q@q))
    part = p*p/(3*mu)
    d = q*(slope-part)
    H = np.eye(2)+fyy*np.outer(q,q)
    mu_b = e+P/n+mu*yp
    cf = (P/n+fxx+Y@part)/mu_b
    ce = cf-(d@H@d)/mu_b
    if not (0<ce<=cf<1 and np.linalg.eigvalsh(H)[0]>0 and slope>0):
        raise ValueError("cold stability or subcharacteristic failure")
    # Constrain d_mu to zero without changing electron data at the same state.
    remaining = H[0,0]*d[0]**2/mu_b
    return dict(n=n,mu=mu,mu_b=mu_b,Ymu=Y[1],p_mu_c=p[1],slope=slope,
                dYmu_dx=q[1]*d[1],muon_diagonal_mev=d[1]**2,chi_eq=ce,
                chi_frozen=cf,projected_loss=abs((d@H@d)/mu_b-remaining))


def thermal(fit, n):
    row = fit.isentrope(n,.08)
    t,mu,y = (row[key] for key in ("T","mu","Ymu"))
    p = (K*n*y)**(1/3)
    if not (p>0 and t>0 and abs(row["s"]-.08)<1e-8 and abs(row["affinity"])<1e-6):
        raise ValueError("thermal equilibrium")
    ratio = t*(math.hypot(p,MMU)+MMU)/p**2
    return dict(n=n,kbt_mev=t,mu=mu,Ymu=y,theta_over_kinetic=ratio)


def independent(row):
    # Energy integration in u^2=(E-m)/theta, with explicit antiparticles.
    n,t,mu = (row[k] for k in ("n","kbt_mev","mu"))

    def term(u, derivative):
        a = t*u*u
        jac = 2*t*u*math.sqrt(a*(2*MMU+a))*(MMU+a)
        x,y = (mu-MMU-a)/t,(-mu-MMU-a)/t
        if derivative:
            return jac*(expit(x)*expit(-x)+expit(y)*expit(-y))/t
        return jac*(expit(x)-expit(y))

    expected = np.array([quad(term,0,np.inf,args=(d,),epsabs=0.,epsrel=1e-11,
                              limit=200)[0] for d in (False,True)])*(3/K)
    actual = np.array([row["Ymu"]*n,massive(t,mu)[3]])
    return float(np.max(abs(actual/expected-1)))


def derivative_test(fit):
    # Independent total-derivative identities on both sides. Never difference
    # across onset, where a derivative of the equilibrium sound speed can diverge.
    error = 0.
    for n in (.11,.118,.12,.13,.16):
        row = cold(fit,n)
        def difference(step):
            a,b = (cold(fit,n*math.exp(dx)) for dx in (step,-step))
            return np.array([math.log(a["mu_b"]/b["mu_b"]),a["Ymu"]-b["Ymu"]])/(2*step)
        estimate = (4*difference(2.5e-5)-difference(5e-5))/3
        error = max(error,float(max(abs(estimate-[row["chi_eq"],row["dYmu_dx"]]))))
    if not error<1e-8:
        raise ArithmeticError(("chemical potential or fraction derivative",error))
    return error


def crossings(fit):
    n0 = brentq(lambda n:fit.baryon(n,0.,MMU**3/(K*n))[3]+MMU,.10,.16,xtol=1e-14)
    cross = brentq(lambda n:thermal(fit,n)["mu"]-MMU,.11,.13)
    deg = brentq(lambda n:thermal(fit,n)["theta_over_kinetic"]-.1,.13,.15)
    return n0,cross,deg


def study():
    signature = inputs()
    base = ROOT/"package_inputs/sfho"
    beta = json.loads((base/"beta_slices.json").read_bytes())
    raw = np.load(io.BytesIO((base/"sfho_slices.npy").read_bytes()),allow_pickle=False)
    fit = BaryonFit(beta,raw)
    n0,cross,deg = crossings(fit)
    derivative_error = derivative_test(fit)
    sequence = [cold(fit,n0*(1+delta)) for delta in (-1e-5,1e-4,1e-6,1e-8,1e-10)]
    sub = sequence[0]
    if any(sub[key]!=0 for key in ("p_mu_c","Ymu","dYmu_dx","projected_loss")):
        raise ArithmeticError("spurious muon response below onset")
    powers = {k:math.log10(sequence[-2][k]/sequence[-1][k])/2
              for k in ("Ymu","dYmu_dx","muon_diagonal_mev","projected_loss")}
    if any(not abs(v-(1.5 if k=="Ymu" else .5))<1e-3 for k,v in powers.items()):
        raise ArithmeticError(("onset powers",powers))
    below = cold(fit,n0*(1-1e-10))
    jump = max(abs(below[k]-sequence[-1][k]) for k in ("chi_eq","chi_frozen"))
    if not jump<1e-6:
        raise ArithmeticError("cold acoustic limit")

    alternate = [crossings(BaryonFit(beta,raw,degree=i)) for i in (7,8)]
    rows = [thermal(fit,n) for n in (.10,.11,cross,.12,.13,deg,.16)]
    error = max(independent(row) for row in rows)
    if not (error<1e-7 and abs(rows[2]["mu"]-MMU)<1e-7 and
            abs(rows[-2]["theta_over_kinetic"]-.1)<1e-8 and
            all(a["Ymu"]<b["Ymu"] and a["theta_over_kinetic"]>b["theta_over_kinetic"]
                for a,b in zip(rows,rows[1:]))):
        raise ArithmeticError(("thermal crossover or integral",error))
    if inputs()!=signature:
        raise RuntimeError("inputs changed")
    return dict(schema="ns_cowling.muon_onset.v1",sources_sha256=signature,
                inputs_sha256=PINS,python=python_identity(),seed=None,
                scope="homogeneous_SFHo_fit_only",n_cold_fm3=n0,cold_samples=sequence,
                powers=powers,acoustic_difference=jump,max_derivative_absolute=derivative_error,
                alternate_crossings_fm3=dict(zip(("degree7","degree8"),alternate)),
                entropy_kB=.08,
                n_thermal_crossing_fm3=cross,n_muon_degeneracy_edge_fm3=deg,
                thermal_samples=rows,max_fermi_relative=error,passed=True)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    if args.output.exists() or args.output.is_symlink():
        parser.error("choose a fresh path")
    result = study()
    write_json(args.output,result)
    print({k:v for k,v in result.items() if k not in ("python","cold_samples","thermal_samples")})
