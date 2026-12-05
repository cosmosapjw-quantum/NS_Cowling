"""Fixed-baryon vs fixed-central-enthalpy response of the leading GR hybrid modes.

Run from repo root with PYTHONPATH=python_frontend and one BLAS thread.
The result is the difference of cubic spin coefficients, not either full coefficient.
"""
import json
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import brentq, minimize_scalar

from compose_modes.background import solve_background
from compose_modes.rotating_modes import Pencil, RestMassPolytrope
from compose_modes.slow_rotation import SlowRotationBackground


ROOT = Path(__file__).resolve().parents[4]
MATRIX = json.loads((ROOT / "specs/full_gr/rotating_mode_matrix.json").read_text())
EOS = RestMassPolytrope(MATRIX["model"]["K_km2"])
STEPS = (0.002, 0.001)
CONTROLS = ((10, 12), (14, 16))


def background(h):
    return solve_background(EOS, central_h=float(h), rtol=2e-11, max_step_h=.003)


def baryon_integrals(background, rotation=None, degree=64):
    x, weights = leggauss(degree)
    static, rotational = 0., 0.
    radius = background.radius_km
    for xi, weight in zip((x + 1) / 2, weights / 2):
        q = background.state_at_radius(float(xi * radius))
        rho = np.expm1(q.h) / (2 * EOS.K)
        volume = 4 * np.pi * radius**3 * weight * xi**2 * np.exp(q.Lambda)
        static += volume * rho
        if rotation:
            f = rotation.fields(float(xi))
            lorentz = xi**2 * np.exp(-2*q.Phi) * f["w"]**2 / 3
            radial_metric = f["m0"] / (xi - 2*q.m_geom_km/radius)
            drho_dh = np.exp(q.h) / (2*EOS.K)
            rotational += volume * (rho*(lorentz + radial_metric) + drho_dh*f["p0"])
    return float(static), float(rotational)


def solve_modes(rotation, lmax, degree, centers):
    count = 3 * degree
    grid = (1 - np.cos(np.pi * (np.arange(count) + .5) / count)) / 2
    offset = (1 - np.cos(np.pi * (np.arange(count+3) + .27) / (count+3))) / 2
    pencil = Pencil(rotation, 2, lmax, degree, grid)
    checker = Pencil(rotation, 2, lmax, degree, offset, project=False)
    result = {}
    for branch, center in centers.items():
        interval = (center - .0022, center + .0022)
        opt = minimize_scalar(lambda k: pencil.fit(k)[0], bounds=interval,
                              method="bounded", options={"xatol": 2e-13})
        kappa = float(opt.x)
        err, vec, rank = pencil.fit(kappa)
        offgrid = max(checker.validate(kappa, vec).values())
        if not opt.success or abs(kappa-center) > .0019 or offgrid > .002:
            raise ValueError((branch,kappa,offgrid,interval))
        profile = pencil.profile(vec,np.linspace(.01,1.,80))
        signed_fluid = np.concatenate([profile[key] for key in pencil.fields
                                       if key[0] in ("U","V","W")])
        result[branch] = dict(kappa=kappa, offgrid=offgrid, fit=err, rank=rank,
                              signed_fluid=signed_fluid)
    return result


def evaluate(compactness, centers):
    h0 = brentq(lambda h: background(h).compactness - compactness, .18, .4, xtol=2e-12)
    b0 = background(h0)
    rotation0 = SlowRotationBackground.solve(b0, rtol=3e-11, step=.02)
    mu_inf = np.sqrt(1-2*b0.compactness)
    dM = b0.radius_km * rotation0.exterior_coefficients[0]
    half_I = .5 * b0.radius_km * rotation0.inertia
    central_volume = [baryon_integrals(b0, rotation0, n) for n in (40,64)]
    Mb, dMb = central_volume[-1]
    relation_error = (dM-half_I) / (mu_inf*dMb) - 1
    if abs(relation_error) > 1e-7:
        raise ValueError(("first law fails",relation_error))
    provenance = dict(h=h0, compactness=b0.compactness, radius_km=b0.radius_km,
        mass_geom_km=b0.mass_geom_km, baryon_mass_geom_km=Mb, mu_infinity=mu_inf,
        volume_baryon_coefficients_km=[i[1] for i in central_volume],
        mass_per_alpha2_km=dM, half_OmegaJ_per_alpha2_km=half_I,
        independent_first_law_baryon_coefficient_km=(dM-half_I)/mu_inf,
        rotational_first_law_relative=relation_error)
    rows = []
    for step in STEPS:
        sides = []
        for sign in (-1,1):
            b = background(h0+sign*step)
            rotation = SlowRotationBackground.solve(b, rtol=3e-11, step=.02)
            mb, _ = baryon_integrals(b)
            modes = {str(l): solve_modes(rotation,l,n,centers) for l,n in CONTROLS}
            sides.append(dict(h=b.central_h, Mb_km=mb, mass_km=b.mass_geom_km, modes=modes))
        minus, plus = sides
        grad_mb = (plus["Mb_km"]-minus["Mb_km"])/(2*step)
        grad_m = (plus["mass_km"]-minus["mass_km"])/(2*step)
        dh_deta = -compactness*dMb/grad_mb
        gradients = []
        for l,n in CONTROLS:
            for key in centers:
                kp = plus["modes"][str(l)][key]["kappa"]
                km = minus["modes"][str(l)][key]["kappa"]
                p1 = plus["modes"][str(l)][key].pop("signed_fluid")
                p2 = minus["modes"][str(l)][key].pop("signed_fluid")
                cosine = float(p1@p2/(np.linalg.norm(p1)*np.linalg.norm(p2)))
                if cosine < MATRIX["targets"]["profile_overlap"]:
                    raise ValueError(("branch identity",key,cosine))
                grad_kappa = (kp-km)/(2*step)
                gradients.append(dict(branch=key,lmax=l,degree=n,dkappa0_dh=grad_kappa,signed_fluid_cosine=cosine,
                    b_fixed_Mb_minus_b_fixed_h=grad_kappa*dh_deta))
        rows.append(dict(half_step_h=step,sides=sides,dMb_dh_geom_km=grad_mb,
              static_first_law_relative=grad_m/(mu_inf*grad_mb)-1,
              dh_deta_fixed_Mb=dh_deta,gradients=gradients))
    return dict(background=provenance,rows=rows)


def main():
    result = dict(coefficient_definition="kappa(eta)=kappa0+b*eta+O(eta^2)",
        excluded="absolute dynamical b of either sequence",reference_eta=MATRIX["spins_eta"],
        models=[])
    for compactness, centers in [(0.15,dict(r=.59017,secondary=.43319)),
                                 (0.165,dict(r=.57911,secondary=.42265))]:
        result["models"].append(evaluate(compactness,centers))
    path = Path(__file__).with_name("sequence_response.json")
    path.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    for model in result["models"]:
        print(model["background"],model["rows"][-1]["gradients"])


if __name__ == "__main__":
    main()
