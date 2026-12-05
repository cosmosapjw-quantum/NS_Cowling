"""Source-locked NS_Cowling profiles and same-star kinetic products for RKTE.

Run from a source checkout: python -m compose_eos.rkte_bridge OUTPUT_DIRECTORY.
The bridge consumes the existing native equilibrium Cowling path; it adds no
frozen-composition, finite-rate, radiative-transfer or full-GR mode closure.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
from .native import project_root as _package_source_root
from .package_provenance import execution_identity as _package_execution_identity
import platform
import subprocess
import time
import zipfile

import numpy as np

from .stellar_background import C_SI, G_SI, M_SUN_KG

BASE_COMMIT = "863d35f2d1adc9a31b667fbba60962917c1dd08b"
SOURCE_SHA256 = "299de43bb4f0a87ebfc4f1139ab3c8b51c344937ec3637cdff644e9ca8ab2c04"
SOURCE_RELATIVE = "data/eos_missing_data_recalc_20261119/artifacts/EOS_ALL_REQUESTED_SOURCE_LOCKED_NESTED_20261119.zip"
MEV_FM3_TO_PA = 1.602176634e32
MODELS = {
    "M2": dict(model="SPG_M2", kind="maxwell", nc=0.30385128926615257,
               conversion="rapid", anchor_f=1842.3116593617328,
               anchor_p1=5143.71967334719),
    "M3": dict(model="SPG_M3", kind="css", nc=0.192510767556007,
               conversion="slow", anchor_f=1564.2448940763072,
               anchor_p1=3736.2106883570214),
}


def _digest(data):
    return hashlib.sha256(data).hexdigest()


def _write_json(path, data):
    Path(path).write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def _write_csv(path, rows):
    if not rows:
        raise ValueError("refusing empty scientific CSV")
    with Path(path).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def load_source(key, repository=None):
    from .whole_crust import WholeCrustBarotrope
    from .stellar_sharp import SharpContractEnthalpyEOS
    cfg = MODELS[key]
    root = Path(repository) if repository else _package_source_root()
    raw = (root / SOURCE_RELATIVE).read_bytes()
    if _digest(raw) != SOURCE_SHA256:
        raise ValueError("source archive byte identity mismatch")
    with zipfile.ZipFile(io.BytesIO(raw)) as outer:
        with zipfile.ZipFile(io.BytesIO(outer.read("05_SPG5_PK1_10_WHOLE_STARS.zip"))) as inner:
            name = f"FRESH_5x2_WHOLE_STARS/{cfg['model']}/{cfg['kind']}/REPRESENTATION.json"
            contract = inner.read(name)
    eos = SharpContractEnthalpyEOS(WholeCrustBarotrope.from_contract(json.loads(contract)))
    return eos, dict(archive_sha256=SOURCE_SHA256, member=name,
                    representation_sha256=_digest(contract), base_commit=BASE_COMMIT)


def background_record(star, model, source):
    """Named physical quantities shared by density, M-R and optical consumers."""
    mass_kg = star.mass_msun * M_SUN_KG
    radius_m = star.radius_km * 1000.0
    compactness = G_SI * mass_kg / (radius_m * C_SI**2)
    if not np.isfinite(compactness) or not 0 < compactness < 0.5:
        raise ValueError("background is outside static nontrapped domain")
    result = dict(
        schema="rkte.ns_background.v1", model=model, source=source,
        central_baryon_density_fm3=float(star.central_density_fm3),
        mass_msun_nominal=float(star.mass_msun), mass_kg=float(mass_kg),
        radius_km=float(star.radius_km), radius_m=float(radius_m),
        compactness_GM_over_Rc2=float(compactness),
        two_GM_over_Rc2=float(2 * compactness),
        surface_redshift=float((1 - 2 * compactness)**-0.5 - 1),
        surface_h=float(star.surface_h),
        surface_pressure_pa=float(star.eos.state_at_enthalpy(star.surface_h, "low")["p"] * MEV_FM3_TO_PA),
        backend=star.config.get("backend", "unspecified"),
        controls=dict(star.config),
        interfaces=list(star.interfaces),
        metric_signature="(-,+,+,+)", radius_definition="areal",
        surface_model="finite_positive_pressure_cutoff",
        closure="Gamma1=Gamma_eq", rotation="nonrotating",
        vacuum_matching=False,
        optical_contract="conditional Schwarzschild exterior normalized at finite positive-pressure cutoff; no physical vacuum junction supplied; emission supplied separately",
    )
    result["background_id"] = _digest(json.dumps(result, sort_keys=True, allow_nan=False).encode())
    return result


def _phase_bounds(star):
    return [star.h_start, *sorted([x["h"] for x in star.interfaces], reverse=True), star.surface_h]


def _physical_row(state, phase):
    epsilon = float(state["epsilon"] * MEV_FM3_TO_PA)
    pressure = float(state["p"] * MEV_FM3_TO_PA)
    return dict(phase_index=int(phase), h=float(state["enthalpy"]),
                r_m=float(state["r_km"] * 1000),
                baryon_number_density_m3=float(state["n"] * 1e45),
                baryon_number_density_fm3=float(state["n"]),
                energy_density_J_m3=epsilon,
                total_mass_energy_density_kg_m3=epsilon / C_SI**2,
                pressure_Pa=pressure, enthalpy_mass_density_kg_m3=(epsilon + pressure) / C_SI**2,
                Phi=float(state["Phi"]), Lambda=float(state["lambda_metric"]),
                cs2_over_c2=float(state["cs2_over_c2"]))


def density_profile(star, points_per_phase=129):
    """Two rows are retained at each jump, one for each phase side."""
    if points_per_phase < 8:
        raise ValueError("need at least eight points per phase")
    bounds = _phase_bounds(star)
    rows = []
    for j, (upper, lower) in enumerate(zip(bounds[:-1], bounds[1:])):
        midpoint = (upper + lower) / 2
        # h0-h=s^2 removes the central square-root concentration.
        ss = np.linspace(np.sqrt(star.h_start-upper), np.sqrt(star.h_start-lower), points_per_phase)
        hs = star.h_start - ss*ss
        hs[0], hs[-1] = upper, lower
        for h in hs:
            side = star.eos.side_for_segment(float(h), midpoint)
            row = _physical_row(star.state_at_enthalpy(float(h), side=side), j)
            row["phase_side"] = side
            rows.append(row)
    return rows


def mode_profile(star, mode, background_id):
    bounds = _phase_bounds(star)
    rows = []
    for original in mode["profile"]:
        j = int(original["phase_index"])
        h = float(np.clip(original["h"], bounds[j+1], bounds[j]))
        side = star.eos.side_for_segment(h, (bounds[j] + bounds[j+1])/2)
        row = _physical_row(star.state_at_enthalpy(h, side=side), j)
        row.update(W_normalized=float(original["W"]),
                   V_normalized_km_inverse=float(original["V_km_inverse"]))
        rows.append(row)
    return dict(background_id=background_id, ell=int(mode["ell"]), rows=rows,
                normalization="W/max|W|, V/max|W| in km^-1; kinetic dimensional scale chooses max|W_phys|=1 km^3",
                same_background_only=True)


def kinetic_overlap(profile_a, profile_b):
    """Positive common-grid kinetic product, integrated phase by phase.

    K = int H/c^2 exp(Lambda-Phi) [Wa Wb/r^2+l(l+1)Va Vb] dr.
    Common positive quadrature weights make the normalized Cauchy bound
    hold discretely. A within-phase duplicate from matched shooting is
    averaged; its maximum relative disagreement is reported explicitly.
    """
    if profile_a["background_id"] != profile_b["background_id"]:
        raise ValueError("same-background kinetic product cannot compare different stars")
    if profile_a["ell"] != profile_b["ell"] or profile_a["ell"] < 2:
        raise ValueError("matching nonradial ell required")
    ell = profile_a["ell"]
    pa = sorted(set(x["phase_index"] for x in profile_a["rows"]))
    pb = sorted(set(x["phase_index"] for x in profile_b["rows"]))
    if pa != pb:
        raise ValueError("phase topology mismatch")
    per_phase = []
    duplicate_disagreement = 0.0
    for phase in pa:
        prepared = []
        for profile in (profile_a, profile_b):
            selected = sorted([x for x in profile["rows"] if x["phase_index"] == phase], key=lambda x:x["r_m"])
            r = np.asarray([x["r_m"] for x in selected])
            w = np.asarray([x["W_normalized"] for x in selected]) * 1e9
            v = np.asarray([x["V_normalized_km_inverse"] for x in selected]) * 1e6
            wt = np.asarray([x["enthalpy_mass_density_kg_m3"] * np.exp(x["Lambda"]-x["Phi"]) for x in selected])
            if len(r)<2 or np.any(r<=0) or not np.all(np.isfinite(np.r_[r,w,v,wt])) or np.any(wt<=0):
                raise ValueError("invalid profile for kinetic norm")
            unique, inverse, count = np.unique(r, return_inverse=True, return_counts=True)
            means = []
            for values in (w,v,wt):
                mean = np.bincount(inverse, weights=values) / count
                duplicate_disagreement = max(duplicate_disagreement, float(np.max(abs(values-mean[inverse]))/max(np.max(abs(values)),1e-300)))
                means.append(mean)
            prepared.append((unique,*means))
        a,b = prepared
        if not np.isclose(a[0][0],b[0][0],rtol=1e-10) or not np.isclose(a[0][-1],b[0][-1],rtol=1e-10):
            raise ValueError("mode profiles have unequal phase endpoints")
        grid = np.unique(np.r_[a[0], b[0]])
        wa,va = [np.interp(grid,a[0],z) for z in a[1:3]]
        wb,vb = [np.interp(grid,b[0],z) for z in b[1:3]]
        # The same physical background weight is symmetrically interpolated.
        weight = (np.interp(grid,a[0],a[3]) + np.interp(grid,b[0],b[3])) / 2
        kaa = float(np.trapezoid(weight*(wa*wa/grid**2+ell*(ell+1)*va*va),grid))
        kbb = float(np.trapezoid(weight*(wb*wb/grid**2+ell*(ell+1)*vb*vb),grid))
        kab = float(np.trapezoid(weight*(wa*wb/grid**2+ell*(ell+1)*va*vb),grid))
        per_phase.append(dict(phase_index=int(phase), Kaa_kg_m2=kaa, Kbb_kg_m2=kbb, Kab_kg_m2=kab))
    kaa = sum(x["Kaa_kg_m2"] for x in per_phase)
    kbb = sum(x["Kbb_kg_m2"] for x in per_phase)
    kab = sum(x["Kab_kg_m2"] for x in per_phase)
    if kaa<=0 or kbb<=0:
        raise ValueError("zero kinetic norm")
    overlap = kab/np.sqrt(kaa*kbb)
    if abs(overlap)>1+64*np.finfo(float).eps:
        raise ArithmeticError("kinetic Cauchy bound violated")
    for item in per_phase:
        item["fraction_a"] = item["Kaa_kg_m2"]/kaa
        item["fraction_b"] = item["Kbb_kg_m2"]/kbb
    return dict(Kaa_kg_m2=kaa,Kbb_kg_m2=kbb,Kab_kg_m2=kab,
                signed_normalized_overlap=float(overlap),
                absolute_normalized_overlap=float(abs(overlap)),per_phase=per_phase,
                max_relative_duplicate_disagreement=duplicate_disagreement,
                amplitude_convention="arbitrary max|W_phys|=1 km^3 for each mode; absolute excitation energy not inferred",
                quadrature="phasewise common-grid positive trapezoid; no integral spans a density jump",
                inference="diagnostic only; original root/node/branch gates unchanged")


def run_anchor(key, output, refined=False):
    from .stellar_sharp_native import NativeSharpCowlingDVODE
    from .stellar_cowling_tov_native import solve_tov_contract
    from .stellar_cowling import CowlingSettings
    cfg = MODELS[key]
    eos, source = load_source(key)
    source.update(**_package_execution_identity(),
                  bridge_sha256=_digest(Path(__file__).read_bytes()),
                  native_source_commit="c87cb20c991e63f24503a7bfa2225d96af83a5a2",
                  tov_contract_commit="85dcc8395398735523dfd60a914cf895e515af90")
    start = time.perf_counter()
    star = solve_tov_contract(eos,cfg["nc"],surface_h=3e-8,
        rtol=1e-10 if refined else 3e-10, atol=1e-11 if refined else 3e-11,
        max_step_h=.002 if refined else .004,native_samples=4097 if refined else 2049)
    settings = CowlingSettings(surface_h=3e-8,rtol=3e-10 if refined else 1e-9,
        atol=3e-13 if refined else 1e-12,max_step_h=.001 if refined else .002,
        root_xtol_hz=1e-5)
    solver=NativeSharpCowlingDVODE(star,settings,samples=8193 if refined else 4097,
        coefficient_backend="native_source_cs2",source_restart_relative_jump=.01)
    tag=key+ ("_refined" if refined else "_baseline")
    background=background_record(star,key,source)
    _write_json(output/(tag+"_background.json"),background)
    _write_csv(output/(tag+"_density.csv"),density_profile(star,257 if refined else 129))
    modes={};profiles={}
    for name, nodes in (("f",0),("p1",1)):
        anchor=cfg["anchor_"+name]
        bracket=[float(50*np.floor(anchor/50)),float(50*(np.floor(anchor/50)+1))]
        try:
            mode=solver.solve_mode(bracket,conversion=cfg["conversion"],
                profile_points=720 if refined else 360,root_backend="fortran_source_exact")
            observed=[mode["W_nodes_per_phase"],mode["V_nodes_per_phase"]]
            admitted=observed==[nodes,nodes]
            modes[name]={k:v for k,v in mode.items() if k!="profile"}
            modes[name].update(identity_expected_nodes=[nodes,nodes],identity_admitted=admitted,
                               inherited_anchor_difference_hz=float(mode["frequency_hz"]-anchor))
            profiles[name]=mode_profile(star,mode,background["background_id"])
            _write_csv(output/(tag+"_"+name+"_profile.csv"),profiles[name]["rows"])
        except Exception as exc:
            modes[name]=dict(status="ERROR",error_type=type(exc).__name__,reason=str(exc),identity_admitted=False)
    kinetic=kinetic_overlap(profiles["f"],profiles["p1"]) if len(profiles)==2 else None
    result=dict(model=key,refined=refined,background=background,modes=modes,kinetic=kinetic,
                wall_seconds=time.perf_counter()-start,source=source)
    _write_json(output/(tag+"_result.json"),result)
    print(json.dumps(dict(anchor=tag,wall_seconds=result["wall_seconds"],modes={k:v.get("frequency_hz",v.get("reason")) for k,v in modes.items()})),flush=True)
    return result


def run_campaign(output):
    from .stellar_cowling_native import _native_library
    from .stellar_cowling_tov_native import solve_tov_contract
    output=Path(output)
    output.mkdir(parents=True,exist_ok=False)
    started=time.perf_counter()
    library=_native_library()  # Serial prebuild before any possible worker.
    anchors={};comparisons=[];mr=[]
    for key in MODELS:
        baseline=run_anchor(key,output)
        refined=run_anchor(key,output,refined=True)
        anchors[key]=dict(baseline=baseline,refined=refined)
        comparison=dict(model=key,
            mass_difference_msun=refined["background"]["mass_msun_nominal"]-baseline["background"]["mass_msun_nominal"],
            radius_difference_m=refined["background"]["radius_m"]-baseline["background"]["radius_m"])
        for name in ("f","p1"):
            a=baseline["modes"][name];b=refined["modes"][name]
            comparison[name+"_difference_hz"]=b["frequency_hz"]-a["frequency_hz"] if "frequency_hz" in a and "frequency_hz" in b else None
        comparison["kinetic_overlap_baseline"]=baseline["kinetic"]["absolute_normalized_overlap"] if baseline["kinetic"] else None
        comparison["kinetic_overlap_refined"]=refined["kinetic"]["absolute_normalized_overlap"] if refined["kinetic"] else None
        comparisons.append(comparison)
        eos,source=load_source(key)
        for factor in (.55,.70,.85,1.0,1.10,1.15):
            star=solve_tov_contract(eos,MODELS[key]["nc"]*factor,surface_h=3e-8,
                rtol=3e-10,atol=3e-11,max_step_h=.004,native_samples=2049)
            record=background_record(star,key,source)
            mr.append(dict(model=key,density_factor=factor,central_baryon_density_fm3=star.central_density_fm3,
                mass_msun_nominal=record["mass_msun_nominal"],radius_km=record["radius_km"],
                compactness_GM_over_Rc2=record["compactness_GM_over_Rc2"],
                two_GM_over_Rc2=record["two_GM_over_Rc2"],surface_redshift=record["surface_redshift"]))
    _write_csv(output/"mass_radius_sequences.csv",mr)
    _write_json(output/"refinement_comparison.json",comparisons)
    _write_json(output/"optical_backgrounds.json",dict(schema="rkte.optical_backgrounds.v1",
        stars=[anchors[k]["refined"]["background"] for k in MODELS]))
    summary=dict(schema="rkte.ns_campaign.v1",base_commit=BASE_COMMIT,source_sha256=SOURCE_SHA256,
        anchors=anchors,refinement=comparisons,mass_radius_rows=len(mr),
        native_library_sha256=_digest(Path(library._name).read_bytes()),
        python_version=platform.python_version(),numpy_version=np.__version__,
        compiler=subprocess.run(["gfortran","--version"],capture_output=True,text=True).stdout.splitlines()[0],
        wall_seconds=time.perf_counter()-started,
        limitation="one joint refinement is a measured sensitivity, not an absolute error bound; no finite-rate NS eigenmodes or radial stability claim")
    _write_json(output/"campaign.json",summary)
    manifests={p.name:_digest(p.read_bytes()) for p in sorted(output.iterdir()) if p.is_file()}
    _write_json(output/"SHA256.json",manifests)
    print(json.dumps(dict(status="completed",wall_seconds=summary["wall_seconds"],mass_radius_rows=len(mr),refinement=comparisons)),flush=True)
    return summary


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    run_campaign(parser.parse_args().output)
