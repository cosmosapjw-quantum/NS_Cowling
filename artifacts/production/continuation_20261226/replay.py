"""Source-local p1 continuation supplement for the frozen B11 and B13 negatives."""
import argparse
import hashlib
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
A = ROOT / "artifacts/production"
sys.path[:0] = [str(ROOT / "python_frontend"), str(ROOT / "python_frontend/tests/production")]
from test_native_source_state import load, NCS
from compose_eos.stellar_cowling import CowlingSettings
from compose_eos.stellar_cowling_tov_native import solve_tov_contract
from compose_eos.stellar_sharp_native import NativeSharpCowlingDVODE
from compose_eos.mode_identity import (prepare_profile, phase_signature, legacy_shape,
                                      select_identity, candidate_id, kinetic_pair)
from compose_eos.cowling_operator_contract import profile_kinetic_product
from compose_eos.root_conditioning import search_sharp_window
from compose_eos.artifact import atomic_json, sha256, build_key
from compose_eos import stellar_cowling_native as native

CASES = {"B11": ("M2", "rapid", (.60, .575, .55)),
         "B13": ("M3", "slow", (.95, .90, .85, .80, .75))}
# Geometry sampling, TOV tolerance, shooting tolerance, root tolerance [Hz], scan step [Hz]
LEVELS = [(2049, 3e-12, 1e-11, 1e-9, 50.),
          (4097, 3e-12, 1e-11, 1e-9, 25.),
          (4097, 9e-13, 3e-12, 3e-10, 25.)]
RES = (180, 360, 720)


def require(test, reason):
    if not test:
        raise ValueError(reason)


def digest(obj):
    return hashlib.sha256(json.dumps(obj, allow_nan=False, sort_keys=True).encode()).hexdigest()


def reference(case, source, nc, law):
    path = A / "N09" / ("ref_checkpoint_" + case + ".json")
    ref = json.loads(path.read_bytes())
    require(ref["source_sha256"] == source and ref["conversion"] == law
            and ref["n_c_fm3"] == nc and ref["status"] == "EVALUATED_REFERENCE", case)
    values = []
    for level in ref["levels"]:
        require(level["source_sha256"] == source and level["surface_h"] == 3e-8, case)
        roots = [m for m in level["modes"] if m["W_total"] == m["V_total"] == 1]
        require(len(roots) == 1, "independent reference root not unique")
        values.append([level["N"], roots[0]["frequency_hz"]])
    require([x[0] for x in values] == [1024, 2048, 4096], "reference grid")
    return dict(sha256=sha256(path), frequencies_hz=values)


def evaluate(s, law, q, model, factor, sha, previous, key):
    br = q["bracket_hz"]
    item = dict(candidate_id=candidate_id(model, factor, br, sha), bracket_hz=br,
                frequency_hz=q["frequency_hz"], numerical_status=q["status"],
                uncertainty_hz=q["uncertainty_hz"], residuals=q.get("independent"),
                profile_tests=[], comparison_samples=[])
    pack = {}
    for n in RES:
        mode = s.solve_mode(tuple(br), conversion=law, profile_points=n, root_backend="fortran_source_exact")
        profile = prepare_profile(s.background, mode["profile"], background_id=key)
        sig = phase_signature(profile)
        require([sig["W_total"], sig["V_total"]] ==
                [mode["W_nodes_per_phase"], mode["V_nodes_per_phase"]], "node counter mismatch")
        require(sig == item.setdefault("signature", sig), "node signature changed")
        require(abs(mode["frequency_hz"] - q["frequency_hz"]) <= .005, "reconstructed root")
        mismatch = max(abs(mode["matching_residual"]), mode["relative_join_mismatch"],
                       mode["surface_BC_relative"])
        junctions = mode["interface_junctions"]
        require(len(junctions) == 1, "expected one interface")
        jump = max(junctions[0]["traction_relative_residual"], junctions[0]["kinematic_relative_residual"])
        require(mismatch <= 1e-5 and jump <= 1e-9, "profile gate")
        kin = kinetic_pair(profile)
        ref = profile_kinetic_product(s.background, mode["profile"])
        require(abs(kin["K_a_geom_km3"]/ref["K_a_geom_km3"]-1) <= 2e-12, "kinetic norm")
        require(len(kin["phase_fraction_a"]) == len(ref["phase_fraction_a"]) == 2 and
                all(math.isclose(a, b, rel_tol=2e-12, abs_tol=1e-15) for a,b in
                    zip(kin["phase_fraction_a"], ref["phase_fraction_a"])), "kinetic fractions")
        item["profile_tests"].append(dict(n=n, max_residual=mismatch, junction=jump,
                                          sha256=digest(mode["profile"])))
        if previous:
            item["comparison_samples"].append(legacy_shape(previous[n], profile))
        pack[n] = profile
    return item, pack


def trace(case, index):
    model, law, factors = CASES[case]
    samples, tr, mr, xtol, step = LEVELS[index]
    eos, sha = load(model)
    hist = A / "N06/historical/c19_baseline_1p" / (model + ".json")
    old = json.loads(hist.read_bytes())
    require(old["conversion"] == law and old["source_contract_sha256"] == sha, "anchor source")
    anchor = next(x["local_branches"]["p1"] for x in old["densities"] if x["density_factor"] == factors[0])
    require(anchor["status"] in ("LOCAL_NODE_CONTINUATION_ADMITTED","OVERLAP_AND_NODE_CONTINUATION_ADMITTED"),
            "anchor not identified")
    fp = anchor["frequency_hz"]
    prior = {"frequency_hz":fp}
    previous = {}
    cfg = CowlingSettings(surface_h=3e-8, rtol=mr, atol=mr*.001, max_step_h=.002, root_xtol_hz=xtol)
    rows = []
    for f in factors:
        nc = NCS[model]*f
        star = solve_tov_contract(eos, nc, surface_h=3e-8, native_samples=samples,
                                  rtol=tr, atol=.1*tr, max_step_h=.004)
        s = NativeSharpCowlingDVODE(star, cfg, samples=4097, coefficient_backend="native_source_cs2",
                                     source_restart_relative_jump=.01)
        key = digest([sha, nc, star.config, star.mass_geom_km, star.radius_km, law])
        window = (.88*fp, 1.12*fp)
        scan = search_sharp_window(s, window, conversion=law, frequency_unit="Hz", initial_step_hz=step,
                                   refinement_levels=1, max_points=2048)
        print(case, index, f, scan["root_assessment_status"], [(q["bracket_hz"],q["status"],
              q.get("reason"),q.get("trial_frequency_hz")) for q in scan["candidates"]], flush=True)
        require(scan["root_assessment_status"] == "FINITE_CANDIDATES_ASSESSED",
                (case, f, scan["unresolved_valley_count"], scan["unresolved_candidate_count"]))
        candidates = []
        packs = {}
        for q in scan["candidates"]:
            c, pack = evaluate(s, law, q, model, f, sha, previous, key)
            candidates.append(c)
            packs[c["candidate_id"]] = pack
        runtime = [dict(c, profile=packs[c["candidate_id"]][360]) for c in candidates]
        verdict = select_identity(prior, runtime, 1, anchor=not previous)
        require(verdict["status"] == "identified", verdict)
        winner = verdict["candidate_id"]
        freq = verdict["frequency_hz"]
        if not previous:
            require(abs(freq-fp) <= max(.1, 1e-4*fp), "anchor drift")
        else:
            require(all(min(v["high"], v["low"]) >= .95 for c in candidates if c["candidate_id"]==winner
                        for v in c["comparison_samples"]), "phase overlap")
        rows.append(dict(factor=f, n_c_fm3=nc, window_hz=window, step_fraction=abs(freq/fp-1),
                         source_id=key, samples=scan["unique_scan_points"], levels=scan["levels"],
                         samples_sha256=digest(scan["samples"]), candidates=candidates, verdict=verdict))
        previous = packs[winner]
        prior = dict(verdict, profile=previous[360])
        fp = freq
    ref = reference(case, sha, nc, law)
    delta = abs(fp-ref["frequencies_hz"][-1][1])
    require(delta <= max(.2, 2e-4*fp), "independent frequency mismatch")
    return dict(case=case, model=model, law=law, source_sha256=sha, anchor_file_sha256=sha256(hist),
                level=index, controls=LEVELS[index], reference=ref, difference_hz=delta, rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("case", choices=CASES)
    parser.add_argument("level", type=int, choices=range(len(LEVELS)))
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    result = trace(args.case, args.level)
    result["native"] = build_key(Path(native._native_library()._name))
    atomic_json(args.output, result)
