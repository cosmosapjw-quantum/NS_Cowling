"""Independent consistency checks on all six local continuation receipts."""
import copy
import hashlib
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
CASES = {"B11": ("M2", "rapid", [.60,.575,.55]), "B13": ("M3", "slow", [.95,.90,.85,.80,.75])}


def require(test, what):
    if not test:
        raise ValueError(what)


def checksum(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify(case, runs):
    model, law, grid = CASES[case]
    hist = HERE.parent / "N06/historical/c19_baseline_1p" / (model + ".json")
    ref = HERE.parent / "N09" / ("ref_checkpoint_" + case + ".json")
    independent = json.loads(ref.read_bytes())
    history = json.loads(hist.read_bytes())
    anchor = next(d["local_branches"]["p1"]["frequency_hz"] for d in history["densities"]
                  if d["density_factor"] == grid[0])
    roots = [m["frequency_hz"] for m in independent["levels"][-1]["modes"]
             if m["W_total"] == m["V_total"] == 1]
    require(len(roots) == 1 and independent["levels"][-1]["N"] == 4096, "reference")
    require([r["level"] for r in runs] == [0,1,2], "missing controls")
    require(len({tuple(r["controls"]) for r in runs}) == 3, "duplicated control")
    signatures, frequencies, overlaps, jumps, errors, interfaces = {}, [], [], [], [], []
    for run in runs:
        require(run["source_sha256"] == independent["source_sha256"] == history["source_contract_sha256"]
                and run["anchor_file_sha256"] == checksum(hist) and run["reference"]["sha256"] == checksum(ref),
                "source lineage")
        require((run["case"],run["model"],run["law"]) == (case,model,law), "source or law")
        require([r["factor"] for r in run["rows"]] == grid, "chain gap")
        previous, last_id, series = anchor, None, []
        for j, row in enumerate(run["rows"]):
            require(row["window_hz"] == [.88*previous, 1.12*previous], "incomplete local window")
            require(len(row["levels"]) == 2 and all(
                not level["failed_samples"] and len(level["brackets_hz"]) == 1 and
                not level["exact_zero_candidates"] for level in row["levels"]), "finite scan")
            require(len(row["candidates"]) == 1, "non-unique candidate")
            c, v = row["candidates"][0], row["verdict"]
            freq = c["frequency_hz"]
            require(c["numerical_status"] == "LOCAL_ROOT_DIAGNOSTIC_ADMITTED" and
                    c["bracket_hz"] == row["levels"][-1]["brackets_hz"][0] and
                    c["bracket_hz"][0] <= freq <= c["bracket_hz"][1], "root gate")
            require(v["status"] == "identified" and v["selector_status"] == 0 and
                    v["predecessor_id"] == last_id and v["predecessor_hz"] == previous and
                    v["candidate_id"] == c["candidate_id"] and v["frequency_hz"] == freq, "disconnected")
            require(c["signature"] == signatures.setdefault(j, c["signature"]) and
                    all(c["signature"][x+"_total"] == sum(c["signature"][x+"_by_phase"]) == 1
                        for x in ("W","V")), "node signature")
            require([x["n"] for x in c["profile_tests"]] == [180,360,720], "profile resolution")
            for pr in c["profile_tests"]:
                errors.append(pr["max_residual"])
                interfaces.append(pr["junction"])
            require(len(c["comparison_samples"]) == (3 if j else 0), "overlap resolution")
            overlaps.extend(min(o["high"], o["low"]) for o in c["comparison_samples"])
            jumps.append(abs(freq/previous-1))
            require(0 <= c["uncertainty_hz"] <= max(.1, 1e-4*freq), "conditioning")
            require(j or abs(freq-anchor) <= max(.1,1e-4*anchor), "anchor")
            series.append(freq)
            previous, last_id = freq, c["candidate_id"]
        require(abs(series[-1]-roots[0]) <= max(.2,2e-4*roots[0]), "reference discrepancy")
        frequencies.append(series)
    require(min(overlaps) >= .95 and max(jumps) <= .12, "continuation")
    require(max(errors) <= 1e-5 and max(interfaces) <= 1e-9, "residual gate")
    spread = [max(fs)-min(fs) for fs in zip(*frequencies)]
    require(all(d <= max(.1,1e-4*f) for d,f in zip(spread, frequencies[-1])), "control spread")
    return dict(status="RESOLVED_LOCAL_P1", final_hz=frequencies[-1][-1],
                reference_hz=roots[0], absolute_delta_hz=abs(frequencies[-1][-1]-roots[0]),
                max_control_spread_hz=max(spread), max_step_fraction=max(jumps),
                min_phase_overlap=min(overlaps), max_profile_residual=max(errors),
                max_interface_residual=max(interfaces), profiles=len(errors))


def main():
    for case in CASES:
        runs = [json.loads((HERE/f"{case}.{i}.json").read_bytes()) for i in range(3)]
        summary = verify(case, runs)
        for fault in ("missing", "overlap", "competing", "node", "source", "residual"):
            bad = copy.deepcopy(runs)
            r = bad[-1]["rows"][-1]
            c = r["candidates"][0]
            if fault == "missing":
                del bad[-1]["rows"][1]
            elif fault == "overlap":
                c["comparison_samples"][1]["low"] = .949
            elif fault == "competing":
                r["candidates"].append(c)
            elif fault == "node":
                c["signature"]["W_total"] = 2
            elif fault == "source":
                bad[-1]["source_sha256"] = "0"*64
            else:
                c["profile_tests"][-1]["max_residual"] = 1.1e-5
            try:
                verify(case, bad)
            except ValueError:
                continue
            raise RuntimeError("missed control " + fault)
        print(case, json.dumps(summary, allow_nan=False, sort_keys=True))


if __name__ == "__main__":
    main()
