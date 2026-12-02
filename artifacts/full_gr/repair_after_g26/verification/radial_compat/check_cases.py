"""Replay only published smooth radial requests with their frozen budgets."""
import json
from pathlib import Path
import sys
import time
import numpy as np
import scipy
from compose_modes.api import execute_case
from compose_modes.provenance import ensure_build


def main():
    root,cache_path,out=map(Path,sys.argv[1:])
    prior=root/"artifacts/full_gr/followup_20261202"
    stable=json.loads((prior/"g19_admission/prior_installed.json").read_text())
    h8=json.loads((prior/"g19_radial/installed.json").read_text())
    requests=[(a,b) for a,b in zip(stable["config"]["cases"],stable["results"],strict=True)
              if a["case_id"] in ("radial_stable","radial_unstable","radial_neutral")]
    requests.append((h8["case"],h8["result"]))
    build=ensure_build(cache_path)
    evidence=dict(numpy=np.__version__,scipy=scipy.__version__,executable=sys.executable,cases=[])
    for case,expected in requests:
        start=time.monotonic()
        actual=execute_case(case,build).as_dict()
        row=dict(case_id=case["case_id"],budget=case["accuracy"]["operator_budget"],
                 expected_status=expected["execution"]["status"],execution=actual["execution"],
                 modes=actual["modes"],expected_omega=[m["omega"] for m in expected["modes"]],
                 elapsed_s=time.monotonic()-start)
        evidence["cases"].append(row)
        out.write_text(json.dumps(evidence,indent=2,allow_nan=False)+"\n")
        status=actual["execution"]["status"]
        print(case["case_id"],actual["execution"],flush=True)
        if status!="COMPLETED":
            continue
        assert [(r["count"],r["status"]) for r in actual["regions"]]==[(r["count"],r["status"]) for r in expected["regions"]]
        for m,ref in zip(actual["modes"],expected["modes"],strict=True):
            assert (m["root_status"],m["rate_status"])==(ref["root_status"],ref["rate_status"])
            for name in ("real","imag"):
                if ref["omega"][name] is None:
                    assert m["omega"][name] is None
                else:
                    np.testing.assert_allclose(m["omega"][name],ref["omega"][name],rtol=1e-9,atol=1e-6)
        assert actual["execution"]["evaluations"]<=row["budget"]
    assert len(requests)==4
    assert all(r["execution"]["status"]=="COMPLETED" for r in evidence["cases"])


if __name__=="__main__":
    main()
