from pathlib import Path
import difflib,hashlib,json
R=Path("/home/cosmosapjw/ns_cowling_wt/integration_main_20261205");D=Path(str(R)+"_state/ci_source_numeric")
rel="python_frontend/tests/production/test_public_solver_contract.py"
old=(R/rel).read_text()
needle='    assert any(q["frequency_hz"] and abs(q["frequency_hz"]-2314)<1 for q in w["evidence"]["candidates"])'
new='''    # N06 root_contract R10 records this candidate crossing local admission
    # under control variation; N07 forbids promoting it to an identified p1.
    # Preserve the attempted root and its actual disposition, including rejection.
    diagnostics = w["evidence"]["candidates"]
    q = next(q for q in diagnostics if q["bracket_hz"][0] < 2314 < q["bracket_hz"][1])
    root = q["root_evidence"]
    assert root["mode_identity"] == "NOT_EVALUATED_N07"
    assert q["numerical_status"] == root["status"]
    assert root["trial_frequency_hz"] is not None and abs(root["trial_frequency_hz"]-2314)<1
    if q["numerical_status"] == "LOCAL_ROOT_DIAGNOSTIC_ADMITTED":
        assert q["frequency_hz"] == root["frequency_hz"] == root["trial_frequency_hz"]
    else:
        assert q["numerical_status"] == "NUMERICALLY_UNRESOLVED"
        assert q["frequency_hz"] is root["frequency_hz"] is None
        assert root["reason"]
'''
assert old.count(needle)==1
newtext=old.replace(needle,new.rstrip())
patch="".join(difflib.unified_diff(old.splitlines(True),newtext.splitlines(True),fromfile="a/"+rel,tofile="b/"+rel))
(D/"b13_diagnostic_contract.patch").write_text(patch)
(D/"test_public_solver_contract_candidate.py").write_text(newtext.replace("ROOT=Path(__file__).resolve().parents[3]","ROOT=Path("+repr(str(R))+")"))
print("PATCH_SHA256",hashlib.sha256(patch.encode()).hexdigest())
print(patch)
