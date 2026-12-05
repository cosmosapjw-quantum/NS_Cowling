"""Verify the frozen N11 seed projection against its original receipts."""
import json,gzip,hashlib,sys
from pathlib import Path
from compose_cowling._run_authority import authority,AUTHORITY_SHA256
ROOT=Path(__file__).resolve().parents[3]
def read(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def hashobj(x):return hashlib.sha256(json.dumps(x,sort_keys=True,separators=(",",":"),allow_nan=False).encode()).hexdigest()
a=authority();A=ROOT/"artifacts/production";n02=A/"eos_source_conformance.json";n07=A/"N07/mode_identity.json";pr=A/"N07/profiles.json.gz"
assert a["n02_sha256"]==sha(n02)
assert a["n02_sources"]=={x["source"]:x["sha256"] for x in read(n02)["sources"]}
b=read(n07)["fixed_matrix_cases"];p=json.loads(gzip.decompress(pr.read_bytes()))
assert hashobj(a)==AUTHORITY_SHA256
verified={}
for q in a["cases"]:
    k=q["id"]
    if k in b and k in ("B07","B08","B09","B10","B11","B12","B13","B14"):
        z=b[k];assert q["source_sha256"]==z["source_sha256"] and q["central_value"]==z["n_c_fm3"] and q["evidence_sha256"]==sha(n07) and q["evidence_profile_sha256"]==sha(pr)
        assert set(q["seeds"])=={l for l,x in z["labels"].items() if x["status"]=="identified"}
        for l,s in q["seeds"].items():
            x=z["labels"][l];c=next(c for c in z["candidates"] if c["candidate_id"]==x["candidate_id"])
            v=p[s["profile_key"]];rows=v["profile"]
            assert s["frequency_hz"]==x["frequency_hz"] and s["candidate_id"]==x["candidate_id"] and s["signature"]==c["signature"]
            assert s["profile_sha256"]==hashobj(v)==c["resolutions"]["360"]["profile_sha256"]
            assert s["profile"]==dict(phase=[x["phase_index"] for x in rows],r=v["canonical_radius_km"],W=[x["W"] for x in rows],V=[x["V_km_inverse"] for x in rows],weight=v["weight_geom_km2"])
        assert q["rejected"]=={l:x["reason"] for l,x in z["labels"].items() if x["status"]!="identified"}
    elif k=="smooth_canonical":
        f=ROOT/"data/stellar_consumers_20261117/cowling/EXACT_NATIVE_CUTOFF.json";x=read(f)
        assert q["evidence_sha256"]==sha(f) and q["source_sha256"]==a["n02_sources"]["smooth"]
        assert q["central_value"]==x["background"]["central_density_fm3"] and q["surface_h"]==x["background"]["surface_h"]
        for l,m in zip(("f","p1"),x["modes"]):assert q["seeds"][l]["frequency_hz"]==m["frequency_hz"]
    else:
        f=A/"N08/independent_results.json";x=read(f)["cases"][k]["reference"]
        assert q["evidence_sha256"]==sha(f) and q["source_sha256"]==sha(ROOT/"validation/reference/analytic_fixtures.json")
        assert q["central_value"]==x["background"]["hc"] and q["surface_h"]==x["background"]["surface_h"]
        for l,m in zip(("f","p1"),x["modes"][:2]):assert q["seeds"][l]["frequency_hz"]==m["frequency_hz"]
    verified[k]={"source_sha256":q["source_sha256"],"identified_labels":list(q["seeds"]),"unresolved_labels":q["rejected"],"evidence_sha256":q["evidence_sha256"]}
assert len(verified)==13 and sum(len(x["identified_labels"]) for x in verified.values())==17
Path(sys.argv[1]).write_text(json.dumps(dict(status="PASS_SCOPED",authority_sha256=AUTHORITY_SHA256,cases=verified,scope="byte-derived projection, no new numerical claim"),indent=2)+"\n")
print("AUTHORITY_PROJECTION",len(verified),17,AUTHORITY_SHA256)
