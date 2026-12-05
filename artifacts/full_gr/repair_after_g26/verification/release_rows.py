"""Assess the frozen G19 rows at the rebuilt wheel and store scope and provenance."""
import hashlib
import json
from pathlib import Path

base=Path(__file__).resolve().parents[1]
def read(p):
    return json.loads((base/p).read_text())
def digest(p):
    return hashlib.sha256((base/p).read_bytes()).hexdigest()

previous=read("../followup_20261202/g19_admission/supplement.json")
replayed=read("verification/previous.json")
assert len(replayed)==9 and all(r['execution']['status']=='COMPLETED' for r in replayed)
wheel=read("g19_interface/wheel_identity.json")
runtime=wheel["final_runtime_code_sha256"]
assert all(r["source"]==runtime for r in replayed)
assert read("verification/axial.json")["passed"]
css=read("g19_interface/claim_rows.json")
assert len(css)==2 and all(r['status']=='ADMITTED_SCOPED' for r in css)
def mode_result(path):
    r=read(path)['result']
    assert r['provenance']['source']['code_sha256']==runtime
    assert r['regions'][0]['count']==r['regions'][0]['recovered']==1 and len(r['modes'])==1
    return r
rate=mode_result("damping/installed.json")
m=rate['modes'][0]
assert m['rate_status']=='DAMPING_RESOLVED_EMPIRICAL' and m['observables']['damping_time_s']>0
lo=read('g19_radial/installed_budget.json')
mode_result('g19_radial/installed.json')
c=lo['public_comparison']
assert c['status']=='REFERENCE_AGREES_SCOPED' and c['imag']+c['imag_reference_indicator']<=lo['decision']['target_imag']
hi=read('g19_high_p/installed_budget.json')
mode_result('g19_high_p/installed.json')
assert hi['decision']['damping_status']=='DAMPING_UNRESOLVED'
current=read('stationary/installed.json')
assert current['public_result']['provenance']['source']['code_sha256']==runtime and current['independent_current_rank']==6
links={'interface_radial':['g19_interface/claim_rows.json'],'interface_polar':['g19_interface/claim_rows.json'],
       'damping_api':['damping/installed.json'],'stratified_g':['g19_radial/installed_budget.json'],
       'polar_w':['damping/installed.json'],'high_p':['g19_high_p/installed_budget.json'],
       'global_stationary':['stationary/installed.json']}
rows=[]
for old in previous["claims"]:
    name=old["id"]
    fs=links.get(name,['verification/previous.json' if old['mandatory'] else 'verification/axial.json'])
    status="ADMITTED_SCOPED" if name in ("interface_radial","interface_polar","damping_api","stratified_g") else old["status"]
    scope=next((r["scope"] for r in css if r["id"]==name),old["scope"])
    if name=="damping_api": scope="Installed smooth KR3 counted polar disk, finite per-call rate budget."
    if name=="stratified_g": scope="One counted frozen-composition pole with independent flux-width local reference; family unclassified."
    rows.append(dict(id=name,status=status,prior_status=old["status"],mandatory=old['mandatory'],scope=scope,
                     files={p:digest(p) for p in fs}))
assert sum(r['mandatory'] and r['status']=='ADMITTED_SCOPED' for r in rows)==14
(base/'release_rows.json').write_text(json.dumps(dict(wheel=wheel['wheel_sha256'],runtime=runtime,
    predecessor=digest("../followup_20261202/g19_admission/supplement.json"),rows=rows),indent=2)+'\n')
