from pathlib import Path
import ast,copy,json,hashlib,platform,sys,xml.etree.ElementTree as ET,numpy,scipy,subprocess
R=Path("/home/cosmosapjw/ns_cowling_wt/integration_main_20261205");S=Path(str(R)+"_state");D=S/"ci_source_numeric"
old=ast.parse((R/"python_frontend/tests/production/test_public_solver_contract.py").read_text())
new=ast.parse((D/"test_public_solver_contract_candidate.py").read_text())
def diagnostic(tree,old=False):
 fn=next(x for x in tree.body if isinstance(x,ast.FunctionDef) and x.name=="test_real_partial_success_no_promoted_B13")
 if old:body=[next(x for x in fn.body if isinstance(x,ast.Assert) and isinstance(x.test,ast.Call) and isinstance(x.test.func,ast.Name) and x.test.func.id=="any")]
 else:
  i=next(i for i,x in enumerate(fn.body) if isinstance(x,ast.Assign) and any(isinstance(y,ast.Name) and y.id=="diagnostics" for y in x.targets))
  body=fn.body[i:-1]
 f=ast.FunctionDef(name="check",args=ast.arguments(posonlyargs=[],args=[ast.arg(arg="w")],kwonlyargs=[],kw_defaults=[],defaults=[]),body=body,decorator_list=[])
 ns={};exec(compile(ast.fix_missing_locations(ast.Module(body=[f],type_ignores=[])),"<diagnostic_assertions>","exec"),ns);return ns["check"]
oldcheck,newcheck=diagnostic(old,True),diagnostic(new)
archive=R/"artifacts/production/N06/root_sensitivity.json";data=json.loads(archive.read_text());results=[]
for label,v in data["cases"]["M3:0.75:historical_flip"]["variants"].items():
 q=v.get("result",{})
 if q.get("status")!="NUMERICALLY_UNRESOLVED" or q.get("trial_frequency_hz") is None or abs(q["trial_frequency_hz"]-2314)>=1:continue
 c=dict(candidate_id="archived:"+label,bracket_hz=q["bracket_hz"],frequency_hz=q["frequency_hz"],numerical_status=q["status"],root_evidence=q)
 w=dict(evidence=dict(candidates=[c]))
 try:oldcheck(w);old_rejected=False
 except AssertionError:old_rejected=True
 newcheck(w)
 bad=copy.deepcopy(w);bad["evidence"]["candidates"][0]["frequency_hz"]=q["trial_frequency_hz"]
 try:newcheck(bad);promotion_rejected=False
 except AssertionError:promotion_rejected=True
 assert old_rejected and promotion_rejected
 results.append(dict(variant=label,trial_frequency_hz=q["trial_frequency_hz"],reason=q["reason"],old_assert_rejected=True,new_assert_passed=True,non_null_unresolved_frequency_rejected=True))
(D/"b13_historical_diagnostic_replay.json").write_text(json.dumps(dict(archive=str(archive),sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),scope="Replay only the diagnostic assertions against pre-existing N06 records; no new numerical campaign and not actual CI worker evidence.",cases=results),indent=2)+"\n")
def summary(p):
 s=list(ET.parse(p).getroot().iter("testsuite"));return {k:sum(int(x.attrib[k]) for x in s) for k in ["tests","failures","errors","skipped"]}
sources=json.loads((D/"candidate_sources.json").read_text())
files=[D/"ci_numeric_contract.patch",D/"candidate_sources.json",D/"candidate_commands.json",D/"local_original_receipt.json",D/"reference_blas_original_receipt.json",D/"upper_rounding_probe.json",D/"b13_historical_diagnostic_replay.json"]
for label in ["local_original","reference_blas_original","injected_old_red","candidate_source_green","candidate_b13_green"]:
 files += [D/(label+".log"),D/(label+".xml")]
receipt=dict(schema="ns_cowling.ci_numeric_contract_resolution.v1",remote_head="00a15610fa4126c0f8d548dc51b487cbc87ad6b3",remote_run_id=47481989977,
 status="isolated_candidate_verified_not_applied",
 scope="Two Python reference h-to-mu scalar conversions; same-coordinate high-precision oracle; three injected-rounding tests; B13 diagnostic test. Native equations, source data, physical admission and all tolerances unchanged.",
 versions=dict(python=sys.version,numpy=numpy.__version__,scipy=scipy.__version__,platform=platform.platform()),
 sources=sources,changed_active_sources=[f for f,d in sources["sources"].items() if hashlib.sha256((R/f).read_bytes()).hexdigest()!=d["old_sha256"]],
 original_local=summary(D/"local_original.xml"),original_reference_blas=summary(D/"reference_blas_original.xml"),
 injected_old_red=summary(D/"injected_old_red.xml"),candidate_source=summary(D/"candidate_source_green.xml"),candidate_b13=summary(D/"candidate_b13_green.xml"),
 historical_unresolved_cases=len(results),
 exact_ci_error_reproduction={x["source"]:dict(h=x["worst_h"],native_piece=x["native_piece"],reference_piece=x["reference_piece"],native_mu=x["mu_native"],lower_rounded_mu=x["mu_reference"],relative_cs2=abs(x["native"][4]-x["python"][4])/abs(x["python"][4])) for x in json.loads((D/"upper_rounding_probe.json").read_text()) if x["direction_ulp"]==-1},
 limitations=["Actual CI NumPy CPU dispatch was not recorded; its exact implementation is unobserved. The one-ULP coordinate/side mechanism reproduces all three exact CI errors.","CI worker_result was not retained, so the exact B13 rejection reason is unobserved. Historical N06 records and actual qualified local public run validate both diagnostic dispositions.","Candidate validation uses isolated Python package overlay, with original R native source root and actual qualified interpreter. Active R has not been patched by this agent."],
 artifacts={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in files})
path=D/"resolution_receipt.json";path.write_text(json.dumps(receipt,indent=2)+"\n");print(json.dumps({k:receipt[k] for k in ["status","changed_active_sources","original_local","original_reference_blas","injected_old_red","candidate_source","candidate_b13","historical_unresolved_cases"]},indent=2));print("RECEIPT",str(path),hashlib.sha256(path.read_bytes()).hexdigest())
