"""Qualify explicit adapter modes, retain original adverse diagnostics."""
import json,sys,math
from pathlib import Path
import numpy as np
from finite_audit import einstein,volume,rel
from compose_modes.background_adapters import EquilibriumAdapter,sha
A=Path("artifacts/full_gr/G22");P=Path(sys.argv[1]);M=json.loads(Path("specs/full_gr/axisymmetric_equilibrium_matrix.json").read_text())
F=json.loads((A/"finite_audit.json").read_text());D=json.loads((A/"derivative_virial_audit.json").read_text());T=M["targets"]
# Published rounded BU values (Stergioulas et al. 2004 and 2006 table).
# Same EOS family; the literature table does not give J.
pub={"BU0":dict(M=1.400,Re=9.59,re=8.13,Omega=0.),"BU4":dict(M=1.543,Re=10.78,re=9.13,Omega=.02084),"BU8":dict(M=1.692,Re=13.07,re=11.26,Omega=.02633)}
out=dict(matrix_sha256=sha("specs/full_gr/axisymmetric_equilibrium_matrix.json"),adapter_sha256=sha("python_frontend/compose_modes/background_adapters.py"),source_audits={k:sha(A/k) for k in ("finite_audit.json","derivative_virial_audit.json")},parity={},published_BU={})
for name in ("BU0","BU4","BU8","Bdiff"):
    rows=[]
    for n in (101,201,401):
        id=f"id_{name}_{n}";b=EquilibriumAdapter.load(P/(id+".json"),interpolation="parity_even")
        res=[]
        for x,t in ((.3,.7),(.5,1.1),(1.5,.7),(2.,1.2)):
            e=einstein(b,x,t,.002);c=einstein(b,x,t,.004)
            res.append(dict(x=x,theta=t,norm=float(np.linalg.norm(e)),step_delta=float(np.linalg.norm(e-c))))
        e=max(v["norm"] for v in res);old=D[id]
        v=volume(b,64);g=F["cases"][id]["globals"]
        rows.append(dict(id=id,interpolation_identity=b.identity,samples=res,max_E=e,all_grid_E=F["cases"][id]["Einstein_max"],odd_diagnostic_E=max(v["norm"] for v in old["derivatives"]["odd"]),GRV2_continuum=old["continuum_GRV2"],GRV2_legacy=old["legacy_GRV2"],GRV3=F["cases"][id]["virial4"]["GRV3"],surface=b.surface_diagnostics(),volume_rel={k:(0. if v[k]==g[k]==0 else rel(v[k],g[k])) for k in v}))
    out["parity"][name]=rows
    if name in pub:
        g=F["cases"][f"id_{name}_401"]["globals"]
        out["published_BU"][name]=dict(reference=pub[name],relative={k:(0. if g[k]==v==0 else rel(g[k],v)) for k,v in pub[name].items()},J_reference=None,source="Stergioulas et al., MNRAS 352 (2004) 1089 Table 1; MNRAS 368 (2006) 1609")
for name,rows in out["parity"].items():
    print(name,"parity E",[(r["max_E"],r["odd_diagnostic_E"]) for r in rows],"GRV2",[r["GRV2_continuum"] for r in rows],"GRV3",[r["GRV3"] for r in rows],flush=True)
TOV=F["TOV"];slow=F["slow"];cross=F["cross_code"];ref=F["grid_refinement"]
checks={
 "TOV":TOV["M_rel"]<T["TOV_M_R_relative"] and TOV["R_rel"]<T["TOV_M_R_relative"] and TOV["max_metric_abs"]<T["TOV_metric_absolute"],
 "slow_scalar_targets":all(x["relative"]["M"]<T["Hartle_mass_radius_relative"] and x["relative"]["Re"]<T["Hartle_mass_radius_relative"] and x["relative"]["J"]<T["Hartle_J_relative"] and x["relative"]["Q"]<T["Hartle_Q_relative"] for x in slow),
 "slow_truncation_certified":False,
 "BU8_cross_implementation":max(cross.values())<T["global_cross_code_relative"],
 "published_BU_M_R_Omega":all(max(v["relative"].values())<T["global_cross_code_relative"] for v in out["published_BU"].values()),
 "independent_full_GR_algorithm_sequence_M_J_surface":False,
 "grid_global":all(max(v["mid_to_fine"].values())<T["grid_global_relative"] and v["surface_mid_fine"]<T["surface_shape_relative"] and v["surface_mid_fine"]<v["surface_coarse_mid"] for v in ref.values()),
 "parity_E_convergence":all(rows[-1]["max_E"]<T["local_einstein_dimensionless"] and rows[-1]["odd_diagnostic_E"]<T["local_einstein_dimensionless"] and rows[0]["max_E"]>rows[1]["max_E"]>rows[2]["max_E"] for rows in out["parity"].values()),
 "all_grid_E_target":all(rows[-1]["all_grid_E"]<T["local_einstein_dimensionless"] for rows in out["parity"].values()),
 "continuum_virial":all(rows[-1]["GRV2_continuum"]<T["virial_target"] and rows[-1]["GRV3"]<T["virial_target"] and rows[0]["GRV2_continuum"]>rows[-1]["GRV2_continuum"] for rows in out["parity"].values()),
 "native_legacy_GRV2_target":F["cases"]["rns_BU8_401"]["globals"]["grv2"]<T["virial_target"],
 "differential_law":all(v["raw"]["law_rel"]<T["law_relative"] and v["raw"]["first_integral_abs"]<T["first_integral_absolute"] for k,v in F["cases"].items() if "Bdiff" in k),
 "volume_surface_crosscheck":all(max(v["volume_rel"].values())<.002 for v in F["cases"].values()),
}
out["checks"]=checks
out["acceptance"]={"AC-G22-01":"PARTIAL_SCOPED","AC-G22-02":"PARTIAL_SCOPED","AC-G22-03":"PASS_SCOPED" if checks["parity_E_convergence"] and checks["continuum_virial"] and checks["grid_global"] else "PARTIAL_SCOPED","AC-G22-04":"PASS_SCOPED" if checks["differential_law"] else "PARTIAL_SCOPED"}
out["scope"]="Only explicit parity-even derivative estimator admitted at fixed off-axis samples, not all-grid interpolation or global second-derivative bound. No independent full-GR algorithm sequence, no certified Hartle truncation envelope."
(A/"qualification.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
print(checks,out["acceptance"],flush=True)
