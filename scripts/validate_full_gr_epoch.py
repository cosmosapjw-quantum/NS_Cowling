#!/usr/bin/env python3
"""Verify the frozen full-GR plan and its separate execution overlay.

The original planning validator is preserved byte-for-byte. The repository
adapter binds it to the actual files and Git history; it does not certify
stellar physics or reinterpret the closed production-v1 claims.
"""
import argparse
import hashlib
import json
from pathlib import Path
import runpy
import shutil
import subprocess
import tempfile

ROOT=Path(__file__).resolve().parents[1]
PARENT="c78870f9127ef657a88f54751b6887bf5d3a5558"
TREE="7bb1f7adbc0e3e8a8bf168a54df9b8781172e764"
EPOCH="full-gr-general-modes-v1-20261201"
TOPOLOGY="28afb6e37235163b4c44178b920c6b3777b1a0f678f0ca9b686d64d9c9c67de8"
# Original archive member names and exact hashes observed in prior pack.
PLAN_MEMBERS={
    "docs/full_gr/PLAN.md":("PLAN.md","82d745970e9ff16a8942392731d8c02edb1718193869e4fbb819292b722699c5"),
    "docs/full_gr/SPEC.md":("SPEC.md","c25d9139818d6ab145a46c7064a99ccbb07d1f6a6bc3c5f8bc8ec08104b8e5f9"),
    "specs/full_gr/baseline.json":("baseline.json","a7f4c6715c824cbe90764ec2684c53f60b6a326e105a289fe8c9c3eca7898def"),
    "specs/full_gr/dag_lock.json":("dag_lock.json","9220f0b1ff8bbdeab6463653ebd9183134f23d81ce195572c2b0e55745dcdeab"),
    "specs/full_gr/benchmark_matrix.json":("benchmark_matrix.json","e3e371c453198a6f88a8055ed2e09b123bc5467d0f98f502c384106064679a58"),
    "specs/full_gr/capabilities.json":("mode_support_matrix.json","97433336e53910d14672d877a2e2b584f39fce30f776c02a7b2568217d91ea93"),
    "specs/full_gr/source_registry.json":("source_registry.json","b07c52d07a1a2948d29f2e5bc65b2b7f781fbc920597e50146243ff8c5e97389"),
    "specs/full_gr/validate_plan.py":("validate_plan.py","16cdac7c0a49d18eeedaa7394fac513962cc63972b530134804b76fe78df0d4e"),
}
def require(ok,msg):
    if not ok:raise ValueError(msg)
def sha(p):
    with Path(p).open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def digest(data):
    return hashlib.sha256(data).hexdigest()
def read(p):
    def unique(pairs):
        d={}
        for k,v in pairs:
            require(k not in d,"duplicate JSON key "+k)
            d[k]=v
        return d
    return json.loads(Path(p).read_bytes(),object_pairs_hook=unique)
def git(root,*a):
    return subprocess.check_output(["git","-C",str(root),*a],stderr=subprocess.PIPE).decode().strip()
def blob(root,commit,path):
    return subprocess.check_output(["git","-C",str(root),"show",commit+":"+path],stderr=subprocess.PIPE)
def stage_plan(root,target):
    for p,(name,_) in PLAN_MEMBERS.items():shutil.copyfile(root/p,target/name)
def validate_original(root):
    require(__debug__,"original planning validator requires assertions; do not run with -O")
    return runpy.run_path(str(root/"validate_plan.py"))["validate"](root)
def verify_plan(root=ROOT):
    root=Path(root)
    for p,(_,h) in PLAN_MEMBERS.items():require(sha(root/p)==h,"locked planning member differs: "+p)
    with tempfile.TemporaryDirectory(prefix="ns_full_gr_plan_") as t:
        tmp=Path(t);stage_plan(root,tmp);res=validate_original(tmp)
    require(res["topology_sha256"]==TOPOLOGY,"topology identity")
    require(res["scientific_acceptance_pass_count"]==0,"false science in immutable proposal")
    return res

def verify_baseline(root=ROOT,*,live=False):
    """Check original Cowling bytes at their original revision, not new GR code."""
    root=Path(root);base=read(root/"specs/full_gr/baseline.json")
    require(base["commit"]==PARENT and base["tree"]==TREE,"baseline lock")
    require(git(root,"rev-parse",PARENT+"^{tree}")==TREE,"source tree mismatch")
    require(subprocess.run(["git","-C",str(root),"merge-base","--is-ancestor",PARENT,"HEAD"]).returncode==0,"baseline not ancestor")
    old="specs/production/dag_status.json";release="artifacts/production/N13/release_manifest.json";identity="artifacts/production/N13/source_identity.json"
    olds=json.loads(blob(root,PARENT,old));r=json.loads(blob(root,PARENT,release));s=json.loads(blob(root,PARENT,identity))
    require(olds["nodes"]=={f"N{i:02d}":"PASS_SCOPED" for i in range(14)},"old node dispositions")
    require(olds["acceptance_counts"]=={"PASS_SCOPED":59,"NOT_RUN":0} and olds["next_node"] is None,"old epoch not closed")
    prior=dict(nodes=14,acceptance=59,next_node=None,verdict=r["release"],historical_compatibility=r["historical_compatibility"],redistribution=r["public_redistribution"])
    require(prior==base["previous_epoch"] and r["final_acceptance"]==59,"old claim changed")
    require(olds["release"]==prior["verdict"]=="PRODUCTION_READY_SCOPED","old scoped verdict")
    require(prior["historical_compatibility"]=="FAILED_STRICT_MIGRATION" and prior["redistribution"]=="BLOCKED_LICENSE_CLEARANCE","known failure lost")
    require(r["source_commit"]==s["solver_commit"] and r["source_tree"]==s["solver_tree"] and r["code_sha256"]==s["code_sha256"],"N13 release execution identity")
    require(git(root,"rev-parse",s["solver_commit"]+"^{tree}")==s["solver_tree"],"N13 historical execution tree")
    planned=base["source_files"]
    require(len(planned)==len({x["path"] for x in planned})==10,"source list population")
    for row in planned:
        p,h=row["path"],row["sha256"]
        require(digest(blob(root,PARENT,p))==h,"planned source mismatch: "+p)
        if live:require(sha(root/p)==h,"current source differs: "+p)
    require(len(s["files"])==98,"runtime population")
    require(digest(json.dumps(s["files"],sort_keys=True,separators=(",",":"),ensure_ascii=False).encode())==s["code_sha256"],"runtime aggregate identity")
    for p,h in s["files"].items():
        require(digest(blob(root,PARENT,p))==h,"runtime baseline differs: "+p)
        require(digest(blob(root,s["solver_commit"],p))==h,"runtime execution differs: "+p)
        if live:require(sha(root/p)==h,"live runtime differs: "+p)
    receipts={p:digest(blob(root,PARENT,p)) for p in (old,release,identity)}
    if live:
        for p,h in receipts.items():require(sha(root/p)==h,"prior evidence changed: "+p)
    return dict(status="PASS_BASELINE_IDENTITY",baseline_commit=PARENT,baseline_tree=TREE,previous_epoch=prior,
        prior_solver_commit=s["solver_commit"],prior_solver_tree=s["solver_tree"],prior_solver_code_sha256=s["code_sha256"],
        planned_source_files_verified=10,runtime_files_verified=98,live_source_checked=live,
        prior_receipt_sha256=receipts,
        scope="byte identity and scoped prior claims; no new Cowling regression or GR science rerun")

def initial_overlay(dag,complete_g00=False):
    nodes={n["id"]:("PASS_SCOPED" if complete_g00 and n["id"]=="G00" else "READY" if n["id"]==("G01" if complete_g00 else "G00") else "BLOCKED_DEPENDENCY") for n in dag["nodes"]}
    ac={a["id"]:("PASS_SCOPED" if complete_g00 and n["id"]=="G00" else "NOT_RUN") for n in dag["nodes"] for a in n["acceptance"]}
    return dict(schema="ns_cowling.full_gr.execution_status.v1",epoch=EPOCH,topology_sha256=TOPOLOGY,nodes=nodes,acceptance=ac,
        acceptance_counts={"PASS_SCOPED":4 if complete_g00 else 0,"NOT_RUN":124 if complete_g00 else 128},
        scientific_solver_execution="NOT_RUN",scientific_acceptance_pass_count=0,
        next_node="G01" if complete_g00 else "G00",release="NOT_CERTIFIED",
        evidence="artifacts/full_gr/G00_node_record.json" if complete_g00 else None)
def verify_g00_overlay(dag,state):
    """G00-specific contract, deliberately not a future-stage release gate."""
    require(state["nodes"].get("G00") in ("READY","PASS_SCOPED"),"invalid G00 phase")
    complete=state["nodes"]["G00"]=="PASS_SCOPED"
    require(state==initial_overlay(dag,complete),"G00 overlay invents a status, claim or dependency readiness")
    return state
def g01_overlay(dag,complete=False):
    """Exact finite transition for G01; no future completion is implied."""
    state=initial_overlay(dag,True)
    if not complete:return state
    completed={"G00","G01"}
    for n in dag["nodes"]:
        state["nodes"][n["id"]]=("PASS_SCOPED" if n["id"] in completed
            else "READY" if set(n["depends_on"])<=completed else "BLOCKED_DEPENDENCY")
        if n["id"]=="G01":
            for a in n["acceptance"]:state["acceptance"][a["id"]]="PASS_SCOPED"
    ready=[k for k,v in state["nodes"].items() if v=="READY"]
    require(ready==["G02"],"G01 fixed successor changed")
    state.update(acceptance_counts={"PASS_SCOPED":8,"NOT_RUN":120},next_node=ready[0],
                 evidence="artifacts/full_gr/G01_node_record.json")
    return state

def g02_resource_blocked_overlay(dag):
    """Retain G02 L evidence without passing the locked S campaign."""
    state=g01_overlay(dag,True)
    state["nodes"]["G02"]="BLOCKED_RESOURCE"
    for node in dag["nodes"]:
        if node["id"]=="G02":
            for ac in node["acceptance"]:
                state["acceptance"][ac["id"]]="BLOCKED_RESOURCE"
    state.update(acceptance_counts={"PASS_SCOPED":8,"BLOCKED_RESOURCE":4,"NOT_RUN":116},
                 next_node="G02",evidence="artifacts/full_gr/G02_node_record.json")
    return state

def g02_completed_overlay(dag):
    """G02 completion after the explicit reduced-allocation campaign."""
    state=g02_resource_blocked_overlay(dag)
    completed={"G00","G01","G02"}
    for n in dag["nodes"]:
        state["nodes"][n["id"]]=("PASS_SCOPED" if n["id"] in completed else
                "READY" if set(n["depends_on"])<=completed else "BLOCKED_DEPENDENCY")
        if n["id"]=="G02":
            for a in n["acceptance"]:state["acceptance"][a["id"]]="PASS_SCOPED"
    ready=[k for k,v in state["nodes"].items() if v=="READY"]
    require(ready==["G03"],"G02 fixed successor changed")
    state.update(acceptance_counts={"PASS_SCOPED":12,"NOT_RUN":116},
                 next_node=ready[0],evidence="artifacts/full_gr/G02_completion_record.json")
    return state

def g03_completed_overlay(dag):
    """Background science completed; stellar perturbation spectrum not run."""
    state=g02_completed_overlay(dag)
    completed={"G00","G01","G02","G03"}
    for n in dag["nodes"]:
        state["nodes"][n["id"]]=("PASS_SCOPED" if n["id"] in completed else
                "READY" if set(n["depends_on"])<=completed else "BLOCKED_DEPENDENCY")
        if n["id"]=="G03":
            for a in n["acceptance"]:state["acceptance"][a["id"]]="PASS_SCOPED"
    ready=[k for k,v in state["nodes"].items() if v=="READY"]
    require(ready==["G04"],"G03 fixed successor changed")
    state.update(acceptance_counts={"PASS_SCOPED":16,"NOT_RUN":112},
                 next_node=ready[0],evidence="artifacts/full_gr/G03_node_record.json",
                 background_execution="EXECUTED_SCOPED",background_scientific_acceptance_pass_count=4)
    return state

def g04_completed_overlay(dag):
    """G04 local tensor and radial reduced contract, not a spectrum result."""
    state=g03_completed_overlay(dag)
    completed={"G00","G01","G02","G03","G04"}
    for n in dag["nodes"]:
        state["nodes"][n["id"]]=("PASS_SCOPED" if n["id"] in completed else
                "READY" if set(n["depends_on"])<=completed else "BLOCKED_DEPENDENCY")
        if n["id"]=="G04":
            for a in n["acceptance"]:state["acceptance"][a["id"]]="PASS_SCOPED"
    ready=[k for k,v in state["nodes"].items() if v=="READY"]
    require(ready==["G05","G06","G07","G08","G09","G10","G20"],"G04 fixed ready set changed")
    state.update(acceptance_counts={"PASS_SCOPED":20,"NOT_RUN":108},
        next_node=ready[0],evidence="artifacts/full_gr/G04_node_record.json",
        linearized_operator_execution="EXECUTED_SCOPED",
        linearized_operator_acceptance_pass_count=4)
    return state

def g05_completed_overlay(dag):
    """G05 smooth radial spectral campaign; no other sector certified."""
    state=g04_completed_overlay(dag)
    completed={"G00","G01","G02","G03","G04","G05"}
    for n in dag["nodes"]:
        state["nodes"][n["id"]]=("PASS_SCOPED" if n["id"] in completed else
                "READY" if set(n["depends_on"])<=completed else "BLOCKED_DEPENDENCY")
        if n["id"]=="G05":
            for a in n["acceptance"]:state["acceptance"][a["id"]]="PASS_SCOPED"
    ready=[k for k,v in state["nodes"].items() if v=="READY"]
    require(ready==["G06","G07","G08","G09","G10","G20"],"G05 fixed ready set changed")
    state.update(acceptance_counts={"PASS_SCOPED":24,"NOT_RUN":104},
        next_node=ready[0],evidence="artifacts/full_gr/G05_node_record.json",
        scientific_solver_execution="EXECUTED_SCOPED",scientific_acceptance_pass_count=4,
        radial_solver_execution="EXECUTED_SCOPED",radial_scientific_acceptance_pass_count=4)
    return state

def g06_completed_overlay(dag):
    """G06 scoped exceptional dipole and stationary-current campaign."""
    state=g05_completed_overlay(dag)
    completed={"G00","G01","G02","G03","G04","G05","G06"}
    for n in dag["nodes"]:
        state["nodes"][n["id"]]=("PASS_SCOPED" if n["id"] in completed else
            "READY" if set(n["depends_on"])<=completed else "BLOCKED_DEPENDENCY")
        if n["id"]=="G06":
            for a in n["acceptance"]:state["acceptance"][a["id"]]="PASS_SCOPED"
    ready=[k for k,v in state["nodes"].items() if v=="READY"]
    require(ready==["G07","G08","G09","G10","G20"],"G06 fixed ready set changed")
    state.update(acceptance_counts={"PASS_SCOPED":28,"NOT_RUN":100},
        next_node=ready[0],evidence="artifacts/full_gr/G06_node_record.json",
        scientific_acceptance_pass_count=8,
        dipole_solver_execution="EXECUTED_SCOPED",dipole_scientific_acceptance_pass_count=4,
        stationary_global_nullspace="UNRESOLVED_NULLSPACE")
    return state

def g07_completed_overlay(dag):
    """G07 scoped coupled polar interior, no outgoing spectrum certified."""
    state=g06_completed_overlay(dag)
    completed={"G00","G01","G02","G03","G04","G05","G06","G07"}
    for n in dag["nodes"]:
        state["nodes"][n["id"]]=("PASS_SCOPED" if n["id"] in completed else
            "READY" if set(n["depends_on"])<=completed else "BLOCKED_DEPENDENCY")
        if n["id"]=="G07":
            for a in n["acceptance"]:state["acceptance"][a["id"]]="PASS_SCOPED"
    ready=[k for k,v in state["nodes"].items() if v=="READY"]
    require(ready==["G08","G09","G10","G20"],"G07 fixed ready set changed")
    state.update(acceptance_counts={"PASS_SCOPED":32,"NOT_RUN":96},
        next_node=ready[0],evidence="artifacts/full_gr/G07_node_record.json",
        scientific_acceptance_pass_count=12,
        polar_operator_execution="EXECUTED_SCOPED",polar_operator_acceptance_pass_count=4,
        polar_outgoing_spectrum="NOT_RUN",polar_low_frequency_conditioning="UNRESOLVED")
    return state

def g08_completed_overlay(dag):
    """G08 axial finite-frequency and stationary current operator, not QNMs."""
    state=g07_completed_overlay(dag)
    completed={"G00","G01","G02","G03","G04","G05","G06","G07","G08"}
    for n in dag["nodes"]:
        state["nodes"][n["id"]]=("PASS_SCOPED" if n["id"] in completed else
            "READY" if set(n["depends_on"])<=completed else "BLOCKED_DEPENDENCY")
        if n["id"]=="G08":
            for a in n["acceptance"]:state["acceptance"][a["id"]]="PASS_SCOPED"
    ready=[k for k,v in state["nodes"].items() if v=="READY"]
    require(ready==["G09","G10","G20"],"G08 fixed ready set changed")
    state.update(acceptance_counts={"PASS_SCOPED":36,"NOT_RUN":92},
        next_node=ready[0],evidence="artifacts/full_gr/G08_node_record.json",
        scientific_acceptance_pass_count=16,
        axial_operator_execution="EXECUTED_SCOPED",axial_operator_acceptance_pass_count=4,
        axial_outgoing_spectrum="NOT_RUN",axial_stationary_global_nullspace="UNRESOLVED_NULLSPACE")
    return state

def g09_completed_overlay(dag):
    """G09 ideal sheet-free phase interfaces and scoped radial roots."""
    state=g08_completed_overlay(dag)
    completed={f"G{i:02d}" for i in range(10)}
    for n in dag["nodes"]:
        state["nodes"][n["id"]]=("PASS_SCOPED" if n["id"] in completed else
            "READY" if set(n["depends_on"])<=completed else "BLOCKED_DEPENDENCY")
        if n["id"]=="G09":
            for a in n["acceptance"]:state["acceptance"][a["id"]]="PASS_SCOPED"
    ready=[k for k,v in state["nodes"].items() if v=="READY"]
    require(ready==["G10","G20"],"G09 fixed ready set changed")
    state.update(acceptance_counts={"PASS_SCOPED":40,"NOT_RUN":88},
        next_node=ready[0],evidence="artifacts/full_gr/G09_node_record.json",
        scientific_acceptance_pass_count=20,
        ideal_junction_execution="EXECUTED_SCOPED",ideal_junction_acceptance_pass_count=4,
        finite_rate_conversion="BLOCKED_INPUT",surface_stress_model="BLOCKED_INPUT",
        interface_polar_qnm_spectrum="NOT_RUN")
    return state

def g10_completed_overlay(dag):
    """G10 fixed-frequency outgoing exterior, not a stellar root search."""
    state=g09_completed_overlay(dag)
    completed={f"G{i:02d}" for i in range(11)}
    for n in dag["nodes"]:
        state["nodes"][n["id"]]=("PASS_SCOPED" if n["id"] in completed else
            "READY" if set(n["depends_on"])<=completed else "BLOCKED_DEPENDENCY")
        if n["id"]=="G10":
            for a in n["acceptance"]:state["acceptance"][a["id"]]="PASS_SCOPED"
    ready=[k for k,v in state["nodes"].items() if v=="READY"]
    require(ready==["G11","G15","G20"],"G10 fixed ready set changed")
    state.update(acceptance_counts={"PASS_SCOPED":44,"NOT_RUN":84},
        next_node=ready[0],evidence="artifacts/full_gr/G10_node_record.json",
        scientific_acceptance_pass_count=24,
        outgoing_exterior_execution="EXECUTED_SCOPED",outgoing_exterior_acceptance_pass_count=4,
        outgoing_cut_lateral_limits="UNRESOLVED_OUTGOING",
        outgoing_global_frequency_domain="NOT_CERTIFIED",stellar_complex_root_search="NOT_RUN")
    return state

def g11_completed_overlay(dag):
    """G11 finite numerical complex root accounting on two smooth-star disks."""
    state=g10_completed_overlay(dag)
    completed={f"G{i:02d}" for i in range(12)}
    for n in dag["nodes"]:
        state["nodes"][n["id"]]=("PASS_SCOPED" if n["id"] in completed else
            "READY" if set(n["depends_on"])<=completed else "BLOCKED_DEPENDENCY")
        if n["id"]=="G11":
            for a in n["acceptance"]:state["acceptance"][a["id"]]="PASS_SCOPED"
    ready=[k for k,v in state["nodes"].items() if v=="READY"]
    require(ready==["G12","G14","G15","G20"],"G11 fixed ready set changed")
    state.update(acceptance_counts={"PASS_SCOPED":48,"NOT_RUN":80},
        next_node=ready[0],evidence="artifacts/full_gr/G11_node_record.json",
        scientific_acceptance_pass_count=28,
        stellar_complex_root_search="EXECUTED_SCOPED",
        complex_spectrum_execution="EXECUTED_SCOPED",complex_spectrum_acceptance_pass_count=4,
        polar_outgoing_spectrum="COUNT_MATCHED_NUMERICALLY_SCOPED_DISK",
        axial_outgoing_spectrum="COUNT_MATCHED_NUMERICALLY_SCOPED_DISK",
        stellar_counted_windows=2,stellar_recovered_multiplicity=2,
        stellar_global_spectrum_completeness="NOT_CERTIFIED")
    return state

def g12_completed_overlay(dag):
    """G12 scoped low-frequency chart and finite conditioning campaign."""
    state=g11_completed_overlay(dag)
    completed={f"G{i:02d}" for i in range(13)}
    for n in dag["nodes"]:
        state["nodes"][n["id"]]=("PASS_SCOPED" if n["id"] in completed else
            "READY" if set(n["depends_on"])<=completed else "BLOCKED_DEPENDENCY")
        if n["id"]=="G12":
            for a in n["acceptance"]:state["acceptance"][a["id"]]="PASS_SCOPED"
    ready=[k for k,v in state["nodes"].items() if v=="READY"]
    require(ready==["G13","G14","G15","G20","G25","G26"],"G12 fixed ready set changed")
    state.update(acceptance_counts={"PASS_SCOPED":52,"NOT_RUN":76},
        next_node=ready[0],evidence="artifacts/full_gr/G12_node_record.json",
        scientific_acceptance_pass_count=32,
        polar_low_frequency_conditioning="VALIDATED_SCOPED_SMOOTH_CHART",
        conditioning_execution="EXECUTED_SCOPED",conditioning_acceptance_pass_count=4,
        high_frequency_axial_conditioning="RESOLVED_EMPIRICALLY_SCOPED_CANDIDATE",
        high_radial_overtone_conditioning="RESOLVED_EMPIRICALLY_N8",
        high_polar_damping="DAMPING_UNRESOLVED",
        low_g_damping="DAMPING_RESOLVED_EMPIRICAL_SCOPED_INDICATORS",
        arbitrary_precision_full_stellar_bvp="NOT_RUN",
        mode_family_identity="NOT_RUN",conditioning_global_domain="NOT_CERTIFIED")
    return state

def g13_completed_overlay(dag):
    """G13 scoped finite-profile branch tracking and classification receipts."""
    state=g12_completed_overlay(dag)
    completed={f"G{i:02d}" for i in range(14)}
    for n in dag["nodes"]:
        state["nodes"][n["id"]]=("PASS_SCOPED" if n["id"] in completed else
            "READY" if set(n["depends_on"])<=completed else "BLOCKED_DEPENDENCY")
        if n["id"]=="G13":
            for a in n["acceptance"]:state["acceptance"][a["id"]]="PASS_SCOPED"
    ready=[k for k,v in state["nodes"].items() if v=="READY"]
    require(ready==["G14","G15","G17","G20","G25","G26"],"G13 fixed ready set changed")
    state.update(acceptance_counts={"PASS_SCOPED":56,"NOT_RUN":72},
        next_node=ready[0],evidence="artifacts/full_gr/G13_node_record.json",
        scientific_acceptance_pass_count=36,
        mode_family_identity="VALIDATED_SCOPED_BRANCHES_POLAR_LABELS_AMBIGUOUS",
        mode_identity_execution="EXECUTED_SCOPED",mode_identity_acceptance_pass_count=4,
        local_profile_tracked_branches=5,local_stellar_root_candidates=16,
        polar_family_overtone_labels="AMBIGUOUS_IDENTITY",
        axial_family="SCOPED_W_SECTOR_SUBFAMILY_UNRESOLVED",
        material_interface_eigenmode_identity="NOT_RUN",
        full_qnm_adjoint_norm="NOT_RUN",
        mode_identity_global_domain="NOT_CERTIFIED",
        new_root_counts_G13=0,new_path_damping="NOT_REASSESSED")
    return state

def g14_completed_overlay(dag):
    """Scoped sector oracle execution, not full source-table certification."""
    state=g13_completed_overlay(dag)
    completed={f"G{i:02d}" for i in range(15)}
    for n in dag["nodes"]:
        state["nodes"][n["id"]]=("PASS_SCOPED" if n["id"] in completed else
            "READY" if set(n["depends_on"])<=completed else "BLOCKED_DEPENDENCY")
        if n["id"]=="G14":
            for a in n["acceptance"]:state["acceptance"][a["id"]]="PASS_SCOPED"
    ready=[k for k,v in state["nodes"].items() if v=="READY"]
    require(ready==["G15","G17","G20","G25","G26"],"G14 fixed ready set changed")
    state.update(acceptance_counts={"PASS_SCOPED":60,"NOT_RUN":68},
        next_node=ready[0],evidence="artifacts/full_gr/G14_node_record.json",
        scientific_acceptance_pass_count=40,
        benchmark_execution="EXECUTED_SCOPED",benchmark_acceptance_pass_count=4,
        published_KR_A18_rows="PASS_SCOPED_3_OF_3",
        published_KR_A19_A20_rows="BLOCKED_VALIDATION_TABLE_MISMATCH",
        published_AKS_model4="BLOCKED_INPUT_ACAUSAL",
        published_AK98_KHA15_TL20="BLOCKED_INPUT",
        mandatory_full_family_coverage="BLOCKED_VALIDATION",
        material_interface_eigenmode_identity="NOT_RUN",
        new_root_counts_G14=0,release="NOT_CERTIFIED")
    return state

def g15_completed_overlay(dag):
    """G15 finite causal waveform and independent response checks."""
    state=g14_completed_overlay(dag)
    completed={f"G{i:02d}" for i in range(16)}
    for n in dag["nodes"]:
        state["nodes"][n["id"]]=("PASS_SCOPED" if n["id"] in completed else
            "READY" if set(n["depends_on"])<=completed else "BLOCKED_DEPENDENCY")
        if n["id"]=="G15":
            for a in n["acceptance"]:state["acceptance"][a["id"]]="PASS_SCOPED"
    ready=[k for k,v in state["nodes"].items() if v=="READY"]
    require(ready==["G16","G17","G20","G25","G26"],"G15 fixed ready set changed")
    state.update(acceptance_counts={"PASS_SCOPED":64,"NOT_RUN":64},
        next_node=ready[0],evidence="artifacts/full_gr/G15_node_record.json",
        scientific_acceptance_pass_count=44,
        time_domain_execution="EXECUTED_SCOPED",time_domain_acceptance_pass_count=4,
        axial_time_domain_complex="LOCAL_COMPLEX_RINGDOWN_COMPARISON",
        polar_time_domain_real="PASS_SCOPED_TWO_LOCAL_CANDIDATES",
        polar_time_domain_damping="DAMPING_UNRESOLVED",
        polar_free_evolution="UNRESOLVED_CONSTRAINT_GROWTH",
        axial_G14_high_time_domain="RESPONSE_UNRESOLVED",
        axial_timelike_tail="FINITE_WINDOW_POWER_LAW_NEAR_T_MINUS_7",
        full_momentum_constraint_audit="NOT_RUN",
        material_interface_IVP="NOT_RUN",stratified_IVP="NOT_RUN",
        new_root_counts_G15=0,release="NOT_CERTIFIED")
    return state

def g16_completed_overlay(dag):
    """G16 scoped numerical budgets, no blanket mode accuracy claim."""
    state=g15_completed_overlay(dag)
    completed={f"G{i:02d}" for i in range(17)}
    for n in dag["nodes"]:
        state["nodes"][n["id"]]=("PASS_SCOPED" if n["id"] in completed else
            "READY" if set(n["depends_on"])<=completed else "BLOCKED_DEPENDENCY")
        if n["id"]=="G16":
            for a in n["acceptance"]:state["acceptance"][a["id"]]="PASS_SCOPED"
    ready=[k for k,v in state["nodes"].items() if v=="READY"]
    require(ready==["G17","G20","G25","G26"],"G16 fixed ready set changed")
    state.update(acceptance_counts={"PASS_SCOPED":68,"NOT_RUN":60},
        next_node=ready[0],evidence="artifacts/full_gr/G16_node_record.json",
        scientific_acceptance_pass_count=48,
        accuracy_budget_execution="EXECUTED_SCOPED",accuracy_budget_acceptance_pass_count=4,
        KR3_fluid_A_accuracy="EMPIRICAL_SCOPED_RE_IM",
        KR3_axial_local_accuracy="EMPIRICAL_SCOPED_RE_IM",
        low_g_integrated_accuracy="UNKNOWN_COMPONENTS",
        low_g_integrated_damping="DAMPING_UNRESOLVED",
        low_g_damping="DAMPING_UNRESOLVED_INTEGRATED_G16_HISTORICAL_G12_RETAINED",
        high_polar_damping="DAMPING_UNRESOLVED",
        high_axial_integrated_accuracy="UNKNOWN_COMPONENTS",
        near_neutral_radial="NEUTRAL_UNRESOLVED",
        high_radial_FE_n8_accuracy="TARGET_MISSED",
        interface_polar_frequency="NOT_RUN",
        full_stellar_arbitrary_precision="NOT_RUN",
        new_root_counts_G16=0,release="NOT_CERTIFIED")
    return state

def g17_completed_overlay(dag):
    """Scoped public API, actual installed execution and transactional restart."""
    state=g16_completed_overlay(dag)
    completed={f"G{i:02d}" for i in range(18)}
    for n in dag["nodes"]:
        state["nodes"][n["id"]]=("PASS_SCOPED" if n["id"] in completed else
            "READY" if set(n["depends_on"])<=completed else "BLOCKED_DEPENDENCY")
        if n["id"]=="G17":
            for a in n["acceptance"]:state["acceptance"][a["id"]]="PASS_SCOPED"
    ready=[k for k,v in state["nodes"].items() if v=="READY"]
    require(ready==["G18","G20","G25","G26"],"G17 fixed ready set changed")
    state.update(acceptance_counts={"PASS_SCOPED":72,"NOT_RUN":56},
        next_node=ready[0],evidence="artifacts/full_gr/G17_node_record.json",
        scientific_acceptance_pass_count=48,
        public_api_execution="EXECUTED_SCOPED",public_api_acceptance_pass_count=4,
        public_api_installed="PASS_SCOPED_LOCAL_WHEEL",
        public_api_restart="VERIFIED_CASE_LEVEL",
        public_api_generic_material="UNSUPPORTED_MODEL",
        public_api_continuum="NOT_EVALUATED",
        public_api_branch_tracking="SCOPED_SUPPLIED_PROFILES",
        public_api_accuracy_inheritance="NOT_AUTOMATIC",
        public_api_redistribution="BLOCKED_LICENSE_CLEARANCE",
        release="NOT_CERTIFIED")
    return state

def g18_completed_overlay(dag):
    """Fixed finite installed campaign; empirical reference matching, not release."""
    state=g17_completed_overlay(dag)
    completed={f"G{i:02d}" for i in range(19)}
    for n in dag["nodes"]:
        state["nodes"][n["id"]]=("PASS_SCOPED" if n["id"] in completed else
            "READY" if set(n["depends_on"])<=completed else "BLOCKED_DEPENDENCY")
        if n["id"]=="G18":
            for a in n["acceptance"]:state["acceptance"][a["id"]]="PASS_SCOPED"
    ready=[k for k,v in state["nodes"].items() if v=="READY"]
    require(ready==["G19","G20","G25","G26"],"G18 fixed ready set changed")
    state.update(acceptance_counts={"PASS_SCOPED":76,"NOT_RUN":52},
        next_node=ready[0],evidence="artifacts/full_gr/G18_node_record.json",
        scientific_acceptance_pass_count=48,
        finite_campaign_execution="EXECUTED_SCOPED_RECONCILED",
        finite_campaign_acceptance_pass_count=4,
        finite_campaign_jobs=24,finite_campaign_reference_matched_jobs=9,
        finite_campaign_reference_matched_distinct_cases=3,
        finite_campaign_repeat_semantics="PASS_SCOPED_6_OF_6",
        finite_campaign_speedup="RAW_RATIO_ONLY_SCORER_REPAIR",
        finite_campaign_native_css="NUMERICALLY_UNRESOLVED_NONMONOTONE_RADIUS",
        finite_campaign_dipole="RESOURCE_LIMIT_AND_PUBLIC_UNSUPPORTED",
        finite_campaign_polar="RESOURCE_LIMIT_LOCAL_REFINEMENT",
        finite_campaign_full_family_coverage="NOT_CERTIFIED",
        release="NOT_CERTIFIED")
    return state

def g19_partial_overlay(dag):
    """Release assessment complete, mandatory spherical qualification incomplete."""
    state=g18_completed_overlay(dag)
    state["nodes"]["G19"]="PARTIAL_SCOPED"
    for n in dag["nodes"]:
        if n["id"]=="G19":
            for a in n["acceptance"]:
                state["acceptance"][a["id"]]="PARTIAL_SCOPED" if a["id"]=="AC-G19-02" else "PASS_SCOPED"
    ready=[k for k,v in state["nodes"].items() if v=="READY"]
    require(ready==["G20","G25","G26"],"G19 independent ready set changed")
    state.update(acceptance_counts={"PASS_SCOPED":79,"PARTIAL_SCOPED":1,"NOT_RUN":48},
        next_node="G20",evidence="artifacts/full_gr/G19_node_record.json",
        spherical_release="PARTIAL_SCOPED",
        spherical_release_candidate="REPRODUCTION_VERIFIED_LOCAL_ONLY",
        spherical_release_mandatory_admitted=7,
        spherical_release_mandatory_withheld=9,
        spherical_release_optional_withheld=2,
        spherical_release_runtime_source="812a0134f51c32a34eba00588da00fb429cf47f4",
        spherical_release_css="REPRODUCED_AT_MAX_STEP_H_0.003_ENDPOINT_FAILURE_0.01_RETAINED",
        spherical_release_dipole="LOWER_LEVEL_REFERENCE_MATCH_PUBLIC_UNSUPPORTED",
        spherical_release_interface="LOWER_LEVEL_RADIAL_AND_FIXED_FREQUENCY_INTERIOR_ONLY",
        spherical_release_redistribution="BLOCKED_LICENSE_CLEARANCE",
        release="NOT_CERTIFIED")
    return state

def g20_completed_overlay(dag):
    """Slow rotation background scoped pass; preserve G19 partial qualification."""
    state=g19_partial_overlay(dag)
    completed={f"G{i:02d}" for i in range(19)}|{"G20"}
    for n in dag["nodes"]:
        if n["id"]!="G19":
            state["nodes"][n["id"]]=("PASS_SCOPED" if n["id"] in completed else
                "READY" if set(n["depends_on"])<=completed else "BLOCKED_DEPENDENCY")
        if n["id"]=="G20":
            for a in n["acceptance"]:state["acceptance"][a["id"]]="PASS_SCOPED"
    ready=[k for k,v in state["nodes"].items() if v=="READY"]
    require(ready==["G21","G22","G25","G26"],"G20 fixed ready set changed")
    state.update(acceptance_counts={"PASS_SCOPED":83,"PARTIAL_SCOPED":1,"NOT_RUN":44},
        next_node=ready[0],evidence="artifacts/full_gr/G20_node_record.json",
        scientific_acceptance_pass_count=52,
        slow_rotation_background="EXECUTED_SCOPED_O2_SMOOTH_FIXED_CENTRAL_DENSITY",
        slow_rotation_acceptance_pass_count=4,
        slow_rotation_spin_screen="HEURISTIC_ETA_LE_0.04_NOT_2D_CERTIFIED",
        slow_rotation_2D_reference="NOT_RUN_G22",
        slow_rotation_interface="UNSUPPORTED_SURFACE_OR_INTERFACE",
        slow_rotation_coupled_spectrum="NOT_RUN_G21",
        release="NOT_CERTIFIED")
    return state

def g21_partial_overlay(dag):
    """Actual leading-order inertial hybrid research; G19/G21 remain partial."""
    state=g20_completed_overlay(dag)
    completed={f"G{i:02d}" for i in range(19)}|{"G20"}
    for n in dag["nodes"]:
        if n["id"] not in ("G19","G21"):
            state["nodes"][n["id"]]=("PASS_SCOPED" if n["id"] in completed else
                "READY" if set(n["depends_on"])<=completed else "BLOCKED_DEPENDENCY")
        if n["id"]=="G21":
            state["nodes"]["G21"]="PARTIAL_SCOPED"
            for a in n["acceptance"]:
                state["acceptance"][a["id"]]="PASS_SCOPED" if a["id"] in ("AC-G21-01","AC-G21-04") else "PARTIAL_SCOPED"
    ready=[k for k,v in state["nodes"].items() if v=="READY"]
    require(ready==["G22","G25","G26"],"G21 independent ready set changed")
    state.update(acceptance_counts={"PASS_SCOPED":85,"PARTIAL_SCOPED":3,"NOT_RUN":40},
        next_node=ready[0],evidence="artifacts/full_gr/G21_node_record.json",
        scientific_acceptance_pass_count=54,
        slow_rotation_coupled_spectrum="EXECUTED_PARTIAL_LEADING_NEAR_ZONE",
        rotating_mode_execution="EXECUTED_PARTIAL_LEADING_NEAR_ZONE",
        rotating_mode_acceptance_pass_count=2,
        rotating_mode_acceptance_partial_count=2,
        rotating_mode_reference_eigenfunctions="BLOCKED_REFERENCE",
        rotating_mode_secondary_frequency="TARGET_MISSED",
        rotating_mode_spin_O3="NOT_RUN",
        rotating_mode_nonbarotropic_regularization="NOT_RUN",
        rotating_mode_radiative_Im="UNRESOLVED_NOT_COMPUTED",
        rotating_mode_global_count="NOT_CERTIFIED",
        release="NOT_CERTIFIED")
    return state

def g22_partial_overlay(dag):
    """Actual external KEH 2D equilibrium and parity derivative diagnostics."""
    state=g21_partial_overlay(dag)
    state["nodes"]["G22"]="PARTIAL_SCOPED"
    for a in next(n for n in dag["nodes"] if n["id"]=="G22")["acceptance"]:
        state["acceptance"][a["id"]]="PASS_SCOPED" if a["id"] in ("AC-G22-03","AC-G22-04") else "PARTIAL_SCOPED"
    ready=[k for k,v in state["nodes"].items() if v=="READY"]
    require(ready==["G25","G26"],"G22 independent ready set changed")
    state.update(acceptance_counts={"PASS_SCOPED":87,"PARTIAL_SCOPED":5,"NOT_RUN":36},
        next_node=ready[0],evidence="artifacts/full_gr/G22_node_record.json",
        scientific_acceptance_pass_count=56,
        axisymmetric_equilibrium_execution="EXECUTED_PARTIAL_EXTERNAL_KEH",
        axisymmetric_equilibrium_packets=16,
        axisymmetric_equilibrium_acceptance_pass_count=2,
        axisymmetric_equilibrium_acceptance_partial_count=2,
        axisymmetric_equilibrium_TOV_overlap="PASS_SCOPED",
        axisymmetric_equilibrium_Hartle_truncation="UNRESOLVED",
        axisymmetric_equilibrium_independent_algorithm="NOT_RUN",
        axisymmetric_equilibrium_derivatives="PARITY_EVEN_SCOPED_SAMPLES_ONLY",
        axisymmetric_equilibrium_raw_derivatives="TARGET_MISSED",
        axisymmetric_equilibrium_legacy_GRV2="COEFFICIENT_DISCREPANCY_RETAINED",
        axisymmetric_equilibrium_jlaw="PASS_SCOPED_KEH_AHAT1",
        release="NOT_CERTIFIED")
    return state

def g25_partial_overlay(dag):
    """Actual elastic shell candidates, partial independent references."""
    state=g22_partial_overlay(dag)
    state["nodes"]["G25"]="PARTIAL_SCOPED"
    for a in next(n for n in dag["nodes"] if n["id"]=="G25")["acceptance"]:
        state["acceptance"][a["id"]]="PASS_SCOPED" if a["id"] in ("AC-G25-02","AC-G25-04") else "PARTIAL_SCOPED"
    ready=[k for k,v in state["nodes"].items() if v=="READY"]
    require(ready==["G26"],"G25 independent ready set changed")
    state.update(acceptance_counts={"PASS_SCOPED":89,"PARTIAL_SCOPED":7,"NOT_RUN":32},
        next_node=ready[0],evidence="artifacts/full_gr/G25_node_record.json",
        scientific_acceptance_pass_count=58,
        elastic_execution="EXECUTED_PARTIAL_AXIAL_FULL_GR_POLAR_COWLING",
        elastic_axial_local_candidates=16,
        elastic_acceptance_pass_count=2,elastic_acceptance_partial_count=2,
        elastic_zero_shear_axial="PASS_SCOPED_LOCAL_RECOVERY",
        elastic_reference_DH="BLOCKED_REFERENCE",
        elastic_reference_A1a="APPROXIMATE_SOURCE_PROBE",
        elastic_reference_A2a="TOV_ONLY_RESOURCE_LIMIT",
        elastic_polar_full_GR="NOT_RUN",
        elastic_torsion_damping="DAMPING_UNRESOLVED",
        elastic_w_damping="RESOLVED_EMPIRICAL_SCOPED_LOCAL_CANDIDATE",
        elastic_global_complex_count="NOT_CERTIFIED",
        elastic_resource_campaign="PARTIAL_RESOURCE_LIMIT",
        release="NOT_CERTIFIED")
    return state

def blocker_repair_overlay(dag):
    """Evidence-backed 20261202 repairs; no historical receipt rewritten."""
    state=g25_partial_overlay(dag)
    state["nodes"]["G22"]="PASS_SCOPED"
    for ac in ("AC-G22-01","AC-G22-02"):
        state["acceptance"][ac]="PASS_SCOPED"
    state.update(acceptance_counts={"PASS_SCOPED":91,"PARTIAL_SCOPED":5,"NOT_RUN":32},
        scientific_acceptance_pass_count=60,
        evidence="artifacts/full_gr/repair_20261202/repair_record.json",
        repair_epoch="20261202_partial_nodes",
        spherical_release_css="ENDPOINT_ROUNDING_REPAIRED_NATIVE_AND_PYTHON_NEW_WHEEL",
        finite_campaign_native_css="ENDPOINT_REPRODUCER_REPAIRED_CAMPAIGN_NOT_RERUN",
        high_radial_FE_n8_accuracy="P2_SCOPED_FREQUENCY_TARGET_MET_NOT_FULL_ENVELOPE",
        rotating_mode_reference_eigenfunctions="U2_FIG3_VECTOR_SCOPED_MATCH_OTHER_COMPONENTS_UNRESOLVED",
        rotating_mode_secondary_frequency="TARGET_MISSED_AFTER_HIGH_CUTOFF_AND_RADIAL_REFINEMENT",
        axisymmetric_equilibrium_execution="PASS_SCOPED_EXTERNAL_KEH_AND_INDEPENDENT_LORENE",
        axisymmetric_equilibrium_acceptance_pass_count=4,
        axisymmetric_equilibrium_acceptance_partial_count=0,
        axisymmetric_equilibrium_Hartle_truncation="PASS_SCOPED_EMPIRICAL_ORDER_AWARE_SMALL_SPIN",
        axisymmetric_equilibrium_independent_algorithm="VALIDATED_SCOPED_LORENE_SAME_OMEGA",
        slow_rotation_2D_reference="PASS_SCOPED_LORENE_FINITE_SEQUENCE",
        elastic_reference_A2a="APPROXIMATE_TABLE_ROOT_TWO_EXTERIORS",
        elastic_polar_full_GR="RESEARCH_LOCAL_SYNTHETIC_SHELL_CANDIDATES_NOT_COUNTED",
        release="NOT_CERTIFIED")
    require([k for k,v in state["nodes"].items() if v=="READY"]==["G26"],"unexpected readiness")
    return state

def partial_followup_overlay(dag):
    state = blocker_repair_overlay(dag)
    state.update(
        repair_epoch="20261202_partial_followup",
        evidence="artifacts/full_gr/followup_20261202/record.json",
        spherical_release_mandatory_admitted=10, spherical_release_mandatory_withheld=6,
        spherical_release_optional_withheld=0,
        spherical_release_historical_mandatory_admitted=7,
        spherical_release_runtime_source_sha256="e92c4171d20c76db8fe8c702916b953d6082ab1f67eab7cedb229b370590cd2d",
        spherical_release_dipole="INSTALLED_COM_BRACKET_EMPIRICAL_FREQUENCY_SCOPED",
        high_radial_FE_n8_accuracy="INSTALLED_KR3_H8_P2_PHASE_EMPIRICAL_ENVELOPE",
        spherical_release_interface="TWO_JUMP_CSS_LOCAL_POLAR_WINDOWS_RESEARCH_ONLY",
        interface_polar_qnm_spectrum="COUNT_MATCHED_NUMERICALLY_SCOPED_TWO_JUMP_CSS_LAW_DISKS",
        interface_polar_frequency="LOCAL_TWO_JUMP_CSS_OUTGOING_POLES_NO_INTEGRATED_ENVELOPE",
        low_g_integrated_accuracy="REAL_RESOLVED_EMPIRICALLY_IMAG_TARGET_MISSED",
        low_g_integrated_damping="UNRESOLVED_DESPITE_COMPLETE_FINITE_CONTROL_BUDGET",
        rotating_mode_reference_eigenfunctions="FIG3_SECTORAL_U2_AND_FIG7_SECONDARY_SEVEN_FLUID_COMPONENTS",
        rotating_mode_secondary_frequency="CANONICAL_TARGET_MISSED_PRESSURE_DERIVATIVE_SENSITIVITY",
        elastic_execution="FULL_GR_AXIAL_AND_LOCAL_SYNTHETIC_FULL_GR_POLAR",
        elastic_polar_full_GR="LOCAL_COUNT_AND_WEAK_SHEAR_PROFILE_RECOVERY_TANGENTIAL_LIMIT_OPEN",
        elastic_reference_DH="PRINTED_CRUST_RECONSTRUCTION_CORE_SPLICE_INVERTED",
    )
    return state


def verify_followup_evidence(root, state):
    record = read(root / state["evidence"])
    for name, expected in record["sha256"].items():
        require(sha(root / name) == expected, "changed follow-up evidence: " + name)
    base = root / "artifacts/full_gr/followup_20261202"
    release = read(base / "g19_admission/supplement.json")
    require(release["mandatory"] == {"ADMITTED_SCOPED": 10, "WITHHELD": 6}
            and release["optional"] == {"ADMITTED_SCOPED": 2, "WITHHELD": 0}
            and release["runtime_code_sha256"] == record["runtime_code_sha256"],
            "installed G19 supplement mismatch")
    windows = read(base / "g19_interface/conversion_windows.json")["rows"]
    expected = {("slow","slow"): 2, ("slow","rapid"): 1,
                ("rapid","slow"): 1, ("rapid","rapid"): 0}
    require({tuple(row["laws"]): row["count"]["zero_count"] for row in windows} == expected
            and all(row["count"]["status"] == "COUNT_STABLE_NUMERICALLY"
                    and len(row["roots"]) == row["count"]["zero_count"] for row in windows),
            "two-jump finite-window evidence mismatch")


def g26_overlay(dag):
    state = partial_followup_overlay(dag)
    g26 = next(node for node in dag["nodes"] if node["id"] == "G26")
    require(all(state["nodes"][parent] == "PASS_SCOPED" for parent in g26["depends_on"]),
            "G26 dependencies")
    state["nodes"]["G26"] = "PARTIAL_SCOPED"
    for row in g26["acceptance"]:
        state["acceptance"][row["id"]] = ("PARTIAL_SCOPED" if row["id"] == "AC-G26-02"
                                          else "PASS_SCOPED")
    counts = {status: list(state["acceptance"].values()).count(status)
              for status in ("PASS_SCOPED", "PARTIAL_SCOPED", "NOT_RUN")}
    for node in dag["nodes"]:
        if state["nodes"][node["id"]] == "BLOCKED_DEPENDENCY":
            require(any(state["nodes"][k] != "PASS_SCOPED" for k in node["depends_on"]),
                    "unreported ready node " + node["id"])
    require("READY" not in state["nodes"].values(), "ready set after G26")
    state.update(acceptance_counts=counts, scientific_acceptance_pass_count=63,
                 next_node=None, evidence="artifacts/full_gr/G26_node_record.json",
                 superfluid_execution="PARTIAL_SCOPED_MODEL_A_REFERENCE_TARGET_MISSED",
                 superfluid_acceptance_pass_count=3, superfluid_acceptance_partial_count=1,
                 superfluid_table_I="NINE_COMPUTED_ONE_WITHIN_NOMINAL_NUMERICAL_BAND",
                 superfluid_character="SYNTHETIC_GLOBAL_RADIAL_AND_POLAR_SCOPED",
                 superfluid_release="RESEARCH_ONLY")
    return state


def verify_g26_evidence(root, state):
    record = read(root / state["evidence"])
    require(record["node"] == "G26" and record["status"] == state["nodes"]["G26"]
            and record["acceptance"] == {ac: result for ac, result in state["acceptance"].items()
                                         if ac.startswith("AC-G26-")}
            and record["ready_successors"] == [], "G26 record and overlay differ")
    for name, expected in record["sha256"].items():
        require(sha(root / name) == expected, "changed superfluid evidence " + name)
    base = root / "artifacts/full_gr/G26"
    table = read(base / "radial/table_score.json")
    require({(r["T"], r["mode"]) for r in table} ==
            {(t, m) for t in (0, 31600000, 60000000) for m in ("sf0", "sf1", "sf2")}
            and len(table) == 9 and sum(r["within_mesh_digit_round"] for r in table) == 1,
            "incomplete or inconsistent model A comparison")
    published = read(base / "reference/model_A_receipt.json")["table_I_fR_over_c_times_2pi"]
    for row in table:
        t = (0, 31600000, 60000000).index(row["T"])
        m = ("sf0", "sf1", "sf2").index(row["mode"])
        error = abs(row["nominal"] - row["TableI"])
        band = row["mesh128_256"] + row["digitization_k"] + row["half_printed_digit"]
        require([row["TableI"], row["ref42"]] == published[t][m]
                and row["within_mesh_digit_round"] == (error <= band), "model A score mismatch")
    midpoint = read(base / "coupled/midpoint.json")
    require(len(midpoint["pairs"]) == 2
            and all(edge["ordered_minus_swapped"] > 0 for edge in midpoint["pairs"]),
            "refined polar branch assignment")
    modes = read(base / "coupled/result.json")["cases"]
    pair = [r for r in modes if r["label"] == "coupled"]
    require(len(pair) == 2 and all(r["root_success"] and r["k"][1] < 0 for r in pair)
            and pair[0]["relative_energy"] < .02 and pair[1]["relative_energy"] > .97,
            "coupled polar roots or kinetic character missing")
    thermal = read(base / "interface/thermal_bvp.json")["rows"]
    require({r["geometry"] for r in thermal if r["temperature_fraction"] == 1
             and not r["intervals"]} == {"core", "shell"}, "thermal domain extinction")
    strip = read(base / "tracking/result.json")
    require(strip["verified"] and min(strip["interval_gap_lower_hz"]) > 0
            and all(0 < r["speed2_max"] <= 1 for r in strip["rows"]),
            "radial branch and causality check")


def post_g26_overlay(dag):
    state = g26_overlay(dag)
    state.update(repair_round="AFTER_G26", evidence="artifacts/full_gr/repair_after_g26/record.json",
                 spherical_release_mandatory_admitted=14, spherical_release_mandatory_withheld=2,
                 spherical_release_runtime_source_sha256="dcd5d1d5c5f7cad2111a2e5a87fb52e3b1758298668429350ed5a575303f7de2",
                 spherical_release_interface="INSTALLED_TWO_SIGNED_BRACKETS_AND_TWO_COUNTED_POLAR_DISKS",
                 spherical_release_damping="INSTALLED_KR3_POLAR_EMPIRICAL_RATE",
                 interface_polar_frequency="TWO_2KHZ_DISKS_EMPIRICAL_REAL_IMAG_ENVELOPES_OTHER_DISKS_OPEN",
                 low_g_damping="INDEPENDENT_FLUX_WIDTH_ONE_COUNTED_FROZEN_ANCHOR",
                 low_g_integrated_damping="COUNTED_FROZEN_ANCHOR_CHECKED_AGAINST_INDEPENDENT_FLUX_WIDTH",
                 low_g_integrated_accuracy="SINGLE_COUNTED_POLE_EMPIRICAL_FLUX_REFERENCE_TARGET_MET",
                 high_p_integrated_damping="COUNTED_POLE_SURFACE_CUTOFF_TARGET_MISSED",
                 global_stationary_current="GLOBAL_POLAR_CURRENT_GRAPH_STATIC_COMPLETENESS_OPEN",
                 rotating_mode_secondary_frequency="INDEPENDENT_PENCIL_REPRODUCES_REFERENCE_MISS",
                 rotating_mode_spin_correction="NEWTONIAN_CUBIC_VERIFIED_FINITE_COMPACTNESS_OPEN",
                 elastic_reference_DH="SIX_SURFACE_CONDITIONED_CRUSTS_18_COWLING_MATCHES_CORE_OPEN",
                 elastic_polar_full_GR="SIX_ROW_LOCAL_FLUID_LIMIT_RESONANT_PAIR_RESPONSE",
                 superfluid_table_I="NINE_COMPUTED_ZERO_WITHIN_REFINED_NOMINAL_BAND")
    return state


def verify_post_g26(root, state):
    record=read(root/state["evidence"])
    for path, expected in record["sha256"].items():
        require(sha(root/path)==expected,"changed post-G26 evidence "+path)
    base=root/"artifacts/full_gr/repair_after_g26"
    release=read(base/"release_rows.json")
    require(release["runtime"]==state["spherical_release_runtime_source_sha256"],"installed runtime mismatch")
    rows=release["rows"]
    require(len(rows)==len({r["id"] for r in rows})==18 and
            {r["id"] for r in rows if r["mandatory"] and r["status"]=="WITHHELD"}=={"global_stationary","high_p"}
            and sum(r["mandatory"] and r["status"]=="ADMITTED_SCOPED" for r in rows)==14,
            "release admission mismatch")
    for row in rows:
        for path, expected in row["files"].items():
            require(sha(base/path)==expected,"changed G19 admission support "+path)
    refined=[r for r in read(base/"g26/scores.json")["scores"] if r["radius_km"]==12.17
             and r["model"]=="HHJ" and r["cells"]==2048]
    require(len(refined)==3 and not any(a for r in refined for m in r["inside_refined_mesh_eps_round"]
                                        for a in m),"G26 refined comparison")


G23_DEVELOPMENT = "artifacts/full_gr/G23_development/record.json"


def verify_g23_development(root, state):
    record = read(root / state["g23_development_evidence"])
    require(record["node"] == "G23" and record["blocking_predecessors"] == ["G21"],
            "incorrect G23 dependency record")
    require(record["accepted_rapid_full_gr_poles"] == []
            and state["nodes"]["G23"] == "BLOCKED_DEPENDENCY", "uncertified rotating spectrum")
    require(set(record["assessment"]) == {f"AC-G23-{i:02}" for i in range(1, 5)},
            "G23 criterion coverage changed")
    for path, expected in record["sha256"].items():
        require(sha(root / path) == expected, "changed G23 development evidence " + path)
    base = (root / G23_DEVELOPMENT).parent
    runs = read(base / "spherical/results.json")["runs"]
    fine = max(runs, key=lambda row: row["dofs"])
    require(len(fine["roots"]) == 2 and all(
        r["values_in_disk_radius_0p025"] == 1 and r["off_grid_Lorenz_divergence_relative"] < 1e-6
        for r in fine["roots"]), "spherical axial comparison")
    fluid = read(base / "fluid/results.json")["rows"]
    fine = {r["model"]: r for r in fluid if r["degree"] == 12}
    require(set(fine) == {f"id_BU{i}_401" for i in (0, 4, 8)} and all(
        len(r["f_hz"]) == 2 and all(f > 0 for f in r["f_hz"]) for r in fine.values()),
        "rotating Cowling specimens missing")


G21_CUBIC = "artifacts/full_gr/G21_cubic/record.json"
G21_FREQUENCY_DETAIL = "PREPRINT_PROFILE_CONTINUITY_DISCREPANCY_SECONDARY_TARGET_OPEN"
G21_SPIN_DETAIL = "FINITE_C_COWLING_AND_GR_BLOCKS_MEASURED_FULL_GR_CUBIC_OPEN"


def verify_g21_cubic(root, state):
    record = read(root / G21_CUBIC)
    base = (root / G21_CUBIC).parent
    require(record["assessment"] == {k: state["acceptance"][k]
                                       for k in ("AC-G21-02", "AC-G21-03")}
            and state["nodes"]["G21"] == "PARTIAL_SCOPED"
            and state["nodes"]["G23"] == "BLOCKED_DEPENDENCY"
            and record["full_gr_total_b"] is None, "incorrect G21 claim")
    for path, expected in record["sha256"].items():
        require(sha(root / path) == expected, "changed G21 research evidence " + path)
    profiles = [p for p in read(base / "profile/envelope.json")["figures"]
                if p["panel"] in ("f10b", "f15b")]
    require(len(profiles) == 4 and all(p["physical_abscissa_allow"] > 1
            and p["lapse_abscissa_allow"] < 1 for p in profiles),
            "reference profile rounding comparison")
    targets = read(base / "equilibria/targets.json")
    require(len(targets) == 6 and all(abs(r["eta"] / r["target"] - 1) < 1e-8
            for r in targets), "fixed-spin equilibrium sequence")
    matched = read(base / "finite_spin/matched_branches.json")
    require([m["C"] for m in matched] == [.15, .165], "compactness coverage")
    for m in matched:
        for family in ("sectoral", "secondary"):
            rows = [r for r in m["rows"] if r["degree"] == 6 and
                    r["axial_sign"] == 1 and r["family"] == family]
            require(sorted(r["target"] for r in rows) == [.0005, .002, .008]
                    and all(r["top"][0]["overlap_sq"] > .99 for r in rows),
                    "fixed-metric mode tracking")
    metric = read(base / "metric_inertia/results.json")["models"]
    flux = read(base / "metric_inertia/flux_bvp.json")
    require(len(metric) == len(flux) == 2, "metric compactness coverage")
    for m, f in zip(metric, flux):
        fine = m["runs"][-1]
        b = fine["rows"][-1]["b_eta"]
        other = [r["b_metric"] for r in f["rows"][-1]["branches"]]
        require(abs(m["compactness"] - f["compactness"]) < 1e-10
                and len(b) == len(other) == 2 and all(abs(x-y) < 5e-6
                for x, y in zip(b, other)), "independent spherical metric response")



G23_NEXT = "artifacts/full_gr/G23_next/record.json"


def verify_g23_next(root, state):
    record = read(root / G23_NEXT)
    require(record["node"] == "G23" and record["blocking_predecessors"] == ["G21"]
            and state["nodes"]["G23"] == "BLOCKED_DEPENDENCY"
            and state["next_node"] is None and record["accepted_rapid_full_gr_poles"] == [],
            "G23 dependency and claim boundary")
    require(set(record["assessment"]) == {f"AC-G23-{i:02}" for i in range(1, 5)},
            "G23 criterion coverage")
    for path, expected in record["sha256"].items():
        require(sha(root / path) == expected, "changed G23 follow-up receipt " + path)
    base = (root / G23_NEXT).parent
    inner = read(base / "interior/results.json")["rows"]
    require(len(inner) == 20 and all(
        r["quadratic_reconstruction_rel"] < 1e-12
        and sum(x > 1e-10 for x in r["quadratic_singular_values"]) == 9
        and min(r["reduced_mass_singular_values"]) > 1e-4
        and r["gravity_secant_abs_scaled"] < 1e-7
        and r["material_secant_abs_scaled"] < 3e-6
        and r["gauge_ward_discrete_scaled"] < 1e-3 for r in inner),
        "local interior QEP or independent validation")
    ext = read(base / "tensor/frequency_blocks.json")["rows"]
    require(len(ext) == 24 and all(r["relative_wave_reconstruction_error"] < 1e-12
            and r["relative_gauge_reconstruction_error"] < 1e-12 for r in ext),
            "local tensor exterior assembly")
    polar = read(base / "polar/results.json")["modes"]
    require({m["mode"] for m in polar} == {"f", "p1"}, "polar mode coverage")
    for mode in polar:
        fine = [r for run in mode["runs"] if run["N"] == 401 for r in run["rows"]
                if r["gauge_applied"] and r["step"] == .0004]
        require(len(fine) == 8 and all(r["lorenz_relative"] < 1e-7
                and r["tensor_relative"] < 1e-7 for r in fine),
                "finite annulus polar reconstruction")
    ref = read(base / "reference/results.json")
    require(len(ref["font_table_IV_transfer"]) == 10
            and all(abs(r["anchored_relative_to_font"]) < .03
                    for r in ref["font_table_IV_transfer"]),
            "quasi-radial reference comparison")
    tracked = read(base / "modes/track.json")["rows"]
    bu8 = [r for r in tracked if r["axis_ratio"] == .6 and r["resolution"] == 401]
    require({r["degree"] for r in bu8} == {8, 10, 12}
            and all(-8 < r["modes"][0]["inertial_hz"] < -7
                    and r["modes"][0]["overlap_sq"] > .99 for r in bu8),
            "retrograde Cowling branch tracking")
    evolution = read(base / "modes/ivp.json")["rows"]
    require(len(evolution) == 9 and all(r["relative_energy_drift"] < 1e-10
            for r in evolution), "same-space independent time integration")



G23_GLOBAL = "artifacts/full_gr/G23_global/record.json"


def verify_g23_global(root, state):
    record = read(root / G23_GLOBAL)
    require(record["node"] == "G23" and record["blocking_predecessors"] == ["G21"]
            and state["nodes"]["G23"] == "BLOCKED_DEPENDENCY"
            and state["next_node"] is None
            and record["accepted_rapid_full_gr_poles"] == [],
            "G23 global-development claim boundary")
    require(set(record["assessment"]) == {f"AC-G23-{i:02}" for i in range(1, 5)}
            and record["full_gr_cubic_total"] is None, "G23/G21 claim coverage")
    for path, expected in record["sha256"].items():
        require(sha(root / path) == expected, "changed G23 global evidence " + path)
    base = (root / G23_GLOBAL).parent
    patch = read(base / "interior_patch/results.json")
    require(len(patch["checks"]) == 6 and all(
        max(r["local_jet_rel"]) < 1e-12 for r in patch["checks"]),
        "six spatial jet assembly")
    require(len(patch["runs"]) == 6 and all(r["residual_rel"] < 1e-10
            for r in patch["runs"]), "finite patch forced solve")
    descriptors = [r["descriptor"] for r in patch["runs"] if r["n"] == 5]
    az = read(base / "interior_patch/azimuthal.json")["rows"]
    require([r["m"] for r in az] == [0, 1, 2] and all(
        max(r["reversal_relative"]) < 1e-12 for r in az), "Fourier reversal")
    descriptors.extend(r["patch"]["descriptor"] for r in az if "patch" in r)
    require(len(descriptors) == 4 and all(
        r["full_count"] == r["eliminated_count"] == 234
        and r["infinite_count"] == r["expected_boundary_infinite_count"] == 416
        and r["eliminated_infinite_count"] == 0
        and r["max_matched_relative"] < 1e-8 for r in descriptors),
        "algebraic boundary infinities and finite patch accounting")
    surface = read(base / "surface/results.json")["rows"]
    fine = [r for r in surface if r["step"] == .0005]
    require(len(surface) == 135 and len(fine) == 45 and all(
        r["direct_q_error"] < 1e-8 and r["direct_K_error"] < 2e-5
        and r["direct_exterior_gauge_K_error"] < 2e-5 for r in fine),
        "moving surface manufactured comparisons")
    shell = read(base / "tensor_shell/results.json")["rows"]
    flat = [r for r in shell if r["family"] == "flat" and r["condition"] == "constraint"]
    require(len(flat) == 3 and flat[-1]["interior_gauge_relative"] < .001,
        "flat tensor constraint control")
    star = [r for r in shell if r["family"] == "star" and r["condition"] == "constraint"
            and r["packet"] == "id_BU8_401" and r["nr"] == 48]
    require(len(star) == 1 and star[0]["interior_gauge_relative"] > .1,
        "retain incompatible curved boundary counterexample")
    models = read(base / "g21_link/results.json")["models"]
    require(len(models) == 2 and all(
        max(abs(b["b_tangent"]-b["b_fd"]) for b in m["hartle_responses"][-1]["branches"]) < 3e-6
        and max(f["hartle_rel_l2"] for f in m["fits"] if f["grid"] == 401) < .002
        for m in models), "G21 baryon-weight partial cubic comparison")
    polar = read(base / "polar_global/results.json")["modes"]
    require({m["mode"] for m in polar} == {"f", "p1"} and all(
        len(m["runs"]) == 3 and m["physical_surface_X_abs"] == 0
        and max(r["outgoing_master_surface_relative"] for r in m["runs"]) < 1e-10
        and max(r["profile_change_from_previous_relative"] for r in m["runs"][1:]) < 1e-6
        and max(x["lorenz_relative"] for r in m["runs"] for x in r["interior_samples"]) < 1e-6
        for m in polar), "spherical center-to-exterior Lorenz gauge reconstruction")
    gauges = read(base / "tensor_shell/gauge_response.json")["rows"]
    finest = [r for r in gauges if r["family"] == "star" and r["nr"] == 48]
    require(len(finest) == 1 and finest[0]["gauge_field_agreement_relative"] < .001
            and finest[0]["interior_gauge_relative"] < .002,
            "curved tensor residual-vector wave control")



G23_TRANSMISSION = "artifacts/full_gr/G23_transmission/record.json"


def verify_g23_transmission(root, state):
    record = read(root / G23_TRANSMISSION)
    require(record["node"] == "G23" and record["blocking_predecessors"] == ["G21"]
            and state["nodes"]["G23"] == "BLOCKED_DEPENDENCY"
            and state["next_node"] is None and record["accepted_rapid_full_gr_poles"] == []
            and record["full_gr_cubic_total"] is None, "G23 transmission claim boundary")
    require(set(record["assessment"]) == {f"AC-G23-{i:02}" for i in range(1, 5)},
            "G23 criterion coverage")
    for path, expected in record["sha256"].items():
        require(sha(root / path) == expected, "changed transmission evidence " + path)
    base = (root / G23_TRANSMISSION).parent
    joined = read(base / "patch/results.json")["rows"]
    require({r["packet"] for r in joined} == {"id_BU0_401", "id_BU8_401"}, "background coverage")
    for row in joined:
        runs = row["runs"]
        require([r["n"] for r in runs] == [5, 9, 13] and all(
            r["algebraic_residual"] < 1e-10 and r["independent_assembled_row_relative"] < 1e-10
            and r["induced_metric_jump_abs"] < 1e-9 and r["extrinsic_curvature_jump_abs"] < 1e-9
            for r in runs), "coupled transmission operator")
        require(runs[-1]["initial_sample_defect"] < .15*runs[0]["initial_sample_defect"]
                and runs[-1]["displacement_relative"] < 1e-3
                and max(r["original_vs_normalized_rel"] for r in row["checks"][:-1]) < 2e-6
                and row["checks"][-1]["lagrangian_log_enthalpy_abs"] < 1e-10,
                "manufactured refinement and regular fluid surface rows")
    junction = read(base / "junction/results.json")["rows"]
    require(len(junction) == 36 and all(
        r["rank_full"] == r["rank_regular"] == r["rank_gauge"] == 12
        and r["independent_direct_rel"] < 1e-8 and r["gauge_kernel_projector_norm"] < 1e-12
        for r in junction), "Darmois row and local gauge rank")
    radiation = read(base / "radiation/results.json")
    flat = [r for r in radiation["controls"] if r["case"] == "flat Hankel"]
    reference = [r for r in radiation["controls"] if r["case"] == "analytic inner DtN"]
    require(len(radiation["rows"]) == 35 and len(flat) == 6 and len(reference) == 4
            and max(r["relative"] for r in flat) < 1e-10
            and max(r["relative"] for r in reference) < 1e-5, "scalar proxy radiation controls")
    quad = read(base / "g21_quad/results.json")
    require(len(quad["models"]) == 2 and max(quad["angular_projection_control"].values()) < 1e-11
            and all(max(r["hartle_rel_l2"] for r in m["fits"] if r["grid"] == 401) < .01
                    for m in quad["models"]), "quadrupolar baryon coefficient checks")


G21_RESPONSE = "artifacts/full_gr/G21_response/record.json"


def verify_g21_response(root, state):
    record = read(root / G21_RESPONSE)
    base = (root / G21_RESPONSE).parent
    require(record["node"] == "G21" and record["assessment"] ==
            {"AC-G21-02":"PARTIAL_SCOPED","AC-G21-03":"PARTIAL_SCOPED"}
            and state["nodes"]["G21"] == "PARTIAL_SCOPED"
            and state["nodes"]["G23"] == "BLOCKED_DEPENDENCY"
            and state["next_node"] is None and record["total_full_gr_b"] is None,
            "G21 reference and cubic claim boundary")
    for path, expected in {**record["inputs"], **record["sha256"]}.items():
        require(sha(root / path) == expected, "changed G21 response dependency " + path)
    spectrum = read(base/"spectrum/results.json")["enriched_checks"]
    require([r["C"] for r in spectrum] == [.15,.165], "reference models")
    for model in spectrum:
        secondary, sectoral = model["modes"]
        require(secondary["enriched_at_published"] > 30*secondary["enriched_at_ritz"]
                and secondary["candidates_in_source_band"] == 0
                and abs(secondary["independent_background_kappa"]-secondary["enriched_kappa"]) < 1e-7 and
                all(abs(b["enriched_kappa"]-b["independent_quadrature_kappa"]) < 2e-7
                    for b in (secondary, sectoral)), "weak reference-frequency checks")
    surface = next(c["surface"] for r in read(base/"profile/results.json")["measurements"]
                   if r["n"] == 1 for c in r["cases"] if c["parity"] == "axial")
    lo,hi = surface["kappa_interval_ordinate_one_unit"]
    require(lo < .4313 < hi and spectrum[0]["modes"][0]["enriched_kappa"]
            > surface["kappa_interval_ordinate_three_units"][1], "source plot and weak mode")
    joint = read(base/"centrifugal/joint.json")["models"]
    pair = read(base/"spectrum/cubic_control.json")["models"]
    require(len(joint) == len(pair) == 2 and all(
        max(abs(b["steps"][-1]["b_fd"]-b["b_joint"]) for b in m["runs"][-1]["branches"]) < 8e-6
        for m in joint) and all(max(abs(b["weak_minus_strong"]) for b in m["modes"]) < 1e-6
        for m in pair), "independent projected and centered fluid responses")
    nw = read(base/"newtonian/results.json")
    select = {f["branch"]:f for f in nw["fits"] if f["flux"] and f["fluid_degree"] == 6
              and f["quadrature"] == 44 and f["spins"] == 3 and f["gravity"] == 1}
    require(set(select) == {"sectoral","secondary"} and
            abs(select["sectoral"]["b"]-nw["analytic_self_gravity"]["b"]) < 1e-6 and
            abs(select["secondary"]["b"]/nw["literature"]["Yoshida_Lee_2000_table1"]["secondary"][1]-1) < .001,
            "self-gravitating Euler-Poisson cubic controls")
    scalar = read(base/"scalar/results.json")
    gr = [r for r in scalar["rows"] if r["reference"] == "GR" and r["lmax"] == 16]
    require(len(gr) == 2 and all(
        b["mass_norm"] > 0 and b["theta_euler_relative"] < .0001
        and max(h["reciprocity_relative"] for h in b["harmonics"]) < 1e-11
        for r in gr for b in r["branches"]) and max(abs(a-b) for a,b in zip(
            scalar["weak_field_intercept"],scalar["independent_euler_poisson_minus_cowling"],strict=True)) < 3e-6,
        "constrained scalar response")
    metric = read(base/"metric/results.json")
    trace = read(base/"metric/trace.json")["models"]
    require(len(trace) == len(metric["models"]) == 2 and metric["flat_max_error"] < 1e-9
            and all(m["psi4_test"]["max_error"] < 1e-7 and max(
                r["abs_difference"] for r in m["independent"].values()) < 1e-7
                for m in metric["models"]) and all(max(r[-1]["radial_relative"]
                for r in m["unit_metric_transfer"].values()) < 2e-8 for m in trace),
            "vacuum curvature derivative and interior trace normalization")
    projection = read(base/"metric/projection.json")["models"]
    require(len(projection) == 2 and all(abs(b["harmonic_sum_error"]) < 2e-11
            for m in projection for b in m["runs"][-1]["branches"]), "diagonal axial boundary projection")
    sequence = read(base/"version/matched.json")
    require(len(sequence) == 8 and sum(len(g["rows"]) for g in sequence) == 40 and all(
        abs(r["compactness"]-r["target_C"]) < 1e-9 for g in sequence for r in g["rows"]),
        "finite-spin volume-constrained equilibrium controls")


G23_DARMOIS = "artifacts/full_gr/G23_darmois/record.json"


def verify_g23_darmois(root, state):
    record = read(root / G23_DARMOIS)
    require(record["node"] == "G23" and state["nodes"]["G23"] == "BLOCKED_DEPENDENCY"
            and state["nodes"]["G21"] == "PARTIAL_SCOPED" and state["next_node"] is None
            and not record["accepted_rapid_full_gr_poles"], "Darmois claim boundary")
    require(git(root, "rev-parse", record["parent"] + "^{tree}") == record["parent_tree"],
            "Darmois parent tree")
    for path, expected in record["sha256"].items():
        require(sha(root / path) == expected, "changed Darmois evidence " + path)
    models = read((root / G23_DARMOIS).parent / "results.json")["rows"]
    controls = read((root / G23_TRANSMISSION).parent / "patch/results.json")["rows"]
    require([r["packet"] for r in models] == ["id_BU0_401", "id_BU8_401"], "Darmois backgrounds")
    for model, control in zip(models, controls, strict=True):
        common, separate = model["runs"][:3], model["runs"][3:]
        require(model["packet"] == control["packet"] and all(
            [r["n"] for r in runs] == [5, 9, 13] for runs in (common, separate)),
            "Darmois refinement coverage")
        require(all(not r["chart_jump"] and r["coordinate_derivative_jump"] < 1e-8 and
            abs(r["displacement_relative"] - c["displacement_relative"]) < 1e-9
            for r,c in zip(common,control["runs"],strict=True)), "shared-chart equivalence")
        require(all(r["min_interface_singular"] > .01 and
                    r["min_meridional_inverse_determinant"] > 0
                    and r["algebraic_residual"] < 1e-9
                    and max(r[k] for k in ("induced_jump","extrinsic_jump","lorenz_jump")) < 1e-8
                    for r in common + separate), "Darmois and Lorenz trace checks")
        require(all(r["chart_jump"] and r["coordinate_value_jump"] > .01
                    and r["coordinate_derivative_jump"] > .1
                    and r["exterior_drive_fluid_response"] > .01 for r in separate)
                and separate[-1]["metric_outside_relative"] < .4*separate[0]["metric_outside_relative"]
                and separate[-1]["displacement_relative"] < .4*separate[0]["displacement_relative"],
                "relative chart and coupled refinement controls")


G23_CONSTRAINT = "artifacts/full_gr/G23_constraint/record.json"


def verify_g23_constraint(root, state):
    record = read(root / G23_CONSTRAINT)
    require(record["node"] == "G23" and state["nodes"]["G23"] == "BLOCKED_DEPENDENCY"
            and state["nodes"]["G21"] == "PARTIAL_SCOPED" and state["next_node"] is None
            and not record["accepted_rapid_full_gr_poles"], "constraint claim boundary")
    require(git(root, "rev-parse", record["parent"] + "^{tree}") == record["parent_tree"],
            "constraint parent tree")
    for path, expected in record["sha256"].items():
        require(sha(root / path) == expected, "changed constraint evidence " + path)
    result = read((root / G23_CONSTRAINT).parent / "results.json")
    require(not result["accepted_rapid_full_gr_poles"] and result["formal_status"] == "BLOCKED_DEPENDENCY",
            "constraint result boundary")
    rows = result["identity"]
    expected = [(f,x,t,h) for f in ("flat","off_shell","kerr","star")
                for x,t in ((1.55,.82),(2.45,1.03)) for h in (.04,.02,.01,.005)]
    require([(r["family"],r["x"],r["theta"],r["step"]) for r in rows] == expected,
            "constraint identity coverage")
    require(all(r["delta_connection_relative"] < 1e-12 for r in rows), "connection differential")
    fine = [r for r in rows if r["step"] == .005]
    require(all(r["constraint_identity_error"] < 3e-8 and r["bianchi_error"] < 1e-8
                and r["gauge_divergence_error"] < 3e-8 and r["nonlinear_delta_relative"] < 1e-8
                for r in fine), "refined identity diagnostics")
    require(all(r["omitted_background_error"] > 1e-2 for r in fine if r["family"] == "off_shell")
            and all(r["omitted_background_error"] > 100*r["constraint_identity_error"]
                    for r in fine if r["family"] == "star"), "off-shell negative control")
    packet_index = {r["model_id"]:r for r in read(root/"artifacts/full_gr/G22/packet_index.json")}
    require(result["inputs"] == {name:packet_index[name]["packet_sha256"]
            for name in ("id_BU0_401","id_BU8_401")}, "constraint source identity")
    runs = result["transmission"]
    require([(r["packet"],r["n"]) for r in runs] ==
            [(name,n) for name in ("id_BU0_401","id_BU8_401") for n in (9,17,25)],
            "constraint transmission coverage")
    for group in (runs[:3], runs[3:]):
        require(all(r["unknowns"] == 8*r["n"]**2 and r["min_normal_inverse"] > 0
                    and r["algebraic_relative"] < 1e-9 and r["value_jump_max"] < 1e-9
                    and r["flux_jump_relative"] < 1e-9 and r["zero_drive_norm"] == 0
                    and r["midpoint_trace_norm"] > .01 for r in group), "subsidiary flux control")
        require(abs(group[-1]["midpoint_trace_norm"]/group[-2]["midpoint_trace_norm"]-1) < .01
                and group[-1]["independent_bulk_residual_per_field"] <
                    .3*group[0]["independent_bulk_residual_per_field"], "scoped refinement")
    # No assertion of a sufficiently small continuum bulk residual or of physical mode admission.


G23_FLUX = "artifacts/full_gr/G23_flux/record.json"


def verify_g23_flux(root, state):
    record = read(root / G23_FLUX)
    require(record["node"] == "G23" and state["nodes"]["G23"] == "BLOCKED_DEPENDENCY"
            and state["nodes"]["G21"] == "PARTIAL_SCOPED" and state["next_node"] is None
            and not record["accepted_rapid_full_gr_poles"], "flux claim boundary")
    require(git(root, "rev-parse", record["parent"] + "^{tree}") == record["parent_tree"],
            "flux parent tree")
    for path, expected in record["sha256"].items():
        require(sha(root / path) == expected, "changed flux evidence " + path)
    directory = (root / G23_FLUX).parent
    old = read((root / G23_DARMOIS).parent / "results.json")["rows"]
    modes = ("common","relative","matched")
    counts = 0
    for name, prior in zip(("BU0","BU8"),old,strict=True):
        base = read(directory / (name+".json"))
        wide = read(directory / (name+"_wide.json"))
        projection = read(directory / (name+"_projection.json"))
        require(all(x["packet"] == prior["packet"] and x["packet_sha256"] == prior["packet_sha256"]
                    for x in (base,wide,projection)), "locked flux packet")
        require(wide["assembly_stencil_order"] == 4 and projection["analytic_surface_projection_only"],
                "flux diagnostic scope")
        for d in (base,wide):
            runs = d["runs"]
            require([(r["n"],r["mode"]) for r in runs] == [(n,m) for n in (9,13,17) for m in modes],
                    "flux solve coverage")
            counts += len(runs)
            require(all(r["unknowns"] == 23*r["n"]**2 and r["algebraic_residual"] < 1e-9
                       and r["min_interface_singular"] > .01
                       and max(r[k] for k in ("induced_jump","extrinsic_jump","lorenz_jump")) < 1e-8
                       and r["flux"]["numeric_tensor_split"] < 1e-10
                       and r["flux"]["numeric_z_agreement"] < 1e-10
                       for r in runs), "coupled transmission diagnostics")
            require(all(r["flux"]["analytic_J_max"] < 1e-10
                        if r["mode"] != "relative" else r["flux"]["analytic_J_max"] > 5
                        for r in runs), "analytic zero and nonzero flux controls")
        prev = {(r["n"],r["chart_jump"]):r for r in prior["runs"]}
        keys = ("metric_inside_relative","metric_outside_relative","displacement_relative",
                "induced_jump","extrinsic_jump","lorenz_jump","exterior_drive_fluid_response")
        for r in base["runs"]:
            if r["n"] in (9,13) and r["mode"] != "matched":
                q = prev[r["n"],r["chart_jump"]]
                require(all(abs(r[k]-q[k]) < 1e-11 for k in keys), "prior transmission regression")
        require(all(r["flux"]["sequential_Z_jump"] < 1e-8 and
                    r["flux"]["sequential_tangent_defect"] < 1e-8 for r in wide["runs"]),
                "compatible sequential derivative identity")
        coarse,fine=wide["runs"][:3],wide["runs"][-3:]
        for a,b in zip(coarse,fine,strict=True):
            require(b["flux"]["wide_J_error_max"] < .25*a["flux"]["wide_J_error_max"],
                    "flux refinement observed")
        matched,relative=fine[2]["flux"],fine[1]["flux"]
        require(matched["wide_J_max"] < .02*relative["analytic_J_max"] and
                matched["wide_J_max"] > 1e-3 and matched["sequential_J_max"] > 1e-3,
                "reduced but unresolved matched numerical flux")
        require(matched["wide_J_max"] < .35*base["runs"][-1]["flux"]["wide_J_max"],
                "five-point vs prior assembly")
        require([(r["n"],r["mode"],r["samples"]) for r in projection["runs"]] ==
                [(17,m,13) for m in modes], "normal projection coverage")
        for r in projection["runs"]:
            require(r["max_nonlinear_differential_error"] < 1e-8 and
                    r["traction_jump_max"] < 2e-9 and r["geometry_jump_max"] < 2e-6,
                    "surface normal projection checks")
            if r["mode"] != "common":
                require(r["raw_geometry_jump_max"] > 1e-6 and
                        r["geometry_jump_max"] < .002*r["raw_geometry_jump_max"],
                        "normal variation negative control")
    require(counts == 36, "total coupled solves")
    # Neither the manufactured correction nor the compatible diagnostic
    # establishes homogeneous free-mode constraint closure.


G23_TENSOR_CAP = "artifacts/full_gr/G23_tensor_cap/record.json"


def verify_g23_tensor_cap(root, state):
    import numpy as np
    record = read(root / G23_TENSOR_CAP)
    require(record["node"] == "G23" and state["nodes"]["G23"] == "BLOCKED_DEPENDENCY"
            and state["nodes"]["G21"] == "PARTIAL_SCOPED" and state["next_node"] is None
            and not record["accepted_rapid_full_gr_poles"], "tensor-cap claim boundary")
    require(git(root, "rev-parse", record["parent"] + "^{tree}") == record["parent_tree"],
            "tensor-cap parent tree")
    for path, expected in record["sha256"].items():
        require(sha(root / path) == expected, "changed tensor-cap evidence " + path)
    directory = (root / G23_TENSOR_CAP).parent
    flat,bu0,bu8,l8 = [read(directory / (name+".json")) for name in ("flat","BU0","BU8","BU8_L8")]
    idx = {r["model_id"]:r for r in read(root/"artifacts/full_gr/G22/packet_index.json")}
    for data,name in ((bu0,"id_BU0_401"),(bu8,"id_BU8_401"),(l8,"id_BU8_401")):
        require(data["lane"] == name and data["packet_sha256"] == idx[name]["packet_sha256"],
                "tensor-cap packet identity")
    ids=lambda d:[(r["m"],r["L"],r["nr"],r["outer"]) for r in d["rows"]]
    require(ids(flat)==[(2,4,13,3.5),(2,4,21,3.5),(2,6,21,3.5),(-2,4,21,3.5),(0,4,21,3.5),(1,4,21,3.5)],
            "flat coverage")
    expected=[(2,4,13,3.5),(2,4,21,3.5),(2,6,21,3.5),(2,4,21,5.5)]
    require(ids(bu0)==ids(bu8)==expected and ids(l8)==[(2,8,21,3.5)], "stellar exterior coverage")
    rows=flat["rows"]+bu0["rows"]+bu8["rows"]+l8["rows"]
    require(len(rows)==15 and all(r["unknowns"]==r["modes"]*r["nr"] for r in rows), "finite matrix dimension")
    for d in (flat,bu0,bu8,l8):
        q=d["flat_symbol"]
        require(q["samples"]==20 and q["symbol_bianchi_max"]<1e-14 and q["omitted_Q_max"]>.1,
                "compatible Fourier symbol and negative control")
        require(len(d["flat_reflections"])==20 and max(x["exact_cap_reflection"] for x in d["flat_reflections"])<1e-12,
                "flat exact outgoing control")
    for r in rows:
        b=r["corrected_boundary"];t=b["corrected_two_sided"]
        require(r["algebraic_residual"]<1e-10 and r["robin_residual"]<1e-9
                and r["flat_exact_constraint_max"]<1e-10 and r["cap_kernel_residual"]<1e-9
                and r["cap_rank"]+r["cap_kernel_dim"]==r["modes"]
                and r["cap_pullback_rank"]==r["cap_rank"], "tensor-cap response diagnostics")
        require(b["radial_map_min_singular"]>.1 and b["radial_map_condition"]<10
                and b["inner_projected_rank"]==b["vector_dofs"]
                and b["inner_projected_kernel_dim"]+b["inner_projected_rank"]==r["modes"]
                and b["projected_operator_defect"]<1e-10 and b["unchanged_complement_defect"]<1e-10
                and b["algebraic_residual"]<1e-10 and t["projected_inner_Z"]<1e-9
                and t["projected_outer_Z"]<1e-9, "projected curved gauge boundary")
    f=flat["rows"]
    require(f[0]["flat_inner_DtN_error"]>1e-5 and f[1]["flat_inner_DtN_error"]<.01*f[0]["flat_inner_DtN_error"]
            and all(r["flat_inner_DtN_error"]<1e-6 and r["corrected_boundary"]["flat_two_sided_field_error"]<1e-6 for r in f[1:])
            and all(r["flat_operator_error"]<1e-10 and r["independent_flat_gauge_matrix_error"]<1e-11
                    and r["corrected_boundary"]["flat_exact_seed_robin_change"]<1e-10 for r in f)
            and f[1]["seed_tidal_curvature"]>.01, "flat wave, constraint and nonzero curvature checks")
    pair=[(a,b) for a in range(4) for b in range(a,4)];flip={0:0,1:2,2:1,3:3}
    order=[f[1]["modes_order"].index([pair.index(tuple(sorted(flip[s] for s in pair[i]))),l,-k])
           for i,l,k in f[3]["modes_order"]]
    mat=lambda r:np.array(r["response_real"])+1j*np.array(r["response_imag"])
    ref=mat(f[1])[np.ix_(order,order)].conj()
    require(np.linalg.norm(mat(f[3])-ref)/np.linalg.norm(ref)<1e-10, "signed flat helicity reversal")
    for r in bu0["rows"]+bu8["rows"]+l8["rows"]:
        b=r["corrected_boundary"];t=b["corrected_two_sided"]
        require(t["bulk_Z"]<1e-3 and t["seed_overlap"]>.9
                and .01<t["flat_outgoing_defect"]<.3
                and b["corrected_fixed_seed"]["bulk_Z"]>.1
                and r["background_join_flat_mismatch"]>.05, "two-sided gauge and retained radiation limitation")
    a,b,c=[r["corrected_boundary"]["corrected_two_sided"]["bulk_Z"] for r in (bu8["rows"][1],bu8["rows"][2],l8["rows"][0])]
    require(b<.2*a and c<.3*b and c<3e-6, "BU8 angular gauge refinement")
    for data in (bu0,bu8):
        fine=[r for r in data["rows"][2]["solved_field_bianchi"] if r["step"]==.006]
        require(len(fine)==2 and max(r["bianchi_defect_per_field"] for r in fine)<2e-9
                and min(r["offshell_source_per_field"] for r in fine)>1e-6, "solved field off-shell Bianchi")
    r=l8["rows"][0];op=r["operators"]
    def decode(k):
        a=np.array(op[k]["real"])+1j*np.array(op[k]["imag"])
        require(list(a.shape)==op[k]["shape"] and np.isfinite(a).all(),"operator shape and finite "+k)
        return a
    R,RR,P,C0=(decode(k) for k in ("flat_robin","corrected_robin","projected_outer_gauge_radial","projected_outer_gauge_value"))
    H,T,TH,Ci=(decode(k) for k in ("inner_constraint_basis","corrected_inner_DtN","restricted_inner_DtN","projected_inner_gauge_map"))
    u,v,dv=(decode(k) for k in ("selected_inner_trace","selected_outer_trace","selected_outer_derivative"))
    require(R.shape==RR.shape==T.shape==(70,70) and P.shape==C0.shape==Ci.shape==(32,70)
            and H.shape==TH.shape==(70,38), "L8 reusable operator dimensions")
    n=np.linalg.norm
    require(n(C0+P@RR)<1e-10 and n((np.eye(70)-np.linalg.pinv(P)@P)@(RR-R))<1e-10
            and n(H.conj().T@H-np.eye(38))<1e-10 and n(Ci@H)<1e-10
            and n(T@H-TH)<1e-10 and n(u-H@(H.conj().T@u))<1e-10
            and n(dv-RR@v)<1e-10, "readback reusable restricted DtN")
    # The original strong residual and nonzero flat outgoing defect are
    # preserved, not reinterpreted as certified rotating physical radiation.


G23_COUPLED_DTN = "artifacts/full_gr/G23_coupled_DtN/record.json"


def verify_g23_coupled_dtn(root, state):
    import numpy as np
    record = read(root / G23_COUPLED_DTN)
    require(record["node"] == "G23" and state["nodes"]["G23"] == "BLOCKED_DEPENDENCY"
            and state["nodes"]["G21"] == "PARTIAL_SCOPED" and state["next_node"] is None
            and not record["accepted_rapid_full_gr_poles"], "coupled DtN claim boundary")
    require(git(root, "rev-parse", record["parent"] + "^{tree}") == record["parent_tree"],
            "coupled DtN parent tree")
    for path, expected in record["sha256"].items():
        require(sha(root / path) == expected, "changed coupled DtN evidence " + path)
    d = (root / G23_COUPLED_DTN).parent
    prior = read(root / "artifacts/full_gr/G23_tensor_cap/BU8_L8.json")["rows"][0]
    idx = {r["model_id"]:r for r in read(root/"artifacts/full_gr/G22/packet_index.json")}
    data = [read(d / (name+".json")) for name in ("BU0","BU8")]
    for a,name,levels in zip(data,("id_BU0_401","id_BU8_401"),
                             ([(4,7),(4,11),(6,11)],[(4,7),(4,11),(6,11),(8,11)]),strict=True):
        require(a["packet"]==name and a["packet_sha256"]==idx[name]["packet_sha256"]
                and a["W"]==[1.15,-.08] and a["m"]==2, "locked coupling inputs")
        require([(r["L"],r["n"],r["drive"]) for r in a["rows"]]==
                [(l,n,drive) for l,n in levels for drive in ("fluid","metric")], "coupling case coverage")
    rows=data[0]["rows"]+data[1]["rows"]
    require(len(rows)==14, "coupled cases")
    for r in rows:
        k,p,q,f=r["tensor_dofs"],r["exterior_dofs"],r["constraint_rank"],r["fluid_dofs"]
        require((k,p,q,f)=={4:(30,14,16,9),6:(50,26,24,15),8:(70,38,32,21)}[r["L"]]
                and p+q==k and r["unknowns"]==r["n"]*(2*k+f)
                and r["monolithic_unknowns"]==r["unknowns"]+k+p
                and r["chart"]=="smooth" and r["nq"]>=20, "coupled block dimensions")
        require(r["control_min_sv"]>1e-4 and r["control_condition"]<1e4
                and r["metric_background_chart_relative"]<1e-10
                and r["schur_scaled_residual"]<1e-10 and r["monolithic_scaled_residual"]<1e-10
                and r["monolithic_solution_relative"]<1e-9
                and r["monolithic_control_relative"]<1e-9
                and r["coupled_constraint_relative"]<1e-9 and r["free_inner_data_defect"]<1e-10
                and r["base_constraint_relative"]>.1
                and r["restricted_trace_relative"]<1e-9 and r["restricted_derivative_relative"]<1e-9,
                "coupled algebraic identities")
        require(r["surface_metric_jump"]<1e-8 and r["surface_radial_derivative_jump"]<1e-8
                and r["surface_Darmois_q_jump"]<1e-8 and r["surface_Darmois_K_jump"]<1e-8
                and r["surface_lorenz_jump"]<1e-8, "common first-jet surface junction")
        require(r["outer_trace_norm"]>1e-4 and r["fluid_displacement_norm"]>1e-3
                and r["naive_postprojection_scaled_residual"]>1e-4, "nontrivial response and hybrid negative control")
    for n,threshold in (("jet_audit",1e-5),("jet_audit_red",None)):
        a=read(d/(n+".json"))["rows"]
        require(len(a)==24 and {(r["packet"],r["side"],r["s"],r["theta"],r["step"]) for r in a}==
                {(name,side,s,t,h) for name in ("id_BU0_401","id_BU8_401")
                  for side,s,t in ((0,-.47,.82),(0,-.57,2.23),(1,.42,.92),(1,.52,2.12))
                  for h in (.006,.003,.0015)}, "physical-coordinate audit coverage")
        fine=max(r["max_error"] for r in a if r["step"]==.0015)
        ev=max(r["vacuum_original_relative"] for r in a if r["side"]==1)
        if threshold is not None:
            require(fine<threshold and ev<1e-10 and max(r["vacuum_reduced_relative"] for r in a if r["side"]==1)<1e-10
                    and max(r["vacuum_gauge_relative"] for r in a if r["side"]==1)<1e-10, "corrected jets and vacuum overlap")
        else:
            require(fine>.1 and ev>1e-3, "preserved mixed-jet failure")
    replay=read(d/"BU8_L8_replay.json")["rows"]
    require(len(replay)==2 and all(all(a[k]==v for k,v in b.items()) and a["baseline_only_projection_scaled_residual"]>1e-4
                for a,b in zip(replay,data[1]["rows"][-2:],strict=True)), "L8 exact numerical replay and baseline-only negative control")
    op=prior["operators"]
    decode=lambda k:np.array(op[k]["real"])+1j*np.array(op[k]["imag"])
    H,TH,C=map(decode,("inner_constraint_basis","restricted_inner_DtN","projected_inner_gauge_map"))
    with np.load(d/"BU8_L8_fields.npz",allow_pickle=False) as z:
        require(len(z.files)==26 and all(np.isfinite(z[k]).all() for k in z.files), "raw field array coverage")
        for drive in ("fluid","metric"):
            pre=f"L8_n11_{drive}_";get=lambda key:z[pre+key]
            a,b,x=get("a"),get("b"),get("x")
            u,v=get("outer_trace"),get("outer_derivative")
            i,o=get("inner_coefficients"),get("gap_coefficients")
            require(a.shape==(38,) and b.shape==(70,) and x.shape==(1771,)
                    and i.shape==(11,91) and o.shape==(11,70)
                    and np.array_equal(get("tensor_modes"),np.asarray(prior["modes_order"]))
                    and np.array_equal(np.r_[i.ravel(),o.ravel()],x)
                    and np.array_equal(i[0,:70],b) and np.array_equal(o[-1],u),
                    "saved block/trace identity")
            n=np.linalg.norm
            require(n(u-H@a)/n(u)<1e-9 and n(C@u)/n(u)<1e-9
                    and n(v-TH@a)/n(v)<1e-9, "raw restricted exterior readback")
    # Deliberate non-promotion: algebraic success does not establish physical closure.
    require(all(r["surface_lorenz_flux_jump"]>.1 and r["interior_strong"]["original_Einstein"]>1
                for r in data[1]["rows"][-2:]), "retained unresolved physical flux and strong residual")


G23_CLOSURE = "artifacts/full_gr/G23_closure/record.json"


def verify_g23_closure(root, state):
    import numpy as np
    record = read(root / G23_CLOSURE)
    require(record["node"] == "G23" and state["nodes"]["G23"] == "BLOCKED_DEPENDENCY"
            and state["nodes"]["G21"] == "PARTIAL_SCOPED" and state["next_node"] is None
            and not record["accepted_rapid_full_gr_poles"], "closure claim boundary")
    require(git(root, "rev-parse", record["parent"] + "^{tree}") == record["parent_tree"],
            "closure parent tree")
    for path, expected in record["sha256"].items():
        require(sha(root / path) == expected, "changed closure evidence " + path)
    d = (root / G23_CLOSURE).parent
    idx = {r["model_id"]:r for r in read(root/"artifacts/full_gr/G22/packet_index.json")}
    cases=(("BU0_mms_4_7","id_BU0_401","mms",4,7),("BU0_mms_4_11","id_BU0_401","mms",4,11),
           ("BU8_driven_4_7","id_BU8_401","driven",4,7),("BU8_driven_6_11","id_BU8_401","driven",6,11),
           ("BU8_ablation_4_7","id_BU8_401","driven",4,7))
    data=[]
    for label,packet,mode,L,n in cases:
        v=read(d/(label+".json"));data.append(v)
        require(v["packet"]==packet and v["packet_sha256"]==idx[packet]["packet_sha256"]
                and v["W"]==[1.15,-.08] and v["m"]==2, "closure input identity")
        require(len(v["analytic_spherical"])==9 and max(r["relative_Z"] for r in v["analytic_spherical"] if r["step"]==.001)<1e-10,
                "analytic spherical axial gauge")
        require([(r["L"],r["n"],r["mode"],r["drive"]) for r in v["rows"]]==
                [(L,n,mode,t) for t in (("mms",) if mode=="mms" else ("fluid","metric"))],
                "closure configuration coverage")
        for r in v["rows"]:
            for tag in ("soft","closed"):
                f=r[tag+"_fit"]
                require(f["rank"]==f["rows"] and f["rank"]+f["nullity"]==r["unknowns"]
                        and f["ls_rank"]==f["ls_columns"]==f["nullity"]
                        and f["hard_target_defect"]<1e-9 and f["hard_residual"]<1e-9
                        and f["kernel_residual"]<1e-9 and f["stationarity"]<1e-6,
                        "finite constrained least squares")
            require(r["closed"]["projected_inner_Z"]<1e-8 and r["closed"]["projected_surface_J"]<1e-8
                    and r["closed_test"]["surface_normal_E"]<1e-7,
                    "projected inner and flux closure with varied normal check")
        with np.load(d/(packet+"_"+mode+f"_L{L}_n{n}"+("_ablation" if "ablation" in label else "")+".npz"),allow_pickle=False) as z:
            for r in v["rows"]:
                for tag in ("reference","soft","closed")+(("fixed_inner","fixed_inner_euler") if "ablation" in label else ()):
                    x=z[r["drive"]+"_"+tag]
                    require(x.shape==(r["unknowns"],) and np.isfinite(x).all(),"raw solved field coverage")
                require(abs(np.linalg.norm(z[r["drive"]+"_closed"])-r["closed_norm"])<1e-8,"raw coefficient norm")
    coarse,fine=data[0]["rows"][0],data[1]["rows"][0]
    require(coarse["closed_field_error"]>.01 and fine["closed_field_error"]<.001
            and fine["closed_test"]["weighted_residual"]<.02*coarse["closed_test"]["weighted_residual"]
            and fine["closed_test"]["surface_J"]<1e-8,"spherical manufactured convergence")
    for v in data[2:4]:
        for r in v["rows"]:
            require(r["reference_hard_residual"]<1e-8
                    and r["closed_test"]["weighted_residual"]<.3*r["reference_test"]["weighted_residual"]
                    and r["closed_test"]["surface_J"]>.01
                    and r["closed_test"]["inner_Z"]>.001,
                    "driven improvement with retained full constraint leakage")
    for r,q in zip(data[4]["rows"],data[2]["rows"],strict=True):
        require(all(r[k]==v for k,v in q.items() if k!="target_norms")
                and all(r["target_norms"][k]==v for k,v in q["target_norms"].items()),
                "exact common coarse replay")
        for tag in ("fixed_inner","fixed_inner_euler"):
            a=r[tag];f=a["fit"]
            require(a["full_inner_difference"]<1e-9 and f["rank"]==f["rows"]
                    and f["hard_residual"]<1e-9 and f["ls_rank"]==f["nullity"],"fixed cut ablation")
        require(r["fixed_inner_euler"]["projected_surface_Euler"]<1e-8
                and r["fixed_inner_euler"]["test"]["surface_Euler"]>.01,
                "projected versus full Euler residual")
    require(data[4]["rows"][0]["fixed_inner"]["test"]["weighted_residual"]<data[4]["rows"][0]["reference_test"]["weighted_residual"]
            and data[4]["rows"][1]["fixed_inner"]["test"]["weighted_residual"]>data[4]["rows"][1]["reference_test"]["weighted_residual"],
            "fixed-data counterexample retained")
    rows=read(d/"readback.json")["rows"]
    require(len(rows)==9 and all(r["max_scaled_difference"]<2e-7 and r["hard_boundary_residual"]<1e-9
                and r["restricted_trace_residual"]<1e-8 and r["restricted_derivative_residual"]<1e-8 for r in rows),
                "direct saved-field readback")


G23_CENTER = "artifacts/full_gr/G23_center/record.json"


def verify_g23_center(root, state):
    import numpy as np
    record=read(root/G23_CENTER)
    require(record["node"]=="G23" and state["nodes"]["G23"]=="BLOCKED_DEPENDENCY"
            and state["nodes"]["G21"]=="PARTIAL_SCOPED" and state["next_node"] is None
            and not record["accepted_rapid_full_gr_poles"],"center claim boundary")
    require(git(root,"rev-parse",record["parent"]+"^{tree}")==record["parent_tree"],"center parent tree")
    for path,expected in record["sha256"].items():
        require(sha(root/path)==expected,"changed center evidence "+path)
    d=(root/G23_CENTER).parent
    idx={r["model_id"]:r for r in read(root/"artifacts/full_gr/G22/packet_index.json")}
    cases=[("BU0",4,7,4,False),("BU0",4,11,6,False),("BU8",4,7,4,False),
           ("BU8",6,11,6,False),("BU8",4,7,4,True),("BU8",6,11,6,True)]
    rows=[]
    for name,L,n,p,sphere in cases:
        label=f"{name}_L{L}_n{n}_p{p}"+("_sphere" if sphere else "")
        r=read(d/(label+".json"));rows.append(r)
        packet="id_"+name+"_401"
        require(r["packet"]==packet and r["packet_sha256"]==idx[packet]["packet_sha256"]
                and r["W"]==[1.15,-.08] and r["m"]==2
                and (r["L"],r["n"],r["p"])==(L,n,p)
                and r.get("cut_radius")==(.4 if sphere else None),"center input identity")
        q=39 if L==4 else 65
        require(r["trace_dimension"]==q and r["cauchy_dimension"]==2*q
                and r["core_unknowns"]==p*q and r["collar_gap_unknowns"]==n*(69 if L==4 else 115),
                "core and collar dimension")
        for k,nr in (("core_response",2*q),("dirichlet_response",q)):
            f=r[k]
            require(f["trace_rank"]==f["trace_rows"]==nr and f["trace_cols"]==p*q
                    and f["internal_rank"]==f["internal_cols"]==p*q-nr
                    and f["right_inverse_error"]<1e-8 and f["offset_trace_error"]<1e-9
                    and f["normal_stationarity"]<1e-8,"core affine response")
        for k in ("condensed","monolithic"):
            f=r[k]
            require(f["rank"]==f["rows"] and f["ls_rank"]==f["ls_columns"]==f["nullity"]
                    and f["hard_target_defect"]<1e-8 and f["hard_residual"]<1e-8
                    and f["kernel_residual"]<1e-8 and f["stationarity"]<1e-6,
                    "core-collar hard and least squares rank")
        require(r["monolithic_solution_difference"]<1e-6 and r["monolithic_residual_difference"]<1e-8
                and r["reference_core_coefficient_error"]<1e-10
                and r["core_train"]["projected_value"]<1e-8 and r["core_train"]["projected_radial"]<1e-8
                and r["collar_train"]["projected_surface_J"]<1e-8
                and r["center_basis_parity_max"]<1e-12,"core-condensed identity")
        flat=r["flat_controls"]
        require([(f["ell"],f["p"]) for f in flat]==[(l,k) for l in range(7) for k in (3,5,7)]
                and max(f["dtn_error"] for f in flat if f["p"]==7)<1e-10
                and max(f["dtn_error"] for f in flat if f["p"]==3)>1e-5
                and max(f["parity_error"] for f in flat)<1e-12,"regular flat Bessel controls")
        with np.load(d/(label+".npz"),allow_pickle=False) as z:
            require(all(np.isfinite(z[k]).all() for k in z.files),"finite raw center arrays")
            B=np.vstack([z["projected_value"],z["projected_radial"]]);G=z["collar_cut"]
            T=z["core_affine_map"];off=z["core_offset"];x=z["core"];y=z["collar_gap"]
            norm=np.linalg.norm
            require(B.shape==(2*q,p*q) and T.shape==(p*q,2*q)
                    and G.shape==(2*q,r["collar_gap_unknowns"])
                    and x.shape==(p*q,) and y.shape==(r["collar_gap_unknowns"],)
                    and norm(B@T-np.eye(2*q))<1e-8 and norm(B@off)<1e-9
                    and norm(B@x-G@y)<1e-8 and norm(x-T@(G@y)-off)<1e-8
                    and norm(G@y-z["trace"])<1e-10
                    and norm(z["projected_value"]@z["core_dirichlet_map"]-np.eye(q))<1e-8,
                    "raw core and trace matrix readback")
    a,b,coarse,fine,sc,sf=rows
    require(b["core_metric_field_error"]<1e-6 and b["collar_metric_field_error"]<1e-6
            and b["test_combined_residual"]<.001*a["test_combined_residual"],
            "BU0 manufactured recovery")
    require(fine["core_test"]["trace_radial"]>.1 and fine["test_combined_residual"]>coarse["test_combined_residual"],
            "preserved oblate failure")
    for s0,o0 in ((sc,coarse),(sf,fine)):
        require(s0["core_test"]["trace_radial"]<1e-8 and s0["core_test"]["trace_value"]<1e-8
                and s0["core_response"]["trace_condition"]<.3*o0["core_response"]["trace_condition"]
                and s0["dirichlet_test"]["derivative_error"]<1e-5
                and s0["core_metric_field_error"]>.1 and s0["collar_metric_field_error"]>.1,
                "spherical cut improvement, not physical closure")
    ab=read(d/"fixed_trace.json")["rows"]
    require([(r["p"],r["drive"],r["tag"]) for r in ab]==[(p,drive,tag)
            for p in (4,6) for drive in ("fluid","metric") for tag in ("reference","closed","fixed_inner_euler")],
            "old fixed trace coverage")
    require(all(r["dirichlet_trace_error"]<1e-8 and r["cauchy_trace_error"]<1e-8
                and r["relative_derivative_mismatch"]>.5 and r["cauchy_residual"]>1
                and r["source_free_core_test"]["E"]>1 for r in ab),"retained source-free finite continuation mismatch")
    audit=[]
    for n,count in (("oblate",4),("sphere",2)):
        v=read(d/("readback_"+n+".json"));audit+=v["rows"]
        q=v["polynomial_controls"]
        require(q["solid_harmonic_samples"]==405 and q["radial_samples"]==45
                and q["max_scaled_solid_error"]<1e-10 and q["max_scaled_radial_error"]<1e-10
                and len(v["rows"])==count,"independent polynomial audit")
    require(len(audit)==6 and all(r["core_scaled_difference"]<1e-7 and r["collar_scaled_difference"]<1e-7
            and r["trace_match"]<1e-8 and r["exterior_trace_error"]<1e-8 and r["exterior_radial_error"]<1e-8
            for r in audit),"direct saved field checks")
    probe=read(d/"equator_probe.json")
    require(len(probe["rows"])==108 and len(probe["cusp"])==12
            and all(r["original_identity"]!=r["diagnostic_mirror_identity"] and r["mirror_nodal_error"]<1e-12 for r in probe["meta"]),
            "equator probe coverage and separate interpolation identities")
    lock=[r for r in probe["cusp"] if r["packet"]=="id_BU8_401" and r["kind"]=="locked"]
    mirror=[r for r in probe["cusp"] if r["packet"]=="id_BU8_401" and r["kind"]=="mirrored"]
    require(all(r["slope_norm"]>1e-5 and r["prediction_error"]<.01*r["change_norm"] for r in lock)
            and max(r["slope_norm"] for r in mirror)<1e-10,"equatorial reflection cusp")
    def max_e(kind,h):
        return max(r["E_difference"] for r in probe["rows"] if r["packet"]=="id_BU8_401"
                    and r["kind"]==kind and r["source_step"]==h and r["theta"]==np.pi/2)
    require(max_e("locked",.0003)>.5 and max_e("locked",.0025)<1e-5
            and max_e("mirrored",.0003)<.05*max_e("locked",.0003)
            and max_e("mirrored",.0003)>1e-3,"matched-step control and limited mirror repair")
    # The mirrored interpolator is not active and no physical free mode is accepted.


G23_REGULAR_BACKGROUND = "artifacts/full_gr/G23_parity/record.json"


def verify_g23_regular_background(root,state):
    import numpy as np
    r=read(root/G23_REGULAR_BACKGROUND)
    require(r["node"]=="G23" and state["nodes"]["G23"]=="BLOCKED_DEPENDENCY"
            and state["nodes"]["G21"]=="PARTIAL_SCOPED" and state["next_node"] is None
            and not r["accepted_rapid_full_gr_poles"],"regular background claim boundary")
    require(git(root,"rev-parse",r["parent"]+"^{tree}")==r["parent_tree"],"regular background parent tree")
    for path,expected in r["sha256"].items():
        require(sha(root/path)==expected,"changed regular-background evidence "+path)
    d=(root/G23_REGULAR_BACKGROUND).parent
    idx={r["model_id"]:r for r in read(root/"artifacts/full_gr/G22/packet_index.json")}
    audits={}
    for model in ("BU0","BU8"):
        v=read(d/(model+"_audit.json"));packet="id_"+model+"_401"
        require(v["packet"]==packet and v["packet_sha256"]==idx[packet]["packet_sha256"],"regular audit identity")
        require([x["label"] for x in v["rows"]]==["locked","d16_k3","d24_k5","d32_k5"],"adapter candidate coverage")
        audits[model]={a["label"]:a for a in v["rows"]}
        for a in v["rows"]:
            require(len(a["point"])==84 and len(a["equator"])==27,"pointwise audit coverage")
            if a["label"]!="locked":
                n=a["node"]
                require(n["equator_slope"]<1e-12 and n["axis_delta"]<1e-12
                        and n["origin_angular_spread"]<1e-12 and n["central_H_error"]<1e-12
                        and max(n["max_potential_error"])<1e-5 and len(a["derivative"])==18,
                        "regularity and retained source accuracy")
                require(a["identity"]!=audits[model]["locked"]["identity"],"distinct background identity")
    def qmax(a,region):
        return max(p["scaled"] for p in a["point"] if p["h"]==.001 and region(p["x"]))
    def eqmax(a):
        return max(p["E_difference"] for p in a["equator"] if p["h"]==.0003 and abs(p["theta"]-np.pi/2)<1e-12)
    old=audits["BU8"]["locked"];new=audits["BU8"]["d24_k5"];alt=audits["BU8"]["d16_k3"]
    require(old["node"]["equator_slope"]>1e-5 and eqmax(old)>.5 and eqmax(new)<1e-5
            and new["node"]["max_surface_shift"]<1e-6 and alt["node"]["max_surface_shift"]>1e-5,
            "equatorial cusp correction and candidate tradeoff")
    require(qmax(new,lambda x:x>1)<1e-5 and qmax(old,lambda x:x>1)>1e-3
            and qmax(new,lambda x:x<.56)<qmax(old,lambda x:x<.56)
            and .01<qmax(alt,lambda x:x<.56)<qmax(new,lambda x:x<.56),
            "sampled equilibrium improvement with unresolved axis residual")
    aa=read(d/"cartesian_jets.json")["rows"]
    require(len(aa)==336 and max(q["metric_error"] for q in aa)<1e-10
            and max(q["einstein_difference"] for q in aa if q["h"]==.001)<1e-5,
            "analytic Cartesian jet comparison")
    for model in ("BU0","BU8"):
        for kind in ("d16_k3","d24_k5"):
            q=[z for z in aa if z["packet"]=="id_"+model+"_401" and z["kind"]==kind]
            require(len(q)==84 and all(z["identity"]==audits[model][kind]["identity"] for z in q),
                    "analytic audit background identity")
    rows=[]
    for name,L,n,p,sphere in (("BU0",4,11,6,False),("BU8",4,7,4,True),("BU8",6,11,6,True)):
        label=f"{name}_L{L}_n{n}_p{p}"+("_sphere" if sphere else "")
        v=read(d/(label+".json"));rows.append(v)
        epath=d/v["exterior_path"];e=read(epath);w=e["row"]
        require(sha(epath)==v["exterior_sha256"] and e["interpolation_identity"]==v["interpolation_identity"]==audits[name]["d24_k5"]["identity"]
                and e["base_identity"]==v["base_identity"]==audits[name]["locked"]["identity"]
                and v["packet_sha256"]==e["packet_sha256"]==idx[v["packet"]]["packet_sha256"]
                and (v["L"],v["n"],v["p"])==(L,n,p) and w["L"]==L and w["nr"]==21
                and w["W"]==v["W"]==[1.15,-.08] and v.get("cut_radius")==(.4 if sphere else None),
                "same identity exterior and center input")
        require(w["corrected_boundary"]["corrected_two_sided"]["projected_inner_Z"]<1e-9
                and w["corrected_boundary"]["corrected_two_sided"]["flat_outgoing_defect"]>.01,
                "finite corrected exterior, not curved infinity")
        for key in ("condensed","monolithic"):
            f=v[key]
            require(f["rank"]==f["rows"] and f["ls_rank"]==f["ls_columns"]==f["nullity"]
                    and f["hard_residual"]<1e-8,"center replay constrained ranks")
        require(v["monolithic_solution_difference"]<1e-8 and v["core_train"]["projected_radial"]<1e-8
                and v["core_test"]["trace_radial"]<1e-8 and v["collar_train"]["projected_surface_J"]<1e-8,
                "coupled algebraic and spherical trace identity")
        op=w["operators"];dec=lambda k:np.array(op[k]["real"])+1j*np.array(op[k]["imag"])
        T,H,TH,C=map(dec,("corrected_inner_DtN","inner_constraint_basis","restricted_inner_DtN","projected_inner_gauge_map"))
        K=T.shape[0];norm=np.linalg.norm
        require(T.shape==(K,K) and H.shape==TH.shape and norm(T@H-TH)<1e-8 and norm(C@H)<1e-8,
                "recomputed exterior matrix identity")
        with np.load(d/(label+".npz"),allow_pickle=False) as z:
            B=np.vstack([z["projected_value"],z["projected_radial"]]);G=z["collar_cut"]
            x,y=z["core"],z["collar_gap"]
            require(all(np.isfinite(z[k]).all() for k in z.files) and norm(B@x-G@y)<1e-8
                    and norm(x-z["core_affine_map"]@(G@y)-z["core_offset"])<1e-8
                    and norm(y[-K:]-H@(H.conj().T@y[-K:]))<1e-8,
                    "same identity raw coefficients")
        require(max(v["same_identity_exterior_readback"].values())<1e-8,"exterior trace and derivative readback")
    bu0,coarse,fine=rows
    require(bu0["core_metric_field_error"]<1e-6 and bu0["collar_metric_field_error"]<1e-6,"BU0 manufactured retained")
    prev=read(root/"artifacts/full_gr/G23_center/BU8_L6_n11_p6_sphere.json")
    require(fine["reference_core_test"]["E"]<1e-5 and prev["reference_core_test"]["E"]>.1
            and fine["dirichlet_test"]["offgrid_source_residual"]<1e-5
            and fine["core_metric_field_error"]>.1 and fine["collar_metric_field_error"]>.1
            and fine["test_combined_residual"]>.5
            and fine["test_combined_residual"]>.95*coarse["test_combined_residual"],
            "isolated interpolation repair, preserved coupled nonconvergence")
    rb=read(d/"readback.json")
    require(rb["old_identity_rejected"] and len(rb["rows"])==3
            and all(q["core_scaled_difference"]<1e-7 and q["collar_scaled_difference"]<1e-7
                    and q["trace_match"]<1e-8 and q["exterior_radial_error"]<1e-8 for q in rb["rows"]),
            "independent saved-field replay and wrong-background rejection")


G23_PHYSICAL_RADIUS = "artifacts/full_gr/G23_physical_radius/record.json"


def verify_g23_physical_radius(root,state):
    import numpy as np
    r=read(root/G23_PHYSICAL_RADIUS)
    require(r["node"]=="G23" and state["nodes"]["G23"]=="BLOCKED_DEPENDENCY"
            and state["nodes"]["G21"]=="PARTIAL_SCOPED" and state["next_node"] is None
            and not r["accepted_rapid_full_gr_poles"],"physical radius claim boundary")
    require(git(root,"rev-parse",r["parent"]+"^{tree}")==r["parent_tree"],"physical radius parent tree")
    for path,expected in r["sha256"].items():
        require(sha(root/path)==expected,"changed physical-radius evidence "+path)
    d=(root/G23_PHYSICAL_RADIUS).parent
    idx={r["model_id"]:r for r in read(root/"artifacts/full_gr/G22/packet_index.json")}
    cases=[("BU0_L4_p6","id_BU0_401",4,6,11,None,False,False),
           ("BU8_L4_p4","id_BU8_401",4,4,7,.4,False,False),
           ("BU8_L6_p6","id_BU8_401",6,6,11,.4,False,False),
           ("BU8_enriched_L4_p4","id_BU8_401",4,4,7,.4,True,False),
           ("BU8_nonzero_outer_L4_p4","id_BU8_401",4,4,7,.4,False,True)]
    rows={}
    for label,packet,L,p,n,cut,enriched,nonzero in cases:
        a=read(d/(label+".json"));rows[label]=a
        K,Q=(30,39) if L==4 else (50,65)
        epath=root/a["exterior_path"];e=read(epath);op=e["row"]["operators"]
        require(a["schema"]=="G23.physical_radius.v1" and a["packet"]==packet
                and a["packet_sha256"]==e["packet_sha256"]==idx[packet]["packet_sha256"]
                and a["interpolation_identity"]==e["interpolation_identity"]
                and sha(epath)==a["exterior_sha256"] and (a["L"],a["p"],a["n"])==(L,p,n)
                and a["cut"]==cut and a["W"]==e["row"]["W"]==[1.15,-.08]
                and a["m"]==2 and a["unknowns"]==(K+Q)*p and a["core_and_collar_shared"]
                and a.get("enriched_target",False)==enriched and a.get("nonzero_outer_target",False)==nonzero,
                "same identity and trial dimensions")
        require(a["reference_repr_error"]<1e-10 and a["reference_outer_residual"]<1e-9
                and a["reference_test"]["weighted"]<1e-5 and a["first_jet_matrix_jump"]<1e-10
                and a["nontrivial_enrichment_flux"]>1
                and len(a["radial_mask_controls"])==9 and max(q["error"] for q in a["radial_mask_controls"])<1e-8,
                "exact polynomial target and nontrivial C1 interface enrichment")
        for k in ("outer_only","surface_projected"):
            v=a["rows"][k];f=v["fit"]
            require(f["rank"]==f["rows"] and f["rank"]+f["nullity"]==a["unknowns"]
                    and f["ls_rank"]==f["ls_cols"]==f["nullity"]
                    and f["hard_compatibility"]<1e-9 and f["hard_residual"]<1e-9
                    and f["unscaled_hard"]<1e-9 and f["stationarity"]<1e-6
                    and v["outer_trace_error"]<1e-9 and v["outer_derivative_error"]<1e-9
                    and max(v["field_errors"].values())<1e-5 and v["test"]["weighted"]<1e-5,
                    "finite physical-radius constrained MMS")
        v=a["rows"]["surface_projected"];s=v["unscaled_fit"]
        require(s["relative_solution_difference"]<1e-7 and s["ls_rank"]==s["ls_cols"]
                and v["train"]["projected_surface_J"]<1e-9 and v["train"]["projected_surface_Euler"]<1e-9
                and v["test"]["surface_J"]<1e-6 and v["test"]["surface_Euler"]<1e-6,
                "independent LS scaling and projected surface closure")
        dec=lambda k:np.asarray(op[k]["real"])+1j*np.asarray(op[k]["imag"])
        T,H,C,TH=map(dec,("corrected_inner_DtN","inner_constraint_basis","projected_inner_gauge_map","restricted_inner_DtN"))
        norm=np.linalg.norm
        with np.load(d/(label+".npz"),allow_pickle=False) as z:
            require(set(z.files)=={"reference","outer_only","surface_projected","trace_map","derivative_map","ell","tensor_modes","fluid_modes"}
                    and all(np.isfinite(z[k]).all() for k in z.files)
                    and z["trace_map"].shape==z["derivative_map"].shape==(K,a["unknowns"])
                    and np.array_equal(z["tensor_modes"],np.asarray(e["row"]["modes_order"])),
                    "raw physical-radius coefficient identity")
            for k in ("reference","outer_only","surface_projected"):
                x=z[k];u=z["trace_map"]@x;du=z["derivative_map"]@x
                require(x.shape==(a["unknowns"],) and norm(C@u)<1e-8
                        and norm(u-H@(H.conj().T@u))<1e-8 and norm(du-TH@(H.conj().T@u))<1e-8,
                        "saved physical-radius exterior identities")
    for label in ("BU8_L4_p4","BU8_L6_p6"):
        a=rows[label];v=a["rows"]["surface_projected"]
        require(a["predecessor"]["core_field_error"]>.1 and a["predecessor"]["collar_field_error"]>.1
                and a["predecessor"]["test_combined_residual"]>.5
                and max(v["field_errors"].values())<1e-6
                and v["test"]["weighted"]<1e-5,"matched manufactured representability improvement")
    en=rows["BU8_enriched_L4_p4"]
    require(en["surface_flux_test_target_norm"]>.1 and en["reference_enrichment_norm"]>.1
            and en["rows"]["surface_projected"]["test"]["surface_J"]<1e-7,
            "nonzero second-jet manufactured source")
    fs=read(d/"field_audit.json")["rows"]
    require(len(fs)==5 and {x["case"] for x in fs}=={k+".json" for k in rows}
            and all(max(x["fluid_displacement_errors"].values())<1e-5 and x["outer_DtN"]<1e-9
                    and x["outer_trace_abs_error"]<1e-6 and x["outer_derivative_abs_error"]<1e-6 for x in fs),
            "independent fluid and boundary coefficient audit")
    q=next(x for x in fs if x["case"]=="BU8_nonzero_outer_L4_p4.json")
    require(abs(q["target_outer_trace_norm"]-.08)<1e-12 and q["target_outer_derivative_norm"]>.1
            and q["outer_trace_norm"]>.079 and q["outer_trace_abs_error"]<1e-6,"nonzero restricted DtN manufactured response")
    rb=read(d/"readback.json")["rows"]+read(d/"readback_nonzero.json")["rows"]
    require(len(rb)==5 and {x["case"] for x in rb}=={k+".json" for k in rows}
            and all(x["identity"]==rows[x["case"].removesuffix(".json")]["interpolation_identity"]
                    and x["solved_difference"]<1e-8 and x["reference_difference"]<1e-8
                    and x["full_surface_first_jet_jump"]<1e-8 and x["reference_surface_first_jet_jump"]<1e-8
                    and x["outer_dtn_defect"]<1e-8 and len(x["jet_tests"])==12
                    and max(q["relative"] for q in x["jet_tests"])<1e-5 for x in rb),
            "direct saved-field reconstruction and physical-coordinate derivative test")
    # Scope: forced representable controls only; no new free physical poles.


G23_NONPOLY = "artifacts/full_gr/G23_nonpoly/record.json"


def verify_g23_nonpoly(root,state):
    import numpy as np
    r=read(root/G23_NONPOLY)
    require(r["node"]=="G23" and state["nodes"]["G23"]=="BLOCKED_DEPENDENCY"
            and state["nodes"]["G21"]=="PARTIAL_SCOPED" and state["next_node"] is None
            and not r["accepted_rapid_full_gr_poles"],"nonpolynomial claim boundary")
    require(git(root,"rev-parse",r["parent"]+"^{tree}")==r["parent_tree"],"nonpolynomial parent tree")
    for path,expected in r["sha256"].items():
        require(sha(root/path)==expected,"changed nonpolynomial evidence "+path)
    d=(root/G23_NONPOLY).parent
    data=read(d/"convergence.json")
    idx={r["model_id"]:r for r in read(root/"artifacts/full_gr/G22/packet_index.json")}
    require(data["schema"]=="G23.nonpoly.v1" and data["packet"]=="id_BU8_401"
            and data["packet_sha256"]==idx[data["packet"]]["packet_sha256"]
            and data["W"]==[1.15,-.08] and data["m"]==2 and data["first_jet_matrix_jump"]<1e-10
            and data["sampling"]==dict(train_nq=20,test_nq=25,core_train=16,collar_train=9,gap_train=9),
            "fixed nonpolynomial inputs and sampling")
    require(set(data["source_floor"])=={"radial","angular"}
            and all(0<v<1e-5 for v in data["source_floor"].values()),"source step sensitivity")
    ext={}
    dec=lambda x:np.array(x["real"])+1j*np.array(x["imag"])
    norm=np.linalg.norm
    for L in (2,4,6):
        q=data["exterior"][str(L)];f=root/q["path"];e=read(f)
        require(sha(f)==q["sha256"] and e["interpolation_identity"]==data["interpolation_identity"]
                and e["packet_sha256"]==data["packet_sha256"] and e["row"]["L"]==L
                and e["row"]["W"]==data["W"] and e["row"]["nr"]==21,"same identity exterior input")
        row=e["row"];o=row["operators"]
        T,H,TH,C=[dec(o[k]) for k in ("corrected_inner_DtN","inner_constraint_basis","restricted_inner_DtN","projected_inner_gauge_map")]
        require(norm(C@H)<1e-8 and norm(T@H-TH)<1e-8 and norm(H.conj().T@H-np.eye(H.shape[1]))<1e-8,
                "exterior restricted map identities")
        ext[L]=(row,T,H,TH,C)
    require(ext[2][0]["corrected_boundary"]["offgrid_two_sided"]["original_Einstein"]>.01,
            "coarse L2 exterior limitation retained")
    cases=[("radial",6,p) for p in (3,4,5,6,8)]+[("angular",l,8) for l in (2,4,6)]
    rows=data["rows"]
    require([(v["kind"],v["L"],v["p"]) for v in rows]==cases,"nonpolynomial resolution coverage")
    with np.load(d/"solutions.npz",allow_pickle=False) as z:
        require(len(z.files)==16 and all(np.isfinite(z[k]).all() for k in z.files),"raw coefficient coverage")
        for r in rows:
            kind,L,p=r["kind"],r["L"],r["p"]
            row,T,H,TH,C=ext[L];K=len(row["modes_order"]);F={2:3,4:9,6:15}[L];Q=K+F
            require(r["unknowns"]==p*(Q+K),"nonpolynomial dimensions")
            f=r["fit"]
            require(f["rank"]==f["rows"] and f["rank"]+f["nullity"]==r["unknowns"]
                    and f["ls_rank"]==f["ls_cols"]==f["nullity"]
                    and f["hard_compatibility"]<1e-9 and f["hard_residual"]<1e-9
                    and f["unscaled_hard"]<1e-8 and f["stationarity"]<1e-6
                    and r["projected_surface_J"]<1e-8 and r["projected_surface_Euler"]<1e-8,
                    "full-rank finite constrained solves")
            require(r["target_surface_J"]>.01 and r["outer_constraint"]<1e-8 and r["outer_DtN"]<1e-8,
                    "manufactured source and outer identities")
            require(abs(r["target_outer_trace"]-(.08 if kind=="radial" else 0.))<1e-12,
                    "fixed target trace")
            key=f"{kind}_L{L}_p{p}"
            # Analytic endpoint trace: T_j(1)=1, T'_j(1)=j^2,
            # d[(x/R)^ell T_j(2 x^2/R^2-1)]/dx=(ell+4 j^2)/R.
            ell=np.array([v[1] for v in row["modes_order"]])
            D=(ell[:,None]+4*np.arange(p)[None,:]**2)/1.25
            for tag in (key,key+"_representation"):
                x=z[tag];require(x.shape==(r["unknowns"],),"coefficient dimension")
                a=x[:K*p].reshape(K,p)+x[Q*p:].reshape(K,p)
                u=a.sum(axis=1);du=np.sum(D*a,axis=1)
                require(norm(C@u)<1e-7 and norm(du-T@u)<1e-7,"raw analytic endpoint identity")
                if tag==key:
                    require(abs(norm(u)-r["outer_trace_norm"])<1e-9,"saved trace norm")
    for seq in (rows[:5],rows[5:]):
        require(all(v["test"]["weighted"]>w["test"]["weighted"] and
                    v["test"]["metric_error"]["core"]>w["test"]["metric_error"]["core"]
                    for v,w in zip(seq,seq[1:])), "observed metric and residual refinement")
    fine=rows[4];ang=rows[-1]
    require(fine["test"]["metric_error"]["core"]<1e-4 and fine["test"]["weighted"]<1e-3
            and fine["test"]["displacement_error"]["core"]>1e-3
            and fine["representability"]["test"]["displacement_error"]["core"]<1e-6
            and fine["fit"]["ls_condition"]>1e6 and fine["outer_trace_abs_error"]<1e-5,
            "radial convergence and retained displacement/conditioning limitation")
    require(rows[6]["test"]["displacement_error"]["core"]>rows[5]["test"]["displacement_error"]["core"]
            and ang["test"]["weighted"]>1e-3 and ang["test"]["displacement_error"]["core"]>.01,
            "angular nonmonotone fluid convergence retained")
    q=read(d/"approximation.json")
    require(q["coefficient_crosscheck"]<1e-12 and len(q["radial"])==6 and len(q["angular"])==15
            and q["radial"][4]["tail_l2"]>1e-8 and q["radial"][5]["tail_l2"]>0,
            "independent nonpolynomial approximation controls")
    a=read(d/"readback.json")["rows"]
    require([(v["kind"],v["L"],v["p"]) for v in a]==[("radial",6,3),("radial",6,8),("angular",2,8),("angular",6,8)]
            and all(v["readback_error"]<1e-7 and v["test"]["first_jet_jump"]<1e-8
                    and 0<v["test"]["source_difference"]<1e-5 for v in a),
            "independent source and direct field readback")
    require(all("third_grid" in v and v["third_grid"]["first_jet_jump"]<1e-8
                and v["third_grid"]["analytic"]["weighted"]>0 for v in (a[1],a[3])),
            "independent finer held-out grid")
    # These are finite forced experiments. No new homogeneous pole or physical AC is promoted.


G23_STABILITY = "artifacts/full_gr/G23_stability/record.json"


def verify_g23_stability(root,state):
    import numpy as np
    r=read(root/G23_STABILITY)
    require(r["node"]=="G23" and state["nodes"]["G23"]=="BLOCKED_DEPENDENCY"
            and state["nodes"]["G21"]=="PARTIAL_SCOPED" and state["next_node"] is None
            and not r["accepted_rapid_full_gr_poles"],"field stability claim boundary")
    require(git(root,"rev-parse",r["parent"]+"^{tree}")==r["parent_tree"],"field stability parent tree")
    for path,expected in r["sha256"].items():
        require(sha(root/path)==expected,"changed stability evidence "+path)
    d=(root/G23_STABILITY).parent
    a=read(d/"stability.json");prev=read(root/"artifacts/full_gr/G23_nonpoly/convergence.json")
    require(a["schema"]=="G23.stability.v1" and all(a[k]==prev[k] for k in ("packet","packet_sha256","interpolation_identity","exterior","W","m","sampling"))
            and a["first_jet_matrix_jump"]<1e-10,"same source background and sampling contract")
    tags={"base","Euler_x0.1","Euler_x10","Euler_x100","no_reduced","gauge_x10","Einstein_x10"}
    require(set(a["variants"])==tags and a["variants"]["base"]=={}
            and a["variants"]["Euler_x10"]=={"Euler":10.} and a["variants"]["Euler_x100"]=={"Euler":100.}
            and a["variants"]["Euler_x0.1"]=={"Euler":.1}
            and a["variants"]["no_reduced"]=={"reduced":0.}
            and a["variants"]["gauge_x10"]=={"gauge":10.}
            and a["variants"]["Einstein_x10"]=={"Einstein":10.},"predeclared residual variants")
    groups={"Einstein","reduced","gauge","Euler"}
    require(set(a["groups"])==groups,"residual decomposition groups")
    cases=[("radial",6),("radial",8),("angular",8)]
    require([(x["kind"],x["p"]) for x in a["rows"]]==cases,"stability case coverage")
    old={(x["kind"],x["L"],x["p"]):x for x in prev["rows"]}
    ex=read(root/a["exterior"]["6"]["path"]);require(sha(root/a["exterior"]["6"]["path"])==a["exterior"]["6"]["sha256"],"exterior byte identity")
    o=ex["row"]["operators"];dec=lambda x:np.array(x["real"])+1j*np.array(x["imag"])
    T,H,TH,C=[dec(o[k]) for k in ("corrected_inner_DtN","inner_constraint_basis","restricted_inner_DtN","projected_inner_gauge_map")]
    ell=np.array([v[1] for v in ex["row"]["modes_order"]]);K=len(ell);Q=K+15
    with np.load(d/"solutions.npz",allow_pickle=False) as z, np.load(root/"artifacts/full_gr/G23_nonpoly/solutions.npz",allow_pickle=False) as zp:
        require(len(z.files)==51 and all(np.isfinite(z[k]).all() for k in z.files),"stability raw array coverage")
        for v in a["rows"]:
            p=v["p"];kind=v["kind"];key=f"{kind}_L6_p{p}";n=p*(Q+K);h=v["hard"]
            require(v["L"]==6 and v["unknowns"]==n and h["rank"]==h["rows"]==113 and h["rank"]+h["nullity"]==n
                    and h["scaled_particular"]<1e-8 and h["scaled_null"]<1e-8,"hard space")
            require(v["whitening"]["qr_reconstruction"]<1e-10 and v["whitening"]["orthonormal_error"]<1e-2
                    and v["whitening"]["min_sv"]>0,"finite full-rank field whitening")
            require(v["predecessor_metric_replay"]<1e-6
                    and max(v["preconditioner_comparison"]["field_relative_difference"].values())<1e-6
                    and max(v["predecessor_replay"]["field_relative_difference"].values())<1e-6,
                    "equivalent basis reproduces previous field solution")
            gains=v["gains"];pt=v["perturbation"]
            require(gains["displacement"]>gains["metric"] and
                    abs(v["original_coordinate_displacement_gain"]/gains["displacement"]-1)<1e-5
                    and abs(pt["input_norm"]-1)<1e-10 and pt["relative_error"]<1e-4 and pt["hard_residual"]<1e-7,
                    "coordinate-invariant output gain and RHS perturbation")
            require(v["decomposition_relative_error"]<1e-4 and v["hard_feasible_field_fit"]["hard_residual"]<1e-7,
                    "hard feasible field diagnostic and group correction")
            require(set(v["variants"])==tags and set(v["correction_decomposition"])==groups,"variant coverage")
            for tag in tags:
                w=v["variants"][tag];f=w["fit"];x=z[key+"_"+tag]
                require(x.shape==(n,) and f["rank"]==h["nullity"] and f["stationarity"]<1e-5
                        and w["hard_residual"]<1e-7 and w["outer_constraint"]<1e-7 and w["outer_DtN"]<1e-7,
                        "finite constrained residual variant")
                b=x[:K*p].reshape(K,p)+x[Q*p:].reshape(K,p)
                u=b.sum(axis=1);du=np.sum(b*(ell[:,None]+4*np.arange(p)[None,:]**2)/1.25,axis=1)
                require(np.linalg.norm(C@u)<1e-7 and np.linalg.norm(du-TH@(H.conj().T@u))<1e-7
                        and abs(np.linalg.norm(u)-w["outer_trace_norm"])<1e-8,"analytic raw endpoint identity")
            x=z[key+"_base"];xf=z[key+"_field_fit"]
            dd=sum((z[key+"_delta_"+g] for g in groups))
            require(np.linalg.norm(dd-(x-xf))/max(np.linalg.norm(x-xf),1e-30)<1e-4,
                    "raw residual decomposition")
            require(z[key+"_spectrum_field"].shape==z[key+"_spectrum_column"].shape==(h["nullity"],)
                    and np.all(z[key+"_spectrum_field"]>0) and np.all(z[key+"_spectrum_column"]>0),
                    "positive finite singular spectra")
            for name in ("column","field"):
                ss=z[key+"_spectrum_"+name]
                require(abs(ss[0]/ss[-1]/v[name+"_scaled"]["condition"]-1)<1e-10,"spectrum condition")
            require(np.linalg.norm(x-zp[key])/max(np.linalg.norm(zp[key]),1e-30)<.01,
                    "coefficient replay diagnostic")
            rb=read(d/f"readback_{kind}_p{p}.json")
            require(rb["identity"]==a["interpolation_identity"] and rb["kind"]==kind and rb["p"]==p
                    and rb["max_field_error_difference"]<1e-7 and rb["perturbation_gain_relative_difference"]<1e-5
                    and rb["correction_norm_difference"]<1e-7,
                    "independent actual field recovery")
            require(set(rb["third_strong"])==({"base","Euler_x10"} if p==8 else {"base"})
                    and all(w["first_jet_jump"]<1e-8 for w in rb["third_strong"].values()),"third grid strong checks")
    q=read(d/"controls.json")
    require(len(q["rows"])==3 and all(v["coordinate_agreement"]<1e-9 and v["gain_relative_error"]<1e-9
                and v["perturbation_relative_error"]<1e-6 for v in q["rows"])
            and q["row_weight_negative_control"]["difference"]>.1,"independent algebra controls")
    for kind in ("radial","angular"):
        v=read(d/f"matter_{kind}.json")
        require(v["kind"]==kind and v["identity"]==a["interpolation_identity"] and v["sample_count"]==114
                and len(v["checks"])==342 and max(q["velocity_identity_error"] for q in v["checks"])<1e-8
                and max(q["stress_split_error"] for q in v["checks"])<1e-7,"matter output identities")
    # This verifies the finite experiments, not spectral convergence, gauge classification or physical poles.


def verify_current_overlay(dag,state):
    """Supports scoped repairs and historical assessment."""
    if state.get("repair_round") == "AFTER_G26":
        expected = post_g26_overlay(dag)
        if "g23_development_evidence" in state:
            expected["g23_development_evidence"] = G23_DEVELOPMENT
        if "g21_blocker_evidence" in state:
            require("g23_development_evidence" in state, "missing prior research receipt")
            expected.update(g21_blocker_evidence=G21_CUBIC,
                            rotating_mode_spin_O3="PARTIAL_COWLING_AND_GR_BLOCKS",
                            rotating_mode_secondary_frequency=G21_FREQUENCY_DETAIL,
                            rotating_mode_spin_correction=G21_SPIN_DETAIL)
        if "g23_next_evidence" in state:
            require("g21_blocker_evidence" in state, "missing G21 follow-up")
            expected["g23_next_evidence"] = G23_NEXT
        if "g23_global_evidence" in state:
            require("g23_next_evidence" in state, "missing G23 local development")
            expected["g23_global_evidence"] = G23_GLOBAL
        if "g23_transmission_evidence" in state:
            require("g23_global_evidence" in state, "missing G23 finite-domain development")
            expected["g23_transmission_evidence"] = G23_TRANSMISSION
        if "g21_response_evidence" in state:
            require("g23_transmission_evidence" in state, "missing prior transmission evidence")
            expected["g21_response_evidence"] = G21_RESPONSE
        if "g23_darmois_evidence" in state:
            require("g23_transmission_evidence" in state, "missing shared-chart precursor")
            expected["g23_darmois_evidence"] = G23_DARMOIS
        if "g23_constraint_evidence" in state:
            require("g23_darmois_evidence" in state, "missing Darmois precursor")
            expected["g23_constraint_evidence"] = G23_CONSTRAINT
        if "g23_flux_evidence" in state:
            require("g23_constraint_evidence" in state, "missing subsidiary precursor")
            expected["g23_flux_evidence"] = G23_FLUX
        if "g23_tensor_cap_evidence" in state:
            require("g23_flux_evidence" in state, "missing flux precursor")
            expected["g23_tensor_cap_evidence"] = G23_TENSOR_CAP
        if "g23_coupled_dtn_evidence" in state:
            require("g23_tensor_cap_evidence" in state, "missing tensor cap precursor")
            expected["g23_coupled_dtn_evidence"] = G23_COUPLED_DTN
        if "g23_closure_evidence" in state:
            require("g23_coupled_dtn_evidence" in state, "missing coupled DtN precursor")
            expected["g23_closure_evidence"] = G23_CLOSURE
        if "g23_center_evidence" in state:
            require("g23_closure_evidence" in state, "missing constraint closure precursor")
            expected["g23_center_evidence"] = G23_CENTER
        if "g23_regular_background_evidence" in state:
            require("g23_center_evidence" in state, "missing center precursor")
            expected["g23_regular_background_evidence"] = G23_REGULAR_BACKGROUND
        if "g23_physical_radius_evidence" in state:
            require("g23_regular_background_evidence" in state, "missing regular background precursor")
            expected["g23_physical_radius_evidence"] = G23_PHYSICAL_RADIUS
        if "g23_nonpoly_evidence" in state:
            require("g23_physical_radius_evidence" in state, "missing physical radius precursor")
            expected["g23_nonpoly_evidence"] = G23_NONPOLY
        if "g23_stability_evidence" in state:
            require("g23_nonpoly_evidence" in state, "missing nonpolynomial precursor")
            expected["g23_stability_evidence"] = G23_STABILITY
        require(state == expected, "post-G26 overlay mismatch")
        return state
    if state.get("superfluid_execution"):
        require(state == g26_overlay(dag), "G26 overlay mismatch")
        return state
    if state.get("repair_epoch") == "20261202_partial_followup":
        require(state == partial_followup_overlay(dag), "follow-up overlay changes unverified state")
        return state
    if state.get("repair_epoch")=="20261202_partial_nodes":
        require(state==blocker_repair_overlay(dag),"repair overlay invents status or readiness")
        return state
    if state["nodes"].get("G25")=="PARTIAL_SCOPED":
        require(state==g25_partial_overlay(dag),"G25 overlay invents status, claim or dependency readiness")
        return state
    if state["nodes"].get("G22")=="PARTIAL_SCOPED":
        require(state==g22_partial_overlay(dag),"G22 overlay invents status, claim or dependency readiness")
        return state
    if state["nodes"].get("G21")=="PARTIAL_SCOPED":
        require(state==g21_partial_overlay(dag),"G21 overlay invents status, claim or dependency readiness")
        return state
    if state["nodes"].get("G20")=="PASS_SCOPED":
        require(state==g20_completed_overlay(dag),"G20 overlay invents status, claim or dependency readiness")
        return state
    if state["nodes"].get("G19")=="PARTIAL_SCOPED":
        require(state==g19_partial_overlay(dag),"G19 overlay invents status, claim or dependency readiness")
        return state
    if state["nodes"].get("G18")=="PASS_SCOPED":
        require(state==g18_completed_overlay(dag),"G18 overlay invents status, claim or dependency readiness")
        return state
    if state["nodes"].get("G17")=="PASS_SCOPED":
        require(state==g17_completed_overlay(dag),"G17 overlay invents status, claim or dependency readiness")
        return state
    if state["nodes"].get("G16")=="PASS_SCOPED":
        require(state==g16_completed_overlay(dag),"G16 overlay invents status, claim or dependency readiness")
        return state
    if state["nodes"].get("G15")=="PASS_SCOPED":
        require(state==g15_completed_overlay(dag),"G15 overlay invents status, claim or dependency readiness")
        return state
    if state["nodes"].get("G14")=="PASS_SCOPED":
        require(state==g14_completed_overlay(dag),"G14 overlay invents status, claim or dependency readiness")
        return state
    if state["nodes"].get("G13")=="PASS_SCOPED":
        require(state==g13_completed_overlay(dag),"G13 overlay invents status, claim or dependency readiness")
        return state
    if state["nodes"].get("G12")=="PASS_SCOPED":
        require(state==g12_completed_overlay(dag),"G12 overlay invents status, claim or dependency readiness")
        return state
    if state["nodes"].get("G11")=="PASS_SCOPED":
        require(state==g11_completed_overlay(dag),"G11 overlay invents status, claim or dependency readiness")
        return state
    if state["nodes"].get("G10")=="PASS_SCOPED":
        require(state==g10_completed_overlay(dag),"G10 overlay invents status, claim or dependency readiness")
        return state
    if state["nodes"].get("G09")=="PASS_SCOPED":
        require(state==g09_completed_overlay(dag),"G09 overlay invents status, claim or dependency readiness")
        return state
    if state["nodes"].get("G08")=="PASS_SCOPED":
        require(state==g08_completed_overlay(dag),"G08 overlay invents status, claim or dependency readiness")
        return state
    if state["nodes"].get("G07")=="PASS_SCOPED":
        require(state==g07_completed_overlay(dag),"G07 overlay invents status, claim or dependency readiness")
        return state
    if state["nodes"].get("G06")=="PASS_SCOPED":
        require(state==g06_completed_overlay(dag),"G06 overlay invents status, claim or dependency readiness")
        return state
    if state["nodes"].get("G05")=="PASS_SCOPED":
        require(state==g05_completed_overlay(dag),"G05 overlay invents status, claim or dependency readiness")
        return state
    if state["nodes"].get("G04")=="PASS_SCOPED":
        require(state==g04_completed_overlay(dag),"G04 overlay invents status, claim or dependency readiness")
        return state
    if state["nodes"].get("G03")=="PASS_SCOPED":
        require(state==g03_completed_overlay(dag),"G03 overlay invents status, claim or dependency readiness")
        return state
    if state["nodes"].get("G02")=="PASS_SCOPED":
        require(state==g02_completed_overlay(dag),"G02 overlay invents status, claim or dependency readiness")
        return state
    if state["nodes"].get("G02")=="BLOCKED_RESOURCE":
        require(state==g02_resource_blocked_overlay(dag),"G02 checkpoint invents status, claim or dependency readiness")
        return state
    if state["nodes"].get("G01")=="PASS_SCOPED":
        require(state==g01_overlay(dag,True),"G01 overlay invents status, claim or dependency readiness")
        return state
    return verify_g00_overlay(dag,state)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=ROOT)
    p.add_argument("--live",action="store_true",help="also compare unchanged Cowling runtime bytes (G00 only)")
    p.add_argument("--next",action="store_true",help="read current execution/resume node, not proposal")
    p.add_argument("--output",type=Path)
    a=p.parse_args();plan=verify_plan(a.root);baseline=verify_baseline(a.root,live=a.live)
    dag=read(a.root/"specs/full_gr/dag_lock.json")
    state=verify_current_overlay(dag,read(a.root/"specs/full_gr/dag_status.json"))
    followup = state.get("repair_epoch") == "20261202_partial_followup"
    if followup:
        verify_followup_evidence(a.root, partial_followup_overlay(dag))
    superfluid = bool(state.get("superfluid_execution"))
    if superfluid:
        verify_g26_evidence(a.root, g26_overlay(dag))
    after_g26 = state.get("repair_round") == "AFTER_G26"
    if after_g26:
        verify_post_g26(a.root,state)
    status=("POST_G26_BLOCKER_RESEARCH" if after_g26 else "G26_PARTIAL_SCOPED_SUPERFLUID" if superfluid else "SCOPED_PARTIAL_FOLLOWUP_G19_G21_G25" if followup else "SCOPED_BLOCKER_REPAIR_G22_COMPLETE" if state.get("repair_epoch") else "G25_PARTIAL_SCOPED_ELASTIC_AXIAL" if state["nodes"]["G25"]=="PARTIAL_SCOPED"
            else "G22_PARTIAL_SCOPED_AXISYMMETRIC_EQUILIBRIUM" if state["nodes"]["G22"]=="PARTIAL_SCOPED"
            else "G21_PARTIAL_SCOPED_INERTIAL_HYBRIDS" if state["nodes"]["G21"]=="PARTIAL_SCOPED"
            else "PASS_G20_SLOW_ROTATION_BACKGROUND_SCOPED" if state["nodes"]["G20"]=="PASS_SCOPED"
            else "G19_PARTIAL_SCOPED_LOCAL_CANDIDATE" if state["nodes"]["G19"]=="PARTIAL_SCOPED"
            else "PASS_G18_FINITE_CAMPAIGN_SCOPED" if state["nodes"]["G18"]=="PASS_SCOPED"
            else "PASS_G17_PUBLIC_CONTRACT_SCOPED" if state["nodes"]["G17"]=="PASS_SCOPED"
            else "PASS_G16_ERROR_BUDGET_SCOPED" if state["nodes"]["G16"]=="PASS_SCOPED"
            else "PASS_G15_TIME_DOMAIN_RESPONSE_SCOPED" if state["nodes"]["G15"]=="PASS_SCOPED"
            else "PASS_G14_BENCHMARK_ORACLES_SCOPED" if state["nodes"]["G14"]=="PASS_SCOPED"
            else "PASS_G13_MODE_IDENTITY_SCOPED" if state["nodes"]["G13"]=="PASS_SCOPED"
            else "PASS_G12_CONDITIONING_SCOPED" if state["nodes"]["G12"]=="PASS_SCOPED"
            else "PASS_G11_COMPLEX_SPECTRUM_SCOPED" if state["nodes"]["G11"]=="PASS_SCOPED"
            else "PASS_G10_OUTGOING_EXTERIOR_SCOPED" if state["nodes"]["G10"]=="PASS_SCOPED"
            else "PASS_G09_IDEAL_JUNCTION_SCOPED" if state["nodes"]["G09"]=="PASS_SCOPED"
            else "PASS_G08_AXIAL_OPERATOR_SCOPED" if state["nodes"]["G08"]=="PASS_SCOPED"
            else "PASS_G07_POLAR_OPERATOR_SCOPED" if state["nodes"]["G07"]=="PASS_SCOPED"
            else "PASS_G06_DIPOLE_SCOPED" if state["nodes"]["G06"]=="PASS_SCOPED"
            else "PASS_G05_RADIAL_SCOPED" if state["nodes"]["G05"]=="PASS_SCOPED"
            else "PASS_G04_LINEARIZED_CONTRACT" if state["nodes"]["G04"]=="PASS_SCOPED"
            else "PASS_G03_BACKGROUND" if state["nodes"]["G03"]=="PASS_SCOPED"
            else "PASS_G02_CONTRACT" if state["nodes"]["G02"]=="PASS_SCOPED"
            else "VERIFIED_G02_RESOURCE_BLOCKED_CHECKPOINT" if state["nodes"]["G02"]=="BLOCKED_RESOURCE"
            else "PASS_G01_CONTRACT" if state["nodes"]["G01"]=="PASS_SCOPED" else "PASS_G00_CONTRACT")
    res=dict(status=status,plan=plan,baseline=baseline,overlay=state,
        scope=("G19 installed 14 of 16 mandatory scoped rows. G21, G25 and G26 discrepancies retained with refined computations. No ready DAG successor." if after_g26 else "Synthetic coupled polar poles, thermal interface limits and branch tracking. Nine published model-A frequencies compared, eight nominal targets missed. No ready successor." if superfluid else "G19 installed claims and interface windows; G21 reference discrepancy; G25 weak-shear recovery and reconstructed crust splice. All three nodes remain partial." if followup else "G22 finite-model independent LORENE and Hartle coefficient comparison; G19/G21/G25 partial repairs, no full release" if state.get("repair_epoch") else "G25 actual relaxed-shell axial full-GR local candidates, polar Cowling and approximate A1(a) probe; exact DH, full-GR polar and cumulative budget unresolved" if state["nodes"]["G25"]=="PARTIAL_SCOPED" else "G22 actual external KEH equilibrium packets and finite parity derivative/virial/j-law checks; independent full-GR sequence and Hartle truncation unresolved" if state["nodes"]["G22"]=="PARTIAL_SCOPED" else "G21 actual leading-order near-zone hybrid candidates; r reference target met, secondary missed, same-model profiles and O3/radiative comparison unresolved; G19 partial retained" if state["nodes"]["G21"]=="PARTIAL_SCOPED" else "G20 smooth fixed-central-density Hartle O2 background and finite residual/weak-field tests; no 2D spin accuracy certification or coupled modes; G19 partial preserved" if state["nodes"]["G20"]=="PASS_SCOPED" else "G19 partial scoped release assessment; local fresh extracted candidate reproduced, 7 mandatory claims admitted and 9 withheld; no universal or public release; G20 independent next node" if state["nodes"]["G19"]=="PARTIAL_SCOPED" else "structural/source and execution-state verification; G18 fixed finite installed campaign, actual reference matches and unresolved/negative dispositions, repaired scorer, no clean speedup or full accuracy certification" if state["nodes"]["G18"]=="PASS_SCOPED" else "structural/source and execution-state verification; G17 installed local public API and case-level restart, unsupported models and prior accuracy blockers retained" if state["nodes"]["G17"]=="PASS_SCOPED" else "structural/source and execution-state verification; G16 finite componentwise budgets; two KR3 local empirical Re/Im decisions, low-g/high-p damping and n8 FE target unresolved, no general accuracy or release certification" if state["nodes"]["G16"]=="PASS_SCOPED" else "structural/source and execution-state verification; G15 smooth KR3 axial complex response, polar real response, constraints and finite tail; weak damping and general IVP unresolved" if state["nodes"]["G15"]=="PASS_SCOPED" else "structural/source and execution-state verification; G14 finite sector references, published A19/A20 discrepancy and source/family blockers retained; no general certification" if state["nodes"]["G14"]=="PASS_SCOPED" else "structural/source and execution-state verification; G13 five local profile branches, broad axial w family and radial n8 receipt, polar labels unresolved; no new root counts or global identity" if state["nodes"]["G13"]=="PASS_SCOPED" else "structural/source and execution-state verification; G12 scoped smooth V chart, local high frequency and radial n8 conditioning, empirical damping and unresolved high polar candidate; no new count or family identity" if state["nodes"]["G12"]=="PASS_SCOPED" else "structural/source and execution-state verification; G11 two small off-cut smooth-star ell=2 polar/axial windows counted numerically; no global spectrum or on-cut prescription" if state["nodes"]["G11"]=="PASS_SCOPED" else "structural/source and execution-state verification; G10 fixed-frequency dual-method Schwarzschild outgoing exterior and chart pole; no stellar complex roots, no on-cut prescription" if state["nodes"]["G10"]=="PASS_SCOPED" else "structural/source and execution-state verification; G09 ideal sheet-free interfaces, layered polar interior and scoped radial roots; finite-rate and shell input blocked, no interface polar QNM spectrum" if state["nodes"]["G09"]=="PASS_SCOPED" else "structural/source and execution-state verification; G08 finite-frequency axial and stationary source operator executed; no outgoing axial QNM spectrum or global stationary rank" if state["nodes"]["G08"]=="PASS_SCOPED" else "structural/source and execution-state verification; G07 fixed-frequency polar interior and master handoff executed; no outgoing polar QNM spectrum, low-frequency conditioning unresolved" if state["nodes"]["G07"]=="PASS_SCOPED" else "structural/source and execution-state verification; G05 smooth radial and G06 exceptional dipole spectra and stationary-current fixtures executed; global null-space unresolved" if state["nodes"]["G06"]=="PASS_SCOPED" else "structural/source and execution-state verification; G05 scoped smooth radial spectrum executed; no other spectrum certified" if state["nodes"]["G05"]=="PASS_SCOPED" else "structural/source/convention, material, G03 background and G04 local linearized operator execution-state verification; stellar perturbation spectrum not executed"))
    if "g23_development_evidence" in state:
        verify_g23_development(a.root, state)
        res.update(status="G23_DEVELOPMENT_BLOCKED_ON_G21",
                   scope="Spherical poles, rotating fixed-metric fluid, real exterior and stationary tangent; rapid coupled complex spectrum open.")
    if "g21_blocker_evidence" in state:
        verify_g21_cubic(a.root, state)
        res.update(status="G21_REFERENCE_AND_CUBIC_PARTIAL",
                   scope="Reference profile inconsistency, finite-spin fixed-metric frequencies and partial GR responses. The secondary reference and total cubic GR coefficient remain open.")
    if "g23_next_evidence" in state:
        verify_g23_next(a.root, state)
        res.update(status="G23_LOCAL_COUPLED_OPERATOR_AND_MODE_DEVELOPMENT",
                   scope="Coupled local Einstein-fluid and exterior tensor QEP blocks, finite annulus polar Lorenz fields, and rotating Cowling mode comparisons. G21 dependency and global rapid GR spectrum remain open.")
    if "g23_global_evidence" in state:
        verify_g23_global(a.root, state)
        res.update(status="G23_FINITE_REGION_ASSEMBLY_AND_JUNCTION_DEVELOPMENT",
                   scope="Finite interior descriptor and exterior tensor regions, moving oblate junction controls, spherical polar gauge matching and partial G21 baryon cubic response. Global rotating-star poles remain open.")
    if "g23_transmission_evidence" in state:
        verify_g23_transmission(a.root, state)
        res.update(status="G23_FLUID_VACUUM_TRANSMISSION_DEVELOPMENT",
                   scope="Coupled manufactured fluid-vacuum transmission across the actual oblate surface, junction and gauge rank, scalar radiation controls and a G21 quadrupole partial derivative. Formal dependency and rotating complex poles remain open.")
    if "g21_response_evidence" in state:
        verify_g21_response(a.root, state)
        res.update(status="G21_CONSERVED_FREQUENCY_AND_FINITE_COMPACTNESS_RESPONSE",
                   scope="Independent leading hybrid spectrum, source-figure inversion, joint fluid, driven scalar and vacuum responses, Newtonian Euler-Poisson control. Frozen secondary target and total finite-compactness GR cubic coefficient remain open.")
    if "g23_darmois_evidence" in state:
        verify_g23_darmois(a.root, state)
        res.update(status="G23_DARMOIS_LORENZ_TRANSMISSION_DEVELOPMENT",
                   scope="Finite forced fluid-vacuum transmission with explicit Darmois and Lorenz rows and distinct surface charts. G21 dependency and global rotating poles remain open.")
    if "g23_constraint_evidence" in state:
        verify_g23_constraint(a.root, state)
        res.update(status="G23_SUBSIDIARY_CONSTRAINT_TRANSMISSION_DEVELOPMENT",
                   scope="Off-shell Bianchi and finite Lorenz constraint flux diagnostics; G21 dependency, free modes and full outgoing tensor problem remain open.")
    if "g23_flux_evidence" in state:
        verify_g23_flux(a.root, state)
        res.update(status="G23_COUPLED_FLUX_RECONSTRUCTION_DEVELOPMENT",
                   scope="Coupled metric-fluid flux reconstruction, matched manufactured second jet and compatible derivative checks. G21 dependency, homogeneous global constraint closure and rotating poles remain open.")
    if "g23_tensor_cap_evidence" in state:
        verify_g23_tensor_cap(a.root, state)
        res.update(status="G23_CONSTRAINT_COMPATIBLE_TENSOR_EXTERIOR_DEVELOPMENT",
                   scope="Finite tensor harmonic exterior, exact flat outgoing map, actual curved projected gauge correction and off-grid residuals; G21 dependency and true curved radiation/global poles remain open.")
    if "g23_coupled_dtn_evidence" in state:
        verify_g23_coupled_dtn(a.root, state)
        res.update(status="G23_RESTRICTED_DTN_COUPLING_DEVELOPMENT",
                   scope="Finite full-meridian 13/10-field collar/gap coupling verified algebraically, physical flux and strong residual unresolved; G21 and global rotating modes remain blocked.")
    if "g23_closure_evidence" in state:
        verify_g23_closure(a.root, state)
        res.update(status="G23_SUBSIDIARY_COMPATIBLE_COLLAR_DEVELOPMENT",
                   scope="Finite projected gauge and flux closure, spherical forced control and fixed-inner ablation; full physical closure, central regularity, curved outgoing radiation and G21 remain unresolved.")
    if "g23_center_evidence" in state:
        verify_g23_center(a.root, state)
        res.update(status="G23_CENTER_REGULAR_TRACE_DEVELOPMENT",
                   scope="Center-regular finite core, condensed Cauchy map, spherical cut and equator interpolation diagnostic. Full BU8 physical closure, curved radiation and G21 remain unresolved.")
    if "g23_regular_background_evidence" in state:
        verify_g23_regular_background(a.root,state)
        res.update(status="G23_REGULAR_BACKGROUND_DEVELOPMENT",
                   scope="Versioned parity/center regular interpolation, equilibrium and derivative checks, same-identity tensor exterior and center MMS; axis equilibrium residual, full BU8 closure, curved radiation and G21 unresolved.")
    if "g23_physical_radius_evidence" in state:
        verify_g23_physical_radius(a.root,state)
        res.update(status="G23_PHYSICAL_RADIUS_MMS_DEVELOPMENT",
                   scope="Unified regular physical-radius matter trial space, C1 vacuum enrichment, same-identity tensor DtN and five forced polynomial controls; general convergence, equilibrium axis residual, curved radiation and G21 unresolved.")
    if "g23_nonpoly_evidence" in state:
        verify_g23_nonpoly(a.root,state)
        res.update(status="G23_NONPOLYNOMIAL_CONVERGENCE_DEVELOPMENT",
                   scope="Fixed-target nonpolynomial BU8 radial/angular refinement with direct source readback; residual and displacement conditioning limitations, curved radiation and G21 unresolved.")
    if "g23_stability_evidence" in state:
        verify_g23_stability(a.root,state)
        res.update(status="G23_FIELD_STABILITY_DEVELOPMENT",
                   scope="Fixed-target field-normalized conditioning, output gains, residual-block variants and matter readback; general fluid convergence, curved radiation and G21 unresolved.")
    if a.output:a.output.write_text(json.dumps(res,ensure_ascii=False,indent=2)+"\n")
    print(state["next_node"] if a.next else json.dumps(res,ensure_ascii=False,indent=2))
if __name__=="__main__":main()
