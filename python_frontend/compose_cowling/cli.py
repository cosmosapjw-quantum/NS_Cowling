from __future__ import annotations
import argparse
import csv
import json
from pathlib import Path
from compose_eos.native import project_root as _package_source_root
from collections import Counter
from .adapter import build_adapter_csv, sha256, adapter_artifact
from compose_eos.artifact import admit_large,atomic_json,upstream_key
from .intake import prepare_from_matched
from .direct_barotrope import audit_directory

def verify_spectrum(release: Path) -> dict:
    summary = release / "data" / "spectrum_summary_234.csv"
    rows = list(csv.DictReader(summary.open(newline="", encoding="utf-8")))
    if len(rows) != 234:
        raise ValueError(f"expected 234 spectrum rows, found {len(rows)}")
    names = [r["name"] for r in rows]
    if len(set(names)) != 234:
        raise ValueError("spectrum EOS keys are not unique")
    cores = Counter(r["core"] for r in rows)
    if cores != Counter({"BBB_BHF2":78,"RG_SLY4":78,"GM_GM1":78}):
        raise ValueError(f"unexpected core cohort: {dict(cores)}")
    for r in rows:
        if r["mode_status"] != "VALID" or r["projected_native_cell_audit"] != "PASS":
            raise ValueError(f"{r['name']}: mode or native-cell audit is not valid")
        nodes = tuple(int(r[k]) for k in ("f_inner_W_nodes","f_inner_V_nodes","p1_inner_W_nodes","p1_inner_V_nodes"))
        if nodes != (0,0,1,1):
            raise ValueError(f"{r['name']}: wrong f/p1 node identity: {nodes}")
        if float(r["f_hz"]) <= 0 or float(r["p1_hz"]) <= 0:
            raise ValueError(f"{r['name']}: nonpositive eigenfrequency")
    return {"status":"PASS","rows":len(rows),"core_counts":dict(cores),"recomputed_modes":0,
            "meaning":"Existing completed spectrum reused; this command does not integrate any mode."}

def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description="Reproducible joined-EOS to relativistic-Cowling workflow")
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("prepare", help="read successful matched CompOSE tables with the bundled EOS generator")
    p.add_argument("--matched-root", type=Path, required=True)
    p.add_argument("--classifier", type=Path, required=True)
    p.add_argument("--output-dir", type=Path, required=True)
    p.add_argument("--references-only",action="store_true",default=True,help="Default: write manifest references")
    p.add_argument("--materialize",dest="references_only",action="store_false",help="Explicit compatibility CSV export")
    p.add_argument("--generator-package", type=Path, default=Path(__file__).resolve().parents[2]/"eos_generator"/"compose_eos_pkg")
    a = sub.add_parser("build-adapters", help="build the optional legacy q-linear Hermite solver representation")
    a.add_argument("--prepared-dir", type=Path, required=True)
    a.add_argument("--output-dir", type=Path, required=True)
    a.add_argument("--no-pav-repair", action="store_true")
    a.add_argument("--references-only",action="store_true",default=True,help="Default: write adapter references")
    a.add_argument("--materialize",dest="references_only",action="store_false",help="Explicit compatibility CSV export")
    d = sub.add_parser("audit-direct", help="audit original P-epsilon EOS knots with the default no-rewrite barotrope")
    d.add_argument("--source-dir", type=Path, default=_package_source_root()/"data"/"eos_original_normalized")
    d.add_argument("--output-dir", type=Path, required=True)
    v = sub.add_parser("verify-existing", help="verify and reuse saved f/p1 results without rerunning")
    v.add_argument("--release", type=Path, default=_package_source_root()/"oscillation_release_v1")
    run = sub.add_parser("run", help="execute a versioned native Cowling request")
    run.add_argument("--config", type=Path, required=True)
    run.add_argument("--output-dir", type=Path, required=True)
    run.add_argument("--source-receipt", type=Path)
    resume = sub.add_parser("resume", help="resume only identity-matched committed cases")
    resume.add_argument("--run-dir", type=Path, required=True)
    resume.add_argument("--config", type=Path, help="explicit replacement config, prior generations retained")
    resume.add_argument("--source-receipt", type=Path)
    args = parser.parse_args(argv)
    if args.command in ("run","resume"):
        from .run_contract import run_file, resume_run
        try:
            result = run_file(args.config,output_dir=args.output_dir,source_receipt=args.source_receipt) if args.command=="run" else resume_run(args.run_dir,config=args.config,source_receipt=args.source_receipt)
        except (OSError,ValueError,TypeError) as exc:
            print(json.dumps({"status":"error","exit_code":2,"reason":str(exc)},allow_nan=False))
            return 2
        print(json.dumps(result,indent=2,allow_nan=False))
        return result["exit_code"]
    if args.command == "prepare":
        result = prepare_from_matched(args.matched_root,args.classifier,args.output_dir,args.generator_package,references_only=args.references_only)
        print(json.dumps({"counts":result["counts"],"prepared":len(result["entries"])},indent=2))
    elif args.command == "build-adapters":
        args.output_dir.mkdir(parents=True,exist_ok=True)
        receipts = []
        sources=[(p.name,p) for p in sorted(args.prepared_dir.glob("*.csv"))]
        manifest_path=args.prepared_dir/"prepared_eos_manifest.json"
        if manifest_path.is_file():
            sources=[]
            for entry in json.loads(manifest_path.read_text())["entries"]:
                name=entry["directory"]+".csv"
                if Path(name).name!=name:
                    raise ValueError("Invalid logical table name")
                path=Path(entry["table_path"]) if "table_path" in entry else args.prepared_dir/name
                ref=entry.get("normalized_ref")
                if ref and (sha256(path)!=ref["sha256"] or upstream_key(path)!=ref["key"]):
                    raise ValueError("Invalid normalized reference")
                sources.append((name,path))
        estimated=sum(p.stat().st_size for _,p in sources)*3
        if estimated>=64*1024**2:admit_large(estimated)
        for logical_name,source in sources:
            if source.name in {"spectrum_summary_234.csv"}:
                continue
            target = args.output_dir/logical_name
            if args.references_only:
                a=adapter_artifact(source,enforce_monotone_q=not args.no_pav_repair)
                receipt=json.loads((a.path/"adapter.adapter.json").read_text())
                receipt.update(source_path=str(source),adapter_path=str(a.path/"adapter.csv"),artifact=a.ref("adapter.csv"))
                receipt["logical_name"]=logical_name
                receipts.append(receipt)
            else:
                receipts.append(build_adapter_csv(source,target,enforce_monotone_q=not args.no_pav_repair))
        manifest = {"schema":"compose-cowling-adapter-manifest-v1","n_adapters":len(receipts),"receipts":receipts}
        atomic_json(args.output_dir/"adapter_manifest.json",manifest)
        print(json.dumps({"n_adapters":len(receipts),"pooled_knots":sum(x["metrics"]["pav_pooled_knots"] for x in receipts)},indent=2))
    elif args.command == "audit-direct":
        manifest = audit_directory(args.source_dir,args.output_dir)
        print(json.dumps({"n_tables":manifest["n_tables"],"all_admissible":manifest["all_admissible"],
                          "source_tables_modified":manifest["source_tables_modified"]},indent=2))
    else:
        print(json.dumps(verify_spectrum(args.release),indent=2))
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
