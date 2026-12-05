#!/usr/bin/env python3
"""Verify the original N00 source lock against an actual C20 checkout.
Source verification and runtime availability are distinct, not a solver certification.
"""
import argparse, hashlib, io, json, platform, shutil, subprocess, sys, zipfile
from pathlib import Path

LOCK_SHA="0aa7bb02df8cd4cf8e445de77f31f6970530e194fd6b39f5ed374cb984ecda62"
DAG_SHA="c1e4d82e987661057c08dfec597a47f3a2fbb63d71fc91700be6e3405c388e53"
PLAN_SHA="e113262474579c1700bcb5307561c69dbf1111b8fe95b710403cef19d345d312"
def sha(b): return hashlib.sha256(b).hexdigest()
def blob(b): return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
def git(root,*args): return subprocess.check_output(["git","-C",str(root),*args],timeout=30).decode().strip()
def require(c,msg):
    if not c: raise ValueError(msg)
def archive_check(path,spec):
    raw=path.read_bytes()
    require(len(raw)==spec["bytes"] and sha(raw)==spec["sha256"] and blob(raw)==spec["git_blob"],"source archive byte mismatch")
    with zipfile.ZipFile(io.BytesIO(raw)) as outer:
        with zipfile.ZipFile(io.BytesIO(outer.read(spec["nested_member"]))) as inner:
            records=[]
            for c in spec["contracts"]:
                b=inner.read(c["member"])
                require(len(b)==c["bytes"] and sha(b)==c["sha256"],"nested contract byte mismatch")
                d=json.loads(b)
                records.append(dict(c,top_level_keys=sorted(d)))
    return {"sha256":sha(raw),"git_blob":blob(raw),"bytes":len(raw),"contracts":records}
def check(root,lock,expected_commit):
    base=lock["baseline"]
    require(expected_commit==base["commit"],"requested commit differs from immutable baseline")
    head=git(root,"rev-parse","HEAD")
    # A later evidence-only commit is allowed iff all locked source inputs and baseline ancestry still match.
    require(git(root,"merge-base",head,base["commit"])==base["commit"],"checkout does not descend from C20")
    require(git(root,"rev-parse",base["commit"]+"^{tree}")==base["tree"],"baseline tree mismatch")
    rows=[]
    critical={x["path"]:x["sha256"] for x in lock["critical_files"]}
    for entry in lock["source_inputs"]:
        p=root/entry["path"]
        raw=p.read_bytes()
        require(blob(raw)==entry["git_blob"],"source blob mismatch: "+entry["path"])
        if entry["path"] in critical: require(sha(raw)==critical[entry["path"]],"critical SHA256 mismatch: "+entry["path"])
        rows.append(dict(entry,sha256=sha(raw),bytes=len(raw)))
    a=archive_check(root/lock["archive"]["path"],lock["archive"])
    return {"checkout_commit":head,"checkout_tree":git(root,"rev-parse","HEAD^{tree}"),"branch":git(root,"branch","--show-current"),"baseline":base,"source_inputs":rows,"archive":a}
def native_env(compiler):
    import numpy, scipy, pytest
    version=lambda p:subprocess.check_output([p,"--version"],text=True,timeout=15).splitlines()[0]
    path=shutil.which(compiler)
    return {"python":sys.version,"numpy":numpy.__version__,"scipy":scipy.__version__,"pytest":pytest.__version__,
        "platform":platform.platform(),"compiler_path":path,"compiler_version":version(path) if path else None,
        "native_precondition":"PRESENT_NOT_LINK_VERIFIED" if path else "BLOCKED_ENV"}
def main():
    p=argparse.ArgumentParser()
    p.add_argument("--repo",type=Path,required=True)
    p.add_argument("--lock",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--expected-commit",default="e51dadd132125f0c5389da8c92c50b84eeb524e8")
    p.add_argument("--compiler",default="gfortran")
    p.add_argument("--require-native",action="store_true")
    args=p.parse_args()
    receipt={"schema":"ns_cowling.n00.preflight.v1","science_validation":"NOT_EVALUATED_BY_PREFLIGHT"}
    status=0
    try:
        b=args.lock.read_bytes(); require(sha(b)==LOCK_SHA,"original source lock hash mismatch")
        receipt["source_lock_sha256"]=sha(b)
        receipt["manifest"]=check(args.repo.resolve(),json.loads(b),args.expected_commit)
        receipt["source_status"]="MATCH"
    except (ValueError,OSError,subprocess.SubprocessError,KeyError,zipfile.BadZipFile) as e:
        receipt.update(source_status="SOURCE_MISMATCH",error=str(e)); status=2
    if status==0:
        try: receipt["environment"]=native_env(args.compiler)
        except (ImportError,OSError,subprocess.SubprocessError) as e:
            receipt["environment"]={"native_precondition":"BLOCKED_ENV","error":str(e)}
        if args.require_native and receipt["environment"]["native_precondition"]=="BLOCKED_ENV":status=3
    receipt["exit_code"]=status
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    print("N00_PREFLIGHT",receipt["source_status"],receipt.get("environment",{}).get("native_precondition"),status)
    return status
if __name__=="__main__": sys.exit(main())
