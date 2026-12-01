"""G19 release evidence admission. No implicit promotion of predecessor claims."""
from dataclasses import dataclass,asdict
import hashlib,json
from pathlib import Path

AXES=("operator","boundary","independent_reference","accuracy","installed")
class ReleaseError(ValueError):pass
def need(ok,msg):
    if not ok:raise ReleaseError(msg)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):return json.loads(Path(p).read_text())
def write(p,obj):Path(p).write_text(json.dumps(obj,indent=2,ensure_ascii=False,allow_nan=False)+"\n")

@dataclass(frozen=True)
class ReleaseClaim:
    id:str
    capability:str
    mandatory:bool
    scope:str
    mandatory_evidence:dict
    accuracy_envelope:dict
    status:str
    def __post_init__(self):
        need(set(self.mandatory_evidence)==set(AXES),"all evidence axes required")
        for k,v in self.mandatory_evidence.items():
            need(v["status"] in ("VERIFIED","MISSING","FAILED","PARTIAL","NOT_APPLICABLE"),"evidence status")
            need(bool(v["reason"]),"reason required")
            if v["status"] in ("VERIFIED","NOT_APPLICABLE"):
                need(bool(v.get("evidence")),"evidence path/locator required")
            if v["status"]=="NOT_APPLICABLE":
                need(k=="accuracy" and self.accuracy_envelope.get("kind")=="disposition_only","no N/A escape for required evidence")
        admitted=all(x["status"] in ("VERIFIED","NOT_APPLICABLE") for x in self.mandatory_evidence.values())
        need(self.status==("ADMITTED_SCOPED" if admitted else "WITHHELD"),"claim promotion without all evidence")
        if self.accuracy_envelope.get("kind")=="frequency":
            need(self.accuracy_envelope.get("integrated_bound") is False,"empirical only")
            if admitted:need(self.accuracy_envelope.get("unknown_required") is False,"unknown accuracy component")

@dataclass(frozen=True)
class ReproductionPacket:
    source:dict
    input:dict
    build:dict
    commands:list
    claims:list
    known_failures:list
    release:str
    redistribution:str
    def __post_init__(self):
        need(self.redistribution=="BLOCKED_LICENSE_CLEARANCE","public release not authorized")
        need(len({c["id"] for c in self.claims})==len(self.claims),"duplicate claim")
        need(self.release==decide(self.claims),"incorrect overall status")

def decide(claims):
    need(bool(claims),"empty release")
    cs=[ReleaseClaim(**c) for c in claims]
    mandatory=[c for c in cs if c.mandatory];need(bool(mandatory),"mandatory claims absent")
    return "READY_SCOPED_LOCAL" if all(c.status=="ADMITTED_SCOPED" for c in mandatory) else "PARTIAL_SCOPED"

def check_sources(root,entries):
    root=Path(root).resolve()
    for e in entries:
        p=root/e["path"]
        need(p.is_file() and p.resolve().is_relative_to(root) and sha(p)==e["sha256"],"source mismatch: "+e["path"])

def check_packet(root):
    root=Path(root).resolve();m=read(root/"payload_manifest.json")
    need(m["schema"]=="ns_cowling.full_gr.G19.payload.v1","packet schema")
    files=m["files"];actual={}
    for p in root.rglob("*"):
        need(not p.is_symlink(),"packet symlink")
        if p.is_file() and p!=root/"payload_manifest.json":
            actual[str(p.relative_to(root))]={"sha256":sha(p),"size":p.stat().st_size}
    need(actual==files,"payload members/hash mismatch")
    return m
if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser();p.add_argument("root");a=p.parse_args()
    m=check_packet(a.root);print("PACKET_VERIFIED",len(m["files"]))
