"""Verify the exact immutable extracted candidate before installing."""
import hashlib,json,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parent
def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def verify(root=ROOT):
    m=json.loads((root/"payload_manifest.json").read_text())
    files=m["files"]
    for n,v in files.items():
        p=root/n
        if p.is_symlink() or not p.is_file() or p.stat().st_size!=v["bytes"] or sha(p)!=v["sha256"]:
            raise ValueError("candidate byte mismatch "+n)
    return m
if __name__=="__main__":
    m=verify();print("PAYLOAD_VERIFIED",len(m["files"]),m["source_commit"])
