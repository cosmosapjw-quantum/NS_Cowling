"""Atomic local receipts adapted from oscillation_source/tools/atomic_io.py.

Packaged frontend copy of the original unique-temp/fsync/replace protocol.
Additionally reject exponent overflow and fsync the parent directory.
"""
import hashlib,json,math,os
from pathlib import Path
from uuid import uuid4

def digest(path):
    h=hashlib.sha256()
    with Path(path).open("rb") as f:
        for b in iter(lambda:f.read(1024*1024),b""):h.update(b)
    return h.hexdigest()

def canonical(value):
    return json.dumps(value,sort_keys=True,separators=(",",":"),allow_nan=False,ensure_ascii=False).encode("utf-8")

def digest_obj(value):return hashlib.sha256(canonical(value)).hexdigest()

def strict_json(raw):
    def pairs(items):
        d={}
        for k,v in items:
            if k in d:raise ValueError("Duplicate JSON key: "+k)
            d[k]=v
        return d
    def bad(v):raise ValueError("Nonfinite JSON: "+v)
    def finite(v):
        x=float(v)
        if not math.isfinite(x):raise ValueError("Nonfinite JSON: "+v)
        return x
    return json.loads(raw,object_pairs_hook=pairs,parse_constant=bad,parse_float=finite)

def read_json(path):
    p=Path(path)
    if p.is_symlink():raise ValueError("Receipt symlink")
    return strict_json(p.read_bytes())

def write_bytes(path,raw):
    p=Path(path);p.parent.mkdir(parents=True,exist_ok=True)
    if p.is_symlink():raise ValueError("Receipt symlink")
    t=p.with_name("."+p.name+"."+uuid4().hex+".tmp")
    try:
        with t.open("xb") as f:f.write(raw);f.flush();os.fsync(f.fileno())
        os.replace(t,p)
        fd=os.open(p.parent,os.O_RDONLY|os.O_DIRECTORY)
        try:os.fsync(fd)
        finally:os.close(fd)
    finally:
        if t.exists():t.unlink()

def write_json(path,value):
    write_bytes(path,(json.dumps(value,ensure_ascii=False,indent=2,allow_nan=False)+"\n").encode("utf-8"))
