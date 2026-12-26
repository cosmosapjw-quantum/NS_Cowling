"""Content-addressed local artifacts shared by compatible NS_Cowling checkouts."""
from __future__ import annotations
import fcntl
import hashlib
import importlib.metadata
import json
import os
import platform
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from dataclasses import dataclass

SCHEMA = 2
SOURCE_SUFFIXES = {".py", ".f90", ".sh", ".toml", ".lock", ".cmake"}

def sha256(path):
    with Path(path).open("rb") as f:
        h = hashlib.sha256()
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
        return h.hexdigest()

def canonical(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()

def digest(value):
    return hashlib.sha256(canonical(value)).hexdigest()

def cache_root():
    p = Path(os.environ.get("NS_COWLING_CACHE_ROOT", Path.home()/".cache/ns-cowling-shared-v2")).expanduser().resolve()
    if (Path.home()/"Dropbox").resolve() in (p, *p.parents):
        raise ValueError("Native artifacts must be outside Dropbox")
    p.mkdir(parents=True, exist_ok=True, mode=0o700)
    return p

def source_hashes(root, paths):
    root = Path(root)
    found = set()
    for name in paths:
        p = root/name
        if not p.exists() and name.startswith("python_frontend/"):
            p=Path(__file__).resolve().parents[1]/name.removeprefix("python_frontend/")
        if p.is_file():
            found.add(p)
        elif p.is_dir():
            found.update(f for f in p.rglob("*") if f.is_file() and
                         (f.suffix in SOURCE_SUFFIXES or f.name in {"Makefile", "CMakeLists.txt", "requirements.txt"}))
    for pattern in ("*lock*", "requirements*.txt", "pyproject.toml"):
        found.update(f for f in root.glob(pattern) if f.is_file())
    return {(p.relative_to(root).as_posix() if p.is_relative_to(root) else "installed/"+p.relative_to(Path(__file__).resolve().parents[1]).as_posix()): sha256(p) for p in sorted(found)}

def build_key(exe):
    """Use the native builder's qualified ABI, source and toolchain identity."""
    exe = Path(exe)
    manifest = json.loads((exe.parent / "build_manifest.json").read_text())
    if manifest["key"] != exe.parent.name or manifest["artifacts"][exe.name]["sha256"] != sha256(exe):
        raise RuntimeError("Native build changed during execution")
    return {"native_key": manifest["key"], "abi": manifest["identity"]["abi"],
            "runtime_endian_override": os.environ.get("GFORTRAN_CONVERT_UNIT")}

def python_identity():
    versions = {}
    for name in ("numpy","scipy","setuptools","compose-cowling-pipeline"):
        try: versions[name] = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError: versions[name] = None
    return {"version":sys.version, "python":sha256(sys.executable), "dependencies":versions,
            "endian":sys.byteorder, "machine":platform.machine()}

def origin(root):
    def git(*args):
        r = subprocess.run(["git","-C",str(root),*args],capture_output=True,text=True)
        return r.stdout.strip() if r.returncode == 0 else None
    return {"root":str(root), "head":git("rev-parse","HEAD"),
            "status":git("status","--porcelain","--untracked-files=normal")}

def file_inventory(directory):
    d = Path(directory)
    result = {}
    for p in sorted(d.rglob("*")):
        if p.is_symlink():
            raise ValueError(f"Unexpected symlink in artifact: {p}")
        if p.is_file() and p != d/"manifest.json":
            result[p.relative_to(d).as_posix()] = {"sha256":sha256(p), "bytes":p.stat().st_size}
    return result

def sync_dir(path):
    fd=os.open(path,os.O_RDONLY|os.O_DIRECTORY)
    try: os.fsync(fd)
    finally: os.close(fd)

def atomic_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True,exist_ok=True)
    fd, name=tempfile.mkstemp(prefix="."+path.name+".",dir=path.parent)
    try:
        with os.fdopen(fd,"wb") as f:
            f.write(canonical(value)+b"\n");f.flush();os.fsync(f.fileno())
        os.replace(name,path);sync_dir(path.parent)
    finally:
        Path(name).unlink(missing_ok=True)

def materialize(source, destination):
    """Explicit compatibility export. Same verified bytes cause no rewrite."""
    src, dst = Path(source), Path(destination)
    expected = sha256(src)
    if dst.is_file() and sha256(dst)==expected:
        return dst
    dst.parent.mkdir(parents=True,exist_ok=True)
    fd,name=tempfile.mkstemp(prefix="."+dst.name+".",dir=dst.parent)
    try:
        with os.fdopen(fd,"wb") as out, src.open("rb") as inp:
            shutil.copyfileobj(inp,out)
            out.flush();os.fsync(out.fileno())
        if sha256(name)!=expected: raise RuntimeError("export checksum mismatch")
        os.replace(name,dst);sync_dir(dst.parent)
    finally:
        Path(name).unlink(missing_ok=True)
    return dst

@dataclass(frozen=True)
class Artifact:
    path: Path
    manifest: dict
    reused: bool
    def ref(self, name):
        expected=self.manifest["files"][name]["sha256"]
        if sha256(self.path/name)!=expected:raise RuntimeError("Parent artifact changed")
        return {"path":str(self.path/name),"sha256":expected,"key":self.manifest["key"]}

def artifact(stage, spec_factory, build, validate=lambda d: None, root=None):
    """A directory is visible as success only after validation and atomic rename.
    Interrupted .tmp and failed directories are evidence, never hits.
    """
    spec=spec_factory()
    key=digest({"schema":SCHEMA,"stage":stage,"spec":spec})
    if not stage or Path(stage).name != stage or stage in (".", ".."):
        raise ValueError("Invalid stage name")
    base=cache_root()/stage
    if base.is_symlink(): raise ValueError("Unexpected stage symlink")
    base.mkdir(parents=True,exist_ok=True)
    dest=base/key
    with (base/(key+".lock")).open("a+b") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if spec_factory()!=spec:
            raise RuntimeError("Inputs changed while acquiring cache lock")
        if dest.exists():
            try:
                if dest.is_symlink(): raise ValueError("Unexpected symlink")
                m=json.loads((dest/"manifest.json").read_text())
                if (m["key"]!=key or m["spec"]!=spec or m["stage"]!=stage or
                    m["schema"]!=SCHEMA or m["status"]!="complete" or m["files"]!=file_inventory(dest)):
                    raise ValueError("Artifact identity mismatch")
                validate(dest)
            except Exception as exc:
                raise RuntimeError(f"Invalid existing artifact preserved: {dest}") from exc
            return Artifact(dest,m,True)
        tmp=Path(tempfile.mkdtemp(prefix=key+".tmp-",dir=base))
        try:
            build(tmp)
            validate(tmp)
            if spec_factory()!=spec:
                raise RuntimeError("Inputs changed during computation")
            inventory=file_inventory(tmp)
            if not inventory:
                raise ValueError("Empty artifact")
            for name in inventory:
                with (tmp/name).open("rb") as f: os.fsync(f.fileno())
            m={"schema":SCHEMA,"stage":stage,"key":key,"status":"complete",
               "spec":spec,"files":inventory,"origin":origin(root) if root else None}
            atomic_json(tmp/"manifest.json",m)
            for d in sorted((p for p in tmp.rglob("*") if p.is_dir()),reverse=True): sync_dir(d)
            sync_dir(tmp)
            os.rename(tmp,dest);sync_dir(base)
            return Artifact(dest,m,False)
        except BaseException as exc:
            # No success file at the canonical path. Preserve logs and partial files.
            try:
                atomic_json(tmp/"failure.json",{"type":type(exc).__name__,"message":str(exc),"key":key})
                os.rename(tmp,tmp.with_name(tmp.name.replace(".tmp-",".failed-")))
                sync_dir(base)
            except OSError:
                pass
            raise

def upstream_key(path, seen=frozenset()):
    """Recover the verified parent identity even through an explicit CSV export."""
    p=Path(path).resolve()
    if p in seen: raise ValueError("Circular EOS receipt")
    manifest=p.parent/"manifest.json"
    if manifest.is_file():
        m=json.loads(manifest.read_text())
        if m.get("stage") in ("eos-normalized","eos-legacy-adapter") and p.name in m.get("files",{}):
            if (m.get("status")!="complete" or m.get("key")!=digest({"schema":m["schema"],"stage":m["stage"],"spec":m["spec"]})
                or m["files"][p.name]["sha256"]!=sha256(p)):
                raise ValueError("Invalid EOS parent manifest")
            return m["key"]
    receipt=p.with_suffix(p.suffix+".artifact.json")
    if receipt.is_file():
        r=json.loads(receipt.read_text())
        if r["sha256"]!=sha256(p):raise ValueError("Stale EOS export reference")
        parent=Path(r["path"])
        if not parent.is_file() or sha256(parent)!=r["sha256"] or upstream_key(parent, seen | {p})!=r["key"]:
            raise ValueError("Invalid EOS export parent")
        return r["key"]
    return None

def run_checked(command, directory):
    r=subprocess.run([str(x) for x in command],cwd=directory,capture_output=True,text=True)
    (Path(directory)/"stdout.log").write_text(r.stdout)
    (Path(directory)/"stderr.log").write_text(r.stderr)
    if r.returncode:
        raise RuntimeError(f"Command exit {r.returncode}: {r.stderr[-2000:]} {r.stdout[-2000:]}")
    return r

def admit_large(estimated_bytes):
    if int(estimated_bytes) <= 0: raise ValueError("Positive peak estimate required")
    r=subprocess.run(["git","research","admit",str(int(estimated_bytes))],capture_output=True,text=True)
    if r.returncode:
        raise RuntimeError(f"Large write deferred (git research admit exit {r.returncode}): {r.stdout} {r.stderr}")
    return r.stdout
