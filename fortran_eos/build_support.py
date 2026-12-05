#!/usr/bin/env python3
"""Shared native build identity and lock/staging policy (Linux qualified).
No numerical fallback. build.sh remains the EOS compiler recipe.
Cache directories are immutable once validated, with manifest commit point.
"""
import argparse
import fcntl
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import re
import shlex
import shutil
import struct
import subprocess
import sys
import sysconfig
import tempfile
import time

ROOT=Path(__file__).resolve().parents[1]
COWLING_SOURCES=[
    "fortran_eos/src/"+x+".f90" for x in (
        "compose_eos_cowling_dvode","compose_eos_cowling_pchip",
        "compose_eos_cowling_tov_geometry","compose_eos_cowling_source_exact",
        "compose_eos_source_state","compose_eos_source_sampling",
        "compose_eos_cowling_sharp_root","compose_eos_cowling_sharp_source_root",
        "compose_eos_cowling_source_scan","compose_eos_cowling_mode_nodes",
        "compose_eos_cowling_mode_overlap","compose_eos_cowling_extended_branch",
        "compose_eos_cowling_error_budget","compose_eos_cowling_tov_dvode",
        "compose_eos_cowling_tov_two_phase_sweep")
]+["fortran_eos/vendor/odepack/"+x+".f" for x in ("vode","dgefa","dgesl","dgbfa","dgbsl")]
REQUIRED_SYMBOLS=(
    "cowling_native_interface_transfer","cowling_native_kinetic_pair","cowling_native_maxwell_onset_threshold",
    "cowling_native_mode_shape_overlap","cowling_native_pchip_slopes","cowling_native_pchip_slopes_fields",
    "cowling_native_pchip_values","cowling_native_pchip_values_fields","cowling_native_phase_nodes",
    "cowling_native_phase_signature","cowling_native_rhs_point","cowling_native_root","cowling_native_root_diagnostic",
    "cowling_native_scan","cowling_native_segment","cowling_native_segment_restarts","cowling_native_select_mode_branch",
    "cowling_native_select_mode_branch_overlap","cowling_native_set_source_callback","cowling_native_setup",
    "cowling_native_sharp_onejump_brent","cowling_native_sharp_source_brent","cowling_native_sharp_source_brent_diagnostic",
    "cowling_native_sharp_source_scan","cowling_native_sharp_source_sweep","cowling_native_shot",
    "cowling_native_source_cs2_eval","cowling_native_source_eos_setup","cowling_native_source_phase_setup",
    "cowling_native_source_register","cowling_native_source_select_restarts","cowling_native_source_unregister",
    "source_density_h","source_phase_grid","source_state_batch","source_validate","tov_native_geometry",
    "tov_native_pchip_slopes","tov_native_phase_values","tov_native_profile","tov_native_two_phase_sweep")
TARGETS={"cowling":("libcowling.so",),"solver":("case_driver","cell_solve"),
         "eos":("compose_eos_fortran","compose_eos_generate",
                "compose_eos_import_cold_table","nv_hf_probe","nv_profile_verify")}
EOS_FLAGS="-std=f2018 -O2 -ffree-line-length-none -fimplicit-none -fcheck=all"
LEGACY_FLAGS="-std=legacy -O2 -ffixed-line-length-none"
SHARED_FLAGS="-O2 -fPIC -shared -ffree-line-length-none"
class BuildError(RuntimeError):
    def __init__(self,message,category="BLOCKED_ENV"):
        super().__init__(message);self.category=category

def sha(path):
    h=hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda:f.read(1<<20),b""):h.update(block)
    return h.hexdigest()
def canonical(obj):
    return json.dumps(obj,sort_keys=True,separators=(",",":"),allow_nan=False).encode()
def digest(obj):return hashlib.sha256(canonical(obj)).hexdigest()
def run(argv,*,cwd=None,env=None,timeout=180,receipt=None):
    try:r=subprocess.run(list(map(str,argv)),cwd=cwd,env=env,text=True,capture_output=True,timeout=timeout)
    except (OSError,subprocess.TimeoutExpired) as ex:raise BuildError("Fortran compiler failure: "+str(ex)) from ex
    if r.returncode:raise BuildError("Fortran compiler failure: "+shlex.join(list(map(str,argv)))+"\n"+r.stderr[-12000:]+"\n"+r.stdout[-2000:])
    if receipt is not None:receipt.update(exit_code=r.returncode,stdout=r.stdout,stderr=r.stderr)
    return r.stdout
def executable(name):
    p=shutil.which(name)
    if p is None:raise BuildError("Fortran compiler failure: executable unavailable: "+name)
    return str(Path(p).absolute())
def file_id(path):
    p=Path(path);r=p.resolve(strict=True)
    return {"path":str(p),"realpath":str(r),"sha256":sha(r)}
def libraries(path):
    # Only inspect our compiler/toolchain libraries and native outputs.
    s=run([executable("ldd"),path]);out={}
    for line in s.splitlines():
        if "not found" in line:raise BuildError("ABI dependency unavailable: "+line,"ABI_MISMATCH")
        if "=>" in line:
            name,p=line.split("=>",1);p=p.strip().split(" (",1)[0]
        else:
            p=line.strip().split(" (",1)[0];name=p
        if p.startswith("/"):out[name.strip()]=file_id(p)
    return out
def profile(target):
    if target=="eos":
        openmp=os.environ.get("COMPOSE_EOS_OPENMP","0")
        if openmp not in ("0","1"):
            raise BuildError("COMPOSE_EOS_OPENMP must be 0 or 1","INVALID_BUILD_REQUEST")
        compile_flags=(os.environ.get("FFLAGS") or EOS_FLAGS).split()
        if openmp=="1":compile_flags.append("-fopenmp")
        return {"compile":compile_flags,
            "legacy":(os.environ.get("SLSQP_FFLAGS") or LEGACY_FLAGS).split(),
            "link":os.environ.get("LDFLAGS","").split(),
            "libs":(os.environ.get("NATIVE_LIBS") or "-llapack -lblas").split()}
    if target=="cowling":
        return {"compile":shlex.split(os.environ.get("COWLING_FFLAGS",SHARED_FLAGS)),
            "link":shlex.split(os.environ.get("COWLING_LDFLAGS","")),
            "libs":shlex.split(os.environ.get("COWLING_LIBS","-lblas"))}
    return {"compile":shlex.split(os.environ.get("COWLING_EXE_FFLAGS",EOS_FLAGS)),
        "link":shlex.split(os.environ.get("COWLING_EXE_LDFLAGS","")),"libs":[]}
def source_paths(root,target):
    root=Path(root);common=["fortran_eos/build_support.py"]
    if target=="cowling":paths=COWLING_SOURCES+common
    elif target=="solver":
        paths=[p.relative_to(root).as_posix() for d in ("support/src","solutions/src","solutions/app")
             for p in sorted((root/"oscillation_source"/d).rglob("*.f90"))]+common
    elif target=="eos":
        paths=[p.relative_to(root).as_posix() for d in ("src","app","vendor")
             for p in sorted((root/"fortran_eos"/d).rglob("*")) if p.is_file()
             and (p.suffix in (".f90",".f") or "LICENSE" in p.name or p.name.startswith("PROVENANCE") or p.name=="README.md")]
        paths+=["fortran_eos/build.sh","fortran_eos/run-generator.sh",*common]
    else:raise BuildError("unknown build target","INVALID_BUILD_REQUEST")
    if not paths or any(not (root/p).is_file() for p in paths):
        raise BuildError("Fortran Cowling source unavailable: "+str([p for p in paths if not (root/p).is_file()]),"SOURCE_UNAVAILABLE")
    if target=="solver" and not all("oscillation_source/solutions/app/"+x+".f90" in paths for x in TARGETS[target]):
        raise BuildError("Fortran solver app missing","SOURCE_UNAVAILABLE")
    return sorted(set(paths))

def identity(root,target):
    root=Path(root)
    fc=executable(os.environ.get("FC") or "gfortran")
    flags=profile(target)
    env={k:os.environ.get(k) for k in ("LD_LIBRARY_PATH","LD_PRELOAD","LIBRARY_PATH","COMPILER_PATH","GCC_EXEC_PREFIX","CPATH","C_INCLUDE_PATH","SOURCE_DATE_EPOCH")}
    # External custom includes/plugins/response files are not qualified inputs.
    # Reject flags that introduce opaque source/dependency sets.
    for args in flags.values():
        if any(x.startswith(("@","-I","-include","-fplugin","-B","-specs=")) for x in args):
            raise BuildError("unqualified external build dependency flag","INVALID_BUILD_REQUEST")
    tools={k:file_id(executable(run([fc,"-print-prog-name="+k]).strip())) for k in ("f951","as","ld","collect2")}
    libnames=["libgfortran.so","libquadmath.so","libgcc_s.so.1","libm.so.6","libc.so.6"]
    linkargs=flags["compile"]+flags["link"]+flags["libs"]
    # GNU OpenMP implicitly links its runtime; include its bytes in the key.
    if "-fopenmp" in linkargs:libnames.append("libgomp.so")
    search=[]
    for i,x in enumerate(linkargs):
        if x=="-L" and i+1<len(linkargs):search.append(linkargs[i+1])
        elif x.startswith("-L") and len(x)>2:search.append(x[2:])
    if any(not Path(x).is_absolute() for x in search):
        raise BuildError("relative external link search path is not qualified","INVALID_BUILD_REQUEST")
    libnames += [("lib"+x[2:]+".so" if not x.startswith("-l:") else x[3:]) for x in linkargs if x.startswith("-l") and len(x)>2]
    links={};runtime={}
    for name in sorted(set(libnames)):
        p=next((str(Path(d)/name) for d in search if (Path(d)/name).is_file()),None)
        if p is None:p=run([fc,"-print-file-name="+name]).strip()
        if not Path(p).is_file():raise BuildError("link library unavailable: "+name,"ABI_MISMATCH")
        links[name]=file_id(p)
        with Path(p).open("rb") as f:
            if f.read(4)==b"\x7fELF":runtime.update(libraries(p))
    for x in linkargs:
        if x.startswith("/") and Path(x).is_file():
            links[x]=file_id(x)
            with Path(x).open("rb") as f:
                if f.read(4)==b"\x7fELF":runtime.update(libraries(x))
    versions={}
    for pkg in ("numpy","scipy"):
        try:versions[pkg]=importlib.metadata.version(pkg)
        except importlib.metadata.PackageNotFoundError:versions[pkg]=None
    return {"schema":"ns_cowling.native_build_identity.v1","target":target,
        "sources":{p:sha(root/p) for p in source_paths(root,target)},
        "compiler":file_id(fc),"compiler_version":run([fc,"--version"]).strip(),
        "compiler_target":run([fc,"-dumpmachine"]).strip(),"tools":tools,"flags":flags,
        "link_libraries":links,"runtime_libraries":runtime,"environment":env,
        "abi":{"system":platform.system(),"machine":platform.machine(),"libc":list(platform.libc_ver()),
               "python":platform.python_version(),"soabi":sysconfig.get_config_var("SOABI"),
               "pointer_bits":8*struct.calcsize("P"),"byteorder":sys.byteorder,"versions":versions}}
def cache_root():
    p=Path(os.environ.get("COMPOSE_EOS_NATIVE_CACHE",str(Path(os.environ.get("XDG_CACHE_HOME",Path.home()/".cache"))/"compose_eos_fortran"/"qualified-v1"))).expanduser().resolve()
    p.mkdir(parents=True,exist_ok=True,mode=0o700)
    return p

def artifact_records(directory,target):
    d=Path(directory);out={}
    for name in TARGETS[target]:
        p=d/name
        if not p.is_file() or p.is_symlink() or p.stat().st_size<4:raise BuildError("incomplete native artifact: "+name,"ABI_MISMATCH")
        with p.open("rb") as f:
            if f.read(4)!=b"\x7fELF":raise BuildError("artifact not ELF: "+name,"ABI_MISMATCH")
        if not os.access(p,os.X_OK):raise BuildError("artifact not executable: "+name,"ABI_MISMATCH")
        out[name]={"sha256":sha(p),"bytes":p.stat().st_size,"runtime_libraries":libraries(p)}
        if target=="cowling":
            symbols=set(line.split()[-1] for line in run([executable("nm"),"-D","--defined-only",p]).splitlines() if line.split())
            if not set(REQUIRED_SYMBOLS)<=symbols:raise BuildError("missing Cowling ABI symbols: "+str(sorted(set(REQUIRED_SYMBOLS)-symbols)),"ABI_MISMATCH")
            out[name]["required_symbols"]=list(REQUIRED_SYMBOLS)
    return out
def manifest(directory,target,ident,commands):
    return {"schema":"ns_cowling.native_artifact.v1","key":digest(ident),"identity":ident,
            "artifacts":artifact_records(directory,target),"commands":commands}
def valid(directory,target,ident):
    try:
        p=Path(directory)/"build_manifest.json"
        m=json.loads(p.read_text())
        return m["schema"]=="ns_cowling.native_artifact.v1" and m["key"]==digest(ident) and m["identity"]==ident and m["artifacts"]==artifact_records(directory,target)
    except (OSError,ValueError,KeyError,BuildError):return False
def write_manifest(directory,m):
    p=Path(directory)/"build_manifest.json"
    with tempfile.NamedTemporaryFile(mode="wb",dir=p.parent,prefix=".manifest.",delete=False) as f:
        f.write(canonical(m)+b"\n");f.flush();os.fsync(f.fileno());tmp=f.name
    os.replace(tmp,p)
def sync_dir(path):
    fd=os.open(path,os.O_RDONLY|os.O_DIRECTORY)
    try:os.fsync(fd)
    finally:os.close(fd)

def compile_target(root,stage,target,ident):
    root=Path(root);stage=Path(stage)
    fc=ident["compiler"]["path"];flags=ident["flags"];commands=[]
    def call(args):
        cmd=list(map(str,args));record={"argv":cmd};run(cmd,cwd=stage,receipt=record);commands.append(record)
    if target=="cowling":
        call([fc,*flags["compile"],*(root/p for p in COWLING_SOURCES),*flags["link"],*flags["libs"],"-o",stage/TARGETS[target][0]])
    elif target=="solver":
        source=root/"oscillation_source"
        files=sorted((source/"support/src").rglob("*.f90"))+sorted((source/"solutions/src").rglob("*.f90"))
        mod=stage/"mod";obj=stage/"obj";mod.mkdir();obj.mkdir()
        owners={};uses={}
        for p in files:
            s=p.read_text()
            names=re.findall(r"^\s*module\s+(?!procedure\b)([a-z][a-z0-9_]*)",s,re.I|re.M)
            if names:
                for n in names:
                    if n.lower() in owners:raise BuildError("duplicate module owner "+n,"SOURCE_UNAVAILABLE")
                    owners[n.lower()]=p
                uses[p]=set(x.lower() for x in re.findall(r"^\s*use\s*(?:,\s*(?:intrinsic|non_intrinsic)\s*)?(?:::)?\s*([a-z][a-z0-9_]*)",s,re.I|re.M))
        remaining=set(uses);done=set();order=[]
        while remaining:
            for p in sorted(remaining):
                deps={owners[x] for x in uses[p] if x in owners and owners[x]!=p}
                if deps<=done:order.append(p);done.add(p);remaining.remove(p);break
            else:raise BuildError("Fortran module dependency cycle","SOURCE_UNAVAILABLE")
        objects=[]
        for p in order:
            o=obj/(p.stem+".o")
            if o in objects:raise BuildError("duplicate object name","SOURCE_UNAVAILABLE")
            call([fc,*flags["compile"],"-J",mod,"-I",mod,"-c",p,"-o",o]);objects.append(o)
        for name in TARGETS[target]:
            o=obj/(name+".o")
            call([fc,*flags["compile"],"-J",mod,"-I",mod,"-c",source/"solutions/app"/(name+".f90"),"-o",o])
            call([fc,*flags["compile"],*objects,o,*flags["link"],"-o",stage/name])
    else:
        cmd=["bash","-x",str(root/"fortran_eos/build.sh"),"--ensure",str(stage)]
        record={"argv":cmd}
        run(cmd,cwd=stage,env=dict(os.environ,COMPOSE_EOS_BUILD_PYTHON=sys.executable),timeout=300,receipt=record)
        commands.append(record)
    return commands

def ensure(root,target,*,cache=None,compiler=compile_target,before_publish=None):
    """Same lock/staging protocol as build.sh, extended to immutable keys.
    compiler/before_publish are internal test seams, never user fallback.
    """
    root=Path(root).resolve();base=Path(cache) if cache is not None else cache_root()
    base=base/target;base.mkdir(parents=True,exist_ok=True)
    start=identity(root,target);key=digest(start);dest=base/key
    with (base/(key+".lock")).open("a+b") as f:
        fcntl.flock(f,fcntl.LOCK_EX)
        if identity(root,target)!=start:raise BuildError("source/build identity changed before compile","BUILD_INPUT_CHANGED")
        if valid(dest,target,start):return dest
        # Keep corrupt artifacts for diagnosis, never overwrite valid keys.
        if dest.exists():dest.rename(base/(".invalid."+key+"."+str(time.time_ns())))
        with tempfile.TemporaryDirectory(prefix=".compile.",dir=base) as td:
            stage=Path(td);snapshot=stage/"sources";snapshot.mkdir()
            for p,h in start["sources"].items():
                out=snapshot/p;out.parent.mkdir(parents=True,exist_ok=True)
                shutil.copy2(root/p,out)
                if sha(out)!=h:raise BuildError("source changed during snapshot","BUILD_INPUT_CHANGED")
            outputs=stage/"outputs";outputs.mkdir()
            commands=compiler(snapshot,outputs,target,start)
            if before_publish is not None:before_publish(outputs)
            if identity(root,target)!=start:raise BuildError("source/build identity changed during compilation","BUILD_INPUT_CHANGED")
            m=manifest(outputs,target,start,commands);write_manifest(outputs,m)
            if not valid(outputs,target,start):raise BuildError("artifact manifest verification failed","ABI_MISMATCH")
            for n in TARGETS[target]:
                with (outputs/n).open("rb") as q:os.fsync(q.fileno())
            sync_dir(outputs);outputs.rename(dest);sync_dir(base)
        return dest

def check_loaded(path):
    """Check the actual in-process ELF dependency mapping against receipt.
    Linux profile only; mapped libraries may include other NumPy/SciPy DSOs.
    """
    p=Path(path);m=json.loads((p.parent/"build_manifest.json").read_text())
    expected=m["artifacts"][p.name]["runtime_libraries"]
    mapped=set()
    for line in Path("/proc/self/maps").read_text().splitlines():
        cols=line.split(maxsplit=5)
        if len(cols)==6 and cols[-1].startswith("/") and not cols[-1].endswith(" (deleted)"):
            mapped.add(str(Path(cols[-1]).resolve()))
    for name,v in expected.items():
        if v["realpath"] not in mapped:
            raise BuildError("loaded ABI library differs from build receipt: "+name,"ABI_MISMATCH")
    return sorted(set(v["realpath"] for v in expected.values()))

def main():
    p=argparse.ArgumentParser();p.add_argument("action",choices=("identity","signature","ensure","verify","record"))
    p.add_argument("target",choices=TARGETS);p.add_argument("--root",type=Path,default=ROOT);p.add_argument("--directory",type=Path)
    p.add_argument("--expected");a=p.parse_args()
    try:
        if a.action=="ensure":
            d=ensure(a.root,a.target,cache=a.directory)
            for n in TARGETS[a.target]:print(d/n)
            return 0
        ident=identity(a.root,a.target)
        if a.action=="identity":print(canonical(ident).decode())
        elif a.action=="signature":print(digest(ident))
        elif a.action=="verify":return 0 if valid(a.directory,a.target,ident) else 1
        else:
            if a.expected!=digest(ident):raise BuildError("source/build identity changed during compilation","BUILD_INPUT_CHANGED")
            write_manifest(a.directory,manifest(a.directory,a.target,ident,["build.sh native recipe"]))
        return 0
    except (BuildError,OSError,ValueError) as exc:
        print(json.dumps({"status":"error","category":getattr(exc,"category","BLOCKED_ENV"),"operation":"native_build","message":str(exc)}),file=sys.stderr)
        return 75 if getattr(exc,"category",None)=="BUILD_INPUT_CHANGED" else 3
if __name__=="__main__":raise SystemExit(main())
