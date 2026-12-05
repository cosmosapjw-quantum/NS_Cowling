"""Actual runtime bytes, explicit compiler profile and immutable build attempts."""
import os,sys,platform,shutil,subprocess,fcntl
from pathlib import Path
from uuid import uuid4
import numpy,scipy
from compose_cowling._run_io import digest,digest_obj,read_json,write_json,write_bytes
from .contracts import ContractError,need

PROFILES={"gfortran/O2":("-O2","-fPIC","-shared","-ffree-line-length-none"),
          "gfortran/checked-O0":("-O0","-fcheck=all","-fPIC","-shared","-ffree-line-length-none","-fno-fast-math")}
SOURCES=("gr_axial_master.f90","gr_background_contract.f90","gr_dipole.f90","gr_exterior_complex_contour.f90",
         "gr_junctions.f90","gr_matching_determinant.f90","gr_operator_contract.f90","gr_polar_center.f90",
         "gr_polar_ld.f90","gr_polar_lowfreq.f90","gr_radial_sl.f90","gr_scaled_propagation.f90",
         "gr_tortoise_map.f90","gr_tov_surface.f90","gr_zero_frequency.f90","material_contract.f90")
SCHEMAS=("full_gr_request.v1.schema.json","full_gr_result.v1.schema.json")
class BuildError(RuntimeError):pass

def source_root():
    override=os.environ.get("COMPOSE_MODES_SOURCE_ROOT")
    if override:
        return Path(override).expanduser().resolve()
    here=Path(__file__).resolve()
    if here.parent.parent.name=="python_frontend":
        return here.parents[2]
    try:
        from importlib.resources import files
        bundled=Path(str(files("rkte_ns_cowling").joinpath("payload")))
        if (bundled/"fortran_modes"/"src").is_dir():
            return bundled
    except (ImportError,TypeError):
        pass
    return Path(sys.prefix)/"share"/"compose-modes"
def runtime_identity():
    import compose_modes,compose_eos,compose_cowling
    root=source_root();files={}
    for pkg in (compose_modes,compose_eos,compose_cowling):
        p=Path(pkg.__file__).resolve().parent
        for f in sorted(p.rglob("*.py")):files["python_frontend/"+pkg.__name__+"/"+str(f.relative_to(p))]=digest(f)
    for n in SOURCES:
        p=root/"fortran_modes"/"src"/n
        if not p.is_file():raise BuildError("missing native source "+n)
        files["fortran_modes/src/"+n]=digest(p)
    for n in SCHEMAS:
        p=root/"schemas"/n
        if not p.is_file():raise BuildError("missing schema "+n)
        files["schemas/"+n]=digest(p)
    return dict(schema="ns_cowling.full_gr.source_identity.v1",files=files,code_sha256=digest_obj(files))
def checkout_receipt():
    identity=runtime_identity();root=source_root()
    if not (root/".git").exists():raise BuildError("source receipt requires checkout")
    git=lambda *a:subprocess.check_output(["git","-C",str(root),*a],text=True).strip()
    commit=git("rev-parse","HEAD");tree=git("rev-parse","HEAD^{tree}")
    same=True
    import hashlib
    for name,h in identity["files"].items():
        p=subprocess.run(["git","-C",str(root),"show",commit+":"+name],capture_output=True)
        if p.returncode or hashlib.sha256(p.stdout).hexdigest()!=h:same=False;break
    return dict(**identity,commit=commit,tree=tree,working_tree_matches_commit=same)
def environment_identity():
    return dict(python=platform.python_version(),numpy=numpy.__version__,scipy=scipy.__version__,
                system=platform.system(),machine=platform.machine(),byteorder=sys.byteorder,
                loader={k:os.environ.get(k) for k in ("LD_LIBRARY_PATH","LD_PRELOAD","LIBRARY_PATH")})
def compiler_identity(profile):
    if profile not in PROFILES:raise BuildError("unsupported compiler profile")
    p=shutil.which("gfortran")
    if p is None:raise BuildError("gfortran unavailable; no fallback")
    p=Path(p).resolve()
    try:v=subprocess.check_output([str(p),"--version"],text=True,timeout=10).splitlines()[0]
    except (OSError,subprocess.SubprocessError) as e:raise BuildError(str(e)) from e
    return dict(path=str(p),sha256=digest(p),version=v,flags=list(PROFILES[profile]),profile=profile)
def verify_build(b):
    need(type(b) is dict and set(b)=={"identity","key","sha256","path"},"build manifest")
    need(b["key"]==digest_obj(b["identity"]),"build key mismatch")
    p=Path(b["path"]);need(p.is_file() and not p.is_symlink() and digest(p)==b["sha256"],"native binary mismatch")
    return b
def ensure_build(directory,profile="gfortran/O2",expected_sha256=None):
    src=runtime_identity();compiler=compiler_identity(profile)
    identity=dict(sources={k:v for k,v in src["files"].items() if k.startswith("fortran_modes/")},
                  compiler=compiler,environment=environment_identity())
    key=digest_obj(identity);root=Path(directory).resolve();root.mkdir(parents=True,exist_ok=True)
    with (root/"build.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        parent=root/key;parent.mkdir(exist_ok=True)
        for p in sorted(parent.iterdir(),reverse=True):
            if not p.is_dir() or p.is_symlink():continue
            try:
                b=verify_build(read_json(p/"manifest.json"))
                if Path(b["path"])==p/"libcompose_modes.so" and b["identity"]==identity and (expected_sha256 is None or b["sha256"]==expected_sha256):return b
            except (OSError,ValueError,KeyError):pass
        target=parent/uuid4().hex;target.mkdir();lib=target/"libcompose_modes.so"
        root_src=source_root()/"fortran_modes"/"src"
        argv=[compiler["path"],*compiler["flags"],"-J",str(target),"-o",str(lib),*[str(root_src/n) for n in SOURCES]]
        try:p=subprocess.run(argv,cwd=target,capture_output=True,timeout=90)
        except (OSError,subprocess.SubprocessError) as e:
            write_json(target/"failed.json",dict(reason=str(e),argv=argv));raise BuildError(str(e)) from e
        write_bytes(target/"stdout.txt",p.stdout);write_bytes(target/"stderr.txt",p.stderr)
        write_json(target/"command.json",dict(argv=argv,exit_code=p.returncode))
        if p.returncode or not lib.is_file():raise BuildError("native compilation failed: "+p.stderr.decode(errors="replace")[-1200:])
        if runtime_identity()!=src:raise BuildError("source changed during native build")
        b=dict(identity=identity,key=key,sha256=digest(lib),path=str(lib))
        if expected_sha256 is not None and b["sha256"]!=expected_sha256:raise BuildError("kernel pin mismatch")
        write_json(target/"manifest.json",b);return verify_build(b)
