"""N09 independent source reference on frozen B07–B14 (not native roots)."""
import json,sys,hashlib,time,math,gzip
from pathlib import Path
import numpy as np
from independent_source_cowling import Source,background,spectrum_source
ROOT=Path(__file__).resolve().parents[2];A=ROOT/"artifacts/production"
O=Path(sys.argv[1]);O.mkdir(exist_ok=True)
def read(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def write(p,d):p.write_text(json.dumps(d,indent=2,allow_nan=False)+"\n")
M=read(ROOT/"specs/production/benchmark_matrix.json")
rows={};profiles={}
for c in sorted(M["cases"],key=lambda c: (c["id"] in ("B07","B08"),c["id"])):
    key=c["id"]
    if key not in {f"B{i:02}" for i in range(7,15)}:continue
    p=c["parameters"];e=Source(p["model"]);law=p["conversion"];t=time.perf_counter()
    try:
        levels=[]
        for N,tol,step in ((1024,3e-10,.05),(2048,3e-11,.025),(4096,3e-12,.015)):
            b=background(e,p["n_c_fm3"],p["surface_h"],tol=tol,max_step=step*(20 if key in ("B07","B08") else 1),r0=1e-4)
            z=spectrum_source(e,b,law,N,gauss=8)
            for j,q in enumerate(z["modes"]):
                pk=f"{key}:{N}:{j}";profiles[pk]=q.pop("profiles");q["profile_key"]=pk
            levels.append(z)
            print(key,N,z["dof"],z["M_geom_km"],z["R_km"],[(round(q["frequency_hz"],6),q["W_by_phase"],q["V_by_phase"]) for q in z["modes"]],flush=True)
        rows[key]=dict(status="EVALUATED_REFERENCE",model=p["model"],conversion=law,n_c_fm3=p["n_c_fm3"],source_sha256=e.digest,levels=levels,wall_s=time.perf_counter()-t)
    except (ValueError,RuntimeError,ArithmeticError) as ex:
        rows[key]=dict(status="NUMERICALLY_UNRESOLVED",reason=str(ex),model=p["model"],source_sha256=e.digest,wall_s=time.perf_counter()-t)
        print(key,rows[key],flush=True)
    write(O/("ref_checkpoint_"+key+".json"),rows[key])
raw=json.dumps(profiles,sort_keys=True,separators=(",",":"),allow_nan=False).encode()
(O/"source_reference_profiles.json.gz").write_bytes(gzip.compress(raw,mtime=0))
write(O/"source_reference.json",dict(schema="ns_cowling.n09.source_reference.v1",cases=rows,profiles_count=len(profiles),
    profile_sha256=sha(O/"source_reference_profiles.json.gz"),profile_content_sha256=hashlib.sha256(raw).hexdigest(),
    source_code_sha256=sha(Path(__file__).with_name("independent_source_cowling.py")),
    scope="eight lowest sampled eigenpairs per independent reference, no spectral completeness, no branch labels; three coupled controls, not a separate full Cartesian refinement"))
