"""Real cold collisions, interrupted publication, failure and process isolation."""
import json,os,shutil,subprocess,sys,time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import pytest
from compose_eos.native import build_support
from compose_eos import stellar_cowling_native as native
from test_native_build_identity import snapshot
from test_native_source_state import run_star
ROOT=Path(__file__).resolve().parents[3]

def wait_marker(p,child,timeout=120):
    deadline=time.monotonic()+timeout
    while not p.exists():
        if child.poll() is not None:raise RuntimeError("child failed: "+str(child.communicate()))
        if time.monotonic()>deadline:raise TimeoutError("marker timeout")
        time.sleep(.025)

def test_two_cold_callers_one_publication(tmp_path):
    h=build_support(ROOT);r=snapshot(h,tmp_path);cache=tmp_path/"cache"
    # Same compiler wrapper, count only actual shared-library compile command.
    log=tmp_path/"compile_count";wrapper=tmp_path/"fc"
    wrapper.write_text("#!/bin/sh\ncase \" $* \" in *' -shared '*) printf 'compile\\n' >> '"+str(log)+"';; esac\nexec "+shutil.which("gfortran")+' "$@"\n')
    wrapper.chmod(0o700);env=dict(os.environ,FC=str(wrapper))
    cmd=[sys.executable,str(r/"fortran_eos/build_support.py"),"ensure","cowling","--root",str(r),"--directory",str(cache)]
    p=[subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,env=env) for _ in range(2)]
    try:res=[x.communicate(timeout=120) for x in p]
    finally:
        for x in p:
            if x.poll() is None:x.kill();x.communicate()
    assert [x.returncode for x in p]==[0,0],res
    assert res[0][0]==res[1][0] and log.read_text().splitlines()==["compile"]
    d=Path(res[0][0].strip()).parent;m=json.loads((d/"build_manifest.json").read_text())
    assert h.sha(d/"libcowling.so")==m["artifacts"]["libcowling.so"]["sha256"]
    assert not list((cache/"cowling").glob(".compile.*"))
    print("COLD_COLLISION",d.name,"actual_compiles",1,flush=True)

def test_failed_compiler_and_source_mutation_preserve_previous(tmp_path,monkeypatch):
    h=build_support(ROOT);r=snapshot(h,tmp_path);cache=tmp_path/"cache"
    base=h.ensure(r,"cowling",cache=cache);a=h.identity(r,"cowling");old=h.sha(base/"libcowling.so")
    w=tmp_path/"fc";w.write_text("#!/bin/sh\ncase \" $* \" in *' -shared '*) echo intentional-compile-failure >&2; exit 17;; esac\nexec "+shutil.which("gfortran")+' "$@"\n');w.chmod(0o700)
    with monkeypatch.context() as mp:
        mp.setenv("FC",str(w))
        k=h.digest(h.identity(r,"cowling"))
        with pytest.raises(h.BuildError,match="intentional-compile-failure"):h.ensure(r,"cowling",cache=cache)
        assert not (cache/"cowling"/k).exists()
    assert h.valid(base,"cowling",a)
    p=r/h.COWLING_SOURCES[0];p.write_bytes(p.read_bytes()+b"\n! new source generation\n")
    k=h.digest(h.identity(r,"cowling"))
    def change(_):
        p.write_bytes(p.read_bytes()+b"\n! changed during staged build\n")
    with pytest.raises(h.BuildError) as exc:h.ensure(r,"cowling",cache=cache,before_publish=change)
    assert exc.value.category=="BUILD_INPUT_CHANGED" and not (cache/"cowling"/k).exists()
    assert h.sha(base/"libcowling.so")==old and h.valid(base,"cowling",a)
    print("FAILURE_SOURCE_CHANGE",k,"previous_preserved",base.name,flush=True)

def test_interrupt_after_compile_before_publish(tmp_path):
    h=build_support(ROOT);r=snapshot(h,tmp_path);cache=tmp_path/"cache";mark=tmp_path/"ready"
    code="""import sys,importlib.util,time
from pathlib import Path
r,cache,mark=map(Path,sys.argv[1:])
s=importlib.util.spec_from_file_location('b',r/'fortran_eos/build_support.py');m=importlib.util.module_from_spec(s);s.loader.exec_module(m)
def stop(d):
    mark.write_text(str(d))
    while True:time.sleep(.1)
m.ensure(r,'cowling',cache=cache,before_publish=stop)
"""
    p=subprocess.Popen([sys.executable,"-c",code,str(r),str(cache),str(mark)],stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
    try:
        wait_marker(mark,p);stage=Path(mark.read_text());assert (stage/"libcowling.so").is_file()
        key=h.digest(h.identity(r,"cowling"));dest=cache/"cowling"/key
        assert not dest.exists();p.terminate();p.communicate(timeout=10);assert p.returncode!=0
        assert not dest.exists()
        z=h.ensure(r,"cowling",cache=cache)
        assert z==dest and h.valid(z,"cowling",h.identity(r,"cowling"))
        print("INTERRUPT",p.returncode,"partial_not_published",key,flush=True)
    finally:
        if p.poll() is None:p.kill();p.communicate()

def test_same_process_serializes_actual_native_calls():
    # Real M2/M3 input setup and scans, not a mocked lock check.
    serial=[run_star(x) for x in ("M2","M3")]
    with ThreadPoolExecutor(max_workers=2) as pool:parallel=list(pool.map(run_star,("M2","M3")))
    assert serial==parallel
    print("THREAD_SERIALIZATION",json.dumps({"jobs":2,"equal":True}),flush=True)

def test_fork_inherited_native_rejected():
    if not hasattr(os,"fork"):pytest.fail("Linux fork negative control required")
    native._native_library()
    pid=os.fork()
    if pid==0:
        try:native._native_library()
        except Exception as exc:os._exit(0 if getattr(exc,"category",None)=="UNSAFE_CONCURRENCY" else 2)
        os._exit(3)
    _,st=os.waitpid(pid,0)
    assert os.waitstatus_to_exitcode(st)==0
