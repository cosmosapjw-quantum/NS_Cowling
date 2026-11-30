"""Actual toolchain and isolated build-key changes."""
import hashlib,json,os,shutil,subprocess,sys
from pathlib import Path
import pytest
from compose_eos.native import build_support,NativeExecutionError,ensure_native
ROOT=Path(__file__).resolve().parents[3]

@pytest.fixture
def helper():return build_support(ROOT)

def snapshot(helper,tmp_path,target="cowling"):
    r=tmp_path/"source"
    for p in helper.source_paths(ROOT,target):
        q=r/p;q.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(ROOT/p,q)
    return r

def test_content_key_source_flag_compiler_abi(helper,tmp_path,monkeypatch):
    r=snapshot(helper,tmp_path);cache=tmp_path/"cache"
    a=helper.identity(r,"cowling");base=helper.ensure(r,"cowling",cache=cache)
    old=(base/"build_manifest.json").read_bytes();stamp=(base/"libcowling.so").stat().st_mtime_ns
    assert helper.ensure(r,"cowling",cache=cache)==base
    assert (base/"build_manifest.json").read_bytes()==old and (base/"libcowling.so").stat().st_mtime_ns==stamp
    # Change source bytes with a harmless Fortran comment.
    p=r/helper.COWLING_SOURCES[0];original=p.read_bytes();p.write_bytes(original+b"\n! N10 source identity probe\n")
    b=helper.ensure(r,"cowling",cache=cache);assert b!=base
    p.write_bytes(original)
    with monkeypatch.context() as mp:
        mp.setenv("COWLING_FFLAGS",helper.SHARED_FLAGS+" -ffp-contract=off")
        c=helper.ensure(r,"cowling",cache=cache);assert c not in (a,b,base)
    # Actual compiler executable identity; same real compiler/version behind a wrapper.
    wrapper=tmp_path/"fc";wrapper.write_text("#!/bin/sh\nexec "+shutil.which("gfortran")+' "$@"\n');wrapper.chmod(0o700)
    with monkeypatch.context() as mp:
        mp.setenv("FC",str(wrapper))
        d=helper.ensure(r,"cowling",cache=cache);assert d not in (b,c,base)
        v=helper.identity(r,"cowling");assert v["compiler_version"]==a["compiler_version"]
        wrapper.write_text(wrapper.read_text()+"# changed compiler wrapper bytes\n")
        assert helper.digest(helper.identity(r,"cowling"))!=helper.digest(v)
    # A real test DSO with same filename/SONAME; system libraries unchanged.
    libdir=tmp_path/"lib";libdir.mkdir();lib=libdir/"libn10probe.so";f=tmp_path/"probe.f90"
    def build_probe(k):
        f.write_text(f"integer function n10probe() bind(c)\nn10probe={k}\nend function\n")
        subprocess.run(["gfortran","-shared","-fPIC","-Wl,-soname,libn10probe.so",str(f),"-o",str(lib)],check=True,capture_output=True)
    build_probe(1)
    with monkeypatch.context() as mp:
        mp.setenv("COWLING_LIBS",f"-lblas -Wl,--no-as-needed -L{libdir} -ln10probe")
        mp.setenv("LD_LIBRARY_PATH",str(libdir))
        e=helper.ensure(r,"cowling",cache=cache);ei=helper.identity(r,"cowling")
        em=json.loads((e/"build_manifest.json").read_text())
        assert "libn10probe.so" in em["artifacts"]["libcowling.so"]["runtime_libraries"]
        build_probe(2)
        assert not helper.valid(e,"cowling",ei)
        f2=helper.ensure(r,"cowling",cache=cache);assert f2!=e
        fi=helper.identity(r,"cowling")
        assert ei["flags"]==fi["flags"] and ei["link_libraries"]["libn10probe.so"]["sha256"]!=fi["link_libraries"]["libn10probe.so"]["sha256"]
    assert (base/"build_manifest.json").read_bytes()==old and helper.valid(base,"cowling",a)
    print("N10_IDENTITY",json.dumps(dict(unchanged=base.name,source=b.name,flags=c.name,compiler=d.name,abi_before=e.name,abi_after=f2.name)),flush=True)

def test_compiler_missing_typed(helper,tmp_path,monkeypatch):
    monkeypatch.setenv("FC",str(tmp_path/"absent-gfortran"))
    monkeypatch.setenv("COMPOSE_EOS_NATIVE_CACHE",str(tmp_path/"cache"))
    with pytest.raises(NativeExecutionError) as exc:ensure_native("cowling")
    assert exc.value.category=="BLOCKED_ENV" and exc.value.operation=="native_build"
    print("MISSING_COMPILER",exc.value.category,str(exc.value),flush=True)

def test_binding_symbol_manifest_matches(helper):
    import re
    s=(ROOT/"python_frontend/compose_eos/stellar_cowling_native.py").read_text()
    assert set(helper.REQUIRED_SYMBOLS)==set(re.findall(r"dll\.([A-Za-z0-9_]+)\.argtypes",s))
