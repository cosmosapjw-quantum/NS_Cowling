"""N10 package data closure: nested sources and vendor notices."""
from pathlib import Path
import tomllib,glob
ROOT=Path(__file__).resolve().parents[3]

def test_declared_source_closure():
    cfg=tomllib.loads((ROOT/"pyproject.toml").read_text())
    covered=set()
    for dest,patterns in cfg["tool"]["setuptools"]["data-files"].items():
        for pattern in patterns:
            for p in ROOT.glob(pattern):
                if p.is_file():covered.add((p.relative_to(ROOT).as_posix(),dest+"/"+p.name))
    expected=[]
    for sub in ("fortran_eos/src","fortran_eos/app","fortran_eos/vendor",
                "oscillation_source/support/src","oscillation_source/solutions/src","oscillation_source/solutions/app"):
        for p in (ROOT/sub).rglob("*"):
            if p.is_file() and (p.suffix in (".f",".f90") or "LICENSE" in p.name or p.name.startswith("PROVENANCE")):
                r=p.relative_to(ROOT).as_posix()
                expected.append((r,"share/compose-eos/"+str(Path(r).parent)+"/"+p.name))
    missing=set(expected)-covered
    assert not missing,sorted(missing)

def test_real_wheel_and_sdist_closure():
    import os,zipfile,tarfile,hashlib
    directory=Path(os.environ.get("N10_DIST",ROOT/"artifacts/production/N10/scratch/dist"))
    # Caller supplies freshly built distributions, not inferred existence.
    wheel=list(directory.glob("*.whl"));sdist=list(directory.glob("*.tar.gz"))
    assert len(wheel)==len(sdist)==1,"build the two distributions first (see N10 contract)"
    cfg=tomllib.loads((ROOT/"pyproject.toml").read_text())
    expected={}
    for dest,patterns in cfg["tool"]["setuptools"]["data-files"].items():
        for pattern in patterns:
            for p in ROOT.glob(pattern):
                if p.is_file():expected[p.relative_to(ROOT).as_posix()]=dest+"/"+p.name
    assert len(expected)>100
    with zipfile.ZipFile(wheel[0]) as z,tarfile.open(sdist[0]) as t:
        members={n.split("/",1)[1]:n for n in t.getnames() if "/" in n}
        for src,dest in expected.items():
            names=[n for n in z.namelist() if n.endswith(".data/data/"+dest) or (".data/data/" in n and n.split(".data/data/",1)[1]==dest)]
            assert len(names)==1,(src,dest,names)
            assert z.read(names[0])==(ROOT/src).read_bytes()
            assert src in members and t.extractfile(members[src]).read()==(ROOT/src).read_bytes()
            if src.endswith(".sh"):assert z.getinfo(names[0]).external_attr>>16&0o111
    print("N10_ARTIFACT_CLOSURE",len(expected),"byte-identical data files in wheel and sdist",flush=True)
