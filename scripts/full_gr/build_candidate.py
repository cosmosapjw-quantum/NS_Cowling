#!/usr/bin/env python3
"""Assemble an immutable, local-only G19 packet from verified G18 distributions.
No download, checkout expansion, third-party EOS copy or release upload.
"""
import argparse,hashlib,json,shutil,subprocess,tarfile
from pathlib import Path
from release_claims import sha,read,write,need,check_packet,check_sources
BASE="812a0134f51c32a34eba00588da00fb429cf47f4"
TREE="a730b41aca4bfe7569821d2f850887ffb410d892"
MATRIX="specs/full_gr/spherical_release_matrix.json"
MATRIX_SHA="dc6f01d9e0e77720e6211edd789cd10caeb389ea9bc53c3a8a1d251152065a28"
def assemble(repo,archive,wheelhouse,out):
    repo=Path(repo).resolve();archive=Path(archive).resolve();wheelhouse=Path(wheelhouse).resolve();out=Path(out).resolve()
    git=lambda *a:subprocess.check_output(["git","-C",str(repo),*a],text=True).strip()
    need(git("rev-parse","HEAD")==BASE and git("rev-parse","HEAD^{tree}")==TREE,"wrong source commit")
    m=read(repo/MATRIX);need(sha(repo/MATRIX)==MATRIX_SHA,"matrix hash");check_sources(repo,m["references"])
    ident=read(repo/"artifacts/full_gr/G18/installed_source.json")
    for p,h in ident["files"].items():
        need(sha(repo/p)==h and hashlib.sha256(subprocess.check_output(["git","-C",str(repo),"show",BASE+":"+p])).hexdigest()==h,"source mismatch "+p)
    sums={x.split()[1]:x.split()[0] for x in (archive.parent/"SHA256SUMS").read_text().splitlines()}
    need(sha(archive)==sums[archive.name],"G18 archive hash")
    expected={Path(x.split()[1]).name:x.split()[0] for x in (repo/"artifacts/full_gr/G18/distribution_sha256.txt").read_text().splitlines()}
    out.mkdir(exist_ok=False,parents=True)
    for d in ("distributions","wheelhouse"):(out/d).mkdir()
    with tarfile.open(archive) as t:
        for name,member in [("compose-cowling-pipeline-2.0.0.tar.gz","dist/compose-cowling-pipeline-2.0.0.tar.gz"),("compose_cowling_pipeline-2.0.0-py3-none-any.whl","wheels/compose_cowling_pipeline-2.0.0-py3-none-any.whl")]:
            f=out/"distributions"/name;f.write_bytes(t.extractfile(member).read());need(sha(f)==expected[name],"distribution hash")
    lock=repo/"requirements/production-reference.lock";allowed={l.split("sha256:")[1].strip() for l in lock.read_text().splitlines() if "--hash=sha256:" in l}
    wheels=[p for p in wheelhouse.glob("*.whl") if sha(p) in allowed]
    need(len(wheels)==len(allowed)==4 and {sha(p) for p in wheels}==allowed,"exact dependency wheelhouse")
    for p in wheels:shutil.copy2(p,out/"wheelhouse"/p.name)
    paths={MATRIX,"requirements/production-reference.lock","docs/full_gr/PLAN.md","docs/full_gr/SPEC.md","docs/full_gr/SPHERICAL_GR_USER_GUIDE.md","docs/full_gr/SPHERICAL_RELEASE_CLAIMS.md","scripts/full_gr/reproduce_spherical.py","scripts/full_gr/release_claims.py"}
    paths.update(e["path"] for e in m["references"])
    paths.update(["artifacts/full_gr/G18_node_record.json","artifacts/full_gr/G17_node_record.json","artifacts/full_gr/G16_node_record.json","examples/full_gr/mixed_request.json","artifacts/production/N13/acceptance_matrix.json","fortran_eos/vendor/slsqp/SCIPY_LICENSE.txt","fortran_eos/vendor/slsqp/PROVENANCE.json","fortran_eos/vendor/odepack/PROVENANCE.md"])
    for p in sorted(paths):
        f=out/p;f.parent.mkdir(exist_ok=True,parents=True);shutil.copy2(repo/p,f)
    for p in ("docs/production/RELEASE_CLAIMS_AND_LIMITS.md","docs/production/REPRODUCE_RELEASE.md"):
        f=out/p;f.parent.mkdir(exist_ok=True,parents=True);f.write_bytes(subprocess.check_output(["git","-C",str(repo),"show","c78870f9127ef657a88f54751b6887bf5d3a5558:"+p]))
    write(out/"source_identity.json",dict(commit=BASE,tree=TREE,**ident))
    files={str(p.relative_to(out)):dict(sha256=sha(p),size=p.stat().st_size) for p in sorted(out.rglob("*")) if p.is_file()}
    write(out/"payload_manifest.json",dict(schema="ns_cowling.full_gr.G19.payload.v1",source_commit=BASE,source_tree=TREE,matrix_sha256=MATRIX_SHA,files=files,license_status="BLOCKED_LICENSE_CLEARANCE",scope="local research candidate; source and binary redistribution not cleared"))
    check_packet(out);print("ASSEMBLED",len(files),"members",sum(v["size"] for v in files.values()),"bytes")
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("repo","g18-archive","wheelhouse","output"):p.add_argument("--"+k,required=True)
    a=p.parse_args();assemble(a.repo,a.g18_archive,a.wheelhouse,a.output)
