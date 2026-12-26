"""Small adversarial controls for the shared artifact protocol."""
import json
import multiprocessing as mp
import os
import time
from pathlib import Path
import pytest
from compose_eos.artifact import artifact,sha256,materialize

def _worker(cache, marker, output):
    os.environ["NS_COWLING_CACHE_ROOT"]=cache
    def build(d):
        with open(marker,"a") as f:f.write("producer\n")
        time.sleep(0.2)
        (d/"payload").write_bytes(b"verified")
    a=artifact("race",lambda:{"input":"same","seed":None},build)
    output.put((a.manifest["key"],a.reused))

def test_only_one_producer(tmp_path,monkeypatch):
    cache=tmp_path/"cache";marker=tmp_path/"marker"
    ctx=mp.get_context("spawn");q=ctx.Queue()
    workers=[ctx.Process(target=_worker,args=(str(cache),str(marker),q)) for _ in range(2)]
    for p in workers:p.start()
    try:
        for p in workers:
            p.join(20)
            assert p.exitcode==0
        a,b=q.get(timeout=2),q.get(timeout=2)
        assert a[0]==b[0] and sorted([a[1],b[1]])==[False,True]
        assert marker.read_text()=="producer\n"
    finally:
        for p in workers:
            if p.is_alive():p.terminate();p.join()

def test_tampered_success_preserved(tmp_path,monkeypatch):
    monkeypatch.setenv("NS_COWLING_CACHE_ROOT",str(tmp_path/"cache"))
    a=artifact("tamper",lambda:{"input":1},lambda d:(d/"payload").write_bytes(b"good"))
    (a.path/"payload").write_bytes(b"bad")
    with pytest.raises(RuntimeError,match="Invalid existing artifact preserved"):
        artifact("tamper",lambda:{"input":1},lambda d:pytest.fail("corrupt hit"))
    assert (a.path/"payload").read_bytes()==b"bad"

def test_input_mutation_never_publishes(tmp_path,monkeypatch):
    monkeypatch.setenv("NS_COWLING_CACHE_ROOT",str(tmp_path/"cache"))
    inp=tmp_path/"input";inp.write_text("before")
    def build(d):
        (d/"payload").write_text("partial");inp.write_text("after")
    with pytest.raises(RuntimeError,match="Inputs changed"):
        artifact("mutate",lambda:{"input":sha256(inp)},build)
    stage=tmp_path/"cache/mutate"
    assert len(list(stage.glob("*.failed-*")))==1
    assert not list(stage.rglob("manifest.json"))

def test_compatibility_export_no_rewrite(tmp_path):
    src=tmp_path/"src";dst=tmp_path/"dst"
    src.write_bytes(b"payload")
    materialize(src,dst)
    before=dst.stat()
    materialize(src,dst)
    after=dst.stat()
    assert (before.st_ino,before.st_mtime_ns)==(after.st_ino,after.st_mtime_ns)
    src.write_bytes(b"new")
    materialize(src,dst)
    assert dst.read_bytes()==b"new"


def test_export_rejects_cycles_and_stale_bytes(tmp_path):
    from compose_eos.artifact import upstream_key
    table = tmp_path/"table.csv"
    table.write_bytes(b"input")
    receipt = tmp_path/"table.csv.artifact.json"
    receipt.write_text(json.dumps(dict(key="abc", path=str(table), sha256=sha256(table))))
    with pytest.raises(ValueError, match="Circular"):
        upstream_key(table)
    table.write_bytes(b"modified")
    with pytest.raises(ValueError, match="Stale"):
        upstream_key(table)


def test_verified_backup_preserves_old_evidence(tmp_path):
    import subprocess
    import sys
    import zipfile
    script = Path(__file__).resolve().parents[2]/"scripts/backup_research.py"
    dest = tmp_path/"private/latest.zip"
    item = tmp_path/"first.txt"
    item.write_text("evidence")
    def run(*names):
        return subprocess.run([sys.executable, str(script), dest, *names],
                              cwd=tmp_path, text=True, capture_output=True)
    assert run(item.name).returncode == 0
    before = sha256(dest)
    assert json.loads(run(item.name).stdout)["status"] == "verified-reused"
    (tmp_path/"new.txt").write_text("new")
    assert run("new.txt").returncode != 0
    assert run(item.name,"private/latest.zip").returncode != 0
    assert sha256(dest) == before
    assert run(item.name,"new.txt").returncode == 0
    with zipfile.ZipFile(dest) as z:
        assert set(z.namelist()) == {"first.txt","new.txt","SHA256SUMS.json"}
        assert z.read(item.name) == b"evidence"


def test_success_manifest_requires_complete_inventory(tmp_path, monkeypatch):
    monkeypatch.setenv("NS_COWLING_CACHE_ROOT", str(tmp_path/"cache"))
    def build(d):
        (d/"ok").write_text("published")
    a = artifact("one", lambda: {}, build)
    (a.path/"unexpected").write_text("not in manifest")
    with pytest.raises(RuntimeError, match="Invalid existing artifact"):
        artifact("one", lambda: {}, build)
