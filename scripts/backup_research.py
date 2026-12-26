#!/usr/bin/env python3
"""Replace exactly one private scoped latest.zip after a staged restore check."""
import argparse,fcntl,hashlib,json,os,shutil,subprocess,tempfile,zipfile
from pathlib import Path,PurePosixPath

def checksum(f):
    h = hashlib.sha256()
    for chunk in iter(lambda: f.read(1024 * 1024), b""):
        h.update(chunk)
    return h.hexdigest()

def sha(path):
    with Path(path).open("rb") as f:
        return checksum(f)

def inspect_archive(path,restore=None):
    with zipfile.ZipFile(path) as z:
        names=z.namelist()
        if len(names)!=len(set(names)) or z.testzip() is not None:raise ValueError("Invalid ZIP")
        inventory=json.loads(z.read("SHA256SUMS.json"))
        if set(names)!=set(inventory)|{"SHA256SUMS.json"}:raise ValueError("Archive inventory mismatch")
        for name,expected in inventory.items():
            p=PurePosixPath(name)
            if p.is_absolute() or ".." in p.parts or "\\" in name:raise ValueError("Unsafe member")
            with z.open(name) as f:
                if checksum(f)!=expected:raise ValueError("Archive SHA mismatch")
            if restore is not None:
                output=restore/name;output.parent.mkdir(parents=True,exist_ok=True)
                with z.open(name) as f,output.open("xb") as out:shutil.copyfileobj(f,out)
                if sha(output)!=expected:raise ValueError("Restored SHA mismatch")
        return inventory

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("destination",type=Path)
    p.add_argument("files",nargs="+")
    p.add_argument("--replace-source",action="append",default=[],help="Explicit source path whose old content may be superseded; preserve historical evidence by default")
    args=p.parse_args()
    dest=args.destination.expanduser().absolute()
    if dest.name!="latest.zip" or dest.is_symlink() or (Path.home()/"Dropbox").resolve() in (dest.resolve(),*dest.resolve().parents):
        p.error("Use a private dedicated latest.zip outside Dropbox")
    source=Path.cwd()
    for name in args.files:
        f=Path(name)
        if name=="SHA256SUMS.json" or f.as_posix()!=name or f.suffix.lower()==".zip" or f.is_absolute() or ".." in f.parts or f.resolve()!=source/f or not f.is_file() or zipfile.is_zipfile(f):
            p.error("Expected explicit project-relative regular files, no nested ZIP")
    estimate=sum(Path(name).stat().st_size for name in args.files)*3
    dest.parent.mkdir(parents=True,exist_ok=True,mode=0o700)
    with (dest.parent/".backup.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        old=inspect_archive(dest) if dest.exists() else {}
        oldsha=sha(dest) if dest.exists() else None
        desired={name:sha(name) for name in args.files}
        if oldsha is not None and old==desired:
            print(json.dumps({"backup":str(dest),"sha256":oldsha,"bytes":dest.stat().st_size,
                              "status":"verified-reused","files":len(old)}));return 0
        if estimate>=64*1024**2:
            subprocess.run(["git","research","admit",str(estimate)],check=True)
        with tempfile.TemporaryDirectory(dir=dest.parent,prefix=".candidate-") as td0:
            td=Path(td0);candidate=td/"latest.zip"
            with zipfile.ZipFile(candidate,"x",compression=zipfile.ZIP_DEFLATED) as z:
                for name in sorted(desired):
                    z.write(name,name)
                z.writestr("SHA256SUMS.json",json.dumps(desired,sort_keys=True,indent=2)+"\n")
            candidate.chmod(0o600)
            restore=td/"restore";restore.mkdir()
            new=inspect_archive(candidate,restore)
            for name,h in old.items():
                if h not in new.values() and (name not in args.replace_source or name not in new):
                    raise ValueError("Previous evidence would be lost: "+name)
            if any(sha(name)!=h for name,h in new.items()):raise ValueError("Source changed during backup")
            if dest.is_symlink() or dest.exists()!=(oldsha is not None) or (dest.exists() and sha(dest)!=oldsha):raise ValueError("Previous backup changed concurrently")
            # Candidate now has an independent extracted, byte-verified restoration.
            with candidate.open("rb") as f:os.fsync(f.fileno())
            os.replace(candidate,dest)
            fd=os.open(dest.parent,os.O_DIRECTORY)
            try:os.fsync(fd)
            finally:os.close(fd)
        print(json.dumps({"backup":str(dest),"sha256":sha(dest),"bytes":dest.stat().st_size,
                          "restored_files":len(new),"previous_sha256":oldsha,"status":"verified"}))
    return 0
if __name__=="__main__":raise SystemExit(main())
