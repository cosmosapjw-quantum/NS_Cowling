"""Bounded original reference solves; no solver result synthesized."""
import argparse,json,hashlib,resource,subprocess,time,os
from pathlib import Path
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main(scratch):
    resource.setrlimit(resource.RLIMIT_AS,(2*2**30,2*2**30))
    a=Path("artifacts/full_gr/G22");p=Path("specs/full_gr/axisymmetric_equilibrium_matrix.json")
    m=json.loads(p.read_text());assert sha(p)==(a/"matrix.sha256").read_text().split()[0]
    begin=time.monotonic();s=Path(scratch);r=s/"runs";rows=[]
    for j in m["jobs"]:
        stem=j["id"];output=r/(stem+".txt");error=r/(stem+".stderr");res=r/(stem+".resources");assert not output.exists()
        if j["provider"]=="RNSID":
            exe=s/"build"/f'id_{j["ns"]}_{j["nm"]}'/"rnsid"
            cmd=[str(exe),"-r",".00128","-a",str(j["axis_ratio"]),"-k","100","-g","2","-e","1e-10"]+(["-u"] if j["law"]=="uniform" else ["-d","1"])
            prefix="G22ID"
        else:
            exe=s/"build"/("rns_401_201" if j["smax"]==.9999 else "rns_outer_401_201")
            cmd=[str(exe),"-q","poly","-N","1","-e",".144384","-r",str(j["axis_ratio"]),"-t","model","-a","1e-10","-d","1","-p","91"];prefix="G22"
        with output.open("xb") as out,error.open("xb") as err:
            cp=subprocess.run(["/usr/bin/time","-f","%e %U %S %M %x","-o",str(res),"timeout","120",*cmd],stdout=out,stderr=err,cwd=r,check=False)
        lines=output.read_text().splitlines();end=lines.count(prefix+"_END");n=sum(x.startswith(prefix+"_GRID ") for x in lines)
        status="COMPLETED_RAW" if cp.returncode==0 and end==1 and n==j["ns"]*j["nm"] else "REFERENCE_RUN_FAILED"
        row=dict(**j,argv=cmd,binary_sha256=sha(exe),exit_code=cp.returncode,status=status,raw_sha256=sha(output),stderr_sha256=sha(error),grid_rows=n,resources=res.read_text().strip() if res.exists() else None)
        rows.append(row);(a/"run_receipts.json").write_text(json.dumps(dict(matrix_sha256=sha(p),rows=rows),indent=2)+"\n")
        print(stem,status,row["resources"],[x for x in lines if x.startswith(prefix+"_GLOBAL")],flush=True)
        assert time.monotonic()-begin<28800
    print("DONE",len(rows),time.monotonic()-begin,flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("scratch");a=p.parse_args();main(a.scratch)
