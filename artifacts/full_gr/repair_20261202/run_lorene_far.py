"""Execute pinned LORENE local driver at exact G22 EOS and spin."""
import os,json,math,subprocess,hashlib,time
from pathlib import Path
A=Path(__file__).resolve().parent;R=A.parents[2]; S=Path(os.environ["REPAIR_SCRATCH"])/"lorene"
P=Path.home()/"ns_cowling_wt/backups/full-gr-general-modes-v1-20261201/G22_300e1d91/packets"
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
L=1.4766250385;G=6.6738e-11;rho=1.66e17;c=299792458.;runit=1e4;gl=G*rho*(runit/c)**2
K=100*L*L*gl/100;hc=math.log1p(2*100*.00128)
ids=["id_BU0_401","rns_slow1_401","rns_slow2_401"]
jobs=[]
for id in ids:
 m=json.loads((P/(id+".json")).read_text());g=m["globals"];freq=g["Omega"]*c/(L*1000*2*math.pi)
 for nr,nt in [(33,17),(41,21)]:
  jobs.append(dict(id=id,nr=nr,nt=nt,freq=freq,manifest_sha256=sha(P/(id+".json")),reference=g))

for fac in (.25,.5):
 for nr,nt in [(33,17),(41,21)]:
  j=next(z for z in jobs if z["id"]=="rns_slow1_401").copy();j.update(id=f"small_{fac}",nr=nr,nt=nt,freq=j["freq"]*fac);jobs.append(j)
out={"units":dict(K=K,hc=hc,lorene_ggrav=gl,L_km=L),"jobs":jobs,"binary_sha256":sha(S/"nrotstar_far"),"rows":[]}
for j in jobs:
 id=j["id"];nr=j["nr"];nt=j["nt"];freq=j["freq"]
 folder=S/"far_runs"/f"{id}_{nr}_{nt}";folder.mkdir(parents=True,exist_ok=False)
 par=f"""# physics
1
{hc:.17g}
{freq:.17g}
1.
1.6
# computation
400
1.e-10
10
{min(freq*.4,300):.17g}
10
40
1
0.3
1800
0.001
2000
0.5
0.5
4
1.5
1.e-14
0
# grids
3
1
1
{nt}
1
# grid sizes
{nr} 0.
{nr} 1.
{nr} 2.
"""
 (folder/"par_rot.d").write_text(par);(folder/"par_eos.d").write_text(f"1\nStar EOS\n2.\n{K:.17g}\n1.\n")
 env=os.environ.copy();env["LD_LIBRARY_PATH"]=str(S/"root/usr/lib/x86_64-linux-gnu")
 with (folder/"stdout.log").open("w") as f:
  cp=subprocess.run(["timeout","90",str(S/"nrotstar_far")],cwd=folder,env=env,stdout=f,stderr=subprocess.STDOUT)
 l=(folder/"stdout.log").read_text(errors="replace").splitlines();v=[x for x in l if x.startswith("REPAIR_GLOBAL ")]
 row=dict(id=id,nr=nr,nt=nt,freq=freq,exit=cp.returncode,log_sha256=sha(folder/"stdout.log"),parameter_hashes={k:sha(folder/k) for k in ("par_eos.d","par_rot.d")})
 if len(v)==1:
  mg,mb,jj,re,rei,rpi,omega,gr2,gr3=map(float,v[0].split()[1:])
  g=dict(M=mg*gl*10/L,Mb=mb*gl*10/L,J=jj*gl*100/L**2,Re=re*10/L,re=rei*10/L,rp=rpi*10/L,Omega=omega*L/10,grv2=gr2,grv3=gr3)
  ref=j["reference"];rp=ref["re"]*ref["axis_ratio"];rel={k:(abs(g[k]/ref[k]-1) if ref[k] else abs(g[k])) for k in ("M","Mb","J","Re","re","Omega")};rel["rp"]=abs(g["rp"]/rp-1)
  row.update(globals=g,relative=rel)
  row["far"]=[list(map(float,x.split()[1:])) for x in l if x.startswith("REPAIR_FAR ")]
  assert len(row["far"])==153
 out["rows"].append(row);(A/"lorene_far_results.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
 print(id,nr,cp.returncode,row.get("globals"),row.get("relative"),flush=True)
 if cp.returncode or not v: print("FAIL",l[-8:],flush=True)
