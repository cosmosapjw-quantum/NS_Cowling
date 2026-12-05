"""Independent fixed-Omega LORENE comparison and slow-spin coefficient audit."""
from pathlib import Path
import json,numpy as np
A=Path(__file__).parent
d=json.loads((A/"lorene_results.json").read_text());far=json.loads((A/"lorene_far_results.json").read_text())
old=json.loads(Path("artifacts/full_gr/G22/finite_audit.json").read_text())
L=far["units"]["L_km"]
cases=[]
for name in ["id_BU0_401","id_BU4_401","id_BU8_401"]:
 a,b=sorted([r for r in d["rows"] if r["id"]==name],key=lambda r:r["nr"])
 assert a["exit"]==b["exit"]==0
 changes={k:abs(a["globals"][k]-b["globals"][k])/max(abs(b["globals"][k]),1e-15) for k in ["M","Mb","J","Re","re","rp"]}
 cases.append(dict(id=name,relative=b["relative"],fine=b["globals"],spectral_grid_relative=changes))
# asymptotic rho=nu-logB; gamma=nu+logB. Qraw from coefficient of P2/r^3.
# Integrate angular fit in even powers exactly on [0,1]. Fit in 1/r.
def moments(row):
 data=np.array(row["far"]).reshape(9,17,4);M=row["globals"]["M"]
 r=data[:,0,0]*10/L;mu=data[0,:,1]
 rho=data[:,:,2]-data[:,:,3];gamma=data[:,:,2]+data[:,:,3]
 x=mu**2
 integ=lambda co:sum(co[j]/(2*j+1) for j in range(len(co)))
 p2=lambda co:sum(.5*co[j]*(3/(2*j+3)-1/(2*j+1)) for j in range(len(co)))
 b=[];q=[]
 for i in range(9):
  b.append(integ(np.polynomial.polynomial.polyfit(x,np.expm1(gamma[i]),4))*r[i]**2/M**2)
  q.append(2.5*p2(np.polynomial.polynomial.polyfit(x,rho[i]-rho[i,0],4))*r[i]**3)
 vals=[]
 for start,degree in [(0,2),(2,2),(1,3),(3,2)]:
  bf=float(np.polynomial.polynomial.polyfit(1/r[start:],b[start:],degree)[0])
  qf=float(np.polynomial.polynomial.polyfit(1/r[start:],q[start:],degree)[0])
  vals.append(dict(start=start,degree=degree,b=bf,Qraw=qf,Q=qf+4/3*(.25+bf)*M**3))
 return vals
rows=[]
for v in far["rows"]:
 assert v["exit"]==0
 m=moments(v);rows.append(dict(id=v["id"],nr=v["nr"],globals=v["globals"],moments=m))
 print(v["id"],v["nr"],[(x["b"],x["Q"]) for x in m],flush=True)
fine=sorted([v for v in rows if v["nr"]==41],key=lambda v:v["globals"]["Omega"])
s=np.array([v["globals"]["Omega"] for v in fine]);M0=fine[0]["globals"]["M"];Re0=fine[0]["globals"]["Re"]
A2=s[1:]**2;scale=A2[-1]
c0={}
for key in ["M","Re","J","Q"]:
 if key in ("M","Re"): y=np.array([(v["globals"][key]-fine[0]["globals"][key])/v["globals"]["Omega"]**2 for v in fine[1:]])
 elif key=="J":y=np.array([v["globals"]["J"]/v["globals"]["Omega"] for v in fine[1:]])
 else:y=np.array([(v["moments"][0]["Q"]-fine[0]["moments"][0]["Q"])/v["globals"]["Omega"]**2 for v in fine[1:]])
 c0[key]=dict(fits=[float(np.polynomial.polynomial.polyfit(A2[:n]/scale,y[:n],min(n-1,2))[0]) for n in (2,3,4)],normalized_values=y.tolist())
prev={z["id"]:z for z in old["slow"]}
compare=[]
for v in fine:
 if v["id"] not in prev:continue
 p=prev[v["id"]]; g=v["globals"];o=g["Omega"]
 QQ=v["moments"][0]["Q"];rel={k:abs(p["Hartle"][k]/g[k]-1) for k in ["M","J","Re"]}
 rel["Q"]=abs(p["Hartle"]["Q"]/QQ-1)
 compare.append(dict(id=v["id"],Omega=o,Hartle=p["Hartle"],lorene={**g,"Q":QQ},relative=rel,heuristic=p["heuristic"],Q_window_spread=max(x["Q"] for x in v["moments"])-min(x["Q"] for x in v["moments"])))
out=dict(independent_uniform_cases=cases,independent_threshold=.002,independent_pass=all(max(v["relative"].values())<.002 for v in cases),
    slow_moments=rows,coefficient_extrapolation=c0,slow_comparison=compare,scope="LORENE independent spectral equilibrium; Q extracted from quasi-isotropic asymptotic moments, finite fit indicators not a rigorous bound")
(A/"g22_assess.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
print("coefficient",c0);print("compare",compare);print("independent",out["independent_pass"])
