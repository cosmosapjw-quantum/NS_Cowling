"""Digitization diagnostic of the published n=1,C=.15 Fig.3 vector U2 only.
Do not treat pixel/path accuracy as unrounded tabular eigenfunction data.
Continuation in tight frequency neighborhoods prevents wrong-branch switching."""
import os,json,re,hashlib,xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
from scipy.optimize import minimize_scalar
from compose_modes.rotating_modes import *
from compose_modes.background import solve_background
A=Path(__file__).parent;S=Path(os.environ["REPAIR_SCRATCH"])
h=.23802194607133678
b=solve_background(RestMassPolytrope(160.7001460058232),central_h=h,rtol=1e-11,max_step_h=.002)
c=SlowRotationBackground.solve(b,rtol=2e-11,step=.02)
# Right panel, thick solid black path ending at y=1; dashed Newtonian path excluded.
root=ET.parse(S/"LFA23.svg").getroot();curves=[]
for p in root.iter():
 d=p.get("d","")
 if p.get("stroke-width")!="4.60009" or p.get("stroke")!="rgb(0%, 0%, 0%)" or p.get("stroke-dasharray") or len(d)<1000:continue
 if not re.fullmatch(r"[ML0-9. -]+",d):continue
 v=np.array([float(t) for t in re.findall(r"-?\d+(?:\.\d+)?",d)]).reshape(-1,2)
 if v[0,0]>3300 and v[-1,1]>4700:curves.append(v)
assert len(curves)==1
v=curves[0];r=(v[:,0]-v[0,0])/(v[-1,0]-v[0,0]);U=(v[:,1]-v[0,1])/(v[-1,1]-v[0,1])
xp=np.linspace(0,1,101);ref=np.interp(xp,r,U)
out=dict(C=b.compactness,central_h=h,source="LFA Fig.3 n=1 C=.15 right panel, thick solid black U2 curve; U2(R)=1",
 source_sha256=hashlib.sha256((S/"LFA.pdf").read_bytes()).hexdigest(),svg_sha256=hashlib.sha256((S/"LFA23.svg").read_bytes()).hexdigest(),
 points=len(v),scope="vector digitization U2 only, not full independent eigenfunction certification",rows=[])
for L,n,M in [(10,16,32),(14,16,40),(18,16,44),(18,22,52)]:
 x=.5*(1-np.cos(np.pi*(np.arange(M)+.5)/M));p=Pencil(c,2,L,n,x)
 for name,br,anchor in [("r",(.587,.593),.5907),("i",(.430,.435),.4313)]:
  sol=minimize_scalar(lambda k:p.fit(k)[0],bounds=br,method="bounded",options={"xatol":2e-12})
  k=float(sol.x);er,a,rank=p.fit(k);pro=p.profile(a,xp);u=pro[("U",2)]
  row=dict(branch=name,L=L,n=n,kappa=k,reference=anchor,relative=abs(k/anchor-1),residual=er,rank=rank,edge_distance=min(k-br[0],br[1]-k),fit_calls=sol.nfev)
  if name=="r":
   row.update(U2_max_abs=float(np.max(abs(u-ref))),U2_L2_relative=float(np.linalg.norm(u-ref)/np.linalg.norm(ref)),U2_overlap=float(np.dot(u,ref)/(np.linalg.norm(u)*np.linalg.norm(ref))))
  out["rows"].append(row);print(row,flush=True)
(A/"g21_profile_probe.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
