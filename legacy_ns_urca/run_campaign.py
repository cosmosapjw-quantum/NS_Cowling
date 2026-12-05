"""Only orchestration: all EoS, TOV, reaction spectra and eigenmodes in native C++."""
import csv,subprocess,time,json,os,platform,sys
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
base=Path(__file__).resolve().parent; os.chdir(base); out=Path('results'); out.mkdir(exist_ok=True)
Ts=[.03,.06,.1,.16,.25,.4,.55,.7,.85,1.,1.2,1.5,2.]
# 3 masses: neither DU channel, electron only, both. Tinf>0.6 is exploratory.
cases=[]
for nc in [.43,.65,.8]:
 for i,T in enumerate(Ts):cases.append((f'm{nc:.2f}_T{i:02}',nc,384,T,.8,1.,1.,.1,.7))
for N in [64,128,256,512,768,1024]:cases.append((f'grid{N}',.8,N,.9,.8,1,1,.1,.7))
for mr in [.6,1.]:cases.append((f'mstar{mr}',.8,512,.9,mr,1,1,.1,.7))
for mult in [0,.1,10,1e6]:cases.append((f'factor{mult}',.8,512,.9,.8,mult,1,.1,.7))
cases.append(('electron_only',.8,512,.9,.8,1,0,.1,.7))
for ss,gg in [(.2,.6),(.1,.6),(.1,.8)]:cases.append((f'eos{ss}_{gg}',.8,512,.9,.8,1,1,ss,gg))
cases=[(*case,0.) for case in cases]
for nc in [.65,.8]:
 for T in [.7,.9,1.2]:
  for width in [-5.,1.,3.]:cases.append((f'threshold_{nc}_{T}_{width}',nc,512,T,.8,1.,1.,.1,.7,width))
for ss,gg in [(.1,.7),(.2,.6),(.1,.6),(.1,.8)]:
 nc=float(subprocess.check_output(['./solver','mass_nc','1.8',str(ss),str(gg)],text=True))
 cases.append((f'matchedmass_{ss}_{gg}',nc,512,.9,.8,1.,1.,ss,gg,0.))
def run(case):
 name,n,N,T,m,rate,mu,s,g,width=case; pref=str(out/name); argv=['./solver','run',str(n),str(N),str(T),pref,str(m),str(rate),str(mu),str(s),str(g),str(width)];start=time.perf_counter();res=subprocess.run(argv,capture_output=True,text=True); elapsed=time.perf_counter()-start
 (out/(name+'_stdout.csv')).write_text(res.stdout);(out/(name+'_stderr.log')).write_text(res.stderr)
 result={'name':name,'argv':argv,'exit':res.returncode,'seconds':elapsed,'soft':s,'gamma':g}
 rows=list(csv.DictReader(res.stdout.splitlines())) if res.returncode==0 else []
 for row in rows:row.update(name=name,soft=s,gamma=g,seconds=elapsed)
 return result,rows
start=time.perf_counter()
with ThreadPoolExecutor(max_workers=4) as pool: vals=list(pool.map(run,cases))
rows=[x for _,rs in vals for x in rs]; records=[r for r,_ in vals]
with (out/'campaign.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
(out/'runs.json').write_text(json.dumps({'runs':records,'python':sys.version,'platform':platform.platform(),'elapsed_s':time.perf_counter()-start},indent=2))
print('cases',len(cases),'successful',sum(x['exit']==0 for x in records),'rows',len(rows),'elapsed',time.perf_counter()-start)
for r in records:
 if r['exit']: print(r['name'],(out/(r['name']+'_stderr.log')).read_text())

if any(r['exit'] != 0 for r in records) or len(rows) != 6*len(cases): raise SystemExit(1)
