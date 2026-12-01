import json,numpy as np
from pathlib import Path
from scipy import sparse
from run_force import Port
rs=json.load(open('radial_results.json'))['runs'];out=[]
for r in rs:
    P=Port(32,4,'N32_M4_full',r);s=1j*P.w0;q,raw,mom,df=P.response(s,True,True)
    res=[]
    for i in range(4):
      rhs=(P.al[:,None]*P.beta_source[i]*P.b[:,None]).ravel()
      v=(P.O[i]+s*sparse.eye(P.N*P.d,format='csr'))@df[i].ravel()
      res.append(float(np.linalg.norm(v-rhs)/np.linalg.norm(rhs)))
    out.append(dict(radial_mesh=r['N'],frequency=r['f'][0],Z=[q.real,q.imag],relative_linear_res=max(res)))
    print('PROJECTION',out[-1],flush=True)
Path('projection_audit.json').write_text(json.dumps(out,indent=2))
