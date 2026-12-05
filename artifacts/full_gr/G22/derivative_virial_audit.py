"""Separate source-grid even/odd oscillations from derivative evaluator.
No equilibrium solves or changes to the frozen matrix. The legacy GRV2
angular coefficient is compared with the continuum grad(nu)^2 identity.
"""
import json,sys
from pathlib import Path
import numpy as np
from scipy.interpolate import RectBivariateSpline
from finite_audit import einstein,virial,rel
from compose_modes.background_adapters import EquilibriumAdapter,FIELDS

def main():
    p=Path(sys.argv[1]);a=json.loads(Path("artifacts/full_gr/G22/finite_audit.json").read_text());out={}
    for id in sorted(a["cases"]):
        b=EquilibriumAdapter.load(p/(id+".json"))
        x0=b._spl;rows={}
        for mode in ("all","even","odd"):
            if mode!="all":
                ix=slice(0 if mode=="even" else 1,None,2)
                b._spl={k:RectBivariateSpline(b.s[ix],b.mu,b.data[k][ix],kx=3,ky=3,s=0) for k in FIELDS[:4]}
            else:b._spl=x0
            rows[mode]=[dict(x=x,theta=t,norm=float(np.linalg.norm(einstein(b,x,t,.002))),matrix=einstein(b,x,t,.002).tolist()) for x,t in ((.3,.7),(.5,1.1),(1.5,.7),(2.,1.2))]
        b._spl=x0
        # Integral of the extra 3/4 angular gradient term in the
        # legacy RNS diagnostic. nu=(rho+gamma)/2, so both derivatives
        # of rho+gamma enter |grad nu|² with factor 1/4.
        from finite_audit import nodes
        q,w=nodes(4);t,wt=nodes(96,0,np.pi/2);ds=np.diff(b.s)
        s=(b.s[:-1,None]+ds[:,None]*q).ravel()
        ws=(ds[:,None]*w).ravel()
        ss,tt=np.meshgrid(s,t,indexing="ij");mu=np.cos(tt)
        rm,gm,_,_=b.potentials(ss,mu,dm=1)
        extra=float(np.sum(ws[:,None]*wt[None,:]*.75*(1-mu**2)*(gm+rm)**2/(ss*(1-ss))))
        x,y=a["cases"][id]["virial4"]["integrals"][:2]
        out[id]=dict(derivatives=rows,legacy_GRV2=abs(1-x/y),continuum_GRV2=abs(1-x/(y-extra)),extra_angular_gradient=extra)
        print(id,"E",[max(x["norm"] for x in rows[k]) for k in rows],"GRV2",out[id]["legacy_GRV2"],out[id]["continuum_GRV2"],flush=True)
    Path("artifacts/full_gr/G22/derivative_virial_audit.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
if __name__=="__main__":main()
