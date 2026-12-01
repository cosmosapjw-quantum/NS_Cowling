"""Replay the actual G19 endpoint diagnostic with the separately built native point kernel."""
from pathlib import Path
import argparse,json,numpy as np
import compose_modes.background as mod
from compose_modes.background import BackgroundEOS,NativeKernel,solve_background
def probe(path):
    n=NativeKernel(path);orig=mod.solve_ivp;logs=[];seg=[]
    def observe(f,span,*args,**kw):
        s=orig(f,span,*args,**kw)
        delta=np.diff(s.y[0]);bad=np.where(delta<=0)[0]
        seg.append(dict(start=span[0],end=span[1],nfev=s.nfev,minimum_dx=float(delta.min()),
            bad=[dict(i=int(i),h=s.t[i:i+2].tolist(),x=s.y[0,i:i+2].tolist(),y=s.y[1,i:i+2].tolist(),dh=float(s.t[i+1]-s.t[i])) for i in bad],success=bool(s.success)))
        return s
    mod.solve_ivp=observe
    try:
        for step in (.01,.003):
            for name,k in [('native',n),('python',None)]:
                seg=[];e=BackgroundEOS.piecewise_css()
                try:
                    b=solve_background(e,central_h=.35,max_step_h=step,native_kernel=k)
                    row=dict(status='COMPLETED',summary=b.summary(),nfev=b.nfev)
                except ValueError as ex:
                    row=dict(status='NUMERICAL_FAILURE',reason=str(ex),nfev=sum(x['nfev'] for x in seg))
                row.update(backend=name,step=step,segments=seg);logs.append(row)
    finally:mod.solve_ivp=orig
    return dict(rows=logs,scope='same exact CSS model; native/Python with two max-step controls, instrumentation only')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--kernel',required=True);p.add_argument('--output',required=True);a=p.parse_args()
    Path(a.output).write_text(json.dumps(probe(a.kernel),indent=2)+'\n')
