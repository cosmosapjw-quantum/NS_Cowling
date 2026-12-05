"""Shell and fluid susceptibilities to the same unit outgoing-wedge forcing."""
import argparse
import json
from pathlib import Path
import numpy as np
from weak_shear import BackgroundEOS,MaterialModel,ShellWindow,FLUID,solve_background


def fields(model,grid,k,method):
    B,(c,s,o)=model.frames(k,method)
    force=np.zeros(len(B),dtype=complex)
    force[-1]=1
    a=np.linalg.solve(B,force)
    defect=np.linalg.norm(B@a-force)/(np.linalg.norm(B)*np.linalg.norm(a)+1)
    c,s,o=c@a[:2],s@a[:-3],o@a[-3:]
    j=3 if model.ratio else 2
    yi=np.vstack([c[:,:3],s[1:,[0,1,j]],o[-2::-1,:3]])
    xx,xx_shell=grid
    y=np.column_stack([np.interp(np.linspace(.01,.999,201),xx,v) for v in yi.T])
    vs=np.interp(np.linspace(.8,.98,201),xx_shell,s[:,4 if model.ratio else 3])
    return np.column_stack([y,vs]),float(defect)


def packet(model,center,radius,n,method):
    x=[np.array([model.b.state_at_enthalpy(float(h)).r_km/model.b.radius_km for h in gr]) for gr in model.grids]
    grid=np.concatenate([x[0],x[1][1:],x[2][-2::-1]]),x[1]
    sums=np.zeros((2,201,4),complex)
    err=0.
    for i in range(n):
        w=radius*np.exp(2j*np.pi*i/n)
        f,d=fields(model,grid,center+w,method)
        sums[0]+=w*f/n
        if i%2==0:
            sums[1]+=2*w*f/n
        err=max(err,d)
    return sums,err


def main():
    par=argparse.ArgumentParser()
    par.add_argument("run",type=Path)
    par.add_argument("--n",type=int,required=True)
    par.add_argument("--out",type=Path,required=True)
    par.add_argument("--method",choices=["ray","collocation"],required=True)
    args=par.parse_args()
    prev=json.loads(args.run.read_text())
    b=solve_background(BackgroundEOS.from_material(MaterialModel.analytic(quartic_mev=0.),
                  completion="declared_analytic_to_zero"),central_h=.15,max_step_h=.01)
    models=[("fluid",0)]+[(r['label'],r['ratio']) for r in prev['cases']]
    c=complex(*prev["cases"][0]["kf"])
    radius=prev["cases"][0]["disk"]["radius"]
    out=dict(source="unit last-row outgoing Zerilli wedge; common external drive chart and background",
        radial_steps=prev["n"],n=args.n,j=prev["harmonic"],center=[c.real,c.imag],radius=radius,
        exterior=args.method,quantities=["H1","K","W","shell V"],rows=[])
    for label,ratio in models:
        samples,bed=packet(ShellWindow(b,ratio,prev["n"]),c,radius,args.n,args.method)
        hi,lo=samples
        if label=="fluid":
            ref=hi
        rel=np.linalg.norm(hi-ref,axis=0)/np.linalg.norm(ref,axis=0)
        refinement=np.linalg.norm(hi-lo,axis=0)/np.linalg.norm(hi,axis=0)
        out["rows"].append(dict(label=label,ratio=ratio,relative_component_error=rel.tolist(),
                 angular_refinement=refinement.tolist(),max_linear_residual=bed,
                 field=np.stack([hi.real,hi.imag],axis=-1).tolist()))
        print(label,rel,refinement,bed,flush=True)
        args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
