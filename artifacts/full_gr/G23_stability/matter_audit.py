"""Gauge-dependent matter observables of saved solutions, not a mode classification."""
import argparse,json,sys
from pathlib import Path
import numpy as np
import stability as s
from stability import q,p,c,m,a,cap,W,AZ,norm,rel
old=q.old
from importlib.util import spec_from_file_location, module_from_spec
spec=spec_from_file_location("g23_nonpoly_audit",s.PRE/"audit.py")
na=module_from_spec(spec);spec.loader.exec_module(na)
from patch import fields,expand

def matter(pt,data):
    g,dg=pt.g,pt.dg;u,du=pt.u,pt.du
    hj,xj=fields(data);h,dh,ddh=expand(hj,W,AZ);xi,dxi,_=expand(xj,W,AZ)
    Lg=np.einsum("a,aij->ij",xi,dg)+dxi@g+g@dxi.T
    H=h+Lg;D=-.5*np.sum((pt.inv+np.outer(u,u))*H)
    n,pr=pt.n,pt.p
    de=(n+2*pr)*D-xi@(pt.dn+pt.dp);dp=2*pr*D-xi@pt.dp
    dU=u*(u@H@u)/2-xi@du+u@dxi
    uc=g@u;duc=h@u+g@dU
    dT=(de+dp)*np.outer(uc,uc)+(n+2*pr)*(np.outer(duc,uc)+np.outer(uc,duc))+dp*g+pr*h
    E,T,*_=cap.frame_jets(*pt.x)
    omega=u[3]/u[0];what=W-AZ*omega
    return dict(density=np.atleast_1d(de),pressure=np.atleast_1d(dp),velocity=E@dU,
        stress=np.linalg.solve(T,cap.pack(dT)),lagrangian_enthalpy=np.atleast_1d(pt.chi*D)),{
        "corotating_frequency":[float(what.real),float(what.imag)],
        "velocity_identity_error":norm(dU[1:3]+1j*u[0]*what*xi[1:3]),
        "stress_split_error":None,"dT":dT,"h":h,"dh":dh,"ddh":ddh}

def run(packets,folder,out,kind):
    bg,ext,_=q.load_ext(packets,s.PRE)
    st=p.make_state(bg,6,8,q.NR,q.NQ,ext[6],q.CUT);target=q.Target(bg,ext[6],kind)
    tags=("base","Euler_x0.1","Euler_x10","Euler_x100","no_reduced","gauge_x10","Einstein_x10","field_fit","weak_mode")
    with np.load(folder/"solutions.npz",allow_pickle=False) as z:
        xs={tag:z[f"{kind}_L6_p8_"+tag] for tag in tags}
    th,wg=cap.angular(AZ,6,19)[:2];shapes=[c.full_surface(bg,t) for t in th];chart=m.spherical_chart(q.CUT)
    results={};checks=[]
    for region,samples in (("core",(.151,.561,.843)),("fluid",(-.719,-.381,-.109))):
        accum={tag:{} for tag in (*tags,"reference")}
        for z in samples:
            for j,t in enumerate(th):
                r=q.CUT*z if region=="core" else chart(shapes[j],0,z)[0]
                pt=p.NormalizedPoint(st["maps"][0],np.array([r,t]),min(c.STEP,r/12))
                w=np.sqrt(wg[j]/len(samples))
                exact=na.analytic_target(pt,r,t,shapes[j],0,target)
                for tag in (*tags,"reference"):
                    data=exact if tag=="reference" else na.actual_jets(st,pt,r,t,shapes[j],0,xs[tag])
                    v,extra=matter(pt,data)
                    for k,y in v.items():accum[tag].setdefault(k,[]).append(w*y)
                    if tag in ("base","weak_mode","reference"):
                        # independently reconstruct delta G - E = 8 pi delta T.
                        dEin,_=old.linear_gravity(pt.g,pt.dg,pt.ddg,extra["h"],extra["dh"],extra["ddh"])
                        raw=pt.apply(data,W,AZ)[0][:10]
                        dT=extra.pop("dT");extra.pop("h");extra.pop("dh");extra.pop("ddh")
                        extra["stress_split_error"]=norm(cap.pack(dEin-8*np.pi*dT)-raw)
                        checks.append(dict(region=region,tag=tag,r=r,theta=t,**extra))
        ref=accum["reference"]
        results[region]=dict(reference_norm={k:norm(v) for k,v in ref.items()},
             errors={tag:{k:rel(np.asarray(v),np.asarray(ref[k])) for k,v in accum[tag].items()} for tag in tags if tag!="weak_mode"},
             weak_relative_norm={k:norm(v)/max(norm(ref[k]),1e-30) for k,v in accum["weak_mode"].items()})
    data=dict(kind=kind,L=6,p=8,identity=bg.identity,scope="Eulerian coordinate-gauge matter observables; not gauge invariant physical mode classification",
              sample_count=2*3*19,regions=results,checks=checks)
    out.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")
    print(kind,"matter checks",max(x["stress_split_error"] for x in checks),max(x["velocity_identity_error"] for x in checks),
          "corotating frequency",checks[0]["corotating_frequency"],flush=True)
    for k,v in results.items():print(k,v,flush=True)
if __name__=="__main__":
    cli=argparse.ArgumentParser();cli.add_argument("packets",type=Path);cli.add_argument("folder",type=Path);cli.add_argument("out",type=Path);cli.add_argument("kind");z=cli.parse_args();run(z.packets,z.folder,z.out,z.kind)
