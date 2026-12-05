"""Independent field-value and selected strong-residual readback."""
import argparse,json,sys
from pathlib import Path
import numpy as np
import stability as s
from stability import q,p,c,m,a,cap,AZ,norm,rel
from importlib.util import spec_from_file_location, module_from_spec
spec=spec_from_file_location("g23_nonpoly_audit",s.PRE/"audit.py")
na=module_from_spec(spec);spec.loader.exec_module(na)
from audit_center import poly_radial

def sample_fields(st,target,coeffs,nq,third=False):
    L,pp,K,Q=st["L"],st["p"],st["K"],st["Q"]
    th,wg,_,P,*_=cap.angular(AZ,L,nq)
    _,V,*_=c.fluid_angular(AZ,L,th)
    chart=m.spherical_chart(q.CUT);shapes=[c.full_surface(st["bg"],t) for t in th]
    samples=(("core",0,(.041,.151,.317,.561,.843,.953)),
             ("fluid",0,(-.911,-.719,-.381,-.109)),
             ("gap",1,(.089,.281,.619,.891))) if third else (
             ("core",0,(.073,.233,.413,.697,.917)),("fluid",0,(-.827,-.573,-.239)),("gap",1,(.173,.427,.761)))
    ref={};fields={tag:{} for tag in coeffs}
    for label,side,ss in samples:
        vals={k:[] for k in coeffs};xis={k:[] for k in coeffs};rv=[];rx=[]
        for z in ss:
            for j,t in enumerate(th):
                r=q.CUT*z if label=="core" else chart(shapes[j],side,z)[0]
                w=np.sqrt(wg[j]/len(ss))
                E,T,*_=cap.frame_jets(r,t);fr=c.fluid_frames(r,t)[0]
                g=st["maps"][side].fields((r,t))[0]
                psi,xi=target.psi_xi(r,t,side)
                refh=cap.pack(cap.trace_reverse(g,psi))
                rv.append(w*np.linalg.solve(T,refh))
                if side==0:rx.append(w*np.linalg.solve(fr,xi))
                # Evaluate the polynomial expansion independently of all
                # assembled matrix columns or physical_basis() jets.
                R=poly_radial(st["ell"],pp,r,st["R"])[0]
                X=target.surface(t);b=(r-X)/(c.INNER-X);b=b*b*(3-2*b)
                for tag,x in coeffs.items():
                    u=np.einsum("jp,jp->j",R,x[:Q*pp].reshape(Q,pp))
                    if side==1:u[:K]+=b*np.einsum("jp,jp->j",R[:K],x[Q*pp:].reshape(K,pp))
                    h=cap.pack(cap.trace_reverse(g,cap.unpack(T@P[j]@u[:K])))
                    vals[tag].append(w*np.linalg.solve(T,h))
                    if side==0:xis[tag].append(w*(V[j]@u[K:]))
        ref[label+"_metric"]=np.asarray(rv)
        if side==0:ref[label+"_xi"]=np.asarray(rx)
        for tag in coeffs:
            fields[tag][label+"_metric"]=np.asarray(vals[tag])
            if side==0:fields[tag][label+"_xi"]=np.asarray(xis[tag])
    return ref,fields

def run(packets,folder,out,kind,pp):
    data=json.loads((folder/"stability.json").read_text())
    row=next(r for r in data["rows"] if r["kind"]==kind and r["p"]==pp)
    bg,ext,ids=q.load_ext(packets,s.PRE)
    assert data["interpolation_identity"]==bg.identity and data["exterior"]=={str(k):v for k,v in ids.items()}
    st=p.make_state(bg,6,pp,q.NR,q.NQ,ext[6],q.CUT);target=q.Target(bg,ext[6],kind)
    key=f"{kind}_L6_p{pp}"
    with np.load(folder/"solutions.npz",allow_pickle=False) as z:
        tags=list(s.VARIANTS)+["field_fit","perturbed","weak_mode"]+["delta_"+k for k in s.GROUPS]
        coeff={t:z[key+"_"+t] for t in tags}
    def measure(ref,fields):
        e={t:{k:rel(v[k],ref[k]) for k in s.FIELDS} for t,v in fields.items() if t in s.VARIANTS or t=="field_fit"}
        gain=float(np.sqrt(sum((norm(fields["perturbed"][k]-fields["base"][k])/norm(ref[k]))**2 for k in s.FIELDS[3:]))/row["perturbation"]["eps"])
        weak={k:norm(fields["weak_mode"][k])/norm(ref[k]) for k in s.FIELDS}
        corrections={group:{k:norm(fields["delta_"+group][k])/norm(ref[k]) for k in s.FIELDS} for group in s.GROUPS}
        # Signed projections of individual corrections on the total output
        # correction; sum=1 up to roundoff, even with cancellation.
        signed={}
        for k in s.FIELDS:
            total=fields["base"][k]-fields["field_fit"][k]
            den=np.vdot(total,total).real
            signed[k]={g:float(np.vdot(total,fields["delta_"+g][k]).real/max(den,1e-30)) for g in s.GROUPS}
        return dict(errors=e,perturbation_gain=gain,weak_fields=weak,corrections=corrections,correction_signed_shares=signed,reference_norms={k:norm(ref[k]) for k in s.FIELDS})
    ref,fields=sample_fields(st,target,coeff,25);direct=measure(ref,fields)
    thirdref,thirdfields=sample_fields(st,target,coeff,31,True);third=measure(thirdref,thirdfields)
    err=0.
    for t in s.VARIANTS:
        expected=row["variants"][t]["test"]
        d={k+"_metric":v for k,v in expected["metric_error"].items()}
        d.update({k+"_xi":v for k,v in expected["displacement_error"].items()})
        err=max(err,max(abs(d[k]-direct["errors"][t][k]) for k in s.FIELDS))
    gerr=abs(direct["perturbation_gain"]-row["perturbation"]["observed_gain"])/row["perturbation"]["observed_gain"]
    cerr=max(abs(direct["corrections"][group][k]-row["correction_decomposition"][group]["field_correction"][k]) for group in s.GROUPS for k in s.FIELDS)
    result=dict(kind=kind,p=pp,L=6,identity=bg.identity,direct=direct,third_grid=third,
                max_field_error_difference=err,perturbation_gain_relative_difference=gerr,
                correction_norm_difference=cerr)
    # Baseline and fixed predeclared Euler x10 contrast, direct analytic PDE
    # readback on a third grid. The third grid is not used to select weights.
    strong={}
    for tag in ("base","Euler_x10") if pp==8 else ("base",):
        strong[tag]=na.readback(st,coeff[tag],target,31,True)
        print(key,tag,"third analytic residual",strong[tag]["analytic"]["weighted"],flush=True)
    result["third_strong"]=strong
    out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(key,"field diff",err,"gain diff",gerr,"correction diff",cerr,"third field errors",third["errors"],flush=True)
if __name__=="__main__":
    cli=argparse.ArgumentParser();cli.add_argument("packets",type=Path);cli.add_argument("folder",type=Path);cli.add_argument("out",type=Path);cli.add_argument("kind");cli.add_argument("p",type=int)
    z=cli.parse_args();run(z.packets,z.folder,z.out,z.kind,z.p)
