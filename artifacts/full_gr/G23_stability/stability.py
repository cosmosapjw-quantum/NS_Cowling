"""G23 fixed-target field-norm conditioning and residual-block sensitivity.
Research-only: preserve hard constraints, same background, sources and samples.
"""
import argparse,json,sys,time
from pathlib import Path
import numpy as np
from scipy.linalg import svd,qr,solve_triangular,lstsq
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"G23_nonpoly"))
import convergence as q
from convergence import p,c,m,a,cap,W,AZ,norm,rel,sha
PRE=HERE.parent/"G23_nonpoly"
FIELDS=("core_metric","fluid_metric","gap_metric","core_xi","fluid_xi")
GROUPS={
 "Einstein":("core_E","fluid_E","gap_E","surface_normal_E"),
 "reduced":("core_D","fluid_D","gap_D"),
 "gauge":("core_Z","fluid_Z","gap_Z","inner_Z","surface_J"),
 "Euler":("core_Euler","fluid_Euler","surface_Euler"),
}
VARIANTS={
 "base":{},
 "Euler_x0.1":{"Euler":.1},
 "Euler_x10":{"Euler":10.},
 "Euler_x100":{"Euler":100.},
 "no_reduced":{"reduced":0.},
 "gauge_x10":{"gauge":10.},
 "Einstein_x10":{"Einstein":10.},
}
def fieldmat(A,f,keys=FIELDS):
    return np.vstack([A[k]/max(norm(f[k]),1e-30) for k in keys])

def field_errors(A,f,x):
    return {k:rel(A[k]@x,f[k]) for k in FIELDS}

def scaled_stack(A,f,multipliers):
    weights=dict(p.WEIGHTS)
    for group,w in multipliers.items():
        for k in GROUPS[group]:weights[k]*=w
    assert set(sum((list(v) for v in GROUPS.values()),[]))==set(weights)
    mats=[];rhs=[];slices={};i=0
    for k,w in weights.items():
        if w==0:continue
        mats.append(w*A[k]);rhs.append(w*f[k])
        slices[k]=slice(i,i+len(f[k]));i+=len(f[k])
    return np.vstack(mats),np.concatenate(rhs),slices

def hard_space(H,b,A):
    s=np.maximum(np.linalg.norm(A,axis=0),1e-14)
    hs=H/s[None,:];rs=np.maximum(np.linalg.norm(hs,axis=1),1e-30)
    U,d,Vh=svd(hs/rs[:,None],full_matrices=True)
    rank=int(np.count_nonzero(d>d[0]*1e-11))
    xp=(Vh[:rank].conj().T@((U[:,:rank].conj().T@(b/rs))/d[:rank]))/s
    Z=Vh[rank:].conj().T/s[:,None]
    return xp,Z,dict(rank=rank,rows=len(b),nullity=Z.shape[1],
        scaled_particular=norm((H@xp-b)/rs),scaled_null=norm((H@Z)/rs[:,None]),
        hard_condition=float(d[0]/d[rank-1]))

def whiten(Z,F):
    # Direct QR, not F^*F, so no condition number squaring.
    Q,R=qr(F@Z,mode="economic")
    Zf=solve_triangular(R.T,Z.T,lower=True).T
    s=svd(R,compute_uv=False)
    return Zf,dict(field_map_condition=float(s[0]/s[-1]),min_sv=float(s[-1]),
        max_sv=float(s[0]),qr_reconstruction=rel(Q@R,F@Z),
        orthonormal_error=norm((F@Zf).conj().T@(F@Zf)-np.eye(Zf.shape[1])))

def solve_small(A,b,Z,xp):
    AQ=A@Z;rr=b-A@xp
    # Use QR first for a compact SVD; preserve the original least squares problem.
    U,R=qr(AQ,mode="economic")
    u,s,vh=svd(R,full_matrices=False)
    rank=int(np.count_nonzero(s>s[0]*1e-12))
    assert rank==Z.shape[1]
    V=vh.conj().T
    y=V@((u.conj().T@(U.conj().T@rr))/s)
    x=xp+Z@y
    r=A@x-b
    return x,dict(rank=rank,condition=float(s[0]/s[-1]),min_sv=float(s[-1]),max_sv=float(s[0]),
                  residual=norm(r),stationarity=norm(AQ.conj().T@r)/max(norm(AQ)*norm(r),1e-30)),(U,u,s,V)

def gain(E,Z,V,s):
    # Right singular response, U is an isometry, so no need to form full A^+.
    B=E@(Z@V)/s[None,:]
    _,g,vh=svd(B,full_matrices=False)
    return float(g[0]),vh[0].conj(),B

def compare(A,f,H,b,x,xref):
    return dict(coefficient_relative=rel(x,xref),field_relative_difference={
        k:norm(A[k]@(x-xref))/max(norm(f[k]),1e-30) for k in FIELDS},hard_residual=norm(H@x-b))

def run(packets,out):
    bg,ext,ids=q.load_ext(packets,PRE)
    prev=json.loads((PRE/"convergence.json").read_text())
    assert prev["interpolation_identity"]==bg.identity and prev["exterior"]=={str(k):v for k,v in ids.items()}
    targets={k:q.Target(bg,ext[6],k) for k in ("radial","angular")}
    stmax=p.make_state(bg,q.L_MAX,q.P_MAX,q.NR,q.NQ,ext[6],q.CUT)
    A,F,jump=q.collect(stmax,targets,False)
    V,G,jump2=q.collect(stmax,targets,True)
    assert max(jump,jump2)<1e-10
    print("assembly complete",stmax["size"],flush=True)
    rows=[];raw={}
    lookup={(r["kind"],r["L"],r["p"]):r for r in prev["rows"]}
    with np.load(PRE/"solutions.npz",allow_pickle=False) as prior:
        for kind,pp in (("radial",6),("radial",8),("angular",8)):
            key=f"{kind}_L6_p{pp}"
            st=p.make_state(bg,6,pp,q.NR,q.NQ,ext[6],q.CUT)
            idx=q.selection(stmax,st)
            S={k:x[:,idx] for k,x in A.items()};T={k:x[:,idx] for k,x in V.items()}
            f=F[(kind,.0003)];g=G[(kind,.0003)]
            H,b,tr,dr=p.boundary(st);J,j,E,e=q.projections(S,f,6,q.NQ)
            H=np.vstack([H,J,E]);b=np.r_[b,j,e]
            R,r,sl=scaled_stack(S,f,{})
            xp,Z,hard=hard_space(H,b,R)
            FM=fieldmat(S,f);FV=fieldmat(T,g)
            Zf,winfo=whiten(Z,FM)
            xc,ci,cfac=solve_small(R,r,Z,xp)
            xw,wi,wfac=solve_small(R,r,Zf,xp)
            U,u,s,Vh=wfac
            xprev=prior[key]
            prev_metrics=lookup[(kind,6,pp)]["test"]
            baseline=q.metrics(T,g,xw)
            replay=max(abs(baseline[k]-v)/max(1.,abs(v)) for k,v in prev_metrics.items() if isinstance(v,float))
            replay=max(replay,max(abs(baseline[k][j]-v) for k in ("metric_error","displacement_error") for j,v in prev_metrics[k].items()))
            # Hard-feasible best field-value fit, unlike earlier outer-only fit.
            z,_,rank,sv=lstsq(FM@Zf,np.concatenate([f[k]/max(norm(f[k]),1e-30) for k in FIELDS])-FM@xp,cond=1e-12)
            xf=xp+Zf@z
            assert rank==Zf.shape[1]
            fieldfit=dict(test=q.metrics(T,g,xf),train=q.metrics(S,f,xf),hard_residual=norm(H@xf-b))
            # Decompose the correction from a hard-feasible field fit to the
            # PDE fit. The hard constraints do not vary in this comparison.
            wres=r-R@xf
            dsum=np.zeros_like(xw)
            parts={}
            ZV=Zf@Vh
            for group,keys in GROUPS.items():
                d=np.zeros_like(wres)
                for k in keys:d[sl[k]]=wres[sl[k]]
                delta=ZV@((u.conj().T@(U.conj().T@d))/s)
                dsum+=delta
                parts[group]=dict(input_norm=norm(d),field_correction={
                    k:norm(T[k]@delta)/max(norm(g[k]),1e-30) for k in FIELDS})
                raw[key+"_delta_"+group]=delta
            decomposition=norm(dsum-(xw-xf))/max(norm(xw-xf),1e-30)
            # Absolute output gain per unit weighted RHS error (relative output
            # field norms). Same constraint source, same weighted residual.
            gains={};dirs={}
            for group,keys in (("metric",FIELDS[:3]),("displacement",FIELDS[3:]),("all",FIELDS)):
                Etest=fieldmat(T,g,keys)
                gg,v,B=gain(Etest,Zf,Vh,s)
                gains[group]=gg;dirs[group]=v
            # Smallest singular vector of the field-normalized system; diagnose
            # physically observable content, rather than coefficient magnitude.
            weak=ZV[:,-1];weakout={k:norm(T[k]@weak)/max(norm(g[k]),1e-30) for k in FIELDS}
            weakblocks={k:norm(p.WEIGHTS[k]*S[k]@weak) for k in p.WEIGHTS}
            # Direct perturbation check: normalized worst displacement direction
            # in actual weighted RHS space, re-solve with an independent driver.
            v=dirs["displacement"];eta=U@(u@v)
            eps=1e-7
            zz,_,rr,_=lstsq(R@Zf,r+eps*eta-R@xp,cond=1e-12,lapack_driver="gelsd")
            pert=xp+Zf@zz
            observed=norm(fieldmat(T,g,FIELDS[3:])@(pert-xw))/eps
            # Compare baseline physical gain under original column scaling as
            # an invariant, not a mere comparison of coefficient condition.
            _,_,cs,cV=cfac
            cg,_,_=gain(fieldmat(T,g,FIELDS[3:]),Z,cV,cs)
            variants={}
            for tag,mult in VARIANTS.items():
                if tag=="base":xx,ii=xw,wi
                else:
                    AA,bb,_=scaled_stack(S,f,mult)
                    xx,ii,fac=solve_small(AA,bb,Zf,xp)
                    del AA,bb,fac
                u0=tr@xx;du=dr@xx;aa=ext[6]["H"].conj().T@u0
                variants[tag]=dict(fit=ii,train=q.metrics(S,f,xx),test=q.metrics(T,g,xx),
                    hard_residual=norm(H@xx-b),outer_constraint=norm(ext[6]["C"]@u0),
                    outer_DtN=norm(du-ext[6]["TH"]@aa),outer_trace_norm=norm(u0),
                    outer_trace_error=norm(u0-targets[kind].outer))
                raw[key+"_"+tag]=xx
                print(key,tag,"xi",variants[tag]["test"]["displacement_error"],"metric",variants[tag]["test"]["metric_error"],
                      "test",variants[tag]["test"]["weighted"],"condition",ii["condition"],flush=True)
            row=dict(kind=kind,L=6,p=pp,unknowns=st["size"],hard=hard,whitening=winfo,
                column_scaled=ci,field_scaled=wi,preconditioner_comparison=compare(T,g,H,b,xw,xc),
                predecessor_replay=compare(T,g,H,b,xw,xprev),predecessor_metric_replay=replay,
                hard_feasible_field_fit=fieldfit,correction_decomposition=parts,decomposition_relative_error=decomposition,
                gains=gains,original_coordinate_displacement_gain=cg,weak_mode_fields=weakout,weak_mode_residual_blocks=weakblocks,
                perturbation=dict(eps=eps,input_norm=norm(eta),predicted_gain=gains["displacement"],
                    observed_gain=observed,relative_error=abs(observed-gains["displacement"])/gains["displacement"],
                    hard_residual=norm(H@pert-b)),variants=variants)
            rows.append(row)
            raw[key+"_field_fit"]=xf;raw[key+"_column_solution"]=xc;raw[key+"_weak_mode"]=weak
            raw[key+"_perturbed"]=pert;raw[key+"_spectrum_field"]=s;raw[key+"_spectrum_column"]=cs
            result=dict(schema="G23.stability.v1",packet=q.NAME,packet_sha256=bg.manifest["packet_sha256"],
                 interpolation_identity=bg.identity,exterior=prev["exterior"],W=[W.real,W.imag],m=AZ,
                 sampling=prev["sampling"],first_jet_matrix_jump=max(jump,jump2),variants=VARIANTS,groups=GROUPS,rows=rows)
            (out/"stability.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
            np.savez_compressed(out/"solutions.npz",**raw)
            print("diagnostics",key,"replay",replay,"whitening",winfo,"gain",gains,"column gain",cg,
                  "decomp",decomposition,"perturbation",row["perturbation"],flush=True)
            del S,T,R,FM,FV,Z,Zf,cfac,wfac,U,u,s,Vh,ZV
if __name__=="__main__":
    cli=argparse.ArgumentParser();cli.add_argument("packets",type=Path);cli.add_argument("out",type=Path)
    z=cli.parse_args();z.out.mkdir(parents=True,exist_ok=True);run(z.packets,z.out)
