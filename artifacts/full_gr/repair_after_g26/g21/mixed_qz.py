"""Direct square generalized eigenproblem for axial-led LFA hybrid branches.

Keep equally many axial and polar harmonics, terminating at an odd polar
degree. Collocate first-order vorticity and continuity rows at N interior
nodes and replace the last bulk metric row with the exact Robin condition.
Compare physical baryon-flux rows with the printed enthalpy-density rows.
No scanned kappa or nonlinear fit. Exterior, basis and two vorticity
equations are shared with the existing production pencil.
"""
from argparse import ArgumentParser
from importlib.util import module_from_spec,spec_from_file_location
import json
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory
from xml.etree import ElementTree
import numpy as np
from scipy.linalg import eig
from compose_modes.background import solve_background
from compose_modes.rotating_modes import Pencil,RestMassPolytrope,SlowRotationBackground,sample_background

DIR=Path(__file__).parent
ROOT=DIR.parents[3]
spec=spec_from_file_location("g21_figure",ROOT/"artifacts/full_gr/followup_20261202/g21/figure_pencil.py")
figure=module_from_spec(spec)
spec.loader.exec_module(figure)


def extra_fig7(pdf,x):
    with TemporaryDirectory() as tmp:
        svg=Path(tmp)/"p26.svg"
        subprocess.run(["pdftocairo","-f","26","-l","26","-svg",pdf,svg],check=True)
        root=ElementTree.parse(svg)
    out={}
    for path in root.iter():
        d=path.get("d","")
        if (path.get("stroke-width")!="3.94191" or path.get("stroke-dasharray")
                or not d.startswith("M 3362.539062 5178.046875") or len(d)<1000):
            continue
        a=np.array(re.findall(r"-?\d+(?:\.\d+)?",d),float).reshape(-1,2)
        xx=2*(a[:,0]-3362.539062)/(5018.164062-3362.539062)
        yy=.02*(a[:,1]-5178.046875)/(5638.28125-5178.046875)
        key="RH13" if yy.min()<-.001 else "RH15"
        out[key]=np.interp(x,xx,yy/(10 if key=="RH15" else 1))
    if set(out)!={"RH13","RH15"}:
        raise ValueError("unresolved auxiliary figure paths")
    return out


def layout(c,L,n,x,kind,square=True):
    p=Pencil(c,2,L+1,n,x,project=False)
    fields=[f for f in p.fields if f[1]<=L]
    cols=np.concatenate([np.arange(p.sl[f].start,p.sl[f].stop) for f in fields])
    lab=np.array(p.blocks)
    select=np.array([int(s.split(":")[1])<=L for s in lab])
    for l in range(2,L,2):
        ix=np.where(lab==f"metric:{l}")[0]
        if square:
            select[ix[-1]]=False
    A=p.A.copy()
    diffs=[]
    # For the equilibrium n=1 EOS, H exp(Phi+Lambda) is exactly
    # a constant times n exp(Lambda). Compute its logarithmic derivative
    # from rest density and specific enthalpy. No supplied epsilon' or p'
    # enters the alternate continuity rows.
    z=p.samples
    rstar=c.tov.radius_km
    points=[c.tov.state_at_radius(float(t*rstar)) for t in x]
    dlogn=np.array([-v.dPhi_dr*rstar/(-np.expm1(-v.h)) for v in points])
    dlam=np.array([v.dLambda_dr*rstar for v in points])
    for l in range(3,L+1,2):
        ix=np.where(lab==f"continuity:{l}")[0]
        V=p.basis["V",l][0]
        W,dW=p.basis["W",l][:2]
        mat=np.zeros((len(x),p.cols))
        mat[:,p.sl["W",l]]=(1+x*(dlogn+dlam))[:,None]*W+x[:,None]*dW
        mat[:,p.sl["V",l]]=-l*(l+1)*V
        # Original residual divided by the same physical H/Hc, before
        # either set of collocation rows is numerically normalized.
        orig=A[ix]*p.scales[ix,None]*max(z["H"])/z["H"][:,None]
        diffs.append(np.max(abs(orig-mat))/np.max(abs(mat)))
        if kind=="baryon":
            A[ix]=mat if square else mat*(z["H"]/max(z["H"])/p.scales[ix])[:,None]
    return p,cols,select,A,max(diffs)


def solve(c,L,n,theta,fig,aux,xp,method="square"):
    # theta changes only the collocation nodes, testing nodal dependence.
    m=n if method=="square" else 3*n
    x=.5*(1-np.cos(np.pi*(np.arange(m)+theta)/m))
    p,cols,select,A,delta=layout(c,L,n,x,"baryon",square=method=="square")
    a=A[select][:,cols];b=-p.B[select][:,cols]
    row_scale=np.maximum(np.linalg.norm(a,axis=1),np.linalg.norm(b,axis=1)) if method=="square" else np.ones(len(a))
    a=a/row_scale[:,None];b=b/row_scale[:,None]
    cs=np.maximum(np.linalg.norm(a,axis=0),np.linalg.norm(b,axis=0))
    if method=="square":
        vals,vec=eig(a/cs,b/cs)
    else:
        # Shifted rectangular pencil projected onto the numerical column
        # space of A−shift*B. The sign convention in this function is
        # (A−kB)v=0. Check all unprojected equations off-grid afterwards.
        shift=.5
        u,s,vh=np.linalg.svd((a-shift*b)/cs,full_matrices=False)
        keep=s>5e-13*s[0]
        trial=vh[keep].T
        projected=(u[:,keep].T@(b/cs)@trial)/s[keep,None]
        vals,vec=eig(projected)
        with np.errstate(divide="ignore",invalid="ignore"):
            vals=shift+1/vals
        vec=trial@vec
    xval=.5*(1-np.cos(np.pi*(np.arange(2*n+5)+.37)/(2*n+5)))
    off=Pencil(c,2,L+1,n,xval,project=False)
    bg=sample_background(c,xp)
    candidates=[]
    for j,v in enumerate(vals):
        if not np.isfinite(v) or abs(v.imag)>2e-8 or not (.39<v.real<.46 or .55<v.real<.62):
            continue
        full=np.zeros(p.cols)
        full[cols]=vec[:,j].real/cs
        norm=p.norm@full
        if abs(norm)<1e-13*np.linalg.norm(full):
            continue
        full/=norm
        fields={f"{a}{l}":z for (a,l),z in p.profile(full,xp).items()}
        checks=off.validate(v.real,full)
        worst=max(abs(t) for key,t in checks.items() if int(key.split(":")[1])<=L)
        parity=None
        if fig:
            aa=figure.physical_dot(fields,fields,xp,bg)
            ab=figure.physical_dot(fields,fig,xp,bg)
            bb=figure.physical_dot(fig,fig,xp,bg)
            parity=dict(signed_fluid_overlap=float(ab/np.sqrt(aa*bb)),
                        relative_fluid_norm=float(np.sqrt(max(aa+bb-2*ab,0.)/bb)))
        h1={}
        if aux:
            for l in (3,5):
                hh=-16*np.pi*bg["H"]*bg["e2l"]*xp*fields[f"W{l}"]/(l*(l+1))
                ref=aux[f"RH1{l}"]
                h1[f"RH1{l}"]=dict(relative_l2=float(np.linalg.norm(hh-ref)/np.linalg.norm(ref)),
                                   signed_cosine=float(hh@ref/(np.linalg.norm(hh)*np.linalg.norm(ref))))
        candidates.append(dict(k=float(v.real),offgrid_max=float(worst),
                               qz_residual=float(np.linalg.norm((a-v.real*b)@(full[cols]))/
                                                 max(np.linalg.norm(a@full[cols]),1e-250)),
                               figure=parity,auxiliary=h1))
    return dict(method=method,L=L,n=n,theta=theta,bulk_row_derivative_relative_delta=delta,
                cols=len(cols),finite=int(np.isfinite(vals).sum()),candidates=candidates)


def main():
    parser=ArgumentParser()
    parser.add_argument("source_pdf",type=Path)
    args=parser.parse_args()
    xp=np.linspace(0,1,201)
    fig,_,_=figure.read_figure(args.source_pdf,xp)
    aux=extra_fig7(args.source_pdf,xp)
    out={"cases":[],"layout":"even axial to L-1, odd polar to L; unprojected generalized QZ, baryon flux mass row"}
    for h in (.23802194607133678,.28028507245107614):
        b=solve_background(RestMassPolytrope(160.7001460058232),central_h=h,rtol=1e-11,max_step_h=.002)
        c=SlowRotationBackground.solve(b,rtol=2e-11,step=.02)
        for method,L,n,t in ([("square",L,n,t) for L,n,t in ((5,7,.5),(7,8,.5),(9,10,.5),(11,12,.5),(11,12,.4),(13,14,.5))]+[("oversampled",L,n,.5) for L,n in ((7,8),(9,10),(11,12),(13,14),(15,16))]):
            row=solve(c,L,n,t,fig if h<.25 else None,aux if h<.25 else None,xp,method)
            row["C"]=b.compactness
            out["cases"].append(row)
            print(round(b.compactness,3),method,L,n,t,len(row["candidates"]),
                  [(q["k"],q["offgrid_max"]) for q in row["candidates"] if q["offgrid_max"]<.003],flush=True)
            (DIR/"mixed_qz.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
