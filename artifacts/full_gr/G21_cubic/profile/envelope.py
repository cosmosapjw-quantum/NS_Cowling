"""Shared-centerline feasibility across overlapping weak tests, with independent field errors."""
import argparse
import hashlib
import io
import json
import tarfile
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.interpolate import CubicSpline
from figure_continuity import PANELS, SHELLS, TAR_SHA, background, build_backgrounds, geometry, load_paths


def hat_integrals(x,weight,u):
    j=np.searchsorted(u,x)-1
    if min(j)<0 or max(j)>=len(u)-1:
        raise ValueError("quadrature outside the traced curve")
    t=(x-u[j])/(u[j+1]-u[j])
    return np.bincount(j,weights=weight*(1-t),minlength=len(u))+np.bincount(j+1,weights=weight*t,minlength=len(u))


def matrices(rows,W,V,ell):
    w0=[];w1=[];v0=[]
    for x,weights,psi,dpsi,_,a,_,_,p,_ in rows:
        w0.append(hat_integrals(x,-weights*dpsi*x*a,W[0]))
        w1.append(hat_integrals(x,weights*psi*x*a*p,W[0]))
        v0.append(hat_integrals(x,-weights*ell*(ell+1)*psi*a,V[0]))
    return [np.array(j) for j in (w0,w1,v0)]


def horizontal_envelope(pair):
    x,y=pair
    slopes=np.abs(np.diff(y)/np.diff(x))/1680
    return np.maximum(np.r_[slopes[0],slopes],np.r_[slopes,slopes[-1]])


def needed_units(parts,W,V,beta,with_x):
    # Min t such that M(y+d)=0, |d_j| <= t+local_horizontal_allowance.
    # These are allowed perturbations of values on the chosen interpolation
    # grid, with extra allowance for an abscissa displacement of 1/1680.
    m=np.hstack((parts[0]+beta*parts[1],parts[2]))
    m/=np.linalg.norm(m,axis=1)[:,None]
    y=np.r_[W[1],V[1]]
    n=len(y)
    ex=np.r_[horizontal_envelope(W),horizontal_envelope(V)] if with_x else np.zeros(n)
    limits=np.vstack((np.eye(n),-np.eye(n)))
    res=linprog(np.r_[np.zeros(n),1.],
        A_ub=np.column_stack((limits,-np.ones(2*n))), b_ub=np.tile(ex,2),
        A_eq=np.column_stack((m,np.zeros(len(m)))),b_eq=-m@y,
        bounds=[(None,None)]*n+[(0,None)],method="highs")
    if not res.success:
        raise RuntimeError(res.message)
    return float(res.fun)


def fit_gain(parts,W,V):
    # Hold the common pair's radial powers fixed but allow relative V gain.
    a,b,c=parts
    b=b@W[1]; c=c@V[1]; rhs=-a@W[1]-c
    mat=np.column_stack((b,c))
    scale=np.linalg.norm(mat,axis=1)
    beta,gain=np.linalg.lstsq(mat/scale[:,None],rhs/scale,rcond=None)[0]
    dis=a@W[1]+c
    return dict(beta=beta,V_relative_gain=1+gain,pure_gain_if_beta_zero=1-c@dis/(c@c))


def one(rows,W,V,ell):
    parts=matrices(rows,W,V,ell)
    def profile(beta,xunc=True):
        return needed_units(parts,W,V,beta,xunc)
    return dict(physical_no_abscissa=profile(0,False), lapse_no_abscissa=profile(1,False),
                physical_abscissa_allow=profile(0),lapse_abscissa_allow=profile(1),
                joint_gain=fit_gain(parts,W,V))


def synthetic(rows,n,ell,beta):
    # Known smooth W vanishes quadratically at the surface. Generate V from
    # the prescribed differential law before resampling either field. A'/A
    # is independently obtained by differentiating a dense cubic spline.
    x=np.linspace(0,1,101)
    grid=np.linspace(.001,.999,650)
    get=background(n)
    a,_,_,g,_=get(grid)
    f=CubicSpline(grid,a); g=CubicSpline(grid,g)
    w=x**(ell+1)*(1-x)**2
    dx=(ell+1)*x**ell*(1-x)**2-2*x**(ell+1)*(1-x)
    v=np.zeros_like(w)
    u=x[1:-1]; sl=slice(1,-1)
    v[sl]=(u*dx[sl]+(1+u*f(u,1)/f(u)+beta*u*g(u))*w[sl])/(ell*(ell+1))
    scale=450/max(abs(w))
    W=x,np.round(scale*w); V=x,np.round(scale*v)
    return one(rows,W,V,ell)


def main(source, output):
    raw=source.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=TAR_SHA:
        raise ValueError("wrong source archive")
    cache=build_backgrounds()
    records=[]
    with tarfile.open(fileobj=io.BytesIO(raw)) as archive:
        for name,(family,n,y0,fields) in PANELS.items():
            paths=load_paths(archive,name)
            for l,(wi,vi) in fields.items():
                W,V=(geometry(paths[i],y0,True,1) for i in (wi,vi))
                records.append(dict(panel=name,ell=l,n=n,**one(cache[n],W,V,l)))
    synth=[dict(n=n,exact_beta=beta,**synthetic(cache[n],n,3,beta)) for n in (0,1) for beta in (0,1)]
    for p in synth:
        if p[("physical" if p["exact_beta"]==0 else "lapse")+"_no_abscissa"] > 1:
            raise ValueError("Weak test did not recover the quantized synthetic solution")
    output.write_text(json.dumps(dict(archive_sha256=TAR_SHA,shells=SHELLS,figures=records,
                    synthetic_quantized=synth),indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("source",type=Path)
    ap.add_argument("output",type=Path)
    args=ap.parse_args()
    main(args.source,args.output)
