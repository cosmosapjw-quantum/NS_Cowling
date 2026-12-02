"""Weak shell tests of LFA 2002 original plotted centerlines; no stellar frequencies fitted."""
import argparse
import hashlib
import io
import json
import re
import sys
import tarfile
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline, PchipInterpolator
from scipy.optimize import minimize_scalar

from compose_modes.background import solve_background
from compose_modes.rotating_modes import RestMassPolytrope

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "G23_development/g21_bridge"))
from uniform_bridge import UniformInterior

TAR_SHA = "4ebe88a67d650637f95f2abaddf3cf0cbd3f566743e4a4c886c7743b13384dc4"
PATH = re.compile(r"^(-?\d+ -?\d+ m\n(?:-?\d+ -?\d+ l\n){50,})", re.M)
C = .15
SHELLS = [(.12,.62),(.22,.72),(.32,.82),(.42,.92),(.50,.96),(.12,.95)]
# Relative horizontal and vertical dispatch from the labelled xmgr panels.
# y-values in the weak equation are integer drawing coordinates with the origin
# subtracted. Common per-harmonic display gains cancel in the equation.
PANELS = {
    "f5a": ("sectoral", 0, 842., {3:(3,2)}), "f5b": ("sectoral", 1, 842., {3:(3,2)}),
    "f10a": ("axial_led_secondary", 0, 1075., {3:(1,0),5:(3,2)}),
    "f10b": ("axial_led_secondary", 1, 1075., {3:(1,0),5:(3,2)}),
    "f15a": ("polar_led",0,1075., {2:(1,0),4:(3,2)}),
    "f15b": ("polar_led",1,1075., {2:(1,0),4:(3,2)}),
}


def load_paths(archive, member):
    text = archive.extractfile(member+".eps").read().decode("latin1")
    paths = []
    for match in PATH.finditer(text):
        raw = np.array([list(map(float, s.split()[:2])) for s in match[1].splitlines()])
        if raw[0,0] != 434 or np.any(np.diff(raw[:,0]) <= 0):
            continue
        paths.append(raw)
    return paths


def background(n):
    star = UniformInterior(C) if n == 0 else solve_background(
        RestMassPolytrope(160.7001460058232), central_h=.23802194607133678,
        rtol=1e-11, max_step_h=.002)
    def sample(x):
        points = [star.state_at_radius(float(r*star.radius_km)) for r in x]
        H = np.array([p.epsilon+p.pressure for p in points])
        phi = np.array([p.Phi for p in points])
        lam = np.array([p.Lambda for p in points])
        g = np.array([p.dPhi_dr * star.radius_km for p in points])
        gl = np.array([(p.dPhi_dr+p.dLambda_dr)*star.radius_km for p in points])
        return H*np.exp(phi+lam), phi, lam, g, gl
    return sample


def geometry(raw, y0, nominal, stride):
    pts = raw[::stride]
    # The last V4 point of f15b clips at y=375 and x~.978; no integration
    # reaches it. For all other vertices x=j/100 rounds within one xmgr unit.
    x = (pts[:,0]-434.)/1680
    if nominal:
        grid = np.round(x*100)/100
        x = np.where(abs(grid-x) < 1.1/1680, grid, x)
    return x, pts[:,1]-y0


def interp(nodes, x, how="pchip"):
    u,y = nodes
    if x.min() < u[0] or x.max()>u[-1]:
        raise ValueError("outside original centerline")
    if how == "linear":
        return np.interp(x,u,y)
    return (PchipInterpolator if how=="pchip" else CubicSpline)(u,y)(x)


def build_backgrounds():
    # All quadratures use dimensionless x=r/R and lie strictly inside the star.
    g,w = np.polynomial.legendre.leggauss(6)
    cache = {}
    for n in (0,1):
        get = background(n)
        rows = []
        for lo,hi in SHELLS:
            edges = np.linspace(lo,hi,round((hi-lo)*100)+1)
            x = ((edges[:-1,None]+edges[1:,None])/2+np.diff(edges)[:,None]/2*g).ravel()
            weights = (np.diff(edges)[:,None]/2*w).ravel()
            y = (2*x-lo-hi)/(hi-lo)
            psi = (1-y*y)**3
            dpsi = -6*y*(1-y*y)**2*2/(hi-lo)
            ddpsi = -6*(1-y*y)*(1-5*y*y)*(2/(hi-lo))**2
            a, phi, lam, p, gl = get(x)
            rows.append((x,weights,psi,dpsi,ddpsi,a,phi,lam,p,gl))
        cache[n] = rows
    return cache


def local_input_error(nodes,x,ordinate_units):
    # Continuous piecewise-linear graph, independent bounded ordinate and
    # abscissa perturbations; slope maxima on neighbouring intervals suffice
    # since vertex intervals are wider than 2/1680. This bounds centerline
    # perturbations *within that class*, not the original solver's unknown error.
    u,y = nodes
    slopes = abs(np.diff(y)/np.diff(u))
    j = np.clip(np.searchsorted(u,x)-1,0,len(slopes)-1)
    slope = np.maximum.reduce([slopes[np.clip(j+k,0,len(slopes)-1)] for k in (-1,0,1)])
    return ordinate_units + slope/1680.


def observables(rows,W,V,ell,how):
    out = []
    for x,weights,psi,dpsi,_,a,_,_,p,_ in rows:
        w,v = interp(W,x,how),interp(V,x,how)
        term_w = -dpsi*x*a
        term_v = -ell*(ell+1)*psi*a
        gradient = psi*x*a*p
        b = weights@(term_w*w+term_v*v)
        g = weights@(gradient*w)
        power = weights@(psi*a*w)
        norm = weights@(abs(term_w*w)+abs(term_v*v))
        record=dict(b=b/norm,g=g/norm,power=power/norm,beta=-b/g)
        if how=="linear":
            for units in [1,3]:
                # 1 output unit per ordinate (coordinate quantization) or 3
                # units (quantization + 1/2 the four-unit pen linewidth).
                dw = local_input_error(W,x,units)
                dv = local_input_error(V,x,units)
                for beta in (0,1):
                    raw = weights@(abs(term_w+beta*gradient)*dw+abs(term_v)*dv)
                    record[f"margin_{units}_{beta}"]=(abs(b+beta*g)-raw)/norm
                record[f"bounds_{units}"] = [
                    (weights@(abs(term_w)*dw+abs(term_v)*dv))/norm,
                    (weights@(abs(gradient)*dw))/norm]
        out.append(record)
    return out


def summary(rows):
    b,g,power = np.array([(r["b"],r["g"],r["power"]) for r in rows]).T
    beta = -np.dot(b,g)/np.dot(g,g)
    design=np.stack((g,power),axis=1)
    coefs=np.linalg.lstsq(design,-b,rcond=None)[0]
    return dict(fitted_beta=beta, joint_beta_and_radial_power=coefs.tolist(),
        column_correlation=float(g@power/(np.linalg.norm(g)*np.linalg.norm(power))),
        rms_normalized_physical=float(np.mean(b*b)**.5),
        rms_normalized_extra_lapse=float(np.mean((b+g)**2)**.5),
        rms_normalized_fit=float(np.mean((b+beta*g)**2)**.5),
        shells=rows)


def metric_checks(archive,rows,ell):
    # Spherical axial Einstein row, in divergence form. psi and psi' vanish
    # at both ends so no derivative of a digitized h or displacement appears.
    H = load_paths(archive,"f9b")[{2:0,4:1}[ell]]
    U = load_paths(archive,"f8b")[{2:0,4:1}[ell]]
    h_nodes=((H[:,0]-434)/840,(H[:,1]-608)*(.025/(1775-608)))
    u_nodes=((U[:,0]-434)/1680,(U[:,1]-842)/(1775-842))
    def residual(beta):
        vals=[]
        for x,weights,psi,dpsi,ddpsi,_,phi,lam,_,gl in rows:
            h = interp(h_nodes,x,"pchip")
            u = interp(u_nodes,x,"pchip")
            # Compare common lapse scaling of the plotted h,U to no scaling;
            # overall normalization has no effect.
            a = np.exp(-phi-lam + beta*(phi-.5*np.log(1-2*C)))
            potential = ((2-ell*(ell+1))*np.exp(2*lam)-2)/x**2-2*gl/x
            test_h=a*(ddpsi-gl*dpsi+potential*psi)
            test_u=-4*a*gl/x*psi
            vals.append(float((weights@(test_h*h+test_u*u))/(weights@(abs(test_h*h)+abs(test_u*u)))))
        return np.array(vals)
    obj=lambda beta: np.mean(residual(beta)**2)**.5
    opt=minimize_scalar(obj,bounds=(-2.,2.),method="bounded")
    return dict(ell=ell,physical_rms=obj(0),extra_lapse_rms=obj(1),best_beta=float(opt.x),
                best_rms=float(opt.fun),physical_signed=residual(0).tolist(),
                extra_lapse_signed=residual(1).tolist())


def metric_to_fluid(archive,ell):
    # Published Eq.18 tests fluid-only rescaling. An arbitrary common vertical
    # conversion is fitted for every trial beta; only radial shape enters.
    idx=1 if ell==3 else 3
    W=geometry(load_paths(archive,"f10b")[idx],1075.,True,1)
    y=load_paths(archive,"f11b")[1 if ell==3 else 2]
    H1=((y[:,0]-434.)/840.,y[:,1]-1308.)
    x=np.linspace(.20,.95,151)
    tg=interp(H1,x); cur=interp(W,x)
    a,phi,lam,_,_=background(1)(x)
    base=-x*a*np.exp(lam-phi)*cur
    def error(beta):
        pred=base*np.exp(beta*(phi-.5*np.log(1-2*C)))
        scale=pred@tg/(pred@pred)
        return np.linalg.norm(scale*pred-tg)/np.linalg.norm(tg)
    opt=minimize_scalar(error,bounds=(-3,3),method="bounded")
    return dict(ell=ell,rms_physical=error(0),rms_fluid_only_extra_lapse=error(1),
                best_beta=float(opt.x),best_rms=float(opt.fun))


def main(archive_path,output):
    data=archive_path.read_bytes()
    if hashlib.sha256(data).hexdigest()!=TAR_SHA:
        raise ValueError("wrong LFA source archive")
    out=dict(archive_sha256=TAR_SHA, compactness=C, shells=SHELLS, panels=[])
    cache=build_backgrounds()
    with tarfile.open(fileobj=io.BytesIO(data)) as archive:
        for name,(family,n,y0,mapping) in PANELS.items():
            raw=load_paths(archive,name)
            for ell,(wi,vi) in mapping.items():
                runs=[]
                for how,nominal,stride in [("linear",False,1),("linear",True,1),("pchip",True,1),
                        ("cubic",True,1),("pchip",True,2)]:
                    W,V=[geometry(raw[i],y0,nominal,stride) for i in (wi,vi)]
                    result=summary(observables(cache[n],W,V,ell,how))
                    runs.append(dict(how=how,nominal_grid=nominal,stride=stride,**result))
                out["panels"].append(dict(source=name+".eps",family=family,n=n,ell=ell,runs=runs))
        out["metric_to_fluid"]=[metric_to_fluid(archive,l) for l in (3,5)]
        out["metric_global_rescaling"]=[metric_checks(archive,cache[1],l) for l in (2,4)]
    output.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("archive",type=Path)
    ap.add_argument("output",type=Path)
    args=ap.parse_args()
    main(args.archive,args.output)
