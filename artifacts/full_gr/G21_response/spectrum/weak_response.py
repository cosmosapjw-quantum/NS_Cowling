"""Variational derivatives of the fluid circulation and kinetic blocks.

The background profiles are produced by ../centrifugal. Compare an energy
derivative and independent re-diagonalizations with the strong-form tangents.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
from numpy.polynomial import Legendre
from numpy.polynomial.legendre import leggauss
from scipy.linalg import eigh

from variational import HERE, Problem, background, norm_harmonic, sample_background

CEN = HERE.parent / "centrifugal"
sys.path.insert(0,str(CEN))
from circulation import profile_fit


def displacements(p, mu):
    s = np.sqrt(1-mu**2)
    shape = (len(p.x),len(mu),len(p.I))
    R, T, F = (np.zeros(shape) for _ in range(3))
    for (kind,l),basis in p.profiles.items():
        sl = p.slices[l]
        Y, Yt = norm_harmonic(l,2,mu)
        if kind=="U":
            T[:,:,sl] += (2*Y/s)[None,:,None]*basis[:,None,:]
            F[:,:,sl] += (Yt/s)[None,:,None]*basis[:,None,:]
        if kind=="W":
            R[:,:,sl] += Y[None,:,None]*basis[:,None,:]
        if kind=="V":
            T[:,:,sl] += Yt[None,:,None]*basis[:,None,:]
            F[:,:,sl] += (2*Y/s**2)[None,:,None]*basis[:,None,:]
    return R,T,F


def inner(a,b,weight):
    return a.reshape(-1,a.shape[-1]).T @ (weight[:,:,None]*b).reshape(-1,b.shape[-1])


def circulation(p, x, fit, angle_order):
    mu, weights = leggauss(angle_order)
    s = np.sqrt(1-mu*mu)
    R,T,F = displacements(p,mu)
    measure = p.weight[:,None]*weights[None,:]
    bg = sample_background(background(p.c,1),p.x)
    out = {}
    def project(u,du,l):
        shape = Legendre.basis(l).deriv()
        c = s*s*shape(mu)
        ct = -s*(s*s*shape.deriv()(mu)-2*mu*shape(mu))
        j = 2*u+p.x*(du-2*u*bg["g"])
        ell = j[:,None,None]*c[None,:,None]*R + u[:,None,None]*ct[None,:,None]*T
        K = inner(ell,F,measure)
        return K + K.T
    for label,l in (("dipole",1),("octupole",3)):
        raw = fit["normalized_circulation_"+label+"_slope"]
        poly = profile_fit(x,np.array(raw),8,central_zero=(l==3))
        out[label] = project(poly(p.x**2),2*p.x*poly.deriv()(p.x**2),l)
    base = project(bg["w"],bg["wp"],1)
    return out,(R,T,F,mu,s,measure),float(np.max(abs(base-p.K)))


def kinetic(p,columns,profiles):
    R,T,F,mu,s,measure = columns
    pol2 = (3*mu**2-1)/2
    def multiply(a,b,c):
        return inner(a,b,measure*c)
    def coef(name):
        return profiles[name+"0"][:,None] + profiles[name+"2"][:,None]*pol2[None,:]
    mixed = multiply(R,T,profiles["rt"][:,None]*(s*mu)[None,:])
    M = (multiply(R,R,coef("rr")) + mixed+mixed.T + multiply(T,T,coef("tt"))+
         multiply(F,F,coef("pp")*s**2))
    bare = multiply(R,R,p.B[:,None])+multiply(T,T,1.)+multiply(F,F,s**2)
    return M,float(np.max(abs(bare-p.I)))


def main(output):
    from kinetic import hartle
    data = json.loads((CEN/"response.json").read_text())
    reference = json.loads((CEN/"kinetic.json").read_text())
    kinetic_reference = {round(model["compactness"], 3):model for model in reference["models"]}
    models = []
    for model in data["models"]:
        c = round(model["compactness"],3)
        p = Problem(c,18,12)
        M = p.I+p.correction
        vals, vecs = eigh(p.K,M)
        r = model["fits"][0]
        x = np.array(model["x"])
        dK,columns,base_err = circulation(p,x,r,42)
        polys = hartle(background(c,1),p.x,degree=12)
        dM,bare_err = kinetic(p,columns,polys)
        seeds = ([.43319,.59017] if c==.15 else [.42265,.57911])
        indices = [int(np.argmin(abs(vals-k))) for k in seeds]
        out = []
        K = dK["dipole"] + dK["octupole"]
        for i in indices:
            v, k = vecs[:,i], vals[i]
            ng = float(v@M@v)
            circ = float(v@K@v/ng)
            inert = -k*float(v@dM@v/ng)
            check = []
            for step in (.002,.0005):
                neighbors = []
                for sign in (-1,1):
                    S = M+sign*step*dM
                    ev,V = eigh(p.K+sign*step*K,S)
                    ov = abs(v@M@V)/np.sqrt(np.sum(V*(M@V),axis=0)*ng)
                    j = np.argmax(ov)
                    neighbors.append((float(ev[j]),float(ov[j])))
                check.append(dict(step=step,centered=(neighbors[1][0]-neighbors[0][0])/(2*step),
                                  neighbor_overlaps=[t[1] for t in neighbors]))
            strong = kinetic_reference[c]["runs"][-1]["branches"]
            matching = min(strong,key=lambda row:abs(row["kappa0"]-k))
            difference = circ+inert-matching["b_tangent"]
            if abs(difference) > 1e-5 or abs(check[-1]["centered"]-circ-inert)>1e-7:
                raise ValueError(("cubic cross-check",c,k,difference))
            out.append(dict(kappa=k,circulation=circ,kinetic=inert,combined=circ+inert,
                            strong_combined=matching["b_tangent"],weak_minus_strong=difference,
                            dipole=float(v@dK["dipole"]@v/ng),
                            octupole=float(v@dK["octupole"]@v/ng),centered=check))
        if base_err>1e-9 or bare_err>1e-8:
            raise ValueError((base_err,bare_err))
        models.append(dict(C=c,modes=out,leading_circulation_form_error=base_err,bare_mass_form_error=bare_err))
    output.write_text(json.dumps(dict(branch_order=["secondary","sectoral"],lmax=18,
                                      radial_basis=12,models=models),indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    main(parser.parse_args().output)
