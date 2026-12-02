"""Signed nonaxisymmetric, polar-led relativistic Cowling quadratic pencil."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import eig, svd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(HERE.parent.parent / "G21_cubic/finite_spin"))
from inertial_ritz import geometry, leg
from compose_modes.background_adapters import EquilibriumAdapter, sha

C_LIGHT = 299792.458


def columns(pt, degree, m=2):
    R, z, re = pt["R"], pt["z"], pt["re"]
    X, Z = R/re, z/re
    hR, hz = pt["gradH"]
    vR, vz = pt["gradV"]
    cs2 = pt["cs2"]
    A, dA = leg(2*X**2-1, degree)
    E, dE = leg(2*Z**2-1, degree)
    bR, bz, bp, div = [], [], [], []
    for l in range(degree+1):
        for j in range(l+1):
            k = l-j
            P = A[:,j]*E[:,k]
            Px = 4*X/re*dA[:,j]*E[:,k]
            Pz = 4*Z/re*A[:,j]*dE[:,k]
            for power, sign in ((m-1,1),(m+1,-1)):
                ur = X**power*P
                fp = sign*ur/R
                bR.append(ur)
                bz.append(np.zeros_like(R))
                bp.append(fp)
                div.append(X**power*Px+power*ur/R+ur*(vR+hR/cs2)-m*fp)
            uz = X**m*Z*P
            bR.append(np.zeros_like(R))
            bz.append(uz)
            bp.append(np.zeros_like(R))
            div.append(X**m*(Z*Pz+P/re)+uz*(vz+hz/cs2))
    return tuple(np.array(a).T for a in (bR,bz,bp,div))


def block(pt, degree):
    ur, uz, fp, div = columns(pt, degree)
    w,g,B,t,C,re = (pt[key] for key in ("weightD","g","B","t","C","re"))
    mer = np.sqrt(w*g)
    az = np.sqrt(w*(B-t*t/C))
    kinetic = np.vstack((mer[:,None]*ur, mer[:,None]*uz, az[:,None]*fp))
    U,s,Vh = svd(kinetic, full_matrices=False)
    keep = s > s[0]*1e-11
    U,s,Vh=U[:,keep],s[keep],Vh[keep]
    T = Vh.T/s
    dp = np.sqrt(w/C)[:,None]*div @ T
    tp = np.sqrt(w/C)[:,None]*(t[:,None]*fp) @ T
    dL = np.sqrt(w)[:,None]*(pt["gradell"][0][:,None]*ur+pt["gradell"][1][:,None]*uz) @ T
    ap = np.sqrt(w)[:,None]*fp @ T
    stiff = (dp.T@dp)*re**2
    cross = (dp.T@tp - dL.T@ap)*re
    gyro = cross+cross.T
    return dict(stiff=stiff, gyro=gyro, U=U, T=T, s=s, Vh=Vh)


def shape(pt, coeff, degree):
    ur,uz,fp,_ = columns(pt, degree)
    # same fractional surface-ray/angular grid, physical azimuthal length.
    w = pt["weightD"]
    return unit(np.concatenate((np.sqrt(w*pt["g"])*(ur@coeff),
        np.sqrt(w*pt["g"])*(uz@coeff),
        np.sqrt(w*(pt["B"]-pt["t"]**2/pt["C"]))*(fp@coeff))))


def unit(u):
    return u / np.linalg.norm(u)


def solve(pt, degree, templates=None):
    b = block(pt, degree)
    K,G = b["stiff"], b["gyro"]
    n = K.shape[0]
    I = np.eye(n); O = np.zeros_like(I)
    # lambda=sigma*r_equatorial. K + lambda*G - lambda^2 I=0.
    values, vectors = eig(np.block([[O,I],[K,G]]))
    mask = (abs(values.imag)<1e-8)&(abs(values.real)>.025)&(abs(values.real)<2.0)
    values, vectors = values[mask].real, vectors[:n,mask]
    vectors /= np.linalg.norm(vectors,axis=0)
    modes = []
    for j,sign in enumerate((-1,1)):
        sel = np.flatnonzero(sign*values>0)
        if templates is None:
            tmpl = b["U"]@unit(b["s"]*b["Vh"][:,0])
        else:
            tmpl = templates[j]
        overlap = abs((tmpl@b["U"])@vectors[:,sel])**2
        order = np.argsort(-overlap)
        i = sel[order[0]]
        k = values[i]
        v = np.real_if_close(vectors[:,i], tol=1000).real
        c = b["T"]@v
        vphys = unit(b["U"]@v)
        if np.dot(tmpl,vphys)<0:
            c = -c; v = -v; vphys = -vphys
        defect = np.linalg.norm(K@v+k*G@v-k*k*v)/k**2
        modes.append(dict(lam=float(k), overlap_sq=float(overlap[order[0]]),
            candidates=[dict(lam=float(values[sel[ii]]), overlap_sq=float(overlap[ii])) for ii in order[:4]],
            residual=float(defect), coeff=c, profile=vphys))
    return b,modes


def defect(pt, degree, mode, old_degree):
    b = block(pt, degree)
    c = np.pad(mode["coeff"], (0,b["T"].shape[0]-len(mode["coeff"])))
    v = b["s"]*(b["Vh"]@c)
    lam = mode["lam"]
    return float(np.linalg.norm(b["stiff"]@v+lam*b["gyro"]@v-lam**2*v)/(lam**2*np.linalg.norm(v)))


def one(bg, degree, quadrature, ref=None):
    pt = geometry(bg,quadrature)
    # reference modes represented by fields on the common quadrature grid
    templates = None if ref is None else ref
    b,modes = solve(pt,degree,templates)
    convert = C_LIGHT/(2*np.pi*bg.L)
    data = dict(degree=degree, quadrature=quadrature, trial_columns=b["T"].shape[0], rank=len(b["s"]),
                kinetic_condition=float(b["s"][0]/b["s"][-1]), modes=[])
    for r in modes:
        sig = r["lam"]/bg.re
        data["modes"].append(dict(sigma_hz=sig*convert, inertial_hz=(sig+2*bg.Oc)*convert,
            overlap_sq=r["overlap_sq"], residual=r["residual"],
            candidate_sigma_hz=[dict(hz=x["lam"]/bg.re*convert, overlap_sq=x["overlap_sq"]) for x in r["candidates"]]))
    return data,modes,pt


def main(packets, output):
    index = {r["model_id"]:r for r in json.loads((ROOT/"artifacts/full_gr/G22/packet_index.json").read_text())}
    sequence = ("id_BU0_401","rns_slow1_401","rns_slow2_401","id_BU4_401","id_BU8_401")
    rows=[]; prev=None
    for name in sequence:
        path = packets/(name+".json")
        if sha(path)!=index[name]["manifest_sha256"]:
            raise ValueError("wrong G22 manifest")
        bg = EquilibriumAdapter.load(path, interpolation="parity_even")
        q=44
        # transport previous unit profiles on the same surface-ray Gauss grid;
        # for the first spin both signs select with the exact same affine field.
        data, ms, pt = one(bg,6,q,prev)
        if prev is not None and min(r["overlap_sq"] for r in ms)<.85:
            print("BRANCH WARNING",name,[r["overlap_sq"] for r in ms],flush=True)
        row=dict(model=name,manifest_sha256=sha(path),packet_sha256=bg.manifest["packet_sha256"],
            axis_ratio=bg.manifest["globals"]["axis_ratio"],spin_hz=bg.Oc*C_LIGHT/(2*np.pi*bg.L), runs=[data])
        prev=[r["profile"] for r in ms]
        coeffs=ms
        for deg in (4,8,10):
            d,m,p=one(bg,deg,q,prev)
            if deg==8:
                d["degree6_richer_residual"] = [defect(p,deg,r,6) for r in coeffs]
                # save degree8 trial for quadrature/refinement
                eighth=m
            if deg==10:
                d["degree8_richer_residual"] = [defect(p,deg,r,8) for r in eighth]
                final=m
            row["runs"].append(d)
        # independent Gauss test with more nodes, no need to use previous spin templates
        p=geometry(bg,56)
        tm=[shape(p,r["coeff"],10) for r in final]
        d,m,_=one(bg,10,56,tm)
        d["off_quadrature_degree10_residual"] = [defect(p,10,r,10) for r in final]
        row["runs"].append(d)
        # continuity acceptance and literature comparison performed after eigensolutions.
        rows.append(row)
        print(name,row["spin_hz"],[(r["sigma_hz"],r["inertial_hz"],r["overlap_sq"]) for r in d["modes"]], flush=True)
    report=dict(scope="m=+2 even equatorial parity, pressure led f candidate, fixed metric; signed frequencies",
        units="exp(im phi-i omega t), sigma=omega-m Omega; Hz means angular frequency divided by 2pi",
        branch_order=["retrograde in corotating frame","prograde in corotating frame"],rows=rows)
    output.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("packets",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args();main(a.packets,a.output)
