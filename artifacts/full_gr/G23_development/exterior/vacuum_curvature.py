"""Dimensionless tensor potential and vacuum test on the same real G22 shell."""
import argparse
import json
from pathlib import Path

import numpy as np

from rotating_shell import load_packet, metric

SIGN = np.array([-1.,1.,1.,1.])


def evaluate(bg, family, x, theta, step):
    # Physical spacetime coordinates scaled by r_e; theta and phi dimensionless.
    cache = {}
    def g(i,j):
        if (i,j) not in cache:
            r = x+i*step
            th = theta+j*step
            n, a, b, w = metric(bg,r,np.cos(th),family)
            pp = (b*r*np.sin(th))**2
            cache[i,j] = np.array([[-n*n+pp*w*w,0.,0.,-pp*w],
                [0.,a*a,0.,0.],[0.,0.,(r*a)**2,0.],[-pp*w,0.,0.,pp]])
        return cache[i,j]
    base = g(0,0)
    dg = np.zeros((4,4,4))
    ddg = np.zeros((4,4,4,4))
    offsets=np.array([-2,-1,0,1,2])
    d1=np.array([1,-8,0,8,-1])/(12*step)
    d2=np.array([-1,16,-30,16,-1])/(12*step**2)
    for i,c1,c2 in zip(offsets,d1,d2):
        for axis, coord in ((1,(i,0)),(2,(0,i))):
            dg[axis] += c1*g(*coord)
            ddg[axis,axis] += c2*g(*coord)
        for j,cj in zip(offsets,d1):
            ddg[1,2] += c1*cj*g(i,j)
    ddg[2,1]=ddg[1,2]
    inv=np.linalg.inv(base)
    conn=np.einsum("ie,jke->ijk",inv,
        (dg.transpose(0,2,1) + dg.transpose(2,0,1) - dg.transpose(1,2,0))/2)
    # R_{abcd} = g_{ae} R^e_{bcd} with derivatives (c,d) in this order.
    R = np.empty((4,4,4,4))
    for a,b,c,d in np.ndindex(R.shape):
        R[a,b,c,d]=.5*(ddg[b,c,a,d]+ddg[a,d,b,c]-ddg[b,d,a,c]-ddg[a,c,b,d])
        R[a,b,c,d]+=conn[:,b,c]@base@conn[:,a,d]-conn[:,b,d]@base@conn[:,a,c]
    n, a, b, w = metric(bg,x,np.cos(theta),family)
    frame=np.diag([1/n,1/a,1/(x*a),1/(x*b*np.sin(theta))])
    frame[0,3]=w/n
    curvature=np.einsum("ia,jb,kc,ld,abcd->ijkl",frame,frame,frame,frame,R,optimize=True)
    ricci=np.einsum("i,ijil->jl",SIGN,curvature)
    E=curvature[1:,0,1:,0]
    magnetic=np.array([curvature[i,j,1:,0] for i,j in ((2,3),(3,1),(1,2))])
    K=np.einsum("i,j,k,l,ijkl,ijkl->",SIGN,SIGN,SIGN,SIGN,curvature,curvature)
    record=dict(x=x,mu=float(np.cos(theta)),step=step,E=E.tolist(),H=magnetic.tolist(),
                rho_ricci_over_riemann=float(np.linalg.norm(ricci)/np.linalg.norm(curvature)),
                kretschmann=float(K))
    if family in ("kerr","schwarzschild"):
        glob=bg.manifest["globals"]
        mass=glob["M"]/bg.re
        a=glob["J"]/glob["M"]/bg.re if family=="kerr" else 0.
        bl=x+mass+(mass**2-a*a)/(4*x)
        Kref=48*mass**2*np.real((bl+1j*a*np.cos(theta))**-6)
        record["invariant_relative_error"]=float(abs(K/Kref-1))
    return record


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("packets",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    rows=[]
    for name in ("id_BU0_401","id_BU8_101","id_BU8_201","id_BU8_401"):
        bg=load_packet(args.packets,name)
        families=["star"]
        if name=="id_BU8_401":
            families+=["kerr","schwarzschild"]
        for family in families:
            for x,mu in ((1.35,.2),(1.65,.5),(2.1,.7)):
                for h in (.015,.03,.05):
                    row=evaluate(bg,family,x,np.arccos(mu),h)
                    row.update(packet=name,family=family)
                    rows.append(row)
    assert max(r["invariant_relative_error"] for r in rows if "invariant_relative_error" in r and r["step"]==.015) < 2e-5
    args.output.write_text(json.dumps(dict(schema="ns_cowling.G23.exterior_curvature.v1",
        coordinate_unit="r_e",orthonormal_frame="Eulerian_(ZAMO)_time,isotropic_radius,theta,phi",
        rows=rows),indent=2,allow_nan=False)+"\n")

if __name__=="__main__":
    main()
