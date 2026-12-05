"""Global residual-gauge vector control for the finite tensor sector."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

from shell import (Sector, M, W, DERIVS, X, THETA, pack, unpack, stencil,
                   load_packet, frame_matrix, jets, trace_reverse)
from tensor_action import vector_wave


def v_plane(x,t):
    # Cartesian (X+iY) exp(i W z) (dX+i dY), azimuthal factor exp(2i phi).
    return np.exp(1j*W*x*np.cos(t))*x*np.sin(t)*np.array(
        [0,np.sin(t),x*np.cos(t),1j*x*np.sin(t)])


def fourier_jet(v):
    base=v[0]
    d=np.array([-1j*W*base, v[1], v[2], 1j*M*base])
    dd=np.zeros((4,4,4),complex)
    dd[1,1],dd[1,2],dd[2,2]=v[3:6]
    dd[2,1]=dd[1,2]
    for a,z in ((0,-1j*W),(3,1j*M)):
        dd[a]=z*d
        dd[:,a]=z*d
    return base,d,dd


def vector_column(geom):
    result=np.empty((4,6,4),complex)
    for i in range(6):
        for j in range(4):
            v=np.zeros((6,4))
            v[i,j]=1
            result[:,i,j]=vector_wave(fourier_jet(v),geom)
    return result


def solve_vector(s):
    rr,cc,vv=[],[],[]
    n=(s.nr+1)*(s.nt+1)*4
    rhs=np.zeros(n,complex)
    def idx(i,j):
        return (i*(s.nt+1)+j)*4
    def add(i,j,p,q,block):
        r,c=np.nonzero(abs(block)>0)
        rr.extend(idx(i,j)+r);cc.extend(idx(p,q)+c);vv.extend(block[r,c])
    for i,x in enumerate(s.x):
        for j,t in enumerate(s.th):
            if i in (0,s.nr) or j in (0,s.nt):
                add(i,j,i,j,np.eye(4))
                rhs[idx(i,j):idx(i,j)+4]=v_plane(x,t)
                continue
            block=vector_column(s.geom[i,j][1])
            for a,(dx,dt) in enumerate(DERIVS):
                for p,c in stencil(dx,i,s.nr,s.h):
                    for q,d in stencil(dt,j,s.nt,s.k):
                        add(i,j,p,q,c*d*block[:,a])
    A=coo_matrix((vv,(rr,cc)),shape=(n,n)).tocsc()
    norm=np.asarray(abs(A).sum(axis=1)).ravel()
    A=A.multiply((1/norm)[:,None]).tocsc()
    rhs=rhs/norm
    v=splu(A).solve(rhs)
    err=np.linalg.norm(A@v-rhs)/np.linalg.norm(rhs)
    assert err<1e-8
    return v.reshape(s.nr+1,s.nt+1,4),float(err)


def vector_gradient(s,v,i,j):
    dv=np.array([-1j*W*v[i,j],
                 sum(c*v[p,j] for p,c in stencil(1,i,s.nr,s.h)),
                 sum(c*v[i,q] for q,c in stencil(1,j,s.nt,s.k)),
                 1j*M*v[i,j]])
    return dv


def gauge_tensor(s,v):
    psi=np.empty(s.shape,complex)
    for i in range(s.nr+1):
        for j in range(s.nt+1):
            gjet,geom=s.geom[i,j]
            cov=vector_gradient(s,v,i,j)-np.einsum("cab,c->ab",geom[1],v[i,j])
            h=cov+cov.T
            psi[i,j]=pack(trace_reverse(gjet[0],h))
    return psi


def comparison(s,v,source,u):
    vn=0.
    verror=0.
    psi_norm=0.
    delta=0.
    exact_delta=0.
    exact_norm=0.
    # Compare tensor solve to the independently generated gauge field.
    for i in range(3,s.nr-2):
        for j in range(3,s.nt-2):
            x,t=s.x[i],s.th[j]
            f=frame_matrix(s.bg,x,t,s.family)
            a=f@unpack(source[i,j])@f.T
            b=f@unpack(u[i,j])@f.T
            psi_norm+=np.linalg.norm(a)**2
            delta+=np.linalg.norm(b-a)**2
            if s.family=="flat":
                vv,ddv,_=jets(v_plane,x,t,s.step,W,M)
                cov=ddv-np.einsum("cab,c->ab",s.geom[i,j][1][1],vv)
                exact=f@trace_reverse(s.geom[i,j][0][0],cov+cov.T)@f.T
                exact_delta+=np.linalg.norm(b-exact)**2
                exact_norm+=np.linalg.norm(exact)**2
                vn+=np.linalg.norm(f@vv)**2
                verror+=np.linalg.norm(f@(v[i,j]-vv))**2
    data=dict(gauge_field_agreement_relative=float(np.sqrt(delta/psi_norm)))
    if s.family=="flat":
        data["flat_vector_error_relative"]=float(np.sqrt(verror/vn))
        data["flat_exact_gauge_tensor_error_relative"]=float(np.sqrt(exact_delta/exact_norm))
    return data


def main(packets,output):
    bg=load_packet(packets,"id_BU8_401")
    rows=[]
    for family in ("flat","star"):
        for nr,nt in ((16,12),(32,24),(48,36)):
            s=Sector(bg,family,nr,nt,.012)
            v,vr=solve_vector(s)
            source=gauge_tensor(s,v)
            s.boundary={(i,j):source[i,j] for i in range(nr+1) for j in range(nt+1)}
            u,r,nnz,factor=s.solve("dirichlet")
            diagnostic=s.diagnostics(u,"dirichlet")
            diagnostic.pop("flat_solution_relative_error",None)
            # The parent diagnostics' flat plane-wave oracle is not
            # the current gauge-wave oracle; drop its normal errors.
            for trace in diagnostic["inner_covariant_normal"]:
                trace.pop("flat_normal_relative_error",None)
            result=dict(family=family,packet="id_BU8_401",nr=nr,nt=nt,
                        vector_algebraic_residual=vr,tensor_algebraic_residual=r,
                        **comparison(s,v,source,u),**diagnostic)
            print({k:w for k,w in result.items() if k!="inner_covariant_normal"},flush=True)
            rows.append(result)
    output.write_text(json.dumps(dict(schema="G23.tensor_vector_gauge_control.v1",
        scope="Dirichlet vector wave generates a pure-gauge tensor trace, independent coupled tensor wave solve",
        frequency=[W.real,W.imag],m=M,x=X,theta=THETA,rows=rows),
        indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("packets",type=Path);p.add_argument("output",type=Path)
    a=p.parse_args();main(a.packets,a.output)
