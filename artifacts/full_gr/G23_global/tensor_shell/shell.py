"""Coupled ten-component trace-reversed vacuum wave on a finite meridional sector."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "G23_next/tensor"))
from frequency_blocks import PAIR, columns, spatial_jet
from tensor_action import (load_packet, coordinate_metric, frame_matrix,
                           jets, geometry, reduce_einstein, trace_reverse,
                           covariant_second)

DERIVS = ((0,0),(1,0),(0,1),(2,0),(1,1),(0,2))
M = 2
W = 1.15-.08j
X = (1.3, 2.8)
THETA = (.45, 1.2)


def unpack(v):
    out = np.zeros((4,4), complex)
    for value,(a,b) in zip(v,PAIR):
        out[a,b]=out[b,a]=value
    return out


def pack(t):
    return np.array([t[a,b] for a,b in PAIR])


def drive(x, theta):
    # A circularly polarized TT plane wave exp(i W z-i W t).
    # Pull back (dX+i dY)^2 to spherical coordinates and extract exp(2 i phi).
    d = np.array([0, np.sin(theta), x*np.cos(theta), 1j*x*np.sin(theta)])
    return np.exp(1j*W*x*np.cos(theta))*np.outer(d,d)


def stencil(order,i,n,h):
    if order==0:
        return [(i,1.)]
    if order==2:
        if not 0<i<n:
            raise ValueError("second derivative requested on boundary")
        return [(i-1,1/h**2),(i,-2/h**2),(i+1,1/h**2)]
    if i==0:
        return [(0,-3/(2*h)),(1,4/(2*h)),(2,-1/(2*h))]
    if i==n:
        return [(n,3/(2*h)),(n-1,-4/(2*h)),(n-2,1/(2*h))]
    return [(i-1,-1/(2*h)),(i+1,1/(2*h))]


def nodal_jet(u,i,j,h,k,order=2):
    nr,nt=np.array(u.shape[:2])-1
    mats=[]
    for a,b in DERIVS:
        if order==4 and 2<=i<=nr-2 and 2<=j<=nt-2:
            def high(d,p,step):
                if not d: return [(p,1.)]
                vals=([1,-8,0,8,-1] if d==1 else [-1,16,-30,16,-1])
                return [(p+l,v/(12*step**d)) for l,v in zip(range(-2,3),vals)]
            aa,bb=high(a,i,h),high(b,j,k)
        else:
            if (a==2 and i in (0,nr)) or (b==2 and j in (0,nt)):
                mats.append(np.zeros((4,4),complex))
                continue
            aa,bb=stencil(a,i,nr,h),stencil(b,j,nt,k)
        v=sum(c*d*u[p,q] for p,c in aa for q,d in bb)
        mats.append(unpack(v))
    return spatial_jet(np.array(mats),W,M)


class Sector:
    def __init__(self,bg,family,nr,nt,step):
        self.bg,self.family,self.step=bg,family,step
        self.x=np.linspace(*X,nr+1)
        self.th=np.linspace(*THETA,nt+1)
        self.nr,self.nt=nr,nt
        self.h,self.k=self.x[1]-self.x[0],self.th[1]-self.th[0]
        self.shape=(nr+1,nt+1,10)
        self.geom,self.blocks,self.boundary={}, {},{}
        for i,x in enumerate(self.x):
            for j,t in enumerate(self.th):
                gjet=jets(self.metric,x,t,step)
                geom=geometry(gjet)
                self.geom[i,j]=(gjet,geom)
                self.blocks[i,j]=columns(gjet,geom,W,M)
                self.boundary[i,j]=pack(trace_reverse(gjet[0],drive(x,t)))

    def metric(self,x,t):
        return coordinate_metric(self.bg,x,t,self.family)

    def idx(self,i,j):
        return (i*(self.nt+1)+j)*10

    def solve(self,kind):
        rr,cc,vv=[],[],[]
        rhs=np.zeros(np.prod(self.shape),complex)
        slots=np.arange(10)
        def add(i,j,p,q,block):
            r,c=np.nonzero(abs(block)>0)
            rr.extend(self.idx(i,j)+r)
            cc.extend(self.idx(p,q)+c)
            vv.extend(block[r,c])
        for i in range(self.nr+1):
            for j in range(self.nt+1):
                wave,Z=self.blocks[i,j]
                xb=i in (0,self.nr)
                tb=j in (0,self.nt)
                start=self.idx(i,j)
                if (xb and tb) or ((xb or tb) and kind=="dirichlet"):
                    add(i,j,i,j,np.eye(10))
                    rhs[start+slots]=self.boundary[i,j]
                    continue
                if xb or tb:
                    normal=1 if xb else 2
                    block=np.zeros((10,3,10),complex)
                    for row,(a,b) in enumerate(PAIR):
                        if normal in (a,b):
                            comp=b if a==normal else a
                            block[row]=Z[comp,:3]
                        else:
                            block[row,0,row]=1.
                            rhs[start+row]=self.boundary[i,j][row]
                    derivs=DERIVS[:3]
                else:
                    block=wave
                    derivs=DERIVS
                for q,(a,b) in enumerate(derivs):
                    for p0,c in stencil(a,i,self.nr,self.h):
                        for p1,d in stencil(b,j,self.nt,self.k):
                            add(i,j,p0,p1,block[:,q,:]*(c*d))
        A=coo_matrix((vv,(rr,cc)),shape=(len(rhs),len(rhs))).tocsc()
        # Normalize rows, including boundary gauges with derivative units.
        norms=np.asarray(abs(A).sum(axis=1)).ravel()
        assert min(norms)>0
        A=A.multiply((1/norms)[:,None]).tocsc()
        rhs=rhs/norms
        lu=splu(A)
        u=lu.solve(rhs)
        resid=np.linalg.norm(A@u-rhs)/max(1e-15,np.linalg.norm(rhs))
        assert resid<1e-8
        return u.reshape(self.shape),float(resid),int(A.nnz),int(lu.L.nnz+lu.U.nnz)

    def diagnostics(self,u,kind):
        values,errors=[],[]
        vnorm,znorm,enorm,wnorm,boundnorm,boundcount=0.,0.,0.,0.,0.,0
        boundary_err=0.
        # An independent fourth-order derivative stencil probes the strong
        # residual away from two layers adjacent to open faces.
        for i in range(2,self.nr-1):
            for j in range(2,self.nt-1):
                x,t=self.x[i],self.th[j]
                gjet,geom=self.geom[i,j]
                frame=frame_matrix(self.bg,x,t,self.family)
                jet=nodal_jet(u,i,j,self.h,self.k,order=4)
                op=reduce_einstein(gjet,jet,geom)
                H=frame@jet[0]@frame.T
                Z=frame@op["Z"]
                vnorm+=np.linalg.norm(H)**2
                znorm+=np.linalg.norm(Z)**2
                enorm+=np.linalg.norm(frame@op["full"]@frame.T)**2
                wnorm+=np.linalg.norm(frame@op["reduced"]@frame.T)**2
                if self.family=="flat":
                    h=frame@drive(x,t)@frame.T
                    errors.append(np.linalg.norm(H-h)**2)
                    values.append(np.linalg.norm(h)**2)
        # At noncorner boundaries compute the gauge with the *assembled*
        # second-order first-derivative stencil; this is a boundary residual.
        for i in range(self.nr+1):
            for j in range(self.nt+1):
                xb=i in (0,self.nr); tb=j in (0,self.nt)
                if xb==tb:
                    continue
                x,t=self.x[i],self.th[j]
                frame=frame_matrix(self.bg,x,t,self.family)
                jet=nodal_jet(u,i,j,self.h,self.k)
                op=reduce_einstein(self.geom[i,j][0],jet,self.geom[i,j][1])
                boundnorm+=np.linalg.norm(frame@op["Z"])**2
                boundcount+=1
                inds=[r for r,(a,b) in enumerate(PAIR)
                      if kind=="dirichlet" or (1 if xb else 2) not in (a,b)]
                boundary_err=max(boundary_err,float(np.max(abs(u[i,j,inds]-self.boundary[i,j][inds]))))
        # Inner covariant normal derivatives use the inward orientation
        # relative to the exterior sector. Evaluate three shared interior
        # angular nodes, θ positions 1/4,1/2,3/4 of the interval.
        traces=[]
        for j in (self.nt//4,self.nt//2,3*self.nt//4):
            i=0
            x,t=self.x[i],self.th[j]
            gjet,geom=self.geom[i,j]
            frame=frame_matrix(self.bg,x,t,self.family)
            jet=nodal_jet(u,i,j,self.h,self.k)
            first,_=covariant_second(jet,geom[1],geom[2])
            trace= -frame[1,1]*(frame@first[1]@frame.T)
            row=dict(theta=float(t),real=pack(trace).real.tolist(),imag=pack(trace).imag.tolist(),
                     norm=float(np.linalg.norm(trace)))
            if self.family=="flat":
                exact=jets(drive,x,t,self.step,W,M)
                exact_first,_=covariant_second(exact,geom[1],geom[2])
                oracle=-frame[1,1]*(frame@exact_first[1]@frame.T)
                row["flat_normal_relative_error"]=float(np.linalg.norm(trace-oracle)/np.linalg.norm(oracle))
            traces.append(row)
        data=dict(interior_gauge_relative=float(np.sqrt(znorm/vnorm)),
            interior_unreduced_relative=float(np.sqrt(enorm/vnorm)),
            interior_wave_relative=float(np.sqrt(wnorm/vnorm)),
            boundary_gauge_rms=float(np.sqrt(boundnorm/boundcount)),
            boundary_trace_absolute_error=boundary_err,
            inner_covariant_normal=traces)
        if self.family=="flat":
            data["flat_solution_relative_error"]=float(np.sqrt(sum(errors)/sum(values)))
        return data


def run(bg,family,packet,nr,nt,step,kinds):
    sector=Sector(bg,family,nr,nt,step)
    rows=[]
    for kind in kinds:
        u,r,nnz,factor=sector.solve(kind)
        data=sector.diagnostics(u,kind)
        result=dict(packet=packet,family=family,condition=kind,nr=nr,nt=nt,step=step,
            unknowns=int(u.size),relative_algebraic_residual=r,nnz=nnz,factor_nnz=factor,**data)
        print(f"{packet} {family} {kind} {nr}x{nt}",{k:v for k,v in data.items() if k!='inner_covariant_normal'},flush=True)
        rows.append(result)
    return rows


def main(packets,output):
    rows=[]
    for packet in ("id_BU8_401","id_BU8_201"):
        bg=load_packet(packets,packet)
        if packet=="id_BU8_401":
            for family in ("flat","star","kerr","schwarzschild"):
                for nr,nt in ((16,12),(32,24),(48,36)) if family in ("flat","star") else ((32,24),):
                    kinds=("dirichlet","constraint") if family in ("flat","star") else ("constraint",)
                    rows.extend(run(bg,family,packet,nr,nt,.012,kinds))
            rows.extend(run(bg,"star",packet,32,24,.024,("constraint",)))
        else:
            rows.extend(run(bg,"star",packet,32,24,.012,("constraint",)))
    data=dict(schema="G23.tensor_shell_sector.v1",scope="finite meridional exterior sector with timelike boundary faces",
              convention="trace-reversed covariant tensor exp(i m phi-i W t/r_e)",m=M,
              frequency=[W.real,W.imag],x=X,theta=THETA,
              component_order=PAIR,rows=rows)
    output.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("packets",type=Path);p.add_argument("output",type=Path)
    a=p.parse_args();main(a.packets,a.output)
