"""G23: off-shell Bianchi identity and vector-constraint transmission.
Independent finite-difference divergence and covector-wave diagnostics.
All coordinates in G22 equatorial isotropic-radius units.
"""
import argparse
from functools import lru_cache
import hashlib
import json
from pathlib import Path
import sys
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"G23_next/tensor"))
from tensor_action import (jets, geometry, coordinate_metric, frame_matrix,
    trace_reverse, reduce_einstein, vector_wave, arbitrary_metric,
    compare_nonlinear, load_packet)
sys.path.insert(0,str(HERE.parent/"G23_transmission/patch"))
from transmit import surface, Layer, axis_rule, DERIV

W=.73+.5j
M=2

def norm(v):
    return float(np.linalg.norm(v))

def cov2(d,T,gamma):
    return d-np.einsum("cpa,cb->pab",gamma,T)-np.einsum("cpb,ac->pab",gamma,T)

def div(T,d,geom):
    return np.einsum("pa,pab->b",geom[0],cov2(d,T,geom[1]))

def point(bg,family,x,t,step):
    def metric(a,b):
        g=coordinate_metric(bg,a,b,"flat" if family=="off_shell" else family)
        if family=="off_shell":
            g[0,0]*=(1+.09*a*a*np.cos(b)**2)**2
        return g

    @lru_cache(None)
    def data(a,b):
        gj=jets(metric,a,b,step)
        geo=geometry(gj)
        hj=jets(arbitrary_metric,a,b,step,W,M)
        pj=jets(lambda r,q:trace_reverse(metric(r,q),arbitrary_metric(r,q)),a,b,step,W,M)
        op=reduce_einstein(gj,pj,geo)
        return gj,geo,hj,op

    gj,geo,hj,op=data(x,t)
    inv,gamma=geo[:2]
    h,dh,_=hj
    # Independent differentiation of the linearized tensors (not a
    # divergence assembled from the predicted constraint wave).
    full,dE,_=jets(lambda a,b:data(a,b)[3]["full"],x,t,step,W,M)
    red,dR,_=jets(lambda a,b:data(a,b)[3]["reduced"]+data(a,b)[3]["nonvacuum"],x,t,step,W,M)
    gauge,dQ,_=jets(lambda a,b:data(a,b)[3]["gauge"],x,t,step,W,M)
    G,dG,_=jets(lambda a,b:data(a,b)[1][-1],x,t,step)
    Zjet=jets(lambda a,b:data(a,b)[3]["Z"],x,t,step,W,M)
    wave=vector_wave(Zjet,geo)
    C=cov2(dh,h,gamma)
    delta_gamma=np.einsum("de,cae->dca",inv,(C+C.transpose(1,0,2)-C.transpose(1,2,0))/2)
    # delta Gamma from direct partial differentiation of the metric,
    # for an index-order check independent of covariant C.
    def lower(d): return (d.transpose(0,2,1)+d.transpose(2,0,1)-d.transpose(1,2,0))/2
    direct=np.einsum("de,cae->dca",inv,lower(dh))-np.einsum("de,cae->dca",inv@h@inv,lower(gj[1]))
    cerror=norm(delta_gamma-direct)/max(norm(direct),1e-30)
    assert cerror<1e-12, cerror
    source=(np.einsum("ac,cab->b",inv@h@inv,cov2(dG,G,gamma))
            +np.einsum("ac,dca,db->b",inv,delta_gamma,G)
            +np.einsum("ac,dcb,ad->b",inv,delta_gamma,G))
    de,dr,dq=div(full,dE,geo),div(red,dR,geo),div(gauge,dQ,geo)
    frame=frame_matrix(bg,x,t,"flat" if family=="off_shell" else family)
    # frame for off-shell lapse is corrected to its true value.
    if family=="off_shell": frame[0,0]/=1+.09*x*x*np.cos(t)**2
    vn=lambda v:norm(frame@v)
    scale=max(vn(wave)+2*vn(dr)+2*vn(source),1e-30)
    independent=compare_nonlinear(gj,hj,1e-4)
    return dict(family=family,x=x,theta=t,step=step,
        bianchi_error=vn(de-source)/scale,
        gauge_divergence_error=vn(2*dq-wave)/scale,
        constraint_identity_error=vn(wave+2*dr-2*source)/scale,
        omitted_background_error=vn(wave+2*dr)/scale,
        background_source_scaled=2*vn(source)/scale,
        background_einstein_norm=norm(frame@G@frame.T),
        nonlinear_delta_relative=norm(frame@(full-independent)@frame.T)/max(norm(frame@independent@frame.T),1e-30),
        delta_connection_relative=cerror)

def vecjet(v):
    d=np.array([-1j*W*v[0],v[1],v[2],1j*M*v[0]])
    dd=np.zeros((4,4,4),complex)
    dd[1,1],dd[1,2],dd[2,2]=v[3:]
    dd[2,1]=dd[1,2]
    for a,p in ((0,-1j*W),(3,1j*M)):
        dd[a]=dd[:,a]=p*d
    return v[0],d,dd

def transmission(bg,n):
    # Common flattened metric, NOT an evolved fluid or metric perturbation.
    # The constraint vector solves the homogeneous bulk subsidiary equation;
    # only the interface flux is driven. Outer faces have zero Z.
    layer=Layer(bg,vacuum=True)
    @lru_cache(None)
    def shape(t): return surface(bg,t)
    @lru_cache(None)
    def metric(y,t):
        x,dx,_=shape(t)
        g=layer.cached_fields((x+y,t))[0]
        jac=np.eye(4); jac[1,2]=dx
        return jac.T@g@jac
    th=np.linspace(.62,1.13,n)
    ys=(np.linspace(-.18,0,n),np.linspace(0,.20,n))
    ids=np.arange(2*n*n*4).reshape(2,n,n,4)
    nn=ids.size
    rows,cols,vals=[],[],[]
    b=np.zeros(nn,complex)
    def add(r,c,v):
        rows.extend(np.repeat(r,len(c)));cols.extend(np.tile(c,len(r)));vals.extend(v.ravel())
    eye=np.eye(4)
    f=np.array([.2+.1j,-.15,.07j,.05])
    profile=np.sin(np.linspace(0,np.pi,n))**2
    for side,ygrid in enumerate(ys):
        dy=ygrid[1]-ygrid[0]; dt=th[1]-th[0]
        k=n-1 if side==0 else 0
        far=0 if side==0 else n-1
        for i,y in enumerate(ygrid):
            for j,t in enumerate(th):
                r=ids[side,i,j]
                if i==far or j in (0,n-1):
                    add(r,r,eye); continue
                if i==k:
                    if side==0:
                        add(r,ids[0,-1,j],eye);add(r,ids[1,0,j],-eye)
                    else:
                        # [Z]=0, hence [n^a nabla_a Z]=sqrt(g^yy)[partial_y Z].
                        factor=np.sqrt(np.linalg.inv(metric(0.,t))[1,1])
                        for s,ix,sign in ((0,n-1,-1),(1,0,1)):
                            for p,c in axis_rule(ix,n,ys[s][1]-ys[s][0],1):
                                add(r,ids[s,p,j],sign*factor*c*eye)
                        b[r]=profile[j]*f
                    continue
                geom=geometry(jets(metric,y,t,.005))
                block=np.empty((6,4,4),complex)
                for a in range(6):
                    for c in range(4):
                        v=np.zeros((6,4));v[a,c]=1
                        block[a,:,c]=vector_wave(vecjet(v),geom)
                for a,(p,q) in enumerate(DERIV):
                    for ip,cp in axis_rule(i,n,dy,p):
                        for jq,cq in axis_rule(j,n,dt,q):
                            add(r,ids[side,ip,jq],cp*cq*block[a])
    A=coo_matrix((vals,(rows,cols)),shape=(nn,nn)).tocsc()
    A.eliminate_zeros()
    rownorm=np.asarray(abs(A).sum(axis=1)).ravel()
    As=A.multiply((1/rownorm)[:,None]).tocsc()
    lu=splu(As)
    v=lu.solve(b/rownorm).reshape(ids.shape)
    zero=lu.solve(np.zeros(nn,complex))
    jump=v[1,0]-v[0,-1]
    deriv=[]
    for j,t in enumerate(th[1:-1],1):
        a=sum(c*v[0,p,j] for p,c in axis_rule(n-1,n,ys[0][1]-ys[0][0],1))
        d=sum(c*v[1,p,j] for p,c in axis_rule(0,n,ys[1][1]-ys[1][0],1))
        deriv.append(np.sqrt(np.linalg.inv(metric(0.,t))[1,1])*(d-a))
    jv=np.asarray(deriv)
    # Independent five-point derivative check strictly inside each patch.
    # The geometry jet step also changes; do not count the interface rows here.
    independent=[]
    amplitudes=[]
    def rule(d,spacing):
        if not d: return [(0,1.)]
        coeff=([1,-8,0,8,-1] if d==1 else [-1,16,-30,16,-1])
        return [(k,c/(12*spacing**d)) for k,c in zip(range(-2,3),coeff)]
    for side,ygrid in enumerate(ys):
        for i in range(2,n-2):
            for j in range(2,n-2):
                vv=np.array([sum(a*b*v[side,i+k,j+l]
                    for k,a in rule(d,ygrid[1]-ygrid[0])
                    for l,b in rule(e,th[1]-th[0])) for d,e in DERIV])
                geo=geometry(jets(metric,ygrid[i],th[j],.004))
                independent.append(vector_wave(vecjet(vv),geo))
                amplitudes.append(vv[0])
    trace=v[0,-1,n//2]
    return dict(n=n,unknowns=nn,algebraic_relative=norm(As@v.ravel()-b/rownorm)/norm(b/rownorm),
                value_jump_max=float(np.max(abs(jump))),
                flux_jump_relative=norm(jv-profile[1:-1,None]*f)/norm(profile[1:-1,None]*f),
                zero_drive_norm=norm(zero),midpoint_trace_norm=norm(trace),
                midpoint_trace_real=trace.real.tolist(),midpoint_trace_imag=trace.imag.tolist(),
                response_max=float(np.max(abs(v))),
                min_normal_inverse=float(min(np.linalg.inv(metric(0.,t))[1,1] for t in th)),
                source_norm=norm(f),independent_bulk_residual_per_field=norm(independent)/norm(amplitudes))

def main(packets,output):
    bg={name:load_packet(packets,name) for name in ("id_BU0_401","id_BU8_401")}
    rows=[]
    for fam in ("flat","off_shell","kerr","star"):
        for x,t in ((1.55,.82),(2.45,1.03)):
            for h in (.04,.02,.01,.005):
                row=point(bg["id_BU8_401"],fam,x,t,h)
                rows.append(row); print("identity",row,flush=True)
    runs=[]
    for name,model in bg.items():
        for n in (9,17,25):
            row=transmission(model,n); row["packet"]=name; runs.append(row)
            print("transmission",row,flush=True)
    result=dict(schema="ns_cowling.G23.constraint_propagation.v1",
        frequency=[W.real,W.imag],m=M,identity=rows,transmission=runs,
        inputs={k:v.manifest["packet_sha256"] for k,v in bg.items()},
        formal_status="BLOCKED_DEPENDENCY",accepted_rapid_full_gr_poles=[])
    output.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("packets",type=Path);p.add_argument("output",type=Path)
    a=p.parse_args();main(a.packets,a.output)
