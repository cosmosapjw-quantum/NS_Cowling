"""Independent physical-coordinate jet audit for the G23 coupled DtN collar."""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
import couple as c

def evaluate(bg,name):
    rng=np.random.default_rng(42)
    L=4;m=c.AZ
    modes=c.cap.angular(m,L,20)[2]
    vm=c.fluid_angular(m,L,np.array([.8]))[0]
    K=len(modes);F=len(vm);rows=[]
    models=(c.Layer(bg),c.Layer(bg,vacuum=True))
    for side,s0,t0 in ((0,-.47,.82),(0,-.57,2.23),(1,.42,.92),(1,.52,2.12)):
        pt0=c.full_surface(bg,t0);r0,chart=c.chart_at(pt0,side,s0)
        N=K+F if side==0 else K
        coef=(rng.normal(size=(3,N))+1j*rng.normal(size=(3,N)))/np.sqrt(N)
        val=coef[0]+s0*coef[1]+s0*s0*coef[2]
        ds=coef[1]+2*s0*coef[2];dss=2*coef[2]
        P,Pt,Ptt=c.cap.point_angular(modes,t0)
        _,V,Vt,Vtt=c.fluid_angular(m,L,np.array([t0]))
        pt=(c.NormalizedPoint if side==0 else c.Point)(models[side],np.array([r0,t0]),c.STEP)
        B,psi=c.physical_basis(pt,r0,t0,P,Pt,Ptt,V[0] if side==0 else None,Vt[0] if side==0 else None,Vtt[0] if side==0 else None,chart)
        h=np.einsum("dkij,dj->ki",B,np.array([val,ds,dss]))
        pp=np.einsum("dkij,dj->ki",psi,np.array([val[:K],ds[:K],dss[:K]]))
        # Invert the physical coordinate map independently before differentiating
        # the actual coordinate tensor, not the mapped jet code.
        def field(x):
            r,t=x
            X=bg.surface_root(abs(np.cos(t)))/bg.re
            if side==0:s=(r-X)/c.DEPTH
            else:
                A=c.INNER-X-c.DEPTH
                s=brentq(lambda z:X+c.DEPTH*z+A*z*z*(3-2*z)-r,0.,1.,xtol=1e-14)
            u=coef[0]+s*coef[1]+s*s*coef[2]
            p,_,_=c.cap.point_angular(modes,t)
            E,T,*_=c.cap.frame_jets(r,t)
            v=c.cap.trace_reverse(models[side].fields((r,t))[0],c.cap.unpack(T@p@u[:K]))
            packed=c.cap.pack(v)
            if side==0:
                _,v,_,_=c.fluid_angular(m,L,np.array([t]))
                # Cartesian contravector coefficients transformed with the
                # inverse flat spherical metric, independent of fluid_frames.
                vec=np.linalg.solve(c.cap.flat_metric_jet(r,t)[0],E.T[:,1:])@v[0]@u[K:]
                packed=np.r_[packed,vec[1:]]
            return packed
        for step in (.006,.003,.0015):
            f,d,dd=c.old.jets(field,np.array([r0,t0]),step,np.zeros(4))
            direct=np.array([f,d[1],d[2],dd[1,1],dd[1,2],dd[2,2]])
            e=np.linalg.norm(h-direct,axis=1)/np.maximum(np.linalg.norm(direct,axis=1),1e-15)
            row=dict(packet=name,side=side,s=s0,theta=t0,step=step,relative_by_jet=e.tolist(),max_error=float(max(e)))
            if side==1:
                data=np.zeros((6,c.N),complex);data[:,:c.M]=h
                raw,red,z=pt.apply(data,c.W,m)
                pj=c.cap.spatial_jet(c.unpacks(pp),c.W,m)
                gj=(pt.g,pt.dg,pt.ddg);op=c.cap.reduce_einstein(gj,pj,c.geom(gj))
                row.update(vacuum_reduced_relative=c.norm(red[:c.M]-c.cap.pack(op["reduced"]+op["nonvacuum"]))/c.norm(red[:c.M]),
                           vacuum_original_relative=c.norm(raw[:c.M]-c.cap.pack(op["full"]))/c.norm(raw[:c.M]),
                           vacuum_gauge_relative=c.norm(z-op["Z"])/c.norm(z))
            rows.append(row)
    return rows

def main(packets,out):
    rows=[]
    for name in ("id_BU0_401","id_BU8_401"):
        rows+=evaluate(c.cap.load_packet(packets,name),name)
    out.write_text(json.dumps(dict(scope="independent physical-coordinate jet and vacuum operator equivalence",rows=rows),indent=2,allow_nan=False)+"\n")
    for r in rows:print(r,flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("packets",type=Path);p.add_argument("output",type=Path);a=p.parse_args();main(a.packets,a.output)
