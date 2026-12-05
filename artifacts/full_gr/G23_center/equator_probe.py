"""Discriminate equatorial reflection and derivative-step mismatch on G22."""
import argparse,copy,hashlib,json
from pathlib import Path
import numpy as np
from scipy.interpolate import RectBivariateSpline
from numpy.polynomial import Polynomial
import center as m
from center import a,c,cap,old,NormalizedPoint,AZ,N,W

def mirrored(bg):
    b=copy.copy(bg)
    mu=np.r_[-bg.mu[:0:-1],bg.mu]
    ix=slice(None) if bg.interpolation=="all" else slice(0,None,2)
    b._spl={k:RectBivariateSpline(bg.s[ix],mu,np.c_[bg.data[k][ix,:0:-1],bg.data[k][ix,:]],kx=3,ky=3,s=0) for k in bg._spl}
    b.identity=hashlib.sha256((bg.identity+":mirror-full-mu-cubic-same-radial-grid-diagnostic-v2").encode()).hexdigest()
    err=max(float(np.max(abs(b._spl[k](bg.s[ix],bg.mu)-bg.data[k][ix,:]))) for k in b._spl)
    return b,err

def exact_jets(pt,mms,r,t):
    P,Pt,Ptt=cap.point_angular(mms.tm,t)
    _,V,Vt,Vtt=c.fluid_angular(AZ,mms.L,np.array([t]))
    B,_=c.physical_basis(pt,r,t,P,Pt,Ptt,V[0],Vt[0],Vtt[0],(1.,0.,0.,0.,0.))
    u=Polynomial([0.,1./mms.b]);f=(1-u*u)**2
    polys={mms.t0:f,mms.t1:(.27+.11j)*u*f,len(mms.tm)+mms.v0:(.16-.06j)*u*f,
        len(mms.tm)+mms.v1:.09j*u*u*f}
    vals=np.zeros((3,len(mms.tm)+len(mms.vm)),complex)
    for j,q in polys.items():
        for d in range(3):vals[d,j]=q.deriv(d)(r)
    return np.einsum("dkij,dj->ki",B,vals)

def fd_jets(pt,mms,r,t,h):
    def field(x):
        p,xi=mms.psi_xi(*x,0)
        return np.r_[cap.pack(cap.trace_reverse(pt.bg.fields(x)[0],p)),xi]
    v,d,dd=old.jets(field,np.array([r,t]),h,np.zeros(4))
    return np.array([v,d[1],d[2],dd[1,1],dd[1,2],dd[2,2]])

def second_mu(bg,r,h):
    v=np.asarray([bg.potentials(r/(1+r),np.cos(np.pi/2+j*h)) for j in (-2,-1,0,1,2)])
    return np.array([-1.,16.,-30.,16.,-1.])@v/(12*h*h)

def run(packets,out):
    rows=[];meta=[];cusps=[];mms=m.MMS(4)
    for name in ("id_BU0_401","id_BU8_401"):
        original=cap.load_packet(packets,name);b,nodal=mirrored(original)
        meta.append(dict(packet=name,packet_sha256=original.manifest["packet_sha256"],original_identity=original.identity,
                         diagnostic_mirror_identity=b.identity,mirror_nodal_error=nodal))
        for kind,bg in (("locked",original),("mirrored",b)):
            model=c.Layer(bg)
            for r in (.2,.4,.55):
                slope=np.array(bg.potentials(r/(1+r),0.,dm=1))
                h1=.0003;h2=.0025
                pred=(7./3.)*slope*(1/h1-1/h2)
                actual=second_mu(bg,r,h1)-second_mu(bg,r,h2)
                cusps.append(dict(packet=name,kind=kind,r=r,one_sided_mu_slope=slope.tolist(),
                    slope_norm=m.norm(slope),second_difference_change=actual.tolist(),
                    predicted_cusp_change=pred.tolist(),change_norm=m.norm(actual),
                    prediction_error=m.norm(actual-pred)))
                for t in (np.pi/2,np.pi/2-.02,np.pi/2+.02):
                    pt=NormalizedPoint(model,np.array([r,t]),h2)
                    E,T,*_=cap.frame_jets(r,t)
                    args=(None,np.linalg.inv(E),np.linalg.inv(T),True,False,True,None)
                    u=exact_jets(pt,mms,r,t);f=a.eval_local(pt,u,*args)
                    for h in (.0003,.00125,.0025):
                        v=fd_jets(pt,mms,r,t,h);g=a.eval_local(pt,v,*args)
                        rows.append(dict(packet=name,kind=kind,r=r,theta=t,background_step=h2,source_step=h,
                            value_difference=m.norm(u[0]-v[0]),theta2_difference=m.norm(u[5]-v[5]),
                            max_jet_difference=float(max(np.linalg.norm(u-v,axis=1))),
                            E_difference=m.norm(f["E"]-g["E"]),D_difference=m.norm(f["D"]-g["D"]),
                            Z_difference=m.norm(f["Z"]-g["Z"]),Euler_difference=m.norm(f["Euler"]-g["Euler"])))
    result=dict(scope="Experimental pointwise parity-reflected interpolation, not a replacement for locked G22 or the existing exterior DtN",meta=meta,cusp=cusps,rows=rows)
    out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    for name in ("id_BU0_401","id_BU8_401"):
        for kind in ("locked","mirrored"):
            eq=[q for q in rows if q["packet"]==name and q["kind"]==kind and q["theta"]==np.pi/2]
            print(name,kind,"slope",max(q["slope_norm"] for q in cusps if q["packet"]==name and q["kind"]==kind),
                  "max E",{h:max(q["E_difference"] for q in eq if q["source_step"]==h) for h in (.0003,.00125,.0025)},
                  "off eq max",max(q["E_difference"] for q in rows if q["packet"]==name and q["kind"]==kind and q["theta"]!=np.pi/2 and q["source_step"]==.0003),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("packets",type=Path);p.add_argument("output",type=Path);q=p.parse_args();run(q.packets,q.output)
