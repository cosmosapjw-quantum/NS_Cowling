"""Independent Cartesian equilibrium and interpolation audit."""
import argparse,json
from pathlib import Path
import sys
import numpy as np
from functools import lru_cache

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"G23_center"))
import center
from center import cap,c,old
from regular_background import RegularBackground
from equator_probe import exact_jets,fd_jets

def norm(x):return float(np.linalg.norm(x))
def cart_metric(bg,X):
    x,y,z=np.asarray(X);r=float(np.linalg.norm(X));mu=z/r if r else 0.
    rho,g,alpha,om=bg.potentials(r/(1+r),mu)
    lapse=np.exp(g+rho);A2=np.exp(2*alpha);B2=np.exp(g-rho);w=om*bg.re
    p=x*x+y*y;e=np.array([-y,x,0.])
    # Cartesian form: no coordinate singularity on the axis or at the center.
    delta=bg.native(r/(1+r),mu)[2] if isinstance(bg,RegularBackground) else (g-rho)/2-alpha
    G=np.zeros((4,4))
    G[0,0]=-lapse+B2*p*w*w;G[0,1:]=G[1:,0]=-B2*w*e
    G[1:,1:]=A2*np.eye(3)
    if p>0:G[1:,1:]+=A2*np.expm1(2*delta)/p*np.outer(e,e)
    return G

def cart_stress(bg,X,g):
    x,y,z=np.asarray(X);r=norm(X);mu=z/r if r else 0.
    if r>bg.surface(mu)/bg.re:return np.zeros((4,4))
    h,O,_=bg.enthalpy_at(r/(1+r),mu)
    K=bg.K/bg.re**2;n=np.expm1(h)/(2*K);p=K*n*n
    u=np.r_[1.,bg.re*O*np.array([-y,x,0.])]
    u=u/np.sqrt(-u@g@u)
    return (n+2*p)*np.outer(g@u,g@u)+p*g

def cart_jets(bg,X,h):
    @lru_cache(None)
    def f(k):return cart_metric(bg,np.asarray(X)+h*np.asarray(k))
    zero=(0,0,0);g=f(zero);d=np.zeros((4,4,4));dd=np.zeros((4,4,4,4))
    for a in range(3):
        e=np.eye(3,dtype=int)[a]
        for i,v,w in zip(old.OFF,old.D1,old.D2):
            val=f(tuple(i*e));d[a+1]+=v*val/h;dd[a+1,a+1]+=w*val/h**2
        for b in range(a):
            eb=np.eye(3,dtype=int)[b]
            for i,v in zip(old.OFF,old.D1):
                for j,w in zip(old.OFF,old.D1):
                    if v*w:dd[a+1,b+1]+=v*w*f(tuple(i*e+j*eb))/h**2
            dd[b+1,a+1]=dd[a+1,b+1]
    return g,d,dd

def point_metrics(bg,points):
    rows=[]
    for x,theta in points:
        X=np.array([x*np.sin(theta),0.,x*np.cos(theta)])
        for h in (.004,.002,.001):
            g,d,dd=cart_jets(bg,X,h)
            Ein=old.einstein(g,d,dd);T=8*np.pi*cart_stress(bg,X,g)
            F=Ein-T;den=max(norm(T),1.)
            rows.append(dict(x=x,theta=theta,h=h,Einstein_norm=norm(Ein),matter_norm=norm(T),
                residual=norm(F),scaled=norm(F)/den))
    return rows

def node_errors(base,b):
    ss,mm=np.meshgrid(base.s[::2],base.mu,indexing="ij")
    out=np.asarray(b.potentials(ss,mm))
    raw=np.array([base.data[k][::2] for k in ("rho_metric","gamma","alpha","omega")])
    x=ss/(1-ss);sel=x<=4
    diff=out-raw
    h,_,v=b.enthalpy_at(ss[x<.1],mm[x<.1])
    # Surface and nodal checks are independent of the fitted metric derivatives.
    return dict(max_potential_error=[float(np.max(abs(d))) for d in diff],
        compact_max_potential_error=[float(np.max(abs(d[sel]))) for d in diff],
        max_surface_shift=float(np.max(abs(b.surface_r-base.surface_r))/b.re),
        central_H_error=float(abs(b.enthalpy_at(0.,0.)[0]-base.hc)),
        origin_angular_spread=norm(np.asarray(b.potentials(0.,np.array([0.,.5,.9,1.])))-
                np.asarray(b.potentials(0.,0.))[:,None]),
        axis_delta=max(abs((b.potentials(s,1.)[1]-b.potentials(s,1.)[0])/2-b.potentials(s,1.)[2]) for s in (.0,.03,.1,.2,.4,.7)),
        equator_slope=max(norm(b.potentials(s,0.,dm=1)) for s in (.0,.03,.1,.2,.4,.7)))

def derivative_audit(bg):
    rows=[]
    for x,mu in ((.025,.3),(.044,.7),(.06,0.),(.10,-.4),(.121,.8),(.4,.0),(.8,.3),(1.4,-.7),(3.5,.8)):
        s=x/(1+x)
        for h in (.0005,.00025):
            g,d,dd=old.jets(lambda X:np.asarray(bg.potentials(*X)),np.array([s,mu]),h,np.zeros(4))
            ana=[np.asarray(bg.potentials(s,mu,ds=i,dm=j)) for i,j in ((1,0),(0,1),(2,0),(1,1),(0,2))]
            num=[d[1],d[2],dd[1,1],dd[1,2],dd[2,2]]
            rows.append(dict(x=x,mu=mu,h=h,errors=[norm(u-v)/max(1.,norm(u)) for u,v in zip(ana,num)]))
    return rows

def equator_audit(bg):
    rows=[];mms=center.MMS(4);model=c.Layer(bg)
    for r in (.2,.4,.55):
        for t in (np.pi/2,np.pi/2-.02,np.pi/2+.02):
            pt=c.NormalizedPoint(model,np.array([r,t]),.0025)
            E,T,*_=cap.frame_jets(r,t)
            args=(None,np.linalg.inv(E),np.linalg.inv(T),True,False,True,None)
            u=exact_jets(pt,mms,r,t);f=center.a.eval_local(pt,u,*args)
            for h in (.0003,.00125,.0025):
                v=fd_jets(pt,mms,r,t,h);g=center.a.eval_local(pt,v,*args)
                rows.append(dict(r=r,theta=t,h=h,E_difference=norm(f["E"]-g["E"]),D_difference=norm(f["D"]-g["D"]),
                                 Z_difference=norm(f["Z"]-g["Z"])))
    return rows

def run(packets,name,output):
    base=cap.load_packet(packets,name)
    points=[(0.,0.)]+[(r,t) for r in (.02,.06,.12,.2,.4,.55,1.4,2.1,3.5)
        for t in (0.,.65,np.pi/2)]
    rows=[]
    for label,b in [("locked",base),("d16_k3",RegularBackground(base,16,3)),
                ("d24_k5",RegularBackground(base,24,5)),("d32_k5",RegularBackground(base,32,5))]:
        n=node_errors(base,b);eq=equator_audit(b);p=point_metrics(b,points)
        row=dict(label=label,identity=b.identity,params=getattr(b,"params",None),node=n,point=p,
                 equator=eq,derivative=derivative_audit(b) if label!="locked" else [])
        rows.append(row)
        test=[q for q in p if q["h"]==.001]
        print(name,label,n,"center",test[0]["scaled"],
              "interior max",max(q["scaled"] for q in test if q["x"]<.56),
              "outer max",max(q["scaled"] for q in test if q["x"]>1.),
              "equator E",max(q["E_difference"] for q in eq if q["h"]==.0003 and q["theta"]==np.pi/2),
              "derivative max",max([max(q["errors"]) for q in row["derivative"]],default=0.),flush=True)
    output.write_text(json.dumps(dict(packet=name,packet_sha256=base.manifest["packet_sha256"],rows=rows),indent=2,allow_nan=False)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("packets",type=Path);p.add_argument("packet");p.add_argument("output",type=Path)
    a=p.parse_args();run(a.packets,a.packet,a.output)
