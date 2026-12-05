"""First-order slow graph for the singular six-row polar solid system."""
import json
import math
from pathlib import Path
import numpy as np
from compose_modes.background import BackgroundEOS,solve_background
from compose_modes.material import MaterialModel
from compose_modes.lowfreq import LowFrequencyPolar
from compose_modes.elastic_polar import polar_solid_block

star=solve_background(BackgroundEOS.from_material(MaterialModel.analytic(quartic_mev=0.),
        completion="declared_analytic_to_zero"),central_h=.15,max_step_h=.01)
op=LowFrequencyPolar(star,"equilibrated",2)
eye4=np.eye(4,dtype=complex)


def derivative(fun,x,d):
    return (fun(x-2*d)-8*fun(x-d)+8*fun(x+d)-fun(x+2*d))/(12*d)


def base(x,w):
    p=star.state_at_radius(float(x*star.radius_km))
    q=op.q(p)
    L,h0,_=op.low_scaled(p,w,eye4)
    h=q[2]+q[3]
    t0=h*(L[3]-math.exp(p.Lambda)*eye4[2]-(2-op.ell)*eye4[3])
    return np.array([eye4[0],eye4[1],h0,eye4[2],eye4[3],t0]),L,q


def graph(x,w,s,d,corrected):
    P,L,q=base(x,w)
    if corrected:
        target=x*derivative(lambda u:base(u,w)[0][5],x,d)+P[5]@L
        solid=polar_solid_block(2,w,q,s,np.eye(6))[0]
        # The H0 column scales like 1/s; its inverse is regular O(s).
        P[2]+=(target-solid[5]@P)/solid[5,2]
    return P


def main():
    rows=[]
    for x in [.807,.85,.9,.94,.973]:
        for w in [.4-.001j,1.55-.0001j]:
            for d in [2e-5,1e-5]:
                for s in [1e-4,1e-5,1e-6,1e-7,1e-8,1e-9,1e-10]:
                    P0,L,q=base(x,w)
                    A=polar_solid_block(2,w,q,s,np.eye(6))[0]
                    D=math.exp(2*q[5])*(2+3*q[1]-4*math.pi*x*x*q[2])/(8*math.pi)
                    item=dict(x=x,w=[w.real,w.imag],difference_step=d,s=s,
                              scaled_pivot=float((s*A[5,2]).real),leading_pivot=D)
                    for mode in ("raw","corrected"):
                        fun=lambda u:graph(u,w,s,d,mode=="corrected")
                        P=fun(x)
                        target=x*derivative(fun,x,d)+P@L
                        residual=A@P-target
                        item[mode]=dict(row_errors=np.linalg.norm(residual,axis=1).tolist(),
                                       max_abs=float(abs(residual).max()),
                                       relative_frobenius=float(np.linalg.norm(residual)/np.linalg.norm(target)),
                                       H0_graph_shift=float(np.linalg.norm(P[2]-P0[2])))
                    rows.append(item)
    out=dict(rows=rows,state="H1,K,H0,W,V,t=T2/s",derivative="x*d/dx")
    Path(__file__).with_name("fluid_graph.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    for s in [1e-4,1e-5,1e-6,1e-7,1e-8,1e-9,1e-10]:
        group=[r for r in rows if r["s"]==s]
        print(s,*(max(r[m]["relative_frobenius"] for r in group) for m in ("raw","corrected")),
              max(r["corrected"]["row_errors"][5] for r in group))


if __name__=="__main__":
    main()
