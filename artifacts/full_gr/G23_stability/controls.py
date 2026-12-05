"""Independent constrained least-squares algebra controls."""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.linalg import null_space,lstsq
import stability as st
from stability import norm,rel

def run(out):
    rng=np.random.default_rng(20261205);rows=[]
    for n,m,h in ((6,20,2),(12,40,3),(24,75,5)):
        a=rng.normal(size=(m,n))+1j*rng.normal(size=(m,n))
        H=rng.normal(size=(h,n))+1j*rng.normal(size=(h,n))
        b=rng.normal(size=h)+1j*rng.normal(size=h)
        f=rng.normal(size=m)+1j*rng.normal(size=m)
        E=rng.normal(size=(n+6,n))+1j*rng.normal(size=(n+6,n))
        scale=10.**np.linspace(-2,2,n)
        A=a*scale;H=H*scale;E=E*scale
        xp,Z,info=st.hard_space(H,b,A)
        Zf,wh=st.whiten(Z,E)
        x,_,fac=st.solve_small(A,f,Zf,xp);y,_,_=st.solve_small(A,f,Z,xp)
        # Independent solution using unscaled hard nullspace and LAPACK.
        xp0=lstsq(H,b)[0];Z0=null_space(H)
        z=xp0+Z0@lstsq(A@Z0,f-A@xp0)[0]
        U,u,s,V=fac
        gain,v,_=st.gain(E,Zf,V,s);eta=U@(u@v)
        # Explicit pseudoinverse in original null coordinates, independent gain.
        gg=np.linalg.norm(E@Z0@np.linalg.pinv(A@Z0),2)
        eps=1e-5
        zz=xp0+Z0@lstsq(A@Z0,f+eps*eta-A@xp0)[0]
        obs=norm(E@(zz-x))/eps
        row=dict(n=n,m=m,hard=h,field_whitening=wh,
                 coordinate_agreement=rel(E@x,E@y),independent_agreement=rel(E@x,E@z),
                 hard_error=norm(H@x-b),gain=gain,independent_gain=gg,perturbed_gain=obs,
                 gain_relative_error=abs(gain-gg)/gg,perturbation_relative_error=abs(gain-obs)/gain)
        assert row["coordinate_agreement"]<1e-10 and row["independent_agreement"]<1e-9
        assert row["hard_error"]<1e-10 and row["gain_relative_error"]<1e-9 and row["perturbation_relative_error"]<1e-6
        rows.append(row)
    # A right basis transformation must NOT improve an already exact least
    # squares field solution. Changing row weights genuinely changes it.
    A=np.array([[1.,0.],[0.,1.],[1.,1.]])
    b=np.array([0.,0.,1.])
    x=lstsq(A,b)[0];y=lstsq(A*np.array([1.,10.,1.])[:,None],b*np.array([1.,10.,1.]))[0]
    ctrl=dict(unweighted=x.tolist(),weighted=y.tolist(),difference=norm(y-x))
    assert ctrl["difference"]>.1
    out.write_text(json.dumps(dict(rows=rows,row_weight_negative_control=ctrl),indent=2)+"\n")
    print(json.dumps(dict(rows=rows,row_weight_negative_control=ctrl),indent=2))
if __name__=="__main__":
    q=argparse.ArgumentParser();q.add_argument("out",type=Path);run(q.parse_args().out)
