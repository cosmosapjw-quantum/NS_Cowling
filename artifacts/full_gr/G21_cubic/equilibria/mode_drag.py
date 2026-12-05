"""Pull back the dipolar equilibrium dragging correction to G21 material shells."""
import argparse
import json
from pathlib import Path

import numpy as np
from numpy.polynomial import Chebyshev
from numpy.polynomial.legendre import leggauss
from scipy.linalg import lstsq
from scipy.optimize import minimize_scalar

from compose_modes.background import solve_background
from compose_modes.background_adapters import EquilibriumAdapter, sha
from compose_modes.rotating_modes import RestMassPolytrope, Pencil
from compose_modes.slow_rotation import SlowRotationBackground
from build_fields import ROOT


def sampled_isobars(b, hs, angles):
    mu,wg=leggauss(angles)
    mu=(mu+1)/2
    # Pull the spinning star back to the spherical enthalpy shells before
    # taking any spin or radial derivative. G22 stores log-specific enthalpy.
    lo=np.zeros((len(hs),len(mu)))
    hi=np.broadcast_to(b.surface(mu),lo.shape).copy()
    for k in range(45):
        mid=(lo+hi)/2
        h=b.enthalpy_at(mid/(b.re+mid),mu)[0]
        inner=h>hs[:,None]
        lo,hi=np.where(inner,mid,lo),np.where(inner,hi,mid)
    r=(hi+lo)/2
    # w=1-omega_drag/Omega and the axial dipole angular basis is P'_1=1.
    w=1-b.potentials(r/(b.re+r),mu)[3]/b.Oc
    return w@(.75*wg*(1-mu*mu))


def prepare(bg,rotation,models,angles,degree):
    x=(1-np.cos(np.pi*(np.arange(43)+.5)/43))/2
    hs=np.array([bg.state_at_radius(float(t*bg.radius_km)).h for t in x])
    y=np.array([sampled_isobars(b,hs,angles) for b in models])
    eta=np.array([b.manifest["eta"] for b in models])
    scale=max(eta)
    coefficients=np.polynomial.polynomial.polyfit(eta/scale,y,2)
    slope=coefficients[1]/scale
    # Smooth representation in x^2 maintains the derivative's odd central parity.
    poly=Chebyshev.fit(x*x,slope,degree,domain=[0,1])
    return poly,dict(sample_x=x.tolist(),w_slope=slope.tolist(),max_profile_fit=float(max(abs(poly(x*x)-slope))),
                     extrapolated_Hartle_error=float(max(abs(coefficients[0]-np.array([rotation.fields(float(z))["w"] for z in x])))))


class Shift:
    def __init__(self,rotation,poly,eta):
        self.rot,self.poly,self.eta=rotation,poly,eta
        self.normalizer,self.tov=rotation.normalizer,rotation.tov
        self.deriv=poly.deriv() if poly is not None else None
    def raw(self,x):
        y=self.rot.raw(x).copy()
        if self.poly is None:
            y[:2] *= 1+self.eta
            return y
        y[0]+=self.eta*self.normalizer*self.poly(x*x)
        y[1]+=self.eta*self.normalizer*2*x*self.deriv(x*x)
        return y


def solve(bg,poly,scale,L,n,centers):
    count=3*n
    x=(1-np.cos(np.pi*(np.arange(count)+.5)/count))/2
    xoff=(1-np.cos(np.pi*(np.arange(count+3)+.27)/(count+3)))/2
    base=Pencil(Shift(bg,poly,0.),2,L,n,x)
    plus=Pencil(Shift(bg,poly,scale),2,L,n,x)
    minus=Pencil(Shift(bg,poly,-scale),2,L,n,x)
    check=Pencil(Shift(bg,poly,scale),2,L,n,xoff,project=False)
    result=[]
    for center in centers:
        def root(p):
            opt=minimize_scalar(lambda k:p.fit(k)[0],bounds=(center-.0015,center+.0015),
                   method="bounded",options={"xatol":2e-14})
            if not opt.success or abs(opt.x-center)>.00145:
                raise ValueError("root at boundary")
            return float(opt.x)
        k=root(base)
        kp,km=root(plus),root(minus)
        err,v,_=base.fit(k)
        # In the reduced pencil z retains just U,W, read them from the full vector.
        z=np.concatenate([v[base.sl[f]] for f in base.fields if f[0] in ("U","W")])
        dmat=(plus.D0+k*plus.D1-minus.D0-k*minus.D1)/(2*scale)
        operator=(base.D0+k*base.D1)@base.reduced_Z
        coeff,_,_,_=lstsq(np.column_stack((operator,base.D1@z)),-dmat@z,cond=1e-13,lapack_driver="gelsy")
        _,vp,_=plus.fit(kp)
        result.append(dict(kappa0=k,b_fd=(kp-km)/(2*scale),b_linearized=float(coeff[-1]),
                           step_eta=scale,offgrid_plus=max(check.validate(kp,vp).values())))
    return result


def main(packets,output):
    matrix=json.loads((ROOT/"specs/full_gr/rotating_mode_matrix.json").read_text())
    index=json.loads((Path(__file__).parent/"index.json").read_text())
    coeffs={}
    for C in (150,165):
        centers=(.59017,.43319) if C==150 else (.57911,.42265)
        obj={}
        for N,limit,angles,degree in ((401,.035,20,10),(401,.017,28,8),(201,.035,20,10)):
            models=[]
            for row in index:
                if row["model"].startswith(f"C{C}_N{N}_") and .00075<row["eta"]<limit:
                    p=packets/(row["model"]+".json")
                    assert sha(p)==row["manifest"]
                    models.append(EquilibriumAdapter.load(p,interpolation="parity_even"))
            star=solve_background(RestMassPolytrope(matrix["model"]["K_km2"]),
                   central_h=models[0].hc,rtol=2e-11,max_step_h=.003)
            rot=SlowRotationBackground.solve(star,rtol=3e-11,step=.02)
            poly,rows=prepare(star,rot,models,angles,degree)
            key=f"N{N}_eta{limit}"
            obj[key]=dict(**rows,axes=[b.manifest["model_id"] for b in models],angular_points=angles,
                          poly_degree=degree,diagnostics=[])
            for L,n,step in ((10,12,.002),(14,16,.002),(14,16,.0007)):
                obj[key]["diagnostics"].append(dict(lmax=L,radial=n,
                      branches=solve(rot,poly,step,L,n,centers)))
        # With w -> (1+eta)w every rotation/vorticity row in A scales by
        # the same factor, while B and the eliminated static constraints stay fixed.
        control=solve(rot,None,.002,14,16,centers)
        if any(abs(r["b_fd"]-r["kappa0"])>2e-5 for r in control):
            raise ValueError("uniform dragging scaling control")
        obj["uniform_scale_control"]=control
        coeffs[C]=obj
    output.write_text(json.dumps(dict(branches=["sectoral","secondary"],response=coeffs),indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("packets",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args();main(args.packets,args.output)
