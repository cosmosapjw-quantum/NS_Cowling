"""BU0 polar eigenfields and finite-annulus Lorenz-gauge transformation."""
import argparse
import json
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp, solve_bvp
from scipy.interpolate import CubicSpline
from scipy.optimize import newton

from compose_modes.background import solve_background
from compose_modes.exterior import ExteriorProblem
from compose_modes.operators import (C_KM, KAPPA, Jet, spherical_metric_jet,
    matter_perturbation_map, tensor_residual, orthonormal, _connection)
from compose_modes.polar import PolarOperator
from compose_modes.rotating_modes import RestMassPolytrope
from reference.fullgr.oracles import ld_matrix

ROOT = Path(__file__).resolve().parents[4]
M = 2
ELL = 2
A, B = .12, .90


def harmonic(theta):
    s, c = np.sin(theta), np.cos(theta)
    Y, Yt, Ytt, Yttt = s*s, 2*s*c, 2*(c*c-s*s), -8*s*c
    # Covariant angular gradient raised on the unit sphere.
    return (np.array([Y,Y,Yt,2j]),
            np.array([Yt,Yt,Ytt,0j]),
            np.array([Ytt,Ytt,Yttt,0j]))


def scaled_metric(star, x, theta):
    R = star.radius_km
    q = star.state_at_radius(float(R*x))
    met = spherical_metric_jet(q, theta)
    D = np.array([R,R,1.,1.])
    s = np.outer(D,D)/R**2
    return q, Jet(met.value*s, met.first*s*D[:,None,None],
                  met.second*s*D[:,None,None,None]*D[None,:,None,None])


def rv(v, vp, vpp, theta, w):
    y, yt, ytt = harmonic(theta)
    radial = np.array([v[0],v[1],v[2],v[2]])
    prime = np.array([vp[0],vp[1],vp[2],vp[2]])
    second = np.array([vpp[0],vpp[1],vpp[2],vpp[2]])
    t, f = -1j*w, 1j*M
    z = radial*y
    d = np.array([t*z, prime*y, radial*yt, f*z])
    dd = np.array([[t*d[0], t*d[1], t*d[2],t*d[3]],
                   [t*d[1],second*y,prime*yt,f*d[1]],
                   [t*d[2],prime*yt,radial*ytt,f*d[2]],
                   [t*d[3],f*d[1],f*d[2],f*d[3]]])
    return z,d,dd


def lie(met,v,dv,ddv):
    g,dg,ddg = met.value,met.first,met.second
    h = np.einsum("k,kab->ab",v,dg)+dv@g+g@dv.T
    dh = np.einsum("jk,kab->jab",dv,dg)+np.einsum("k,jkab->jab",v,ddg)
    dh += ddv@g+np.swapaxes(ddv@g,1,2)
    dh += np.einsum("ab,jbc->jac",dv,dg)+np.einsum("jab,cb->jac",dg,dv)
    return h,dh


def lorenz(met,h,dh):
    g,dg,ddg = met.value,met.first,met.second
    inv = np.linalg.inv(g)
    G,_,_,_,i1 = _connection(dg,ddg,inv)
    cov = dh-np.einsum("kab,kc->abc",G,h)-np.einsum("kac,bk->abc",G,h)
    trace_d = np.einsum("iab,ab->i",i1,h)+np.einsum("ab,iab->i",inv,dh)
    return np.einsum("ab,abc->c",inv,cov)-trace_d/2


def profile(star, mode, seed, cells=96):
    op = PolarOperator(star,"equilibrated",ELL)
    R = star.radius_km
    ext = ExteriorProblem.from_background(star,ELL,"polar")
    x0 = .00075
    xc = star.state_at_enthalpy(.45*star.central_h).r_km/R
    hs = 2.5e-5*star.central_h
    x1 = star.state_at_enthalpy(hs).r_km/R
    def integrate(freq):
        om = freq*2*np.pi
        w = om*R/C_KM
        def rhs(x,y):
            mat = ld_matrix(star.state_at_radius(float(x*R)),R,op.Hc,w,ELL,"equilibrated")
            return (mat@y.reshape(4,-1)).reshape(-1)
        yi = op.regular_basis(om,x0*R)
        yo,raw = op._surface_basis(om,hs,1)
        def run(xa,xb,y):
            sol = solve_ivp(rhs,(xa,xb),y.flatten(),rtol=2e-11,atol=2e-13,
                            method="DOP853",max_step=1/cells,dense_output=True)
            if not sol.success:
                raise RuntimeError(sol.message)
            return sol
        si,so = run(x0,xc,yi),run(x1,xc,yo)
        row = np.array([op.surface_state_to_master(raw[:,j],om) for j in range(3)]).T
        wave = ext.collocation(om,R,theta=1.4,points=96,scale=10.)["state"].copy()
        wave[1] *= R/star.mass_geom_km
        mat = np.zeros((5,5),complex)
        mat[:4,:2] = si.sol(xc).reshape(4,2)
        mat[:4,2:] = -so.sol(xc).reshape(4,3)
        mat[4,2:] = row[0]*wave[1]-row[1]*wave[0]
        return mat,si,so,raw
    freq = newton(lambda f:np.linalg.det(integrate(f)[0]),seed,x1=seed+.01,
                  tol=1e-8,maxiter=14)
    mat,si,so,raw = integrate(freq)
    norm = np.linalg.norm(mat,axis=0)
    _,sg,vh = np.linalg.svd(mat/norm)
    coef = vh[-1].conj()/norm
    coef /= (raw@coef[2:])[2]
    om = freq*2*np.pi
    def fields(x):
        q = star.state_at_radius(float(R*x))
        z = si.sol(x).reshape(4,2)@coef[:2] if x<xc else so.sol(x).reshape(4,3)@coef[2:]
        v = op.bulk(q,om,z)
        fac = x**ELL
        s = -1j*om*R/C_KM
        metric = np.array([-np.exp(2*q.Phi)*fac*v["H0"],
                           -s*x*fac*z[0],
                           -np.exp(2*q.Lambda)*fac*v["H0"],
                           -x*x*fac*z[1]])
        fluid = np.array([x**(ELL-1)*np.exp(-q.Lambda)*z[2],-x**(ELL-2)*v["V"]])
        return metric,fluid,v["DeltaP"]*R**2
    return dict(mode=mode,frequency_Hz=[freq.real,freq.imag],
                matching_relative=float(sg[-1]/sg[0]), match_x=xc),om*R/C_KM,fields


def rw_tensor(vals,theta):
    out = np.zeros((4,4),complex)
    Y = np.sin(theta)**2
    out[0,0],out[0,1],out[1,1],out[2,2] = Y*vals
    out[1,0] = out[0,1]
    out[3,3] = out[2,2]*Y
    return out


def rw_first(vals,prime,theta,w):
    h = rw_tensor(vals,theta)
    htheta = np.zeros((4,4),complex)
    Yt = 2*np.sin(theta)*np.cos(theta)
    htheta[0,0],htheta[0,1],htheta[1,1],htheta[2,2] = Yt*vals
    htheta[1,0] = htheta[0,1]
    htheta[3,3] = 2*htheta[2,2]*np.sin(theta)**2
    return h,np.array([-1j*w*h,rw_tensor(prime,theta),htheta,2j*h])


def gauge_solve(star,w,fields,N):
    theta = 1.07
    grid = np.linspace(A,B,N)
    values = CubicSpline(grid,np.array([fields(x)[0] for x in grid]),axis=0)
    mats=[];forces=[];angular_redundancy=[];leading_defect=[]
    zero = np.zeros(3,dtype=complex)
    for x in grid:
        _,met = scaled_metric(star,x,theta)
        h,dh = rw_first(values(x),values(x,1),theta,w)
        rhs = lorenz(met,h,dh)
        ops=[]
        for j in range(9):
            z = np.zeros(9,complex)
            z[j] = 1.
            T,dT = lie(met,*rv(*z.reshape(3,3),theta,w))
            ops.append(lorenz(met,T,dT))
        mat=np.array(ops).T
        angular_redundancy.append(np.max(np.abs(mat[3] - mat[2]*2j*np.sin(theta)**2/(2*np.sin(theta)*np.cos(theta)))))
        # Principal part of the covector wave operator: g^xx g_{mu nu}.
        principal=np.diag(np.diag(met.value)[:3]*harmonic(theta)[0][:3]/met.value[1,1])
        leading_defect.append(np.max(np.abs(mat[:3,6:]-principal)))
        angular_redundancy.append(abs(rhs[3]-rhs[2]*2j*np.sin(theta)**2/(2*np.sin(theta)*np.cos(theta))))
        mats.append(np.linalg.solve(mat[:3,6:],-mat[:3,:6]))
        forces.append(np.linalg.solve(mat[:3,6:],rhs[:3]))
    P=CubicSpline(grid,np.array(mats),axis=0)
    F=CubicSpline(grid,np.array(forces),axis=0)
    def fun(x,y):
        z=y[:6]+1j*y[6:]
        dz=np.vstack([z[3:],np.einsum("xij,jx->ix",P(x),z)+F(x).T])
        return np.vstack([dz.real,dz.imag])
    def bc(ya,yb):
        return np.r_[ya[:3],ya[6:9],yb[:3],yb[6:9]]
    sol=solve_bvp(fun,bc,grid,np.zeros((12,N)),tol=2e-9,max_nodes=10000)
    if not sol.success:
        raise RuntimeError(sol.message)
    def coefficients_at(x,z):
        return np.r_[z[3:],P(x)@z+F(x)]
    def gauge(x,theta):
        z=sol.sol(x)
        z=z[:6]+1j*z[6:]
        return rv(z[:3],z[3:],P(x)@z+F(x),theta,w)
    def local(center,step):
        z=sol.sol(center)
        z=z[:6]+1j*z[6:]
        branches=[]
        for end in (center-2.1*step,center+2.1*step):
            branch=solve_ivp(coefficients_at,(center,end),z,method="DOP853",
                             rtol=3e-13,atol=3e-15,dense_output=True)
            if not branch.success:
                raise RuntimeError(branch.message)
            branches.append(branch.sol)
        def evaluate(x,theta):
            v=branches[int(x>=center)](x)
            return rv(v[:3],v[3:],P(x)@v+F(x),theta,w)
        return evaluate
    gauge.local=local
    return gauge,dict(N=N,nodes=len(sol.x),max_rms=float(max(sol.rms_residuals)),
                      angular_redundancy=float(max(angular_redundancy)),
                      leading_coefficient_absolute_defect=float(max(leading_defect)),
                      endpoint_absolute_defect=float(np.max(np.abs(bc(sol.y[:,0],sol.y[:,-1])))))


def tensor_jet(star,w,fields,x,theta,gauge,step):
    d1=np.array([1,-8,0,8,-1])/(12*step)
    d2=np.array([-1,16,-30,16,-1])/(12*step*step)
    hs=np.empty((5,5,4,4),complex)
    for i in range(5):
        r=x+(i-2)*step
        val=fields(r)[0]
        for j in range(5):
            th=theta+(j-2)*step
            h=rw_tensor(val,th)
            if gauge:
                _,met=scaled_metric(star,r,th)
                change,_=lie(met,*gauge(r,th))
                h=h-change
            hs[i,j]=h
    h=hs[2,2]
    dh=np.array([-1j*w*h,np.einsum("i,iab->ab",d1,hs[:,2]),
                        np.einsum("i,iab->ab",d1,hs[2]),2j*h])
    dd=np.zeros((4,4,4,4),complex)
    for j in range(4):
        dd[0,j]=dd[j,0]=-1j*w*dh[j]
        dd[3,j]=dd[j,3]=2j*dh[j]
    dd[1,1]=np.einsum("i,iab->ab",d2,hs[:,2])
    dd[2,2]=np.einsum("i,iab->ab",d2,hs[2])
    dd[1,2]=dd[2,1]=np.einsum("i,j,ijab->ab",d1,d1,hs)
    # Preserve exact complex symmetric Jet contract.
    sym=lambda a:(a+a.swapaxes(-1,-2))/2
    return Jet(sym(h),sym(dh),sym(dd))


def check(star,w,fields,gauge,x,theta,step):
    q,met=scaled_metric(star,x,theta)
    R=star.radius_km
    _,uv,D=fields(x)
    up=(fields(x-2*step)[1]-8*fields(x-step)[1]+8*fields(x+step)[1]-fields(x+2*step)[1])/(12*step)
    z,dz,_=rv(np.r_[0.,uv],np.r_[0.,up],np.zeros(3),theta,w)
    if gauge:
        v,dv,_=gauge(x,theta)
        z=z+v;dz=dz+dv
    jet=tensor_jet(star,w,fields,x,theta,gauge.local(x,step) if gauge else None,step)
    u=np.array([np.exp(-q.Phi),0.,0.,0.])
    du=np.zeros((4,4))
    du[1,0]=-q.dPhi_dr*R*u[0]
    grad=lambda x:np.array([0.,x,0.,0.])
    stress=matter_perturbation_map(met,jet,u,du,q.n,q.epsilon*R**2,q.pressure*R**2,
            (q.epsilon+q.pressure)*R**2*q.chi_eq,grad(R*q.dn_dr),grad(R**3*q.de_dr),
            grad(R**3*q.dP_dr),z,dz)
    residual=tensor_residual(met,jet,stress["T"],stress["delta_T"])
    g=met.value
    G=np.max(np.abs(orthonormal(residual["delta_G"],g)))
    t=KAPPA*np.max(np.abs(orthonormal(stress["delta_T"],g)))
    Ein=np.max(np.abs(orthonormal(residual["delta_E"],g)))/max(G,t,1e-30)
    gauge_cov=lorenz(met,jet.value,jet.first)
    s=np.sqrt(abs(np.diag(g)))
    rel=np.linalg.norm(gauge_cov/s)/max(np.linalg.norm(orthonormal(jet.value,g)),1e-30)
    p_expected=D*np.sin(theta)**2
    perr=abs(stress["Delta_pressure"]-p_expected)/max(abs(p_expected),1e-30)
    return dict(x=x,theta=theta,step=step,gauge_applied=bool(gauge),
                tensor_relative=float(Ein),lorenz_relative=float(rel),
                lagrangian_p_relative=float(perr),
                Delta_pressure=[stress["Delta_pressure"].real,stress["Delta_pressure"].imag],
                Delta_epsilon=[stress["Delta_epsilon"].real,stress["Delta_epsilon"].imag])


def verify(result):
    assert [m["mode"] for m in result["modes"]]==["f","p1"]
    for m in result["modes"]:
        assert m["matching_relative"] < 1e-11
        assert max(abs(v) for v in m["frequency_difference_Hz"]) < 1e-5
        comparison=[]
        for r in m["runs"]:
            assert r["angular_redundancy"] < 1e-12
            assert r["leading_coefficient_absolute_defect"] < 1e-12
            assert r["endpoint_absolute_defect"] < 1e-12
            rows=[v for v in r["rows"] if v["step"]==.0004]
            assert len(rows)==16
            transformed=[v for v in rows if v["gauge_applied"]]
            raw=[v for v in rows if not v["gauge_applied"]]
            for v in raw+transformed:
                assert v["tensor_relative"] < 1e-7
                assert v["lagrangian_p_relative"] < 1e-8
            comparison.append(max(v["lorenz_relative"] for v in transformed))
        assert comparison[-1] < 2e-8
        assert comparison[-1] < comparison[0]/100


def run(output):
    config=json.loads((ROOT/"specs/full_gr/axisymmetric_equilibrium_matrix.json").read_text())["model"]
    eos=RestMassPolytrope(config["K_mass_units"]*config["length_unit_km"]**2)
    star=solve_background(eos,central_h=config["h_c"],max_step_h=.002)
    star.state_at_radius=lru_cache(maxsize=18000)(star.state_at_radius)
    refs=json.loads((ROOT/"artifacts/full_gr/G23_development/ivp/spherical_polar.json").read_text())["modes"]
    result={"radial_stencil_gauge":"Local high-order propagation from the global annulus BVP value at each test radius; avoids derivative jumps of the BVP interpolant","scope":"BU0 rest-density polytrope, m=2 even-parity l=2, finite annulus Lorenz gauge",
            "annulus_r_over_R":[A,B],"mass_geom_km":star.mass_geom_km,"radius_km":star.radius_km,"modes":[]}
    for mode in ("f","p1"):
        base=refs[mode]["refinements"][-1]
        record,w,fields=profile(star,mode,complex(base["f_real_Hz"],base["f_imag_Hz"]))
        record["frequency_difference_Hz"]=[record["frequency_Hz"][0]-base["f_real_Hz"],
                                           record["frequency_Hz"][1]-base["f_imag_Hz"]]
        record["runs"]=[]
        for N in (101,201,401):
            gauge,summary=gauge_solve(star,w,fields,N)
            rows=[]
            for x in (.173,.361,.638,.843):
                for theta in (.77,1.23):
                    for step in (8e-4,4e-4,2e-4):
                        for transformation in (None,gauge):
                            rows.append(check(star,w,fields,transformation,x,theta,step))
            summary["rows"]=rows
            record["runs"].append(summary)
            print(mode,N,summary["max_rms"],max(r["lorenz_relative"] for r in rows if r["gauge_applied"]),
                  max(r["tensor_relative"] for r in rows if r["gauge_applied"]),flush=True)
        result["modes"].append(record)
        output.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    verify(result)
    return result


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("output",type=Path)
    parser.add_argument("--verify",action="store_true")
    args=parser.parse_args()
    if args.verify:
        verify(json.loads(args.output.read_text()))
    else:
        run(args.output)
