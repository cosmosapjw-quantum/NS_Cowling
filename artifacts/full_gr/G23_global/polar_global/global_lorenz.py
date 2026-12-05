"""Center-to-exterior Lorenz gauge for outgoing spherical BU0 polar modes."""
import argparse
import json
from functools import lru_cache
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_bvp, solve_ivp
from scipy.interpolate import CubicSpline

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0,str(HERE.parent.parent/"G23_next/polar"))
from polar_lorenz import (scaled_metric, rv, lie, lorenz,
                          rw_first, tensor_jet, check, ld_matrix)
from compose_modes.background import solve_background
from compose_modes.operators import C_KM, Jet, _connection, linearize, orthonormal
from compose_modes.exterior import ExteriorProblem, potential, series_state
from compose_modes.polar import PolarOperator
from compose_modes.rotating_modes import RestMassPolytrope

ELL=2
THETA=1.07


def physical_fields(star, f):
    """Independent two-sided RW solution with inherited endpoint expansions."""
    op=PolarOperator(star,"equilibrated",ELL)
    R=star.radius_km
    omega=2*np.pi*f
    w=omega*R/C_KM
    x0=.00075
    xc=star.state_at_enthalpy(.45*star.central_h).r_km/R
    hs=2.5e-5*star.central_h
    x1=star.state_at_enthalpy(hs).r_km/R
    def rhs(x,y):
        mat=ld_matrix(star.state_at_radius(float(x*R)),R,op.Hc,w,ELL,"equilibrated")
        return (mat@y.reshape(4,-1)).reshape(-1)
    y0=op.regular_basis(omega,x0*R)
    y1,raw=op._surface_basis(omega,hs,1)
    def solve(a,b,y):
        sol=solve_ivp(rhs,(a,b),y.flatten(),rtol=2e-11,atol=2e-13,
            method="DOP853",max_step=1/96,dense_output=True)
        if not sol.success:
            raise RuntimeError(sol.message)
        return sol
    s0,s1=solve(x0,xc,y0),solve(x1,xc,y1)
    row=np.array([op.surface_state_to_master(raw[:,j],omega) for j in range(3)]).T
    ext=ExteriorProblem.from_background(star,ELL,"polar")
    wave=ext.collocation(omega,R,theta=1.4,points=96,scale=10.)["state"].copy()
    wave[1]*=R/star.mass_geom_km
    mat=np.zeros((5,5),complex)
    mat[:4,:2]=s0.sol(xc).reshape(4,2)
    mat[:4,2:]=-s1.sol(xc).reshape(4,3)
    mat[4,2:]=row[0]*wave[1]-row[1]*wave[0]
    scale=np.linalg.norm(mat,axis=0)
    _,s,vh=np.linalg.svd(mat/scale)
    coeff=vh[-1].conj()/scale
    coeff/=(raw@coeff[2:])[2]
    surface=raw@coeff[2:]
    def fields(x):
        if not x0<=x<=x1:
            raise ValueError("physical RW dense output outside radial patch")
        q=star.state_at_radius(float(R*x))
        z=s0.sol(x).reshape(4,2)@coeff[:2] if x<xc else s1.sol(x).reshape(4,3)@coeff[2:]
        v=op.bulk(q,omega,z)
        vals=np.array([-np.exp(2*q.Phi)*x*x*v["H0"],1j*w*x**3*z[0],
            -np.exp(2*q.Lambda)*x*x*v["H0"],-x**4*z[1]])
        fluid=np.array([x*np.exp(-q.Lambda)*z[2],-v["V"]])
        return vals,fluid,v["DeltaP"]*R**2
    return w,fields,x1,surface,float(s[-1]/s[0])


def vacuum_coefficients(x,C,w):
    u=C/x
    up=-u/x
    F=1-2*u
    Fp=2*u/x
    Q=2+3*u
    Qp=3*up
    a=(-3*u+w*w*x*x)/Q
    b=(2-w*w*x*x/F-u*(3*u-1)/F)/Q
    ap=(-3*up+2*w*w*x-a*Qp)/Q
    bp=(-w*w*(2*x/F-x*x*Fp/F**2)-(6*u-1)*up/F+u*(3*u-1)*Fp/F**2-b*Qp)/Q
    V=np.array([[-(3+2*u/F)+a/F,(b+1)/F],
        [a+3,b-(3-u/F)]],complex)/x
    return F,Fp,a,b,ap,bp,V


def metric_amplitude(x,C,w,z):
    F,Fp,a,b,ap,bp,V=vacuum_coefficients(x,C,w)
    z1=V@z
    H=a*z[0]+b*z[1]
    Hp=ap*z[0]+bp*z[1]+np.array([a,b])@z1
    vals=np.array([-F*x*x*H,1j*w*x**3*z[0],-x*x*H/F,-x**4*z[1]])
    prime=np.array([-(Fp*x*x+2*F*x)*H-F*x*x*Hp,
        1j*w*(3*x*x*z[0]+x**3*z1[0]),
        -(2*x/F-x*x*Fp/F**2)*H-x*x*Hp/F,
        -4*x**3*z[1]-x**4*z1[1]])
    return vals,prime


def master_map(x,C,w):
    F,Fp,a,b,ap,bp,V=vacuum_coefficients(x,C,w)
    s=x**3/(2+3*C/x)
    sp=s*(3/x+3*C/x**2/(2+3*C/x))
    z=s*np.array([F,-1])
    zp=sp*np.array([F,-1])+s*(np.array([Fp,0])+np.array([F,-1])@V)
    return np.array([z,F*zp])


def vacuum_metric(x,C,theta):
    F=1-2*C/x;Fp=2*C/x**2;Fpp=-4*C/x**3
    sn,cs=np.sin(theta),np.cos(theta)
    g=np.diag([-F,1/F,x*x,x*x*sn*sn])
    dg=np.zeros((4,4,4),dtype=g.dtype)
    dd=np.zeros((4,4,4,4),dtype=g.dtype)
    dg[1]=np.diag([-Fp,-Fp/F**2,2*x,2*x*sn*sn])
    dg[2,3,3]=2*x*x*sn*cs
    dd[1,1]=np.diag([-Fpp,2*Fp*Fp/F**3-Fpp/F**2,2,2*sn*sn])
    dd[1,2,3,3]=dd[2,1,3,3]=4*x*sn*cs
    dd[2,2,3,3]=2*x*x*(cs*cs-sn*sn)
    return Jet(g,dg,dd)


def outgoing_rw(C,w,z_surface,start,length,angle,order=20):
    """ECS outgoing Zerilli solution, phase-stripped during inward integration."""
    d=np.exp(1j*angle)
    outer=start+d*length
    init,tail=series_state(w,outer,ELL,"polar",order,mu=C)
    def rhs(x,y):
        F=1-2*C/x
        return np.array([y[1],potential(x,ELL,"polar",mu=C)*y[0]-2j*w*y[1]])/F
    ray=solve_ivp(lambda t,y:d*rhs(start+d*t,y),(length,0),init,
        method="DOP853",rtol=4e-12,atol=1e-14,dense_output=True,max_step=.25)
    real=solve_ivp(rhs,(start,1.),ray.y[:,-1],method="DOP853",rtol=4e-12,
        atol=1e-14,dense_output=True,max_step=.025)
    if not ray.success or not real.success:
        raise RuntimeError("Zerilli inward integration failed")
    a,b=real.y[:,-1]
    surface=np.array([a,1j*w*a+b])
    wanted=master_map(1.,C,w)@z_surface
    amp=wanted[0]/surface[0]
    error=np.linalg.norm(amp*surface-wanted)/np.linalg.norm(wanted)
    def tort(x):
        return x+2*C*np.log(x/(2*C)-1)
    def rw(x,along_ray=False):
        a,b=ray.sol(((x-start)/d).real) if along_ray else real.sol(float(np.real(x)))
        phase=amp*np.exp(1j*w*(tort(x)-tort(1.)))
        m=phase*np.array([a,1j*w*a+b])
        z=np.linalg.solve(master_map(x,C,w),m)
        return metric_amplitude(x,C,w,z)
    return rw,float(error),tail


def phys_rv(x,y,yp,ypp,theta,w):
    """Gauge amplitudes y=(v^t,v^r,r v^angular) in a spherical frame."""
    v=y.copy();vp=yp.copy();vpp=ypp.copy()
    v[2]=y[2]/x
    vp[2]=yp[2]/x-y[2]/x**2
    vpp[2]=ypp[2]/x-2*yp[2]/x**2+2*y[2]/x**3
    return rv(v,vp,vpp,theta,w)


def gauge_coefficients(x,w,met,vals,prime):
    cols=[]
    for j in range(9):
        z=np.zeros(9,complex);z[j]=1
        dh,ddh=lie(met,*phys_rv(x,*z.reshape(3,3),THETA,w))
        cols.append(lorenz(met,dh,ddh)[:3])
    mat=np.array(cols).T
    h,dh=rw_first(vals,prime,THETA,w)
    force=lorenz(met,h,dh)[:3]
    return np.linalg.solve(mat[:,6:],np.column_stack((-mat[:,:6],force)))


def fine_interior(star,w,fields,x1,surface,n):
    C=star.compactness
    vals,prime=metric_amplitude(1.,C,w,surface[:2])
    grid=np.unique(np.r_[np.geomspace(.001,x1,2*n),np.linspace(.001,x1,2*n),
        1.-np.geomspace(1.-x1,.2,n),1.])
    grid=np.clip(grid,.001,1.)
    power=np.array([2.,3.,2.,4.])
    samples=np.array([fields(x)[0]/x**power if x<=x1 else vals for x in grid])
    end=prime-power*vals
    S=CubicSpline(grid,samples,axis=0,bc_type=("not-a-knot",(1,end)))
    def result(x):
        return S(x)*x**power,S(x,1)*x**power+power*S(x)*x**(power-1)
    return result


def center_bc(y,x):
    # Regular flat-space vector harmonic indicial basis at smooth center:
    # time ~ x^2, (v^r,r v^angular) ~ x^1 (2,1), x^3 (-3,1).
    V=np.array([[2.,-3.],[1.,1.]])
    val=np.linalg.solve(V,y[1:3]);prime=np.linalg.solve(V,y[4:6])
    return np.r_[x*y[3]-2*y[0],x*prime-np.array([1.,3.])*val]


def solve_gauge(star,w,fields,x1,surface,cut,start,length,angle,n):
    C=star.compactness
    d=np.exp(1j*angle)
    rw,mastererr,tail=outgoing_rw(C,w,surface[:2],start,length,angle)
    inner=fine_interior(star,w,fields,x1,surface,n)
    def met_in(x,theta):
        if x==1.:
            q=star.state_at_radius(star.radius_km,side="interior")
            # Interior mass derivative at the surface is zero, but m'' needn't be.
            from compose_modes.operators import spherical_metric_jet
            met=spherical_metric_jet(q,theta);R=star.radius_km
            D=np.array([R,R,1.,1.]);s=np.outer(D,D)/R**2
            return Jet(met.value*s,met.first*s*D[:,None,None],
                  met.second*s*D[:,None,None,None]*D[None,:,None,None])
        return scaled_metric(star,float(x),theta)[1]
    def exact(x,domain):
        met=met_in(x,THETA) if domain==0 else vacuum_metric(x,C,THETA)
        vals,prime=inner(x) if domain==0 else rw(x,domain==2)
        return gauge_coefficients(x,w,met,vals,prime)
    slopes=[1-cut,start-1,d*length]
    offsets=[cut,1.,start]
    matrices=[]
    for domain,(slope,offset) in enumerate(zip(slopes,offsets)):
        t=np.linspace(0,1,n)
        if domain==0:
            t=np.unique(np.r_[t,(np.geomspace(cut,1.,n)-cut)/slope,
                                 (1.-np.geomspace(2e-6,.2,n)-cut)/slope])
        if domain==2:
            t=np.unique(np.r_[t,(np.geomspace(1,length+1,n)-1)/length])
        values=[]
        for t0 in t:
            x=offset+slope*t0
            if domain==0 and t0==1.:
                x=1.
            mat=exact(x,domain)
            # The indicial 1/x^2 and 1/x singularities are removed before interpolation.
            mat[:,:3]*=x*x;mat[:,3:6]*=x
            values.append(mat)
        matrices.append(CubicSpline(t,np.array(values),axis=0))
    def coefficient(t,k):
        x=offsets[k]+slopes[k]*t
        mat=matrices[k](t).copy()
        mat[...,:3]/=x[...,None,None]**2;mat[...,3:6]/=x[...,None,None]
        return mat
    def fun(t,y):
        out=np.zeros_like(y)
        for k in range(3):
            block=y[6*k:6*k+6]
            mat=coefficient(t,k)
            out[6*k:6*k+3]=slopes[k]*block[3:]
            out[6*k+3:6*k+6]=slopes[k]*(np.einsum("xij,jx->ix",mat[:,:,:6],block)+mat[:,:,6].T)
        return out
    def jac(t,y):
        A=np.zeros((18,18,len(t)),complex)
        for k in range(3):
            A[k*6:k*6+3,k*6+3:k*6+6]=np.eye(3)[:,:,None]*slopes[k]
            A[k*6+3:k*6+6,k*6:k*6+6]=coefficient(t,k)[:,:,:6].transpose(1,2,0)*slopes[k]
        return A
    def bc(a,b):
        return np.r_[center_bc(a[:6],cut),b[:6]-a[6:12],b[6:12]-a[12:],b[12:15]]
    t=np.unique(np.r_[np.linspace(0,1,121),np.geomspace(2e-5,1,81)])
    def split(y):
        return np.r_[y.real,y.imag]
    def merge(y):
        return y[:18]+1j*y[18:]
    def f_real(t,y):
        return split(fun(t,merge(y)))
    def bc_real(a,b):
        return split(bc(merge(a),merge(b)))
    def jac_real(t,y):
        z=jac(t,merge(y))
        return np.concatenate((np.concatenate((z.real,-z.imag),axis=1),
                               np.concatenate((z.imag,z.real),axis=1)),axis=0)
    sol=solve_bvp(f_real,bc_real,t,np.zeros((36,len(t))),tol=4e-8,max_nodes=10000,fun_jac=jac_real,verbose=1)
    if not sol.success:
        print("BVP failed",sol.message,max(sol.rms_residuals),len(sol.x),np.max(np.abs(bc_real(sol.y[:,0],sol.y[:,-1]))),flush=True)
        raise RuntimeError(sol.message)
    def amplitudes(x,domain):
        t=float(np.real((x-offsets[domain])/slopes[domain]))
        return merge(sol.sol(t))[domain*6:domain*6+6]
    def evaluate(x,theta,domain):
        y=amplitudes(x,domain)
        mat=exact(x,domain)
        return phys_rv(x,y[:3],y[3:],mat[:,:6]@y+mat[:,6],theta,w)
    def gauge(x,theta):
        return evaluate(x,theta,0)
    def local_domain(center,step,domain):
        y=amplitudes(center,domain)
        def ode(x,z):
            t=np.array([(x-offsets[domain])/slopes[domain]])
            mat=coefficient(t,domain)[0]
            return np.r_[z[3:],mat[:,:6]@z+mat[:,6]]
        branches=[]
        for end in (center-2.1*step,center+2.1*step):
            br=solve_ivp(ode,(center,end),y,rtol=3e-13,atol=3e-15,
                         method="DOP853",dense_output=True)
            branches.append(br.sol)
        def run(x,theta):
            z=branches[int(x>=center)](x)
            dd=ode(x,z)[3:]
            return phys_rv(x,z[:3],z[3:],dd,theta,w)
        return run
    gauge.local=lambda center,step:local_domain(center,step,0)
    return gauge,evaluate,amplitudes,rw,inner,met_in,local_domain,dict(
        center_cut=cut,ecs_start=start,ray_length=length,ray_angle=angle,knots=n,
        bvp_nodes=len(sol.x),bvp_rms=float(max(sol.rms_residuals)),
        boundary_abs=float(max(np.abs(bc_real(sol.y[:,0],sol.y[:,-1])))),
        outgoing_master_surface_relative=mastererr,last_master_series_term=float(tail),
        outgoing_decay_exponent=float(np.imag(w*d)*length),
        terminal_derivative_norm=float(np.linalg.norm(amplitudes(start+d*length,2)[3:])),
        preterminal_gauge_norm=float(np.linalg.norm(amplitudes(start+d*(length-3),2)[:3])))


def vacuum_check(star,w,rw,local_domain,x,theta,step):
    """Independent coordinate stencil of vacuum field in physical real exterior."""
    def fake_fields(x):
        return rw(x)[0],None,None
    gage=local_domain(x,step,1)
    jet=tensor_jet(star,w,fake_fields,x,theta,gage,step)
    met=vacuum_metric(x,star.compactness,theta)
    g=met.value
    norm=np.linalg.norm(orthonormal(jet.value,g))
    Ein=linearize(met,jet)["delta_G"]
    C=lorenz(met,jet.value,jet.first)
    return dict(x=x,theta=theta,step=step,
        vacuum_einstein_over_field=float(np.linalg.norm(orthonormal(Ein,g))/norm),
        lorenz_relative=float(np.linalg.norm(C/np.sqrt(abs(np.diag(g))))/norm))


def surface_check(star,w,surface,evaluate,rw,inner,metin,theta):
    """Linear first/second fundamental forms at actual displaced material surface."""
    C=star.compactness
    xi=rv(np.array([0,np.sqrt(1-2*C)*surface[2],0]),np.zeros(3),np.zeros(3),theta,w)
    tangents=np.array([0,2,3])
    forms={}
    for side in (0,1):
        met=metin(1.,theta) if side==0 else vacuum_metric(1.,C,theta)
        g,dg,ddg=met.value,met.first,met.second
        vals,prime=inner(1.) if side==0 else rw(1.)
        h,dh=rw_first(vals,prime,theta,w)
        v=evaluate(1.,theta,side)
        G,_,C0,_,_=_connection(dg,ddg,np.linalg.inv(g))
        for change in (False,True):
            if change:
                L,dL=lie(met,*v)
                h0=h-L;dh0=dh-dL
                z=tuple(a+b for a,b in zip(xi,v))
            else:
                h0=h;dh0=dh;z=xi
            Lz,dLz=lie(met,*z)
            H=h0+Lz;dH=dh0+dLz
            dc=dH.transpose(1,0,2)+dH.transpose(1,2,0)-dH
            inv=np.linalg.inv(g)
            di=-inv@H@inv
            dgam=.5*(np.einsum("ad,dbc->abc",di,C0)+np.einsum("ad,dbc->abc",inv,dc))
            nr=np.sqrt(g[1,1])
            DK=-nr*(dgam[1]+.5*H[1,1]*inv[1,1]*G[1])
            forms[(side,change)]=(H[np.ix_(tangents,tangents)],DK[np.ix_(tangents,tangents)])
    def relative(a,b):
        return float(np.linalg.norm(a-b)/max(np.linalg.norm(a),np.linalg.norm(b),1e-30))
    unaltered=[relative(a,b) for a,b in zip(forms[0,False],forms[1,False])]
    transformed=[relative(a,b) for a,b in zip(forms[0,True],forms[1,True])]
    invariant=max(relative(a,b) for i in (0,1) for a,b in zip(forms[i,False],forms[i,True]))
    return dict(theta=theta,raw_induced_metric_jump=unaltered[0],raw_extrinsic_jump=unaltered[1],
        gauge_induced_metric_jump=transformed[0],gauge_extrinsic_jump=transformed[1],
        gauge_invariance_relative=invariant)


def surface_limit(star,w,fields,surface):
    """Approach the interface from actual fluid integration, no endpoint spline."""
    C=star.compactness
    vac=solve_ivp(lambda x,z:vacuum_coefficients(x,C,w)[-1]@z,(1.,.98),
        surface[:2],method="DOP853",rtol=3e-13,atol=1e-14,dense_output=True)
    rows=[]
    for gap in (.01,.005,.002,.001,.0005,.0002,.0001):
        x=1-gap
        step=gap/10
        v=fields(x)[0]
        vp=(fields(x-2*step)[0]-8*fields(x-step)[0]+
            8*fields(x+step)[0]-fields(x+2*step)[0])/(12*step)
        u,up=metric_amplitude(x,C,w,vac.sol(x))
        rows.append(dict(gap=gap,metric_relative=float(np.linalg.norm(v-u)/np.linalg.norm(u)),
          first_derivative_relative=float(np.linalg.norm(vp-up)/np.linalg.norm(up)),
          lagrangian_pressure_over_gap2=float(abs(fields(x)[2])/gap**2)))
    return rows


def verify(result):
    assert [m["mode"] for m in result["modes"]]==["f","p1"]
    for mode in result["modes"]:
        assert mode["physical_determinant_singular_ratio"] < 1e-10
        assert mode["physical_surface_X_abs"]==0
        lim=mode["surface_limit"]
        assert lim[-1]["metric_relative"] < 2e-5
        # Finite-gap derivative ratios are mode-normalization sensitive; test the
    # predicted one-sided order rather than an arbitrary finite-gap threshold.
        ratios=[np.log(lim[-1][q]/lim[0][q])/np.log(lim[-1]["gap"]/lim[0]["gap"])
                for q in ("metric_relative","first_derivative_relative")]
        assert 1.8<ratios[0]<2.2 and .8<ratios[1]<1.2
        for r in mode["runs"]:
            assert r["boundary_abs"] < 1e-10
            assert r["bvp_rms"] < 5e-8
            assert r["outgoing_master_surface_relative"] < 1e-9
            assert max(a["lorenz_relative"] for a in r["exterior_samples"]) < 1e-6
            assert max(a["vacuum_einstein_over_field"] for a in r["exterior_samples"]) < 1e-6
            assert max(a["lagrangian_p_relative"] for a in r["interior_samples"]) < 1e-6
            assert max(a["lorenz_relative"] for a in r["interior_samples"]) < 1e-6
            assert max(a["gauge_extrinsic_jump"] for a in r["surface_samples"]) < 1e-9
            assert max(a["gauge_induced_metric_jump"] for a in r["surface_samples"]) < 1e-9
        if len(mode["runs"])>1:
            assert mode["runs"][1]["profile_change_from_previous_relative"] < 1e-5
            assert mode["runs"][-1]["profile_change_from_previous_relative"] < 1e-7


def main(output, quick=False):
    config=json.loads((ROOT/"specs/full_gr/axisymmetric_equilibrium_matrix.json").read_text())["model"]
    eos=RestMassPolytrope(config["K_mass_units"]*config["length_unit_km"]**2)
    star=solve_background(eos,central_h=config["h_c"],max_step_h=.002)
    star.state_at_radius=lru_cache(maxsize=60000)(star.state_at_radius)
    previous=json.loads((ROOT/"artifacts/full_gr/G23_next/polar/results.json").read_text())
    result=dict(scope="BU0 m=2 spherical polar regular-cut interior to real exterior and finite ECS ray; no rotating coupled spectrum",
        compactness=star.compactness,radius_km=star.radius_km,mass_geom_km=star.mass_geom_km,
        center_boundary="leading vector-harmonic Frobenius Robin at finite cut",
        far_boundary="three gauge amplitudes vanish at finite outgoing-decaying complex ray endpoint",
        modes=[])
    configs=[(.004,2.5,45.,1.1,201),(.002,2.5,65.,1.1,401),(.002,2.,65.,1.3,401)]
    if quick:configs=configs[:1]
    for item in previous["modes"]:
        freq=complex(*item["frequency_Hz"])
        w,fields,x1,surface,smin=physical_fields(star,freq)
        print("mode",item["mode"],freq,"match",smin,flush=True)
        mode=dict(mode=item["mode"],frequency_Hz=item["frequency_Hz"],
                  physical_determinant_singular_ratio=smin,
                  physical_surface_density=float(star.state_at_radius(star.radius_km,side="interior").epsilon),
                  physical_surface_X_abs=abs(surface[3]),surface_limit=surface_limit(star,w,fields,surface),runs=[])
        profiles=[]
        for cut,start,L,angle,n in configs:
            gage,evaluate,amp,rw,inner,metin,local,meta=solve_gauge(
                star,w,fields,x1,surface,cut,start,L,angle,n)
            print("gauge",item["mode"],meta,flush=True)
            meta["interior_samples"]=[]
            meta["exterior_samples"]=[]
            for x,steplist in ((.02,(.0008,.0004,.0002,.0001)),(.173,(.0004,.0002)),
                                (.638,(.0004,.0002)),(.99,(.0002,.0001)),(.999,(.00008,.00004))):
                for theta in (.77,1.23):
                    for step in steplist:
                        meta["interior_samples"].append(check(star,w,fields,gage,x,theta,step))
            for x in (1.001,1.03,1.37,1.81):
                for theta in (.77,1.23):
                    for step in (.0004,.0002):
                        meta["exterior_samples"].append(vacuum_check(star,w,rw,local,x,theta,step))
            meta["surface_samples"]=[surface_check(star,w,surface,evaluate,rw,inner,metin,theta)
                                     for theta in (.77,1.23)]
            samples=np.array([amp(x,0) for x in (.01,.02,.1,.173,.638,.99,1.)]+
                             [amp(x,1) for x in (1.03,1.37,1.81)])
            meta["gauge_profile_values"]={"r_over_R":[.01,.02,.1,.173,.638,.99,1.,1.03,1.37,1.81],
                "amplitudes_and_radial_derivatives_real":samples.real.tolist(),
                "amplitudes_and_radial_derivatives_imag":samples.imag.tolist()}
            profiles.append(samples)
            if len(profiles)>1:
                meta["profile_change_from_previous_relative"]=float(np.linalg.norm(samples-profiles[-2])/
                    np.linalg.norm(samples))
                meta["max_pointwise_profile_change_relative"]=float(max(
                    np.linalg.norm(a-b)/max(np.linalg.norm(a),1e-30)
                    for a,b in zip(samples,profiles[-2])))
            print("interior maxima",max(r["lorenz_relative"] for r in meta["interior_samples"]),
                  max(r["tensor_relative"] for r in meta["interior_samples"]),
                  "vacuum",max(r["lorenz_relative"] for r in meta["exterior_samples"]),
                  max(r["vacuum_einstein_over_field"] for r in meta["exterior_samples"]),
                  "surface",meta["surface_samples"],flush=True)
            print("profile changes",meta.get("profile_change_from_previous_relative"),
                  meta.get("max_pointwise_profile_change_relative"),flush=True)
            mode["runs"].append(meta)
        result["modes"].append(mode)
        output.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path);p.add_argument("--quick",action="store_true")
    p.add_argument("--verify",action="store_true")
    a=p.parse_args()
    if not a.verify:
        main(a.output,a.quick)
    verify(json.loads(a.output.read_text()))
