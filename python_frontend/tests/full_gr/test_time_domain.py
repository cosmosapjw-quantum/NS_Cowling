import numpy as np
import pytest
from compose_modes.response import InitialData, WaveProblem, evolve_linear, fit_modes_and_tail, causal_limit, ResponseError, bump

def test_compact_flat_causality():
    x=np.linspace(0.,40.,401); h=x[1]-x[0]
    y,dy,_=bump(x,8.,2.)
    p=WaveProblem(x,np.zeros_like(x),kind="flat")
    a=InitialData(y,-dy,{"kind":"analytic_rightgoing"},None)
    z=evolve_linear(p,a,10.,courant=.4,radii=(18.,25.),sample_stride=1)
    assert np.max(abs(z["waveform"][:,1]))<1e-10
    assert abs(z["waveform"][-1,0]-1)<.004
    assert z["causal_limit"][0]==52.

def test_invalid_data_cfl_and_boundary():
    x=np.linspace(0.,10.,101)
    p=WaveProblem(x,np.zeros_like(x),kind="flat")
    with pytest.raises(ResponseError,match="constraint"):
        evolve_linear(p,InitialData(np.ones_like(x),np.zeros_like(x),{},None),1.,radii=(5.,))
    with pytest.raises(ResponseError,match="CFL"):
        evolve_linear(p,InitialData(np.zeros_like(x),np.zeros_like(x),{},None),1.,courant=1.2,radii=(5.,))

def test_causal_fit_and_alias():
    t=np.linspace(0,50,501); y=np.exp(-.1*t)*np.cos(.7*t)
    f=fit_modes_and_tail(t,y,[(5,20)],causal_end=15.)
    assert f[0]["status"]=="RESPONSE_UNRESOLVED"
    f=fit_modes_and_tail(t,y,[(5,20)],causal_end=50.,max_omega=50.)
    assert f[0]["status"]=="RESPONSE_UNRESOLVED"
    f=fit_modes_and_tail(t,y,[(5,20)],causal_end=50.,max_omega=2.)
    assert f[0]["status"]=="RESOLVED_RINGDOWN_CANDIDATE"
    assert f[0]["k"]==pytest.approx(.7-.1j,rel=1e-5)

def test_polar_constraint_rejects_wrong_fluid():
    from reference.fullgr.time_domain.stellar import grid,ConstrainedPolarAAKS
    from compose_modes.radial import KRPolytrope
    from compose_modes.background import solve_background
    eos=KRPolytrope(100.,1.)
    g=grid(solve_background(eos,central_h=eos.central_h_from_density(3.)),48,40.)
    p=ConstrainedPolarAAKS(g);a=p.initial("fluid")
    from dataclasses import replace
    wrong=replace(a,fluid=np.zeros_like(a.fluid))
    with pytest.raises(ResponseError,match="constraint"):
        p.evolve(wrong,2.,radii=(20.,))
    # Constraint-compatible fluid data must have nonzero H and metric.
    assert np.linalg.norm(a.fluid)>0 and np.linalg.norm(a.metric)>0

def test_polar_bad_boundary_even_if_constraint_interior_small():
    from reference.fullgr.time_domain.stellar import grid,ConstrainedPolarAAKS
    from compose_modes.radial import KRPolytrope
    from compose_modes.background import solve_background
    from dataclasses import replace
    eos=KRPolytrope(100.,1.);g=grid(solve_background(eos,central_h=eos.central_h_from_density(3.)),48,40.)
    p=ConstrainedPolarAAKS(g);a=p.initial("fluid")
    metric=a.metric.copy();metric[0,0]=1e-4
    with pytest.raises(ResponseError,match="boundary"):
        p.evolve(replace(a,metric=metric),2.,radii=(20.,))

def test_power_tail_not_discrete_and_noise_floor():
    from compose_modes.response import tail_fit
    t=np.linspace(100,200,1001);y=t**-7
    z=tail_fit(t,y,(110,190),causal_end=210.)
    assert z["exponent"]==pytest.approx(7.,rel=1e-12)
    z=fit_modes_and_tail(t,y,[(110,190)],causal_end=210.,max_omega=1.)
    assert z[0]["status"]=="RESPONSE_UNRESOLVED"
    assert tail_fit(t,y,(110,190),causal_end=210.,noise_floor=1e-12)["status"]=="RESPONSE_UNRESOLVED"
    assert fit_modes_and_tail(t,y,[(110,190)],causal_end=210.,noise_floor=1e-12,max_omega=1.)[0]["status"]=="RESPONSE_UNRESOLVED"

def test_scalar_energy_and_compact_reflection():
    x=np.linspace(0,50,501);y,dy,_=bump(x,10,2)
    p=WaveProblem(x,np.zeros_like(x),kind="flat")
    r=evolve_linear(p,InitialData(y,-dy,{"support_right":12.}),70.,radii=(20.,),courant=.4,sample_stride=2)
    assert r["energy_relative_drift"]<1e-11
    assert r["causal_limit"]==[68.]
    assert fit_modes_and_tail(r["t"],r["waveform"][:,0],[(65.,69.)],causal_end=68.,max_omega=2.)[0]["status"]=="RESPONSE_UNRESOLVED"
