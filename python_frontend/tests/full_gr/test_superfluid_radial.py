import numpy as np
import pytest
from scipy.optimize import brentq
from scipy.special import spherical_jn

from compose_modes.superfluid_radial import CounterflowProfile, counterflow_fem, shoot_counterflow


def test_regular_sphere_neumann_and_source_units():
    x=np.linspace(0,.8,129)
    p=CounterflowProfile(x,np.ones_like(x),-.16*np.ones_like(x),0*x,0*x)
    roots=[brentq(lambda z:spherical_jn(2,z,derivative=True),a,b)
           for a,b in [(3.,4.),(7.,8.),(10.,11.)]]
    exact=.4*np.array(roots)/.8
    coarse=counterflow_fem(p,2,cells=40)["k"]
    fine=counterflow_fem(p,2,cells=120)["k"]
    assert np.all(abs(fine-exact)<.15*abs(coarse-exact))
    assert np.max(abs(fine/exact-1))<4e-4
    for k in exact:
        result=shoot_counterflow(p,2,[.99*k,1.01*k])
        assert result["k"]==pytest.approx(k,rel=2e-8)
    assert counterflow_fem(p,0,modes=1)["k"][0]==0.


def test_thermal_endpoint_finite_energy_and_flux():
    # h=1−x² and U=x^ell are an exact regular thermal endpoint
    # solution with k²=2 ell*(-B). Higher polynomial modes follow from
    # the highest surviving coefficient for U=x^(ell+2j)+lower.
    x=np.linspace(0,1,257)
    p=CounterflowProfile(x,1-x*x,-.09*np.ones_like(x),0*x,0*x,outer="thermal")
    ell=2
    t=ell+2*np.arange(3)
    exact=.3*np.sqrt(t*(t+3)-ell*(ell+1))
    k=counterflow_fem(p,ell,cells=120)["k"]
    assert np.max(abs(k/exact-1))<9e-4
    assert shoot_counterflow(p,ell,(.99*exact[0],1.01*exact[0]))["k"]==pytest.approx(exact[0],rel=1e-6)


def test_thermal_shell_and_admissibility():
    x=np.linspace(.4,.8,129)
    h=(x-.4)*(.8-x)
    p=CounterflowProfile(x,h,-np.ones_like(x),0*x,0*x,inner="thermal",outer="thermal")
    k=counterflow_fem(p,2,cells=100)["k"][0]
    assert abs(shoot_counterflow(p,2,(.99*k,1.01*k))["k"]/k-1)<2e-4
    with pytest.raises(ValueError,match="acausal"):
        CounterflowProfile(x,h,-100*np.ones_like(x),0*x,0*x,inner="thermal",outer="thermal")
    with pytest.raises(ValueError,match="crust requires"):
        CounterflowProfile(x,h,-np.ones_like(x),0*x,0*x,inner="thermal")
