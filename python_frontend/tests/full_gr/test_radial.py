"""G05 signed radial spectrum, independent matrix and source fixtures."""
import math
import pytest
from compose_modes.background import solve_background

def test_kr_stable_and_signed_solver():
    from compose_modes.radial import KRPolytrope, RadialProblem, solve_radial
    eos=KRPolytrope(100.,1.)
    bg=solve_background(eos,central_h=eos.central_h_from_density(3.0))
    p=RadialProblem(bg,"equilibrated")
    modes=solve_radial(p,(-20.*p.scale,100.*p.scale),2,mesh=96)
    assert [m.node_count for m in modes]==[0,1,2]
    assert all(m.stability=="STABLE" for m in modes)
    assert bg.radius_km==pytest.approx(8.862,abs=.02)
    assert bg.mass_msun==pytest.approx(1.266,abs=.005)
    assert [m.frequency_khz for m in modes]==pytest.approx([2.141,6.871,10.319],abs=.03)

def test_unstable_and_interface_guard():
    from compose_modes.radial import KRPolytrope, RadialProblem, solve_radial, RadialError
    from compose_modes.background import BackgroundEOS
    eos=KRPolytrope(100.,1.)
    b=solve_background(eos,central_h=eos.central_h_from_density(5.7))
    p=RadialProblem(b,"equilibrated")
    modes=solve_radial(p,(-20.*p.scale,100.*p.scale),0,mesh=96)
    assert modes[0].omega2<0 and modes[0].growth_rate>0
    assert modes[0].stability=="UNSTABLE"
    assert modes[0].frequency_khz is None
    assert 1000/modes[0].growth_rate==pytest.approx(.618,rel=.12)
    c=solve_background(BackgroundEOS.piecewise_css(),central_h=.15)
    with pytest.raises(RadialError,match="INTERFACE"):
        RadialProblem(c,"equilibrated")

def test_native_first_order_and_signed_interval():
    import os
    from compose_modes.radial import KRPolytrope, RadialProblem, solve_radial, RadialError, NativeRadialKernel
    kernel=NativeRadialKernel(os.environ["G05_NATIVE_KERNEL"])
    eos=KRPolytrope(100.,1.)
    b=solve_background(eos,central_h=eos.central_h_from_density(5.7))
    p=RadialProblem(b,"equilibrated",native_kernel=kernel)
    q=b.state_at_enthalpy(.45*b.central_h)
    y=(.27,-.11)
    assert p.displacement_rhs(q,-.01,y,backend="native")==pytest.approx(
        p.displacement_rhs(q,-.01,y,backend="python"),rel=2e-14)
    with pytest.raises(RadialError,match="ROOT_OUTSIDE_INTERVAL"):
        solve_radial(p,(0.,10.*p.scale),0,mesh=48)
    with pytest.raises(RadialError,match="chi_1"):
        RadialProblem(b,"frozen")
    m=solve_radial(p,(-.1*p.scale,.1*p.scale),0,mesh=64)[0]
    check=p.direct_shoot(m.residuals["lambda_dimensionless"])
    assert check["node_count"]==0 and check["match_relative"]<1e-6
    assert check["native_sha256"]==kernel.sha256
