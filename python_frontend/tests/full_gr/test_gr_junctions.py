import math, os
import numpy as np
import pytest
from compose_modes.background import BackgroundEOS,solve_background

@pytest.fixture(scope="module")
def star():
    return solve_background(BackgroundEOS.piecewise_css(),central_h=.35)

def test_ideal_laws_and_metric(star):
    from compose_modes.interfaces import InterfaceLaw,LayeredPolar, junction_matrix, junction_residual
    op=LayeredPolar(star,"equilibrated",2)
    om=2*math.pi*(2100-11j);y=np.array([.02+.003j,.03,.014,.04j])
    slow=InterfaceLaw.from_background(star,0,"slow")
    rapid=InterfaceLaw.from_background(star,0,"rapid")
    np.testing.assert_allclose(junction_matrix(om,op,slow),np.eye(4))
    T=junction_matrix(om,op,rapid);right=T@y
    assert abs(right[2]-y[2])>1e-6
    z=junction_residual(op,om,rapid,y,right)
    assert max(z["fluid_relative"],z["geometry_relative"],z["flux_relative"])<1e-9
    assert junction_residual(op,om,rapid,y,y)["fluid_relative"]>1e-5

def test_layered_response(star):
    from compose_modes.interfaces import InterfaceLaw,LayeredPolar
    laws=[InterfaceLaw.from_background(star,i,k) for i,k in enumerate(["slow","rapid"])]
    o=LayeredPolar(star,"equilibrated",2)
    a=o.solve_layered(2*math.pi*(2400-12j),laws)
    assert len(a["interfaces"])==2 and a["surface_state"][3]==0
    assert a["status"]=="LAYERED_INTERIOR_NOT_QNM"
    assert a["match_relative"]<1e-9
    assert max(v["geometry_relative"] for v in a["interfaces"])<1e-8

def test_unsupported_inputs(star):
    from compose_modes.interfaces import InterfaceLaw,JunctionError,LayeredPolar
    with pytest.raises(JunctionError,match="BLOCKED_INPUT"):
        InterfaceLaw.from_background(star,0,"finite_rate")
    with pytest.raises(JunctionError,match="BLOCKED_INPUT"):
        InterfaceLaw.from_background(star,0,"slow",parameters={"surface_stress":1.})
    a=InterfaceLaw.from_background(star,0,"slow")
    with pytest.raises(JunctionError,match="ordering"):
        LayeredPolar(star,"equilibrated",2).solve_layered(1000.,[a,a])

def test_radial_block_and_native(star):
    from compose_modes.interfaces import InterfaceLaw,LayeredRadial,LayeredPolar,NativeJunctionKernel,junction_matrix
    k=NativeJunctionKernel(os.environ["G09_NATIVE_KERNEL"])
    laws=[InterfaceLaw.from_background(star,i,"rapid") for i in range(2)]
    p=LayeredPolar(star,"equilibrated",2,junction_native=k)
    q=LayeredPolar(star,"equilibrated",2)
    om=2*math.pi*2500
    for law in laws:
        np.testing.assert_allclose(junction_matrix(om,p,law),junction_matrix(om,q,law),rtol=1e-13,atol=1e-13)
    r=LayeredRadial(star,"equilibrated",laws,native_junction=k)
    a=r.block(.3)
    b=r.transfer(.3)
    assert np.isfinite(a["determinant"]) and np.isfinite(b["determinant"])
    assert a["shape"]==(6,6)
    assert a["signed_lambda"]==.3

def test_signed_root_and_geometry(star):
    from compose_modes.interfaces import InterfaceLaw,LayeredRadial
    r=LayeredRadial(star,"equilibrated",[InterfaceLaw.from_background(star,i,"rapid") for i in range(2)])
    z=r.solve((.25,.5),rtol=1e-7,step=.05)
    assert z["signed_lambda"]==pytest.approx(.3822889962,rel=1e-6)
    assert z["transfer_residual"]<1e-7
    assert max(v["moving_mass_relative"] for v in z["interfaces"])<1e-8
    assert max(v["moving_pressure_relative"] for v in z["interfaces"])<1e-8

def test_wrong_trace_and_cutoff(star):
    from dataclasses import replace
    from compose_modes.interfaces import InterfaceLaw,LayeredPolar,JunctionError
    law=InterfaceLaw.from_background(star,0,"rapid")
    with pytest.raises(JunctionError,match="one-sided"):
        replace(law,outer=replace(law.outer,dP_dr=law.inner.dP_dr)).validate(star)
    with pytest.raises(JunctionError,match="one-sided"):
        replace(law,inner=law.outer,outer=law.inner).validate(star)
    with pytest.raises(JunctionError,match="one-sided"):
        replace(law,outer=replace(law.outer,pressure=law.outer.pressure*1.01)).validate(star)
    trunc=solve_background(BackgroundEOS.piecewise_css(),central_h=.15,surface_policy="truncated",surface_h=.01)
    with pytest.raises(JunctionError,match="BLOCKED_INPUT"):
        LayeredPolar(trunc,"equilibrated",2)

def test_selfbound_surface_and_close_interfaces():
    from compose_modes.interfaces import InterfaceLaw,LayeredPolar
    b=solve_background(BackgroundEOS.piecewise_css(transition_h=(.1,.1001)),central_h=.15)
    laws=[InterfaceLaw.from_background(b,i,"rapid") for i in range(2)]
    assert 0<laws[1].radius-laws[0].radius<.02
    z=LayeredPolar(b,"equilibrated",2).solve_layered(2*math.pi*(2400-12j),laws)
    assert z["surface"]["geometry_relative"]<1e-8
    assert z["surface_state"][3]==0
    assert max(a["geometry_relative"] for a in z["interfaces"])<1e-8
