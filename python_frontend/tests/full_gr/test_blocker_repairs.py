"""G19 concrete endpoint regression (same historical CSS controls)."""
import os
import numpy as np
import pytest
from compose_modes.background import BackgroundEOS,solve_background,NativeKernel

@pytest.mark.parametrize("backend",["python","native"])
def test_css_subulp_terminal_step(backend):
    n=NativeKernel(os.environ["G03_NATIVE_KERNEL"]) if backend=="native" else None
    b=solve_background(BackgroundEOS.piecewise_css(),central_h=.35,max_step_h=.01,native_kernel=n)
    ref=solve_background(BackgroundEOS.piecewise_css(),central_h=.35,max_step_h=.003,native_kernel=n)
    assert b.vacuum_matched and len(b.crossings)==2
    assert abs(b.radius_km/ref.radius_km-1)<1e-8
    assert abs(b.mass_geom_km/ref.mass_geom_km-1)<1e-8
    assert b.surface_map()["interior"]["pressure"]==0
    assert all(np.all(np.diff(seg[2].t)<0) for seg in b.segments)
    for z in (.5,.9,.99,.999999):
        q=b.state_at_radius(z*b.radius_km)
        assert abs(q.r_km/(z*b.radius_km)-1)<1e-10

def test_high_radial_p2():
    from compose_modes.radial import KRPolytrope,RadialProblem,C_KM
    from compose_modes.radial_hp import p2_spectrum
    eos=KRPolytrope(100.,1.)
    b=solve_background(eos,central_h=eos.central_h_from_density(3.))
    z=p2_spectrum(RadialProblem(b,"equilibrated"),128,8)
    assert z["nodes"]==list(range(9))
    f=np.sqrt(z["lambda_values"][8])*C_KM/(2*np.pi*b.radius_km)
    assert abs(f-29055.25186093047)<2.9071702243371753
    assert max(z["residuals"])<1e-7

def test_polar_elastic_fluid_limit():
    from compose_modes.material import MaterialModel
    from compose_modes.lowfreq import LowFrequencyPolar
    from compose_modes.elastic_polar import polar_solid_block
    b=solve_background(BackgroundEOS.from_material(MaterialModel.analytic(quartic_mev=0.),completion="declared_analytic_to_zero"),central_h=.15,max_step_h=.01)
    p=LowFrequencyPolar(b,"equilibrated",2)
    q=b.state_at_radius(.9*b.radius_km);qq=p.q(q);H=qq[2]+qq[3];w=.2-.001j
    y=np.array([.1+.2j,.3-.1j,.05,-.07+.02j])
    f,h0,X=p.low_scaled(q,w,y,use_native=False)
    t=H*(f[3]-np.exp(q.Lambda)*y[2])
    a=np.array([y[0],y[1],h0,y[2],y[3],t])
    vals=[]
    for s in (1e-4,1e-6,1e-8):
        z,xx,T1,H2=polar_solid_block(2,w,qq,s,a)
        vals.append(abs(xx-p.Hc*X))
        assert abs(z[4]-f[3])<1e-12
        assert np.isfinite(z).all()
    assert vals[2]<vals[1]/50<vals[0]/2000
    with pytest.raises(ValueError):polar_solid_block(2,w,qq,0.,a)
