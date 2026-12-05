"""G26 material derivatives, sound cones, locked and freely decoupled limits."""
from pathlib import Path
import subprocess
import numpy as np
import pytest

from compose_modes.multifluid import MultiFluidEOS, MultiFluidError, NativeMultiFluid


def eos(a=40., h=((600.,80.),(80.,400.))):
    return MultiFluidEOS((939.,938.),h,a,5e8)


@pytest.fixture(scope="module")
def kernel(tmp_path_factory):
    directory=tmp_path_factory.mktemp("multifluid")
    source=Path(__file__).resolve().parents[3]/"fortran_modes/src/matter/multifluid.f90"
    lib=directory/"kernel.so"
    subprocess.run(["gfortran","-shared","-fPIC","-O2","-o",str(lib),str(source)],cwd=directory,check=True)
    return NativeMultiFluid(lib)


def test_constitutive_derivatives_and_stress():
    model=eos()
    currents=np.array([[.16,.01,0.,0.],[.04,-.005,.002,0.]])
    stress=model.stress_energy(currents)
    for i in range(2):
        for j in range(4):
            step=np.zeros_like(currents)
            step[i,j]=1e-7
            numeric=(model.stress_energy(currents+step)["lambda"]-model.stress_energy(currents-step)["lambda"])/2e-7
            assert numeric==pytest.approx(stress["momenta_cov"][i,j],abs=3e-7)
    np.testing.assert_allclose(stress["tensor_contrav"],stress["tensor_contrav"].T,atol=1e-13)
    state=model.state((.16,.04))
    spec=model.stress_energy([[.16,0,0,0],[.04,0,0,0]])
    np.testing.assert_allclose(spec["tensor_contrav"],np.diag([state.energy_density]+[state.pressure]*3))


def test_locked_decoupled(kernel):
    model=eos(0.,((600.,0.),(0.,400.)))
    d=np.array([.16,.04])
    state=model.state(d)
    branches=d*np.diag(model.hessian_mev_fm3)/np.array(state.chemical_potentials)
    np.testing.assert_allclose(state.sound_speed_squared,sorted(branches))
    expect=(d @ np.array(model.hessian_mev_fm3) @ d)/(d @ state.chemical_potentials)
    assert state.locked_speed_squared==pytest.approx(expect)
    assert state.sound_speed_squared[0]<expect<state.sound_speed_squared[1]
    np.testing.assert_allclose(kernel.evaluate(model,d)["sound_speed_squared"],state.sound_speed_squared)


@pytest.mark.parametrize("a",[-300.,0.,40.,400.])
def test_native_pencil_and_energy(a,kernel):
    model=eos(a)
    for d in ((.08,.01),(.16,.04),(.35,.1)):
        state=model.state(d)
        native=kernel.evaluate(model,d)
        for k in ("energy_density","pressure","chemical_potentials","inertia","stiffness","sound_speed_squared","locked_speed_squared"):
            np.testing.assert_allclose(native[k],getattr(state,k),rtol=2e-13,atol=2e-13)
        v=state.eigenvectors
        np.testing.assert_allclose(v.T@state.inertia@v,np.eye(2),atol=2e-14)
        np.testing.assert_allclose(state.stiffness@v,(state.inertia@v)*state.sound_speed_squared,atol=1e-14)


@pytest.mark.parametrize("a,h,reason", [
    (1e5,((600.,0.),(0.,400.)),"INERTIA"),
    (0.,((600.,800.),(800.,400.)),"STIFFNESS"),
    (4800.,((600.,80.),(80.,400.)),"ACAUSAL"),
])
def test_admissibility_rejects(a,h,reason,kernel):
    model=eos(a,h)
    for f in (lambda:model.state((.16,.04)),lambda:kernel.evaluate(model,(.16,.04))):
        with pytest.raises(MultiFluidError,match=reason):
            f()


def test_missing_model_and_invalid_current():
    for missing in ("rest_energies_mev","hessian_mev_fm3","entrainment_mev_fm3","critical_temperature_k"):
        data=dict(rest_energies_mev=(939.,938.),hessian_mev_fm3=((600.,0.),(0.,400.)),
                  entrainment_mev_fm3=0.,critical_temperature_k=1e9)
        data[missing]=None
        with pytest.raises(MultiFluidError,match="BLOCKED_MODEL_INPUT"):
            MultiFluidEOS(**data)
    with pytest.raises(MultiFluidError,match="TIME"):
        eos().stress_energy([[.1,.5,0.,0.],[.01,0.,0.,0.]])


def test_boosted_stress_and_thermodynamic_hessian():
    model=eos()
    d=np.array([.16,.04])
    state=model.state(d)
    beta=.35
    u=np.array([1.,beta,0.,0.])/np.sqrt(1-beta**2)
    mixed=model.stress_energy(d[:,None]*u)
    target=state.enthalpy_density*np.outer(u,u)+state.pressure*np.diag([-1.,1.,1.,1.])
    np.testing.assert_allclose(mixed["tensor_contrav"],target,rtol=3e-15,atol=2e-13)
    for i in range(2):
        e=np.eye(2)[i]*1e-5
        a,b=model.state(d+e),model.state(d-e)
        assert (a.energy_density-b.energy_density)/2e-5==pytest.approx(state.chemical_potentials[i],abs=2e-8)
        np.testing.assert_allclose((a.chemical_potentials-b.chemical_potentials)/2e-5,
                                   np.array(model.hessian_mev_fm3)[:,i],rtol=1e-9)


def test_zero_entrainment_with_chemical_cross_term_remains_coupled():
    s=eos(a=0.).state((.16,.04))
    assert s.inertia[0,1]==0 and s.stiffness[0,1]!=0
    assert np.all(np.abs(s.eigenvectors)>0.)
