import numpy as np
import pytest

from compose_modes.superfluid_coupled import CoreMaterial, CoupledCore, independent_counter_spectrum, kr3_background


def test_positive_entrainment_schur_complement_and_causal_rejection():
    material=CoreMaterial(.04,.2)
    n,mu,xe,y=.13,1.2,.11,.08
    matrix=material.entrainment_matrix(n,mu,xe,y)
    assert np.linalg.eigvalsh(matrix)[0]>0 and matrix[0,1]<0
    assert n*matrix[1,1]/(mu*np.linalg.det(matrix))-1==pytest.approx(y)
    q=np.array([.5,.1,.12,.01,-.1,.11,.1,.3,.03,.9])
    with pytest.raises(ValueError,match="acausal"):
        CoreMaterial(2.,.5).thermodynamics(q,0.,.13)


def test_exact_zero_coupling_counter_mode_is_retained():
    star=kr3_background()
    material=CoreMaterial(0.,.2)
    ref=independent_counter_spectrum(star,material,degree=9,points=32)[0]
    model=CoupledCore(star,material,steps=64)
    mode=model.mode(complex(ref))
    assert mode["root_success"] and mode["matrix_residual"]<1.e-8
    assert mode["relative_energy"]>1.-1.e-7
    assert abs(mode["k"][0]/ref-1)<3.e-4
    assert abs(mode["k"][1])<1.e-8 and mode["relative_flux_defect"]<1.e-7
