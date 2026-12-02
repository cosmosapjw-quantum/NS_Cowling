"""Check the m=0 fixed-metric Ritz reduction independently of the G22 packets."""
import numpy as np
import pytest
from scipy.integrate import quad

from compose_modes.axisymmetric_fluid import axisymmetric_cowling_block


class TestSphereBackground:
    """Manufactured spherical hydrostatic cold n=1 enthalpy and lapse (Cowling)."""
    __test__ = False
    law = "uniform"
    re = L = 1.
    K = 2.
    Oc = Ce = 0.
    manifest = {"globals": {"axis_ratio": 1.}}

    @staticmethod
    def surface_root(mu):
        return 1.

    @staticmethod
    def potentials(s, mu):
        r = s/(1-s)
        h = 1 + .1*(1-r*r)
        nu = -np.log(h)
        return nu, nu, np.zeros_like(s), np.zeros_like(s)


def test_spherical_homology_and_quadrupole_energy():
    block = axisymmetric_cowling_block(TestSphereBackground(),0,quadrature=28)
    templates = np.array([[1.,1.],[1.,-2.]])
    v = block.basis_factor @ templates
    kinetic = v.T @ v
    restoring = v.T @ block.stiffness @ v

    def integrands(r):
        h = 1+.1*(1-r*r)
        n = .1*(1-r*r)/4
        dn = -.2*r/4
        cs2 = (h-1)/h
        # Integral over mu in [0,1]. <(1-3mu²)^2> = 4/5.
        return (r**4*n*h*h, r*r*n*cs2*(3+r*dn/n)**2,
                r*r*n*cs2*(r*dn/n)**2*.8)

    mass, k0, k2 = [quad(lambda r: integrands(r)[i],0,1)[0] for i in range(3)]
    np.testing.assert_allclose(kinetic,np.diag([mass,2*mass]),rtol=2e-9,atol=1e-13)
    np.testing.assert_allclose(restoring,np.diag([k0,k2]),rtol=2e-8,atol=5e-12)
    values, vectors = block.modes()
    assert np.all(values>0)
    assert np.min(block.template_fractions(vectors).max(axis=0)) > .99999999


def test_nested_spherical_free_surface():
    # One analytic radial family is shared by both nested 2D spaces.
    freq = []
    for degree in (1,2,3):
        block = axisymmetric_cowling_block(TestSphereBackground(),degree,quadrature=26)
        vals, vecs = block.modes()
        idx = block.template_fractions(vecs).argmax(axis=0)
        freq.append(block.frequency_hz(vals[idx]))
    np.testing.assert_allclose(freq[-1],freq[-2],rtol=1e-5)


def test_differential_rotation_requires_new_angular_momentum_reduction():
    bg = TestSphereBackground()
    bg.law = "keh_j"
    with pytest.raises(ValueError,match="Uniform rotation"):
        axisymmetric_cowling_block(bg,2)
