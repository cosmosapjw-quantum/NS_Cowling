import numpy as np
from scipy.special import spherical_jn, spherical_yn
from flux_width import radiative_boundary, det_pair


def test_conserved_flux_flat_quadrupole():
    k=.005; x=9.; z=k*x
    h=spherical_jn(2,z)+1j*spherical_yn(2,z)
    dh=spherical_jn(2,z,derivative=True)+1j*spherical_yn(2,z,derivative=True)
    exact=x*k*(h+z*dh)/(z*h)
    numerical, record=radiative_boundary(k,x,mass=0.)
    assert abs(numerical.real-exact.real)<1e-8
    assert abs(numerical.imag/exact.imag-1)<1e-7
    assert abs(record["far_flux"]/k-1)<1e-12


def test_oriented_last_row_resolves_small_loss():
    matrix=np.eye(5,dtype=complex)
    matrix[-1,-1]=2+3e-18j
    assert np.allclose(det_pair(matrix),[2,3e-18,2,3e-18],rtol=1e-14,atol=0)
