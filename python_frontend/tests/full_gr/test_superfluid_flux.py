"""Principal symbol of a lossless two-current to locked contact."""
import ctypes
import subprocess
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import eigh


@pytest.fixture(scope="module")
def contact(tmp_path_factory):
    out = tmp_path_factory.mktemp("flux")
    src = Path(__file__).resolve().parents[3] / "fortran_modes/src/perturbations/superfluid_blocks.f90"
    subprocess.run(["gfortran", "-shared", "-fPIC", "-o", "contact.so", str(src)], cwd=out, check=True)
    library = ctypes.CDLL(str(out / "contact.so"))
    fn = library.gr_superfluid_contact
    ptr = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
    fn.argtypes = [ptr, ptr, ctypes.c_double, ptr, ptr, ptr, ptr, ctypes.POINTER(ctypes.c_int)]
    fn.restype = None

    def evaluate(h, s, right, v):
        upper = np.triu_indices(2)
        z, reflected, transmitted = np.zeros(3), np.zeros(2), np.zeros(1)
        rc = ctypes.c_int()
        fn(h[upper], s[upper], right, v, z, reflected, transmitted, ctypes.byref(rc))
        return rc.value, np.array([[z[0], z[1]], [z[1], z[2]]]), reflected, transmitted[0]
    return evaluate


@pytest.mark.parametrize("v", [np.array([1., -0.2]), np.array([0.15, 1.])])
def test_reflection_and_transmission(contact, v):
    h = np.array([[3., 1.], [1., 4.]])
    s = np.array([[2., 0.], [0., 1.]])
    right = 1.7
    rc, z, reflected, transmitted = contact(h, s, right, v)
    assert rc == 0
    lam, q = eigh(s, h)
    oracle = h @ (q * np.sqrt(lam)) @ q.T @ h
    np.testing.assert_allclose(z, oracle, rtol=1e-14)
    np.testing.assert_allclose(v + reflected, transmitted)
    np.testing.assert_allclose(np.sum(z @ (v - reflected)), right * transmitted)
    np.testing.assert_allclose(v @ z @ v - reflected @ z @ reflected, right * transmitted**2)


def test_antisymmetric_wave_totally_reflected(contact):
    rc, _, reflected, transmitted = contact(np.eye(2), np.eye(2)*0.25, 1., np.array([1., -1.]))
    assert rc == 0 and transmitted == 0
    np.testing.assert_equal(reflected, [-1., 1.])


def test_indefinite_kinetic_metric(contact):
    rc, *_ = contact(np.diag([1., -1.]), np.eye(2), 1., np.ones(2))
    assert rc != 0
