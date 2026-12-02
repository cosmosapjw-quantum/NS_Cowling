"""Physical finite-star current mixing, admissibility and energy accounting."""
import numpy as np
import pytest

from compose_modes.background import solve_background
from compose_modes.radial import KRPolytrope
from compose_modes.superfluid_tracking import energy_partition, radial_current_pencil


@pytest.fixture(scope="module")
def star():
    eos = KRPolytrope(100.,1.)
    return solve_background(eos,central_h=eos.central_h_from_density(3.))


def test_chemical_mixing_avoids_degeneracy_and_swaps_partition(star):
    pencil = radial_current_pencil(star,24,composition_slope=.055)
    low, mid, high = [pencil.solve(b) for b in (1.5,2.65,4.)]
    assert low["co_fraction"][0]<.1 and high["co_fraction"][0]>.9
    assert low["co_fraction"][1]>.9 and high["co_fraction"][1]<.1
    gap = lambda row: row["hz"][1]-row["hz"][0]
    assert 0<gap(mid)<min(gap(low),gap(high))
    for i in (0,1):
        assert sum(energy_partition(pencil,2.65,mid,i).values())==pytest.approx(1,abs=5e-8)
    assert np.max(mid["residuals"])<1e-6


def test_admissibility_and_constant_composition(star):
    with pytest.raises(ValueError,match="entrainment"):
        radial_current_pencil(star,24,relative_inertia=-1.)
    pencil=radial_current_pencil(star,24,composition_slope=0.)
    with pytest.raises(ValueError,match="superluminal"):
        pencil.solve(100.)
    n=pencil.n_per_current
    assert not np.any(pencil.chemical[:n,n:])
    a=pencil.solve(1.5)
    assert np.all((a["co_fraction"]<1e-9)|(a["co_fraction"]>1-1e-9))
