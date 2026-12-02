import math

import numpy as np
import pytest

from compose_modes.superfluid_regions import SuperfluidRegionMap, thermal_contact_matrix


def test_interpolated_boundaries_equality_and_physical_loss_of_state_pair():
    x = [0., .25, .5, .75, 1.]
    tc = [0., 2e8, 0., 2e8, 0.]
    m = SuperfluidRegionMap.from_profile("TOV", x, tc, 1e8)
    assert m.intervals == ((.125, .375), (.625, .875))
    assert [m.dimension(i) for i in [.125,.25,.5,.75,.875]] == [4,6,4,6,4]
    threshold = SuperfluidRegionMap.from_profile("TOV", x, tc, 2e8)
    assert threshold.intervals == () and threshold.dimension(.25) == 4
    assert threshold.identity != m.identity
    with pytest.raises(ValueError, match="shape"):
        SuperfluidRegionMap.from_profile("TOV", x, tc[:-1], 0.)


def test_rank_at_center_and_zero_temperature_plateau():
    core = SuperfluidRegionMap.from_profile("TOV", [0.,.5,1.], [2.,1.,0.], 1.)
    assert core.intervals == ((0.,.5),)
    assert core.dimension(0.) == 6 and core.dimension(.5) == 4
    split = SuperfluidRegionMap.from_profile("TOV", [0.,.25,.5,.75,1.], [1.,0.,0.,1.,1.], 0.)
    assert split.intervals == ((0.,.25),(.5,1.))


@pytest.mark.parametrize("slope", [-.32,.32])
def test_regular_thermal_contact_with_nonzero_traction_source(slope):
    x, ell, w, phi, lam, B, coupling = .57, 2, .42-.017j, -.21, .09, -.45, .27
    values = dict(phi=phi,lam=lam,mobility_slope=slope,chemical_derivative=B,pressure_coupling=coupling)
    J = thermal_contact_matrix(x,ell,w,**values)
    sf = np.array([.2,-.4,.3,.7,.05,0.],complex)
    # Eq. 66 in an unscaled variable: solve for d(x**ell*D)/dx.
    d_unscaled = (x**ell)*math.exp(2*lam-phi)*w*w*(sf[4]+coupling*sf[3])/(slope*B)
    sf[5]=d_unscaled/x**ell-ell*sf[4]/x
    state=np.concatenate([sf,sf[:4]])
    assert np.linalg.matrix_rank(J) == 5
    assert np.max(abs(J@state)) < 1e-14
    for i in [6,7,8,9,5]:
        perturbed=state.copy()
        perturbed[i]+=.01
        assert np.linalg.norm(J@perturbed) >= .0099
    assert abs(thermal_contact_matrix(x,ell,w,**{**values,"pressure_coupling":0.})[-1]@state) > .01
    with pytest.raises(ValueError,match="simple interior"):
        thermal_contact_matrix(x,ell,w,**{**values,"mobility_slope":0.})
