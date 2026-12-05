"""Targeted physical/metadata checks for the RKTE bridge."""
from copy import deepcopy
import numpy as np
import pytest

from compose_eos.rkte_bridge import kinetic_overlap
from compose_eos.stellar_background import StellarBackground
from compose_eos.stellar_sharp import SharpStellarBackground


def flat_profile(intervals=((1.,2.),), n=2049):
    rows=[]
    for phase,(a,b) in enumerate(intervals):
        for r in np.linspace(a,b,n):
            rows.append(dict(phase_index=phase,r_m=float(r),
                W_normalized=float(r**3/1e9),
                V_normalized_km_inverse=float(-r*r/2/1e6),
                enthalpy_mass_density_kg_m3=3.,Lambda=0.,Phi=0.))
    return dict(background_id="same-analytic-background",ell=2,rows=rows)


def test_flat_ell2_kinetic_integral_and_self_overlap():
    profile=flat_profile()
    result=kinetic_overlap(profile,profile)
    exact=3.*(2.**5-1.**5)/2.
    assert abs(result["Kaa_kg_m2"]/exact-1)<2e-7
    assert abs(result["signed_normalized_overlap"]-1)<1e-14
    assert abs(sum(p["fraction_a"] for p in result["per_phase"])-1)<1e-14


def test_arbitrary_amplitude_and_phase_sign_change_do_not_change_normed_magnitude():
    first=flat_profile(n=129)
    second=deepcopy(first)
    for row in second["rows"]:
        row["W_normalized"]*=-7
        row["V_normalized_km_inverse"]*=-7
    result=kinetic_overlap(first,second)
    assert abs(result["signed_normalized_overlap"]+1)<1e-14
    assert abs(result["Kbb_kg_m2"]/result["Kaa_kg_m2"]-49)<1e-12


def test_separate_phase_integrals_do_not_bridge_the_density_jump_or_gap():
    profile=flat_profile(intervals=((1.,2.),(10.,11.)))
    result=kinetic_overlap(profile,profile)
    exact=3.*((2.**5-1.**5)+(11.**5-10.**5))/2.
    assert abs(result["Kaa_kg_m2"]/exact-1)<2e-7
    assert len(result["per_phase"])==2


def test_other_background_and_topology_rejected():
    first=flat_profile(n=16)
    other=deepcopy(first)
    other["background_id"]="different-star"
    with pytest.raises(ValueError,match="same-background"):
        kinetic_overlap(first,other)
    other=deepcopy(first)
    other["rows"][0]["phase_index"]=9
    with pytest.raises(ValueError,match="topology"):
        kinetic_overlap(first,other)


def test_matched_shooting_duplicate_is_averaged_with_diagnostic():
    first=flat_profile(n=16)
    duplicate=deepcopy(first["rows"][5])
    duplicate["W_normalized"]*=1.000001
    first["rows"].append(duplicate)
    result=kinetic_overlap(first,first)
    assert result["max_relative_duplicate_disagreement"]>0
    assert abs(result["signed_normalized_overlap"]-1)<1e-14


@pytest.mark.parametrize("backend",["Fortran DVODE phasewise TOV",None])
def test_sharp_summary_preserves_actual_backend(monkeypatch,backend):
    monkeypatch.setattr(StellarBackground,"summary",lambda _:dict(backend="base"))
    star=object.__new__(SharpStellarBackground)
    star.config={} if backend is None else {"backend":backend}
    star.interfaces=[]
    expected=backend or "Python piece-contract sharp enthalpy DOP853 reference"
    assert star.summary()["backend"]==expected
