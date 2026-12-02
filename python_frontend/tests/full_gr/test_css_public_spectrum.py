import pytest
from compose_modes.api import solve_spectrum
from compose_modes.contracts import ContractError

BG=dict(kind="css",central_h=.35,surface_energy=200.,surface_density=.2,
        transition_h=[.1,.2],energy_jumps=[60.,90.],sound_speeds=[.3,.6,.8],h_max=1.)
P=dict(sector="radial",ell=0,m=0,closure="equilibrated",boundary="free_surface",conversion=["slow","slow"])
S=dict(kind="interface_radial_bracket",lower=.8,upper=1.15,unit="omegaR_over_c_squared")
A=dict(backend="python_reference",precision_digits=16,operator_budget=30000,
       frequency_budget=40,timeout_seconds=120,rtol=2e-8,mesh=32)

def test_public_css_radial_mode_and_frequency_cap():
    good=solve_spectrum(BG,P,S,A)
    assert good.execution["status"]=="COMPLETED"
    assert abs(good.modes[0]["observables"]["frequency_hz"]-4198.993713)<.02
    assert good.regions[0]["count"] is None
    no=solve_spectrum(BG,P,S,dict(A,frequency_budget=1))
    assert no.execution["status"]=="NUMERICALLY_UNRESOLVED" and not no.modes

def test_missing_css_laws_and_unsupported_models():
    old=dict(kind="css",central_h=.35)
    p={k:v for k,v in P.items() if k!="conversion"}
    assert solve_spectrum(old,p,S,A).execution["status"]=="UNSUPPORTED_MODEL"
    with pytest.raises(ContractError,match="conversion"):
        solve_spectrum(BG,dict(P,conversion=["slow"]),S,A)
    with pytest.raises(ContractError,match="bracket"):
        solve_spectrum(BG,P,dict(S,lower=-1.),A)
    assert solve_spectrum(BG,dict(P,closure="frozen_composition"),S,A).execution["status"]=="UNSUPPORTED_MODEL"

def test_truncated_css_count_can_never_be_an_empty_disk():
    p=dict(P,ell=2,sector="polar",boundary="retarded_outgoing")
    k=dict(real=.12122205,imag=-.000065,unit="Momega")
    domain=dict(kind="complex_disk",center=k,radius=.001,sheet="retarded_right_upper_ray",seeds=[k])
    result=solve_spectrum(BG,p,domain,dict(A,frequency_budget=3,operator_budget=25000))
    assert not result.modes and result.regions[0]["status"]=="INCOMPLETE_WINDOW"
    assert result.regions[0]["count"] is None
