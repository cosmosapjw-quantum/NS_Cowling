import copy

import pytest

from compose_modes.api import execute_case
from compose_modes.contracts import ContractError, read_result, canonical_bytes


def case():
    return dict(
        case_id="internal_dipole", operation="spectrum",
        background=dict(kind="analytic", central_h=.15, quartic_mev=0., susceptibility_mev=300., max_step_h=.01),
        perturbation=dict(sector="dipole", ell=1, m=0, closure="equilibrated", boundary="COM_fixed"),
        spectral_domain=dict(kind="dipole_bracket", lower=1.7451, upper=1.7454, unit="kHz"),
        accuracy=dict(backend="python_reference", precision_digits=16, operator_budget=15000,
                      frequency_budget=24, timeout_seconds=120, rtol=1e-8, mesh=24, center=.002, surface=1e-5),
    )


def test_real_com_root_and_wire_roundtrip():
    result = execute_case(case())
    assert result.execution["status"] == "COMPLETED", result.execution
    mode, = read_result(canonical_bytes(result.as_dict())).modes
    assert abs(mode["omega"]["real"] - 10965.552907827581) < 1.0965552907827583
    assert mode["rate_status"] == "ABSENT_BY_MODEL"
    assert mode["observables"]["damping_time_s"] is None
    assert mode["multiplicity"] is None and result.regions[0]["count"] is None
    assert mode["evidence"]["gauge_rank"] == 1
    assert mode["evidence"]["match_residual"] < 1e-6


@pytest.mark.parametrize("cost,value", [("frequency_budget", 1), ("operator_budget", 3000)])
def test_resource_limit_keeps_no_mode(cost, value):
    request = case()
    request["accuracy"][cost] = value
    result = execute_case(request)
    assert not result.modes and result.execution["status"] == "NUMERICALLY_UNRESOLVED"
    assert "RESOURCE_LIMIT" in result.execution["reason"]
    assert result.execution["evaluations"] <= request["accuracy"]["operator_budget"]


def test_rejects_invalid_domain_and_routes_only_com():
    request = case()
    for changes in (dict(unit="Hz"), dict(lower=0.), dict(lower=2.)):
        invalid = copy.deepcopy(request)
        invalid["spectral_domain"].update(changes)
        with pytest.raises(ContractError):
            execute_case(invalid)
    request["perturbation"]["boundary"] = "retarded_outgoing"
    assert execute_case(request).execution["status"] == "UNSUPPORTED_MODEL"
