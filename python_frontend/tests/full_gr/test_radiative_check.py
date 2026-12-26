"""Repeatable KR3 local poles, inverse-residue checks and ambiguous disks."""
import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

from compose_modes.contours import SpectralWindow
from compose_modes.contracts import quantity
from compose_modes.radiative_check import _assess, _moment, check_radiative_pole

ROOT = Path(__file__).resolve().parents[3]
SAVED = ROOT/"docs/production/radiative_check_20261226.json"
DISKS = {
    "G17_axial": ("axial", .4115693162885251-.2112025752864397j, .006),
    "G14_spacetime_polar": ("polar", .5028648005597204-.2644585095626003j, .008),
    "G17_polar": ("polar", .11247297592073358-5.758341740254723e-5j, .003),
}


def case(name):
    sector,z,r = DISKS[name]
    b = dict(kind="kr_polytrope", K_km2=100., index=1., rho_c_1e15=3.)
    p = dict(sector=sector,ell=2,m=0,closure="equilibrated",boundary="retarded_outgoing")
    w = dict(kind="complex_disk",center=quantity(z.real,z.imag,"Momega"),radius=r,
             sheet="retarded_right_upper_ray",
             seeds=[quantity(z.real+.000025,z.imag-.000012,"Momega")])
    a = dict(backend="python_reference",precision_digits=16,operator_budget=200000,
             frequency_budget=256,timeout_seconds=100,rtol=2e-8,mesh=24,angle=1.5)
    return dict(background=b,perturbation=p,spectral_domain=w,accuracy=a)


def validate(name, result):
    assert result["status"]=="LOCAL_SENSITIVITY_PASSED", result["reason"]
    assert result["request"]==case(name)
    assert not result["global_completeness"] and result["family"] is result["overtone"] is None
    assert [q["method"] for q in result["checks"]]==["complex_contour","compactified_collocation"]
    est = result["estimate"]
    assert est["amplitude_time_s"]==pytest.approx(-1/est["omega_imag_rad_s"])
    lo,hi = est["amplitude_time_range_s"]
    assert 0 < lo < est["amplitude_time_s"] < hi
    for q in result["checks"]:
        assert q["count"]==1 and max(q["residue_rank_ratio"])<1e-4
        assert q["operators"]<=200000 and q["frequencies"]<=256
        assert abs(complex(q["k_real"],q["k_imag"])-DISKS[name][1])<1e-6
        assert q["svd_relative"]<1e-7 and q["outgoing_mismatch"]<2e-6


def test_anchor_receipts_and_live_axial():
    saved = json.loads(SAVED.read_text())
    for name in DISKS:
        validate(name,saved["rows"][name])
    live = check_radiative_pole(**case("G17_axial"))
    validate("G17_axial",live)
    for name in ("frequency_hz","amplitude_time_s"):
        assert live["estimate"][name]==pytest.approx(
            saved["rows"]["G17_axial"]["estimate"][name],rel=2e-7,abs=0)


def test_moment_fixture_and_cluster_rejection():
    w = SpectralWindow(0j,1.,sheet="entire_fixture")
    z,rank,defect = _moment(lambda x: np.diag([x-.23j,2+x/10]),w,32)
    assert abs(z-.23j)<1e-12 and max(rank,defect)<1e-12
    for roots in ((.2,.3),(.1,.1)):
        with pytest.raises(ArithmeticError,match="rank"):
            _moment(lambda x: np.diag([x-a for a in roots]),w,32)


@pytest.mark.parametrize("mutation",["duplicate","drift","sign","nonfinite","budget"])
def test_sensitivity_cannot_promote(mutation):
    sample = dict(method="complex_contour",count=1,k_real=.5,k_imag=-.1,
                  scale_rad_s=100.,shift=1e-12,spread=1e-12,floor=1e-13)
    other = dict(sample,method="compactified_collocation")
    w = SpectralWindow(.5-.1j,.01)
    if mutation=="duplicate":
        other.update(method=sample["method"])
    if mutation=="drift":
        other.update(k_real=.503)
    if mutation=="sign":
        other.update(shift=.03)
    if mutation=="nonfinite":
        other.update(spread=float("nan"))
    if mutation=="budget":
        other.update(spread=.0005)
    with pytest.raises(ArithmeticError):
        _assess(50-10j,100.,w,[sample,other],1e-3)


def test_invalid_and_depleted_requests():
    a = case("G17_axial")
    with pytest.raises(ValueError):
        check_radiative_pole(**a,relative_target=True)
    a["accuracy"]["frequency_budget"] = 2
    out = check_radiative_pole(**a)
    assert out["status"]=="UNRESOLVED" and out["estimate"] is None


if __name__=="__main__":
    rows = {}
    for name in DISKS:
        rows[name] = check_radiative_pole(**case(name))
        validate(name,rows[name])
    sources = [Path(__file__)] + [ROOT/"python_frontend"/"compose_modes"/(name+".py")
                                  for name in ("radiative_check","spectrum","api","contours",
                                               "error_budget","exterior","polar","axial")]
    hashes = {f.relative_to(ROOT).as_posix():hashlib.sha256(f.read_bytes()).hexdigest()
              for f in sources}
    print(json.dumps(dict(rows=rows,source_sha256=hashes),indent=2,allow_nan=False))
