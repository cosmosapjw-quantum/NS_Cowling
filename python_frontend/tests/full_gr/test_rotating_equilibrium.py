import json,os
from pathlib import Path
import numpy as np
import pytest
from compose_modes.background_adapters import EquilibriumAdapter,EquilibriumError
ROOT=os.environ.get("G22_PACKET_ROOT")
@pytest.fixture(scope="module")
def differential():
    if not ROOT:pytest.skip("G22 actual source packet not configured")
    return EquilibriumAdapter.load(Path(ROOT)/"id_Bdiff_401.json")
def test_actual_j_law(differential):
    b=differential
    assert b.raw["law_rel"]<1e-5
    assert b.raw["first_integral_abs"]<1e-6
    assert b.Oc>b.manifest["globals"]["Omega_e"]>0
    assert not b.data["energy"].flags.writeable
    with pytest.raises(ValueError):b.data["energy"].setflags(write=True)
def test_actual_surface_and_units(differential):
    b=differential;q=b.surface_fitted(.5,.6,derivatives=True)
    assert q["inside"] and q["e_geom_km2"]>q["p_geom_km2"]>0
    assert np.linalg.det(q["metric"])<0
    assert b.surface_diagnostics()["axis_ratio"]==pytest.approx(.8,rel=1e-5)
    assert not b.surface_fitted(1.5,.7)["inside"]
    with pytest.raises(EquilibriumError,match="OUTSIDE_SOURCE_GRID"):b.evaluate(1e12,.7)
def test_reject_corrupt_manifest(tmp_path,differential):
    src=Path(ROOT)/"id_Bdiff_401.json";m=json.loads(src.read_text())
    packet=src.parent/m["packet"];(tmp_path/m["packet"]).write_bytes(packet.read_bytes())
    p=tmp_path/"bad.json";m["units"]="SI";p.write_text(json.dumps(m))
    with pytest.raises(EquilibriumError,match="UNITS"):EquilibriumAdapter.load(p)
    m["units"]="G=c=M_unit=1";m["packet_sha256"]="0"*64;p.write_text(json.dumps(m))
    with pytest.raises(EquilibriumError,match="HASH"):EquilibriumAdapter.load(p)
    m=json.loads(src.read_text());m["law"]="uniform";p.write_text(json.dumps(m))
    with pytest.raises(EquilibriumError,match="ROTATION_LAW"):EquilibriumAdapter.load(p)

def test_parity_derivative_contract(differential):
    b=EquilibriumAdapter.load(Path(ROOT)/"id_Bdiff_401.json",interpolation="parity_even")
    q=b.surface_fitted(.4,.8,derivatives=True)
    assert q["interpolation"]=="parity_even" and q["potential_drr_per_km2"].shape==(4,)
    assert q["potential_dtheta2"].shape==(4,)
    assert q["interpolation_identity"]!=differential.identity
    assert np.array_equal(b.data["rho_metric"],differential.data["rho_metric"])
    with pytest.raises(EquilibriumError,match="INTERPOLATION"):EquilibriumAdapter.load(Path(ROOT)/"id_Bdiff_401.json",interpolation="unknown")

def test_missing_field_and_radius(differential,tmp_path):
    src=Path(ROOT)/"id_Bdiff_401.json";m=json.loads(src.read_text())
    p=tmp_path/"bad.json";q=tmp_path/m["packet"];q.write_bytes((src.parent/m["packet"]).read_bytes())
    m["radius_definition"]="areal";p.write_text(json.dumps(m))
    with pytest.raises(EquilibriumError,match="RADIUS"):EquilibriumAdapter.load(p)
    m=json.loads(src.read_text())
    from compose_modes.background_adapters import sha
    with np.load(src.parent/m["packet"],allow_pickle=False) as f:
        np.savez_compressed(q,**{k:f[k] for k in f.files if k!="gamma"})
    m["packet_sha256"]=sha(q);p.write_text(json.dumps(m))
    with pytest.raises(EquilibriumError,match="FIELDS"):EquilibriumAdapter.load(p)
def test_derivative_numeric_parity(differential):
    b=EquilibriumAdapter.load(Path(ROOT)/"id_Bdiff_401.json",interpolation="parity_even")
    r=.5*b.re*b.L;t=.8;h=1e-4
    z=b.evaluate(r,t,derivatives=True)
    a=np.array(b.potentials((r+h)/(r+h+b.re*b.L),np.cos(t)))
    c=np.array(b.potentials((r-h)/(r-h+b.re*b.L),np.cos(t)))
    assert np.allclose(z["potential_dr_per_km"],(a-c)/(2*h),atol=1e-8,rtol=1e-5)
