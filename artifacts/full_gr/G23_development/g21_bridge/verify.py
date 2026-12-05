"""Check numerical evidence and the scope of the G21 control fixtures."""
from pathlib import Path
import json
from math import isfinite

directory = Path(__file__).parent
read = lambda name: json.loads((directory/name).read_text())
hom = read("uniform_bridge.json")
density = read("density_conventions.json")
m3 = read("third_harmonic.json")

assert max(map(abs,hom["linear_C_zero_error"])) < 2.e-8
m2 = hom["raw"]
for branch in ("secondary","sectoral"):
    for c in (.15,.165):
        rows = [p for p in m2 if p["model"]=="Pencil" and p["branch"]==branch and p["c"]==c]
        a,b = sorted(rows,key=lambda q:q["lmax"])[-2:]
        assert abs(a["kappa"]-b["kappa"]) < 6.e-9
        assert abs(b["kappa"]-b["reference"]) < .00005 and b["max_offgrid"] < 3.e-9
assert min(p["overlap_previous"] for p in m2 if p.get("overlap_previous") is not None) > .99

for c in (.15,.165):
    intervals = {p["branch"]:p["C_acceptance_interval"] for p in density["intervals"] if p["nominal_C"]==c}
    assert intervals["secondary"][0]-intervals["sectoral"][1] > .002
    alt, = (p for p in density["rows"] if p["eos"]=="kr_energy_polytrope" and p["nominal_C"]==c)
    ref = .4313 if c==.15 else .4206
    assert alt["secondary"]["kappa"] < ref*(1-.001)
    assert max(r[b]["offgrid"] for r in density["rows"] for b in ("secondary","sectoral")) < .002

for p in m3:
    assert isfinite(p["offgrid"])
    if p["lmax"]==17:
        assert p["offgrid"] < .002
        if p["n_poly"]==0 and p["row"]=="Pencil":
            assert abs(p["kappa"]-p["reference"]) < .00005
        if p["n_poly"]==1 and p["row"]=="DropPressureDerivative":
            assert abs(p["relative_difference"]) < .001
        if p["branch"]=="secondary" and ((p["n_poly"]==0)==(p["row"]=="DropPressureDerivative")):
            assert abs(p["relative_difference"]) > .001
assert min(p["overlap"] for p in m3 if p.get("overlap") is not None) > .98
print("PASS: homogeneous limits and six rounded n=0 roots, C intervals, EOS control and held-out m=3 diagnostics")
