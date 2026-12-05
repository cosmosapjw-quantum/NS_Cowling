"""Regression assertions for measured finite six-row and contour tests."""
from pathlib import Path
import json
import numpy as np

d=Path(__file__).parent
g=json.loads((d/"fluid_graph.json").read_text())["rows"]
for r in g:
    if r["s"]==1e-10:
        assert r["leading_pivot"]>0 and abs(r["scaled_pivot"]/r["leading_pivot"]-1)<1e-6
        assert r["corrected"]["relative_frobenius"]<1e-7
assert max(r["raw"]["relative_frobenius"] for r in g if r["s"]==1e-10)>.01
for j in (18,36):
    runs=[json.loads((d/f"n{a*j}_j{j}.json").read_text()) for a in (32,64)]
    for z in runs:
        for c,m in zip(z["cases"],(1,2),strict=True):
            assert len(c["rows"])==m and all(r["solver_success"] and r["scaled_sigma_min"]<1e-9 for r in c["rows"])
            assert abs(c["disk"]["all"]["winding"]-m)<1e-7 and abs(c["disk"]["half"]["winding"]-m)<1e-7
            assert c["disk"]["half"]["max_step_rad"]<2.
            if m==2:
                assert abs(c["rows"][0]["k"][0]-c["rows"][1]["k"][0])>1e-5
                assert min(r["V_error"] for r in c["rows"])>2
    assert runs[0]["cases"][1]["ratio"]==runs[1]["cases"][1]["ratio"]
    p=[json.loads((d/f"packet_j{j}_{method}.json").read_text()) for method in ("collocation","ray")]
    for lo,hi in zip(p[0]["rows"],p[1]["rows"],strict=True):
        assert max(hi["angular_refinement"])<1e-6
        assert np.max(np.abs(np.array(lo["relative_component_error"])-hi["relative_component_error"]))<.001
        assert hi["max_linear_residual"]<1e-12
    assert p[1]["rows"][2]["relative_component_error"][3]<.2
print("All six reduced operator rows, 8 disk counts, 12 local roots, 12 driven response packets verified.")
