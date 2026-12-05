"""Check only the stated finite elastic-window measurements."""
import json
import math
from pathlib import Path

HERE = Path(__file__).parent
GRIDS = [96, 192, 384, 768, 1536]


def check():
    data = {n: json.loads((HERE/f"grid_{n}.json").read_text()) for n in GRIDS}
    by_ratio = lambda d: {r["ratio"]: r for r in d["profiles"]}
    for n,d in data.items():
        assert d["n"] == n and len(d["profiles"]) == 7 and len(d["windows"]) == 7
        assert all(row["solver_success"] and row["affine_relative_error"] < 1.e-10
                   for row in d["profiles"])
    for n in GRIDS[1:]:
        d = data[n]
        for win in d["windows"]:
            control = win["ratio"]==.003 and win["center"][0]>.1665
            expected = 0 if control else 1
            assert all(abs(win[key]["winding"]-expected)<1.e-7 and
                       win[key]["max_step_rad"]<math.pi/2 for key in ["half","all"])
            assert win["min_abs_det"]>0 and win["min_boundary_scaled_sigma"]>0
    # Coarse small-shear root is unstable and outside the prescribed disk.
    coarse = by_ratio(data[96])[1.e-5]
    assert coarse["k"][1] > 0
    assert all(abs(w["all"]["winding"])<1.e-7 for w in data[96]["windows"] if w["ratio"]==1e-5)
    fine = by_ratio(data[1536])
    prev = by_ratio(data[768])
    assert all(abs(complex(*r["k"])-complex(*prev[s]["k"])) < 2.e-7 for s,r in fine.items())
    sample = fine[1.e-5]
    assert abs(complex(*sample["k"])-complex(*fine[0.]["k"])) < .00015
    assert sample["joint_relative_error"] < .001
    assert min(sample["absolute_overlap"]) > .99999
    assert sample["shell_V_relative_error_same_scale"] > .01
    print("Verified 7 profile cases per mesh, 5 meshes, 35 contour experiments.")
    print("N>=192 scoped winding 1 / displaced 0; N=96 unresolved at s=1e-5.")
    print("Weak-shear common-profile recovery; finite tangential difference retained.")


if __name__=="__main__":
    check()
