"""Replay finite assertions for the two G21 research controls."""
import json
from pathlib import Path


def verify(directory):
    cubic=json.loads((directory/"newtonian_cubic.json").read_text())
    assert all(r["absolute_table_error"]<=.5e-5 for r in cubic["rows"])
    assert abs(cubic["closed_form_m2"]["delta"])<2e-13
    assert [r["relative_shift"]<.001 for r in cubic["spins"]]==[False,False,True]
    data=json.loads((directory/"mixed_qz.json").read_text())["cases"]
    assert len(data)==22
    assert max(r["bulk_row_derivative_relative_delta"] for r in data)<1e-13
    square=[row for row in data if row["method"]=="square"]
    assert not any(c["offgrid_max"]<.002 for r in square for c in r["candidates"])
    refined=[r for r in data if r["method"]=="oversampled" and r["L"]==15]
    assert len(refined)==2
    for r in refined:
        low_C=r["C"]<.16
        secondary=[v for v in r["candidates"] if .40<v["k"]<.45 and v["offgrid_max"]<.002]
        sectoral=[v for v in r["candidates"] if .57<v["k"]<.60 and v["offgrid_max"]<.002]
        assert len(secondary)==len(sectoral)==1
        s=secondary[0]
        assert s["offgrid_max"]<1e-7
        assert abs(s["k"]/(.4313 if low_C else .4206)-1)>.001
        assert abs(sectoral[0]["k"]/(.5907 if low_C else .5796)-1)<.001
        if low_C:
            assert s["figure"]["signed_fluid_overlap"]>.99
            assert all(c["signed_cosine"]>.99 for c in s["auxiliary"].values())
    print("Verified 22 pencils, rejected square grid roots, two secondary target misses, two sectoral target matches.")
    print("Verified five Newtonian cubic coefficient anchors and an independent exact m=2 expression.")


if __name__=="__main__":
    verify(Path(__file__).parent)
