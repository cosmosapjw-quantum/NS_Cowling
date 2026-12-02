"""Audit Fig. 1/3 radial registration and score all blind roots without a tuned tolerance."""
import argparse
import hashlib
import json
import tarfile
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator

from replay import ROOT, primary, spectrum


def anchors(archive):
    with tarfile.open(archive) as tar:
        fig1 = tar.extractfile("FIG1.eps").read().decode("latin1")
        fig3 = tar.extractfile("FIG3.eps").read().decode("latin1")
    nred = primary.read_paths(fig1, 7745, 10433)
    records = []
    for temp, first, last in [(3e8, 22815, 33139), (1.5e8, 12490, 22812), (6e7, 2164, 12489)]:
        trace = primary.read_paths(fig3, first, last)
        trace = trace[(trace[:, 1] > 10.3) & (trace[:, 1] < 18.) & (trace[:, 0] >= 2.3)]
        x = (trace[:, 0]-2.3)/8.4
        h = np.power(10., (trace[:, 1]-15.8464)/1.49945)
        roots = []
        for count in (2, 4, 8, 16, 32):
            slope, intercept = np.polyfit(x[-count:]-x[-1], h[-count:], 1)
            roots.append(float(x[-1]-intercept/slope))
        # Use the same eight-sample chord as the original profile producer.
        r3 = x[-1]-h[-1]*(x[-1]-x[-8])/(h[-1]-h[-8])
        r1 = np.interp(np.log10(temp), 7+3*(nred[::-1, 1]-1)/7, (nred[::-1, 0]-10.7)/7)
        records.append(dict(T_K=temp, thermal_x_Fig3=float(r3), thermal_x_Fig1=float(r1),
                            Fig3_tail_regression_range=[min(roots), max(roots)], ratio=float(r1/r3)))
    return records


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ref", type=Path)
    ap.add_argument("dir", type=Path)
    args = ap.parse_args()
    blind = json.loads((args.dir/"blind.json").read_text())
    archive = args.ref/"main-src.tar"
    if hashlib.sha256(archive.read_bytes()).hexdigest() != blind["archive_sha256"]:
        raise ValueError("arXiv source archive differs from replay")
    anchors_data = anchors(archive)
    cases = []
    for folder in ("coefficients", "coefficients_R122"):
        crust = np.load(args.ref/folder/"model_A_T0.npz")["x"][-1]
        target_crust = (16.9454-10.7)/7  # Fig. 1 right red horizontal line endpoint and marker
        warp = PchipInterpolator([0., *[r["thermal_x_Fig3"] for r in anchors_data], crust],
                                 [0., *[r["thermal_x_Fig1"] for r in anchors_data], target_crust])
        for temp in primary.TEMPS:
            with np.load(args.ref/folder/f"model_A_T{temp}.npz") as d:
                x, h, b, phi, lam = (d[v] for v in ("x", "h", "B", "Phi", "Lambda"))
                radius = float(d["R_km"])
            # The thermal high-temperature profile has no background samples outside its edge.
            # All temperatures share the same radius-specific TOV background; read its largest support.
            with np.load(args.ref/folder/"model_A_T0.npz") as base:
                coeff = PchipInterpolator(base["x"], np.column_stack([base[v] for v in ("B", "Phi", "Lambda")]),
                                          axis=0, extrapolate=False)
            x_new = warp(x)
            assert np.all(np.diff(x_new)>0) and x_new[-1] <= crust
            new_b, new_phi, new_lam = coeff(x_new).T
            k, res = spectrum((x_new, h, new_b, new_phi, new_lam), 1024, True)
            cases.append(dict(radius_km=radius,T_K=temp,model="Fig1_registered_h",cells=1024,k=k,
                              outer_x=float(x_new[-1]),normalized_residual=res))

    # Published targets and unchanged error rules enter here, after all input reconstruction and spectra.
    source = json.loads((ROOT/"artifacts/full_gr/G26/reference/model_A_receipt.json").read_text())
    target = np.array(source["table_I_fR_over_c_times_2pi"])
    prior = json.loads((ROOT/"artifacts/full_gr/G26/radial/table_score.json").read_text())
    rows = []
    for case in blind["cases"] + cases:
        temp_idx = primary.TEMPS.index(case["T_K"])
        exact = target[temp_idx]
        k = np.array(case["k"])
        mesh = None
        if case["model"]=="HHJ" and case["cells"]==2048:
            coarse = next(r for r in blind["cases"] if r["cells"]==1024 and r["model"]=="HHJ"
                          and r["T_K"]==case["T_K"] and r["radius_km"]==case["radius_km"])
            mesh = np.abs(k-coarse["k"])
        fixed = np.array([prior[3*temp_idx+i]["digitization_k"] + .00005 for i in range(3)])
        previous = fixed + np.array([prior[3*temp_idx+i]["mesh128_256"] for i in range(3)])
        diff = np.abs(k[:,None]-exact)
        rows.append(dict(radius_km=case["radius_km"],T_K=case["T_K"],cells=case["cells"],model=case["model"],
                         k=case["k"],absolute_difference=diff.tolist(),inside_print=(diff<=.00005).tolist(),
                         inside_historical_budget=(diff<=previous[:,None]).tolist(),
                         measured_mesh=None if mesh is None else mesh.tolist(),
                         inside_refined_mesh_eps_round=None if mesh is None else
                         (diff<=(fixed+mesh)[:,None]).tolist()))
    output=dict(anchors=anchors_data,Fig1_crust=target_crust,Fig3_crust=float(crust),registered=cases,
                registration_quadrature_samples=len(cases)*8*1024,scores=rows)
    (args.dir/"scores.json").write_text(json.dumps(output,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
