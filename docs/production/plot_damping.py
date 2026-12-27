"""Recompute the plotted contrasts from the committed 2026-12-27 records."""
import argparse
import hashlib
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent


def check(a, b):
    if not math.isclose(a, b, rel_tol=0.0, abs_tol=2e-13):
        raise ValueError(f"contrast mismatch {a} vs {b}")


def measurements():
    control = json.loads((HERE/"joined_controls_20261227.json").read_bytes())
    record = json.loads((HERE/"damping_contrast_20261227.json").read_bytes())
    gr = record["radiating"]
    src = HERE/"joined_gr_20261227.json"
    cases = control["cases"]
    if not (gr["scripts"][src.name] == hashlib.sha256(src.read_bytes()).hexdigest()
            and control["sources_sha256"] == record["sources_sha256"]
            and control["labels"] == ["g3", "g2", "g1"]
            and record["labels"] == ["g1", "g2", "g3"]
            and all(cases[k]["sha256"] == v for k, v in record["parents"].items())):
        raise ValueError("inconsistent source, label order or parent hash")

    def damping(key):
        return [-m[1] for m in reversed(cases[key]["modes"])]

    def delta(left, right):
        return [math.log(a/b) for a, b in zip(left, right, strict=True)]

    x, y, z = delta(damping("high"), damping("low"))
    b = (x-z)/(y-z)
    weights = [1., -b, b-1.]
    for u, v in zip(weights, record["weights"], strict=True):
        check(u, v)

    def contrast(left, right):
        return math.fsum(a*b for a, b in zip(weights, delta(left, right), strict=True))

    for key, row in record["values"].items():
        ref = "transfer" if key.startswith("transfer") else "fine"
        check(contrast(damping(key), damping(ref)), row["full"])
    one = [-m["control_hz"][1] for m in reversed(control["controls"]["fine"]["shifts"])]
    matched = abs(contrast(damping("fine"), one))
    check(matched, record["two_minus_one"])
    # The public Cowling record contains the full-rate values and the
    # extrema of the 16 pairings. All four GR pairs can be rebuilt here.
    cow = record["values"]
    ends = ("minimum", "maximum")
    null_c = max(abs(cow[k][a]) for k in record["join_only"] for a in ends)
    alt_c = min(cow[k]["minimum"] for k in record["mobility_changed"])
    check(null_c, record["max_null_magnitude"])
    check(alt_c, record["min_alternative"])
    pool = {}
    for key, row in gr["values"].items():
        pool[key] = [contrast(x, y) for x in row["decays_s_inv"] for y in gr["base_decays_s_inv"]]
        if len(pool[key]) != 4:
            raise ValueError("need both half and full rates")
        check(min(pool[key]), row["minimum"])
        check(max(pool[key]), row["maximum"])
        check(pool[key][-1], row["full"])
    null_g = max(map(abs, pool["inner"] + pool["outer"]))
    alt_g = min(pool["midway"] + pool["crossed2"])
    if not 0 < matched < min(null_c, null_g) <= max(null_c, null_g) < min(alt_c, alt_g):
        raise ValueError("sampled scale hierarchy failed")
    return matched, null_c, null_g, alt_c, alt_g


def figure(values):
    # Fixed positions and standard SVG elements keep the chart portable.
    body = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 920 380" role="img">',
            '<title>Three-mode damping contrast on the sampled SFHo models</title>',
            '<desc>Both changed ramps exceed the control maxima. The two versus one '
            'comparison lies below both maxima.</desc>',
            '<rect width="920" height="380" fill="white"/>',
            '<g font-family="DejaVu Sans, sans-serif" fill="#152c43" font-size="15">',
            '<text x="23" y="36" font-size="22" font-weight="bold">Three-mode damping contrast</text>',
            '<text x="23" y="62">Absolute N on a logarithmic scale, dimensionless</text>']
    for exponent in range(-6, 0):
        x = 310 + (exponent+6)*94
        body.append(f'<path d="M{x} 85v213" stroke="#d0dae3"/>')
        body.append(f'<text x="{x}" y="321" text-anchor="middle">1e{exponent}</text>')
    rows = ("Cowling, two vs matched one", "Cowling, control maximum",
            "Full GR, control maximum", "Cowling, changed minimum", "Full GR, changed minimum")
    for i, (name, val) in enumerate(zip(rows, values, strict=True)):
        x = 310 + (math.log10(val)+6)*94
        y = 103 + i*44
        color = ("#71448a", "#486281", "#486281", "#007365", "#007365")[i]
        body.append(f'<text x="23" y="{y+5}">{name}</text>')
        body.append(f'<path d="M310 {y}H{x:.3f}" stroke="{color}" stroke-width="2"/>')
        body.append(f'<circle cx="{x:.3f}" cy="{y}" r="6" fill="{color}"/>')
        body.append(f'<text x="892" y="{y+5}" text-anchor="end" fill="{color}">{val:.3g}</text>')
    body.append('<text x="23" y="359" font-size="14">Changed ramp ends at 0.205 instead of '
                '0.220 fm⁻³. Extrema refer to sampled model pairs.</text></g></svg>')
    return "\n".join(body)+"\n"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    values = measurements()
    with args.output.open("x", encoding="utf-8") as f:
        f.write(figure(values))
    print(values)
