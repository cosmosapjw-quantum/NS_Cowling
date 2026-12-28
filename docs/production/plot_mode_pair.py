"""Render the checked mode-pair records with only the standard library."""
import argparse
import json
import math
from pathlib import Path


def render(record):
    if record["status"] != "LOCAL_RECORDS_CHECKED":
        raise ValueError("unchecked data")
    coeff = record["coefficients"]
    ratios = record["log_decay_ratios"]
    out = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 920 576" role="img">',
           '<title>Rate profiles and relative differences of five Cowling decay rates</title>',
           '<desc>Two rate laws differ in the inner core. The lowest three radial orders '
           'nearly coincide. Orders four and five separate the pair.</desc>',
           '<rect width="920" height="576" fill="#ffffff"/>',
           '<g font-family="DejaVu Sans, sans-serif" font-size="15" fill="#15324b">']
    def text(x, y, label, extra=""):
        out.append(f'<text x="{x}" y="{y}" {extra}>{label}</text>')

    def line(x, y, u, v):
        out.append(f'<path d="M{x} {y}L{u} {v}" stroke="#d7dfe6"/>')

    title = 'font-size="19" font-weight="bold"'
    middle = 'text-anchor="middle"'
    text(20, 31, "A    Common multiplier of both local reaction rates", title)
    text(632, 31, "Plus", 'fill="#007866"')
    text(714, 31, "Minus", 'fill="#b03d24"')
    for i in range(-2, 3):
        y = 146-41*i
        line(100, y, 860, y)
        text(82, y+5, f"{1+i/10:.1f}", 'text-anchor="end"')
    for i in range(9):
        x = 100+95*i
        line(x, 64, x, 228)
        if i % 2 == 0:
            text(x, 250, f"{.16+i*.39/8:.4f}", middle)
    for sign, color in [(1, "#007866"), (-1, "#b03d24")]:
        points = []
        for i, c in enumerate(coeff):
            for k in range(41):
                x = 100+95*(i+k/40)
                y = 146-410*sign*c*math.sin(math.pi*k/40)**2
                points.append(f"{x:.2f},{y:.2f}")
        out.append(f'<polyline points="{" ".join(points)}" stroke="{color}" '
                   'stroke-width="2.5" fill="none"/>')
    text(480, 274, "Baryon density (fm⁻³)", middle)
    text(20, 315, "B    Absolute log ratio of the two decay rates", title)
    for i, key in enumerate(("fine", "material")):
        color = ("#253f66", "#b76b00")[i]
        text(542+180*i, 315, ("1,025 points", "2,049 points")[i], f'fill="{color}"')
    for i in range(11):
        x = 103+73*i
        line(x, 340, x, 508)
        if i % 2 == 0:
            text(x, 530, f"1e{i-11}", middle)
    for j in range(5):
        y = 358+34*j
        text(40, y+5, f"g{j+1}", middle)
        line(103, y, 833, y)
        for i, key in enumerate(("fine", "material")):
            x = 103+73*(11+math.log10(abs(ratios[key][j])))
            if not 103 <= x <= 833:
                raise ValueError("contrast outside plot")
            if not i:
                out.append(f'<circle cx="{x:.2f}" cy="{y-4}" r="4" fill="#253f66"/>')
            else:
                out.append(f'<rect x="{x-4:.2f}" y="{y}" width="8" height="8" fill="#b76b00"/>')
    text(480, 560, "g1–g3 set the coefficients. g4 and g5 were withheld.", middle)
    out.append("</g></svg>")
    return "\n".join(out)+"\n"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("audit", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    svg = render(json.loads(args.audit.read_bytes()))
    with args.output.open("x", encoding="utf-8") as f:
        f.write(svg)
