"""Render the audited finite contrasts on the 2049-point material grid."""
import argparse
import json
import math
from pathlib import Path


def render(report):
    if report["status"] != "LOCAL_THREE_STAR_TEST" or report["contour_poles"] != 110:
        raise ValueError("expected the audited three-star study")
    out = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 990 568" role="img">',
           '<title>Transfer of the same radial law to three stars</title>',
           '<desc>The original pair and the two-star fit both miss the one ppm target '
           'at the intermediate density. The three-star fit passes on all three stars, '
           'while g5 still differs by 124 to 523 ppm.</desc>',
           '<rect width="990" height="568" fill="#fff"/>',
           '<g font-family="DejaVu Sans,sans-serif" fill="#182e44">']

    def text(x, y, s, size=14, anchor="start", color="#182e44", bold=False):
        weight = "bold" if bold else "normal"
        out.append(f'<text x="{x}" y="{y}" font-size="{size}" text-anchor="{anchor}" '
                   f'fill="{color}" font-weight="{weight}">{s}</text>')

    def line(x, y, a, b, color="#dce4eb", width=1):
        out.append(f'<path d="M{x} {y} L{a} {b}" stroke="{color}" stroke-width="{width}"/>')

    text(23, 31, "Does one reaction law fit all three stars?", 22, bold=True)
    text(23, 56, "Finite GR solutions on the refined grid  •  Changes relative to the minus profile, in ppm")
    text(24, 94, "Fit", bold=True)
    text(115, 94, "n_c (fm⁻³)", bold=True)
    text(218, 94, "Largest absolute g1–g4 shift", bold=True)
    text(642, 94, "g5 decay shift", bold=True)
    for left, right, low in ((218, 498, -1), (642, 878, 2)):
        for power in range(low, 6):
            x = left+(power-low)*(right-left)/(5-low)
            line(x, 136, x, 491)
            text(x, 125, f"{10.**power:g}", 12, "middle")
    xcut = 218+280/6
    line(xcut, 135, xcut, 491, "#234255", 1.8)
    for group, (key, name) in enumerate((("original", "A"), ("AB", "A + B"), ("ABC", "A + B + C"))):
        y0 = 155+124*group
        text(24, y0+40, name, bold=True)
        for j, (star, density) in enumerate((("A", ".550"), ("C", ".525"), ("B", ".500"))):
            row = report["results"][star]["fine"][key]
            y = y0+36*j
            text(115, y+5, f"{star}  0{density}")
            lower = 1e6*max(row["max_lower"])
            fifth = 1e6*row["g5"]
            x = 218+(math.log10(lower)+1)*280/6
            v = 642+(math.log10(abs(fifth))-2)*236/3
            color = "#007064" if row["agrees"] else "#a43b1d"
            line(218, y, x, y, color, 2)
            line(642, y, v, y, "#285a9d", 2)
            out.append(f'<circle cx="{x}" cy="{y}" r="5" fill="{color}"/>')
            out.append(f'<rect x="{v-4}" y="{y-4}" width="8" height="8" fill="#285a9d"/>')
            text(596, y+5, f"{lower:,.3f}", 14, "end", color, True)
            text(970, y+5, f"{fifth:+,.2f}", 14, "end", "#285a9d", True)
        if group < 2:
            line(20, y0+98, 970, y0+98)
    text(24, 520, "Left   Maximum over four real frequencies and four decay rates. The vertical line marks 1 ppm.")
    text(24, 545, "Right   Positions show absolute size on a log scale. Signed values retain the reversal at the lowest density.")
    return "\n".join([*out, "</g></svg>", ""])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    svg = render(json.loads(args.source.read_text(encoding="utf-8")))
    with args.output.open("x", encoding="utf-8") as stream:
        stream.write(svg)
