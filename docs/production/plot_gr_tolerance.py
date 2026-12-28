"""Log-log comparison of three finite-dimensional GR sensitivity problems."""
import argparse
import json
import math
from pathlib import Path


def render(data):
    curve = data["linear"]
    if curve["status"] != "LINEARIZED_ONLY" or curve["amplitude"] != .05:
        raise ValueError("unexpected design")
    parts = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 880 505" role="img">',
             '<title>Effect of the frequency tolerance on the g5 decay contrast</title>',
             '<desc>Fixed budget and g1 to g4 decays. The maximum linear g5 split '
             'increases with the allowed real frequency change. The 8-shell case '
             'starts far below the other two. All three level off near two percent.</desc>',
             '<rect width="880" height="505" fill="white"/>',
             '<g font-family="DejaVu Sans,sans-serif" font-size="14" fill="#172f42">']

    def text(x, y, value, anchor="middle", style=""):
        parts.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" {style}>{value}</text>')

    def xcoord(x):
        return 100+80*(math.log10(x)+14)

    def ycoord(y):
        return 422-46*(math.log10(y)+8)

    def line(x, y, x1, y1):
        parts.append(f'<path d="M{x} {y}L{x1} {y1}" stroke="#d6dfe5"/>')

    text(34, 32, "How tightly must g1–g4 frequencies be fixed?", "start",
         'font-size="21" font-weight="bold"')
    text(34, 58, "Maximum linear g5 log decay split at fixed budget and g1–g4 decay rates", "start")
    trans = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
    for power in range(-8, 0):
        y = ycoord(10.**power)
        line(100, y, 820, y)
        text(84, y+5, "10"+str(power).translate(trans), "end")
    for power in range(-14, -4):
        x = xcoord(10.**power)
        line(x, 100, x, 422)
        text(x, 447, "10"+str(power).translate(trans))
    text(460, 484, "Allowed fractional frequency split per lower mode")
    for count, color, dash, pos in [("8", "#954718", "3 5", 100),
                                  ("12", "#236492", "10 4", 266),
                                  ("16", "#00664a", "none", 432)]:
        coords = [(xcoord(r["limit"]), ycoord(r["split"])) for r in curve["rows"][count]["curve"]]
        points = " ".join(f"{x:.3f},{v:.3f}" for x, v in coords)
        parts.append(f'<polyline points="{points}" stroke="{color}" stroke-width="2.8" '
                     f'stroke-dasharray="{dash}" fill="none"/>')
        for x, v in coords:
            parts.append(f'<circle cx="{x:.3f}" cy="{v:.3f}" r="3.4" fill="{color}"/>')
        parts.append(f'<path d="M{pos} 80h40" stroke-width="3" stroke="{color}" '
                     f'stroke-dasharray="{dash}"/>')
        text(pos+52, 85, count+" shells", "start", f'style="fill:{color}" font-weight="bold"')
    return "\n".join([*parts, "</g></svg>", ""])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("endpoint", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    svg = render(json.loads(args.endpoint.read_text(encoding="utf-8")))
    with args.output.open("x", encoding="utf-8") as stream:
        stream.write(svg)
