#!/usr/bin/env python3
"""High precision replay using independent primitive and endpoint inversions."""
from __future__ import annotations

import argparse
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from pathlib import Path
import sys
import tempfile

from benchmark_causal_moment import ROOT, digest, dump, require, sources
from check_causal_moment import conformal, dec, endpoint_speed, primitive, profile
from compare_matching_stars import PAIRS

sys.path.insert(0, str(ROOT / "python_frontend"))
from compose_eos import EOSData, match_crust_core, read_compose, write_compose


def exact_cases():
    examples = []
    for n, work, s, expected in [
        (4, F(7, 3), F(1, 2), "unique"),
        (4, F(7, 3), F(1, 3), "unattained"),
        (6, F(7, 3), F(1, 3), "unattained"),
        (6, F(7, 2), F(1, 3), "unattained"),
        (6, F(35, 12), F(1, 2), "many"),
    ]:
        cap = F(1, 2)
        r = 1+1/cap
        lower, upper = (2**int(r)-1)/r, 2*n*(1-F(1, 2**int(r)))/r
        require(lower <= work <= upper and (s == cap or work in (lower, upper)), "sharp bound")
        if lower < work < upper:
            mode = "many"
            for width in (F(1, 4), F(1, 3)):
                u = [F(0), F(1, 2)-width, F(1, 2), F(1, 2)+width, F(1)]
                require(primitive(u, [0, 0, 1/width, 0, 0], F(1)) == (1, F(1, 2)), "tent")
        else:
            mode = "unique" if lower == upper and s == cap else "unattained"
        require(mode == expected, "equality classification")
        examples.append(dict(n2=n, work=str(work), endpoints=str(s), outcome=mode))
    return examples


def independent_floor(n1, n2, m1, m2, s1, s2, dp):
    # Evaluate powers directly at 70-digit precision, without binary64 log1p.
    lo, hi = max((m2/m1).ln()/(n2/n1).ln(), s1, s2), D(1)
    for _ in range(180):
        mid = (lo+hi)/2
        r = 1+1/mid
        power = (m2/m1)**r
        if n1*m1*(power-1)/r <= dp <= n2*m2*(1-1/power)/r:
            hi = mid
        else:
            lo = mid
    return lo


def check(cr, co, bounds):
    records = []
    frozen = None
    for count in (8, 20, 40, 80, 160):
        table, info = match_crust_core(cr, co, method="capped_moment", n_bridge=count,
                                       density_window_fm3=bounds, require_causal_cells=True,
                                       drop_composition=True)
        i, j = info["i1"], info["i2"]
        raw = info["native_report"]
        receipt = raw["moment_profile"]
        key = i, j, receipt
        if frozen is None:
            frozen = key
        require(key == frozen and not info["diagnostic_only"], "selection, profile or verifier")
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"compose"
            write_compose(path, table)
            read = read_compose(path)
        for k in ("nb", "Q1", "Q2", "Q3", "Q4", "Q5", "Q6", "Q7", "Iphase"):
            require((getattr(read, k) == getattr(table, k)).all(), ("round trip", k))
        n1, n2 = dec(cr.nb[i]), dec(co.nb[j])
        m1, m2 = dec(cr.F[i]+cr.Q1[i]), dec(co.F[j]+co.Q1[j])
        p1, p2 = dec(cr.p[i]), dec(co.p[j])
        s1, s2 = dec(endpoint_speed(cr, i, "left")), dec(endpoint_speed(co, j, "right"))
        floor = independent_floor(n1, n2, m1, m2, s1, s2, p2-p1)
        cap = min(D("1.01")*floor, (1+floor)/2)
        require(abs(floor-dec(receipt["peak_floor"])) < D("2e-12") and
                abs(cap-dec(receipt["peak_cap"])) < D("2e-12"), "cap reconstruction")
        a = 1/cap
        length = m1*((m2/m1)**(1+a)-1)/(1+a)
        q2 = n2/(m2/m1)**a
        delta = q2-n1
        frac = ((p2-p1)/length-n1)/delta
        x, g = profile(frac, length*n1*(1/s1-a)/(delta*m1),
                       length*q2*(1/s2-a)/(delta*m2*(m2/m1)**a))
        require(len(x) == len(receipt["u"]), "shape branch")
        shape_error = max(abs(t-dec(v))/max(D(1), abs(t)) for t, v in
                          zip(x+g, receipt["u"]+receipt["g"], strict=True))
        errs, coordinates = [], []
        mu = read.mub if read.Il else read.mub + read.charge_fraction_grid*read.muq
        for k in range(i, i+count+2):
            m, n, p, eps = map(dec, (mu[k], read.nb[k], read.p[k], read.eps[k]))
            u = m1*((m/m1)**(1+a)-1)/((1+a)*length)
            coordinates.append(u)
            y, area = primitive(x, g, u)
            errs.append((abs((m/m1)**a*(n1+delta*y)/n-1),
                         abs((p1+length*(n1*u+delta*area))/p-1), abs((m*n-p)/eps-1)))
        pin = max(min(abs(t-u) for u in coordinates) for t in x)
        en, ep, ee = map(max, zip(*errs))
        require(max(en, ep, ee, pin, shape_error) < D("2e-9"), (i, j, count, en, ep, ee, pin, shape_error))
        records.append(dict(interior=count, n_rel=float(en), P_rel=float(ep), euler_rel=float(ee),
                            rate_and_knots_error=float(shape_error), breakpoint_abs=float(pin)))
    return dict(indices=[i, j], peak_floor=float(floor), peak_cap=float(cap), grids=records)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists() or args.output.is_symlink():
        parser.error("require fresh output")
    groups, _ = sources()
    inputs = {v.name: v.path for group in groups.values() for v in group}
    with localcontext() as ctx:
        ctx.prec = 70
        records = {"conformal": check(conformal(890., 960.), conformal(1060., 1120.), None)}
        for c, o in PAIRS:
            records[c+" / "+o] = check(*(EOSData.from_internal_directory(inputs[k],
                source_dir=str(inputs[k])) for k in (c, o)), (.04, .12))
    dump(args.output, dict(precision=70, script_sha256=digest(Path(__file__)),
                          equality_examples=exact_cases(), profiles=records))


if __name__ == "__main__":
    main()
