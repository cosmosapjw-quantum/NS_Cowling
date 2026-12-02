"""Apply the predeclared error diagnostics only after the blind solves.

Source systematics are distinct scenarios. A numerical screen here concerns
each reported term; none provides a uniform bound on missing microphysics.
"""
import json
from pathlib import Path


def main():
    d=Path(__file__).parent
    nominal=json.loads((d/"table_modes.json").read_text())["cases"]
    radius=json.loads((d/"table_radius.json").read_text())["cases"]
    edges=json.loads((d/"table_edges.json").read_text())["cases"]
    targets=((.8309,1.6137,2.3166),(.8008,1.5794,2.2203),(.7088,1.1220,1.6364))
    alternate=((.8311,1.6142,2.3174),(.8011,1.5799,2.2211),(.7090,1.1224,1.6370))
    rows=[]
    for j,T in enumerate((0,31600000,60000000)):
        bymesh={r["cells"]:r["k"] for r in nominal if r["T"]==T}
        for i in range(3):
            k=bymesh[256][i]
            target=targets[j][i]
            # Fixed-positive-domain min-max: if all h values vary by a
            # factor a, all positive frequencies change by sqrt(a), since
            # both the gradient and angular stiffness depend linearly on h.
            mesh=abs(k-bymesh[128][i])
            ydec=1.49945
            stroke=k*(10**(.01/(2*ydec))-1)
            digit=k*(10**(.00005/(2*ydec))-1)
            r=radius[j]["k"][i]
            edge=edges[j]["k"][i]
            # Score the original nominal mesh+source digitisation, not
            # an a posteriori threshold adjusted to the worst discrepancy.
            rows.append(dict(T=T,mode=f"sf{i}",nominal=k,TableI=target,ref42=alternate[j][i],
                             delta=k-target,relative_to_TableI=k/target-1,delta_ref42=k-alternate[j][i],
                             mesh128_256=mesh,digitization_k=digit,half_printed_digit=.00005,
                             within_mesh_digit_round=abs(k-target)<=mesh+digit+.00005,
                             stroke_sensitivity_k=stroke,alternative_radius=r,alternative_radius_edge=edge,
                             central_lapse_sensitivity_k=k*(2.718281828459045**(.000335/2)-1)))
    (d/"table_score.json").write_text(json.dumps(rows,indent=2,allow_nan=False)+"\n")
    for r in rows:
        print(r["T"],r["mode"],r["delta"],r["mesh128_256"],r["within_mesh_digit_round"])


if __name__=="__main__":
    main()
