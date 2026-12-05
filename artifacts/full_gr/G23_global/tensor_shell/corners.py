"""Corner compatibility of the six tangential trace plus Lorenz rows."""
import argparse
import json
from pathlib import Path

import numpy as np
from shell import X, THETA, W, M, drive, load_packet
from tensor_action import (coordinate_metric, frame_matrix, jets, geometry,
                           reduce_einstein, trace_reverse)


def main(packets, output):
    bg=load_packet(packets,"id_BU8_401")
    rows=[]
    for family in ("flat","star","kerr","schwarzschild"):
        fn=lambda x,t:coordinate_metric(bg,x,t,family)
        tf=lambda x,t:trace_reverse(fn(x,t),drive(x,t))
        for x in X:
            for theta in THETA:
                for step in (.024,.012,.006):
                    g=jets(fn,x,theta,step)
                    geom=geometry(g)
                    p=jets(tf,x,theta,step,W,M)
                    z=reduce_einstein(g,p,geom)["Z"]
                    frame=frame_matrix(bg,x,theta,family)
                    orthonormal=frame@z
                    # For b=t,phi both meridional derivative entries are
                    # determined tangentially by the perpendicular face.
                    tang=np.array([orthonormal[0],orthonormal[3]])
                    rows.append(dict(family=family,x=x,theta=theta,step=step,
                        forced_gauge_tphi_real=tang.real.tolist(),
                        forced_gauge_tphi_imag=tang.imag.tolist(),
                        forced_gauge_tphi_norm=float(np.linalg.norm(tang)),
                        field_norm=float(np.linalg.norm(frame@p[0]@frame.T))))
    output.write_text(json.dumps(dict(schema="G23.corner_trace_compatibility.v1",
        scope="necessary C1 corner condition for mixed tangential Dirichlet + Lorenz Z=0 on adjacent faces",
        rows=rows),indent=2,allow_nan=False)+"\n")
    for family in ("flat","star","kerr","schwarzschild"):
        vals=[r["forced_gauge_tphi_norm"]/r["field_norm"] for r in rows
              if r["family"]==family and r["step"]==.006]
        print(family,min(vals),max(vals),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("packets",type=Path);p.add_argument("output",type=Path)
    a=p.parse_args();main(a.packets,a.output)
