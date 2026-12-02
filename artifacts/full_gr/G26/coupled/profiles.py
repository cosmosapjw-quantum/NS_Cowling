"""Replay six archived crossing roots at independent propagation resolution."""
import json
from pathlib import Path
import numpy as np
from scipy.optimize import linear_sum_assignment
from compose_modes.superfluid_coupled import CoreMaterial, CoupledCore, kr3_background

d=Path(__file__).parent
record=json.loads((d/"result.json").read_text())
rows=[r for r in record["cases"] if r["label"]=="crossing"]
star=kr3_background()
runs=[]
rows_out=[]
fields=[]
for i,row in enumerate(rows):
    if i%2==0:
        b=CoupledCore(star,CoreMaterial(row["slope"],row["sound"]),steps=96)
        runs.append(b)
    k=complex(*row["k"])
    char,waves=b.character(k,*b.frames(k),profile=True)
    v=[]
    for xx,y in waves:
        dd=np.abs(np.diff(xx))
        mass=np.r_[dd[0],dd[:-1]+dd[1:],dd[-1]]/2.
        v.append((np.sqrt(mass)[:,None]*y).ravel())
    v=np.concatenate(v)
    fields.append(v/np.linalg.norm(v))
    rows_out.append(dict(case=i,k=row["k"],sound=row["sound"],relative_energy=char["relative_energy"],
                         off_mesh_matrix_residual=char["matrix_residual"],
                         relative_flux_defect=char["relative_flux_defect"]))
pairs=[]
for i in (0,2):
    overlap=np.abs(np.array(fields[i:i+2]).conj()@np.array(fields[i+2:i+4]).T)
    left,right=linear_sum_assignment(-overlap)
    pairs.append(dict(left=left.tolist(),right=right.tolist(),absolute_overlaps=overlap.tolist()))
out=dict(rows=rows_out,pairs=pairs,steps=96,fields_order=["Wb","sqrt(6)Vb","sqrt(y)Ws","sqrt(6y)Vs"],
         work=dict(frequency_calls=sum(b.frequency_calls for b in runs),
                RK4_block_stages=sum(b.stages for b in runs),operator_matrix_constructions=sum(b.operator_builds for b in runs),
                exterior_evaluations=sum(b.match.ext.evaluations for b in runs),background_rhs=star.nfev))
(d/"profiles.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
np.savez_compressed(d/"profiles.npz",weighted_unit_fields=np.asarray(fields),
                    core_x=np.array([q[1][0] for q in runs[0].points[0]]),
                    envelope_x=np.array([q[1][0] for q in runs[0].points[1]]))
print(json.dumps(out))
