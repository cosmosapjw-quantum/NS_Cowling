"""Single preselected midpoint to resolve the coarse final ancestry assignment."""
import json
from pathlib import Path
import numpy as np
from scipy.optimize import linear_sum_assignment
from compose_modes.superfluid_coupled import CoreMaterial, CoupledCore, kr3_background

d=Path(__file__).parent
j=json.loads((d/"result.json").read_text())
prior=np.load(d/"profiles.npz")["weighted_unit_fields"]
b=CoupledCore(kr3_background(),CoreMaterial(.04,j["decoupled_crossing_sound"]*1.015),steps=96)
mid=[]
rows=[]
for seed in [.1124-.00005j,.1141-.000001j]:
    r,regions=b.mode(seed,profile=True)
    rows.append(r)
    vectors=[]
    for xx,y in regions:
        dx=np.abs(np.diff(xx))
        mass=np.r_[dx[0],dx[:-1]+dx[1:],dx[-1]]/2
        vectors.append((np.sqrt(mass)[:,None]*y).ravel())
    v=np.concatenate(vectors)
    mid.append(v/np.linalg.norm(v))
pairs=[]
for a,c in [(prior[2:4],mid),(mid,prior[4:6])]:
    ov=np.abs(np.array(a).conj()@np.array(c).T)
    left,right=linear_sum_assignment(-ov)
    pairs.append(dict(right=right.tolist(),absolute_overlaps=ov.tolist(),
                      ordered_minus_swapped=float(ov[0,0]+ov[1,1]-ov[0,1]-ov[1,0])))
assert len(rows)==2 and rows[1]["k"][0]-rows[0]["k"][0]>1.e-5 and all(r["root_success"] for r in rows)
result=dict(factor=1.015,rows=rows,pairs=pairs,steps=96,
            work=dict(frequency_calls=b.frequency_calls,RK4_block_stages=b.stages,
            operator_matrix_constructions=b.operator_builds,exterior_evaluations=b.match.ext.evaluations,
            background_rhs=b.star.nfev))
np.savez_compressed(d/"midpoint_profiles.npz",weighted_unit_fields=np.asarray(mid))
(d/"midpoint.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
print(json.dumps(result))
