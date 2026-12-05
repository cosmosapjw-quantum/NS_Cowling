"""Read the frozen native zero-sector request and check its global polar fields."""
import json
import sys
from pathlib import Path

import numpy as np
from compose_modes.api import execute_case, prepare
from compose_modes.provenance import ensure_build
from compose_modes.stationary_currents import current_graph

repo, builddir, out = map(Path,sys.argv[1:])
request=json.loads((repo/'specs/full_gr/spherical_release_matrix.json').read_text())['restart']['initial']
build=ensure_build(builddir)
result=execute_case(request,build).as_dict()
graph=result['zero_subspaces'][0]['global_current_graph']
bg=prepare(request['background'],request['accuracy'],build)
# Check the independent mixed tr,t-angular form by finite-differencing
# e^(nu-lambda) H1 in r. Compare with the directly assembled velocity.
x=np.array(graph['samples'])
def metric_flux(points):
    h=np.array(current_graph(bg,2,points)['H1'])
    q=[bg.state_at_radius(float(t*bg.radius_km)) for t in points]
    return h*np.exp([s.Phi-s.Lambda for s in q])[:,None]
q=[bg.state_at_radius(float(t*bg.radius_km)) for t in x]
matter=np.array([16*np.pi*(p.epsilon+p.pressure)*np.exp(p.Lambda+p.Phi) for p in q])[:,None]*graph['V']
errors=[]
for h in [.002,.001,.0005]:
    deriv=(metric_flux(x+h)-metric_flux(x-h))/(2*h*bg.radius_km)
    errors.append((np.linalg.norm(deriv+matter,axis=0)/np.linalg.norm(matter,axis=0)).tolist())
W=np.array(graph['W']); rank=np.linalg.matrix_rank(W)
assert rank==6 and max(errors[-1])<.001 and max(errors[-1])<.12*max(errors[0])
out.write_text(json.dumps(dict(public_result=result,normalized_momentum_residuals=errors,
    independent_current_rank=int(rank),derivative_steps=[.002,.001,.0005]),indent=2)+'\n')
print(rank,max(errors[0]),max(errors[-1]),result['execution'])
