"""Numerical compatibility of the same frozen representative requests on this wheel."""
import json
from pathlib import Path
import sys

import numpy as np
from compose_modes.api import execute_case
from compose_modes.provenance import ensure_build

root,cache,out=map(Path,sys.argv[1:])
prev=root/'artifacts/full_gr/followup_20261202'
old=json.loads((prev/'g19_admission/prior_installed.json').read_text())
h8=json.loads((prev/'g19_radial/installed.json').read_text())
build=ensure_build(cache)
rows=[]
for c,r in [*zip(old['config']['cases'],old['results'],strict=True),(h8['case'],h8['result'])]:
    z=execute_case(c,build if c['accuracy']['backend']=='fortran_native' else None).as_dict()
    assert z["execution"]["status"]==r["execution"]["status"]=="COMPLETED", (c["case_id"],r["case_id"] if "case_id" in r else "",z["execution"])
    assert [(v['status'],v['count']) for v in z['regions']]==[(v['status'],v['count']) for v in r['regions']]
    for a,b in zip(z['modes'],r['modes'],strict=True):
        assert a['root_status']==b['root_status'] and a['rate_status']==b['rate_status']
        for key in ('real','imag'):
            if b['omega'][key] is None: assert a['omega'][key] is None
            else: np.testing.assert_allclose(a['omega'][key],b['omega'][key],atol=1e-6,rtol=1e-9)
    rows.append(dict(id=c['case_id'],source=z['provenance']['source']['code_sha256'],
                     modes=[v['omega'] for v in z['modes']],execution=z['execution'],
                     regions=[(v['status'],v['count']) for v in z['regions']]))
out.write_text(json.dumps(rows,indent=2)+'\n')
print('Previous requests matched:',len(rows))
