import sys,time,json
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import coupled_path as c
from compose_eos.rkte_helmholtz_fast import FastHelmholtzEOS
c.EOS=FastHelmholtzEOS(c.ROWS,c.RAW,degree=9)
# Run isolated case directories, preserving independent Python baseline.
N,K,O,p=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),float(sys.argv[4])
tag=f'v2_N{N}_K{K}_O{O}_P{p:+g}'
import os
path=Path(tag);path.mkdir(exist_ok=False);os.chdir(path)
for n in ['reaction_source.npz']:
 Path(n).symlink_to(Path('..')/n)
t=time.perf_counter()
with ProcessPoolExecutor(max_workers=4) as pool:c.run(N,K,O,pool,p,refine=False)
Path('timing.json').write_text(json.dumps({'wall_seconds':time.perf_counter()-t,'scope':'same physical case; no comparison without matched workload'}))
print('COMPLETE',tag,time.perf_counter()-t,flush=True)
