import json,time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from transport_campaign import run
if __name__=='__main__':
    out=[];start=time.perf_counter()
    with ProcessPoolExecutor(max_workers=8) as pool:
        # matched energy/radial refinements. Only the muon star is refined.
        for N,O,EO in [(16,4,8),(32,4,8),(64,4,8),(32,6,8)]:
            r=run('npemu_129',N,O,EO,pool);out.append(r)
            Path('transport_refined.json').write_text(json.dumps(out,indent=2))
    print('RUNTIME',time.perf_counter()-start,flush=True)
