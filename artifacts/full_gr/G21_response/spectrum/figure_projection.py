"""Project LFA Fig.7 fluid centerlines on the physical conserved-current space."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys
import tarfile

import numpy as np
from scipy.linalg import solve

from variational import HERE, Problem

sys.path.insert(0,str(HERE.parent/"profile"))
from invert_vorticity import AXIAL, TAR_SHA, read_panel


def diagnostics(p,arr,base,physical):
    # Columns of B have the quadrature-weighted bare-fluid inner product.
    # Figure 7 supplies 3 axial and 2 polar harmonics. Truncate the other
    # harmonics to zero here and measure the effect of this on a known mode.
    B = p.shapes(np.eye(len(p.I)))
    arr = arr/np.linalg.norm(arr)
    y = B.T @ arr
    M = p.I+p.correction
    k = float(y@p.K@y/(y@M@y))
    sym = np.sqrt((y@M@y)*(physical@M@physical))
    overlap = abs(float((y@M@physical)/sym))
    def res(freq):
        r = p.K@y-freq*M@y
        return float(np.sqrt((r@solve(M,r,assume_a="pos"))/(y@M@y)))
    return dict(projected_rayleigh=k,discarded_bare_norm=float(np.linalg.norm(B@y-arr)),
                overlap_with_physical_M=overlap,weak_defect_at_rayleigh=res(k),
                weak_defect_at_published=res(.4313),weak_defect_at_physical=res(base))


def run(archive):
    if sha256(archive.read_bytes()).hexdigest()!=TAR_SHA:
        raise ValueError("source archive identity")
    keys = {k:v for k,v in AXIAL.items() if k[0]!="h"}
    keys["U6"] = (8,2,-.5,1.,10)
    out = []
    with tarfile.open(archive,"r:*") as source:
        for L,n in [(6,10),(12,9),(18,12)]:
            p = Problem(.15,L,n)
            val,ev,_ = p.solve()
            i=np.argmin(abs(val-.43319))
            control=p.shapes(ev[:,i:i+1]).ravel()
            for j,(kind,l) in enumerate(p.profiles):
                if kind+str(l) not in keys:
                    control[j*len(p.x):(j+1)*len(p.x)]=0
            rows = []
            for nominal in [False,True]:
                fields,_=read_panel(source,"b",keys,p.x,nominal)
                data = []
                for kind,l in p.profiles:
                    coeff = p.B if kind=="W" else l*(l+1)
                    f=fields.get(kind+str(l),np.zeros_like(p.x))
                    data.extend(np.sqrt(p.weight*coeff)*f)
                rows.append(dict(nominal_abscissae=nominal,**diagnostics(p,np.array(data),val[i],ev[:,i])))
            out.append(dict(lmax=L,radial_basis=n,physical_kappa=val[i],source=rows,
                            matched_truncated_control=diagnostics(p,control,val[i],ev[:,i])))
    return dict(source_sha256=TAR_SHA,source_version="gr-qc/0210102v1",
                C=.15,published=.4313,modes=out)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    args.output.write_text(json.dumps(run(args.archive),indent=2,allow_nan=False)+"\n")
