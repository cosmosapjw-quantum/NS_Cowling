"""Physical masses sensitivity and an independent analytic constant-coefficient root check."""
import argparse
import json
from pathlib import Path
from unittest.mock import patch

import numpy as np
from scipy.optimize import brentq
from scipy.special import spherical_jn

from replay import primary, spectrum


M_NEUTRON = 939.56542052
M_PROTON = 938.27208816
M_ELECTRON = .51099895


def npe_eos(n):
    u = n/.16
    symmetry = 32*u**.6
    def equilibrium(x):
        pf = primary.HBC*(3*np.pi**2*n*x)**(1/3)
        return M_NEUTRON-M_PROTON + 4*symmetry*(1-2*x) - np.hypot(pf,M_ELECTRON)

    x = brentq(equilibrium, 1.e-12, .499)
    g = (3*np.pi**2*n*x)**(1/3)*primary.HBC/M_ELECTRON
    a = np.hypot(1.,g)
    # Zero-temperature spin-degenerate Fermi gas including electron rest mass.
    elec_energy = M_ELECTRON**4/(8*np.pi**2*primary.HBC**3)*(g*a*(2*g*g+1)-np.arcsinh(g))
    electron_chem = M_ELECTRON*a
    elec_p = n*x*electron_chem-elec_energy
    e0 = 15.8*u*(u-2.2)/(1+.2*u)
    de = 15.8*((2*u-2.2)*(1+.2*u)-.2*u*(u-2.2))/(1+.2*u)**2
    eps = n*(M_NEUTRON*(1-x)+M_PROTON*x+e0+symmetry*(1-2*x)**2)+elec_energy
    p = n*(u*de+.6*symmetry*(1-2*x)**2)+elec_p
    minus_B = 8*symmetry/n + (M_ELECTRON*g)**2/(3*n*x*electron_chem)
    return eps,p,minus_B,(eps+p)/n


def main():
    p = argparse.ArgumentParser()
    p.add_argument("ref",type=Path)
    p.add_argument("out",type=Path)
    a = p.parse_args()
    closed = [brentq(lambda z:spherical_jn(2,z,derivative=True),lo,hi)
              for lo,hi in [(3,4),(7,8),(10,11)]]
    x = np.linspace(0.,1.,97)
    values,residuals = spectrum((x,1+x*0.,-1+x*0.,x*0.,x*0.),1024,True)
    relative = abs(np.array(values)/closed-1)
    if max(relative)>.00002:
        raise ArithmeticError("constant-coefficient spherical benchmark failed")
    cases=[]
    rhs_calls=0
    for folder,radius in (("coefficients",12.17),("coefficients_R122",12.2)):
        with patch.object(primary,"eos",npe_eos):
            core,_,calls = primary.thermo(radius)
        rhs_calls+=calls
        for T in primary.TEMPS:
            with np.load(a.ref/folder/f"model_A_T{T}.npz") as f:
                x,h=f["x"],f["h"]
                rho,b,phi,lam=core(x)
                k,res = spectrum((x,h,b*1e39,phi,lam),1024,True)
                cases.append(dict(T_K=T,radius_km=radius,k=k,normalized_residual=res,
                    B_ratio_center_edge=(b[[0,-1]]*1e39/f["B"][[0,-1]]).tolist(),
                    rho_edge=float(rho[-1])))
    out=dict(analytic=dict(expected=closed,computed=values,relative_error=relative.tolist(),
                           residuals=residuals),mass_variant=cases,TOV_RHS=rhs_calls,
             radial_quadrature_samples=8*1024*(1+len(cases)))
    a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
