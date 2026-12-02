"""Self-gravitating n=1 Newtonian sectoral r-mode cubic spin coefficient.

Quadrature of Lindblom, Mendell & Owen PRD 60 064006 (1999), Eq.(4.11).
Stellar normalizations G=R=rho_c=1 cancel from the dimensionless answer.
Table I values are read only after the integrations, for comparison.
"""
import json
from pathlib import Path
import numpy as np
from scipy.special import spherical_jn


def coefficient(m,n):
    x,w=np.polynomial.legendre.leggauss(n)
    x,w=(x+1)/2,w/2
    pi=np.pi
    # Lane-Emden solution with R=1, rho_c=1 and K=2/pi.
    drho=pi*spherical_jn(0,pi*x,derivative=True)
    mean_density=3/pi**2
    susceptibility=pi/4
    # Source Eqs.(2.14), (2.16), (2.19): quadratic forcing x^2
    # plus a regular j2 Helmholtz solution; vacuum derivative=-3 Phi22.
    rho22=-1.25*spherical_jn(2,pi*x)
    ell=m+1
    # Eq.(4.4), regular origin and vacuum r^(-ell-1) Robin:
    # deltaPhi_l + x^ell = a*j_l(pi*x).
    scale=(2*ell+1)/(pi*spherical_jn(ell-1,pi))
    sum_phi=scale*spherical_jn(ell,pi*x)
    denom=w@(x**(2*m+2)*x*drho)
    deformation=6*m/(m+1)**2 * (w@(rho22*x**(2*m+2)))
    potential=8*pi*mean_density*m/(m+1)**4 * (w@(x**(2+ell)*sum_phi*susceptibility))
    return dict(kappa2=float((deformation+potential)/denom),deformation=float(deformation/denom),
                self_gravity=float(potential/denom))


def main():
    d=Path(__file__).parent
    out=dict(model="n=1 Newtonian self-gravitating barotrope; sectoral r modes",
             source="LMO 1999 PRD 60 064006 Eqs.2.14, 2.16, 2.19, 4.4, 4.11",
             pdf_sha256="a17039609c5f5c99f8e320e4bd0d0ca6102fbb78a9aa0d05db3425ba76456be1",
             tex_archive_sha256="4b6dc395b7fcd18503c44450fbbc97b5e693ffa4ee399b6918e7d31c4a7ba5cf",
             rows=[],spins=[])
    for m,table in zip(range(2,7),(.29883,.32054,.29946,.27250,.24729)):
        values=[coefficient(m,n) for n in (12,24,48,96)]
        k2=values[-1]["kappa2"]
        out["rows"].append(dict(m=m,quadrature_orders=[12,24,48,96],estimates=values,table=table,
                                absolute_table_error=abs(k2-table)))
        if m==2:
            for eta in (.008,.002,.0005):
                delta=k2*4*eta/3
                out["spins"].append(dict(eta=eta,Delta_kappa=delta,kappa_cubic=2/3+delta,
                                         relative_shift=delta/(2/3),C=0))
    pi=np.pi
    exact=5*(-5670+357*pi*pi+29*pi**4)/(567*(120-20*pi*pi+pi**4))
    out["closed_form_m2"] = dict(expression="5*(-5670+357*pi^2+29*pi^4)/(567*(120-20*pi^2+pi^4))",value=exact,delta=exact-out["rows"][0]["estimates"][-1]["kappa2"])
    print([(r["m"],r["estimates"][-1]["kappa2"],r["absolute_table_error"]) for r in out["rows"]])
    print(out["spins"])
    (d/"newtonian_cubic.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
