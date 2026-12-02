"""Order-aware finite-spin verification, no certified uniform asymptotic bound."""
import json,numpy as np
from pathlib import Path
from compose_modes.background import solve_background
from compose_modes.rotating_modes import RestMassPolytrope
from compose_modes.slow_rotation import SlowRotationBackground
A=Path(__file__).parent;p=A/"g22_assess.json";a=json.loads(p.read_text())
raw=json.loads((A/"lorene_far_results.json").read_text())
L=raw["units"]["L_km"]
b=solve_background(RestMassPolytrope(100*L**2),central_h=raw["units"]["hc"],rtol=1e-11,max_step_h=.002)
c=SlowRotationBackground.solve(b,rtol=2e-11,step=.02)
M0=b.mass_geom_km/L;R0=b.radius_km/L
R=b.radius_km;C=b.compactness
# Exact conversion of dimensionless alpha=Omega_massunit * R/L
spin=c.at_spin(299792.458/L*.003400766674941438,expansion_order=2)
omega=.003400766674941438
hartle={"M":(spin.mass_geom_km/L-M0)/omega**2,"Re":(spin.surface["equatorial_circumference_radius_km"]/L-R0)/omega**2,"J":spin.J_geom_km2/L**2/omega,"Q":spin.Q_oblate_geom_km3/L**3/omega**2}
ref={k:v["fits"][-1] for k,v in a["coefficient_extrapolation"].items()}
coeferr={k:abs(hartle[k]/ref[k]-1) for k in ref}
# Existing G20 even fractional omission screen applies to total M and R.
# J leading odd term and Q leading even *nonzero spin term* have next
# relative order eta, not the total M/R correction scale.
checks=[]
for r in a["slow_comparison"]:
 h=r["heuristic"];e=r["relative"];eta=h["eta"];om=h["estimated_relative_omission"]
 checks.append(dict(id=r["id"],relative=e,limits=dict(M=om,Re=om,J=eta,Q=eta),
                    all_within=all(e[k]<=v for k,v in dict(M=om,Re=om,J=eta,Q=eta).items())))
old=json.loads(Path("artifacts/full_gr/G22/qualification.json").read_text())
spherical=a["slow_moments"][0]["globals"]
sphericalerr={"M":abs(spherical["M"]/M0-1),"Re":abs(spherical["Re"]/R0-1)}
out=dict(background_identity=b.identity,rotation_identity=c.identity,TOV_M=M0,TOV_Re=R0,zero_spin_relative=sphericalerr,
          leading_Hartle=hartle,leading_LORENE=ref,leading_relative_error=coeferr,spin_checks=checks,
          pass_scoped=bool(a["independent_pass"] and max(coeferr.values())<.001 and max(sphericalerr.values())<.001 and all(r["all_within"] for r in checks)),
          scope="empirical finite-model coefficient and order-aware omission agreement; Q relative next-order scale eta, not universal certified inequality; historical G22 parity and TOV metric evidence retained")
(A/"g22_truncation.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n");print(json.dumps(out,indent=2))
