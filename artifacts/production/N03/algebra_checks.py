"""N03 local symbolic identities; coefficients are geometric-km quantities."""
import json,sys
from pathlib import Path
import sympy as S
r,e,p,q,r0,G,c=S.symbols("r e p q r0 G c",positive=True)
H=e+p
a=4*S.pi*(e/3+p)
m3=4*S.pi*e/3
p2=-H*a/2
e2=q*p2
m5=4*S.pi*e2/5
b=m5+4*S.pi*p2+2*m3*a
h4=-b/4
p4=-(H*b+(e2+p2)*a)/4
m=m3*r**3+m5*r**5
pressure=p+p2*r**2+p4*r**4
rho=e+e2*r**2
grad=(m+4*S.pi*r**3*pressure)/(r*(r-2*m))
checks={}
def zero(name,expr):
    res=S.simplify(expr)
    if res!=0:raise AssertionError((name,res))
    checks[name]="exact_zero"
zero("mass_through_r4",S.diff(m,r)-4*S.pi*r*r*rho)
zero("gradient_r",S.limit(grad/r,r,0)-a)
zero("gradient_r3",S.limit((grad-a*r)/r**3,r,0)-b)
zero("pressure_r",p2*2+H*a)
zero("pressure_r3",4*p4+H*b+(p2+e2)*a)
hseries=-a*r*r/2+h4*r**4
zero("h_r",S.limit((S.diff(hseries,r)+grad)/r,r,0))
zero("h_r3",S.limit((S.diff(hseries,r)+grad)/r**3,r,0))
# Uniform-energy exact solution: u=(e+3p)/(e+p) satisfies dln u/dr=dln z/dr
u=(e+3*p)/(e+p)
mconst=4*S.pi*e*r**3/3
z2=1-2*mconst/r
pprime=-(e+p)*(mconst+4*S.pi*r**3*p)/(r*(r-2*mconst))
zero("constant_density_u_log_derivative",S.diff(u,p)*pprime/u-S.diff(z2,r)/(2*z2))
h=S.symbols("h",real=True)
zero("constant_density_u_of_h",u.subs(p,e*(S.exp(h)-1))-(3-2*S.exp(-h)))
zero("constant_density_surface_u",((3-2*S.exp(-h))).subs(h,0)-1)
# Cold equilibrium pressure, density and metric one-sided derivative identities.
zero("weak_field_lambda_limit",S.limit(-S.log(1-2*m3*r*r)/(2*r*r),r,0)-m3)
# SI -> km mass derivative. r_m=1000 r_km, m_km=G M/(1000 c^2).
M,R,E=S.symbols("M R E",positive=True)
zero("mass_units",G/c**2*4*S.pi*(1000*R)**2*E/c**2-4*S.pi*R*R*10**6*G*E/c**4)
zero("constant_density_vacuum_radius",S.simplify((1-z2)/(8*S.pi*e/3)-r*r))
out={"schema":"ns_cowling.n03.algebra.v1","status":"PASS_SCOPED","sympy":S.__version__,"checks":checks,
     "scope":"local formal expansions within one smooth central phase, constant-energy exact finite-cutoff identity; no rigorous truncation bound"}
Path(sys.argv[1]).write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
print("N03_SYMBOLIC",len(checks),"exact zero residuals")
