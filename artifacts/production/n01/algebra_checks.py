"""Bounded N01 analytic and numerical contract checks, no stellar solve."""
import hashlib, json, math, sys
from decimal import Decimal, localcontext
from pathlib import Path
import sympy as s
import mpmath as mp
from compose_eos import production_contract as p
checks={}
def zero(name,expr):
    z=s.simplify(expr)
    if z!=0: raise AssertionError((name,z))
    checks[name]="exact_zero"
r,L,l,a,b,q,k,om,H,A,B,j,w,v=s.symbols("r L l a b q k om H A B j w v",nonzero=True)
w0,v0,w2,v2=s.symbols("w0 v0 w2 v2")
# Mass and gradient center via radial TOV, in geometric units.
e,pc=s.symbols("epsilon_c p_c",positive=True)
m=4*s.pi*e*r**3/3
P=pc-2*s.pi*(e+pc)*(e/3+pc)*r**2
grad=(m+4*s.pi*r**3*P)/(r*(r-2*m))
zero("center_phi_prime",s.limit(grad/r,r,0)-4*s.pi*(e/3+pc))
zero("center_pressure_prime",s.limit(s.diff(P,r)/r,r,0)+(e+pc)*4*s.pi*(e/3+pc))
zero("center_lambda",s.limit(((1-2*m/r)**s.Rational(-1,2)-1)/r**2,r,0)-4*s.pi*e/3)
# w,v equations from unscaled W,V by product rule.
ww,vv=s.symbols("wprime vprime")
el,gp,chi,E=s.symbols("el gp chi E",nonzero=True)
W=r**(l+1)*w;V=r**l*v
Q=om**2*r**2*E*V+gp*W
zero("regularized_w",(Q/chi-l*(l+1)*el*V-(l+1)*r**l*w)/r**(l+1)
     -((om**2*E*r*v+gp*w)/chi-(l+1)*(l*el*v+w)/r))
zero("regularized_v",(2*gp*V-el*W/r**2-l*r**(l-1)*v)/r**l-((2*gp-l/r)*v-el*w/r))
# coefficient equations from power-series formal expansion without symbolic r^l.
wr=w0+w2*r**2; vr=v0+v2*r**2
ew=(q*(k*r*vr+a*r*wr)-(l+1)*(l*(1+b*r**2)*vr+wr)/r)-s.diff(wr,r)
ev=((2*a*r-l/r)*vr-(1+b*r**2)*wr/r)-s.diff(vr,r)
zero("center_singular_w",s.expand(ew).coeff(r,-1).subs(w0,-l*v0))
zero("center_singular_v",s.expand(ev).coeff(r,-1).subs(w0,-l*v0))
zero("center_next_w",s.expand(ew).coeff(r,1)-(q*(k*v0+a*w0)-(l+3)*w2-l*(l+1)*(v2+b*v0)))
zero("center_next_v",s.expand(ev).coeff(r,1)-(2*a*v0-b*w0-w2-(l+2)*v2))
zero("center_matrix_determinant",s.det(s.Matrix([[l+3,l*(l+1)],[1,l+2]]))-(4*l+6))
# Cold first law: dP=n dmu, H=n mu; dh=dmu/mu. Abel.
n,mu,dmu,det=s.symbols("n mu dmu det",nonzero=True)
zero("cold_h",n*dmu/(n*mu)-dmu/mu)
zero("abel_weighted",-(q+1)*gp+(-gp)+(q+2)*gp)
# Pressure jump: same r, Phi, Lambda and Phi prime, H positive.
I=s.eye(2); vec=s.Matrix([w,v])
slow=lambda j:s.Matrix([[1,0],[(j-1)*B/A,j]])
rapid=lambda j:s.Matrix([[j,(j-1)*A/B],[0,1]])
for name,make in (("slow",slow),("rapid",rapid)):
    mat=make(j); out=mat*vec
    zero(name+"_det",mat.det()-j)
    for i,x in enumerate(make(1/j)*mat-I):zero(name+"_inverse_"+str(i),x)
    for i,x in enumerate(make(1)-I):zero(name+"_zerojump_"+str(i),x)
    zero(name+"_traction",(B*out[0]+A*out[1])-j*(B*w+A*v))
    zero(name+"_kinematic",out[0]-w if name=="slow" else out[1]-v)
# xi^r - Delta P/P' = - e^-Lambda r^(ell-1) A/B v.
pref=s.symbols("pref",nonzero=True)
zero("rapid_isobar",pref*w-pref*(A*v+B*w)/B+pref*A*v/B)
zero("surface_deltaP",A*(-B*w/A)+B*w)
shift=s.symbols("shift",real=True)
zero("time_normalization",(om*s.exp(shift))**2*s.exp(-2*shift)-om**2)
# Flat kinetic product and incompressible weak-field Cowling solution
R,r0,amp,c,GM=s.symbols("R r0 amp c GM",positive=True)
K=s.integrate(H/c**2*(amp**2*r**4+6*amp**2*r**4/4),(r,r0,R))
zero("flat_kinetic_norm",K-H*amp**2*(R**5-r0**5)/(2*c**2))
# For chi^{-1}=0 regular W=r^{l+1} w0, V=-r^l w0/l; at R, Q=0.
zero("incompressible_cowling_surface", (om**2*R*(-w/l)+GM/(R**2*c**2)*w).subs(om**2,l*GM/(R**3*c**2)))
# Independent high-precision numeric factors. Decimal inputs deliberately independent
# from Python/Fortran factor definitions; mp pi used for cyclic frequency.
with localcontext() as ctx:
    ctx.prec=65; D=Decimal
    cc=D("299792458");gg=D("6.67430e-11");gm=D("1.3271244e20");mev=D("1.602176634e32")
    mp.mp.dps=70
    pi=D(str(mp.pi))
    data=[("energy_density","Pa","geom_km^-2",gg/cc**4*D(10)**6),
          ("energy_density","MeV/fm^3","geom_km^-2",gg*mev/cc**4*D(10)**6),
          ("gravitational_mass","kg","geom_km",gg/cc**2/D(1000)),
          ("gravitational_mass","M_sun_nominal","kg",gm/gg),
          ("gravitational_mass","M_sun_nominal","geom_km",gm/cc**2/D(1000)),
          ("frequency","Hz","omega_over_c_km^-1",2*pi/(cc/D(1000))),
          ("frequency","Hz","rad/s",2*pi),
          ("energy_density","MeV/fm^3","Pa",mev)]
    comparisons=[]
    for dimension,source,target,factor in data:
        max_forward=max_roundtrip=0.
        for x in (-3.25,0.,1.,1e-100,1e100):
            actual=p.convert(x,dimension,source,target)
            want=float(D(str(x))*factor)
            back=p.convert(actual,dimension,target,source)
            if x==0: assert actual==back==0.
            else:
                max_forward=max(max_forward,abs(actual-want)/abs(want))
                max_roundtrip=max(max_roundtrip,abs(back-x)/abs(x))
        assert max_forward<=5e-13 and max_roundtrip<=5e-13
        comparisons.append(dict(dimension=dimension,source=source,target=target,decimal_factor=str(factor),max_forward_relative=max_forward,max_roundtrip_relative=max_roundtrip))
# Nominal GM exact by convention; mass in kg inherits the chosen measured G.
summary={"scope":"N01 algebra and Python boundary; local SI/native Fortran point checks are in pytest, not this script","status":"PASS_SCOPED","symbolic":checks,
         "comparisons":comparisons,"max_python_forward_relative":max(x["max_forward_relative"] for x in comparisons),
         "max_python_roundtrip_relative":max(x["max_roundtrip_relative"] for x in comparisons),
         "constants_id":p.CONSTANTS_ID,"sympy":s.__version__,"mpmath":mp.__version__}
path=Path(sys.argv[1]);path.write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
print("SYMBOLIC",len(checks),"UNIT_PATHS",len(comparisons),"MAX_FORWARD",summary["max_python_forward_relative"],"MAX_ROUNDTRIP",summary["max_python_roundtrip_relative"])
