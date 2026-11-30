"""Exact symbolic checks of the scalar reduction and independent EOS."""
import sympy as S,sys,json
from pathlib import Path
r,l,k=S.symbols("r l k",positive=True)
q=S.symbols("q",real=True)
phi,lam,H,U,n=[S.Function(x)(r) for x in ("phi","lam","H","U","n")]
g=S.diff(phi,r);Pprime=-H*g
V=S.exp(2*phi)*U
W=-r*r*S.exp(2*phi-lam)*S.diff(U,r)
strong=S.diff(U,r,2)+(2/r+(2-q)*g-S.diff(lam,r))*S.diff(U,r)+(q*k*k*S.exp(2*lam-2*phi)-l*(l+1)*S.exp(2*lam)/r**2)*U
checks={}
def zero(name,x):
    y=S.simplify(x);assert y==0,(name,y);checks[name]="exact_zero"
zero("V_elimination",S.diff(V,r)-2*g*V+S.exp(lam)*W/r**2)
rhs=q*(k*k*r*r*S.exp(lam-2*phi)*V+g*W)-l*(l+1)*S.exp(lam)*V
zero("W_elimination",S.diff(W,r)-rhs+r*r*S.exp(2*phi-lam)*strong)
a=r*r*n*S.exp(2*phi-lam)
zero("integrating_factor",(S.diff(a,r)/a).subs(S.diff(n,r),-q*g*n)-(2/r+(2-q)*g-S.diff(lam,r)))
zero("weak_pencil_bulk",(a*strong-S.diff(a*S.diff(U,r),r)+l*(l+1)*n*S.exp(2*phi+lam)*U-k*k*r*r*n*q*S.exp(lam)*U).subs(S.diff(n,r),-q*g*n))
zero("surface_robin", (k*k*r*r*S.exp(lam-2*phi)*V+g*W).subs(S.diff(U,r),k*k*S.exp(2*lam-2*phi)*U/g))
# YK Eq18 with δV0 proportional to exp(Phi)*U; multiply by exp(Phi).
A=r*r*H*S.exp(phi-lam)
B=S.exp(-phi)*S.diff(r*r*Pprime*S.exp(2*phi-lam),r)-l*(l+1)*H*S.exp(phi+lam)
C=r*r*H*q*S.exp(lam-phi)
y=S.exp(phi)*U
zero("YK18_scalar_map",(S.exp(phi)*(S.diff(A*S.diff(y,r),r)+(B+k*k*C)*y)-r*r*H*S.exp(3*phi-lam)*strong).subs(S.diff(H,r),-(q+1)*H*g))
h,e,rho=S.symbols("h e rho",positive=True)
zero("energy_enthalpy",S.diff(2*S.log(1+e),e)-S.diff(e**2,e)/(e+e**2))
zero("energy_density_tracer",S.diff(S.log(e/(1+e)),e)/S.diff(2*S.log(1+e),e)-1/(2*e))
zero("rest_enthalpy",S.diff(S.log(1+2*rho),rho)-S.diff(rho**2,rho)/(rho+2*rho**2))
zero("rest_density_tracer",S.diff(S.log(rho),rho)/S.diff(S.log(1+2*rho),rho)-(1+2*rho)/(2*rho))
# Uniform Newtonian: U=x^ell, derivative at boundary ell;
# rank-one eigenvalue lambda=ell C from Robin.
x,C0=S.symbols("x C0",positive=True)
zero("Newtonian_bulk",S.diff(x*x*S.diff(x**l,x),x)-l*(l+1)*x**l)
zero("Newtonian_surface",S.diff(x**l,x).subs(x,1)-l*C0/C0)
Path(sys.argv[1]).write_text(json.dumps(dict(status="PASS_SCOPED",checks=checks,sympy=S.__version__,
    scope="formal scalar reduction, same assumptions and nonzero regular frequency; no global spectral theorem"),indent=2)+"\n")
print("N08_SYMBOLIC",len(checks),"exact zero")
