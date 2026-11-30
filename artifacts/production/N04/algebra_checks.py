"""N04 exact algebra: regularized operator, center, surface, kinetic measure."""
import json,sys
from pathlib import Path
import sympy as S
r,l,q,k,a,b,el,gp,E=S.symbols("r l q k a b el gp E",positive=True)
w,v,w0,v0,w2,v2=S.symbols("w v w0 v0 w2 v2")
checks={}
def zero(n,x):
    y=S.simplify(x)
    if y!=0:raise AssertionError((n,y))
    checks[n]="exact_zero"
W=r**(l+1)*w;V=r**l*v
R1=q*(k*r*r*el*E*V+gp*W)-l*(l+1)*el*V
R2=2*gp*V-el*W/r**2
zero("scaled_w",R1/r**(l+1)-(l+1)*w/r-(q*(k*el*E*r*v+gp*w)-(l+1)*(l*el*v+w)/r))
zero("scaled_v",R2/r**l-l*v/r-((2*gp-l/r)*v-el*w/r))
wr=w0+w2*r*r;vr=v0+v2*r*r
drw=q*(k*r*vr+a*r*wr)-(l+1)*(l*(1+b*r*r)*vr+wr)/r
drv=(2*a*r-l/r)*vr-(1+b*r*r)*wr/r
zero("w_singular",S.expand(drw).coeff(r,-1).subs(w0,-l*v0))
zero("v_singular",S.expand(drv).coeff(r,-1).subs(w0,-l*v0))
zero("w_next",S.expand(drw-S.diff(wr,r)).coeff(r,1)-(q*(k*v0+a*w0)-(l+3)*w2-l*(l+1)*(v2+b*v0)))
zero("v_next",S.expand(drv-S.diff(vr,r)).coeff(r,1)-(2*a*v0-b*w0-w2-(l+2)*v2))
zero("center_matrix",S.det(S.Matrix([[l+3,l*(l+1)],[1,l+2]]))-(4*l+6))
A,B,H,Lambda,Phi,delta=S.symbols("A B H Lambda Phi delta",real=True)
# Q is positive-coefficient linear covector; delta P and displacement term.
zero("DeltaP_from_Eulerian",-H*k*S.exp(-2*Phi)*V-H*gp*S.exp(-Lambda)*W/r**2
     +H*S.exp(-Lambda)*(k*r*r*S.exp(Lambda-2*Phi)*V+gp*W)/r**2)
zero("surface", (A*v+B*w).subs(v,-B*w/A))
zero("lapse_shift",k*S.exp(2*delta)*S.exp(-2*(Phi+delta))-k*S.exp(-2*Phi))
u1,u2,v1,v2=S.symbols("u1 u2 v1 v2",real=True)
zero("det_dot_identity",(u1*v2-u2*v1)**2+(u1*v1+u2*v2)**2-(u1*u1+u2*u2)*(v1*v1+v2*v2))
zero("Abel_weight",- (q+1)*gp-gp+(q+2)*gp)
zero("kinetic_regularized",W**2/r**2+l*(l+1)*V**2-r**(2*l)*(w**2+l*(l+1)*v**2))
r0,R,c,H0,C0=S.symbols("r0 R c H0 C0",positive=True)
zero("kinetic_flat",S.integrate(H0/c**2*(r**4+6*r**4/4),(r,r0,R))-H0*(R**5-r0**5)/(2*c**2))
zero("incompressible_cowling_BC",(k*R*(-1/l)+C0/R**2).subs(k,l*C0/R**3))
out={"status":"PASS_SCOPED","scope":"exact local algebra in stated smooth equilibrium-barotropic convention","sympy":S.__version__,"checks":checks}
Path(sys.argv[1]).write_text(json.dumps(out,indent=2)+"\n")
print("N04_SYMBOLIC",len(checks),"exact-zero")
