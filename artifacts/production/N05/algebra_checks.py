"""N05 exact local algebra; no theorem of spectrum completeness."""
import sympy as S,json,sys
from pathlib import Path
A,B,j,r,H,L,k,Phi=S.symbols("A B j r H L k Phi",positive=True)
w,v=S.symbols("w v",real=True)
y=S.Matrix([w,v]);q=S.Matrix([[B,A]])
slow=lambda j:S.Matrix([[1,0],[(j-1)*B/A,j]])
rapid=lambda j:S.Matrix([[j,(j-1)*A/B],[0,1]])
checks={}
def zero(n,z):
    assert S.simplify(z)==0,(n,z)
    checks[n]="exact_zero"
for name,T,kin in (("slow",slow,S.Matrix([[1,0]])),("rapid",rapid,S.Matrix([[0,1]]))):
    zero(name+"_det",T(j).det()-j)
    for i,z in enumerate(T(1/j)*T(j)-S.eye(2)):zero(name+"_inverse_"+str(i),z)
    for i,z in enumerate(T(1)-S.eye(2)):zero(name+"_zero_"+str(i),z)
    zero(name+"_traction",(q*T(j)*y-j*q*y)[0])
    zero(name+"_kinematic",(kin*T(j)*y-kin*y)[0])
# Isobar displacement uses the physical W,V convention, ell=2.
xi=S.exp(-L)*r*w
dp=-H*S.exp(-L)*r*(B*w+A*v)
pp=-H*B
zero("rapid_isobar",xi-dp/pp+S.exp(-L)*r*A*v/B)
# Flux coordinates: (w,H(Bw+Av)) or (v,H(Bw+Av)).
Fslow=lambda h:S.Matrix([[1,0],[h*B,h*A]])
Frapid=lambda h:S.Matrix([[0,1],[h*B,h*A]])
for name,F,T in (("slow",Fslow,slow),("rapid",Frapid,rapid)):
    for i,z in enumerate(F(H/j)*T(j)-F(H)):zero(name+"_flux_"+str(i),z)
# Green surface form: ideal slow and rapid both continuous.
x1,x2,d1,d2,pp1,pp2=S.symbols("x1 x2 d1 d2 pp1 pp2",real=True,nonzero=True)
zero("rapid_green_form",(x1+d1*(1/pp2-1/pp1))*d2-(x2+d2*(1/pp2-1/pp1))*d1-(x1*d2-x2*d1))
out=dict(status="PASS_SCOPED",checks=checks,sympy=S.__version__,scope="positive A,B,H,j; real finite nonzero frequency; local no-surface-layer ideal laws")
Path(sys.argv[1]).write_text(json.dumps(out,indent=2)+"\n")
print("N05_SYMBOLIC",len(checks),"exact-zero")
