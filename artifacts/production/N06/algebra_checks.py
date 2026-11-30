"""N06 exact local identities and finite projective diagnostics."""
import json,sys,math
from pathlib import Path
import sympy as S
import numpy as np
ROOT=Path(__file__).resolve().parents[3];sys.path.insert(0,str(ROOT/"python_frontend/tests/production"))
from test_native_source_state import load,NCS
from compose_eos.stellar_cowling_tov_native import solve_tov_contract
from compose_eos.stellar_cowling import CowlingSettings
from compose_eos.stellar_sharp_native import NativeSharpCowlingDVODE
from compose_eos.root_conditioning import sharp_polish
a,b,c,d,u,v,x,y,alpha,beta,A,B,C,D=S.symbols("a b c d u v x y alpha beta A B C D",real=True)
U=S.Matrix([[u,x],[v,y]]);M=S.Matrix([[a,b],[c,d]])
checks={}
def zero(n,z):
    q=S.simplify(z);assert q==0,(n,q);checks[n]="exact_zero"
zero("fundamental_map_determinant",(M*U).det()-M.det()*U.det())
zero("independent_column_scaling",(U*S.diag(alpha,beta)).det()-alpha*beta*U.det())
L=S.Matrix([[A,B],[C,D]])
zero("abel_derivative",S.det(S.Matrix.hstack(L*U[:,0],U[:,1]))+S.det(S.Matrix.hstack(U[:,0],L*U[:,1]))-S.trace(L)*U.det())
zero("det_dot_identity",(u*y-v*x)**2+(u*x+v*y)**2-(u*u+v*v)*(x*x+y*y))
zero("projective_angular_rhs",u*(C*u+D*v)-v*(A*u+B*v)-(C*u*u+(D-A)*u*v-B*v*v))
f0,df,p0,dp,slope,g=S.symbols("f0 df p0 dp slope g",real=True)
zero("implicit_linear_shift",(slope*df+g*dp).subs(df,-g*dp/slope))
# Non-simple and pole counterexamples are numerical checks, not completeness.
z,h=S.symbols("z h",real=True)
zero("double_root_derivative",S.diff(z*z,z).subs(z,0))
zero("centered_difference_linear",(slope*(z+h)-slope*(z-h))/(2*h)-slope)
# Actual vectors in two different conditioning regimes; direction angle
# modulo pi avoids pure amplitude-sign ambiguity but has chart wrapping.
records={}
for name,factor,br,law in [("M2",1.,(1800.,1850.),"rapid"),("M3",.495,(2150.,2200.),"slow")]:
    e,d=load(name);bg=solve_tov_contract(e,NCS[name]*factor,surface_h=3e-8)
    s=NativeSharpCowlingDVODE(bg,CowlingSettings(surface_h=3e-8,rtol=1e-9,atol=1e-12,max_step_h=.002),samples=4097,coefficient_backend="native_source_cs2")
    p=sharp_polish(s,br,law);f=p["trial_frequency_hz"];rows=[]
    for q in (f-.02,f,f+.02):
        j=s._matched_shot(q,law,0);ui=j["ui"];uo=j["uo"]
        ui=ui/np.linalg.norm(ui);uo=uo/np.linalg.norm(uo)
        det=float(ui[0]*uo[1]-ui[1]*uo[0]);dot=float(np.dot(ui,uo))
        assert abs(det-j["residual"])<1e-14
        theta=math.atan2(det,dot)
        projective=.5*math.atan2(2*det*dot,dot*dot-det*det)
        assert abs(math.sin(theta)-det)<2e-15
        rows.append(dict(frequency_hz=q,determinant=det,dot=dot,angle_rad=theta,projective_chart_rad=projective,
                         ui_normed=ui.tolist(),uo_normed=uo.tolist(),join=j["join_relative"]))
    records[name+":"+str(factor)]=dict(polish=p,samples=rows,scope="same sampled normalized direction; not a new phase-integrated solver")
out=dict(status="PASS_SCOPED",checks=checks,projective_diagnostic=records,sympy=S.__version__,
         note="pruefer/Riccati chart has own poles; not promoted and no global root-count theorem")
Path(sys.argv[1]).write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
print("N06_SYMBOLIC",len(checks),"exact-zero; projective diagnostics",list(records))
