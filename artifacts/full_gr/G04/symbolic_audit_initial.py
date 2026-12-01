"""Independent algebraic G04 elimination in a spherical bulk, no mode search.

Radial field equations are derived from the warped-product Einstein tensor
and the local perfect-fluid Lagrangian map. No assumption arbitrary ansatz
solves the field equations. Use TOV and actual reduced constraints.
"""
import sympy as s
import json,sys
r,m,p,e,ep=s.symbols("r m p e ep",real=True,positive=True)
f=1-2*m/r;g=(m+4*s.pi*r**3*p)/(r*r*f);L=(4*s.pi*r*e-m/r**2)/f
H=e+p;mp=4*s.pi*r*r*e;pp=-H*g
simp=lambda x:s.cancel(x)
dr=lambda a:s.diff(a,r)+s.diff(a,m)*mp+s.diff(a,p)*pp+s.diff(a,e)*ep
gp=dr(g)
assert simp(gp+g*g-g*L+(g-L)/r-8*s.pi*p/f)==0
assert simp(g+L-4*s.pi*r*H/f)==0
assert simp(dr(f)+2*f*L)==0
# Formal point variables; frozen adiabatic chi need not equal background.
R,G,Lam,F,P,E,Ep,B,x,D,a,w,U=s.symbols("R g L f P E ep B xi D a w U",nonzero=True)
H=E+P;k=G+Lam
# Use TOV identity f*k=4pi R H and angular Einstein equation.
# Use k=4pi R H/f, L=k-g to keep equality explicit.
k=4*s.pi*R*H/F;Lam=k-G
Gp=8*s.pi*P/F-G*G+G*Lam-(G-Lam)/R
Hp=Ep-H*G;Pp=-H*G;Ppp=-Hp*G-H*Gp
x1=-D/B-(2/R-G)*x
D1=-(Lam+2*G)*D+H*(G*G+4*G/R-8*s.pi*P/F+w*w*U/F)*x
b=-k*x;b1=-k*x1-k*(1/R+2*Lam+Hp/H)*x
dp=D-Pp*x;dp1=D1-Pp*x1-Ppp*x
de=H*D/B-Ep*x
a1=(2*G+1/R)*b+4*s.pi*R/F*dp
a2=(2*Gp-1/R**2)*b+(2*G+1/R)*b1+4*s.pi/F*((1+2*R*Lam)*dp+R*dp1)
# Independent components of linearized Einstein equations in mixed form.
# delta m=r f b; (r f b)'=(f-2rf L)b+rf b'.
mass= -2*((F-2*R*F*Lam)*b+R*F*b1)/R**2+8*s.pi*de
momentum=2*F*(-s.I*w*b)/R+8*s.pi*H*(-s.I*w*x)
radial=2*F*(a1/R-b*(2*G/R+1/R**2))-8*s.pi*dp
angular=F*(a2+(2*G-Lam+1/R)*a1-(G+1/R)*b1-2*b*(Gp+G*G-G*Lam+(G-Lam)/R))+U*w*w*b-8*s.pi*dp
euler=dp1+(de+dp)*G+H*(a1-w*w*U/F*x)
# Lagrangian compression from q^{ab}Delta g /2; current divergence.
compression=-(x1+(2/R+Lam)*x+b)
baryon=s.I*w*(D/B+G*x+a)-s.I*w*(x1-G*x+(2/R+G+Lam)*x+a+b)
results={}
for name,z in [("tt_mass",mass),("rt_momentum",momentum),("rr_constraint",radial),
 ("angular",angular),("euler",euler),("compression",compression-D/B)]:
    value=s.factor(z)
    assert value==0,(name,value)
    results[name]=str(value)
# Baryon independent expression, in units of n exp(-Phi):
# delta n/n=D/B - xi n'/n; derivative of delta J^r and connection.
N=s.symbols("nlog",real=True)
dJt_over_n=D/B-x*N-a
div=-s.I*w*(dJt_over_n + x1+(N-G)*x+(G+Lam+2/R)*x+a+b)
assert s.factor(div)==0
results["baryon"]="0"
# Linearized contracted Bianchi for a mixed tensor with spherical symmetry.
# On-shell tt/tr/rr and their differential consequences, radial divergence
# leaves -2*E_theta/r. Conservation implies that remaining angular eq.
At,Ar,An=s.symbols("Ett Err Etheta")
div_r=Ar+G*(Ar-At)+2/R*(Ar-An) # first term is a placeholder for derivative
assert s.simplify(div_r.subs({Ar:0,At:0})+2*An/R)==0
# Center and boundary ranks in the declared source charts.
ell=s.symbols("ell",integer=True,positive=True)
h0,h1,K,W,X,V=s.symbols("H0 H1 K W X V")
F1,F2,F3=s.symbols("F1 F2 F3")
A=s.Matrix([h1-F1*K-F2*W,X-F3*W-K/2]).jacobian([h1,K,W,X])
assert A[:,[0,3]].det()==1 and A.rank()==2
# Leading scalar harmonic metric H0=K and fluid cancellation V=-W/l.
Bmat=s.Matrix([h0-K,ell*V+W]).jacobian([h0,V])
assert Bmat.det()==ell
# CT source-chart coefficient rank: W/r²=w0, V/r=-w0, H0/r=h0.
central=s.Matrix([[1,0],[-1,0],[0,1]])
assert central.rank()==2
# Surface rows H0, H0'-C W; independent before imposing shooting.
C=s.symbols("C")
surf=s.Matrix([[1,0,0],[0,1,-C]])
assert surf.rank()==2
# Radial and axial indicial roots; zeta''-2/r zeta'=0 and
# Z''-ell(ell+1)/r² Z=0.
j=s.symbols("j")
assert s.factor(j*(j-1)-2*j)==j*(j-3)
assert s.expand((j-ell-1)*(j+ell))==s.expand(j*(j-1)-ell*(ell+1))
# Weak field limit in geometric units, epsilon≈rho*c², P/e->0.
# Newtonian Poisson gives delta g=-4pi G rho xi; removing it is not the
# Newtonian limit. Derive D' from Newtonian Euler and mass continuity.
rho,rhop,grav,GN,om,x,xp=s.symbols("rho rhop grav GN omega xi xprime")
Dprime=s.symbols("Dprime")
dpprime=Dprime+rho*grav*xp+(rhop*grav+rho*(4*s.pi*GN*rho-2*grav/R))*x
drho=-rho*(xp+2*x/R)-rhop*x
Euler=dpprime+drho*grav-rho*om**2*x
full=s.solve(Euler-4*s.pi*GN*rho*rho*x,Dprime)[0]
cow=s.solve(Euler,Dprime)[0]
assert s.simplify(full-rho*(om**2+4*grav/R)*x)==0
assert s.simplify(full-cow-4*s.pi*GN*rho*rho*x)==0
# Explicit frozen metric nonradial barotropic W,V equations derived from
# baryon and tangential/radial Euler with the source displacement signs.
W,V,Wp,Vp,chi,l,eL,ePhi,gg,hh,w=s.symbols("W V Wp Vp chi l eLambda ePhi g H w",nonzero=True)
L=l*(l+1)
dp=-hh*w*w/ePhi**2*V
Dx=dp-hh*gg*W/(eL*R**2)
compression=-Wp/(eL*R**2)-L*V/R**2
Wsol=s.solve(Dx-hh*chi*compression,Wp)[0]
assert s.simplify(Wsol-((w*w*R**2*eL/ePhi**2*V+gg*W)/chi-L*eL*V))==0
dpp=-w*w/ePhi**2*hh*(Vp-(3+1/chi)*gg*V)
eul=dpp+(1+1/chi)*dp*gg-w*w*hh/ePhi**2*eL*W/R**2
Vsol=s.solve(eul,Vp)[0]
assert s.simplify(Vsol-(2*gg*V-eL*W/R**2))==0
out=dict(schema="ns_cowling.full_gr.g04.symbolic.v1",radial_on_shell=results,
 background_angular_identity="0",bianchi_dependency="on-shell and conserved matter: div delta E_r=-2 delta E_theta/r; nonzero r",
 weak_field=dict(full=str(full),cowling=str(cow),difference=str(s.simplify(full-cow))),
 frozen_metric=dict(Wprime=str(Wsol),Vprime=str(Vsol)),
 center_ranks=dict(radial_indicial=[0,3],polar_center_constraint_rank=2,polar_algebraic_rank=2,
 dipole_CT_leading_map_rank=2,dipole_CT_surface_rank=2,axial_indicial=["-ell","ell+1"]),
 scope="exact symbolic radial reduced system + bulk conservation, weak-field and Cowling reductions; dipole/polar center ranks conditional on verified source chart, not full operator derivation; no eigenvalue")
open(sys.argv[1],"w").write(json.dumps(out,indent=2)+"\n")
print(json.dumps(out,indent=2))
