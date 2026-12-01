"""Exact ideal-junction algebra in areal radius and G07 scaled variables."""
import sympy as s
H_i,H_o,g,mu,dp,eta=s.symbols("Hi Ho g mu dp eta",positive=True)
ui=eta-dp/(H_i*g);uo=eta-dp/(H_o*g)
pi=-H_i*g;po=-H_o*g
checks={
 "rapid_eta":(uo-dp/po)-(ui-dp/pi),
 "rapid_pressure_inner":dp+pi*(eta-ui),
 "rapid_pressure_outer":dp+po*(eta-uo),
 "energy_flux":H_o*(uo-eta)-H_i*(ui-eta),
 "baryon_flux":H_o/mu*(uo-eta)-H_i/mu*(ui-eta),
 "moving_mass":-H_o*uo+H_i*ui+eta*(H_o-H_i),
 "slow_moving_mass":-H_o*eta+H_i*eta+eta*(H_o-H_i)}
for k,v in checks.items():
    a=s.simplify(v);print(k,a);assert a==0
# G07 W shear and rapid continuity of angular displacement V.
x,l,d,t,w,A,bl,Hi,Ho,X,W=s.symbols("x l d t w A bl Hi Ho X W",nonzero=True)
# use g=dPhi/dx, d=x^(ell-1)/exp(Lambda), t=-x^ell exp(-Phi)Hc
phi,Hc=s.symbols("phi Hc",real=True)
d=x**(l-1)/bl;t=-x**l*s.exp(-phi)*Hc
Wi=W;Wo=Wi+(t/(-Ho*g)-t/(-Hi*g))/d*X
Vi=(s.exp(phi)*Hc*X/Hi-g/x*s.exp(2*phi)/bl*Wi-A/2)/w**2
Vo=(s.exp(phi)*Hc*X/Ho-g/x*s.exp(2*phi)/bl*Wo-A/2)/w**2
assert s.simplify(Vo-Vi)==0
print("rapid angular V jump",s.simplify(Vo-Vi))
# Physical angular extrinsic jump = -r^2 [k'] -2r eta [Lambda']
# from LD K' and TOV Lambda'; divide common 8 pi B r^2.
assert s.simplify(H_o*uo-H_i*ui-eta*(H_o-H_i))==0
print("angular extrinsic constraint zero")
