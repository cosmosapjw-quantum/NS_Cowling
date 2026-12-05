"""Symbolic on-shell identity audit of direct G06 three-state chart."""
import sympy as S
r,A,B,e,p,g,L,chi,ch,e1,a,c,u,z=S.symbols('r A B e p g L chi ch e1 a c u z',nonzero=True)
H=e+p; K=8*S.pi
b=-r*c-K*B*H*r*r*u
ap=(1/r-g)*a+(1/r+g)*c-z*b/A
dp=((1-B-g*r)*a-g*r*c+r*z*b/A)/(K*B*r*r)
v=-A*(dp/H+a/2)/(z*r)
D=dp-H*g*u
de=D/chi-e1*u
cp=K*B*r*de+(2*L-(B+1)/r)*c
up=-D/(H*chi)-(2/r+L)*u+2*v/r-c/2
gp=K*B*p-g*g+g*L-(g-L)/r
bp_ref=B*c+(L-g)*b-2*K*B*H*r*v
dvars={r:1,A:2*g*A,B:2*L*B,e:e1,p:-H*g,g:gp,a:ap,c:cp,u:up}
def deriv(f):return sum(S.diff(f,x)*v for x,v in dvars.items())
subs={g:(B-1)/(2*r)+K*B*p*r/2,L:K*B*e*r/2-(B-1)/(2*r)}
def reduce(f):
    return S.factor(S.cancel(f.subs(subs,simultaneous=True)))
bp=deriv(b);dpp=deriv(dp);app=deriv(ap)
angular=-(2*K*A*B*dp*r*r+2*K*A*B*p*r*r*c+A*B*a+A*B*c+
          A*L*r*r*ap-2*A*g*r*r*ap+A*g*r*r*cp-A*r*r*app-A*r*ap+A*r*cp+
          B*r*r*z*c+2*L*r*r*z*b-2*r*r*z*bp-2*r*z*b)/(2*A*B*r*r)
rows={'bprime_constraint':bp-bp_ref,
      'radial_euler':dpp+g*(de+dp)+H*(ap/2+z*(B*u+b)/A),
      'angular_einstein':angular,
      'angular_euler':dp+H*(a/2+z*r*v/A),
      'compression':D+H*chi*(up+(2/r+L)*u-2*v/r+c/2)}
for k,val in rows.items():
    res=reduce(val);print(k,res,flush=True);assert res==0
print('all exact on-shell cancellations, arbitrary chi and e_prime')
