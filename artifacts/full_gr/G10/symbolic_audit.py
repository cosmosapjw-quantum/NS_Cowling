"""Exact asymptotic recurrence, compactification, and RW/Zerilli identity."""
import sympy as s
x,n,k,z,b,a,mu=s.symbols("x n k z b a mu",nonzero=True)
f=1-2/x;W0=n*(n+1)/3;W=W0+3*f/(x*(n*x+3))
vm=f*(2*(n+1)/x**2-6/x**3)
vp=f*2*(n*n*(n+1)*x**3+3*n*n*x*x+9*n*x+9)/(x**3*(n*x+3)**2)
assert s.factor(W**2-f*s.diff(W,x)-W0**2-vm)==0
assert s.factor(W**2+f*s.diff(W,x)-W0**2-vp)==0
print("RW/Zerilli Darboux partner identities: exact zero")
# r=a+b/z; derivative operator wrt r is -z^2/b d_z.
Y=s.Function("A")(z);F=s.Function("F")(z);U=s.Function("U")(z)
D=lambda t:-z*z/b*s.diff(t,z)
eq=D(F*D(Y))*F+2*s.I*k*F*D(Y)-F*z*z/(a*z+b)**2*U*Y
target=z*z*s.diff(Y,z,2)+(2*z-b*(D(F)+2*s.I*k)/F)*s.diff(Y,z)-b*b*U/(F*(a*z+b)**2)*Y
assert s.expand(eq/(F*F*z*z/b**2)-target)==0
print("compactified equation: exact zero")
q=s.symbols("q");l=2
for parity in ("axial","polar"):
 N=7;u=1-2*mu*q
 v=6-6*mu*q if parity=="axial" else 2*(4*3+12*mu*q+18*mu**2*q*q+9*mu**3*q**3)/(2+3*mu*q)**2
 # exact rational complex frequency, mu=1 and mu=0
 for m in (0,1):
  kk=s.Rational(2,5)-s.I*s.Rational(1,7)
  uu=u.subs(mu,m);vv=v.subs(mu,m)
  Uc=[s.expand(s.series(vv,q,0,N).removeO()).coeff(q,i) for i in range(N)]
  A=[s.Integer(1)]
  for j in range(N):
   A.append(s.simplify((j*(j+1)*A[j]-(2*m*(j-1)*(j+1)*A[j-1] if j else 0)-sum(Uc[t]*A[j-t] for t in range(j+1)))/(2*s.I*kk*(j+1))))
  p=sum(v*q**j for j,v in enumerate(A))
  E=uu*q*q*s.diff(p,q,2)+(2*q-6*m*q*q-2*s.I*kk)*s.diff(p,q)-vv*p
  numerator=s.Poly(s.cancel(E).as_numer_denom()[0],q)
  assert all(numerator.nth(j)==0 for j in range(N))
  if m==0:assert s.simplify(p-(1+3*s.I*q/kk-3*q*q/kk**2))==0
  print(parity,"mu",m,"series through",N,"verified")
