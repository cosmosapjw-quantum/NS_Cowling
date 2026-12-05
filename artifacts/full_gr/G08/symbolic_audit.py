"""G08 exact algebraic cross-checks independent of the production RHS."""
import sympy as s
x,m,e,p,A,B,J,w,Z,P=s.symbols("x m e p A B J w Z P",nonzero=True)
# TOV, dimensionless r=x: m'=4pi x^2 e, g-L=B(2m/x^2+4pi x(p-e)).
g=B*(m/x**2+4*s.pi*x*p)
L=B*(4*s.pi*x*e-m/x**2)
F=s.symbols("F",nonzero=True)
V=A*(J/x**2-6*m/x**3+4*s.pi*(e-p))
h1=x*Z/F;h0=s.I*(F*Z+x*P)/w
D=lambda a: s.diff(a,x)+s.diff(a,F)*F*(g-L)+s.diff(a,Z)*P/F+s.diff(a,P)*(V-w*w)*Z/F
r1=s.factor(D(h1)+s.I*w*h0/F**2+(g-L)*h1)
r2=s.factor((D(h0)-2*h0/x-s.I*(A*(J-2)/x**2-w*w)*h1/w).subs(A,F**2*B).subs(B,1/(1-2*m/x)))
r1=s.simplify(r1);r2=s.simplify(r2)
print("metric first order",r1,r2);assert r1==0 and r2==0
# RW peak and current conservation.
M=s.symbols("M",positive=True)
rw=(1-2*M/x)*(J/x**2-6*M/x**3)
peak=s.factor(x**5*s.diff(rw,x))
assert s.expand(peak-(-2*J*x*x+6*(J+3)*M*x-48*M*M))==0
print("RW derivative numerator",peak)
# transform LAF (3.22) from h0=-x^2 varpi, U=x^2 Omega
# (source amplitudes expressed in our normalization).
v=s.Function("varpi")(x);O=s.symbols("Omega");G=s.symbols("G")
h=-x*x*v
eq=s.diff(h,x,2)-G*s.diff(h,x)+((2-J)*B/x**2-2*G/x-2/x**2)*h-4*G*x*O
target=s.diff(v,x,2)+(4/x-G)*s.diff(v,x)-((J-2)*B/x**2+4*G/x)*v+4*G/x*O
assert s.expand(eq/(-x*x)-target)==0
print("stationary transformation",s.simplify(eq/(-x*x)-target))
for l in (2,3,4):
 z=s.symbols("z");a=l-1;b=l+2
 h=s.Function("H")(z)
 q=z**b*h
 expr=s.expand(((1-z)*(z*z*s.diff(q,z,2)-2*z*s.diff(q,z))-a*b*q)/z**(b+1))
 tar=z*(1-z)*s.diff(h,z,2)+(a+b+1)*(1-z)*s.diff(h,z)-a*b*h
 assert s.expand(expr-tar)==0
 y=s.symbols("y");angular=s.integrate((1-y*y)*s.diff(s.legendre(l,y),y),(y,-1,1))
 assert angular==0
 print("ell",l,"stationary exterior hypergeom reduction zero; J projection",angular)
 # exact regular center index
 k=l+1;assert k*(k-1)==l*(l+1) and l*(l-1)!=l*(l+1)
print("PASS symbolic")
