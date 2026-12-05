"""Exact algebraic checks, independent of the production integration."""
import sympy as s
x,M,p,H,A,B,g1,w,l=s.symbols('x M p H A B g1 w l',positive=True)
pi=s.pi
# H0 denominator after dividing the dimensional source Eq.(5) by r.
n=(l-1)*(l+2)/2
D=n+3*M/x+4*pi*x*x*p
assert s.simplify(D.subs(l,2)-2-3*M/x-4*pi*x*x*p)==0
# Center leading equations with arbitrary K,W and finite omega.
k,W=s.symbols('K W')
h1=(2*l*k+16*pi*H*W)/(l*(l+1))
X=s.sqrt(A)*H*((g1-w*w/(A*l))*W+k/2)
V=(s.sqrt(A)*X/H-g1*A*W-A*k/2)/(w*w)
rows=[-(l+1)*h1+2*k-16*pi*H*V,
      -l*k+l*(l+1)*h1/2-8*pi*H*W,
      -(l+1)*W-l*(l+1)*V,
      -l*X+H*s.sqrt(A)*(l*(l+1)*h1/4-l*(l+1)*g1*V-(4*pi*H+w*w/A+g1)*W)]
for i,a in enumerate(rows):
    z=s.factor(a);print('center row',i,z);assert z==0
print('center leading free K,W: independent by coordinate projection')
# Vacuum Moncrief map and Zerilli ODE; use u=M/x and quotient derivation.
for ell in (2,3,4):
    n=s.Integer((ell-1)*(ell+2)//2)
    u=M/x;f=1-2*u;B=1/f;g=u/(x*f)
    a=(-(n+1)*u+w*w*x*x)/(n+3*u)
    b=(n-w*w*x*x/f-B*u*(3*u-1))/(n+3*u)
    Q=s.Matrix([[-(ell+1+2*u*B)+B*a,B*(b+1)],
                [a+n+1,b-(ell+1-x*g)]])/x
    Z=s.Matrix([[x**(ell+1)*f/(n+3*u),-x**(ell+1)/(n+3*u)]])
    # Source formula using metric H2_RW=-x^ell H0 and K_RW=-x^ell K.
    H0=s.Matrix([[a,b]]);K=s.Matrix([[0,1]])
    Zmon=x/(n+1)*(-x**ell*K+f/(n+3*u)*(-x**ell*H0+x*(s.diff(x**ell*K,x)+x**ell*K*Q)))
    assert all(s.factor(z)==0 for z in Z-Zmon)
    dZ=(f*(Z.diff(x)+Z*Q)).applyfunc(s.factor)
    VZ=f*2*(n*n*(n+1)*x**3+3*n*n*M*x*x+9*n*M*M*x+9*M**3)/(x**3*(n*x+3*M)**2)
    residual=(f*(dZ.diff(x)+dZ*Q)-(VZ-w*w)*Z).applyfunc(s.factor)
    print('vacuum ell',ell,'wave row',residual,'map determinant',s.factor(Z.col_join(dZ).det()),flush=True)
    assert all(z==0 for z in residual)
# Newtonian limiting gravitational equations imply Poisson, not fixed metric.
E,Ep,Wr,V,h,k=s.symbols('E Ep Wr V h k')
LL=l*(l+1)
psi=LL*h/4-4*pi*E*W
hprime=-(l+1)*h+2*k-16*pi*E*V # x H1'
rho=-( (l+1)*E*W+x*Ep*W+x*E*Wr+LL*E*V)
poisson=(l+1)*psi+LL*hprime/4-4*pi*x*(Ep*W+E*Wr)-LL*k/2-4*pi*rho
assert s.expand(poisson)==0
print('Newtonian Poisson identity',s.expand(poisson))
