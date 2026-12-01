"""Exact determinant identities; independent of binary64 propagation."""
import sympy as s
l,H,A,w,g=s.symbols("l H A w g",positive=True)
h,k,W,X=s.symbols("h k W X")
J=l*(l+1)
V=(s.sqrt(A)*X-g*A*W-A*k/2)/w**2
F=s.Matrix([-(l+1)*h+2*k-16*s.pi*H*V,
    J*h/2-l*k-8*s.pi*H*W,-(l+1)*W-J*V,
    -l*X+s.sqrt(A)*(J*h/4-J*g*V-(4*s.pi*H+w*w/A+g)*W)])
A0=F.jacobian([h,k,W,X])
z=s.symbols("z")
expected=z**2*(z+2*l+1)**2
assert s.factor(A0.charpoly(z).as_expr()-expected)==0
assert s.factor((2*s.eye(4)-A0).det()-4*(2*l+3)**2)==0
print("G07 center indicial charpoly",s.factor(A0.charpoly(z).as_expr()))
print("det(2I-A0)",s.factor((2*s.eye(4)-A0).det()))
a,b=s.Rational(1,5),-s.Rational(3,10)
D=s.det(s.diag(z-a,(z-a)/(z-b)))
assert s.residue(s.diff(D,z)/D,z,a)==2
assert s.residue(s.diff(D,z)/D,z,b)==-1
assert s.factor(s.det(s.Matrix([[z-a,1],[0,z-a]]))-(z-a)**2)==0
print("net determinant multiplicity 2 and pole order 1 verified")
C=s.diag(z-b,(z-a)/(z-b))
assert s.cancel(C.det())==z-a
print("removable determinant cancellation, matrix itself meromorphic")
v=s.symbols("v0:4")
M=s.Matrix(2,2,v);c,d=s.symbols("c d",nonzero=True)
assert s.expand((M*s.diag(c,d)).det()-c*d*M.det())==0
print("constant frame gauge factor preserved")
