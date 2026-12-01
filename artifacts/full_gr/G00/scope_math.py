"""Exact finite G00 counterexamples; no stellar numerical computation."""
import json,sys
from pathlib import Path
import sympy as s
a,b,g,l=s.symbols("a b g lam",real=True)
# A constrained omission of metric-like DOF is not an invariant projection
# for a genuinely coupled eigenproblem.
A=s.Matrix([[a-l,g],[g,b-l]])
d=s.expand(A.det())
assert s.simplify(d-((a-l)*(b-l)-g*g))==0
assert s.simplify(d.subs(l,a)+g*g)==0
# Positive stiffness example: a=4,b=9,g=2; Cowling toy root lambda=4
# does not solve the coupled matrix. Frequencies squared have units s^-2.
toy=A.subs({a:4,b:9,g:2})
vals=s.solve(toy.det(),l)
assert vals==[(13-s.sqrt(41))/2,(13+s.sqrt(41))/2]
assert toy.det().subs(l,4)==-4
# Poles are not modes. Rational determinant's finite contour count.
z=s.symbols("z")
D=(z-1)*(z-2)/(z-3)
R=[s.residue(s.diff(D,z)/D,z,k) for k in (1,2,3)]
assert R==[1,1,-1] and sum(R)==1
# An isomorphism of the finite solution spaces must transport both
# differential/operator and boundary equations. Verify a toy non-orthogonal
# representation change with identical root polynomial.
T=s.Matrix([[2,1],[0,1]])
At=T*A*T.inv()
assert s.simplify(At.det()-d)==0
u=s.Matrix(s.symbols("u v"));B=s.Matrix([[1,0]])
assert s.simplify((B*T.inv())*(T*u)-B*u)==s.zeros(1,1)
out=dict(schema="ns_cowling.full_gr.g00.scope_math.v1",status="EXACT_TOY_CHECKED",sympy=s.__version__,
    coupled_characteristic=str(d),projected_root="lam=a",full_at_projected_root=str(d.subs(l,a)),
    concrete_eigenvalues=[str(v) for v in vals],concrete_full_residual_at_projected_root="-4",
    rational_log_derivative_residues=[int(x) for x in R],root_minus_pole_count=int(sum(R)),
    finite_similarity_and_boundary_transport_exact=True,
    scope="finite algebraic counterexamples to unsupported inference; no stellar roots, no general completeness theorem")
Path(sys.argv[1]).write_text(json.dumps(out,indent=2)+"\n")
print(json.dumps(out,indent=2))
