"""Exact ell=2 LD center indicial polynomial for the regular basis."""
import sympy as sp

h1, k, w, x = state = sp.symbols("H1 K W X")
t, a, h, g = sp.symbols("frequency_squared exp_phi H_c g_1", nonzero=True)
v = (a*x - g*a*a*w - a*a*k/2)/t
rhs = sp.Matrix([
    -3*h1 + 2*k - 16*sp.pi*h*v,
    3*h1 - 2*k - 8*sp.pi*h*w,
    -3*w - 6*v,
    -2*x + a*(sp.Rational(3, 2)*h1 - 6*g*v - (4*sp.pi*h + t/a**2 + g)*w),
])
poly = rhs.jacobian(state).charpoly()
lam = poly.gen
assert sp.factor(poly.as_expr()) == lam**2*(lam+5)**2
print("char(lambda) =", sp.factor(poly.as_expr()), "det(2I-A0) =", poly.eval(2))
