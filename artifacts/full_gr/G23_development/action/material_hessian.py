"""Exact material second variations from the densitized baryon current.

Coordinates have x^0=ct. The background metric and velocity here are the
local comoving physics expressed at a boosted velocity in a Cartesian tetrad.
"""
import json
import sympy as sp


def run():
    x = sp.Symbol("x")
    g = sp.diag(-1, 1, 1, 1)
    u = sp.Matrix([sp.Rational(5,4),sp.Rational(3,4),0,0])
    h = sp.Matrix([[2,1,-1,0],[1,3,0,1],[-1,0,2,1],[0,1,1,-1]])
    a = g.inv()*h
    trace = sp.trace(a)
    trace_square = sp.trace(a*a)
    velocity = (u.T*h*u)[0]
    volume_trace = trace+velocity
    d = sp.sqrt((sp.eye(4)+x*a).det())
    ratio = sp.sqrt(1-x*velocity)/d
    checks = []
    # n0=1 and epsilon(n)=n^gamma. Include the dust and stiff limits.
    for gamma in [sp.Integer(1), sp.Rational(4,3), sp.Rational(5,3), sp.Integer(2)]:
        direct = sp.diff(d*ratio**gamma,x,2).subs(x,0)
        formula = trace**2/4-trace_square/2+gamma*(
            -trace*volume_trace/2-velocity**2/2+trace_square/2+gamma*volume_trace**2/4)
        assert sp.simplify(direct-formula)==0
        checks.append({"gamma":str(gamma),"second_variation":str(direct),"residual":0})
    return checks


if __name__ == "__main__":
    print(json.dumps(run(),indent=2))
