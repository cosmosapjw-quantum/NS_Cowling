"""A non-gauge, stationary linearized isothermal GR solution in Lorenz gauge.

Every perturbation has common radial factor r**s. Keep s formal and reduce
residual numerators modulo its indicial equation, valid for both roots.
"""
from functools import lru_cache
import json
import sympy as sp


def run():
    t,r,z,phi = sp.symbols("t r z phi")
    s, v = sp.symbols("s v")
    indicial = 2*s**2+3*s+7
    coords = [t,r,z,phi]
    ix = range(4)
    def d(value,i,pert=False):
        return sp.diff(value,coords[i])+(s*value/r if i==1 and pert else 0)
    def zero(value):
        num,den = sp.fraction(sp.cancel(value))
        assert sp.gcd(den,indicial,s).as_expr() == 1
        return sp.cancel(sp.rem(num,indicial,s)) == 0
    g = sp.diag(-r,sp.Rational(7,4),r*r/(1-z*z),r*r*(1-z*z))
    inv = g.inv()
    B = 2*(s+1)/3
    dPhi = 7*(2+B/2)/(4*s)
    # Schwarzschild areal gauge family with delta m/r=r**s.
    bare = sp.diag(-2*r*dPhi,sp.Rational(49,8),0,0)
    # Coordinate change v^r=v*r**(s+1) changes h and xi oppositely.
    h = bare+sp.Matrix(4,4,lambda a,b:
        v*r*d(g[a,b],1)+g[1,b]*d(v*r,a,True)+g[a,1]*d(v*r,b,True))
    @lru_cache(None)
    def gamma(a,b,c):
        return sp.cancel(sum(inv[a,e]*(d(g[b,e],c)+d(g[c,e],b)-d(g[b,c],e))
                         for e in ix)/2)
    hbar = h-g*sp.trace(inv*h)/2
    def Z(b):
        return sp.cancel(sum(inv[a,c]*(d(hbar[a,b],c,True)
            -sum(gamma(e,c,a)*hbar[e,b]+gamma(e,c,b)*hbar[a,e] for e in ix))
            for a in ix for c in ix))
    constraints = [Z(b) for b in ix]
    assert constraints[1] != 0
    vstar = sp.solve(constraints[1],v)[0]
    assert all(zero(q.subs(v,vstar)) for q in constraints)
    h = h.subs(v,vstar).applyfunc(sp.cancel)
    xi_r = (-(21*B+7)/(4*(s+sp.Rational(3,2)))-vstar)*r  # contravariant radial displacement
    H = h+sp.Matrix(4,4,lambda a,b:
        xi_r*d(g[a,b],1)+g[1,b]*d(xi_r,a,True)+g[a,1]*d(xi_r,b,True))
    ntrace = -sum(inv[i,i]*H[i,i] for i in [1,2,3])/2
    pr = 1/(7*r**2)
    dp = 4*pr*ntrace/3-xi_r*d(pr,1)
    assert zero(dp-B/r**2-vstar*r*d(pr,1))
    u0 = 1/sp.sqrt(r)
    du0 = u0**3*H[0,0]/2-xi_r*d(u0,1)
    assert zero(2*g[0,0]*u0*du0+h[0,0]*u0**2)
    # Covariant T for a static fluid, delta u_i=0 and delta u.u fixed.
    dT = sp.diag(-3*dp*g[0,0]-3*pr*h[0,0],
                  *[dp*g[i,i]+pr*h[i,i] for i in [1,2,3]])
    dinv = -(inv*h*inv).applyfunc(sp.cancel)
    @lru_cache(None)
    def C(a,b,c):
        return sp.cancel(sum(inv[a,e]*(d(h[b,e],c,True)+d(h[c,e],b,True)-d(h[b,c],e,True))
            +dinv[a,e]*(d(g[b,e],c)+d(g[c,e],b)-d(g[b,c],e)) for e in ix)/2)
    @lru_cache(None)
    def delta_Ric(a,b):
        return sp.cancel(sum(d(C(j,a,b),j,True)-d(C(j,j,a),b,True)
                    +sum(C(j,j,k)*gamma(k,a,b)+gamma(j,j,k)*C(k,a,b)
                         -C(j,b,k)*gamma(k,j,a)-gamma(j,b,k)*C(k,j,a) for k in ix)
                    for j in ix))
    # Background scalar R=0 for radiation, Ric_ab=T_ab.
    R = sp.diag(-3*pr*g[0,0],*[pr*g[i,i] for i in [1,2,3]])
    delta_R = sp.Matrix(4,4,delta_Ric)
    delta_scalar = sp.trace(inv*delta_R+dinv*R)
    residual = delta_R-g*delta_scalar/2-dT
    assert all(zero(q) for q in residual)
    # Independent geometric mass M_MS=R_areal*(1-grad R_areal squared)/2.
    dRad = h[3,3]/(2*r*(1-z*z))
    dm = (1-inv[1,1])*dRad/2-r*(dinv[1,1]+2*inv[1,1]*d(dRad,1,True))/2
    invariant_mass = sp.cancel((dm-sp.Rational(3,14)*dRad)/r)
    assert zero(invariant_mass-1)
    return {"background":"static isothermal p=epsilon/3 patch; r>0, |z|<1",
            "sector":"stationary monopole m=0, omega=0; two independent real profiles",
            "indicial_polynomial":str(indicial),"exponents":"(-3 +/- i sqrt(47))/4",
            "independent_Einstein_rows":10,"Lorenz_rows":4,"residuals_exactly_zero":True,
            "unit_gauge_invariant_mass":"(delta M_MS - 3 delta R_areal/14)/r^(s+1) = 1",
            "surface_or_global_mode":"not imposed"}


if __name__ == "__main__":
    print(json.dumps(run(),indent=2))
