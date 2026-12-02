"""Differentiate a moving Schwarzschild worldtube by two constructions."""
import json
from functools import lru_cache
import sympy as sp


def run():
    t,r,z,phi,M,omega = sp.symbols("t r z phi M omega", real=True)
    coords = [t,r,z,phi]
    tangents = [0,2,3]
    ix = range(4)
    f = 1-2*M/r
    g = sp.diag(-f,1/f,r**2/(1-z**2),r**2*(1-z**2))
    inv = g.inv()
    # Y = (1-z^2) exp(2 i phi-i omega t), with common Fourier factor stripped.
    y = 1-z*z
    def d(v,i,w=False):
        if w and i in (0,3):
            return sp.I*(-omega if i==0 else 2)*v
        return sp.diff(v,coords[i])
    @lru_cache(None)
    def gamma(a,b,c):
        return sp.factor(sum(inv[a,e]*(d(g[e,c],b)+d(g[b,e],c)-d(g[b,c],e))
                             for e in ix)/2)
    # Pull back the fixed vacuum metric with xi^r=Y, extending Y independent of r.
    h = sp.Matrix(4,4,lambda a,b: y*d(g[a,b],1)+g[a,1]*d(y,b,True)+g[b,1]*d(y,a,True))
    dinv = -inv*h*inv
    def delta_gamma_r(a,b):
        return sum(inv[1,e]*(d(h[e,b],a,True)+d(h[a,e],b,True)-d(h[a,b],e,True))
            +dinv[1,e]*(d(g[e,b],a)+d(g[a,e],b)-d(g[a,b],e)) for e in ix)/2
    count = omitted_fail = nonzero = 0
    for i,a in enumerate(tangents):
        for b in tangents[i:]:
            # All variations below are divided by background n_r=1/sqrt(f).
            # Direct embedding X=(t,R+lambda Y,z,phi), K=-n.(ddX+Gamma dX dX).
            dlog_nr = y*d(g[1,1],1)/(2*g[1,1])
            dr_connection = y*d(gamma(1,a,b),1)
            direct = (-dlog_nr*gamma(1,a,b)-dr_connection-d(d(y,a,True),b,True)
                -gamma(1,1,b)*d(y,a,True)-gamma(1,a,1)*d(y,b,True)
                +sum(gamma(e,a,b)*d(y,e,True) for e in tangents))
            # Fixed pulled-back surface, K_AB=-n_r Gamma^r_AB.
            normal_term = -f*h[1,1]*gamma(1,a,b)/2
            predicted = normal_term-delta_gamma_r(a,b)
            assert sp.cancel(direct-predicted)==0
            omitted_fail += sp.cancel(direct+delta_gamma_r(a,b)) != 0
            nonzero += sp.cancel(direct)!=0
            count += 1
    assert omitted_fail == 3 and nonzero == 6
    return {"moving_embedding_amplitude":"(1-z^2) exp(2 i phi - i omega t)",
            "r_domain":"R>2M, -1<z<1", "background":"Schwarzschild exterior patch",
            "independent_K_components":count,"nonzero_delta_K_components":nonzero,
            "residual":0,"failures_if_normal_variation_omitted":omitted_fail}


if __name__ == "__main__":
    print(json.dumps(run(),indent=2))
