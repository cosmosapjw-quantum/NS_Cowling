"""Algebraic checks of two-current linear response with exact symbols."""
import sympy as sy


def verify():
    s,a,b,c,u,v,x,y,z,L,J,N,ce,mu = sy.symbols("s a b c u v x y z L J N ce mu")
    I = sy.eye(2)
    H = sy.Matrix([[a,b],[b,c]])
    d = sy.Matrix([u,v])
    M = sy.Matrix([[L,J],[J,N]])
    F = s*I+M*H
    # Direct solution for departures from local equilibrium.
    strength = (d.T*H*d)[0]
    num = (d.T*H*F.adjugate()*d)[0]
    denom = ce*mu*F.det()+s*num
    gap = s*num/(ce*denom)
    # In unwhitened coordinates the mass matrix is I+d d^T H/(mu ce).
    B = F+s*d*d.T*H/(mu*ce)
    assert sy.cancel(denom-ce*mu*B.det())==0
    assert sy.cancel(gap-s*(d.T*H*B.inv()*d)[0]/(ce**2*mu))==0
    assert sy.simplify(sy.limit(gap,s,sy.oo)-strength/(ce*(mu*ce+strength)))==0
    # L_mu=0 with d_mu=0 and arbitrary shared baryon curvature b.
    single = gap.subs({N:0,J:0,v:0})
    cf = ce+a*u*u/mu
    assert sy.cancel(single-(1/ce-1/cf)*s/(s+L*a*ce/cf))==0
    # L_mu=0 alone does not imply a one-component equilibrium.
    rem = sy.limit(gap.subs({N:0,J:0}),s,0)
    assert sy.cancel(rem-(1/ce-1/(ce+(c-b*b/a)*v*v/mu)))==0
    K = sy.Matrix([[x,y],[y,z]])
    assert sy.expand((M*H).T*H-H*(M*H))==sy.zeros(2)
    assert sy.expand((K*M*K).T-K*M*K)==sy.zeros(2)


if __name__=="__main__":
    verify()
    print("seven identities checked, SymPy",sy.__version__)
