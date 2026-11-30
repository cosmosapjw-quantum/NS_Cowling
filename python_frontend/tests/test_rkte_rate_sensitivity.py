import numpy as np
from compose_eos.rkte_rate_sensitivity import proton_reduction, mobilities, modulus
from compose_eos.internal_response import passive_response
def test_proton_reduction():
    d,m=proton_reduction(np.array([.01,.1,.3]),.1)
    assert 0<d[0]<1 and 0<m[0]<1
    np.testing.assert_allclose(d[1:],1)
    np.testing.assert_allclose(m[1:],1)
def test_small_rates_against_original():
    q={k:np.array([v]) for k,v in dict(n=1.,nu=-.3,H11=3.,H22=4.,H12=.7,d1=.2,d2=.5,Kf=3.,DUe=1.,DUmu=0.,DUe0=1.,DUmu0=1.,margin_e=5.,margin_mu=-.1,MUe=.01,MUmu=.02).items()}
    for T in [.005,.01,.03,.1]:
        for width in [0,.25,1.]:
            rates=mobilities(q,T,width,.3)
            for s in [1e-25,1e-10,1e-3,1.]:
                d=np.array([.2,.5]); H=np.array([[3.,.7],[.7,4.]])
                M=np.diag([rates[0,0]+rates[0,2],rates[0,1]+rates[0,3]])
                ref=3-d@np.linalg.solve(s*np.exp(.3)*np.eye(2)+M@H,M@d)
                np.testing.assert_allclose(modulus(q,s,rates),ref,rtol=1e-12)
