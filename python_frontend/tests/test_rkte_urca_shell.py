import numpy as np
from compose_eos.rkte_urca_shell import ShellKernel, phase, angular_exact, tail_exponents, tail_lp, mu_net, mu_slope, MREF
from compose_eos.rkte_rate_sensitivity import modulus

def test_shell_identity_and_derivative():
    k=ShellKernel(8,20,40)
    v=[.53,.32,.999]
    a=k.response(0,v)
    np.testing.assert_allclose(a[3],.5,rtol=5e-5)
    assert a[2]<0
    for m in [-7.,3.]:
        z=k.response(m,v)
        np.testing.assert_allclose(z[3]+k.response(-m,v)[3],1,rtol=5e-5)
        fd=(k.response(m,v,.001)[2]-k.response(m,v,-.001)[2])/.002
        np.testing.assert_allclose(fd,z[3],rtol=5e-5)
def test_angular_and_tail():
    p=np.array([2.,3.,4.]); z=np.ones(3)*.1; pp=np.ones(3)*1.5; pl=np.ones(3)*1.5
    np.testing.assert_allclose(angular_exact(p,pp,pl,z)*z*z,phase(z,pp+pl-p)[0],atol=1e-14)
    v=[.53,.32,.999]; a=tail_exponents(v)
    np.testing.assert_allclose(a,[tail_lp(v,1),tail_lp(v,-1)])
def test_mu_and_composition_consumer():
    np.testing.assert_allclose(MREF,367*np.pi**6/1512,rtol=1e-12)
    np.testing.assert_allclose(mu_slope(0),1,atol=1e-13)
    assert mu_net(1)>0
    k=ShellKernel(6,16,40)
    g=k.response(0,[.53,.32,.999])[3]
    q={key:np.array([val]) for key,val in dict(n=1.,nu=-.3,H11=3.,H22=4.,H12=.7,d1=.2,d2=.5,Kf=3.).items()}
    rates=np.array([[g,.2,.01,.02]])
    s=.03; M=np.diag([g+.01,.22]); H=np.array([[3.,.7],[.7,4.]]);d=np.array([.2,.5])
    ref=3-d@np.linalg.solve(s*np.exp(.3)*np.eye(2)+M@H,M@d)
    np.testing.assert_allclose(modulus(q,s,rates),ref,rtol=1e-12)
