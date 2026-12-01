import numpy as np
from scipy.special import expit
from numpy.polynomial.legendre import leggauss,legval
from compose_eos.rkte_nc_angular import rotation_projection,blocks,differential,angular_generator,source_moments
from compose_eos.rkte_nc_transport import scatter,nc_kernel,angular_matrix,phase_density
def test_project_reversible():
    c=np.r_[-1.,leggauss(16)[0],1.]
    P,rep=rotation_projection(c,8,192)
    assert P.min()>=0
    assert np.max(abs(P-P.transpose(0,2,1)))<1e-14
    assert np.max(abs(P.sum(-1)-1))<1e-14
    np.testing.assert_array_equal(P[0],np.eye(8)[:,::-1])
    np.testing.assert_array_equal(P[-1],np.eye(8))
    assert rep.max()<.002
def test_isotropic_quadrature():
    c,w=leggauss(64);P,_=rotation_projection(c,8,96)
    assert np.max(abs(np.einsum('q,qij->ij',w/2,P)-1/8))<.001
def test_projection_refines_first_moment():
    c=leggauss(16)[0];errors=[]
    for n in [4,8,16]:
        P,_=rotation_projection(c,n,192);m=(np.arange(n)+.5)*2/n-1
        errors.append(np.max(abs(P@m-c[:,None]*m[None,:])))
    assert errors[2]<errors[1]<errors[0]
def test_detailed_balance_and_null():
    E=np.array([1.,3.,6.,11.]);w=np.ones(4);T=2.
    c,Kc,db=differential(.3,.09,T,[700.,650.],E,w)
    K,g,_=nc_kernel(.3,.09,T,[700.,650.],E,w)
    np.testing.assert_allclose(Kc.sum(-1),K,rtol=1e-13,atol=1e-10)
    P,_=rotation_projection(c,8)
    B=blocks(Kc,P);W=np.repeat(w*E**2,8);eq=np.repeat(expit(-E/T),8);G=B.T*W[None,:]/W[:,None]
    assert max(abs(scatter(eq,B,G)))/B.max()<1e-13
    v=np.linspace(.03,.8,len(eq));r=scatter(v,B,G)
    assert abs(W@r)/np.sum(abs(W*r))<1e-13
    for l in range(5):
        H=angular_generator(Kc,c,E,w,T,l);q=np.linalg.eigvalsh(H)
        assert q[0]>=-1e-12*q[-1]
        if l==0: assert abs(q[0])<1e-12*q[-1]
        if l==1: np.testing.assert_allclose(H,angular_generator(Kc,c,E,w,T,l,True),rtol=1e-13,atol=1e-10)
def test_source_sign_and_angle():
    E=np.array([2.,5.]);w=np.ones(2);f=np.tile([.1,.2,.3,.4],(2,1));B=np.zeros((8,8))
    q,p,nc=source_moments(f,B,np.zeros(2),np.ones(2),E,w,1.)
    assert q>0 and p>0 and nc==0
    assert p<q
def test_source_equilibrium():
    E=np.array([2.,5.]);w=np.ones(2);eq=np.repeat(expit(-E[:,None]/2),4,axis=1)
    j=expit(-E/2);chi=1-j
    np.testing.assert_allclose(source_moments(eq,np.zeros((8,8)),j,chi,E,w,1),0,atol=1e-22)
