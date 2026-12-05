import numpy as np
from scipy.linalg import expm
from compose_eos.rkte_thermochemical import thermal_rhs,event_tangent,storage_derivative,moving_cone_certificate,change_coordinates,metric_log_norm

def test_first_law():
    T=3.;n=.3;c=.14;ey=-9.;aff=10.;g=2.;q=80.
    dT,dy,loss,ds=thermal_rhs(T,n,c,ey,aff,g,q)
    assert abs(c*dT+ey*dy+loss)<1e-12
    assert abs(T*ds-aff*dy+loss)<1e-12

def test_event():
    F=np.array([-2.,1.]);P=np.array([[2.,3.],[5.,7.]])
    Z=event_tangent(P,F,np.array([1.,0.]));np.testing.assert_allclose(Z[0],0);np.testing.assert_allclose(Z[1],[6,8.5])

def test_covariance():
    rng=np.random.default_rng(405)
    for _ in range(100):
        A=rng.normal(size=(3,3));S=rng.normal(size=(3,3));S=S+S.T;D=rng.normal(size=(3,3));D=D+D.T
        Q=np.eye(3)+.1*rng.normal(size=(3,3));Qd=rng.normal(size=(3,3));U=np.linalg.inv(Q)
        a,s,sd=change_coordinates(A,S,D,Q,Qd)
        np.testing.assert_allclose(storage_derivative(a,s,sd),U.T@storage_derivative(A,S,D)@U,atol=1e-12)

def test_moving_cone_and_rotation():
    for t in np.linspace(0,1,100):
        a=np.exp(-3*t);S=np.diag([-a,2.]);D=np.diag([3*a,0.]);assert moving_cone_certificate(S,np.eye(2),D,a-1.5)>=-1e-12
    J=np.array([[0,-1.],[1.,0.]]);D=np.diag([-1.,1.]);eps=.01;w=np.pi/2
    x=expm(w*J)@expm(-eps*D-w*J)@np.array([1.,0.]);S=expm(w*J)@D@expm(-w*J)
    assert x@S@x>0

def test_log_norm():
    A=np.array([[-1.,5.],[0.,-1.]]);W=np.eye(2)
    assert np.isclose(metric_log_norm(A,W,W*0),1.5)
    assert np.linalg.norm(expm(A),2)<=np.exp(metric_log_norm(A,W,W*0))
