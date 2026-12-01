import os,numpy as np,pytest
from scipy.linalg import eigh
from compose_eos.rkte_radial_momentum import System,low_frequency_error_bound,moving_energy_rate,CK
from compose_eos.rkte_neutrino_kinetics import response,blocking,mu_gas,share
from compose_eos.rkte_transported_radial import hats

def test_hats_partition():
    x=np.linspace(0,1,1001);k=np.r_[np.linspace(0,.94,17),.97,.99,1.]
    h=hats(x,k);np.testing.assert_allclose(h.sum(axis=1),1,atol=1e-14)
    np.testing.assert_allclose(h@k,x,atol=1e-14)

def test_energy_identity():
    M=np.array([[2.,.1],[.1,1.]]);Md=np.diag([.03,-.01]);K=np.array([[3.,.4],[.4,2.]])
    Kd=np.diag([.01,.02]);C=np.array([[.3,.2],[-.1,.4]])
    q=np.array([.6,-.2]);v=np.array([.8,.4]);u=np.array([.2,.1]);p=M@v
    def energy(t):
        m=M+t*Md;k=K+t*Kd;Q=q+t*v;P=p-t*CK**2*(K@q+C@u)
        return .5*(P@np.linalg.solve(m,P)/CK**2+Q@k@Q)
    h=1e-8
    np.testing.assert_allclose((energy(h)-energy(-h))/(2*h),moving_energy_rate(q,v,u,C,Md,Kd),rtol=2e-6,atol=1e-7)

def test_resolvent_bound():
    M=np.array([[2.,.1],[.1,1.]]);K=np.array([[3.,.4],[.4,2.]])
    C=np.array([.4,1.]);q0=-np.linalg.solve(K,C);omega=CK*np.sqrt(eigh(K,M,eigvals_only=True)[0])
    for s in [.1*omega, .5j*omega, .7*omega*(.6+.8j)]:
        q=-np.linalg.solve(K+(s/CK)**2*M,C);d=q-q0
        assert np.sqrt(np.real(d.conj()@K@d)/(q0@K@q0))<=low_frequency_error_bound(s,omega)+1e-13
    with pytest.raises(ValueError):low_frequency_error_bound(omega,omega)

def test_neutrino_reciprocity():
    n=.4;m=500.;T=2.;q=20.;omega=np.array([1.,4.,8.])
    v=response(n,m,T,q,omega,40);a=response(n,m,T,q,-omega,40)
    np.testing.assert_allclose(a,v*np.exp(-omega/T),rtol=1e-10)
    x,w=np.polynomial.legendre.leggauss(160)
    s=q*np.dot(w,response(n,m,T,np.full_like(x,q),q*x,40));static=blocking(n,m,T,[q],64)[0][0]
    assert abs(s/static-1)<.003

def test_lepton_sharing():
    a=share(.692,.094,2.63);assert a['charge_error']<1e-10 and a['Ymu']>0 and a['sharing_hessian']>0
    assert abs(a['Ye']+a['Ymu']-.094)<1e-10
    mu=a['mu'];h=1e-3;T=2.63
    d=(mu_gas(T,mu+h)[0]-mu_gas(T,mu-h)[0])/(2*h)
    np.testing.assert_allclose(d,mu_gas(T,mu)[3],rtol=1e-7)

def test_source_backed_momentum():
    path=os.environ.get('RKTE11_BLOCKS')
    if not path:pytest.skip('explicit Internal11 blocks required')
    s=System(path);assert s.k==6
    f=s.acoustic(0.)
    assert len(f)==6 and 2500<f[0][1]<2550 and f[0][0]<0
    r,z,out=s.run('Y',2e-8)
    assert abs(out['central_Y']-.681)<.01 and out['energy_res']<1e-6
    u,q=s.reduced(s.initial('Y')[2*s.k:],r[:,0])
    assert np.linalg.norm(z[-1,2*s.k:2*s.k+s.u]-u[-1])/np.linalg.norm(u[-1])<1e-7
