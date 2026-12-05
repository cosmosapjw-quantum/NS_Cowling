import os,json
from pathlib import Path
import numpy as np,pytest
from scipy.special import expit
from scipy.linalg import eigvalsh
from compose_eos.rkte_radiation_force import *
from compose_eos.rkte_moving_cell import *
from compose_eos.rkte_spectral_urca import nodes
from compose_eos.rkte_multilepton import BaryonFit

def test_lorentz_moment():
    T=2.;E,w=nodes(np.array([0.,.5,1.,2.,4.,8.,16.,32.,64.,96.])*T,20)
    m,v=gauss(64);en=E[:,None];mu=m[None,:];W=w[:,None]*phase_density(en)*v[None,:]/2
    a=6*T**4/(2*np.pi**2*HC**3)
    for b in [-.6,0.,.08,.3]:
        ep,_,D=boost(en,mu,b);j=D*np.exp(-ep/T);g=1/np.sqrt(1-b*b)
        np.testing.assert_allclose([np.sum(W*en*j),np.sum(W*en*mu*j)],g*a*np.array([1,b]),atol=1e-19,rtol=1e-12)

def test_moving_nc():
    E=np.array([2.,4.,8.,12.]);w=np.array([.5,1.,1.5,2.]);N=6;W=np.repeat(w*phase_density(E)/N,N);en=np.repeat(E,N);mu=np.tile(polar(N),len(E))
    for b in [-.2,0.,.2]:
        K,db=angular_kernel(.5,.08,2.,[600.,500.],E,w,N,b)
        ec,_,D=boost(en,mu,b);f=expit(-ec/2.)
        assert db<1e-10 and min(K.ravel())>=0
        C=collision(f,np.zeros_like(f),np.zeros_like(f),K,W)
        assert max(abs(C))/max(K.ravel())<1e-12
        f*=.7;j=D*np.exp(-ec/2.)*1e3;chi=D*1e3
        v=source_entropy(f,j,chi,K,W,ec,2.,0.,1)
        assert v[0]>0
        np.testing.assert_allclose(v[0],v[1],rtol=1e-12)

def test_collision_derivative():
    rng=np.random.default_rng(15);N=10;f=rng.uniform(.1,.8,N);W=rng.uniform(.1,2,N)
    j=rng.uniform(1,30,N);c=rng.uniform(1,30,N);K=rng.uniform(0,20,(N,N));v=rng.normal(size=N)
    C,J=collision(f,j,c,K,W,True);h=1e-5
    d=(collision(f+h*v,j,c,K,W)-collision(f-h*v,j,c,K,W))/(2*h)
    np.testing.assert_allclose(d,J@v,rtol=1e-9,atol=1e-8)
    assert abs(W@collision(f,j*0,c*0,K,W))<1e-12

def test_closed_port():
    E=np.array([2.,4.,8.,12.]);w=np.ones(4);N=6;T=2.;K,db=angular_kernel(.5,.08,T,[600.,500.],E,w,N)
    j=np.ones(len(E))*1e3;c=j*np.exp(E/T);z=closed_port(E,w,N,T,600.,j,c,K)
    assert z['asym']<1e-12 and z['null']<1e-12
    assert eigvalsh(z['block'])[0]>-1e-7
    for s in [1j,1000j,1e4j,1e7j,2+10j]:
        A=z['A'];g=z['g'];x=port_response(z['ev'],z['pr'],s)
        y=g@A@g-g@A@np.linalg.solve(A+s*np.eye(len(g)),A@g)
        assert abs(x-y)/z['bare']<1e-10 and x.real>=0
        assert x.real<=z['bare']*(1+1e-12)
    assert port_response(np.array([0.,1.]),np.ones(2),0.)==0.

def test_thermal_inertia():
    T=2.;E,w=nodes(np.array([0.,.5,1.,2.,4.,8.,16.,32.,64.])*T,12);N=8
    K=np.zeros((len(E)*N,)*2);j=np.ones(len(E));c=j*np.exp(E/T)
    z=closed_port(E,w,N,T,600.,j,c,K)
    np.testing.assert_allclose(z['rad_inertia']/z['rho'],4/3*(1-1/N**2),rtol=1e-10)

def test_cell_be():
    E=np.array([2.,4.,8.,12.]);w=np.ones(4);N=4;W=np.repeat(w*phase_density(E)/N,N);en=np.repeat(E,N);mu=np.tile(polar(N),len(E))
    K,_=angular_kernel(.5,.08,2.,[600.,500.],E,w,N,.08)
    ec,_,D=boost(en,mu,.08);j=D*np.exp(-ec/2)*1000;chi=D*1000
    f0=.6*expit(-en/2);f,r=be_cell(f0,j,chi,K,W,2e-4)
    assert np.all((f>0)&(f<1))
    np.testing.assert_allclose(f-f0,2e-4*collision(f,j,chi,K,W),atol=1e-11)
    a,b=source_entropy(f,j,chi,K,W,ec,2.,0.,1);assert a>=0
    np.testing.assert_allclose(a,b,rtol=1e-12)

@pytest.fixture(scope='module')
def fixture():
    p=Path(os.environ.get('RKTE15_DATA','/nonexistent'))
    if not p.exists():pytest.skip('source-locked input required')
    return p,BaryonFit(json.load(open(p/'beta_slices.json')),np.load(p/'sfho_slices.npy'))

def test_matter_conservative_identity(fixture):
    p,M=fixture;n=.55;T=2.1;Y=np.array([.054,.03]);beta=.12
    D,E,S,Q=primitives_to_conserved(M,n,T,Y,beta)
    n0,t,y,b,r=recover(M,D,E,S,Q,[.11,2.])
    np.testing.assert_allclose([n0,t,*y,b],[n,T,*Y,beta],atol=1e-9)
    def f(x):
        b,t,ye,ym=x;n=D*np.sqrt(1-b*b);y=np.array([ye,ym]);a=M.matter(n,t,*y)
        _,e,s,_=primitives_to_conserved(M,n,t,y,b)
        return np.array([e,s,a['s']])
    x=np.r_[beta,T,Y];a=M.matter(n,T,*Y);h=1e-5
    for k in range(4):
        v=np.eye(4)[k];d=(f(x+h*v)-f(x-h*v))/(2*h)
        mu= a['mu_e'] if k==2 else a['mu_mu'] if k==3 else 0.
        np.testing.assert_allclose(d[0]-beta*d[1],n*(T*d[2]+mu),rtol=2e-6,atol=2e-7)

def test_actual_campaign(fixture):
    p,M=fixture
    a=json.load(open(p/'force_results.json'));assert len(a)==2
    assert all(v['root']['success'] and v['root']['residual']<1e-10 for v in a)
    assert max(q['momentum_res'] for v in a for q in v['static_checks'])<1e-10
    assert max(q['ward'] for v in a for q in v['local'])<1e-4
    b=json.load(open(p/'moving_cells.json'));assert len(b)==3
    for v in b:
        assert len(v['records'])==v['steps'] and v['records'][-1]['t']==.0002
        assert max(abs(q['energy_res']) for q in v['records'])<1e-11
        assert max(abs(q['momentum_res']) for q in v['records'])<1e-11
        assert max(max(abs(x) for x in q['flavor_res']) for q in v['records'])<1e-14
        assert min(q['entropy_increment'] for q in v['records'])>0
    c=json.load(open(p/'derivative_checks.json'))
    assert max(max(q['momentum_rel']) for v in c['direct'] for q in v['checks'])<1e-4
    assert max(v['momentum_rel'] for v in c['lorentz'])<1e-12
