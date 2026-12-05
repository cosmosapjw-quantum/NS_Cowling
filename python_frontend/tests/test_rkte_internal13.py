import os,json
from pathlib import Path
import numpy as np,pytest
from scipy.linalg import eigh
from scipy.special import expit
from compose_eos.rkte_multilepton import BaryonFit,massive,muon_at_density
from compose_eos.rkte_spectral_urca import spectral,ray_shells,segment,phase_density,nodes,CK
from compose_eos.rkte_collision_cell import balances,gram_generator,effective_matter,stable_effective

def test_gas_susceptibility():
    T=2.4;mu=170.;h=1e-3;v=massive(T,mu)
    np.testing.assert_allclose((massive(T,mu+h)[0]-massive(T,mu-h)[0])/(2*h),v[3],rtol=2e-8)
    z,_=muon_at_density(v[0],T)
    np.testing.assert_allclose(z,mu,rtol=1e-10)

def test_sphere():
    R=2.5;xx=np.linspace(0,R,31);j=np.full((30,3,2),1200.);chi=np.full_like(j,4000.);g=np.ones(30)
    for b2 in [0.,.3,R*R*.9,R*R]:
        f,n=ray_shells(xx,g,j,chi,b2)
        expected=1200/5200*(-np.expm1(-5200*2*np.sqrt(R*R-b2)/CK))
        np.testing.assert_allclose(f,expected,rtol=1e-13,atol=1e-15)
        np.testing.assert_allclose(n.sum(0),f,atol=1e-14)
        assert np.all((f>=0)&(f<=1))
    # Independent analytic integral at moderate optical thickness (avoid cancellation in thin limit).
    j*=20;chi*=20;k=104000/CK;b2,w=nodes(np.linspace(0,R*R,21),16)
    integ=sum(wi*ray_shells(xx,g,j,chi,b)[0][0,0] for b,wi in zip(b2,w))
    exact=(1200/5200)*(R**2-(1-(1+2*k*R)*np.exp(-2*k*R))/(2*k*k))
    assert abs(integ/exact-1)<3e-6

def test_collision():
    T=2.;H=np.array([[20.,.4,.3],[.4,120.,20.],[.3,20.,150.]])
    E=np.array([3.,7.,4.,8.,6.,5.,10.,9.]);fl=np.array([0,0,1,1,0,1,0,1]);sg=np.array([1,-1,1,-1,1,1,-1,-1])
    a=np.linspace(.001,.004,8);j=np.geomspace(.1,100,8);chi=j*np.exp(E/T)
    f=.6*expit(-E/T)
    r=balances(T,np.zeros(2),E,a,fl,sg,j,chi,f)
    assert r['entropy']>=0 and r['energy_res']==0 and max(abs(r['lepton_res']))==0
    np.testing.assert_allclose(r['entropy'],r['entropy_from_rates'],rtol=1e-13)
    G,B,c,Q,Qi,d=gram_generator(T,H,E,a,fl,sg,j,chi)
    np.testing.assert_allclose(c@B,0,atol=1e-12)
    assert np.count_nonzero(abs(eigh(G,eigvals_only=True))<1e-9)==3
    for w in [0.,1.,100.,1e4]:
      for kappa in [0.,.01,100.]:
        g,b,*_=gram_generator(T,H,E,a,fl,sg,j,chi,kappa)
        m=stable_effective(b,w,kappa)
        assert eigh((m+m.conj().T)/2,eigvals_only=True)[0]>-1e-10
        np.testing.assert_allclose(m,effective_matter(g,w),rtol=1e-9,atol=1e-10)
    np.testing.assert_allclose(stable_effective(B,0.,0.),0,atol=1e-15)

@pytest.fixture(scope='module')
def model():
    d=os.environ.get('RKTE13_DATA')
    if not d:pytest.skip('source fixture required')
    p=Path(d);return BaryonFit(json.loads((p/'beta_slices.json').read_text()),np.load(p/'sfho_slices.npy'))

def test_matter_first_law(model):
    n=.55;T=2.1;Y=np.array([.054,.030]);h=1e-5;m=model.matter(n,T,*Y)
    assert abs((model.matter(n,T+h,*Y)['f']-model.matter(n,T-h,*Y)['f'])/(2*h)+m['s'])<1e-7
    assert abs((model.matter(n*np.exp(h),T,*Y)['f']-model.matter(n*np.exp(-h),T,*Y)['f'])/(2*h)-m['p']/n)<1e-6
    for i,k in enumerate(['mu_e','mu_mu']):
      y=np.eye(2)[i]*h
      np.testing.assert_allclose((model.matter(n,T,*(Y+y))['f']-model.matter(n,T,*(Y-y))['f'])/(2*h),m[k],atol=3e-6)
    z=model.isentrope(n,.08,True);assert abs(z['s']-.08)<1e-9 and abs(z['affinity'])<1e-8

def test_spectral_inverse():
    T=2.;m=np.array([600.,600.,105.658]);p=np.array([320.,250.,220.]);mu=np.hypot(m,p)
    for sign in [-1,1]:
        j,chi,e=spectral(T,m,mu,1.3,10.,sign,4,40.,True)
        assert j>0 and chi>0 and e<1e-12
        np.testing.assert_allclose(chi/j,np.exp((10.-sign*1.3)/T),rtol=1e-12)

def test_actual_campaign(model):
    p=Path(os.environ['RKTE13_DATA'])
    q=json.loads((p/'stellar_results.json').read_text());assert len(q)==4
    assert all(abs(r['star']['Mb']-2.1)<1e-7 and 0<r['cs2_min']<r['cs2_max']<1 for r in q)
    assert q[-1]['star']['R']<q[1]['star']['R']
    z=json.loads((p/'spectral_checks.json').read_text());assert len(z)==6
    assert max(r['relative_norm'] for r in z)<.02 and max(r['reciprocity'] for r in z)<1e-12
    a=json.loads((p/'cell_results.json').read_text());assert len(a)==2
    assert all(v['conservation_column_relative']<1e-12 and v['entropy_res']<1e-12 for v in a)
