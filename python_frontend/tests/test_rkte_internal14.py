import os,json
from pathlib import Path
import numpy as np,pytest
from scipy.special import expit
from scipy.integrate import quad
from compose_eos.rkte_nc_transport import (nc_kernel,angular_matrix,streaming,solve,pair_entropy,mu_spectrum,phase_density,CK)
from compose_eos.rkte_nc_ray import geometry,sweep,solve_ray
from compose_eos.rkte_nc_cell import nc_columns,decompose,memory
from compose_eos.rkte_collision_cell import gram_generator
from compose_eos.rkte_spectral_urca import nodes
from compose_eos.rkte_urca_shell import f5

def test_streaming_identity():
    a=np.linspace(0,2,15)**2;v=np.diff(np.linspace(0,2,15)**3)/3;nmu=8;ne=3
    S,mu=streaming(a,v,nmu,ne)
    f=np.random.default_rng(14).random((len(v),ne,nmu));R=(S@f.ravel()).reshape(f.shape)
    np.testing.assert_allclose(np.sum(v[:,None]*R.mean(2),axis=0),CK*a[-1]*np.mean(np.maximum(mu,0)*f[-1],axis=1),rtol=1e-12)
    c=(S@np.ones(f.size)).reshape(f.shape);assert np.max(abs(c[:-1]))<1e-8

def test_nc_reciprocity_and_entropy():
    E=np.array([2.,4.,8.,12.]);w=np.array([.5,1.,1.5,2.]);T=2.
    K,g,db=nc_kernel(.5,.08,T,[600.,500.],E,w)
    W=w*phase_density(E);f=expit(-E/T)
    G=K.T*W[None,:]/W[:,None]
    np.testing.assert_allclose((1-f)*(G@f),f*(K@(1-f)),rtol=2e-13)
    assert db<1e-10 and np.all(K>=0)
    p=pair_entropy(K,W,E,T,.7*f+.02*np.exp(-E/6.))
    assert p['entropy']>=0 and abs(p['number'])<1e-14
    np.testing.assert_allclose(p['entropy'],p['pair_entropy'],rtol=2e-12)

def test_angular_closure():
    K=np.array([[2.,3.],[4.,5.]])
    g=np.array([[.8,-.9],[-.9,.1]])
    n=8;mu=(np.arange(n)+.5)*2/n-1
    a=angular_matrix(K,g,n,'matched')
    for i in range(2):
      for j in range(2):
        P=a[i*n:(i+1)*n,j*n:(j+1)*n]/K[i,j]
        assert np.min(P)>=0
        np.testing.assert_allclose(P.sum(1),1)
        np.testing.assert_allclose(P@mu,g[i,j]*mu,atol=1e-14)

def test_exact_sphere():
    R=2.;r=np.linspace(0,R,129);A=r*r;V=np.diff(r**3)/3;al=np.ones(len(V))
    E=np.array([3.,6.]);w=np.ones(2);j=np.full((len(V),2),.3*CK);chi=np.full_like(j,.7*CK)
    L,bw,vol=geometry(A,V,al,8);mean,F,net=sweep(L,bw,j,chi)
    exact=.3*(R*R-(1-(1+2*R)*np.exp(-2*R))/2)
    np.testing.assert_allclose(F,exact,rtol=2e-9)
    K=np.zeros((len(V),2,2));g=K.copy()
    f,ff,cc,sc,out=solve(A,V,al,E,w,j,chi,K,g,16)
    assert out['energy_balance_relative']<1e-12
    ray=solve_ray(A,V,al,E,w,j,chi,K,8)
    assert abs(out['energy']/ray[-1]['energy']-1)<.02

def test_time_balance():
    r=np.linspace(0,2,17);A=r*r;V=np.diff(r**3)/3;al=np.ones(len(V))
    E=np.array([2.,5.]);w=np.ones(2);j=np.ones((len(V),2))*1e5;chi=j*2
    K=np.zeros((len(V),2,2));f0=np.full((len(V),2,4),.1)
    f,F,cc,sc,o=solve(A,V,al,E,w,j,chi,K,K,4,old=f0,dt=1e-4,tol=1e-13)
    assert o['energy_balance_relative']<1e-12 and o['number_balance_relative']<1e-12
    assert np.all((f>=0)&(f<=1))

def test_mu_spectrum():
    T=2.;E,w=nodes(np.array([0.,.5,1.,2.,4.,8.,16.,32.,64.])*T,12)
    j,c,p,r=mu_spectrum(.5,T,.08,.05,[550.,500.],1e-12,.3,E,-1)
    np.testing.assert_allclose(c/j,np.exp((E+.3)/T),rtol=1e-13)
    exact=p*(1+r)*quad(lambda z:z*z*f5(z+.3/T),0,100)[0]
    np.testing.assert_allclose(np.dot(w,phase_density(E)*j),exact,rtol=1e-9)

def test_nc_gram():
    T=2.;H=np.diag([10.,100.,150.]);E=np.array([2.,4.,8.,12.]);a=np.array([.001,.002,.003,.004]);N=len(E)
    K,g,db=nc_kernel(.5,.08,T,[600.,500.],E,np.ones(N))
    # use the actual phase measure for consistency with K
    a=phase_density(E)/.5
    Es=np.tile(E,4);aa=np.tile(a,4);fl=np.repeat([0,0,1,1],N);sg=np.repeat([1,-1,1,-1],N)
    j=np.ones(len(Es))*1e3;chi=j*np.exp(Es/T)
    G,B,C,Q,Qi,den=gram_generator(T,H,Es,aa,fl,sg,j,chi)
    b,err=nc_columns(T,H,E,a,K,Q,den);G=G+b@b.T
    assert np.linalg.norm(C@b)/(np.linalg.norm(C)*np.linalg.norm(b))<1e-12
    ev,W,S=decompose(G);assert np.linalg.norm(S)/np.linalg.norm(G[:3,:3])<1e-10
    for z in [1j,100j,10000j,5+20j]:
        p=memory(ev,W,S,z)
        q=G[:3,:3]-G[:3,3:]@np.linalg.solve(G[3:,3:]+z*np.eye(len(ev)),G[3:,:3])
        assert np.linalg.norm(p-q)/np.linalg.norm(G[:3,:3])<1e-10
        assert np.linalg.eigvalsh((p+p.conj().T)/2)[0]>-1e-9

def test_actual_campaign():
    p=Path(os.environ.get('RKTE14_DATA','/nonexistent'))
    if not p.exists():pytest.skip('source-backed fixture required')
    s=json.loads((p/'campaign.json').read_text());r=json.loads((p/'ray_campaign.json').read_text())
    assert len(s)==10 and len(r)==8
    assert max(v['energy_balance_relative'] for x in s for v in x['species'])<1e-9
    assert max(v['energy_balance_relative'] for x in r for v in x['species'])<1e-8
    assert max(v['nc_shell_number_relative'] for x in s for v in x['species'])<1e-10
    for N,K in [(16,2),(16,4),(16,8),(32,4)]:
        z=json.loads((p/f'transient_N{N}_K{K}.json').read_text())
        assert len(z)==K and z[-1]['t']==.04
        assert max(x['relative_budget'] for x in z)<1e-8
        assert max(x['lepton_scale_rel'] for x in z)<1e-8
    c=json.loads((p/'cell_nc_results.json').read_text());assert len(c)==2 and max(x['derivative_rel'] for x in c)<1e-8
