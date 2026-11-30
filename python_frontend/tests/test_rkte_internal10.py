import os,json,numpy as np,pytest
from pathlib import Path
from compose_eos.rkte_helmholtz import HelmholtzEOS,electron
from compose_eos.rkte_helmholtz_fast import FastHelmholtzEOS
from compose_eos.rkte_lagrangian_star import star,MSKM

def test_massless_lepton_first_law():
    n=.4;Y=.07;T=2.;h=1e-5
    mu,f,p,s=electron(n,Y,T)
    _,fp,_,_=electron(n,Y,T+h);_,fm,_,_=electron(n,Y,T-h)
    assert abs((fp-fm)/(2*h)+s)<1e-7
    _,fp,_,_=electron(n,Y+h,T);_,fm,_,_=electron(n,Y-h,T)
    assert abs((fp-fm)/(2*h)-mu)<1e-5
    _,fp,_,_=electron(n*np.exp(h),Y,T);_,fm,_,_=electron(n*np.exp(-h),Y,T)
    assert abs((fp-fm)/(2*h)-p/n)<1e-6

@pytest.fixture(scope='module')
def model():
    d=os.environ.get('RKTE10_DATA')
    if not d:pytest.skip('explicit source-locked Internal10 fixture required')
    p=Path(d);rows=json.loads((p/'beta_slices.json').read_text());raw=np.load(p/'sfho_slices.npy')
    return HelmholtzEOS(rows,raw,degree=9),rows,raw

def test_legendre_derivatives(model):
    e,_,_=model
    for n,s,Y in [(.16,.06,.055),(.25,.08,.06),(.45,.09,.07),(.69,.08,.072),(.89,.06,.095)]:
        z=e.scalar(n,s,Y);h=1e-5
        dn=(e.scalar(n*np.exp(h),s,Y)[0]-e.scalar(n*np.exp(-h),s,Y)[0])/(2*h)
        ds=(e.scalar(n,s+h,Y)[0]-e.scalar(n,s-h,Y)[0])/(2*h)
        dy=(e.scalar(n,s,Y+h)[0]-e.scalar(n,s,Y-h)[0])/(2*h)
        np.testing.assert_allclose([dn,ds,dy],[z[1]/n,z[2],z[3]],rtol=1e-6,atol=1e-7)
        np.testing.assert_allclose(e.density(z[1],s,Y),n,rtol=1e-10)
        if n>=.2:
            f,p,S,cv,mu=e.helm(n,z[2],Y)
            assert cv>0
            np.testing.assert_allclose([f+z[2]*s,p,S,mu], [z[0],z[1],s,z[3]],rtol=1e-11,atol=1e-9)

def test_domain(model):
    e,_,_=model
    with pytest.raises(ValueError):e.core(.4,.08,.2)
    with pytest.raises(ValueError):e.core(.4,10.,.07)
    with pytest.raises(ValueError):e.density(100.,.08,.2)

def test_native_parity(model):
    e,rows,raw=model
    if not os.environ.get('RKTE_HELM_LIB'):pytest.skip('explicit native library required')
    f=FastHelmholtzEOS(rows,raw,degree=9)
    rng=np.random.default_rng(104)
    for x in np.column_stack([rng.uniform(.2,.9,256),rng.uniform(.005,.1,256),rng.uniform(.035,.11,256)]):
        np.testing.assert_allclose(e.core(*x),f.core(*x),rtol=1e-12,atol=1e-10)
    with pytest.raises(ValueError):f.core(.4,.08,.2)
