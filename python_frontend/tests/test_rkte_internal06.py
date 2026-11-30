import numpy as np
from scipy.integrate import quad
from compose_eos.rkte_urca_full import angle_weight,quadrature,GA
from compose_eos.rkte_open_response import diagnostic,closed_matrix,impedance
def oracle(pn,pp,pl,k,mn,mp,ml,sign):
    en,ep,el=np.hypot([pn,pp,pl],[mn,mp,ml]);xi=-sign
    lo=max(abs(pn-k),abs(pp-pl));hi=min(pn+k,pp+pl)
    if hi<=lo:return 0.
    def f(q):
        pz=(q*q+pp*pp-pl*pl)/(2*q);nz=(q*q+pn*pn-k*k)/(2*q)
        p=np.array([np.sqrt(max(pp*pp-pz*pz,0)),0,pz]);l=np.array([0,0,q])-p
        nperp=np.sqrt(max(pn*pn-nz*nz,0));total=0.
        for phi in np.arange(32)*2*np.pi/32:
            n=np.array([nperp*np.cos(phi),nperp*np.sin(phi),nz]);nu=xi*(np.array([0,0,q])-n)
            lp=el*ep-l@p;kn=k*en-nu@n;ln=el*en-l@n;pk=ep*k-p@nu;lk=el*k-l@nu
            total+=((1+GA)**2*lp*kn+(1-GA)**2*ln*pk+(GA*GA-1)*mn*mp*lk)/(en*ep*el*k)/32
        return total
    return quad(f,lo,hi,epsabs=1e-9)[0]/(2*k)
def test_angular_oracle():
    rng=np.random.default_rng(901);errors=[]
    for _ in range(20):
        pn,pp,pl,k=rng.uniform(20,500,4);mn,mp,ml=500.,498.,.511
        en,ep,el=np.hypot([pn,pp,pl],[mn,mp,ml])
        for sign in [-1,1]:
            a=angle_weight(pn,pp,pl,k,en,ep,el,mn,mp,sign,order=24)
            b=oracle(pn,pp,pl,k,mn,mp,ml,sign);errors.append(abs(a-b)/max(abs(b),1e-12))
    assert max(errors)<1e-7
def test_nr_allowed():
    m=np.array([800.,800.,.511]);p=np.array([300.,220.,200.]);mu=np.hypot(p,m);T=.005;de=.001
    def net(e):return quadrature(T,m,mu,e,1,order=8,cutoff=32,constant=True)[0]-quadrature(T,m,mu,e,-1,order=8,cutoff=32,constant=True)[0]
    val=(net(de)-net(-de))/(2*de)/((1+3*GA*GA)*np.prod(mu)*17*np.pi**4/60)
    assert abs(val-1)<.003
def test_two_mode():
    L=np.diag([1.,4.]);g=np.ones(2);B=-L@np.array([-.2,1.]);d=diagnostic(L,B,g)
    assert d['positive_real'] and not d['stieltjes']
    for a in [-1.,1.]:assert sum(np.linalg.eigvals(closed_matrix(1.,a,L,B,g)).real>0)==int(a<0)
    assert np.min(impedance(L,B,g,1j*np.geomspace(1e-4,1e4,1000)).real)>0
