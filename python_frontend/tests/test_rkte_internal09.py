import numpy as np
from compose_eos.rkte_lagrangian_star import EOS,star,match,energy_variation,first_law_mass_variation,thermal_shift_state

def toy():
 n=np.geomspace(1e-6,1.2,110);y=.07+.005*np.log1p(n);p=200*n*n;e=930+200*n;rows=[];raw=[]
 for x,Y,P,E in zip(n,y,p,e):
    rows.append([.1,x,Y,P,x*E,.005,E-939.56535,0.])
    if x>=.1584:
      rows.append([1.,x,Y,P,x*E,.05*x**(-.2),E-939.56535,0.])
      for yy in [.03,.05,.07,.09,.11]:raw.append([.1,x,yy,0,0,0,1.2*(yy-Y),0,0,0])
 return EOS(rows,np.array(raw))

def test_scalar_and_first_law():
 e=toy();n=np.geomspace(1e-10,.9,300)
 z=np.array([e.scalar(x,.06,.075) for x in n]);a=np.array(e.state(n,.06,.075)).T
 np.testing.assert_allclose(z,a,atol=2e-11,rtol=2e-12)
 for x in [.002,.2,.4,.8]:
    s=.06;Y=.075;E,p,T,mu,_=e.scalar(x,s,Y);h=1e-5
    dx=(e.scalar(x*np.exp(h),s,Y)[0]-e.scalar(x*np.exp(-h),s,Y)[0])/(2*h)
    np.testing.assert_allclose(dx,p/x,rtol=1e-5)
    np.testing.assert_allclose(e.density(p,s,Y),x,rtol=1e-9)
def test_shift_derivatives():
 e=toy();n=.4;s=.08;y=.075;k=.014;kd=.001
 v=thermal_shift_state(e,n,s,y,k,kd)
 h=1e-5;f=lambda x,z,Y:thermal_shift_state(e,x,z,Y,k+kd*np.log(x/n),kd)[0]
 np.testing.assert_allclose((f(n*np.exp(h),s,y)-f(n*np.exp(-h),s,y))/(2*h),v[1]/n,rtol=1e-6)
 np.testing.assert_allclose((f(n,s+h,y)-f(n,s-h,y))/(2*h),v[2],rtol=1e-6)
 np.testing.assert_allclose((f(n,s,y+h)-f(n,s,y-h))/(2*h),v[3],rtol=1e-6)
def test_fixed_baryon_first_law():
 e=toy();nc=.45;s=.08;z=star(e,nc,lambda a:s,rtol=3e-8,nprofile=401)
 h=.01
 p=match(e,z['Mb'],lambda a:s+h,bracket=(.4,.5),rtol=3e-8,nprofile=3)
 m=match(e,z['Mb'],lambda a:s-h,bracket=(.4,.5),rtol=3e-8,nprofile=3)
 fd=(p['M']-m['M'])/(2*h);pred=energy_variation(z,lambda a:np.ones_like(a),lambda a:0*a)
 assert abs(fd-pred)/abs(pred)<.01
 assert abs(p['Mb']-z['Mb'])<1e-7
 assert first_law_mass_variation(z,lambda a:np.ones_like(a),lambda a:0*a)==pred
