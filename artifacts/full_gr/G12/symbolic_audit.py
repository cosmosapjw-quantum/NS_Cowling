"""Exact pressure-chart transformation and scaled phase algebra."""
import sympy as s
x,u,e,p,a,B,bl,gx,w,n,J,Hc=s.symbols("x u e p a B bl gx w n J Hc",nonzero=True)
h,K,W,V=s.symbols("H1 K W V")
H=e+p;A=a*a;Q=u+4*s.pi*x*x*p
d=n+3*u+4*s.pi*x*x*p;D=n+3*u-4*s.pi*x*x*e
C=-(J*Q/2-w*w*x*x/(A*B))*h+(n-w*w*x*x/A-B*Q*(3*u-1+4*s.pi*x*x*p))*K
H0=(C+8*s.pi*x*x*H*(gx/bl*W+w*w/A*V))/D
X=H*a*(w*w/A*V+gx/bl*W+H0/2)
assert s.factor(d*H0-C-8*s.pi*x*x*X/a)==0
assert s.factor(s.diff(X/Hc,V)-H*w*w*d/(a*Hc*D))==0
print("rr constraint and chart determinant exact")
g,ce,chi=s.symbols("g ce chi",positive=True)
assert s.factor(g*(chi-ce)/(chi*ce)-(-g/chi+g/ce))==0
assert (g*(chi-ce)/(chi*ce)).subs(chi,ce)==0
print("barotropic discriminant exact zero")
P,Qr,Wr,lam,scale,t=s.symbols("P Qr Wr lam scale t",real=True,nonzero=True)
z=s.sin(t);y=s.cos(t)
theta=y*(scale*y/P)-z*(-(Qr+lam*Wr)*z/scale)
assert s.expand(theta-scale*s.cos(t)**2/P-(Qr+lam*Wr)*s.sin(t)**2/scale)==0
print("scaled Pruefer identity exact")
