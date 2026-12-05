"""Analytic Cartesian second jets of the regular adapter, including exact axes."""
import argparse,json
from pathlib import Path
import numpy as np
from numpy.polynomial.chebyshev import chebval,chebder
from regular_background import RegularBackground,SMOOTH
from equilibrium_audit import cap,old,cart_jets,cart_metric,cart_stress,norm

class J:
    def __init__(self,v,g=None,H=None):
        self.v=float(v);self.g=np.zeros(3) if g is None else np.asarray(g)
        self.H=np.zeros((3,3)) if H is None else np.asarray(H)
    @staticmethod
    def cast(a):return a if isinstance(a,J) else J(a)
    def __add__(self,b):
        b=J.cast(b);return J(self.v+b.v,self.g+b.g,self.H+b.H)
    __radd__=__add__
    def __neg__(self):return J(-self.v,-self.g,-self.H)
    def __sub__(self,b):return self+-J.cast(b)
    def __rsub__(self,b):return J.cast(b)+-self
    def __mul__(self,b):
        b=J.cast(b)
        return J(self.v*b.v,self.g*b.v+self.v*b.g,self.H*b.v+self.v*b.H+
                 np.outer(self.g,b.g)+np.outer(b.g,self.g))
    __rmul__=__mul__
    def chain(self,v,d,dd):
        return J(v,d*self.g,d*self.H+dd*np.outer(self.g,self.g))
    def __pow__(self,n):
        if n==0:return J(1)
        if n==1:return self
        if isinstance(n,int) and n>1:
            a=J(1)
            for _ in range(n):a=a*self
            return a
        return self.chain(self.v**n,n*self.v**(n-1),n*(n-1)*self.v**(n-2))
    def __truediv__(self,b):return self*J.cast(b)**-1
    def __rtruediv__(self,b):return J.cast(b)*self**-1
    def exp(self):
        v=np.exp(self.v);return self.chain(v,v,v)

def compose2(s,mu,f):
    v=f(0,0);ds,dm=f(1,0),f(0,1)
    H=ds*s.H+dm*mu.H+f(2,0)*np.outer(s.g,s.g)+f(0,2)*np.outer(mu.g,mu.g)
    H+=f(1,1)*(np.outer(s.g,mu.g)+np.outer(mu.g,s.g))
    return J(v,ds*s.g+dm*mu.g,H)

def regular_scalars(bg,X):
    x,y,z=[J(v,np.eye(3)[i]) for i,v in enumerate(X)]
    rho2=x*x+y*y;r2=rho2+z*z
    u=r2/bg.rout**2;v=z*z/bg.rout**2
    ci=[]
    for k in range(4):
        pw=bg.dpowers if k==2 else bg.powers
        f=J(0. if k==2 else bg.center[k])
        for a,(i,j) in zip(bg.core[k],pw):
            f+=a*u**(i-j)*v**j
        ci.append(f/bg.rout**2 if k==2 else f)
    if r2.v<=bg.rin**2:return (x,y,z,rho2,*ci)
    r=r2**.5;s=r/(1+r);mu=z/r
    outer=[]
    for k,sp in enumerate(bg.radial):
        def f(i,j):
            co=chebder(sp(s.v,nu=i),m=j)
            return chebval(mu.v,co)
        q=compose2(s,mu,f)
        outer.append(q/r2 if k==2 else q)
    if r.v>=bg.rout:return (x,y,z,rho2,*outer)
    t=(r-bg.rin)/(bg.rout-bg.rin)
    w=t.chain(SMOOTH(t.v),SMOOTH.deriv()(t.v),SMOOTH.deriv(2)(t.v))
    return (x,y,z,rho2,*[(1-w)*c+w*o for c,o in zip(ci,outer)])

def analytic_jets(bg,X):
    x,y,z,rho2,nu,alpha,C,om=regular_scalars(bg,X)
    delta=C*rho2;a2=(2*alpha).exp();b2=(2*(alpha+delta)).exp();w=om*bg.re
    arg=2*delta
    assert abs(arg.v)<.5
    # expm1(z)/z is entire. Use 22 terms; in the tested |z|<.5 range
    # omitted terms are below floating-point roundoff even after two derivatives.
    e=J(1);term=J(1)
    for k in range(1,22):
        term=term*arg/(k+1);e+=term
    F=a2*2*C*e
    v=[-y,x,J(0)]
    G=[[J(0) for _ in range(4)] for _ in range(4)]
    G[0][0]=-(2*nu).exp()+b2*rho2*w*w
    for i in range(3):
        G[0][i+1]=G[i+1][0]=-b2*w*v[i]
        for j in range(3):G[i+1][j+1]=(a2 if i==j else J(0))+F*v[i]*v[j]
    g=np.array([[q.v for q in row] for row in G])
    d=np.zeros((4,4,4));dd=np.zeros((4,4,4,4))
    for i in range(4):
        for j in range(4):
            d[1:,i,j]=G[i][j].g;dd[1:,1:,i,j]=G[i][j].H
    return g,d,dd

def run(packets,out):
    rows=[]
    for name in ("id_BU0_401","id_BU8_401"):
        base=cap.load_packet(packets,name)
        for label,b in (("d16_k3",RegularBackground(base,16,3)),("d24_k5",RegularBackground(base,24,5))):
            points=[(0.,0.)]+[(r,t) for r in (.02,.06,.12,.2,.4,.55,1.4,2.1,3.5) for t in (0.,.65,np.pi/2)]
            for r,t in points:
                X=np.array([r*np.sin(t),0.,r*np.cos(t)])
                g,d,dd=analytic_jets(b,X)
                E=old.einstein(g,d,dd);T=8*np.pi*cart_stress(b,X,g)
                F=E-T;den=max(norm(T),1.)
                for h in (.004,.002,.001):
                    gg,dg,ddg=cart_jets(b,X,h)
                    EE=old.einstein(gg,dg,ddg)
                    rows.append(dict(packet=name,kind=label,identity=b.identity,r=r,theta=t,h=h,
                         metric_error=norm(g-gg),first_error=norm(d-dg)/max(1.,norm(d)),
                         second_error=norm(dd-ddg)/max(1.,norm(dd)),einstein_difference=norm(E-EE)/den,
                         analytic_residual=norm(F)/den,fd_residual=norm(EE-T)/den))
            sel=[q for q in rows if q["packet"]==name and q["kind"]==label and q["h"]==.001]
            print(name,label,"metric",max(q["metric_error"] for q in sel),
                  "FD analytic G delta",max(q["einstein_difference"] for q in sel),
                  "center",sel[0]["analytic_residual"],"axis interior",max(q["analytic_residual"] for q in sel if q["r"]<.56 and q["theta"]==0),
                  "max interior",max(q["analytic_residual"] for q in sel if q["r"]<.56),flush=True)
    out.write_text(json.dumps(dict(scope="Independent analytic Cartesian chain-rule jets and fixed-point background residuals",rows=rows),indent=2,allow_nan=False)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("packets",type=Path);p.add_argument("output",type=Path)
    q=p.parse_args();run(q.packets,q.output)
