"""G14 independent finite discretization reference drivers.

Shared: supplied G03 background (except KR r-coordinate TOV), endpoint
Frobenius frames and surface master map. GL collocation is new; no
production adaptive shooting used inside reference propagation.
"""
import math
import numpy as np
from numpy.polynomial.legendre import leggauss,legvander,legder,legval
from scipy.linalg import eigh
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from compose_modes.operators import C_KM

# Three-stage order-six Gauss collocation from integration of Lagrange
# basis polynomials (no stored production RK coefficients).
c,b=leggauss(3);c=(c+1)/2;b=b/2
A=np.empty((3,3))
for j in range(3):
    p=np.poly1d([1.])
    for i in range(3):
        if i!=j:p*=np.poly1d([1.,-c[i]])/(c[j]-c[i])
    P=np.polyint(p);A[:,j]=P(c)-P(0)

class Counter:
    def __init__(self,limit=200000):self.n=0;self.limit=limit
    def add(self,n):
        self.n+=n
        if self.n>self.limit:raise ValueError("REFERENCE_RESOURCE_LIMIT")

def gauss_grid(a,z,n,*,origin=0.):
    """Geometric distance from singular endpoint, direction preserved."""
    if (a-origin)*(z-origin)>0 and min(abs(a-origin),abs(z-origin))>0:
        return origin+np.sign(a-origin)*np.geomspace(abs(a-origin),abs(z-origin),n+1)
    return np.linspace(a,z,n+1)

def integrate(matrix,grid,y,count,*,cache=None):
    """Implicit collocation stage derivatives K_i=M_i(y+h sum a_ij K_j).
    One common solve for all columns. No IVP solver shared.
    """
    y=np.asarray(y,complex);vector=y.ndim==1
    if vector:y=y[:,None]
    n,m=y.shape;I=np.eye(n)
    for x,z in zip(grid[:-1],grid[1:]):
        h=z-x;ms=[np.asarray(matrix(float(x+h*t)),complex) for t in c]
        count.add(3*n)
        B=np.block([[(I if i==j else np.zeros_like(I))-h*A[i,j]*ms[i] for j in range(3)] for i in range(3)])
        D=np.vstack([M@y for M in ms]);K=np.linalg.solve(B,D).reshape(3,n,m)
        y=y+h*np.einsum("i,ijk->jk",b,K)
        if not np.isfinite(y).all():raise ValueError("REFERENCE_NONFINITE")
    return y[:,0] if vector else y

def ld_matrix(q,R,Hc,w,ell,closure):
    """Separate transcription of LD equations as radial derivative matrix.
    No calls to production RHS or its coefficient algebra.
    """
    x=q.r_km/R;u=q.m_geom_km/q.r_km;e=q.epsilon*R**2;p=q.pressure*R**2
    ph=q.Phi;L=q.Lambda;B=math.exp(2*L);E=math.exp(2*ph);vL=math.exp(L)
    g=R*q.dPhi_dr;l=R*q.dLambda_dr;gp=R*R*q.d2Phi_dr2
    chi=q.chi_eq if closure=="equilibrated" else q.chi_frozen
    H=e+p;J=ell*(ell+1);n=(ell-1)*(ell+2)/2;Q=u+4*math.pi*x*x*p
    h,k,W,Xs=np.eye(4,dtype=complex);X=Hc*Xs
    h0=(8*math.pi*x*x*math.exp(-ph)*X-(J*Q/2-w*w*x*x/(E*B))*h+
        (n-w*w*x*x/E-B*Q*(3*u-1+4*math.pi*x*x*p))*k)/(n+3*u+4*math.pi*x*x*p)
    V=(math.exp(ph)*X/H-g/x*E/vL*W-E*h0/2)/(w*w)
    grav=(gp-l*g-2*g/x)/vL
    return np.vstack([(l-g-(ell+1)/x)*h+B/x*(h0+k-16*math.pi*H*V),
        h0/x+J*h/(2*x)+(g-(ell+1)/x)*k-8*math.pi*H*vL*W/x,
        -(ell+1)/x*W+vL*(x*(math.exp(-ph)*X/(H*chi)+h0/2+k)-J*V/x),
        (-ell*X/x+H*math.exp(ph)/x*((1-x*g)*h0/2+(x*x*w*w/E+J/2)*h/2+
        (3*x*g-1)*k/2-J*g/x*V-(4*math.pi*H*vL+w*w*vL/E-grav)*W))/Hc])

def polar_matrix(p,k,n,count,exterior,*,center=.0015,surface=1e-4,match=.45):
    """G07 endpoints shared, independent radial GL6 interior + chosen
    exterior. Output raw 5x5 matching matrix, no SVD normalization."""
    star=p.background;R=p.R;om=k*C_KM/star.mass_geom_km;w=om*R/C_KM
    hi=star.state_at_radius(center*R).h;hs=star.central_h*surface
    xout=star.state_at_enthalpy(hs).r_km/R
    xm=star.state_at_enthalpy(star.central_h*match).r_km/R
    initial=p.regular_basis(om,center*R);outer,raw=p._surface_basis(om,hs,1)
    def M(x):return ld_matrix(star.state_at_radius(x*R),R,p.Hc,w,p.ell,p.closure)
    i=integrate(M,gauss_grid(center,xm,n),initial,count)
    o=integrate(M,gauss_grid(xout,xm,n,origin=1.),outer,count)
    S=np.column_stack([p.surface_state_to_master(raw[:,j],om) for j in range(3)])
    v=exterior(k)
    mat=np.zeros((5,5),complex);mat[:4,:2]=i;mat[:4,2:]=-o;mat[4,2:]=S[0]*v[1]-S[1]*v[0]
    return mat

def axial_state(p,k,n,count,*,center=.0015):
    """Independent axial h0,h1 metric propagation in r/R.
    Shared G08 center regular master-to-metric initial map only."""
    star=p.background;R=p.R;om=k*C_KM/star.mass_geom_km;w=om*R/C_KM
    q=p.reconstruct(center,om,p.axial_regular_basis(om,center*R))
    y=np.array([q["h0"],q["h1"]])/R
    def M(x):
        q=star.state_at_radius(x*R);F=math.exp(q.Phi-q.Lambda)
        return np.array([[2/x,1j*(math.exp(2*q.Phi)*(p.J-2)/x**2-w*w)/w],
            [-1j*w/F**2,-R*(q.dPhi_dr-q.dLambda_dr)]])
    y=integrate(M,gauss_grid(center,1.,n),y,count)
    q=star.state_at_radius(R,side="interior");F=math.exp(q.Phi-q.Lambda)
    Z=F*y[1];P=-1j*w*y[0]-F*Z
    return np.array([Z,P])

def dipole_residual(p,w,n,count,*,center=.002,surface=1e-5,match=.45):
    """Same dipole equations in independent collocation, with exact
    gauge quotient. Endpoint frames shared. w here rad/km."""
    star=p.background;R=p.R
    h0,ys=p.surface_state(w,surface)
    xs=star.state_at_enthalpy(h0).r_km/R
    q=star.state_at_enthalpy(star.central_h*match);xm=q.r_km/R
    def M(x):
        q=star.state_at_radius(x*R)
        return R*np.column_stack([p.bulk(q,w,v)[0] for v in np.eye(3)])
    i=integrate(M,gauss_grid(center,xm,n),p.center_state(w,0.,1.,center),count)
    o=integrate(M,gauss_grid(xs,xm,n,origin=1.),ys,count)
    g=p.gauge_vector(q,w);i=i[:2]-g[:2]*i[2];o=o[:2]-g[:2]*o[2]
    return float((np.linalg.det(np.column_stack([i,o]))/(np.linalg.norm(i)*np.linalg.norm(o))).real)

def interface_residual(p,lam,n,count,*,center=.002):
    """Independent radial direct transfer in x, GL6 in each phase.
    Analytic TL slow/rapid shear in displacement and Lagrangian pressure.
    No production junction matrix or native shear used."""
    star=p.background;R=p.R;Hc=p.Hc
    bounds=[center]+[v.radius/R for v in p.laws]+[1.]
    y=np.array([center,-3*p.chic],complex)
    for j,(lo,hi) in enumerate(zip(bounds,bounds[1:])):
        def M(x):
            q=star.state_at_radius(x*R);H=(q.epsilon+q.pressure)/Hc
            g=R*q.dPhi_dr;l=R*q.dLambda_dr
            E=math.exp(2*(q.Lambda-q.Phi));G=g*g+4*g/x-8*math.pi*q.pressure*math.exp(2*q.Lambda)*R**2
            return np.array([[-2/x+g,-1/(H*p.chi(q))],[H*(G+lam*E),-l-2*g]])
        y=integrate(M,gauss_grid(lo,hi,n),y,count)
        if j<len(p.laws):
            law=p.laws[j]
            if law.kind=="rapid":y[0]+=(Hc/R)*(1/law.outer.dP_dr-1/law.inner.dP_dr)*y[1]
        y/=np.linalg.norm(y)
    return float(y[1].real)

class IndependentKR:
    """Independent radius-coordinate TOV, pressure/energy density law.
    No G03 state interpolation or EOS implementation used."""
    def __init__(self,K,n,rho,count):
        self.K=K;self.index=n;self.ec=6.67430e-11*rho*1e18/299792458.**2*1e6
        self.hc=(n+1)*math.log1p(K*self.ec**(1/n))
        self.count=count
        def eos(h):
            t=math.expm1(max(0.,h)/(n+1));e=(t/K)**n
            return e,e*t,(1+1/n)*t
        self.eos=eos
        ec,pc,_=eos(self.hc);r0=1e-4
        def rhs(r,y):
            count.add(1);m,h=y;e,p,_=eos(h);g=(m+4*math.pi*r**3*p)/(r*(r-2*m))
            return [4*math.pi*r*r*e,-g]
        def stop(r,y):return y[1]
        stop.terminal=True;stop.direction=-1
        s=solve_ivp(rhs,(r0,100.),[4*math.pi*ec*r0**3/3,self.hc-2*math.pi*(ec/3+pc)*r0**2],
            events=stop,method="DOP853",rtol=3e-12,atol=2e-14,max_step=.025,dense_output=True)
        if not s.success or len(s.t_events[0])!=1:raise ValueError("TOV reference surface")
        self.R=float(s.t_events[0][0]);self.M=float(s.y_events[0][0][0]);self.sol=s.sol
        self.Phi_s=.5*math.log1p(-2*self.M/self.R);self.Hc=ec+pc
    def coefficients(self,x):
        r=self.R*x;m,h=self.sol(r);e,p,chi=self.eos(h)
        ph=self.Phi_s-h;la=-.5*math.log1p(-2*m/r);g=(m+4*math.pi*r**3*p)/(r*(r-2*m))
        H=(e+p)/self.Hc/x**2
        return H*chi*math.exp(la+3*ph),H*math.exp(la+3*ph)*self.R**2*(g*g+4*g/r-8*math.pi*p*math.exp(2*la)),H*math.exp(3*la+ph)
    def ritz(self,degree,nq):
        """Global Legendre Rayleigh-Ritz, not G05 piecewise P1."""
        t,wt=leggauss(nq);x=(t+1)/2;wt=wt/2
        Q=np.array([self.coefficients(float(z)) for z in x]);self.count.add(nq)
        v=legvander(t,degree);d=np.column_stack([legval(t,legder(np.eye(degree+1)[j])) for j in range(degree+1)])*2
        z=x[:,None]**3*v;dz=3*x[:,None]**2*v+x[:,None]**3*d
        K=dz.T@((wt*Q[:,0])[:,None]*dz)-z.T@((wt*Q[:,1])[:,None]*z)
        M=z.T@((wt*Q[:,2])[:,None]*z)
        vals,vec=eigh(K,M,subset_by_index=[0,2])
        return vals,dict(degree=degree,quadrature=nq,condition=float(np.linalg.cond(M)),
            residuals=[float(np.linalg.norm(K@u-a*M@u)/(np.linalg.norm(K@u)+abs(a)*np.linalg.norm(M@u))) for a,u in zip(vals,vec.T)])

def layered_polar_line(p,laws,om,n,count,*,center=.002):
    """One-jump polar transfer; eliminate eta analytically, then null
    of the two center amplitudes against free-surface X=0.
    Independent of production block assembly; same center/master map."""
    if len(laws)!=1:raise ValueError("single-interface reference scope")
    b=p.background;R=p.R;w=om*R/C_KM;law=laws[0];xj=law.radius/R
    def M(x):return ld_matrix(b.state_at_radius(x*R),R,p.Hc,w,p.ell,p.closure)
    y=integrate(M,gauss_grid(center,xj,n),p.regular_basis(om,center*R),count)
    if law.kind=="rapid":
        # U=d W, DeltaP=t Xs; eta=U-DeltaP/P'_x.
        d=xj**(p.ell-1)*math.exp(-law.inner.Lambda)
        t=-xj**p.ell*math.exp(-law.inner.Phi)*p.Hc
        y[2]+=t/d*(1/(R**3*law.outer.dP_dr)-1/(R**3*law.inner.dP_dr))*y[3]
    y=integrate(M,np.linspace(xj,1.,n+1),y,count)
    v=np.array([y[3,1],-y[3,0]])
    z=y@v;z/=np.linalg.norm(z);z[3]=0
    return p.surface_state_to_master(z,om),z

def line_distance(a,b):
    a=np.asarray(a,complex);b=np.asarray(b,complex)
    a=a/np.linalg.norm(a);b=b/np.linalg.norm(b)
    return float(abs(a[0]*b[1]-a[1]*b[0]))
