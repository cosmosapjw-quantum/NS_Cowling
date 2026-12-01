"""G10 Schwarzschild outgoing line. x=r/M, k=omega M/c, state
(A, ik A + f A_x) with Z=exp(ik x_*) A, A(infinity)=1.
M denotes geometrized mass in km; omega is physical rad/s.
Independent complex ray IVP and compactified collocation. No QNM search.
"""
from pathlib import Path
import ctypes as ct
import hashlib
import math
import numpy as np
from scipy.integrate import solve_ivp
from .background import Background
from .conventions import TimePhase
from .operators import C_KM

class ExteriorError(ValueError):pass
def need(ok,msg):
    if not ok:raise ExteriorError(msg)

def potential(x,ell,parity,mu=1.):
    """V in units of inverse reference length squared; mu=0 flat test."""
    q=1/x;f=1-2*mu*q;n=(ell-1)*(ell+2)/2
    U=ell*(ell+1)-6*mu*q if parity=="axial" else (
        2*(n*n*(n+1)+3*n*n*mu*q+9*n*mu**2*q*q+9*mu**3*q**3)/(n+3*mu*q)**2)
    return f*q*q*U

def series_coefficients(k,ell,parity,order,mu=1.):
    """Formal inverse-radius asymptotic series; not a convergent series claim."""
    need(0<=order<=40 and k!=0,"series controls")
    J=ell*(ell+1);n=(ell-1)*(ell+2)/2
    if parity=="axial":
        U=np.zeros(order+1);U[0]=J
        if order:U[1]=-6*mu
    else:
        U=np.zeros(order+1)
        numerator=[2*n*n*(n+1),6*n*n*mu,18*n*mu**2,18*mu**3]
        for j in range(order+1):
            U[j]=((numerator[j] if j<4 else 0)-
                  (6*n*mu*U[j-1] if j>=1 else 0)-
                  (9*mu**2*U[j-2] if j>=2 else 0))/n**2
    a=np.zeros(order+1,complex);a[0]=1
    for j in range(order):
        a[j+1]=(j*(j+1)*a[j]-(2*mu*(j-1)*(j+1)*a[j-1] if j else 0)-
                 np.dot(U[:j+1],a[j::-1]))/(2j*k*(j+1))
    return a

def series_state(k,x,ell,parity,order,mu=1.):
    a=series_coefficients(k,ell,parity,order,mu);q=1/x
    terms=a*q**np.arange(len(a))
    B=-(1-2*mu*q)*q*np.dot(np.arange(len(a)),terms)
    return np.array([sum(terms),B]),float(abs(terms[-1]))

def line_distance(a,b):
    a=np.array(a,complex,copy=True);b=np.array(b,complex,copy=True)
    need(a.shape==b.shape==(2,) and np.isfinite(a).all() and np.isfinite(b).all(),"finite state pair")
    na=np.linalg.norm(a);nb=np.linalg.norm(b);need(na>0 and nb>0,"nonzero states")
    a/=na;b/=nb
    return float(abs(a[0]*b[1]-a[1]*b[0]))

def projective_chart(state,*,tol=1e-10):
    a,b=np.asarray(state,complex);sc=max(abs(a),abs(b))
    need(sc>0 and np.isfinite(sc) and 0<tol<1,"nonzero finite state/tolerance")
    if abs(a)<=tol*sc:
        return dict(kind="DTN_CHART_POLE",dtn_M=None,inverse_chart=a/b,physical_qnm=False)
    return dict(kind="DTN_REGULAR",dtn_M=b/a,inverse_chart=None,physical_qnm=False)

class NativeExteriorKernel:
    def __init__(self,path):
        p=Path(path).resolve();need(p.is_file(),"BLOCKED_ENV native exterior kernel")
        self.sha256=hashlib.sha256(p.read_bytes()).hexdigest();self.lib=ct.CDLL(str(p))
        ptr=np.ctypeslib.ndpointer(dtype=np.float64,flags=("C_CONTIGUOUS","ALIGNED"))
        f=self.lib.gr_exterior_rhs
        f.argtypes=[ct.c_int,ct.c_int]+[ct.c_double]*6+[ptr,ptr,ptr,ptr,ct.POINTER(ct.c_int)]
        f.restype=None
    def rhs(self,ell,parity,x,k,d,y):
        y=np.asarray(y,complex)
        a=np.zeros(2);b=np.zeros(2);s=ct.c_int(-1)
        self.lib.gr_exterior_rhs(ell,int(parity=="polar"),x.real,x.imag,k.real,k.imag,d.real,d.imag,
            np.ascontiguousarray(y.real),np.ascontiguousarray(y.imag),a,b,ct.byref(s))
        need(s.value==0,"NUMERICAL_UNRESOLVED native exterior")
        return a+1j*b

def cheb_grid(N):
    """Ascending Chebyshev-Lobatto z in [0,1], barycentric derivatives."""
    z=(1-np.cos(np.pi*np.arange(N+1)/N))/2
    b=(-1.)**np.arange(N+1);b[[0,-1]]*=.5
    dz=z[:,None]-z[None,:];np.fill_diagonal(dz,1.)
    D=b[None,:]/b[:,None]/dz;np.fill_diagonal(D,0.);D-=np.diag(D.sum(axis=1))
    return z,D

class ExteriorProblem:
    def __init__(self,mass,ell,parity,time_convention=TimePhase.MINUS_I,*,minimum_radius=None,native=None):
        need(math.isfinite(mass) and mass>0,"positive geometrized mass in km")
        need(type(ell) is int and 2<=ell<=20,"ell>=2 radiative sectors only")
        need(parity in ("axial","polar"),"axial/polar parity required")
        need(time_convention==TimePhase.MINUS_I,"explicit canonical exp(-i omega t) required")
        need(minimum_radius is None or math.isfinite(minimum_radius) and minimum_radius>2*mass,"surface outside horizon")
        need(native is None or isinstance(native,NativeExteriorKernel),"native exterior type")
        self.M=float(mass);self.ell=ell;self.parity=parity;self.minimum_radius=minimum_radius;self.native=native
        self.evaluations=0;self.poles=[]
        self.identity=hashlib.sha256(repr((self.M,self.ell,self.parity,self.minimum_radius,
            TimePhase.MINUS_I.value,hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            None if native is None else native.sha256)).encode()).hexdigest()
        self.background_identity=None
    @classmethod
    def from_background(cls,b,ell,parity,*,native=None):
        need(isinstance(b,Background) and b.vacuum_matched,"BLOCKED_INPUT positive-pressure cutoff cannot be glued to vacuum")
        s=b.surface_map()
        need(s["interior"]["pressure"]==0 and max(abs(v) for v in s["residuals"].values())<2e-10,
             "BLOCKED_INPUT surface geometry mismatch")
        obj=cls(b.mass_geom_km,ell,parity,minimum_radius=b.radius_km,native=native)
        obj.background_identity=b.identity
        return obj
    def frequency(self,omega):
        k=complex(omega)*self.M/C_KM
        need(np.isfinite(k) and k!=0,"ZERO_FREQUENCY_BRANCH_POINT")
        need(not (k.real==0 and k.imag<0),"BRANCH_CUT negative imaginary axis: lateral prescription required")
        need(k.real>0 or k.real==0 and k.imag>0,"UNSUPPORTED_SHEET use conjugation symmetry explicitly")
        need(abs(k)>=1e-4 and abs(k)<=5.,"UNRESOLVED_OUTGOING outside numerical frequency scale")
        return k
    def radius(self,r):
        need(math.isfinite(r) and r>2*self.M and
             (self.minimum_radius is None or r>=self.minimum_radius*(1-4*np.finfo(float).eps)),"vacuum matching radius")
        return r/self.M
    @staticmethod
    def tortoise(x):
        """Principal log of x/2-1 on simply connected cut radius plane."""
        x=complex(x)
        need(x.imag!=0 or x.real>2,"LOG_BRANCH radial cut")
        return x+2*np.log(x/2-1)
    def potential(self,r):
        x=self.radius(r);return potential(x,self.ell,self.parity)/self.M**2
    def angle(self,k,theta):
        if theta is None:theta=max(0.,-np.angle(k)+.35)
        need(math.isfinite(theta) and 0<=theta<.9*np.pi,"CONTOUR_BRANCH allowed upper ray")
        d=complex(np.exp(1j*theta))
        need((k*d).imag>.03*abs(k),"UNRESOLVED_OUTGOING ray is not strictly outgoing-decaying")
        return theta,d
    def _rhs(self,x,k,d,y):
        self.evaluations+=1
        if self.native:return self.native.rhs(self.ell,self.parity,x,k,d,y)
        f=1-2/x
        return d/f*np.array([y[1],potential(x,self.ell,self.parity)*y[0]-2j*k*y[1]])
    def contour(self,omega,r_match,*,theta=None,endpoint=None,order=14,rtol=2e-10,budget=200000):
        k=self.frequency(omega);x=self.radius(r_match);theta,d=self.angle(k,theta)
        L=max(70.,28/abs(k)) if endpoint is None else float(endpoint)
        need(0<L<=5e5 and 1e-13<=rtol<=1e-4 and type(order) is int and 4<=order<=32,"contour controls")
        y,tail=series_state(k,x+d*L,self.ell,self.parity,order)
        begin=self.evaluations
        def rhs(s,y):
            need(self.evaluations-begin<budget,"RESOURCE_LIMIT contour")
            return self._rhs(x+d*s,k,d,y)
        sol=solve_ivp(rhs,(L,0.),y,method="DOP853",rtol=rtol,atol=rtol*.01,max_step=min(L/12,2/abs(k)))
        need(sol.success and sol.t[-1]==0 and np.isfinite(sol.y).all(),"UNRESOLVED_OUTGOING contour integration")
        a,b=sol.y[:,-1]
        state=np.array([a,1j*k*a+b])
        return dict(state=state,method="complex_contour",k=k,x_match=x,theta=theta,
              endpoint=L,order=order,last_series_term=tail,rtol=rtol,evaluations=self.evaluations-begin,
              log_phase=1j*k*self.tortoise(x),normalization="A(infinity)=1; Z=exp(log_phase)*A",
              sheet="retarded_right_upper_ray",problem_identity=self.identity,status="SINGLE_METHOD_UNCERTIFIED")
    def collocation(self,omega,r_match,*,theta=None,points=80,scale=None):
        """Independent compactified ODE; A(0)=1 at exact infinity.
        No finite-radius asymptotic series or IVP initialization.
        """
        k=self.frequency(omega);x=self.radius(r_match);theta,d=self.angle(k,theta)
        need(type(points) is int and 16<=points<=256,"collocation points")
        L=max(3.,2/abs(k)) if scale is None else float(scale)
        need(0<L<=1e5,"compactification scale")
        z,D=cheb_grid(points);b=d*L;a=x-b
        # x(z)=a+b/z, including z=0 without infinity operations.
        den=a*z+b;q=z/den;f=1-2*q;n=(self.ell-1)*(self.ell+2)/2
        J=self.ell*(self.ell+1)
        U=J-6*q if self.parity=="axial" else 2*(n*n*(n+1)+3*n*n*q+9*n*q*q+9*q**3)/(n+3*q)**2
        C1=2*z-b*(2*q*q+2j*k)/f
        C0=-b*b*U/(f*den*den)
        D2=D@D;mat=z[:,None]**2*D2+C1[:,None]*D+np.diag(C0)
        mat[0]=0;mat[0,0]=1
        rhs=np.zeros(points+1,complex);rhs[0]=1
        scale_rows=np.linalg.norm(mat,axis=1);need(np.all(scale_rows>0),"singular collocation row")
        self.evaluations+=points+1
        mat=mat/scale_rows[:,None];rhs/=scale_rows
        try:v=np.linalg.solve(mat,rhs)
        except np.linalg.LinAlgError as e:raise ExteriorError("UNRESOLVED_OUTGOING collocation singular") from e
        A=v[-1];B=-f[-1]/b*(D[-1]@v)
        state=np.array([A,1j*k*A+B])
        need(np.isfinite(state).all(),"UNRESOLVED_OUTGOING nonfinite collocation")
        return dict(state=state,method="compactified_collocation",k=k,x_match=x,theta=theta,
              points=points,scale=L,algebraic_residual=float(np.linalg.norm(mat@v-rhs)),
              matrix_condition=float(np.linalg.cond(mat)),infinity_residual=abs(-2j*k*b*(D[0]@v)-J*v[0]),
              log_phase=1j*k*self.tortoise(x),normalization="A(infinity)=1; Z=exp(log_phase)*A",
              sheet="retarded_right_upper_ray",problem_identity=self.identity,status="SINGLE_METHOD_UNCERTIFIED")
    def outgoing_subspace(self,omega,r_match,method="complex_contour",**kw):
        need(method in ("complex_contour","compactified_collocation"),"unknown exterior method")
        return (self.contour if method=="complex_contour" else self.collocation)(omega,r_match,**kw)
    def exterior_dtn(self,omega,r_match,*,tolerance=2e-6,contour_options=None,collocation_options=None):
        need(0<tolerance<=1e-3,"comparison tolerance")
        co=dict(contour_options or {});cl=dict(collocation_options or {})
        try:
            a=self.contour(omega,r_match,**co);b=self.collocation(omega,r_match,**cl)
            err=line_distance(a["state"],b["state"])
            # Normalization comparison is stricter than line agreement, but
            # not needed to identify the solution subspace.
            amp=float(np.linalg.norm(a["state"]-b["state"])/max(np.linalg.norm(a["state"]),1e-300))
            ca=projective_chart(a["state"]);cb=projective_chart(b["state"])
            inv_error=None
            if ca["dtn_M"] is None or cb["dtn_M"] is None:
                inv_error=float(abs(a["state"][0]/a["state"][1]-b["state"][0]/b["state"][1]))
            ratio_error=None if ca["dtn_M"] is None or cb["dtn_M"] is None else float(
                abs(ca["dtn_M"]-cb["dtn_M"])/max(1.,abs(ca["dtn_M"])))
            ok=err<=tolerance and amp<=10*tolerance and (ratio_error is None or ratio_error<=10*tolerance) and (inv_error is None or inv_error<=tolerance)
            if ca["kind"]=="DTN_CHART_POLE" and ok:
                self.poles.append(dict(k=a["k"],x_match=a["x_match"],classification="DTN_CHART_POLE_NOT_STELLAR_QNM"))
            return dict(status="AGREE_SCOPED" if ok else "UNRESOLVED_OUTGOING",state=a["state"],comparison_error=err,
                normalization_error=amp,dtn_relative_error=ratio_error,inverse_chart_error=inv_error,problem_identity=self.identity,dtn_km_inverse=None if ca["dtn_M"] is None else ca["dtn_M"]/self.M,
                chart=ca,contour=a,collocation=b,tolerance=tolerance,error_scope="two-method discrepancy, not continuum bound",
                physical_qnm=False)
        except ExteriorError as e:
            # A branch/cut/domain error is an explicit rejection, not
            # silently redirected to a real-axis plane-wave fit.
            if "UNRESOLVED_OUTGOING" not in str(e):raise
            return dict(status="UNRESOLVED_OUTGOING",reason=str(e),physical_qnm=False)
    def exterior_residual_and_poles(self):
        return dict(frequency_branch_point=0.,frequency_cut="negative imaginary axis, lateral limits unresolved",
            radius_log_cut="x real <=2",radial_coefficient_singularities=[0.,2.]+([-6/((self.ell-1)*(self.ell+2))] if self.parity=="polar" else []),
            ratio_poles=list(self.poles),stellar_root_status="NOT_RUN")
    def plane_wave(self,omega,r_match):
        k=self.frequency(omega);x=self.radius(r_match)
        return dict(status="FINITE_RADIUS_APPROXIMATION_NOT_OUTGOING",state=np.array([1,1j*k]),k=k,x_match=x,physical_qnm=False)
    def real_propagate(self,omega,r_start,r_end,state,*,rtol=1e-11):
        """Phase-stripped Cauchy propagation on real exterior, not selection."""
        k=self.frequency(omega);a=self.radius(r_start);b=self.radius(r_end)
        y=np.array(state,complex,copy=True);y[1]-=1j*k*y[0]
        z=solve_ivp(lambda x,y:self._rhs(complex(x),k,1+0j,y),(a,b),y,
                    rtol=rtol,atol=rtol*.01,method="DOP853")
        need(z.success and np.isfinite(z.y).all(),"real propagation failure")
        v=z.y[:,-1].copy();v[1]+=1j*k*v[0];return v
    def surface_line_R(self,b,result):
        """G07/G08/G09 states use derivative wrt r*/R, not r*/M."""
        need(isinstance(b,Background) and b.vacuum_matched and b.identity==self.background_identity
             and math.isclose(b.mass_geom_km,self.M,rel_tol=1e-13),"background mismatch; use from_background")
        need(result["status"]=="AGREE_SCOPED" and result["problem_identity"]==self.identity and abs(result["contour"]["x_match"]-b.radius_km/self.M)<1e-12,
             "unverified or nonsurface outgoing data")
        v=np.array(result["state"],complex,copy=True);v[1]*=b.radius_km/self.M
        return v
