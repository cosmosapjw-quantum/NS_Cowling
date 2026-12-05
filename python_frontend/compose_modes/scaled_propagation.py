"""G12 phase-resolved axial multiple shooting.
Positive diagnostic equilibration never exported as a holomorphic Evans function.
"""
import math,ctypes as ct,hashlib
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from .precision_policy import ConditioningPolicy,phase_mesh,scaled_columns,ConditioningError,need
from .axial import AxialOperator
from .exterior import ExteriorProblem,line_distance
from .operators import C_KM

class NativeScaledKernel:
    def __init__(self,path):
        p=Path(path).resolve();need(p.is_file(),"BLOCKED_ENV scaled propagation")
        self.sha256=hashlib.sha256(p.read_bytes()).hexdigest();self.lib=ct.CDLL(str(p))
        a=np.ctypeslib.ndpointer(dtype=np.float64,flags=("F_CONTIGUOUS","ALIGNED"))
        f=self.lib.gr_scale_columns
        f.argtypes=[ct.c_int,ct.c_int,a,a,a,a,np.ctypeslib.ndpointer(dtype=np.float64,flags=("C_CONTIGUOUS","ALIGNED")),ct.POINTER(ct.c_int)]
        f.restype=None
    def equilibrate(self,A):
        A=np.asarray(A,complex);m,n=A.shape
        ar=np.asfortranarray(A.real);ai=np.asfortranarray(A.imag)
        br=np.zeros((m,n),order="F");bi=np.zeros((m,n),order="F");sc=np.zeros(n);st=ct.c_int(-1)
        self.lib.gr_scale_columns(m,n,ar,ai,br,bi,sc,ct.byref(st))
        need(st.value==0,"NUMERICALLY_UNRESOLVED native column scale")
        return br+1j*bi,sc

class AxialBlockMatching:
    """Raw local transfer matrices, then global continuity block.
    Local complex root polishing only; scaled determinant NOT for winding.
    """
    def __init__(self,b,window,*,axial_native=None,exterior_native=None,scaled_native=None,
                 policy=ConditioningPolicy(),center=.0015,first=.08,rtol=2e-9,
                 method="compactified_collocation",points=112,phase_factor=1.,
                 max_operator=200000):
        need(window.parity=="axial" and window.ell<=policy.ell_max,"axial/ell scope")
        need(0<center<first<.2 and 0<phase_factor<=1 and 1e-12<=rtol<=1e-4,"fixed cuts")
        self.b=b;self.window=window;self.R=b.radius_km;self.M=b.mass_geom_km;self.scale=C_KM/self.M
        self.inside=AxialOperator(b,window.ell,native=axial_native)
        need(not self.inside.diagnostic_only,"physical background required")
        self.ext=ExteriorProblem.from_background(b,window.ell,"axial",native=exterior_native)
        self.policy=policy;self.native=scaled_native;self.center=center;self.first=first;self.rtol=rtol
        self.method=method;self.points=points;self.max_operator=max_operator
        wmax=(abs(window.center)+window.radius)*self.R/self.M
        self.derivative_scale=max(1.,abs(window.center)*self.R/self.M)
        self.theta=float(max(0.,-np.angle(window.center)+.5))
        need((window.center*np.exp(1j*self.theta)).imag-window.radius>.03*(abs(window.center)+window.radius),"fixed exterior ray")
        self.endpoint=max(55.,24/(abs(window.center)-window.radius))
        self.L=max(3.,2/abs(window.center))
        rate=0.
        for x in np.linspace(center,1,65):
            side="interior" if x==1 else None
            # axial coeff accepts explicit one-sided jump. For exactly
            # sampled interface choose both; continuous F is enough here.
            if x in self.inside.bounds[1:-1]:side="high"
            rate=max(rate,1./self.inside.coeff(float(x),side=side)[0])
        self.rate=rate
        p=ConditioningPolicy(phase_resolution=policy.phase_resolution*phase_factor,max_cells=policy.max_cells,
              max_order=policy.max_order,ell_max=policy.ell_max,rank_floor=policy.rank_floor,
              precision_ladder=policy.precision_ladder)
        mesh=phase_mesh(wmax,rate,first,1.,p)
        need(mesh["status"]=="RESOLUTION_PLANNED","NUMERICALLY_UNRESOLVED PHASE_CELL_CAP")
        need(first<self.inside.bounds[1],"first cut crosses material interface")
        self.bounds=sorted(set(list(mesh["cells"])+self.inside.bounds[1:-1]))
        need(len(self.bounds)-1<=p.max_cells,"NUMERICALLY_UNRESOLVED PHASE_CELL_CAP with interfaces")
        self.cache={};self.controls=dict(phase_cells=len(self.bounds)-1,phase_per_cell=mesh["phase_per_cell"],
            phase_scope="sampled characteristic rate, not rigorous bound",w_max=wmax,rate=rate,
            derivative_scale=self.derivative_scale,center=center,first=first,rtol=rtol,method=method,
            points=points,theta=self.theta,endpoint=self.endpoint,scale=self.L,
            ell=window.ell,background=b.identity,window=window.record(),
            native_sha256=None if scaled_native is None else scaled_native.sha256)
    def used(self):return self.inside.evaluations+self.ext.evaluations
    def matrix(self,k):
        k=complex(k);need(abs(k-self.window.center)<=self.window.radius*(1+1e-12),"outside window")
        if k in self.cache:return self.cache[k]["matrix"]
        om=k*self.scale;o=self.inside;s=self.derivative_scale
        ac=o.center_coefficient(om);x0=self.center
        y0=np.array([1+ac*x0*x0,2*ac*x0],complex)
        def cap():need(self.used()<self.max_operator,"RESOURCE_LIMIT scaled shooting")
        def first_rhs(x,y):
            cap();return o.rhs(float(x),om,y,regular=True)
        a=solve_ivp(first_rhs,(x0,self.first),y0,method="DOP853",rtol=self.rtol,atol=self.rtol*1e-4,
                    max_step=min(.012, self.policy.phase_resolution/(self.rate*self.controls["w_max"])))
        need(a.success and a.t[-1]==self.first,"NUMERICALLY_UNRESOLVED center propagation")
        u=o.to_master(self.first,a.y[:,-1],o.coeff(self.first));u[1]/=s
        # Fixed center normalization independent of k.
        u/=self.first**o.k
        T=[];ratios=[]
        for lo,hi in zip(self.bounds,self.bounds[1:]):
            def fun(x,y):
                cap();v=y.reshape(2,2);q=min(hi,max(lo,float(x)))
                F,V,*_=o.coeff(q,side=o._side(q,lo,hi))
                o.evaluations+=2
                return (np.array([[0,s/F],[(V-o.frequency(om)**2)/(s*F),0]],complex)@v).reshape(-1)
            z=solve_ivp(fun,(lo,hi),np.eye(2,dtype=complex).reshape(-1),method="DOP853",
                        rtol=self.rtol,atol=self.rtol*1e-4,max_step=(hi-lo)/2)
            need(z.success and z.t[-1]==hi,"NUMERICALLY_UNRESOLVED phase segment")
            t=z.y[:,-1].reshape(2,2);e=scaled_columns(t,self.policy)
            need(e["status"]=="RANK_RESOLVED_NUMERICALLY","NUMERICALLY_UNRESOLVED segment basis collapse")
            ratios.append(e["relative_singular_value"]);T.append(t)
        if self.method=="compactified_collocation":
            e=self.ext.collocation(om,self.R,theta=self.theta,points=self.points,scale=self.L)
        else:
            e=self.ext.contour(om,self.R,theta=self.theta,endpoint=self.endpoint,order=18,
                               rtol=min(self.rtol,2e-10),budget=max(1,self.max_operator-self.used()))
        v=e["state"].copy();v[1]*=self.R/self.M/s
        N=len(T)+1;mat=np.zeros((2*N+2,2*N+2),complex)
        mat[:2,0]=u;mat[:2,1:3]=-np.eye(2)
        for j,t in enumerate(T):
            r=2+2*j;c=1+2*j
            mat[r:r+2,c:c+2]=t;mat[r:r+2,c+2:c+4]=-np.eye(2)
        mat[-2:,-3:-1]=np.eye(2);mat[-2:,-1]=-v
        # Row/column equilibration used solely as local zero locator.
        rs=np.linalg.norm(mat,axis=1);need(np.all(rs>0),"zero row")
        scaled=mat/rs[:,None]
        if self.native:scaled,cs=self.native.equilibrate(scaled)
        else:
            cs=np.linalg.norm(scaled,axis=0);need(np.all(cs>0),"zero column")
            scaled=scaled/cs
        cap()
        self.cache[k]=dict(matrix=scaled,raw=mat,scale=cs,rows=rs,local_rank_min=min(ratios),
            outgoing=v,exterior=e,transfers=T)
        return scaled
    def determinant(self,k):return complex(np.linalg.det(self.matrix(k)))
    def residual(self,k):
        A=self.matrix(k);d=self.cache[complex(k)]
        _,S,Vh=np.linalg.svd(A);v=Vh[-1].conj()/d["scale"]
        y=v[-3:-1].copy();y[1]*=self.derivative_scale
        out=d["outgoing"].copy();out[1]*=self.derivative_scale
        return dict(relative_singular_value=float(S[-1]/S[0]),next_rank=float(S[-2]/S[0]),
            local_rank_min=d["local_rank_min"],physical_residual=float(np.linalg.norm(d["raw"]@v)/(np.linalg.norm(d["raw"])*np.linalg.norm(v))),
            outgoing_mismatch=line_distance(y,out),surface_state=y,outgoing=out,
            count_status="NOT_RUN_NONANALYTIC_LOCAL_LOCATOR",phase_cells=self.controls["phase_cells"])

def scaled_radial_phase(problem,lam,*,flux_scale,center=.001,surface=1e-5,mesh=128,rtol=1e-9,budget=30000,policy=ConditioningPolicy()):
    """G05 Sturm-Liouville phase in (zeta,Pi/flux_scale).
    Fixed positive scale, true unwrapped real phase; no w sign division.
    """
    need(math.isfinite(lam) and flux_scale>0 and 16<=mesh<=1024,"radial phase controls")
    b=problem.background;hc=b.central_h
    hi=b.state_at_radius(center*b.radius_km).h;hs=hc*surface;hm=hc*.45
    q=b.state_at_enthalpy(hs);P,Q,W=problem.coeff(q)
    flux=(Q+lam*W)*(1-q.r_km/b.radius_km)/(problem.surface_index+1)
    inner=math.atan2(center**3,3*problem.p0/flux_scale)
    outer=math.atan2(1.,flux/flux_scale);before=problem.evaluations
    def rhs(h,y):
        problem.evaluations+=1;need(problem.evaluations-before<budget,"RESOURCE_LIMIT radial phase")
        q=b.state_at_enthalpy(float(h));P,Q,W=problem.coeff(q);v=y[0]
        return [-(flux_scale*math.cos(v)**2/P+(Q+lam*W)/flux_scale*math.sin(v)**2)/(b.radius_km*q.dPhi_dr)]
    states=[]
    for start,y in ((hi,inner),(hs,outer)):
        a=solve_ivp(rhs,(start,hm),[y],method="DOP853",rtol=rtol,atol=rtol*.01,max_step=hc/mesh)
        need(a.success and a.t[-1]==hm,"NUMERICALLY_UNRESOLVED phase")
        states.append(a.y[0])
    change=max(float(np.max(abs(np.diff(a)))) for a in states)
    return dict(phase=float(states[0][-1]-states[1][-1]),max_step_phase=change,
        phase_status="PHASE_RESOLVED_SAMPLED" if change<=policy.phase_resolution else "NUMERICALLY_UNRESOLVED",
        evaluations=problem.evaluations-before,mesh=mesh,flux_scale=flux_scale)
