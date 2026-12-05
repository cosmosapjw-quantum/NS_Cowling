"""G11 holomorphic-frame matching and bounded numerical root accounting.
Only raw complex determinants participate in winding. SVD and projective
residuals are nonanalytic diagnostics, never spectral functions.
"""
from dataclasses import dataclass
import math
import ctypes as ct
import hashlib
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root
from .contours import SpectralWindow,Pole,Evaluator,CountError,need,root_count,beyn_moments
from .exterior import ExteriorProblem,line_distance
from .polar import PolarOperator
from .axial import AxialOperator
from .operators import C_KM

@dataclass
class SpectrumReport:
    window:dict
    status:str
    roots:list
    counts:dict
    unresolved_tiles:list
    duplicates:list
    attempted:list
    frequency_evaluations:int

def solve_window(fun,window,*,seeds=(),pole_registry=(),n=8,budget=256,
                 duplicate_tol=2e-7,root_tol=1e-8,validator=None,analytic=True,
                 subdisks=(),pole_registry_complete=True,max_tiles=16,max_seeds=32):
    """Finite, seeded local locator with independent count. No auto recursion.
    Multiplicity determined from a disjoint small contour, not seed count.
    """
    need(analytic is True,"analytic determinant contract required")
    need(type(max_tiles) is int and 1<=max_tiles<=64 and
         type(max_seeds) is int and 1<=max_seeds<=64,"finite search caps")
    if len(seeds)>max_seeds or len(subdisks)>max_tiles:
        return SpectrumReport(window.record(),"INCOMPLETE_WINDOW",[],{},
            [dict(window=window.record(),reason="RESOURCE_LIMIT seeds/tiles")],[],[],0)
    if not pole_registry_complete:
        return SpectrumReport(window.record(),"INCOMPLETE_WINDOW",[],{},
            [dict(window=window.record(),reason="UNRESOLVED_POLES")],[],[],0)
    if window.sheet!="entire_fixture" and validator is None:
        return SpectrumReport(window.record(),"INCOMPLETE_WINDOW",[],{},
            [dict(window=window.record(),reason="INDEPENDENT_PHYSICAL_VALIDATOR_REQUIRED")],[],[],0)
    ev=fun if isinstance(fun,Evaluator) else Evaluator(fun,budget)
    count=root_count(ev,window,pole_registry,n=n)
    out=SpectrumReport(window.record(),"INCOMPLETE_WINDOW",[],{"parent":count,"subcontours":[]},[],[],[],0)
    def fail(reason,where=None):
        out.unresolved_tiles.append(dict(window=(where or window).record(),reason=reason))
    if count["status"]!="COUNT_STABLE_NUMERICALLY":
        fail(count.get("reason",count["status"]));out.frequency_evaluations=ev.calls;return out
    # Local root polishing is intentionally not claimed complete.
    # Seeds may come from contour moments or independent search.
    found=[]
    vals=count["levels"][-1]["values"];scale=float(max(abs(vals)))
    for seed in seeds:
        try:
            def f(v):
                z=complex(*v)
                need(window.contains(z),"LOCATOR_LEFT_WINDOW")
                y=ev(z)/scale
                return [y.real,y.imag]
            # An already accurate seed still must pass independent validation
            # and a subcontour count; avoid iterations at the roundoff floor.
            z=complex(seed)
            need(window.contains(z),"LOCATOR_LEFT_WINDOW")
            if abs(ev(z))/scale<=root_tol*.1:
                success=True;nfev=1
            else:
                a=root(f,[z.real,z.imag],tol=1e-10,options={"maxfev":36})
                z=complex(*a.x);success=bool(a.success);nfev=int(a.nfev)
            res=abs(ev(z))/scale
            row=dict(seed=complex(seed),root=z,solver_success=success,scaled_residual=res,nfev=nfev)
            out.attempted.append(row)
            if not window.contains(z) or res>root_tol:
                fail("unpolished candidate");continue
            # A root may be returned with success=False at machine precision.
            # It still requires a contour multiplicity and independent validator.
            if any(abs(z-u)<=duplicate_tol for u in found):
                out.duplicates.append(dict(candidate=z,representative=min(found,key=lambda u:abs(u-z)),relation="proximity_only_until_multiplicity_check"))
            else:found.append(z)
        except (CountError,ValueError,ArithmeticError,np.linalg.LinAlgError) as e:
            out.attempted.append(dict(seed=complex(seed),reason=str(e)));fail(str(e))
    # If caller supplies tiles, they must be disjoint and contained in parent.
    # Otherwise use disjoint disks about candidates; remainder count is checked
    # by additivity, not by declaring unvisited region mode-free.
    if subdisks:
        tiles=list(subdisks)
    else:
        if len(found)>max_tiles:
            fail("RESOURCE_LIMIT tiles");out.frequency_evaluations=ev.calls;return out
        tiles=[]
        for z in found:
            r=min(window.radius*.20,(window.radius-abs(z-window.center))*.45,
                  min((abs(z-u)*.30 for u in found if u!=z),default=window.radius))
            if r<=duplicate_tol:fail("unresolved near-coincident roots");continue
            tiles.append(SpectralWindow(z,r,window.ell,window.parity,window.sheet,window.exclusions))
    need(all(abs(t.center-window.center)+t.radius<window.radius for t in tiles),"tile containment")
    need(all(abs(a.center-b.center)>a.radius+b.radius for i,a in enumerate(tiles) for b in tiles[i+1:]),"tile overlap")
    for t in tiles:
        ct=root_count(ev,t,pole_registry,n=n);out.counts["subcontours"].append(ct)
        in_tile=[z for z in found if t.contains(z)]
        if ct["status"]!="COUNT_STABLE_NUMERICALLY" or ct["zero_count"] is None:
            fail(ct.get("reason","tile count"),t);continue
        m=ct["zero_count"]
        if m==0 and not in_tile:continue
        if len(in_tile)!=1 or m<1:
            fail("tile candidates/multiplicity unresolved",t);continue
        z=in_tile[0]
        # For repeated roots we know total algebraic order of the tile.
        # No splitting/individual multiplicity certificate from proximity.
        try:
            evidence={} if validator is None else validator(z,t,m)
            if validator is not None and evidence.get("accepted") is not True:
                fail("independent candidate verification failed",t);continue
            if m>1 and evidence.get("verified_algebraic_multiplicity")!=m:
                fail("cluster multiplicity not individually resolved",t);continue
            out.roots.append(dict(z=z,multiplicity=m,multiplicity_scope="tile_total_numerical",
                residual=abs(ev(z))/scale,validation=evidence,tile=t.record()))
        except (CountError,ValueError,ArithmeticError,np.linalg.LinAlgError) as e:fail(str(e),t)
    recovered=sum(v["multiplicity"] for v in out.roots)
    out.counts.update(recovered_multiplicity=recovered,unaccounted_multiplicity=count["zero_count"]-recovered)
    if recovered!=count["zero_count"]:fail("parent count minus recovered tile multiplicities")
    if recovered==count["zero_count"] and not out.unresolved_tiles:
        out.status="COUNT_MATCHED_NUMERICALLY"
    out.frequency_evaluations=ev.calls
    return out

class NativeMatchingKernel:
    """Raw complex determinant ABI, no frequency-dependent rescaling."""
    def __init__(self,path):
        p=Path(path).resolve();need(p.is_file(),"BLOCKED_ENV matching kernel")
        self.sha256=hashlib.sha256(p.read_bytes()).hexdigest();self.lib=ct.CDLL(str(p))
        f=self.lib.gr_match_det
        arr=np.ctypeslib.ndpointer(dtype=np.float64,flags=("F_CONTIGUOUS","ALIGNED"))
        f.argtypes=[ct.c_int,arr,arr,ct.POINTER(ct.c_double),ct.POINTER(ct.c_double),ct.POINTER(ct.c_int)]
        f.restype=None
    def determinant(self,A):
        A=np.asarray(A,complex);need(A.shape in ((2,2),(5,5)) and np.isfinite(A).all(),"matrix")
        r=ct.c_double();i=ct.c_double();s=ct.c_int(-1)
        self.lib.gr_match_det(A.shape[0],np.asfortranarray(A.real),np.asfortranarray(A.imag),
            ct.byref(r),ct.byref(i),ct.byref(s))
        need(s.value==0,"native determinant rejected")
        return complex(r.value,i.value)

class StellarMatching:
    """Fixed controls on a declared disk, analytic continuum frame.
    Adaptive integrator is a numerical approximation, NOT rigorously
    holomorphic in floating point; no dynamic phase/SVD normalization.
    """
    def __init__(self,b,window,*,closure="equilibrated",polar_native=None,axial_native=None,
                 exterior_native=None,method="complex_contour",center=.003,surface=2e-4,
                 match=.45,rtol=3e-8,step=.05,mesh=24,angle=None,endpoint=None,
                 order=14,collocation_points=80,collocation_scale=None,
                 basis_change=None,junction_laws=(),matching_native=None,max_operator=200000):
        need(window.sheet=="retarded_right_upper_ray","physical sheet")
        need(b.vacuum_matched and method in ("complex_contour","compactified_collocation"),"exterior method")
        need(0<center<.03 and 0<surface<.01 and .2<=match<=.8,"fixed cuts")
        self.b=b;self.window=window;self.R=b.radius_km;self.M=b.mass_geom_km
        self.scale=C_KM/self.M;self.method=method;self.closure=closure
        self.ext=ExteriorProblem.from_background(b,window.ell,window.parity,native=exterior_native)
        k=complex(window.center)
        self.theta=float(max(0.,-np.angle(k)+.5) if angle is None else angle)
        need((k*np.exp(1j*self.theta)).imag-window.radius>.03*(abs(k)+window.radius),
            "UNRESOLVED_OUTGOING fixed ray not decaying across entire disk")
        self.endpoint=float(max(55.,24/(abs(k)-window.radius)) if endpoint is None else endpoint)
        self.order=order;self.rtol=rtol;self.center=center;self.surface=surface
        self.match=match;self.step=step;self.mesh=mesh
        self.N=collocation_points;self.L=float(max(3.,2/abs(k)) if collocation_scale is None else collocation_scale)
        self.max_operator=max_operator;self.evaluations=0;self.frequency_calls=0;self.cache={}
        self.parity=window.parity;self.matching_native=matching_native
        need(matching_native is None or isinstance(matching_native,NativeMatchingKernel),"matching kernel")
        need(basis_change is None or self.parity=="polar","basis change only for polar two-column frame")
        self.basis_change=np.eye(2,dtype=complex) if basis_change is None else np.array(basis_change,complex,copy=True)
        need(self.basis_change.shape==(2,2) and abs(np.linalg.det(self.basis_change))>1e-10,"constant nonsingular basis change")
        self.laws=tuple(junction_laws)
        need(not self.laws,"explicit conversion laws not consumed in G11 scoped engine")
        if self.parity=="polar":
            need(not b.crossings and not self.laws,"G11 scoped smooth material only")
            self.inside=PolarOperator(b,closure,window.ell,native=polar_native)
            need(b.eos.kind=="analytic" and b.eos.complete or
                 b.eos.kind=="kr_energy_polytrope" and b.eos.index==1.,"scoped vanishing-density polar endpoint")
            self.hi=b.state_at_radius(center*self.R).h;self.hs=b.central_h*surface;self.hm=b.central_h*match
        else:
            self.inside=AxialOperator(b,window.ell,native=axial_native)
            need(not self.inside.diagnostic_only,"no geometry-only physical candidate")
        self.controls=dict(theta=self.theta,endpoint=self.endpoint,order=order,rtol=rtol,center=center,
            surface=surface,match=match,step=step,mesh=mesh,method=method,collocation_points=self.N,
            collocation_scale=self.L,normalization="raw fixed center/surface frames and phase-stripped Jost pair",
            sheet=window.sheet,known_determinant_poles=[],background_identity=b.identity,
            exterior_identity=self.ext.identity,interior_identity=self.inside.identity,
            matching_native_sha256=None if matching_native is None else matching_native.sha256,
            basis_change=self.basis_change.copy(),window=window.record(),operator_budget=max_operator)
    def _used(self):
        return self.ext.evaluations+(self.inside.operator_evaluations if self.parity=="polar" else self.inside.evaluations)
    def _cap(self):
        need(self._used()<self.max_operator,"RESOURCE_LIMIT operator evaluations")
    def _polar_frames(self,omega):
        p=self.inside;b=self.b;w=p.frequency(omega)
        inn=p.regular_basis(omega,self.center*self.R)@self.basis_change
        out,raw=p._surface_basis(omega,self.hs,1)
        def ivp(start,y0):
            shape=y0.shape
            def rhs(h,y):
                self._cap()
                q=b.state_at_enthalpy(float(h));qv=p.q(q);f=p._scaled(qv,w,y.reshape(shape))[0]
                return (-f/(qv[0]*qv[0]*qv[6])).reshape(-1)
            s=solve_ivp(rhs,(start,self.hm),y0.reshape(-1),method="DOP853",rtol=self.rtol,
                atol=self.rtol*1e-4,max_step=b.central_h*self.step)
            need(s.success and s.t[-1]==self.hm,"UNRESOLVED interior IVP")
            return s.y[:,-1].reshape(shape)
        I=ivp(self.hi,inn);O=ivp(self.hs,out)
        master=np.column_stack([p.surface_state_to_master(raw[:,j],omega) for j in range(3)])
        return I,O,master
    def matching_matrix(self,k):
        k=complex(k);need(np.isfinite(k) and abs(k-self.window.center)<=self.window.radius*(1+1e-12),"frequency outside fixed analytic disk")
        if k in self.cache:return self.cache[k]["matrix"]
        self._cap();self.frequency_calls+=1;om=k*self.scale
        if self.method=="complex_contour":
            e=self.ext.contour(om,self.R,theta=self.theta,endpoint=self.endpoint,order=self.order,
                rtol=min(self.rtol,2e-9),budget=max(1,self.max_operator-self._used()))
        else:e=self.ext.collocation(om,self.R,theta=self.theta,points=self.N,scale=self.L)
        v=np.array(e["state"],complex,copy=True);v[1]*=self.R/self.M
        if self.parity=="axial":
            a=self.inside.propagate_regular(om,r0_fraction=self.center,mesh=self.mesh,rtol=self.rtol,
                profile_points=5,max_evaluations=max(1,self.max_operator-self._used()))
            mat=np.column_stack([a["surface_state"],-v]);meta=dict(interior=a["surface_state"])
        else:
            I,O,S=self._polar_frames(om)
            # Four continuity rows and analytic outgoing wedge on three raw
            # surface columns. Avoid dividing by exterior Z and interior null vector.
            mat=np.zeros((5,5),complex);mat[:4,:2]=I;mat[:4,2:]=-O
            mat[4,2:]=S[0]*v[1]-S[1]*v[0];meta=dict(surface_master=S)
        need(np.isfinite(mat).all(),"NONFINITE_MATRIX")
        self._cap();self.evaluations=self._used()
        self.cache[k]=dict(matrix=mat,exterior=v,exterior_meta=e,**meta)
        return mat
    def determinant(self,k):
        A=self.matching_matrix(k)
        return self.matching_native.determinant(A) if self.matching_native else complex(np.linalg.det(A))
    def residual(self,k):
        A=self.matching_matrix(k);sc=np.linalg.norm(A,axis=0)
        need(np.all(sc>0),"zero matching column")
        _,s,v=np.linalg.svd(A/sc,full_matrices=True)
        a=v[-1].conj()/sc;z=self.cache[complex(k)]
        if self.parity=="axial":m=z["interior"]
        else:m=z["surface_master"]@a[2:]
        return dict(svd_relative=float(s[-1]/s[0]),matching_relative=float(np.linalg.norm(A@a)/(np.linalg.norm(A)*np.linalg.norm(a))),
            outgoing_mismatch=line_distance(m,z["exterior"]),interior_master=m,exterior_master=z["exterior"],
            singular_values=s,amplitudes=a)
