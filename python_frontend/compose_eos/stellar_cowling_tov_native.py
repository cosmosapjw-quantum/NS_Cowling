"""Native enthalpy-coordinate TOV background for smooth Cowling calculations.

Physics TOV integration is Fortran DVODE, while Python supplies the original
smooth EOS contract and central-state initialization. All coordinate conversions,
surface normalization, and profile diagnostics are explicitly recorded.
"""
from __future__ import annotations

from dataclasses import dataclass

import ctypes as ct
import numpy as np
from scipy.interpolate import PchipInterpolator

from .stellar_background import (G_SI, C_SI, M_SUN_KG, MSUN_GEOM_KM,
                                 MEV_FM3_TO_GEOM_KM2)
from .stellar_cowling_native import _LOCK, _native_library


@dataclass
class NativeTOVBackground:
    eos: object
    central_density_fm3: float
    h_c: float
    h_start: float
    surface_h: float
    radius_km: float
    mass_geom_km: float
    s: np.ndarray
    profile: np.ndarray
    thermo: np.ndarray
    nfev: int
    config: dict

    backend: str = "Fortran DVODE Adams TOV"

    def __post_init__(self):
        self._tov_pchip = PchipInterpolator(self.s, self.profile, axis=0,
                                            extrapolate=False)
        self._thermo_pchip = PchipInterpolator(self.s, self.thermo, axis=0,
                                               extrapolate=False)
        self.break_h = np.asarray(getattr(self.eos, "break_h", []), dtype=float)

    @property
    def mass_msun(self):
        return self.mass_geom_km/MSUN_GEOM_KM

    def _sample_native(self, s):
        """Get r,m,Pgeom,epsgeom,cs2 without calling the Python EOS."""
        query = np.asarray(s, dtype=float)
        if np.any(~np.isfinite(query)) or np.any(query < self.s[0]) or np.any(query > self.s[-1]):
            raise ValueError("background query outside native profile domain")
        r_m = self._tov_pchip(query)
        therm = self._thermo_pchip(query)
        return r_m,therm

    def coefficients_on_s(self, s):
        """Vectorized coefficient path directly into native Cowling integrator."""
        rm,t=self._sample_native(s)
        r,m=rm[...,0],rm[...,1]
        p=t[...,0]
        h=self.h_start-np.asarray(s)**2
        metric_factor=1.-2*m/r
        if np.any(metric_factor<=0):
            raise RuntimeError("trapped/nonphysical native TOV profile")
        phi=0.5*np.log1p(-2*self.mass_geom_km/self.radius_km)-h+self.surface_h
        lam=-0.5*np.log(metric_factor)
        gp=(m+4*np.pi*r**3*p)/(r*(r-2*m))
        return np.stack((r,phi,lam,gp,t[...,2]),axis=-1)

    def state_at_enthalpy(self, h):
        h=float(h)
        if not self.surface_h<=h<=self.h_start:
            raise ValueError("background query outside native TOV domain")
        s=np.sqrt(max(self.h_start-h,0.))
        r,m=self._tov_pchip(s)
        eos_state=self.eos.state_at_enthalpy(h)
        p=eos_state["p"]*MEV_FM3_TO_GEOM_KM2
        e=eos_state["epsilon"]*MEV_FM3_TO_GEOM_KM2
        lam=-0.5*np.log1p(-2*m/r)
        phi=0.5*np.log1p(-2*self.mass_geom_km/self.radius_km)-h+self.surface_h
        gp=(m+4*np.pi*r**3*p)/(r*(r-2*m))
        return dict(**eos_state,r_km=float(r),m_geom_km=float(m),
                    Phi=float(phi),lambda_metric=float(lam),
                    dPhi_dr_km=float(gp),p_geom_km2=float(p),
                    epsilon_geom_km2=float(e))

    def summary(self):
        return dict(central_density_fm3=self.central_density_fm3,
                    h_c=self.h_c,h_start=self.h_start,
                    surface_h=self.surface_h,
                    radius_km=self.radius_km,mass_msun=self.mass_msun,
                    mass_geom_km=self.mass_geom_km,
                    compactness=self.mass_geom_km/self.radius_km,
                    nfev=self.nfev,config=self.config,backend=self.backend)


def solve_background_native(eos, central_density_fm3, *, r0_km=0.001,
                            rtol=1e-9, atol=1e-11,surface_h=0.,
                            max_step_h=.005,native_samples=8193,
                            method="adams",source_backend=None):
    """TOV numerical evolution exclusively with Fortran DVODE.

    Declared contracts use native source evaluation and grid generation.
    Generic legacy test EOS objects default to the labelled Python reference.
    Explicit fortran_state never falls back to a Python EOS.
    The native profile uses s=sqrt(h_start-h) to regularize center sampling.
    """
    if method not in ("adams","bdf"):
        raise ValueError("native TOV DVODE method must be adams or bdf")
    if not isinstance(native_samples,int) or native_samples<33:
        raise ValueError("native_samples must be an integer >= 33")
    if (not np.all(np.isfinite([central_density_fm3,r0_km,rtol,atol,
                               surface_h,max_step_h]))
        or central_density_fm3<=0 or r0_km<=0 or rtol<=0
        or atol<=0 or max_step_h<=0 or surface_h<0):
        raise ValueError("positive finite native TOV controls required")
    if (bool(getattr(eos,"sharp_interfaces",False)) or
        bool(getattr(getattr(eos,"barotrope",None),"sharp_interfaces",False))):
        raise ValueError("native smooth TOV does not admit Maxwell jump interfaces")
    from .stellar_background import ContractEnthalpyEOS
    from .native_source_state import NativeSourceEOS
    if source_backend is None:
        source_backend="fortran_state" if isinstance(eos,ContractEnthalpyEOS) else "python_reference"
    if source_backend=="fortran_state":
        eos=NativeSourceEOS.wrap(eos)
    elif source_backend!="python_reference":
        raise ValueError("unsupported source backend")
    native_source=isinstance(eos,NativeSourceEOS)
    hc=float(eos.enthalpy_at_density(central_density_fm3))
    center=eos.state_at_enthalpy(hc)
    pc=center["p"]*MEV_FM3_TO_GEOM_KM2
    ec=center["epsilon"]*MEV_FM3_TO_GEOM_KM2
    hstart=hc-2*np.pi*(ec/3+pc)*r0_km*r0_km
    if not surface_h<hstart<hc:
        raise ValueError("center/surface TOV controls leave no stellar interior")
    r0=float(r0_km)
    m0=float(4*np.pi*ec*r0**3/3)
    smax=float(np.sqrt(hstart-surface_h))
    if native_source:
        sgrid,hvalues,source=eos.phase_samples(hstart,surface_h,hstart,surface_h,native_samples,extras=True)
        thermo=np.column_stack((source[1]*MEV_FM3_TO_GEOM_KM2,source[2]*MEV_FM3_TO_GEOM_KM2,source[4]))
    else:
        sgrid=np.linspace(0,smax,native_samples,dtype=np.float64)
        if surface_h>0.:
            hg=np.geomspace(surface_h,hstart,max(1025,native_samples//2))
            sgrid=np.unique(np.r_[sgrid,np.sqrt(np.maximum(hstart-hg,0.))])
        break_h=np.asarray(getattr(eos,"break_h",[]),dtype=float)
        break_h=break_h[(break_h>surface_h)&(break_h<hstart)]
        if len(break_h):
            break_s=np.sqrt(hstart-break_h)
            d=smax/(native_samples-1)
            # Explicit two-sided EOS derivatives at each piece-join.
            widths=np.minimum(0.01*d,np.maximum(1e-10,2e-12/np.maximum(break_s,1e-4)))
            x=np.r_[break_s-widths,break_s,break_s+widths]
            x=x[(x>0)&(x<smax)]
            sgrid=np.unique(np.r_[sgrid,x])
        hvalues=hstart-sgrid*sgrid
        hvalues[0]=hstart
        hvalues[-1]=surface_h
        thermo=np.empty((len(sgrid),3),dtype=np.float64)
        for i,h in enumerate(hvalues):
            state=eos.state_at_enthalpy(float(h))
            thermo[i,:]=[state["p"]*MEV_FM3_TO_GEOM_KM2,
                         state["epsilon"]*MEV_FM3_TO_GEOM_KM2,
                         state["cs2_over_c2"]]
    if not np.all(np.isfinite(thermo)) or np.any(thermo[:,1]<0):
        raise ValueError("native smooth TOV source has nonfinite/invalid thermodynamics")
    thermo_spline=PchipInterpolator(sgrid,thermo[:,:2],axis=0,
                                   extrapolate=False)
    slopes=thermo_spline(sgrid,nu=1)
    n=len(sgrid)
    result=np.empty((2,n),dtype=np.float64,order="F")
    nfev=ct.c_int()
    status=ct.c_int()
    mf={"adams":10,"bdf":22}[method]
    max_ds=min(smax/200.,max_step_h/(2*smax))
    with _LOCK:
        dll=_native_library()
        dll.tov_native_profile(n,np.ascontiguousarray(sgrid),
            np.ascontiguousarray(thermo[:,0]),
            np.ascontiguousarray(thermo[:,1]),
            np.ascontiguousarray(slopes[:,0]),np.ascontiguousarray(slopes[:,1]),
            r0,m0,rtol,atol,min(atol*1.e-3,1.e-15),max_ds,mf,
            result,ct.byref(nfev),ct.byref(status))
    if status.value:
        raise RuntimeError("Fortran TOV DVODE integration rejected: status "+
                           str(status.value))
    radius,mass=result[:,-1]
    if (radius<=2*mass or mass<=0 or radius<=r0
        or not np.isfinite(radius) or not np.isfinite(mass)):
        raise RuntimeError("nonphysical native TOV endpoint")
    config=dict(r0_km=r0_km,rtol=rtol,atol=atol,surface_h=surface_h,
                max_step_h=max_step_h,native_samples=native_samples,
                actual_samples=n,method=method,
                native_profile_coordinate="s=sqrt(h_start-h)",
                original_eos_contract_evaluated_in_python=not native_source,
                source_state_backend="fortran_state" if native_source else "python_reference",
                source_grid_backend="fortran_state" if native_source else "python_reference")
    return NativeTOVBackground(eos,central_density_fm3,hc,hstart,surface_h,
                               float(radius),float(mass),sgrid,result.T.copy(),
                               thermo,int(nfev.value),config,
                               backend="Fortran DVODE "+method.capitalize()+" TOV")


class TOVContractError(ValueError):
    """A failed N03 background contract never returns an accepted TOVState."""
    def __init__(self, code, detail):
        self.code=code
        super().__init__(f"{code}: {detail}")


@dataclass(frozen=True)
class TOVState:
    """A phase-local TOV state in N01 geometric-km units.

    Derivatives are the physical TOV RHS, not derivatives of a fitted
    geometry interpolant. The finite cutoff is a truncated-model convention.
    """
    h: float
    r_km: float
    m_geom_km: float
    p_geom_km2: float
    epsilon_geom_km2: float
    n_fm3: float
    mu_MeV: float
    chi: float
    Phi: float
    Lambda: float
    dPhi_dr_km: float
    dm_dr: float
    dP_dr_km3: float
    phase_side: str
    surface_definition: dict
    valid: bool=True


def _finite_scalar(x, name, *, positive=False):
    if isinstance(x,(bool,np.bool_)) or not isinstance(x,(int,float,np.integer,np.floating)):
        raise TOVContractError("INVALID_INPUT",name+" must be a real scalar")
    try:
        x=float(x)
    except (OverflowError,ValueError):
        raise TOVContractError("INVALID_INPUT",name+" outside binary64") from None
    if not np.isfinite(x) or (positive and x<=0):
        raise TOVContractError("INVALID_INPUT",name+" must be finite"+(" and positive" if positive else ""))
    return x


def _check_geometry(r,m):
    if not np.all(np.isfinite([r,m])) or r<=0 or m<=0:
        raise TOVContractError("INVALID_GEOMETRY","positive finite radius and gravitational mass required")
    if r-2*m<=64*np.finfo(float).eps*r:
        raise TOVContractError("UNRESOLVED_HORIZON","r-2m is nonpositive or not numerically resolved")


def _center_metadata(hc,pc,ec,chi,r0):
    # Geometric-km coefficients with a smooth central phase.
    a=4*np.pi*(ec/3+pc);m3=4*np.pi*ec/3
    p2=-(ec+pc)*a/2;e2=p2/chi;m5=4*np.pi*e2/5
    b=m5+4*np.pi*p2+2*m3*a
    return dict(order="leading h(r^2), m(r^3); next terms diagnostic only",
        h_c=hc,r0_km=r0,m3=m3,a=a,p2=p2,m5=m5,h4=-b/4,
        pressure4=-((ec+pc)*b+(e2+p2)*a)/4,
        omitted_h4_term=-b*r0**4/4,omitted_m5_km=m5*r0**5,
        note="local Taylor coefficients in a smooth central phase; not rigorous error bounds")


def _surface_definition(eos,hs,policy,requested):
    st=eos.state_at_enthalpy(hs)
    p=float(st["p"]*MEV_FM3_TO_GEOM_KM2)
    from .stellar_background import MEV_FM3_TO_PA
    actual=float(st["p"]*MEV_FM3_TO_PA)
    if not np.isfinite(actual) or actual<=0:
        raise TOVContractError("BLOCKED_INPUT","positive surface pressure not resolved")
    return dict(policy=policy,requested_cutoff=requested,
        actual_h=float(hs),actual_pressure_pa=actual,actual_pressure_geom_km2=p,
        time_normalization="finite_cutoff_schwarzschild_time",vacuum_matching=False)


def solve_tov_contract(eos, central_density_fm3, *, surface_h=None, p_cut_pa=None,
                       r0_km=.001,rtol=3e-10,atol=3e-11,max_step_h=.004,
                       native_samples=2049,method="adams"):
    """N03 production background boundary (not the N11 public dispatcher).

    Require an N02 declared source and exactly one positive finite cutoff.
    Use the existing native DVODE/PCHIP consumers, preserving their arithmetic.
    The test-only incompressible/generic EOS path is deliberately excluded.
    """
    from .native_source_state import NativeSourceEOS,NativeSourceError
    from .stellar_background import MEV_FM3_TO_PA
    from .stellar_sharp_native import solve_sharp_background_native
    from scipy.optimize import brentq
    nc=_finite_scalar(central_density_fm3,"central_density_fm3",positive=True)
    r0=_finite_scalar(r0_km,"r0_km",positive=True)
    for k,x in (("rtol",rtol),("atol",atol),("max_step_h",max_step_h)):
        _finite_scalar(x,k,positive=True)
    if not 1e-13<=rtol<=1e-3 or type(native_samples) is not int or not 129<=native_samples<=1000000:
        raise TOVContractError("INVALID_INPUT","invalid tolerance or sample count")
    if method not in ("adams","bdf"):
        raise TOVContractError("INVALID_INPUT","unsupported DVODE method")
    if (surface_h is None)==(p_cut_pa is None):
        raise TOVContractError("INVALID_INPUT","exactly one positive surface_h or p_cut_pa required")
    try:
        e=NativeSourceEOS.wrap(eos)
        hc=e.enthalpy_at_density(nc)
        if e._transition(hc) is not None:
            raise TOVContractError("BLOCKED_INPUT","central state at coexistence")
        c=e.state_at_enthalpy(hc)
        pc=c["p"]*MEV_FM3_TO_GEOM_KM2;ec=c["epsilon"]*MEV_FM3_TO_GEOM_KM2;chi=c["cs2_over_c2"]
        if not (pc>0 and ec>0 and 0<chi<=1+1e-10):
            raise TOVContractError("BLOCKED_INPUT","central EOS state is not admitted")
        if surface_h is not None:
            hs=_finite_scalar(surface_h,"surface_h",positive=True)
            policy="finite_enthalpy_cutoff";requested=dict(value=hs,unit="1")
        else:
            target=_finite_scalar(p_cut_pa,"p_cut_pa",positive=True)
            if target>=c["p"]*MEV_FM3_TO_PA:
                raise TOVContractError("BLOCKED_INPUT","pressure cutoff must be below central pressure")
            for t in e.transitions:
                if abs(target/(t["p"]*MEV_FM3_TO_PA)-1)<=2e-12:
                    raise TOVContractError("BLOCKED_INPUT","pressure cutoff at coexistence requires an unambiguous phase event")
            # Native states evaluated in a bounded scalar root search; no
            # Python EOS law evaluation or extrapolation.
            hs=brentq(lambda h:e.state_at_enthalpy(h)["p"]*MEV_FM3_TO_PA-target,
                      0.,hc,xtol=np.nextafter(0.,1.),rtol=4*np.finfo(float).eps,maxiter=128)
            policy="finite_pressure_cutoff";requested=dict(value=target,unit="Pa")
        h0=hc-2*np.pi*(ec/3+pc)*r0**2
        if not 0<hs<h0<hc:
            raise TOVContractError("BLOCKED_INPUT","center correction or cutoff unresolved/outside interior")
        if e._transition(hs) is not None or e._transition(h0) is not None:
            raise TOVContractError("BLOCKED_INPUT","center/surface lies in a Maxwell coexistence band")
        if any(h0<=t["h"]<hc for t in e.transitions):
            raise TOVContractError("BLOCKED_INPUT","center expansion crosses a Maxwell interface")
        _check_geometry(r0,4*np.pi*ec*r0**3/3)
        meta=_surface_definition(e,hs,policy,requested)
        if p_cut_pa is not None and abs(meta["actual_pressure_pa"]/target-1)>2e-10:
            raise TOVContractError("NUMERICAL_NONCONVERGENCE","pressure cutoff inversion failed")
        kw=dict(r0_km=r0,rtol=rtol,atol=atol,surface_h=hs,max_step_h=max_step_h,
                native_samples=native_samples,method=method,source_backend="fortran_state")
        star=solve_sharp_background_native(e,nc,**kw) if e.transitions else solve_background_native(e,nc,**kw)
        _check_geometry(star.radius_km,star.mass_geom_km)
        star.config.update(surface_definition=meta,center_expansion=_center_metadata(hc,pc,ec,chi,r0),
                           source_jump_count=len(e.transitions),
                           crossed_jump_count=len(getattr(star,"interfaces",[])),
                           background_contract="ns_cowling.tov_state.v1")
        # Force an actual endpoint query before releasing a validated background.
        tov_state_at_enthalpy(star,hs)
        return star
    except TOVContractError:
        raise
    except NativeSourceError as exc:
        raise TOVContractError("BLOCKED_INPUT",str(exc)) from exc
    except (ValueError,OverflowError) as exc:
        raise TOVContractError("INVALID_INPUT",str(exc)) from exc
    except RuntimeError as exc:
        # No alternate solver fallback. Distinguish known build failures.
        code="BLOCKED_ENV" if "compiler failure" in str(exc) or "source unavailable" in str(exc) else "NUMERICAL_FAILURE"
        raise TOVContractError(code,str(exc)) from exc


def tov_state_at_enthalpy(star,h,*,side=None):
    """Strict phase-local state query for a background admitted by solve_tov_contract."""
    h=_finite_scalar(h,"h")
    if star.config.get("background_contract")!="ns_cowling.tov_state.v1":
        raise TOVContractError("INVALID_BACKGROUND","N03 background receipt required")
    if not star.surface_h<=h<=star.h_start:
        raise TOVContractError("OUT_OF_DOMAIN","outside integrated enthalpy interval")
    if side not in (None,"low","high"):
        raise TOVContractError("INVALID_INPUT","side must be low/high at coexistence")
    e=star.eos
    t=e.transitions[0] if e.transitions else None
    event=t is not None and h==t["h"]
    if event:
        if side is None:
            raise TOVContractError("PHASE_SIDE_REQUIRED","exact Maxwell event requires low/high")
        if not getattr(star,"interfaces",[]):
            raise TOVContractError("OUT_OF_DOMAIN","event was not crossed by this star")
        phase=side
    else:
        phase="regular" if t is None else ("low" if h<t["h"] else "high")
        if side is not None and side!=phase:
            raise TOVContractError("OUT_OF_DOMAIN","requested side is not the local physical phase")
    try:
        if hasattr(star,"solution"):
            r,m=map(float,star.solution.sol(h,side="low" if phase=="low" else "high"))
        else:
            r,m=map(float,star._tov_pchip(np.sqrt(star.h_start-h)))
        _check_geometry(r,m);_check_geometry(star.radius_km,star.mass_geom_km)
        s=e.state_at_enthalpy(h,"low" if phase=="low" else "high")
        p=s["p"]*MEV_FM3_TO_GEOM_KM2;eps=s["epsilon"]*MEV_FM3_TO_GEOM_KM2;chi=s["cs2_over_c2"]
        if not (p>0 and eps>0 and s["n"]>0 and s["mu"]>0 and 0<chi<=1+1e-10):
            raise TOVContractError("INVALID_GEOMETRY","invalid phase-local thermodynamics")
        a=np.empty((5,1),order="F");status=ct.c_int(-1)
        with _LOCK:
            _native_library().tov_native_geometry(1,np.array([h]),star.surface_h,star.mass_geom_km,star.radius_km,
                np.asfortranarray([[r],[m]]),np.array([p]),np.array([chi]),a,ct.byref(status))
        if status.value:
            raise TOVContractError("INVALID_GEOMETRY",f"native geometry status {status.value}")
        _,phi,lam,gp,_=map(float,a[:,0])
        return TOVState(h,r,m,float(p),float(eps),float(s["n"]),float(s["mu"]),float(chi),phi,lam,gp,
            float(4*np.pi*r*r*eps),float(-(eps+p)*gp),phase,dict(star.config["surface_definition"]))
    except TOVContractError:
        raise
    except (ValueError,RuntimeError) as exc:
        raise TOVContractError("NUMERICAL_FAILURE",str(exc)) from exc
