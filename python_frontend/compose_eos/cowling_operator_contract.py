"""N04 physical Cowling operator and diagnostic contract.

Real ell=2, equilibrium-barotropic, positive finite cutoff. The diagnostic
kinetic product is NOT the legacy cross-star W-shape tracking gate.
"""
from dataclasses import dataclass
import ctypes as ct
import math
import numpy as np
from .stellar_cowling import C_KM_S

class CowlingContractError(RuntimeError):
    def __init__(self,code,detail):
        self.code=code
        super().__init__(f"{code}: {detail}")

_TINY=np.finfo(float).tiny
_HUGE=np.finfo(float).max
_LO=math.sqrt(_TINY)
_HI=math.sqrt(_HUGE/2)

def _require(test,detail,code="NUMERICAL_FAILURE"):
    if not test: raise CowlingContractError(code,detail)

def _state(x,name):
    x=np.asarray(x,dtype=np.float64)
    _require(x.shape==(2,) and np.all(np.isfinite(x)),name+" must be a finite pair")
    s=float(np.max(np.abs(x)))
    _require(_LO<=s<=_HI,name+" unresolved amplitude")
    return x

def _omega(f):
    _require(not isinstance(f,(bool,np.bool_)) and np.isscalar(f),"scalar frequency required","INVALID_INPUT")
    k=2*np.pi*float(f)/C_KM_S
    _require(math.isfinite(k) and _LO<=k<=math.sqrt(_HUGE),"frequency outside squared binary64 range","INVALID_INPUT")
    return k

def _coefficients(state,ell,closure):
    _require(type(ell) is int and ell==2 and closure=="Gamma1=Gamma_eq","only equilibrium ell=2 is qualified","UNSUPPORTED_SCOPE")
    a=np.array([state[k] for k in ("r_km","Phi","lambda_metric","dPhi_dr_km","cs2_over_c2")],dtype=float)
    _require(np.all(np.isfinite(a)) and a[0]>0 and a[3]>0 and 0<a[4]<=1+1e-10,
             "invalid radius, gradient or equilibrium sound speed","INVALID_INPUT")
    return a

def radial_rhs_native(state,y,frequency_hz,*,ell=2,closure="Gamma1=Gamma_eq"):
    """Point probe of the very radial kernel called by DVODE."""
    from . import stellar_cowling_native as n
    a=_coefficients(state,ell,closure); y=_state(y,"scaled state")
    k=_omega(frequency_hz); out=np.zeros(2);st=ct.c_int(-1)
    with n._LOCK:
        n._native_library().cowling_native_rhs_point(k,ell,a,np.ascontiguousarray(y),out,ct.byref(st))
    _require(st.value==0,"native radial operator rejected")
    return out

def center_coefficients(e,p,chi,phi_c,frequency_hz,*,ell=2):
    """Next regular even coefficients (geometric km); w0=1, v0=-1/ell."""
    _require(type(ell) is int and ell==2,"only ell=2 qualified","UNSUPPORTED_SCOPE")
    _require(np.all(np.isfinite([e,p,chi,phi_c])) and e>0 and p>0 and 0<chi<=1+1e-10,
             "invalid central thermodynamics","INVALID_INPUT")
    k=_omega(frequency_hz)
    a=4*np.pi*(e/3+p);b=4*np.pi*e/3
    w0,v0=1.,-1./ell
    M=np.array([[ell+3.,ell*(ell+1.)],[1.,ell+2.]])
    B=np.array([(k*k*np.exp(-2*phi_c)*v0+a*w0)/chi-ell*(ell+1.)*b*v0,2*a*v0-b*w0])
    coeff=np.linalg.solve(M,B)
    _require(np.all(np.isfinite(coeff)),"nonfinite center correction")
    return np.array([w0,v0]),coeff

def match_diagnostics(ui,uo):
    """Historical signed determinant and LS join; fail closed on bad operands.

    The ordinary arithmetic order is intentionally identical to C20. This
    is NOT a robust frequency-error estimate. Independent rescaling belongs
    at shooting initialization, not at the numerical acceptance gate.
    """
    u=_state(ui,"inner match");v=_state(uo,"outer match")
    with np.errstate(over="ignore",under="ignore",invalid="ignore",divide="ignore"):
        nu=np.linalg.norm(u);nv=np.linalg.norm(v);den=nu*nv
        _require(np.isfinite(den) and den>_TINY,"unresolved matching denominator")
        det=(u[0]*v[1]-u[1]*v[0])/den
        dot=np.dot(u,v); vv=np.dot(v,v)
        scale=dot/vv
        join=np.linalg.norm(u-scale*v)/nu
    _require(np.all(np.isfinite([det,scale,join])) and (dot==0 or scale!=0),
             "nonfinite or underflowed full-state join")
    return float(det),float(scale),float(join)

def surface_diagnostics(state,y,frequency_hz,*,ell=2,closure="Gamma1=Gamma_eq"):
    """Signed normalized boundary and term-relative residual (not delta P)."""
    r,phi,lam,gp,_=_coefficients(state,ell,closure)
    u=_state(y,"surface state");k=_omega(frequency_hz)
    with np.errstate(over="ignore",under="ignore",invalid="ignore",divide="ignore"):
        A=k*k*np.exp(lam-2*phi)*r;B=gp
        z=np.array([B,A]);_state(z,"surface covector")
        # Compute dot on individually scaled vectors; zero vector or an
        # underflowing nonzero component cannot count as a zero residual.
        zs=z/np.max(np.abs(z));us=u/np.max(np.abs(u))
        t=zs*us
        _require(np.all((t!=0)|(zs==0)|(us==0)) and np.sum(abs(t))>_TINY,
                 "unresolved surface terms")
        q=float(np.sum(t))
        signed=q/(np.linalg.norm(zs)*np.linalg.norm(us))
        relative=abs(q)/np.sum(abs(t))
    _require(np.all(np.isfinite([signed,relative])),"invalid surface residual")
    return dict(signed=float(signed),term_relative=float(relative),A_per_km=float(A),B_per_km=float(B))

def profile_scale(W,V):
    """Existing W-peak normalization; guard representability before export."""
    W=np.asarray(W,dtype=float);V=np.asarray(V,dtype=float)
    _require(W.ndim==1 and V.shape==W.shape and len(W)>0 and np.all(np.isfinite(W)) and np.all(np.isfinite(V)),
             "invalid physical profile")
    norm=float(np.max(abs(W)))
    _require(norm>=_LO,"zero/underflowed radial profile norm")
    with np.errstate(over="ignore",under="ignore",invalid="ignore"):
        a=W/norm;b=V/norm
    _require(np.all(np.isfinite(a)) and np.all(np.isfinite(b)) and np.all((W==0)|(a!=0)) and np.all((V==0)|(b!=0)),
             "profile normalization loses a nonzero component")
    return norm

def kinetic_product(r,H,phi,lam,phase,W,V,Wb=None,Vb=None,*,ell=2):
    """Same-background, real, phasewise trapezoid kinetic product.

    r km, H=e+p km^-2, physical W km^3 and V km^2. Returns geometric
    K in km^3, and signed dimensionless overlap. Identical mesh required.
    No interpolation across interfaces. Input scale arbitrary within the
    representable positive-normal absolute K range.
    """
    _require(type(ell) is int and ell==2,"only ell=2 qualified","UNSUPPORTED_SCOPE")
    _require((Wb is None)==(Vb is None),"second mode must supply W and V","INVALID_INPUT")
    r,H,phi,lam,W,V,Wb,Vb=(np.asarray(x,dtype=float) for x in (r,H,phi,lam,W,V,W if Wb is None else Wb,V if Vb is None else Vb))
    phase=np.asarray(phase)
    _require(r.ndim==1 and len(r)>=2 and all(x.shape==r.shape and np.all(np.isfinite(x)) for x in (r,H,phi,lam,W,V,Wb,Vb)),
             "kinetic product requires common finite 1-D mesh","INVALID_INPUT")
    _require(phase.shape==r.shape and np.issubdtype(phase.dtype,np.integer) and np.all(np.isin(phase,[0,1])) and phase[0]==0 and np.all(np.diff(phase)>=0),
             "invalid phase ordering","INVALID_INPUT")
    _require(np.all(r>0) and np.all(H>0) and np.all(np.diff(r)>=0),"nonpositive weight or unordered radii","INVALID_INPUT")
    cuts=np.flatnonzero(np.diff(phase))+1
    _require(len(cuts)<=1 and all(r[i]==r[i-1] for i in cuts),"phase endpoints must share areal radius","INVALID_INPUT")
    with np.errstate(over="ignore",under="ignore",invalid="ignore",divide="ignore"):
        L=math.sqrt(ell*(ell+1))
        u=np.stack([W/r,L*V]);v=np.stack([Wb/r,L*Vb])
        su=float(np.max(abs(u)));sv=float(np.max(abs(v)))
        _require(np.all(np.isfinite([su,sv])) and su>=_TINY and sv>=_TINY,"zero/underflowed kinetic displacement")
        u=u/su;v=v/sv
        weight=H*np.exp(lam-phi)
        _require(np.all(np.isfinite(weight)) and np.all(weight>0),"invalid kinetic weight")
        # Divide weights by a common maximum; absolute K is restored only
        # after positive scaled quadratic forms are computed.
        sw=float(np.max(weight));weight=weight/sw
        aa=bb=ab=0.
        byphase=[]
        for ix in np.split(np.arange(len(r)),cuts):
            _require(len(ix)>=2 and r[ix[-1]]>r[ix[0]],"zero-width kinetic phase","INVALID_INPUT")
            rr=r[ix];q=weight[ix]
            x=float(np.trapezoid(q*np.sum(u[:,ix]**2,axis=0),rr))
            y=float(np.trapezoid(q*np.sum(v[:,ix]**2,axis=0),rr))
            z=float(np.trapezoid(q*np.sum(u[:,ix]*v[:,ix],axis=0),rr))
            aa+=x;bb+=y;ab+=z
            byphase.append([x,y,z])
        _require(np.all(np.isfinite([aa,bb,ab])) and aa>0 and bb>0,"invalid kinetic quadratic form")
        overlap=ab/math.sqrt(aa)/math.sqrt(bb)
        _require(math.isfinite(overlap) and abs(overlap)<=1+64*np.finfo(float).eps,"kinetic Cauchy-Schwarz violation")
        loga=math.log(aa)+math.log(sw)+2*math.log(su)
        logb=math.log(bb)+math.log(sw)+2*math.log(sv)
        _require(math.log(_TINY)<=loga<=math.log(_HUGE) and math.log(_TINY)<=logb<=math.log(_HUGE),"absolute kinetic norm unrepresentable")
        Ka,Kb=math.exp(loga),math.exp(logb)
        overlap=max(-1.,min(1.,overlap))
        return dict(K_a_geom_km3=Ka,K_b_geom_km3=Kb,normalized_signed=overlap,normalized_abs=abs(overlap),
                    phase_fraction_a=[x[0]/aa for x in byphase],phase_fraction_b=[x[1]/bb for x in byphase])

def profile_kinetic_product(star,profile,second=None):
    """Diagnostic of N03-admitted background and same-mesh C20 export.

    Both profiles are assigned W_peak = 1 km^3 for reporting K. The
    numerical overlap is independent of that arbitrary physical amplitude.
    This is a sampled truncated norm; omitted center is not integrated.
    """
    from .stellar_cowling_tov_native import tov_state_at_enthalpy
    other=profile if second is None else second
    _require(len(profile)==len(other) and len(profile)>1,"profile mesh mismatch","INVALID_INPUT")
    r=np.array([q["r_km"] for q in profile]);h=np.array([q["h"] for q in profile])
    phase=np.array([q.get("phase_index",0) for q in profile],dtype=int)
    _require(all(a["r_km"]==b["r_km"] and a["h"]==b["h"] and a.get("phase_index",0)==b.get("phase_index",0) for a,b in zip(profile,other)),"profile mesh mismatch","INVALID_INPUT")
    states=[]
    for rr,hh,j in zip(r,h,phase):
        # A recorded h is reconstructed from s^2. Snap only known phase
        # endpoints within a roundoff band, then check the physical radius.
        ends=[star.surface_h,star.h_start]+[q["h"] for q in getattr(star,"interfaces",[])]
        for end in ends:
            if abs(hh-end)<=8*np.finfo(float).eps*max(1.,abs(end)):
                hh=end;break
        side=None
        if any(hh==q["h"] for q in getattr(star,"interfaces",[])):
            side="high" if j==0 else "low"
        s=tov_state_at_enthalpy(star,hh,side=side)
        _require(abs(s.r_km-rr)<=2e-6*max(1.,star.radius_km),"profile radius not on the supplied background","INVALID_INPUT")
        states.append(s)
    kw={k:np.array([q[k] for q in profile]) for k in ("W","V_km_inverse")}
    # Exact Maxwell radius may differ by roundoff in reconstructed geometry.
    # Use N03 physical common radius for event endpoints, preserve other mesh.
    radii=[]
    for state in states:
        radius=state.r_km
        for event in getattr(star,"interfaces",[]):
            if state.h==event["h"]:
                event_radius=float(event["r_km"])
                _require(abs(radius-event_radius)<=8*np.finfo(float).eps*max(1.,event_radius),
                         "physical interface radius disagrees with N03 event","INVALID_INPUT")
                radius=event_radius
        radii.append(radius)
    r=np.array(radii)
    a=kinetic_product(r,[s.epsilon_geom_km2+s.p_geom_km2 for s in states],
        [s.Phi for s in states],[s.Lambda for s in states],phase,kw["W"],kw["V_km_inverse"],
        [q["W"] for q in other],[q["V_km_inverse"] for q in other])
    a.update(amplitude_convention="W_peak=1 km^3; normalized V carries km^-1 before rescaling",
             omitted_center=True,cutoff=star.config["surface_definition"])
    return a
