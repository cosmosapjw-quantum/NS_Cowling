"""G13 identity evidence. Finite-domain pairing is not a QNM norm."""
from dataclasses import dataclass,field
import math
import numpy as np

class IdentityError(ValueError):pass
def need(ok,msg):
    if not ok:raise IdentityError(msg)

@dataclass(frozen=True)
class ModeIdentity:
    sector:str
    family:str|None
    overtone:int|None
    confidence:str
    evidence:dict
    alternatives:tuple=()
    convention:str="G13_local_character_not_global_order"

@dataclass(frozen=True)
class ModeSample:
    root_id:str
    sector:str
    ell:int
    omega:complex
    error:float
    root_status:str
    profile:np.ndarray|None
    multiplicity:int|None=1
    provenance:dict=field(default_factory=dict)
    def __post_init__(self):
        need(bool(self.root_id) and self.sector in ("radial","polar","axial","fixture"),"root identity/sector")
        need(type(self.ell) is int and self.ell>=0 and np.isfinite(self.omega) and
             math.isfinite(self.error) and self.error>=0 and (self.multiplicity is None or type(self.multiplicity) is int and self.multiplicity>=1),"root metadata")
        if self.profile is not None:
            a=np.array(self.profile,complex,copy=True)
            need(a.ndim==1 and len(a)>0 and np.isfinite(a).all(),"finite profile")
            a.flags.writeable=False;object.__setattr__(self,"profile",a)
    @property
    def simple_line(self):
        # A local numerical rank-one line is enough for conditional profile
        # tracking but is NOT a counted algebraic multiplicity.
        return self.multiplicity==1 or (self.multiplicity is None and
            self.root_status=="LOCAL_ROOT_VALIDATED" and self.provenance.get("local_rank_one_indicator") is True)
    @property
    def validated(self):
        return self.root_status in ("LOCAL_ROOT_VALIDATED","COUNT_MATCHED_NUMERICALLY","EXACT_FIXTURE","SIGNED_RADIAL_ROOT_VALIDATED")

def _unit(a):
    a=np.asarray(a,complex)
    need(np.isfinite(a).all() and a.size>0,"finite nonempty vector")
    s=max(np.max(abs(a.real)),np.max(abs(a.imag)))
    need(s>0,"zero profile")
    z=a.real/s+1j*(a.imag/s)
    return z/np.linalg.norm(z)

def _weighted(A,inner_product):
    A=np.asarray(A,complex)
    if inner_product is None:return A
    G=np.asarray(inner_product,complex)
    if G.ndim==1:
        need(G.shape==(A.shape[0],) and np.isfinite(G).all() and np.all(G.imag==0) and np.all(G.real>0),"positive weights")
        return np.sqrt(G.real).reshape((-1,)+(1,)*(A.ndim-1))*A
    need(G.shape==(A.shape[0],A.shape[0]) and np.isfinite(G).all() and
         np.allclose(G,G.conj().T,rtol=1e-12,atol=1e-14),"Hermitian pairing")
    try:L=np.linalg.cholesky(G)
    except np.linalg.LinAlgError as e:raise IdentityError("positive definite pairing required") from e
    return L.conj().T@A

def profile_overlap(previous,current,inner_product=None):
    """Absolute normalized Hermitian overlap, invariant under C* scale."""
    a=np.asarray(previous);b=np.asarray(current)
    need(a.ndim==b.ndim==1 and a.shape==b.shape,"common finite profile space")
    # Normalize before applying weights to avoid overflow or underflow.
    a=_unit(_weighted(_unit(a),inner_product));b=_unit(_weighted(_unit(b),inner_product))
    return float(min(1.,abs(np.vdot(a,b))))

def compare_subspaces(previous,current,inner_product=None,*,rank_tol=1e-10,min_cosine=.95,max_dim=8):
    """Principal cosines after weighted orthonormalization.
    Each column can be rescaled arbitrarily. Rank loss never promoted.
    """
    a=np.asarray(previous,complex);b=np.asarray(current,complex)
    need(a.ndim==b.ndim==2 and a.shape[0]==b.shape[0] and
         1<=a.shape[1]<=max_dim and 1<=b.shape[1]<=max_dim,"common bounded subspace")
    need(0<rank_tol<1 and 0<min_cosine<=1,"subspace controls")
    def basis(z):
        z=np.column_stack([_unit(_weighted(_unit(v),inner_product)) for v in z.T])
        U,S,_=np.linalg.svd(z,full_matrices=False);r=int(np.sum(S>rank_tol*S[0]))
        return U[:,:r],S,r
    try:
        qa,sa,ra=basis(a);qb,sb,rb=basis(b)
    except IdentityError as e:return dict(status="AMBIGUOUS_IDENTITY",reason=str(e))
    cos=np.linalg.svd(qa.conj().T@qb,compute_uv=False)
    cos=np.clip(cos,0,1)
    ok=ra==rb==a.shape[1]==b.shape[1] and len(cos)>0 and min(cos)>=min_cosine
    return dict(status="SUBSPACE_MATCH" if ok else "AMBIGUOUS_IDENTITY",
         ranks=[ra,rb],dimensions=[a.shape[1],b.shape[1]],singular_values=[sa,sb],
         principal_cosines=cos,projector_distance=float(math.sqrt(max(0.,ra+rb-2*sum(cos*cos)))),
         scope="finite Hermitian comparison, not algebraic eigenvalue multiplicity")

def radial_nodes(y,*,sector,self_adjoint,tolerance=1e-9):
    need(sector=="radial" and self_adjoint is True,"radial self-adjoint node theorem only")
    a=_unit(y);j=int(np.argmax(abs(a)));a=a/(a[j]/abs(a[j]))
    need(np.linalg.norm(a.imag)<1e-10*np.linalg.norm(a.real),"not a real radial eigenfunction up to phase")
    r=a.real;keep=r[abs(r)>tolerance*max(abs(r))]
    need(len(keep)>0,"empty node sample")
    return int(np.count_nonzero(keep[1:]*keep[:-1]<0))

def local_adjoint_condition(matrix,derivative,*,rank_tol=1e-10):
    """Finite matching pencil condition for a simple root. Not a
    spatial QNM inner product; derivative includes outgoing boundary.
    """
    M=np.asarray(matrix,complex);D=np.asarray(derivative,complex)
    need(M.ndim==2 and M.shape[0]==M.shape[1] and M.shape==D.shape and
         np.isfinite(M).all() and np.isfinite(D).all(),"matching pencil")
    sc=np.max(abs(M));need(sc>0,"zero pencil")
    U,S,Vh=np.linalg.svd(M/sc)
    u=U[:,-1];v=Vh[-1].conj();d=np.vdot(u,D@v)
    next_rank=float(S[-2]/S[0]) if len(S)>1 else None
    # A double root can have geometric nullity one but zero derivative.
    den=np.linalg.norm(D)
    ok=S[-1]/S[0]<=rank_tol and (next_rank is None or next_rank>rank_tol) and den>0 and abs(d)>rank_tol*den
    return dict(status="SIMPLE_ROOT_PAIRING" if ok else "AMBIGUOUS_IDENTITY",
        derivative_pairing=d,relative_pairing=float(abs(d)/den) if den else 0.,
        next_rank=next_rank,relative_null_residual=float(S[-1]/S[0]),singular_values=S,left=u,right=v,
        scope="finite pencil residue/conditioning diagnostic; not global QNM norm")

def quadrature_weights(x):
    x=np.asarray(x,float);need(x.ndim==1 and len(x)>=3 and np.isfinite(x).all() and np.all(np.diff(x)>0),"ordered quadrature grid")
    q=np.empty_like(x);q[0]=(x[1]-x[0])/2;q[-1]=(x[-1]-x[-2])/2;q[1:-1]=(x[2:]-x[:-2])/2
    return q

def polar_diagnostics(x,H,Phi,Lambda,chi,chi_eq,g,H0,K,H1,W,V,Xs,Hc,w,ell,*,interfaces=()):
    """Dimensionless finite-domain shape measures, not canonical energy.
    H,p in R-scaled geometric units. Only smooth phase data here;
    interface localization takes explicit event bands, never derivatives
    across the event. Compare the same physical coordinate convention.
    """
    x=np.asarray(x,float);q=quadrature_weights(x)
    arr=[np.asarray(v) for v in (H,Phi,Lambda,chi,chi_eq,g,H0,K,H1,W,V,Xs)]
    need(all(a.shape==x.shape and np.isfinite(a).all() for a in arr),"profile arrays")
    H,Phi,Lambda,chi,ce,g,H0,K,H1,W,V,Xs=arr
    need(np.all(H>0) and np.all(chi>0) and np.all(ce>0) and Hc>0 and ell>=2,"positive material")
    # Remove common amplitude before any squared norm, preserve relative channels.
    raw=np.column_stack([H0,K,H1,W,V,Xs]).astype(complex)
    m=max(np.max(abs(raw.real)),np.max(abs(raw.imag)));need(m>0,"zero perturbation")
    H0,K,H1,W,V,Xs=(raw/m).T
    J=ell*(ell+1);u=x**(ell-1)*W;v=math.sqrt(J)*x**(ell-1)*V
    weight=H/Hc*np.exp(Lambda-Phi)*x*x
    f=np.column_stack([u,v])*np.sqrt(weight*q)[:,None]
    kn=(abs(u)**2+abs(v)**2)*weight
    total=float(np.dot(q,kn));need(total>0,"zero fluid profile")
    # Local acoustic compression and buoyancy proxies on proper volume,
    # not a conserved energy decomposition. Delta p/H from actual X.
    dp=-x**ell*np.exp(-Phi)*Hc*Xs
    compress=abs(dp)**2/(H*chi)*np.exp(Lambda+Phi)*x*x
    N2=np.exp(2*(Phi-Lambda))*g*g*(1/ce-1/chi)
    buoy=H/Hc*N2*abs(u)**2*np.exp(Lambda-Phi)*x*x
    # Consistent common Hc division for compression.
    ac=float(np.dot(q,compress)/Hc);bu=float(np.dot(q,buoy))
    met=np.column_stack([x**ell*H0,x**ell*K,abs(w)*x**(ell+1)*H1])
    metvec=(met*np.sqrt(q*x*x)[:,None]).reshape(-1)
    metric=float(np.vdot(metvec,metvec).real)
    loc=[]
    for r,width in interfaces:
        need(0<r<1 and 0<width<.2,"declared event band")
        # Band integrals using piecewise linear quadrature with exact band ends.
        lo=max(x[0],r-width);hi=min(x[-1],r+width)
        if hi<=lo:loc.append(0.);continue
        xx=np.r_[lo,x[(x>lo)&(x<hi)],hi]
        loc.append(float(np.dot(quadrature_weights(xx),np.interp(xx,x,kn))/total) if len(xx)>=3 else
                   float((hi-lo)*sum(np.interp(xx,x,kn))/2/total))
    return dict(fluid_profile=f.reshape(-1),metric_profile=metvec,
         fluid_norm_proxy=total,metric_norm_proxy=metric,compression_proxy=ac,buoyancy_proxy=bu,
         buoyancy_fraction=bu/(abs(bu)+ac) if abs(bu)+ac else None,
         interface_band_fraction=loc,core_fraction=float(np.dot(q[x<=.5],kn[x<=.5])/total),
         radial_profile=u,tangential_profile=v,kinetic_density=kn,
         scope="coordinate-dependent finite-star displacement/metric and restoring proxies; not canonical energy or QNM norm")

def classify(sample,*,diagnostics=None,anchor=None,continuity=None,radial_order=None):
    """Separate broad character from family/order. No frequency thresholds.
    Trusted anchor must be an explicit source-validated family assertion;
    this module does not invent one from a local root.
    """
    e=dict(root_status=sample.root_status,provenance=sample.provenance,continuity=continuity,diagnostics=diagnostics,anchor=anchor)
    if not sample.validated:return ModeIdentity(sample.sector,None,None,"AMBIGUOUS_IDENTITY",e)
    if sample.sector=="radial" and radial_order is not None:
        need(type(radial_order) is int and radial_order>=0 and anchor is not None and anchor.get("kind")=="SELF_ADJOINT_NODE_COUNT","radial node provenance")
        return ModeIdentity("radial","radial",radial_order,"SCOPED_SELF_ADJOINT",e,convention="radial_n0_fundamental")
    if sample.sector=="axial" and sample.ell>=2 and sample.omega!=0 and anchor is not None and anchor.get("kind")=="NONROTATING_AXIAL_GR_MASTER":
        return ModeIdentity("axial","w",None,"SCOPED_SECTOR_FAMILY",e,("wI","wII","trapped"))
    if anchor is not None and anchor.get("kind")=="SOURCE_VALIDATED_FAMILY" and continuity=="CONTINUOUS_LOCAL_BRANCH":
        f=anchor.get("family");need(f in ("f","p","g","interface","w") and bool(anchor.get("source")),"anchor evidence")
        return ModeIdentity(sample.sector,f,anchor.get("overtone"),"CONDITIONAL_CONTINUATION",e)
    alternatives=("f","p","g","interface","w") if sample.sector=="polar" else ()
    if diagnostics is not None and sample.sector=="polar":
        if diagnostics.get("stratification_response")==True:alternatives=("g","mixed","p")
        elif diagnostics.get("interface_response")==True:alternatives=("interface","mixed","g")
        elif diagnostics.get("barotropic_smooth")==True:alternatives=("f","p","w","mixed")
    return ModeIdentity(sample.sector,None,None,"AMBIGUOUS_IDENTITY",e,alternatives)

def near_real_profile_diagnostic(y,*,phase_tolerance=1e-3,amplitude_tolerance=1e-5):
    """A visualization/shape diagnostic only. Complex QNM nodes are not
    Sturm-Liouville nodes; decline sign changes if phase is not nearly real.
    """
    a=_unit(y);j=int(np.argmax(abs(a)));a=a/(a[j]/abs(a[j]))
    eta=float(np.linalg.norm(a.imag)/max(np.linalg.norm(a.real),1e-300))
    keep=a.real[abs(a.real)>amplitude_tolerance*max(abs(a))]
    nodes=int(np.count_nonzero(keep[1:]*keep[:-1]<0)) if eta<=phase_tolerance and len(keep)>1 else None
    return dict(near_real_defect=eta,sign_changes=nodes,threshold=amplitude_tolerance,
                scope="sampled sign changes, not a complex QNM node theorem")
