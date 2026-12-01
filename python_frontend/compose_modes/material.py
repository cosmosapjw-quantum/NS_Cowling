"""G02 conservative cold material response, separate from equilibrium EOS.

Energy densities and pressure: MeV/fm^3; n: fm^-3; energy per baryon: MeV.
Entropy is explicitly zero (k_B/baryon) for these cold model families.
No finite-rate response, arbitrary composition reconstruction, or stellar solve.
"""
from __future__ import annotations
from dataclasses import asdict, dataclass, replace
from bisect import bisect_left, bisect_right
from pathlib import Path
import hashlib
import json
import math
from .conventions import CANONICAL, ConventionSpec, ConventionError, real, complex_value
from compose_eos.native_source_state import NativeSourceEOS, NativeSourceError
from compose_eos.stellar_sharp import SharpContractEnthalpyEOS
from compose_eos.whole_crust import WholeCrustBarotrope

VERSION = "ns_cowling.full_gr.material.v1"
UNITS = {"n": "fm^-3", "epsilon": "MeV/fm^3", "pressure": "MeV/fm^3",
         "entropy": "k_B/baryon", "composition": "1", "omega": "rad/s",
         "epsilon_n": "MeV", "epsilon_nn": "MeV fm^3", "epsilon_x": "MeV/fm^3",
         "epsilon_nx": "MeV", "epsilon_xx": "MeV/fm^3", "P_n": "MeV", "P_x": "MeV/fm^3",
         "bulk": "MeV/fm^3", "chi": "1", "Gamma": "1"}
CLOSURES = ("equilibrated", "frozen_composition", "finite_rate")

class MaterialError(ValueError):
    def __init__(self, code, reason):
        self.code = code
        super().__init__(f"{code}: {reason}")

def require(ok, reason, code="INVALID_INPUT"):
    if not ok:
        raise MaterialError(code, reason)

def scalar(x, name):
    try:
        return real(x, name)
    except ConventionError as exc:
        raise MaterialError("INVALID_INPUT", str(exc)) from exc

def finite(x, name):
    return scalar(float(x), name)

def sha_bytes(x):
    return hashlib.sha256(x).hexdigest()

def digest(x):
    return sha_bytes(json.dumps(x, sort_keys=True, separators=(",", ":"), allow_nan=False).encode())

def strict_json(raw):
    from decimal import Decimal
    def obj(pairs):
        out = {}
        for k,v in pairs:
            require(k not in out, "duplicate JSON key")
            out[k]=v
        return out
    def val(token):
        y=float(token)
        require(y!=0 or Decimal(token)==0, "JSON nonzero underflow")
        return scalar(y,"JSON float")
    def bad(token):
        raise MaterialError("INVALID_INPUT","nonfinite JSON")
    try:
        return json.loads(raw, object_pairs_hook=obj, parse_float=val, parse_constant=bad)
    except (ValueError, UnicodeError) as exc:
        if isinstance(exc,MaterialError): raise
        raise MaterialError("INVALID_INPUT","malformed JSON") from exc

def cold_entropy(entropy):
    require(entropy is not None, "explicit entropy per baryon required", "INPUT_UNDERSPECIFIED")
    require(scalar(entropy,"entropy")==0, "finite-temperature closure not supplied", "INPUT_UNDERSPECIFIED")

@dataclass(frozen=True)
class ThermodynamicJet:
    n: float
    x: float
    epsilon: float
    pressure: float
    epsilon_n: float
    epsilon_nn: float
    epsilon_x: float
    epsilon_nx: float
    epsilon_xx: float
    P_n: float
    P_x: float
    x_eq: float
    dx_eq_dn: float

@dataclass(frozen=True)
class MaterialState:
    model_identity: str
    n: float | None
    entropy: float | None
    composition: float | None
    epsilon: float
    pressure: float
    phase: str
    side: str
    query_kind: str
    query_value: float
    enthalpy: float | None
    chi_eq: float | None
    bulk_eq: float | None
    bulk_frozen: float | None
    derivative_identity: str
    scope: str
    jet: ThermodynamicJet | None = None

    @property
    def identity(self):
        return digest({"schema":VERSION, **asdict(self)})

@dataclass(frozen=True)
class MaterialResponse:
    status: str
    reason: str | None
    closure: str
    state_identity: str
    model_identity: str
    derivative_identity: str
    convention_identity: str
    phase: str
    side: str
    reaction_model: str
    omega_rad_s: tuple[float,float]
    chi: float | None
    bulk_modulus: float | None
    gamma: float | None
    identity: str

    def to_dict(self):
        return {"schema":VERSION, "units":dict(UNITS), **asdict(self)}

def endpoint_values(epsilon,p,chi):
    h=epsilon+p
    require(math.isfinite(h) and epsilon>0 and p>=0 and h>0,"nonpositive thermodynamic state","THERMODYNAMIC_DOMAIN")
    require(0<chi<=1,"compressibility/sound speed outside 0<chi<=1","NONCAUSAL_OR_UNSTABLE")
    bulk=finite(h*chi,"bulk modulus")
    require(bulk>0,"unresolved bulk modulus","THERMODYNAMIC_DOMAIN")
    gamma=None if p==0 else finite(bulk/p,"Gamma")
    return bulk,gamma

def schwarzschild_discriminant(state,response,*,pressure_gradient):
    """A_r=epsilon'/(epsilon+P)-P'/(Gamma1 P), smooth equilibrium phase.
    Pressure gradient in MeV/fm^3 per metre -> A_r in m^-1.
    The pressure-gradient convention of KHA Eq.19 is -Gamma1*P*A_r.
    No derivative or distributional buoyancy assigned across a sharp jump.
    """
    require(state.scope=="MATERIAL" and response.status=="ACCEPTED"
            and response.state_identity==state.identity
            and state.chi_eq is not None, "accepted same-state response required")
    require(state.side not in ("low_trace","high_trace"), "use explicit interface law at a Maxwell trace","INTERFACE_REQUIRED")
    dp=scalar(pressure_gradient,"dP/dr")
    # Stable cancellation-free form; exactly zero when chis identical.
    if state.chi_eq==response.chi: return 0.
    return finite(dp/(state.epsilon+state.pressure)
                  *(response.chi-state.chi_eq)/state.chi_eq/response.chi,"A_r")

@dataclass(frozen=True)
class MaterialModel:
    """Immutable parameter/source payload with explicit, narrow providers.

    analytic/table: one cold composition fraction, quadratic energy extension
    of F0(u), u=n/n_ref, about declared x_eq(u). Table interpolation acts on
    energy per baryon and x_eq, never independently on epsilon and P.
    locked: N02 exact equilibrium source only. geometry: constant epsilon,
    pressure parametrized; no acoustic response. No implicit backend fallback.
    """
    kind: str
    convention: ConventionSpec
    payload: bytes
    source_sha256: str
    derivative_identity: str
    identity: str
    _params: tuple = ()
    _rows: tuple = ()
    _native: object = None
    _transitions: tuple = ()
    _binary_identity: str | None = None

    @classmethod
    def _make(cls,kind,raw,convention,params=(),rows=(),native=None,transitions=(),binary=None):
        require(isinstance(convention,ConventionSpec) and convention==CANONICAL,
                "G02 requires exact G01 canonical convention")
        src=sha_bytes(raw)
        impl=sha_bytes(Path(__file__).read_bytes())
        paths=[Path(__file__).with_name("conventions.py")]
        if kind=="locked":
            root=Path(__file__).resolve().parents[1]/"compose_eos"
            paths.extend(root/name for name in ("native_source_state.py","stellar_sharp.py",
                         "stellar_background.py","whole_crust.py"))
        provider_sources={p.name:sha_bytes(p.read_bytes()) for p in paths}
        derivative=digest({"provider":kind,"source":src,"code":impl,"native_binary":binary,
                           "provider_sources":provider_sources,
                           "derivative":"energy_jet" if kind in ("analytic","table") else
                           "N02_dP_depsilon_eq" if kind=="locked" else "none"})
        mid=digest({"schema":VERSION,"source":src,"derivative":derivative,"convention":convention.fingerprint(),
                    "units":UNITS,"model_kind":kind,"reaction_model":"ideal_conservative_endpoints"})
        return cls(kind,convention,raw,src,derivative,mid,params,rows,native,transitions,binary)

    @classmethod
    def analytic(cls,*,n_ref=.16,mass_mev=939.,k_mev=80.,quartic_mev=.05,
                 susceptibility_mev=300.,x_offset=.1,x_slope=.12,x_curvature=.005,
                 u_min=.25,u_max=4.,convention=CANONICAL):
        names=("n_ref","mass_mev","k_mev","quartic_mev","susceptibility_mev",
               "x_offset","x_slope","x_curvature","u_min","u_max")
        vals=tuple(scalar(v,k) for k,v in zip(names,(n_ref,mass_mev,k_mev,quartic_mev,
                    susceptibility_mev,x_offset,x_slope,x_curvature,u_min,u_max)))
        cls._parameters(vals)
        raw=json.dumps({"schema":VERSION,"kind":"analytic","parameters":dict(zip(names,vals))},
                       sort_keys=True,separators=(",",":"),allow_nan=False).encode()
        return cls._make("analytic",raw,convention,params=vals)

    @staticmethod
    def _parameters(v):
        n0,m,k,q,S,a,b,d,lo,hi=v
        require(n0>0 and m>0 and k>0 and q>=0 and S>0 and 0<lo<hi,
                "invalid analytic/table parameter domain")
        require(a>=0 and b>=0 and d>=0 and 0<=a+b*lo+d*lo**2<a+b*hi+d*hi**2<=1
                or a>=0 and b==0 and d==0 and a<=1 and 0<lo<hi,
                "equilibrium fraction outside [0,1]")
        # At each admitted evaluation all response inequalities are enforced;
        # a sampled validation report is not a theorem over arbitrary cells.

    @property
    def density_domain(self):
        if self.kind in ("analytic","table"):
            n0=self._params[0]
            return (n0*self._params[-2],n0*self._params[-1])
        if self.kind=="locked":return tuple(map(float,self._native.density_domain))
        return None

    @property
    def transitions(self):
        # immutable tuple of (h, h_low, h_high, n_low, n_high, P).
        return self._transitions

    @classmethod
    def tabulated(cls,raw,expected_sha256,*,convention=CANONICAL):
        require(type(raw) is bytes and sha_bytes(raw)==expected_sha256,"table bytes/source digest mismatch")
        obj=strict_json(raw)
        require(type(obj) is dict and set(obj)=={"schema","kind","units","n_ref","susceptibility_mev","rows"}
                and obj["schema"]==VERSION and obj["kind"]=="single_phase_energy_hermite"
                and obj["units"]=={"u":"1","F0":"MeV","F0_u":"MeV","x_eq":"1","x_eq_u":"1"},
                "table schema/units mismatch")
        n0=scalar(obj["n_ref"],"n_ref");S=scalar(obj["susceptibility_mev"],"susceptibility")
        require(n0>0 and S>0,"positive table scale and susceptibility")
        require(type(obj["rows"]) is list and 2<=len(obj["rows"])<=10000,"table rows")
        rows=[]
        for row in obj["rows"]:
            require(type(row) is list and len(row)==5,"table row: u,F0,F0_u,x_eq,x_eq_u")
            rows.append(tuple(scalar(v,"table component") for v in row))
        require(all(r[0]>0 and r[1]>0 and r[2]>0 and 0<=r[3]<=1 for r in rows)
                and all(a[0]<b[0] and n0*a[0]<n0*b[0] for a,b in zip(rows,rows[1:])),
                "nonpositive, duplicate or unordered phase-local nodes")
        require(all(math.isfinite(n0*r[0]) and n0*r[0]>0 for r in rows),
                "unrepresentable physical table density")
        # Values and first derivatives are data, not inferred equilibrium
        # composition from a barotrope. This is a restricted quadratic model.
        model=cls._make("table",raw,convention,params=(n0,0.,0.,0.,S,0.,0.,0.,rows[0][0],rows[-1][0]),rows=tuple(rows))
        # Verify every row and cell midpoint on both endpoint responses.
        # Additional arbitrary queries remain guarded; not global proof.
        for u in [r[0] for r in rows]+[(a[0]+b[0])/2 for a,b in zip(rows,rows[1:])]:
            model.equilibrium_state(n0*u,entropy=0.)
        return model

    def sampled_table_bytes(self,count):
        require(self.kind=="analytic" and type(count) is int and 2<=count<=10000,"analytic table fixture size")
        n0,_,_,_,S,_,_,_,lo,hi=self._params
        rows=[]
        for i in range(count):
            u=lo+(hi-lo)*i/(count-1)
            if i==count-1:u=hi
            F,Fu,_,q,qu,_=self._base(u)
            rows.append([u,F,Fu,q,qu])
        return json.dumps({"schema":VERSION,"kind":"single_phase_energy_hermite",
             "units":{"u":"1","F0":"MeV","F0_u":"MeV","x_eq":"1","x_eq_u":"1"},
             "n_ref":n0,"susceptibility_mev":S,"rows":rows},sort_keys=True,separators=(",",":"),allow_nan=False).encode()

    @classmethod
    def from_locked_representation(cls,raw,expected_sha256,*,convention=CANONICAL):
        require(type(raw) is bytes and sha_bytes(raw)==expected_sha256,"representation bytes/source digest mismatch")
        data=strict_json(raw)
        try:
            base=SharpContractEnthalpyEOS(WholeCrustBarotrope.from_contract(data))
            native=NativeSourceEOS(base)
        except (ValueError,KeyError,TypeError,IndexError) as exc:
            raise MaterialError("INVALID_SOURCE","N02 source rejected: "+str(exc)) from exc
        from compose_eos import stellar_cowling_native as lib
        # Actual loaded library is bound to derivative identity; no fallback.
        path=Path(lib._native_library()._name)
        manifest=path.parent/"build_manifest.json"
        binary=digest({"lib_sha256":sha_bytes(path.read_bytes()),
                       "manifest_sha256":sha_bytes(manifest.read_bytes())})
        tr=tuple((float(t["h"]),float(t["h_band"][0]),float(t["h_band"][1]),
                  float(t["n_low"]),float(t["n_high"]),float(t["p"])) for t in native.transitions)
        return cls._make("locked",raw,convention,native=native,transitions=tr,binary=binary)

    @classmethod
    def geometry_only(cls,epsilon,p_max,*,convention=CANONICAL):
        e=scalar(epsilon,"epsilon");p=scalar(p_max,"p_max")
        require(e>0 and p>0,"positive geometry fixture")
        raw=json.dumps({"schema":VERSION,"kind":"constant_energy_geometry_only",
             "epsilon":e,"p_max":p,"units":"MeV/fm^3"},sort_keys=True,separators=(",",":")).encode()
        return cls._make("geometry",raw,convention,params=(e,p))

    @staticmethod
    def _hermite(u,l,r,v,d):
        w=r[0]-l[0];t=(u-l[0])/w
        # Local polynomial in t; difference of large baseline values
        # influences second derivative; errors measured, not hidden.
        a=l[v];b=w*l[d];delta=r[v]-a
        c=3*delta-2*b-w*r[d];e=-2*delta+b+w*r[d]
        return a+t*(b+t*(c+t*e)),(b+t*(2*c+3*t*e))/w,(2*c+6*t*e)/w**2

    def _base(self,u):
        n0,m,k,Q,S,a,b,d,lo,hi=self._params
        # Exact physical endpoints are admitted even if n/n_ref rounds one
        # ulp outside; this is not extrapolation (density checked separately).
        u=min(hi,max(lo,u))
        if self.kind=="analytic":
            return m+k*u+Q*u**4,k+4*Q*u**3,12*Q*u*u,a+b*u+d*u*u,b+2*d*u,2*d
        i=min(len(self._rows)-2,bisect_right(self._rows,u,key=lambda r:r[0])-1)
        l,r=self._rows[i:i+2]
        return (*self._hermite(u,l,r,1,2),*self._hermite(u,l,r,3,4))

    def _u(self,n):
        n=scalar(n,"n_b fm^-3")
        lo,hi=self.density_domain
        require(lo<=n<=hi,"density outside declared phase support","OUT_OF_DOMAIN")
        n0=self._params[0]
        if self.kind=="table":
            i=bisect_left(self._rows,n,key=lambda row:n0*row[0])
            # A stored physical knot has its exact declared right trace.
            # n/n0 alone could round to the wrong side of a knot.
            if i<len(self._rows) and n==n0*self._rows[i][0]:
                return n,self._rows[i][0]
        return n,n/n0

    def thermodynamic_jet(self,n_b,*,entropy,composition):
        require(self.kind in ("analytic","table"),"off-equilibrium energy derivatives not supplied","INPUT_UNDERSPECIFIED")
        cold_entropy(entropy);n,u=self._u(n_b)
        x=scalar(composition,"composition");require(0<=x<=1,"composition fraction outside [0,1]")
        F0,F0u,F0uu,q,qu,quu=self._base(u);S=self._params[4];n0=self._params[0]
        require(0<=q<=1,"interpolated equilibrium fraction outside [0,1]","THERMODYNAMIC_DOMAIN")
        d=x-q;F=F0+.5*S*d*d;Fu=F0u-S*d*qu;Fuu=F0uu+S*(qu*qu-d*quu)
        e=n*F;p=n*u*Fu;en=F+u*Fu;enn=(2*Fu+u*Fuu)/n0
        ex=n*S*d;enx=S*(d-u*qu);exx=n*S
        pn=u*(2*Fu+u*Fuu);px=-n*u*S*qu
        vals=[n,x,e,p,en,enn,ex,enx,exx,pn,px,q,qu/n0]
        vals=[finite(v,"thermodynamic jet") for v in vals]
        require(e>0 and p>=0 and en>0 and exx>0,"thermodynamic positivity","THERMODYNAMIC_DOMAIN")
        endpoint_values(e,p,pn/en)
        return ThermodynamicJet(*vals)

    def _state(self,**kw):
        return MaterialState(model_identity=self.identity,derivative_identity=self.derivative_identity,**kw)

    def equilibrium_state(self,n_b,entropy=None,composition=None,side=None):
        cold_entropy(entropy)
        if self.kind=="geometry":
            raise MaterialError("INPUT_UNDERSPECIFIED","geometry-only model has no n-to-P law")
        if self.kind=="locked":
            require(composition is None,"source lacks composition data","INPUT_UNDERSPECIFIED")
            n=scalar(n_b,"n_b fm^-3")
            lo,hi=self.density_domain
            require(lo<=n<=hi,"density outside actual source support","OUT_OF_DOMAIN")
            for h,_,_,nl,nh,_ in self.transitions:
                require(not nl<n<nh,"Maxwell density gap has no homogeneous state","OUT_OF_DOMAIN")
                if n in (nl,nh):
                    require(side==("low" if n==nl else "high"),"explicit matching interface side required","INTERFACE_REQUIRED")
                    z=self.state_at_enthalpy(h,entropy=entropy,side=side)
                    return replace(z,query_kind="density",query_value=n)
            if n==0:h=0.
            elif n==hi:h=self._native.h_max
            else:
                try:h=self._native.enthalpy_at_density(n)
                except NativeSourceError as exc:
                    raise MaterialError("OUT_OF_DOMAIN","N02 inversion unresolved: "+str(exc)) from exc
            require(not any(lo0<=h<=hi0 for _,lo0,hi0,_,_,_ in self.transitions),
                    "density inversion hits interface band; explicit endpoint required","INTERFACE_REQUIRED")
            z=self.state_at_enthalpy(h,entropy=entropy,side=side)
            require(n==0 and z.n==0 or n>0 and abs(z.n/n-1)<=2e-10,
                    "density inversion not resolved","NUMERICAL_UNRESOLVED")
            return replace(z,query_kind="density",query_value=n)
        require(side is None or side=="single","single phase requires single side")
        n,u=self._u(n_b);F,Fu,Fuu,q,qu,quu=self._base(u)
        if composition is not None:
            require(scalar(composition,"composition")==q,"not the declared equilibrium composition")
        j=self.thermodynamic_jet(n,entropy=entropy,composition=q)
        # Direct tangent derivative at fixed cold s, x=x_eq(n).
        # Avoid subtracting two large terms to get a small equilibrium bulk.
        beq=n*u*(2*Fu+u*Fuu)
        # At chemical equilibrium the Schur-complement gap is a positive
        # square. Compute it explicitly, retaining the exactly barotropic
        # limit and rejecting unresolved nonzero gaps rather than inventing
        # a zero (or sign-reversed) buoyancy.
        gap=n*self._params[4]*(u*qu)**2
        bfr=beq+gap
        require(qu==0 or gap>0 and bfr>beq,
                "nonzero composition response gap not resolved","NUMERICAL_UNRESOLVED")
        H=j.epsilon+j.pressure
        ceq=beq/H;cfr=bfr/H
        require(qu==0 or cfr>ceq,"nonzero composition sound-speed gap not resolved","NUMERICAL_UNRESOLVED")
        endpoint_values(j.epsilon,j.pressure,ceq)
        endpoint_values(j.epsilon,j.pressure,cfr)
        return self._state(n=n,entropy=0.,composition=q,epsilon=j.epsilon,pressure=j.pressure,
                    phase="single",side="single",query_kind="density",query_value=n,enthalpy=None,
                    chi_eq=ceq,bulk_eq=beq,bulk_frozen=bfr,scope="MATERIAL",jet=j)

    def state_at_enthalpy(self,h,*,entropy=None,composition=None,side=None):
        require(self.kind=="locked","enthalpy inversion not implemented for this family","INPUT_UNDERSPECIFIED")
        cold_entropy(entropy);require(composition is None,"source lacks composition data","INPUT_UNDERSPECIFIED")
        h=scalar(h,"enthalpy");require(0<=h<=self._native.h_max,"enthalpy outside actual source","OUT_OF_DOMAIN")
        phase="single";actual="single";native_side="high"
        if self.transitions:
            ht,l,u,nl,nh,p=self.transitions[0]
            if l<=h<=u:
                require(side in ("low","high"),"explicit interface side required","INTERFACE_REQUIRED")
                native_side=side;phase=side;actual=side+"_trace"
            else:
                native_side="low" if h<l else "high";phase=native_side;actual=native_side
                require(side is None or side==native_side,"side conflicts with physical phase","INTERFACE_REQUIRED")
        else:require(side is None or side=="single","smooth source has no two-sided jump")
        z=self._native.state_at_enthalpy(h,native_side)
        if h==0:
            require(z["n"]==z["p"]==z["epsilon"]==0,"invalid N02 vacuum state")
            return self._state(n=0.,entropy=0.,composition=None,epsilon=0.,pressure=0.,phase=phase,side=actual,
                    query_kind="enthalpy",query_value=h,enthalpy=h,chi_eq=None,bulk_eq=None,bulk_frozen=None,scope="VACUUM")
        n,p,e,mu,chi=(scalar(z[k],k) for k in ("n","p","epsilon","mu","cs2_over_c2"))
        require(n>0 and abs((e+p)/(mu*n)-1)<=2e-10,"N02 Euler closure violation","INVALID_SOURCE")
        bulk,_=endpoint_values(e,p,chi)
        return self._state(n=n,entropy=0.,composition=None,epsilon=e,pressure=p,phase=phase,side=actual,
             query_kind="enthalpy",query_value=h,enthalpy=h,chi_eq=chi,bulk_eq=bulk,bulk_frozen=None,scope="MATERIAL")

    def state_at_pressure(self,p):
        require(self.kind=="geometry","pressure query only for geometry fixture","INPUT_UNDERSPECIFIED")
        p=scalar(p,"pressure");e,pmax=self._params
        require(0<=p<=pmax,"pressure outside geometry domain","OUT_OF_DOMAIN")
        return self._state(n=None,entropy=None,composition=None,epsilon=e,pressure=p,phase="single",side="single",
                    query_kind="pressure",query_value=p,enthalpy=None,chi_eq=None,bulk_eq=None,
                    bulk_frozen=None,scope="GEOMETRY_ONLY")

    def _check_state(self,state):
        require(isinstance(state,MaterialState) and state.model_identity==self.identity and
                state.derivative_identity==self.derivative_identity,"state/model identity mismatch")
        # Recreate from authoritative provider: reject fabricated/mutated
        # derivative states before they can acquire a valid response identity.
        if state.query_kind=="density":
            expected=self.equilibrium_state(state.query_value,entropy=0.,composition=state.composition,
                                            side=state.side.removesuffix("_trace"))
        elif state.query_kind=="enthalpy":
            side=state.side.removesuffix("_trace")
            expected=self.state_at_enthalpy(state.query_value,entropy=0.,side=side)
        elif state.query_kind=="pressure":expected=self.state_at_pressure(state.query_value)
        else:raise MaterialError("INVALID_INPUT","unknown state query")
        require(state==expected,"state differs from authoritative material evaluation")

    def perturbation_response(self,state,closure,omega):
        require(type(closure) is str and closure in CLOSURES,"unknown closure")
        try:z=complex_value(omega,"omega rad/s")
        except ConventionError as exc:raise MaterialError("INVALID_INPUT",str(exc)) from exc
        self._check_state(state)
        status="ACCEPTED";reason=None;chi=bulk=gamma=None
        reaction={"equilibrated":"instantaneous_bulk_equilibrium",
                  "frozen_composition":"frozen_entropy_and_composition",
                  "finite_rate":"finite_rate_model_not_supplied"}[closure]
        if state.scope!="MATERIAL":
            status="INPUT_UNDERSPECIFIED";reason=state.scope+" has no admitted acoustic response"
        elif closure=="finite_rate":
            status="INPUT_UNDERSPECIFIED";reason="finite-rate response requires separate reaction kernel (G28)"
        elif closure=="frozen_composition" and state.bulk_frozen is None:
            status="INPUT_UNDERSPECIFIED";reason="composition derivative tensor absent; no equilibrium fallback"
        else:
            chi=state.chi_eq if closure=="equilibrated" else state.bulk_frozen/(state.epsilon+state.pressure)
            bulk,gamma=endpoint_values(state.epsilon,state.pressure,chi)
        meta=dict(schema=VERSION,status=status,closure=closure,reaction_model=reaction,
             state_identity=state.identity,model_identity=self.identity,derivative_identity=self.derivative_identity,
             convention_identity=self.convention.fingerprint(),phase=state.phase,side=state.side,
             omega_rad_s=[z.real,z.imag],units=UNITS)
        return MaterialResponse(status,reason,closure,state.identity,self.identity,self.derivative_identity,
                self.convention.fingerprint(),state.phase,state.side,reaction,(z.real,z.imag),chi,bulk,gamma,digest(meta))

    def manifest(self):
        return dict(schema=VERSION,kind=self.kind,source_sha256=self.source_sha256,
            model_identity=self.identity,derivative_identity=self.derivative_identity,
            convention_identity=self.convention.fingerprint(),units=dict(UNITS),
            density_domain=self.density_domain,transitions=[dict(h=t[0],h_band=t[1:3],
                n_low=t[3],n_high=t[4],pressure=t[5]) for t in self.transitions],
            native_binary_identity=self._binary_identity,
            available_closures=["equilibrated","frozen_composition"] if self.kind in ("analytic","table")
                  else ["equilibrated"] if self.kind=="locked" else [],
            response_model="ideal_conservative_endpoints",
            entropy="cold_zero" if self.kind!="geometry" else None)

    def validate_material_domain(self,samples=33):
        require(type(samples) is int and 3<=samples<=1025,"bounded domain sample count")
        if self.kind=="geometry":
            return {"status":"GEOMETRY_ONLY","scope":"constant energy, no acoustic derivative","model_identity":self.identity}
        if self.kind=="locked":
            end=self._native.h_max;cuts=[0.,*[t[0] for t in self.transitions],end]
            queries=[]
            for i,(l,r) in enumerate(zip(cuts,cuts[1:])):
                side=("low" if i==0 else "high") if self.transitions else "single"
                queries.extend(self.state_at_enthalpy(l+(r-l)*j/(samples-1) if j<samples-1 else r,entropy=0.,side=side) for j in range(samples))
        else:
            lo,hi=self.density_domain
            queries=[self.equilibrium_state(lo+(hi-lo)*i/(samples-1) if i<samples-1 else hi,entropy=0.) for i in range(samples)]
        accepted=[q for q in queries if q.scope=="MATERIAL"]
        eq=[self.perturbation_response(q,"equilibrated",0j).chi for q in accepted]
        fr=[self.perturbation_response(q,"frozen_composition",0j) for q in accepted]
        fs=[q.chi for q in fr if q.status=="ACCEPTED"]
        return dict(status="PASS_SAMPLED",model_identity=self.identity,source_sha256=self.source_sha256,
            derivative_identity=self.derivative_identity,checked=len(queries),phase_count=1+len(self.transitions),
            chi_eq_min=min(eq),chi_eq_max=max(eq),chi_frozen_min=min(fs) if fs else None,
            chi_frozen_max=max(fs) if fs else None,missing_frozen=sum(q.status=="INPUT_UNDERSPECIFIED" for q in fr),
            scope="finite pointwise stable/causal checks; N02 inherited source admission; no global arbitrary table proof")

def equilibrium_state(model,n_b,entropy,composition=None,side=None):
    return model.equilibrium_state(n_b,entropy,composition,side)

def perturbation_response(model,state,closure,omega):
    return model.perturbation_response(state,closure,omega)

def validate_material_domain(model,samples=33):
    return model.validate_material_domain(samples)
