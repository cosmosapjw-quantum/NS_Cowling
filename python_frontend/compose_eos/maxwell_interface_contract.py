"""N05 one-jump diagnostic/admission contract (not N11 public dispatcher)."""
from dataclasses import dataclass,asdict
import hashlib,math
import numpy as np
from .stellar_sharp_native import MaxwellInterfaceError,_validated_onejump,native_interface_transfer
from .native_source_state import NativeSourceEOS
from .stellar_cowling import C_KM_S

def require(ok,code,detail):
    if not ok: raise MaxwellInterfaceError(code,detail)

def coefficient_identity(eos):
    """Hash normalized N02 wire bytes, not the archive or original JSON identity."""
    require(isinstance(eos,NativeSourceEOS),"INVALID_SOURCE","N02 native source required")
    d=hashlib.sha256(b"ns_cowling.n02.wire.v1\0")
    for x in eos._wire:
        if isinstance(x,np.ndarray):
            a=np.asarray(x,dtype="<f8")
            d.update(np.array(a.shape,dtype="<i8").tobytes())
            d.update(a.tobytes(order="F"))
        else:d.update(np.array([x],dtype="<i8").tobytes())
    return d.hexdigest()

@dataclass(frozen=True)
class SharpInterface:
    h:float
    r_km:float
    pressure_MeV_fm3:float
    low:dict
    high:dict
    conversion:str
    coefficient_sha256:str
    surface_h:float
    radius_km:float
    central_density_fm3:float
    ell:int=2
    closure:str="Gamma1=Gamma_eq"
    supported_modes:tuple=("f","p1")
    model:str="one ideal Maxwell interface, no surface layer"

    @classmethod
    def from_background(cls,star,*,conversion,ell=2,closure="Gamma1=Gamma_eq",surface_layer=False):
        require(conversion in ("slow","rapid"),"UNSUPPORTED_SCOPE","explicit ideal slow/rapid conversion required")
        require(type(ell) is int and ell==2 and closure=="Gamma1=Gamma_eq" and surface_layer is False,
                "UNSUPPORTED_SCOPE","only ell=2 equilibrium closure and no surface layer qualified")
        require(star.config.get("background_contract")=="ns_cowling.tov_state.v1",
                "INVALID_BACKGROUND","N03 admitted background required")
        require(star.surface_h>0,"INVALID_BACKGROUND","positive finite cutoff required")
        lo,hi=_validated_onejump(star,star.surface_h)
        return cls(float(star.interfaces[0]["h"]),float(lo["r_km"]),float(lo["p"]),dict(lo),dict(hi),
                   conversion,coefficient_identity(star.eos),float(star.surface_h),float(star.radius_km),
                   float(star.central_density_fm3))

    def transfer(self,y,frequency_hz,*,source_side,target_side):
        require({source_side,target_side}=={"low","high"},"INVALID_INTERFACE","two opposite explicit phase sides required")
        require(np.isfinite(frequency_hz) and frequency_hz>0,"INVALID_INPUT","positive finite frequency required")
        x=getattr(self,source_side);z=getattr(self,target_side)
        k=2*math.pi*frequency_hz/C_KM_S
        diagnostic=transfer_condition(x,z,k,self.conversion)
        # Keep production C20 transfer and its gate, separately report
        # conditioning. An ill-conditioned inverse is not qualified here.
        require(diagnostic["roundoff_indicator"]<=1e-9,"NUMERICAL_CONDITIONING",
                "transfer condition times binary64 epsilon exceeds existing 1e-9 numerical junction scale")
        after,diag=native_interface_transfer(y,x,z,k,self.conversion)
        return after,dict(diag,**diagnostic,source_side=source_side,target_side=target_side,
                          source_coefficient_sha256=self.coefficient_sha256)

def transfer_condition(src,dst,k,conversion):
    """2x2 infinity condition of scaled variables, not spectral conditioning."""
    require(conversion in ("slow","rapid"),"UNSUPPORTED_SCOPE","conversion")
    A=k*k*math.exp(src["lambda_metric"]-2*src["Phi"])*src["r_km"];B=src["dPhi_dr_km"]
    q=(src["epsilon"]+src["p"])/(dst["epsilon"]+dst["p"])
    require(np.all(np.isfinite([A,B,q])) and min(A,B,q)>0,"NUMERICAL_CONDITIONING","unresolved coefficients")
    x=abs(q-1)*(B/A if conversion=="slow" else A/B)
    # Both triangular maps have one fixed diagonal 1 and the other q.
    # ||T||inf differs by orientation; inverse is T(1/q).
    if conversion=="slow":
        n=max(1.,q+x);ni=max(1.,(1+x)/q)
    else:
        n=max(1.,q+x);ni=max(1.,(1+x)/q)
    cond=n*ni
    require(math.isfinite(cond),"NUMERICAL_CONDITIONING","unrepresentable condition estimate")
    return dict(q=float(q),A_per_km=float(A),B_per_km=float(B),condition_inf=float(cond),
                roundoff_indicator=float(cond*np.finfo(float).eps))
