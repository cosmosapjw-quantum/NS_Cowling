"""N02 native source state and sampling boundary; no Python numerical fallback.

Python validates/parses the declared contract and marshals its original
coefficients. Fortran owns evaluation, inversion and phase-local sample grids.
Arrays are immutable per adapter, not process-global native mutable state.
"""
import ctypes as ct
import numpy as np
from .stellar_sharp import SharpContractEnthalpyEOS
from .stellar_background import ContractEnthalpyEOS
from .whole_crust import CausalExponentialInterval, HermiteInterval
from . import stellar_cowling_native as native

class NativeSourceError(ValueError):
    def __init__(self, code, detail):
        self.code = code
        super().__init__(f"{code}: {detail}")

def phase_grid(hstart, surface_h, begin, end, breaks, samples, *, extras=False):
    if type(samples) is not int or not 33 <= samples <= 1000000:
        raise NativeSourceError("INVALID_SOURCE_GRID", "sample count outside bounded ABI")
    knots = np.ascontiguousarray(breaks, dtype=np.float64)
    if knots.ndim != 1 or len(knots)>1000000:
        raise NativeSourceError("INVALID_SOURCE_GRID", "invalid knot array")
    cap = samples + 3*len(knots) + max(1025, samples//2+2) + 40
    x=np.empty(cap,dtype=np.float64); h=np.empty_like(x)
    n,st=ct.c_int(),ct.c_int(-1)
    with native._LOCK:
        native._native_library().source_phase_grid(
            float(hstart),float(surface_h),float(begin),float(end),len(knots),knots,
            samples,int(bool(extras)),cap,x,h,ct.byref(n),ct.byref(st))
    if st.value:
        raise NativeSourceError("INVALID_SOURCE_GRID",f"Fortran status {st.value}")
    return x[:n.value].copy(),h[:n.value].copy()

class NativeSourceEOS(SharpContractEnthalpyEOS):
    """Stateless native evaluation of admitted smooth/one-jump contract."""
    def __init__(self, eos):
        if not isinstance(eos, ContractEnthalpyEOS):
            raise NativeSourceError("INVALID_SOURCE","declared contract required")
        if len(eos.barotrope.sharp_interfaces)>1:
            raise NativeSourceError("UNSUPPORTED_TOPOLOGY","at most one Maxwell jump")
        # Copy the admitted metadata. Do not call the Python state/grid evaluator.
        # Smooth ContractEnthalpyEOS has no transition metadata, construct it.
        if isinstance(eos,SharpContractEnthalpyEOS):
            self.__dict__.update(eos.__dict__)
        else:
            super().__init__(eos.barotrope)
        b=self.barotrope
        o=np.asfortranarray(np.vstack((b.outer.nb,b.outer.p,b.outer.F,
                         np.r_[b.outer.gamma,b.outer.gamma[-1]],b.outer.mu)))
        u=np.asfortranarray(np.vstack((b.upper_n,b.upper_p,b.upper_epsilon,
                         b.upper_mu,self._mu_search)))
        s=np.ascontiguousarray([self.a,b.surface.n0,b.surface.p0,b.surface.gamma,self.h_surface_anchor])
        br=b.bridge
        if isinstance(br,CausalExponentialInterval): kind,kappa=2,br.kappa
        elif isinstance(br,HermiteInterval): kind,kappa=1,0.
        else: raise NativeSourceError("INVALID_SOURCE","unknown bridge law")
        B=np.ascontiguousarray([br.n_left,br.p_left,br.epsilon_left,br.mu_left,
                                br.n_right,br.p_right,br.epsilon_right,br.mu_right,kappa])
        self.break_h=np.array(self.break_h,dtype=np.float64,copy=True)
        self.break_h.setflags(write=False)
        self.transitions=[dict(t) for t in self.transitions]
        self._jump=next(iter(b.sharp_interfaces))+1 if b.sharp_interfaces else 0
        for a in (o,u,s,B): a.setflags(write=False)
        self._wire=(o.shape[1],o,u.shape[1],u,s,B,kind,self._jump)
        st=ct.c_int(-1)
        with native._LOCK:
            native._native_library().source_validate(*self._wire,ct.byref(st))
        if st.value: raise NativeSourceError("INVALID_SOURCE",f"Fortran setup status {st.value}")

    @classmethod
    def wrap(cls,eos):
        return eos if isinstance(eos,cls) else cls(eos)

    def evaluate_many(self,h,side="high"):
        h=np.ascontiguousarray(h,dtype=np.float64)
        if h.ndim!=1 or not len(h):
            raise NativeSourceError("INVALID_SOURCE_QUERY","nonempty rank-one h required")
        if isinstance(side,str):
            if side not in ("low","high"):
                raise NativeSourceError("INVALID_SOURCE_QUERY","explicit low/high side required")
            sides=np.full(len(h),1 if side=="low" else 2,dtype=np.int32)
        else:
            sides=np.asarray(side)
            if sides.shape!=h.shape or not np.all(np.isin(sides,[1,2])):
                raise NativeSourceError("INVALID_SOURCE_QUERY","invalid side array")
            sides=np.ascontiguousarray(sides,dtype=np.int32)
        out=np.empty((5,len(h)),dtype=np.float64,order="F")
        regions=np.empty(len(h),dtype=np.int32);st=ct.c_int(-1)
        with native._LOCK:
            native._native_library().source_state_batch(*self._wire,self.h_max,
                len(h),h,sides,out,regions,ct.byref(st))
        if st.value:
            raise NativeSourceError("INVALID_SOURCE_QUERY",f"Fortran state status {st.value}")
        return out,regions

    def state_at_enthalpy(self,h,side="high"):
        y,_=self.evaluate_many([float(h)],side)
        result=dict(zip(("n","p","epsilon","mu","cs2_over_c2"),map(float,y[:,0])))
        result["enthalpy"]=float(h)
        return result

    def enthalpy_at_density(self,n):
        h,st=ct.c_double(),ct.c_int(-1)
        with native._LOCK:
            native._native_library().source_density_h(*self._wire,self.h_max,float(n),ct.byref(h),ct.byref(st))
        if st.value:
            raise NativeSourceError("INVALID_SOURCE_QUERY",f"Fortran density inversion status {st.value}")
        return h.value

    def phase_samples(self,hstart,surface,begin,end,samples,*,extras=False):
        if any(end<t["h"]<begin for t in self.transitions):
            raise NativeSourceError("UNSUPPORTED_TOPOLOGY","split the phase at its Maxwell interface")
        grid,h=phase_grid(hstart,surface,begin,end,self.break_h,samples,extras=extras)
        mid=(begin+end)/2
        side="low" if self.transitions and mid<self.transitions[0]["h"] else "high"
        states,_=self.evaluate_many(h,side)
        return grid,h,states
