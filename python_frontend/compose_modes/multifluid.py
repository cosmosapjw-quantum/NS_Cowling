"""Analytic two-current material in a local orthonormal frame, metric (-,+,+,+).

Currents J^a=n u^a/c in fm^-3, x^0=ct. Energy densities, pressure and the
two displacement matrices are in MeV/fm^3. Speeds squared are in units c^2.
"""
from dataclasses import dataclass
from pathlib import Path
import ctypes
import hashlib
import json

import numpy as np
from scipy.linalg import eigh


class MultiFluidError(ValueError):
    pass


def _finite(data, shape, label):
    try:
        v=np.asarray(data,dtype=float)
    except (TypeError,ValueError) as exc:
        raise MultiFluidError("BLOCKED_MODEL_INPUT "+label) from exc
    if v.shape!=shape or not np.all(np.isfinite(v)):
        raise MultiFluidError("BLOCKED_MODEL_INPUT "+label)
    return v


@dataclass(frozen=True)
class MultiFluidState:
    energy_density: float
    pressure: float
    enthalpy_density: float
    chemical_potentials: np.ndarray
    inertia: np.ndarray
    stiffness: np.ndarray
    sound_speed_squared: np.ndarray
    eigenvectors: np.ndarray
    locked_speed_squared: float


@dataclass(frozen=True)
class MultiFluidEOS:
    """One declared synthetic quadratic EOS, constant entrainment, cold two-current phase.

    Critical temperature (K) identifies the applicability threshold of the
    superfluid constituent. It is an input to region selection, without
    temperature derivatives or a finite-temperature entrainment law.
    """
    rest_energies_mev: tuple
    hessian_mev_fm3: tuple
    entrainment_mev_fm3: float
    critical_temperature_k: float

    def __post_init__(self):
        masses=_finite(self.rest_energies_mev,(2,),"rest energies")
        hessian=_finite(self.hessian_mev_fm3,(2,2),"chemical Hessian")
        a=float(_finite(self.entrainment_mev_fm3,(),"entrainment"))
        tc=float(_finite(self.critical_temperature_k,(),"critical temperature"))
        if np.any(masses<=0) or tc<=0 or not np.array_equal(hessian,hessian.T):
            raise MultiFluidError("BLOCKED_MODEL_INPUT masses, symmetric susceptibility and positive Tc required")
        object.__setattr__(self,"rest_energies_mev",tuple(masses.tolist()))
        object.__setattr__(self,"hessian_mev_fm3",tuple(map(tuple,hessian.tolist())))
        object.__setattr__(self,"entrainment_mev_fm3",a)
        object.__setattr__(self,"critical_temperature_k",tc)

    @property
    def identity(self):
        inputs=dict(law="quadratic_constant_A_v1",**vars(self))
        return hashlib.sha256(json.dumps(inputs,sort_keys=True,allow_nan=False).encode()).hexdigest()

    def _chemical(self,d):
        mu=self.rest_energies_mev+np.asarray(self.hessian_mev_fm3)@d
        if np.any(mu<=0) or not np.all(np.isfinite(mu)):
            raise MultiFluidError("NONPOSITIVE_CHEMICAL_POTENTIAL")
        pressure=float(.5*d@np.asarray(self.hessian_mev_fm3)@d)
        energy=float(d@self.rest_energies_mev+pressure)
        if not (np.isfinite(energy) and energy>0 and np.isfinite(pressure)):
            raise MultiFluidError("INVALID_ENERGY")
        return mu,pressure,energy

    def stress_energy(self,currents):
        """Full off-comoving momenta and contravariant T^{ab} for this master function."""
        j=_finite(currents,(2,4),"future timelike currents")
        eta=np.array([-1.,1.,1.,1.])
        cov=j*eta
        gram=-j@cov.T
        if np.any(j[:,0]<=0) or np.any(np.diag(gram)<=0):
            raise MultiFluidError("FUTURE_TIMELIKE_CURRENTS_REQUIRED")
        d=np.sqrt(np.diag(gram))
        mu,_,energy=self._chemical(d)
        a=self.entrainment_mev_fm3
        lam=-energy-a*(gram[0,1]-np.prod(d))
        self_coeff=(mu-a*d[::-1])/d
        mom=self_coeff[:,None]*cov+a*cov[::-1]
        psi=lam-float(np.sum(j*mom))
        tensor=psi*np.diag(eta)+j.T@(mom*eta)
        return {"lambda":lam,"generalized_pressure":psi,"momenta_cov":mom,"tensor_contrav":tensor}

    def state(self,number_densities_fm3):
        d=_finite(number_densities_fm3,(2,),"proper number densities")
        if np.any(d<=0):
            raise MultiFluidError("POSITIVE_DENSITIES_REQUIRED")
        mu,p,e=self._chemical(d)
        enthalpy=float(d@mu)
        mix=self.entrainment_mev_fm3*np.prod(d)
        inertia=np.diag(d*mu)-mix*np.array([[1.,-1.],[-1.,1.]])
        stiffness=np.multiply.outer(d,d)*self.hessian_mev_fm3
        for matrix,tag in ((inertia,"INERTIA"),(stiffness,"STIFFNESS")):
            try:
                np.linalg.cholesky(matrix)
            except np.linalg.LinAlgError as exc:
                raise MultiFluidError("NONPOSITIVE_"+tag) from exc
        vals,v=eigh(stiffness,inertia)
        if vals[0]<=0 or vals[-1]>1.:
            raise MultiFluidError("ACAUSAL_OR_NONHYPERBOLIC")
        locked=float(stiffness.sum()/enthalpy)
        return MultiFluidState(e,p,enthalpy,mu,inertia,stiffness,vals,v,locked)


class NativeMultiFluid:
    """Explicit Fortran ABI. Native roots use a scalar symmetric 2x2 formula."""
    def __init__(self,path):
        path=Path(path).resolve()
        self.sha256=hashlib.sha256(path.read_bytes()).hexdigest()
        self.lib=ctypes.CDLL(str(path))
        self.fn=self.lib.gr_multifluid_local
        self.fn.argtypes=[ctypes.c_double]*8+[ctypes.POINTER(ctypes.c_double),ctypes.POINTER(ctypes.c_int)]
        self.fn.restype=None

    def evaluate(self,model,number_densities_fm3):
        d=_finite(number_densities_fm3,(2,),"proper number densities")
        k=model.hessian_mev_fm3
        out=(ctypes.c_double*13)()
        status=ctypes.c_int(-1)
        self.fn(*d,*model.rest_energies_mev,k[0][0],k[0][1],k[1][1],model.entrainment_mev_fm3,out,ctypes.byref(status))
        if status.value:
            tags={1:"INVALID_MATERIAL",2:"NONPOSITIVE_CHEMICAL_POTENTIAL",3:"NONPOSITIVE_INERTIA",
                  4:"NONPOSITIVE_STIFFNESS",5:"ACAUSAL_OR_NONHYPERBOLIC"}
            raise MultiFluidError(tags.get(status.value,"NATIVE_ERROR"))
        values=np.array(out)
        def symmetric(x):
            return np.array([[x[0],x[1]],[x[1],x[2]]])
        return dict(energy_density=values[0],pressure=values[1],chemical_potentials=values[2:4],
                    inertia=symmetric(values[4:7]),stiffness=symmetric(values[7:10]),
                    sound_speed_squared=values[10:12],locked_speed_squared=values[12])
