"""Optional native evaluator for the validated Helmholtz coefficient representation.
No silent fallback: the caller must explicitly provide an existing .so.
The shared library is built from the accompanying C++ source.
"""
import ctypes,os
from pathlib import Path
import numpy as np
try:
 from .rkte_helmholtz import HelmholtzEOS
except ImportError:
 from rkte_helmholtz import HelmholtzEOS
class FastHelmholtzEOS(HelmholtzEOS):
 def __init__(self,*args,library=None,**kwargs):
    super().__init__(*args,**kwargs)
    path=Path(library or os.environ['RKTE_HELM_LIB']).resolve(strict=True)
    self._lib=ctypes.CDLL(str(path))
    self._fn=self._lib.rkte_helm_eval
    ptr=ctypes.POINTER(ctypes.c_double)
    self._fn.argtypes=[ctypes.c_int,ctypes.c_int,ptr,ptr,ctypes.c_double,ctypes.c_double,ctypes.c_double,ptr]
    self._fn.restype=ctypes.c_int
    self._x_np=np.ascontiguousarray(self.spl.x,dtype=np.float64)
    self._c_np=np.ascontiguousarray(self.spl.c,dtype=np.float64)
    self._xp=self._x_np.ctypes.data_as(ptr);self._cp=self._c_np.ctypes.data_as(ptr)
 def core(self,n,s,Y):
    out=(ctypes.c_double*4)()
    code=self._fn(len(self._x_np),self.deg,self._xp,self._cp,n,s,Y,out)
    if code:raise ValueError(('native EOS domain or inversion',code,n,s,Y))
    return tuple(out)
