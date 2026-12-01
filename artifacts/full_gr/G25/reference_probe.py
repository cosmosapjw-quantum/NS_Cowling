"""Local-only RNS table A reconstruction, not SA DH-spliced crust.
No external table bytes redistributed. Piecewise log-linear p(epsilon),
analytic enthalpy integral on every segment; first slope to zero as
explicit low-pressure completion (not historical SA completion).
"""
from pathlib import Path
import math
import numpy as np
from scipy.optimize import brentq
from compose_modes.background import BackgroundEOS, EOSPoint, FAC, sha, solve_background
from compose_modes.conventions import convert
from compose_modes.material import digest

class RNSPressureTable(BackgroundEOS):
    def __init__(self,path):
        path=Path(path); rows=np.loadtxt(path,skiprows=1)
        assert rows.shape==(int(path.read_text().splitlines()[0]),4)
        self.kind="rns_loglinear_pressure_probe";self.model=None;self.css=None
        self.completion="first_log_slope_to_zero";self.complete=True
        self.h_min=0.;self.transitions=();self.bands=()
        self.e=rows[:,0]*convert(1.,"mass_equivalent_density","g/cm^3","geom_km^-2")
        self.p=rows[:,1]*convert(.1,"pressure","Pa","geom_km^-2")
        assert np.all(np.diff(self.e)>0) and np.all(np.diff(self.p)>0)
        self.a=np.diff(np.log(self.e))/np.diff(np.log(self.p))
        assert 0<self.a[0]<1 and np.all(self.a>0) and np.min(abs(1-self.a))>1e-8
        self.y=self.p/self.e
        h0=math.log1p(self.y[0])/(1-self.a[0])
        self.h=np.r_[h0,h0+np.cumsum(np.diff(np.log1p(self.y))/(1-self.a))]
        assert np.all(np.diff(self.h)>0)
        self.h_max=float(self.h[-1]);self.breaks=tuple(map(float,self.h[:-1]))
        self.source_sha256=sha(path)
        self.identity=digest(dict(source_sha256=self.source_sha256,completion=self.completion,
                                  interpolation="piecewise_loglinear",mu_surface_MeV=939.,adapter_sha256=sha(__file__)))
    def manifest(self):
        return dict(kind=self.kind,identity=self.identity,source_sha256=self.source_sha256,
                    completion=self.completion,interpolation="piecewise_loglinear",mu_surface_MeV=939.,
                    scope="A_TABLE_ONLY; exact historical SA interpolation and DH composition/splice unavailable")
    def point(self,h,phase=None):
        assert 0<=h<=self.h_max
        if h==0:return EOSPoint(0.,0.,0.,939.,0.,None,None,None,"PROBE_SURFACE")
        i=max(0,min(len(self.a)-1,int(np.searchsorted(self.h,h,side="right")-1)))
        a=float(self.a[i])
        y=math.expm1(math.log1p(self.y[i])+(1-a)*(h-self.h[i])) if h>=self.h[0] else math.expm1((1-a)*h)
        p=self.p[i]*(y/self.y[i])**(1/(1-a))
        e=p/y;H=e+p;chi=y/a
        mu=939.*math.exp(h);n=H/(FAC*mu)
        return EOSPoint(float(p),float(e),float(n),mu,float(chi),None,float(H/chi),float(n/chi),"RNS_PROBE")
    def central_h_for_rho(self,rho):
        e=convert(float(rho),"mass_equivalent_density","g/cm^3","geom_km^-2")
        h=brentq(lambda h:self.point(h).epsilon/e-1,0,self.h_max,xtol=1e-14)
        assert max(self.point(float(v)).chi for v in np.linspace(h/100,h,100))<=1
        return h
