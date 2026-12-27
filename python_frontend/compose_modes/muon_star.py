"""Static s=0.08 SFHo npe-muon star and fixed-entropy core derivatives."""
from __future__ import annotations

import hashlib
import io
import json
import math
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq, root

from compose_eos.artifact import build_key, digest, sha256
from compose_eos.rkte_helmholtz import HC, TS, YC, YS
from compose_eos.rkte_lagrangian_star import polyfast
from compose_eos.rkte_multilepton import BaryonFit, EquilibriumBarotrope, massive
from compose_eos.rkte_neutrino_kinetics import electron_mu
from compose_eos.stellar_cowling_native import _native_library
from compose_eos.stellar_cowling_tov_native import solve_background_native
from .frozen_eos import _PINS, _positive

_S = .08
_CORE = "campaigns/RKTE_INTERNAL13_20261201/data"
_LOCK = {65: "e6e38be956cc4a70663b537a76547c3863dc2141aa4c7330174b81cb51da52b1",
         129: "62f0f8d800570239e1b9cdb020b554d31583be257d2ed774e84b4269521d50cd"}


def _inputs(points):
    if type(points) is not int or points not in _LOCK:
        raise ValueError("core_points must select 65 or 129 locked rows")
    root = Path(__file__).resolve().parents[2]
    name = f"{_CORE}/npemu_{points}_core.json"
    pins = {f"package_inputs/sfho/{k}": v for k,v in _PINS.items()}
    pins[name] = _LOCK[points]
    data = []
    for key,pin in pins.items():
        raw = (root/key).read_bytes()
        if hashlib.sha256(raw).hexdigest()!=pin:
            raise ValueError(f"SFHo input integrity failure at {key}")
        data.append(raw)
    beta,table,core = data
    return json.loads(beta),np.load(io.BytesIO(table),allow_pickle=False),json.loads(core),pins


class _Isentrope:
    """Exact first and second log-density derivatives of the RKTE13 barotrope."""
    def __init__(self, base):
        self.base = b = base
        self._q2 = polyfast(b.spline.derivative(2))
        self._b2 = polyfast(b.B.derivative(2))
        self._L = float(b._B(b.x0))
        self._slope = float(b._Bd(b.x0))
        xs = np.unique(np.r_[b.q.x[b.q.x<b.joinlo],b.bl,b.x0,b.spline.x])
        self._x = xs
        self.knots = np.array([self._h(x) for x in xs])
        if not np.all(np.diff(self.knots)>0):
            raise ValueError("nonmonotone isentropic enthalpy")
        # Hermite e is C1. Include both one-sided chi values in the grid.
        cut = self.knots[xs>=b.joinlo][:-1]
        self.break_h = np.r_[self.knots[0],cut]
        self.hnodes = np.sort(np.r_[self.knots,cut*(1-1e-8),cut*(1+1e-8)])
        self._q0 = float(b.qmin)
        self._heat0 = self._heat(b.xmin)[0]

    def _heat(self,x):
        b = self.base
        tail = self._L+(2/3)*(x-b.x0)
        if x<=b.bl:
            heat = _S**2*math.exp(tail)
            return heat,(2/3)*heat,(4/9)*heat
        if x>=b.x0:
            z,d,d2 = b._B(x),b._Bd(x),self._b2(x)
        else:
            u = (x-b.bl)/(b.bh-b.bl)
            w = u**3*(10+u*(-15+6*u))
            wp = 30*u*u*(1-u)**2/(b.bh-b.bl)
            wpp = 60*u*(1-u)*(1-2*u)/(b.bh-b.bl)**2
            delta = (self._slope-2/3)*(x-b.x0)
            z = tail+w*delta
            d = 2/3+wp*delta+w*(self._slope-2/3)
            d2 = wpp*delta+2*wp*(self._slope-2/3)
        heat = _S**2*math.exp(z)
        return heat,d*heat,(d*d+d2)*heat

    def _fields(self,x):
        b = self.base
        if x>=b.joinlo:
            return b.E(x),b.Pn(x),self._q2(x)
        heat,q,dq = self._heat(x)
        if x<b.xmin:
            cold = b.qmin*math.exp((x-b.xmin)/3)
            return b.evac+3*cold+heat,cold+q,cold/3+dq
        return b.eanchor-b.Ianchor+b._I(x)+heat,b._q(x)+q,b._qd(x)+dq

    def _h(self,x):
        e,q,_ = self._fields(x)
        return math.log((e+q)/self.base.evac)

    def enthalpy_at_density(self,n):
        n = _positive(n,"density")
        b = self.base
        if n>b.nmax:
            raise ValueError("density above npe-muon isentrope")
        if n<b.nmin:
            y = (n/b.nmin)**(1/3)
            return math.log1p(y*(4*self._q0+5/3*self._heat0*y)/b.evac)
        return self._h(math.log(n))

    def _invert(self,h):
        b = self.base
        if not 0<h<=self.knots[-1]:
            raise ValueError("outside npe-muon enthalpy domain")
        if h<self.knots[0]:
            mu = b.evac*math.expm1(h)
            y = 2*mu/(4*self._q0+math.sqrt((4*self._q0)**2+(20/3)*self._heat0*mu))
            return b.xmin+3*math.log(y)
        i = min(len(self.knots)-2,np.searchsorted(self.knots,h,side="right")-1)
        lo,hi = self._x[i:i+2]
        return brentq(lambda x:self._h(x)-h,lo,hi,xtol=3e-13)

    def state_at_enthalpy(self,h):
        x = self._invert(h)
        n = math.exp(x)
        e,q,dq = self._fields(x)
        chi = (q+dq)/(e+q)
        if not (0<chi<=1 and 0<q<e):
            raise ValueError("unstable or acausal isentrope")
        return dict(n=n,p=float(n*q),epsilon=float(n*e),cs2_over_c2=float(chi))

    def sound_speed2_grid(self,h):
        h = np.asarray(h,dtype=float)
        return np.fromiter((self.state_at_enthalpy(v)["cs2_over_c2"] for v in h.flat),
                           dtype=float,count=h.size).reshape(h.shape)


def _constrained(fit,row):
    """Return H_s and dY_beta/d ln n from the differentiated affinities."""
    n,T = row["n"],row["T"]
    y = row["Ye"],row["Ymu"]
    eq = fit.matter(n,T,*y)
    if (abs(eq["s"]-_S)>1e-8 or max(abs(eq[k]) for k in ("mu_e","mu_mu"))>1e-6
            or abs(eq["Yp"]-row["Yp"])>1e-9):
        raise ValueError("inconsistent entropy, neutrality or beta equilibrium")
    z = (sum(y)-YC)/YS
    u = (T/TS)**2
    powers = np.array([1.,u,u*u])
    xx = math.log(n)
    dY = np.array([0.]+[j*z**(j-1)/YS for j in range(1,fit.deg+1)])
    dYY = np.array([0.,0.]+[j*(j-1)*z**(j-2)/YS**2 for j in range(2,fit.deg+1)])
    fyy = float(powers@fit.spl(xx)@dYY)
    fyx = float(powers@fit.sd(xx)@dY)
    # Fixed-T ideal gas l_i = dn_i/dmu_i. Neutrality imposes Yp=Ye+Ymu.
    le = (eq["mue"]**2/np.pi**2+T*T/3)/HC**3
    lm = massive(T,eq["mumu"])[3]
    if not le>0 or not lm>0:
        raise ValueError("invalid lepton susceptibility")
    diag = n/np.array([le,lm])
    ht = np.diag(diag)+fyy
    # Entropy derivatives use the full Fermi integrals. Maxwell reciprocity
    # gives f_YT = -s_Y. No thermal degree of freedom is frozen by hand.
    dt,dx = .001,1e-5
    a,b = (fit.matter(n,T+d,*y) for d in (dt,-dt))
    st = (a["s"]-b["s"])/(2*dt)
    ft = np.array([a[k]-b[k] for k in ("mu_e","mu_mu")])/(2*dt)
    sx = (fit.matter(n*math.exp(dx),T,*y)["s"]-fit.matter(n*math.exp(-dx),T,*y)["s"])/(2*dx)
    if not st>0:
        raise ValueError("nonpositive heat capacity")
    hs = ht+np.outer(ft,ft)/st
    if not np.all(np.isfinite(hs)) or np.linalg.eigvalsh(hs)[0]<=0:
        raise ValueError("unstable composition Hessian")
    return hs,np.linalg.solve(hs,ft*sx/st-fyx-diag*y)


def _resample(fit,core,nc,points):
    """Solve two coupled equilibrium equations. Interpolation seeds only."""
    if type(points) is not int or not 33<=points<=2049:
        raise ValueError("response_points must be None or an integer in 33..2049")
    ns = np.geomspace(.22,nc,points)
    if nc>.25 and not np.any(ns==.25):
        i = int(np.argmin(abs(ns-.25)))
        if i in (0,len(ns)-1):
            ns = np.sort(np.r_[ns,.25])
        else:
            ns[i] = .25
    return _equilibria(fit, core, ns)


def _equilibria(fit, core, ns):
    """Solve the two isentropic equilibrium constraints on a supplied grid."""
    x = np.log([r["n"] for r in core])
    seed = CubicSpline(x,[[r["T"],r["mu"]] for r in core],axis=0)
    samples = {}
    for density in ns:
        n = float(density)

        def residual(z):
            T,mu = z
            ne,pe,ee,_ = electron_mu(T,mu)
            nm,pm,em,_ = massive(T,mu)
            yp = (ne+nm)/n
            _,_,sb,mb = fit.baryon(n,T,yp)
            sl = (ee+em+pe+pm-mu*(ne+nm))/(T*n)
            return (sb+sl-_S,(mb+mu)/mu)

        result = root(residual,seed(math.log(n)),tol=1e-10)
        T,mu = map(float,result.x)
        if not (.1<T<4.95 and mu>0 and np.linalg.norm(result.fun)<1e-10):
            raise ArithmeticError("unresolved npe-muon isentrope")
        ye = float(electron_mu(T,mu)[0]/n)
        ym = float(massive(T,mu)[0]/n)
        samples[n] = dict(n=n,T=T,Ye=ye,Ymu=ym,Yp=ye+ym)
    return samples


def prepare_npemu(density_fm3, *, core_points=129,native_samples=8193,surface_h=3e-8,
                  response_points=None):
    """Return an RKTE13 background, increasing core response rows and metadata.

    Effective slopes taper from zero at 0.22 fm^-3 to the physical slopes at
    0.25 fm^-3. Extend the inverse-speed gap by zero below the first row.
    """
    nc = _positive(density_fm3,"central density")
    hs = _positive(surface_h,"surface enthalpy")
    if not .25<=nc<=.94:
        raise ValueError("require a homogeneous core and a supported central density")
    if type(native_samples) is not int or not 1025<=native_samples<=32769:
        raise ValueError("native_samples must be in 1025..32769")
    beta,raw,core,pins = _inputs(core_points)
    eos = _Isentrope(EquilibriumBarotrope(beta,raw,core,_S))
    if hs>=eos.enthalpy_at_density(.08):
        raise ValueError("surface inside the composition transition")
    fit = BaryonFit(beta,raw)
    if response_points is None:
        samples = {r["n"]:r for r in core if .22<r["n"]<nc}
        for n in (.22,.25,nc):
            if n not in samples:
                samples[n] = fit.isentrope(n,_S)
    else:
        samples = _resample(fit,core,nc,response_points)
    rows = []
    for n,q in sorted(samples.items()):
        H,yx = _constrained(fit,q)
        t = np.clip((n-.22)/.03,0.,1.)
        yprime = yx*t**3*(10-15*t+6*t*t)
        h = eos.enthalpy_at_density(n)
        mu = float(eos.base.evac*math.exp(h))
        ce = eos.state_at_enthalpy(h)["cs2_over_c2"]
        if not ce<=ce+yprime@H@yprime/mu<=1:
            raise ValueError("unstable or acausal frozen derivative")
        rows.append(dict(n=n,T=q["T"],Ye=q["Ye"],Ymu=q["Ymu"],h=h,mu_b=mu,
                         H=H.tolist(),yprime=yprime.tolist(),beta_slope=yx.tolist()))
    if not np.all(np.diff([r["h"] for r in rows])>0):
        raise ValueError("response table has an unresolved density interval")
    tov = dict(r0_km=.001,surface_h=hs,rtol=1e-10,atol=1e-12,max_step_h=.001,
               method="adams",native_samples=native_samples,source_backend="python_reference")
    bg = solve_background_native(eos,nc,**tov)
    lib = Path(_native_library()._name)
    meta = dict(kind="SFHo_RKTE13_isentropic_npemu_v1",inputs_sha256=pins,
                entropy_kB=_S,core_points=core_points,tov=tov,density_fm3=nc,
                response_points=response_points,
                taper_fm3=[.22,.25],surface_h=hs,muons=True,knots=len(rows),
                response_sha256=digest(rows),native=build_key(lib),native_sha256=sha256(lib),
                mass_geom_km=float(bg.mass_geom_km),mass_msun=float(bg.mass_msun),
                radius_km=float(bg.radius_km))
    return bg,rows,meta
