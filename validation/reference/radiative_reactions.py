"""Independent Gauss-Legendre propagation for two radiating, reactive SFHo poles.

This local experiment uses the same LD variables, exterior, and physical
star as same_star. The material acts inside the complex eigenproblem.
"""
import argparse
import math
from pathlib import Path

import numpy as np

from compose_cowling._run_io import digest, read_json, write_json
from compose_modes import same_star as ss
from compose_modes.beta_rates import sfho_modified_urca
from compose_modes.cowling_cli import _runtime

_C = np.array([.5-math.sqrt(3)/6,.5+math.sqrt(3)/6])
_A = np.array([[.25,.25-math.sqrt(3)/6],[.25+math.sqrt(3)/6,.25]])


def _transfer(m):
    """Two implicit stages per cell. Return the 4 by 4 step matrices."""
    blocks = _A[None,:,None,:,None]*m[:,:,:,None,:]
    lhs = np.eye(8)-blocks.reshape(-1,8,8)
    k = np.linalg.solve(lhs,m.reshape(-1,8,4))
    return np.eye(4)+.5*(k[:,:4]+k[:,4:])


class _MaterialGrid:
    @staticmethod
    def _spectrum(rate,h,lapse):
        # Effective inverse-response poles already include the thermodynamic
        # mixing. The local scalar chi_eq/chi_frozen factor must not be
        # applied a second time. Where the total gap vanishes, both
        # operator matrices coincide and we set both weights to zero.
        a = np.asarray(rate, dtype=float)
        ss._require(a.ndim==2 and a.shape[1]==5 and len(a)>1 and np.isfinite(a).all()
                    and np.all(np.diff(a[:,0])>0) and np.all(a[:,1:]>=0)
                    and np.all(a[:,3]<=a[:,4]),"invalid two-pole table")
        d1,d2,b1,b2 = [np.interp(h,a[:,0],column) for column in a[:,1:].T]
        d = np.stack((d1,d2),axis=-1)
        total = d.sum(axis=-1,keepdims=True)
        beta = np.stack((b1,b2),axis=-1)*np.asarray(lapse)[...,None]
        return beta,np.divide(d,total,out=np.zeros_like(d),where=total>0)

    def __init__(self, op, eq, h0, h1, rate, controls):
        b = op.background
        hc = b.central_h
        table = np.asarray(b.eos.breaks)
        extra = np.linspace(table[:-1],table[1:],controls["subdivisions"],endpoint=False)
        hrate = np.asarray(rate)[:,0]
        knots = np.unique(np.r_[table,b.eos.h,hrate,extra.ravel()])
        cuts = knots[(min(h0,h1)<knots)&(knots<max(h0,h1))]
        t0,t1 = np.log((hc-np.array([h0,h1]))/[h0,h1])
        t = np.unique(np.r_[np.linspace(t0,t1,controls["cells"]+1),np.log((hc-cuts)/cuts)])
        if t0>t1:
            t = t[::-1]
        dt = np.diff(t)
        stages = t[:-1,None]+dt[:,None]*_C
        h = hc/(1+np.exp(stages))
        states = [b.state_at_enthalpy(float(a)) for a in h.ravel()]
        self.weights = None
        if len(rate[0])==2:
            nu = np.asarray(rate)[:,1]
            coeff = np.array([math.exp(z.Phi)*z.chi_eq/z.chi_frozen for z in states])
            self.beta = np.interp(h,hrate,nu)*coeff.reshape(h.shape)*op.R/ss.C_KM
        else:
            lapse = np.exp([z.Phi for z in states]).reshape(h.shape)
            self.beta,self.weights = self._spectrum(rate,h,lapse*op.R/ss.C_KM)

        def powers(oper):
            ws = np.array([.25,.5,1.])
            values = np.array([[ss._matrix(oper,z,w) for z in states] for w in ws])
            basis = np.column_stack([np.ones(3),ws**2,1/ws**2])
            terms = np.einsum("ij,jklm->iklm",np.linalg.inv(basis),values)
            return terms.reshape(3,len(dt),2,4,4)*dt[None,:,None,None,None]

        self.frozen = powers(op)
        self.change = powers(eq)-self.frozen
        self.fraction = 0.

    def stage_bound(self,w,radius):
        """Upper estimate for the relative perturbation of each implicit solve."""
        b = self.fraction*self.beta
        dist = np.hypot(b,w)
        ss._require(0<radius<w,"disk touches the relaxation axis")
        v = b/(b-1j*w)
        dv = (b/dist)*(radius/(dist-radius))
        if self.weights is not None:
            v = np.sum(self.weights*v,axis=-1)
            dv = np.sum(self.weights*dv,axis=-1)
        v,dv = v[...,None,None],dv[...,None,None]
        a,c,d = self.frozen
        e,f,g = self.change
        delta2 = radius*(2*w+radius)
        delta_inv = delta2/(w*(w-radius))**2
        m = a+c*w*w+d/w**2+v*(e+f*w*w+g/w**2)
        delta = (np.abs(c+v*f)*delta2+np.abs(d+v*g)*delta_inv
                 +dv*(np.abs(e+f*w*w+g/w**2)+np.abs(f)*delta2+np.abs(g)*delta_inv))
        lhs = np.eye(8)-(_A[None,:,None,:,None]*m[:,:,:,None,:]).reshape(-1,8,8)
        bound = (np.abs(_A)[None,:,None,:,None]*delta[:,:,:,None,:]).reshape(-1,8,8)
        product = np.abs(np.linalg.inv(lhs))@bound
        # A positive scaling of the infinity norm reduces sensitivity to
        # the pressure and displacement units. Any positive weight works.
        scale = np.ones((len(lhs),8,1))
        for _ in range(5):
            scale = 1.+product@scale
        return float(np.max((product@scale)/scale))

    def advance(self,y,w,trace=None):
        if trace is not None:
            raise ValueError("profile not sampled in this cross-check")
        beta = self.fraction*self.beta
        weight = beta/(beta-1j*w)
        if self.weights is not None:
            weight = np.sum(self.weights*weight,axis=-1)
        weight = weight[...,None,None]
        a,b,c = self.frozen
        d,e,f = self.change
        m = a+w*w*b+c/(w*w)+weight*(d+w*w*e+f/(w*w))
        for transfer in _transfer(m):
            y = transfer@y
        return y


class _ReactiveDisk(ss._Disk):
    """Mix point operators and the O(x^2) centre coefficient, never roots."""
    def __init__(self, star, rate, controls):
        self.method = controls["method"]
        op_type = ss.LowFrequencyPolar if controls["chart"]=="V" else ss.PolarOperator
        op = self.op = op_type(star,"frozen_composition",2)
        self.eq = op_type(star,"equilibrated",2)
        self.ext = ss.ExteriorProblem.from_background(star,2,"polar")
        self.center = controls["center"]*op.R
        self.hs = controls["surface"]*star.central_h
        q = star.state_at_radius(self.center)
        self.hratio = op.Hc/((q.epsilon+q.pressure)*op.R**2)
        hm = star.central_h*controls["match"]
        self.left = _MaterialGrid(op,self.eq,q.h,hm,rate,controls)
        self.right = _MaterialGrid(op,self.eq,self.hs,hm,rate,controls)
        c = star.state_at_radius(0.)
        ss._require(rate[-1][0]==star.central_h,"rate does not reach centre")
        self.weights = None
        if len(rate[0])==2:
            self.beta = rate[-1][1]*math.exp(c.Phi)*c.chi_eq/c.chi_frozen
        else:
            self.beta,self.weights = _MaterialGrid._spectrum(rate,star.central_h,math.exp(c.Phi))
        self.scale = ss.C_KM/star.mass_geom_km
        self.cache = {}
        self.k0 = None

    def _frames(self,k):
        y,outer,master = super()._frames(k)
        omega = self.scale*k
        b = self.left.fraction*self.beta
        if isinstance(self.op,ss.LowFrequencyPolar):
            eq = self.eq.low_center_basis(omega,self.center)
        else:
            eq = self.eq.regular_basis(omega,self.center)
            eq[3] *= self.hratio
        weight = b/(b-1j*omega)
        if self.weights is not None:
            weight = self.weights@weight
        return y+weight*(eq-y),outer,master

    def sample(self,fraction,label,*,window=None):
        self.left.fraction = self.right.fraction = fraction
        center,radius = ss._DISKS["frozen_composition"][label] if window is None else window
        u = math.tau*self.op.R/ss.C_KM
        bound = max(grid.stage_bound(center*u,radius*u) for grid in (self.left,self.right))
        ss._require(0<=bound<1,"implicit stages may introduce poles in the disk")
        return dict(stage_bound=bound,**self.locate(center,radius))


def level(j):
    bg,gap,model = ss.prepare_sfho(.55,native_samples=8193+8192*j,response_points=513+512*j)
    rate,meta = sfho_modified_urca(bg,kbt_infinity_mev=.5,points=model["response_points"])
    star = ss.solve_background(ss._SFHo(bg,gap,model),central_h=bg.h_c,
                               rtol=1e-10/(j+1),max_step_h=.003/(j+1),r0_km=.001/(j+1))
    # The pressure chart can be poorly conditioned throughout a low-frequency
    # disk. Use V at all resolutions and compare to both charts at zero rate.
    controls = dict(ss._CONTROLS[j],chart="V")
    disk = _ReactiveDisk(star,rate,controls)
    results = {}
    for label in ("g2","g1"):
        results[label] = []
        for fraction in (0.,.5,1.):
            row = disk.sample(fraction,label)
            print(j,label,fraction,row["frequency_hz"],row["omega_imag_rad_s"],
                  row["roundoff_indicator_hz"],row["outgoing_mismatch"],flush=True)
            results[label].append(dict(fraction=fraction,**row))
    return dict(model=model,rate_model=meta,controls=controls,branches=results)


def assess(levels, baseline, label):
    """Compare on identical material meshes, with no additive damping ansatz."""
    require = ss._require
    require(len(levels)==3 and baseline["status"]=="LOCAL_FREQUENCIES_CHECKED",
            "need all meshes and the frozen reference")
    rows = []
    for j,(data,ref) in enumerate(zip(levels,baseline["levels"],strict=True)):
        require(data["model"]==ref["source"] and data["controls"]==dict(ss._CONTROLS[j],chart="V"),
                "different material model or mesh")
        samples = data["branches"][label]
        require([r["fraction"] for r in samples]==[0.,.5,1.],"incomplete rate variation")
        zero,half,full = samples
        for r in samples:
            require(r["count"]==1 and 0<=r["stage_bound"]<1 and 0<=r["svd_relative"]<1e-7
                    and 0<=r["outgoing_mismatch"]<2e-6,"pole or matching check")
        z,h,f = [r["omega_imag_rad_s"] for r in samples]
        require(f<h<0 and abs(z)<.001*abs(f) and abs(2*h-z-f)<.001*abs(f),
                "cannot separate damping from the frozen floor or half-rate check")
        reference = ref["poles"][label]["frequency_hz"]
        require(abs(zero["frequency_hz"]-reference)<.001,"frozen integrators disagree")
        require(max(abs(r["frequency_hz"]-reference) for r in samples)<.001,
                "left the local frozen neighbourhood")
        rows.append(full)
    freqs = [r["frequency_hz"] for r in rows]
    im = [r["omega_imag_rad_s"] for r in rows]
    defects = [r[key] for d in levels for r in d["branches"][label]
               for key in ("moment_spread_hz","correction_hz","roundoff_indicator_hz")]
    require(np.isfinite(defects).all() and min(defects)>=0,"nonfinite pole indicator")
    sf = max(freqs)-min(freqs)+sum(defects)
    si = max(im)-min(im)+math.tau*sum(defects)
    require(sf<.001 and si<.001*abs(im[-1]),"reactive pole sensitivity")
    return dict(real_hz=freqs[-1],imag_rad_s=im[-1],amplitude_time_s=-1/im[-1],
                sensitivity_hz=sf,imag_sensitivity_rad_s=si,
                frozen_damping="UNRESOLVED",real_shift="UNRESOLVED")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    target = parser.parse_args().output
    if target.is_symlink() or target.exists():
        parser.error("choose a fresh path")
    reference = (Path(__file__).resolve().parents[2]/
                 "artifacts/production/continuation_20261226/same_star.json")
    runtime = _runtime()
    ref_sha,script = digest(reference),digest(__file__)
    base = read_json(reference)
    ss._require(base["sources_sha256"]==runtime["sources_sha256"],"stale frozen baseline")
    result = dict(schema="ns_cowling.sfho_reacting_gr.v1",seed=None,
                  status="UNRESOLVED",reason=None,levels=[],modes={},ell=2,m=0,
                  reference_sha256=ref_sha,script_sha256=script,python=runtime["python"],
                  sources_sha256=runtime["sources_sha256"],completeness="NOT_CERTIFIED")
    try:
        for j in range(3):
            result["levels"].append(level(j))
        result["modes"] = {label:assess(result["levels"],base["results"]["frozen_composition"],label)
                           for label in ("g2","g1")}
        result["status"] = "LOCAL_REACTIVE_POLES_CHECKED"
    except (RuntimeError, ArithmeticError, ValueError, np.linalg.LinAlgError) as exc:
        result["reason"] = str(exc)
    if runtime!=_runtime() or (ref_sha,script)!=(digest(reference),digest(__file__)):
        raise RuntimeError("inputs changed during calculation")
    write_json(target,result)
    print(result["status"],result["reason"],result["modes"])
    return int(result["status"]=="UNRESOLVED")


if __name__=="__main__":
    raise SystemExit(main())
