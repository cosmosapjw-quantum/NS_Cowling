"""Two-current, local radiating poles of the joined SFHo material."""
import argparse
import math
from pathlib import Path

import numpy as np

from compose_cowling._run_io import digest, write_json
from compose_modes import same_star as ss
from compose_modes.cowling_cli import _runtime
from compose_modes.joined import prepare_joined
from compose_modes.measure import interpolate_measure
from validation.reference import radiative_reactions as gr

WINDOWS = {"g3": (53.2,1.), "g2": (70.93,1.), "g1": (171.59,1.)}
FRACTIONS = (0., .5, 1.)
LEVELS = ((513,2), (1025,1), (1025,2), (2049,2))


class JoinedGrid(gr._MaterialGrid):
    @staticmethod
    def _spectrum(rate,h,lapse):
        weights,beta = interpolate_measure(h,rate)
        total = weights.sum(axis=-1,keepdims=True)
        v = np.divide(weights,total,out=np.zeros_like(weights),where=total>0)
        return beta*np.asarray(lapse)[...,None],v


class JoinedDisk(gr._ReactiveDisk):
    """The V chart uses all four endpoint atoms, including at the centre."""
    def __init__(self,star,profile,controls):
        self.method = controls["method"]
        op = self.op = ss.LowFrequencyPolar(star,"frozen_composition",2)
        self.eq = ss.LowFrequencyPolar(star,"equilibrated",2)
        self.ext = ss.ExteriorProblem.from_background(star,2,"polar")
        self.center = controls["center"]*op.R
        self.hs = controls["surface"]*star.central_h
        q = star.state_at_radius(self.center)
        hm = star.central_h*controls["match"]
        self.left = JoinedGrid(op,self.eq,q.h,hm,profile,controls)
        self.right = JoinedGrid(op,self.eq,self.hs,hm,profile,controls)
        c = star.state_at_radius(0.)
        ss._require(profile[-1][0]==star.central_h,"incomplete material table")
        self.beta,self.weights = JoinedGrid._spectrum(profile,star.central_h,math.exp(c.Phi))
        self.scale = ss.C_KM/star.mass_geom_km
        self.cache = {}
        self.k0 = None


def level(bg,gap,profile,model,j):
    eos = ss._SFHo(bg,gap,dict(model["star"],response_sha256=ss.digest(gap)))
    eos.kind = "sfho_joined"
    eos.identity = ss.digest(dict(thermodynamics=eos.identity,kind=eos.kind,gap=gap))
    eos.breaks = tuple(float(h) for h in bg.eos.knots if h<bg.h_c)
    star = ss.solve_background(eos,central_h=bg.h_c,rtol=1e-10/(j+1),
                               max_step_h=.003/(j+1),r0_km=.001/(j+1))
    ss._require(abs(star.mass_geom_km/bg.mass_geom_km-1)<2e-7 and
                abs(star.radius_km/bg.radius_km-1)<2e-7,"TOV disagreement")
    controls = dict(ss._CONTROLS[j],chart="V")
    disk = JoinedDisk(star,profile,controls)
    records = {}
    for label,window in WINDOWS.items():
        rows = []
        for fraction in FRACTIONS:
            r = disk.sample(fraction,label,window=window)
            print(j,label,fraction,r["frequency_hz"],r["omega_imag_rad_s"],
                  r["stage_bound"],r["moment_spread_hz"],flush=True)
            rows.append(dict(fraction=fraction,**r))
        records[label] = rows
    return dict(controls=controls,mass_km=star.mass_geom_km,radius_km=star.radius_km,
                gr_identity=star.identity,branches=records), star


def frozen(bg,gap,star):
    ref = ss.identify_stratified(bg,[47.,180.],inverse_gap=gap,step_hz=2.,
                                 keep_profiles=True,base_intervals=4096)
    ss._require(ref["status"]=="SIGNED_WINDOW_CHECKED",ref["reason"])
    modes = {m["label"]: m for m in ref["modes"]}
    ss._require(modes.keys()==WINDOWS.keys(),"unexpected Cowling seed set")
    profiles = {k:m.pop("profile") for k,m in modes.items()}
    disk = ss._Disk(star,"frozen_composition",**dict(ss._CONTROLS[2],chart="V"))
    poles = {k:disk.locate(*spec,profiles) for k,spec in WINDOWS.items()}
    print("frozen",[(k,r["frequency_hz"],r["kinetic_overlap"]) for k,r in poles.items()])
    return dict(cowling=modes,poles=poles)


def assess(levels,reference,label):
    check = ss._require
    anchor = reference["poles"][label]
    ov = anchor["kinetic_overlap"]
    check(anchor["count"]==1 and anchor["outgoing_mismatch"]<2e-6 and
          anchor["svd_relative"]<1e-7 and set(ov)==set(WINDOWS) and
          .99<ov[label]<=1+1e-13 and all(0<=v<.2 for k,v in ov.items() if k!=label),
          "ambiguous frozen identification")
    errors,frequencies,damping = [],[],[]
    for (points,j),record in zip(LEVELS,levels,strict=True):
        check(record["controls"]==dict(ss._CONTROLS[j],chart="V")
              and record["response_points"]==points,"incorrect mesh")
        branch = record["branches"][label]
        check(tuple(r["fraction"] for r in branch)==FRACTIONS,"rate samples")
        for r in branch:
            check((r["disk_center_hz"],r["radius_hz"])==WINDOWS[label] and r["count"]==1
                  and 0<=r["stage_bound"]<1 and 0<=r["outgoing_mismatch"]<2e-6
                  and 0<=r["svd_relative"]<1e-7 and 0<=r["moment_rank_ratio"]<=1e-4,
                  "failed pole diagnostic")
            errors.extend(r[k] for k in ("moment_spread_hz","correction_hz","roundoff_indicator_hz"))
        z,h,y = [r["omega_imag_rad_s"] for r in branch]
        check(y<h<0 and abs(z)<.001*abs(y) and abs(2*h-z-y)<.001*abs(y),
              "unresolved zero floor or rate dependence")
        f0 = branch[0]["frequency_hz"]
        check(max(abs(r["frequency_hz"]-f0) for r in branch)<.01,"displaced pole")
        if points==1025:
            check(abs(f0-anchor["frequency_hz"])<.001,"frozen integrators disagree")
        frequencies.append(branch[-1]["frequency_hz"])
        damping.append(y)
    check(np.isfinite(errors+frequencies+damping).all() and min(errors)>=0,"invalid sensitivities")
    f,g = frequencies,damping
    coarse = abs(f[2]-f[0])
    fine = abs(f[3]-f[2])
    sf = fine+abs(f[2]-f[1])+sum(errors)
    si = abs(g[3]-g[2])+abs(g[2]-g[1])+math.tau*sum(errors)
    check(fine<coarse and sf<.001 and si<.001*abs(g[-1]),"sensitivity target exceeded")
    return dict(real_hz=f[-1],imag_rad_s=g[-1],amplitude_time_s=-1/g[-1],
                real_coarse_step_hz=coarse,real_fine_step_hz=fine,
                sensitivity_hz=sf,imag_sensitivity_rad_s=si,
                frozen_gr_damping="UNRESOLVED",frozen_overlap=ov[label])


def run():
    files = (Path(__file__),Path(gr.__file__))
    runtime = _runtime()
    hashes = {p.name:digest(p) for p in files}
    result = dict(schema="ns_cowling.joined_gr.v1",seed=None,status="UNRESOLVED",
                  reason=None,levels=[],modes={},ell=2,m=0,sources_sha256=runtime["sources_sha256"],
                  scripts=hashes,python=runtime["python"],completeness="NOT_CERTIFIED")
    try:
        previous = None
        for points,j in LEVELS:
            if points!=previous:
                bg,profile,meta = prepare_joined(.55,response_points=points)
                gap = [[h,d1+d2] for h,d1,d2,_,_ in profile]
                previous = points
                if "star" not in result:
                    result.update(star=meta["star"],composition_partition_fm3=meta["composition_partition_fm3"],
                                  mobility_partition_fm3=meta["mobility_partition_fm3"])
                ss._require(result["star"]==meta["star"] and meta["response_points"]==points
                            and result["composition_partition_fm3"]==meta["composition_partition_fm3"]
                            and result["mobility_partition_fm3"]==meta["mobility_partition_fm3"],
                            "material model changed")
            print("mesh",points,j,flush=True)
            data,star = level(bg,gap,profile,meta,j)
            data.update(response_points=points,profile_sha256=meta["profile_sha256"],
                        matrix_sha256=meta["matrix_sha256"])
            result["levels"].append(data)
            if (points,j)==(1025,2):
                result["frozen"] = frozen(bg,gap,star)
        checked = {label:assess(result["levels"],result["frozen"],label) for label in WINDOWS}
        result.update(status="LOCAL_JOINED_POLES_CHECKED",modes=checked)
    except (RuntimeError,ArithmeticError,ValueError,np.linalg.LinAlgError) as exc:
        result["reason"] = str(exc)
    if runtime!=_runtime() or any(digest(p)!=hashes[p.name] for p in files):
        raise RuntimeError("sources changed during calculation")
    return result


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    target = parser.parse_args().output
    if target.is_symlink() or target.exists():
        parser.error("choose a fresh path")
    result = run()
    write_json(target,result)
    print(result["status"],result["reason"],result["modes"])
    raise SystemExit(int(result["status"]=="UNRESOLVED"))
