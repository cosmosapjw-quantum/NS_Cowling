"""Finite local constitutive audit and exact fixed-composition G03 reference.
Run at repo root: PYTHONPATH=python_frontend python3 artifacts/full_gr/G26/material/audit.py TMPDIR
"""
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import numpy as np
from scipy.optimize import minimize_scalar
from compose_modes.background import BackgroundEOS,FAC,solve_background
from compose_modes.material import MaterialModel
from compose_modes.multifluid import MultiFluidEOS,NativeMultiFluid,MultiFluidError

here=Path(__file__).resolve().parent
repo=here.parents[3]
temp=Path(sys.argv[1]).resolve()
temp.mkdir(parents=True,exist_ok=True)
source=repo/"fortran_modes/src/matter/multifluid.f90"
def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()
natives=[]
builds=[]
for tag,flags in (("optimized",["-O2"]),("checked",["-O0","-fcheck=all"])):
    so=temp/(tag+".so")
    cmd=["gfortran",*flags,"-shared","-fPIC","-o",str(so),str(source)]
    subprocess.run(cmd,cwd=temp,check=True)
    natives.append(NativeMultiFluid(so))
    builds.append(dict(tag=tag,argv=cmd,sha256=sha(so)))

fraction=np.array([.8,.2])
contra=np.array([.2,-.8])
K=1000*np.ones((2,2))+600*np.outer(contra,contra)
model=MultiFluidEOS((939,939),K,80.,8e8)
cold=BackgroundEOS.from_material(MaterialModel.analytic(quartic_mev=0.),completion="declared_analytic_to_zero")
star=solve_background(cold,central_h=.15,max_step_h=.01)
bridge=[]
for x in np.linspace(.001,.999,97):
    h=x*star.central_h
    q=star.state_at_enthalpy(float(h))
    state=model.state(q.n*fraction)
    native=natives[0].evaluate(model,q.n*fraction)
    bridge.append(dict(h=h,errors=dict(
        energy=abs(FAC*state.energy_density/q.epsilon-1),
        pressure=abs(FAC*state.pressure/q.pressure-1),
        locked_speed=abs(state.locked_speed_squared/q.chi_eq-1),
        ordinary_eig=min(abs(state.sound_speed_squared/q.chi_eq-1)),
        chemical=abs(state.chemical_potentials[0]/state.chemical_potentials[1]-1),
        native=abs(native["locked_speed_squared"]/state.locked_speed_squared-1))))
assert max(max(v["errors"].values()) for v in bridge)<1e-11

def frozen_model(kcross):
    return MultiFluidEOS((939.,939.),((610.,kcross),(kcross,590.)),10.,8e8)
density=(.08,.08)
def run_strip(nsample):
    prev=None
    strip=[]
    max_native=0.
    for val in np.linspace(-80,80,nsample):
        m=frozen_model(float(val))
        s=m.state(density)
        V=s.eigenvectors.copy()
        H=s.inertia
        co=np.ones(2)/math.sqrt(H.sum())
        fraction_co=(V.T@H@co)**2
        overlaps=None
        if prev is not None:
            old_v,old_h=prev
            mid=(old_h+H)/2
            overlap=(old_v.T@mid@V)/np.sqrt(np.outer(np.diag(old_v.T@mid@old_v),np.diag(V.T@mid@V)))
            assert abs(overlap[0,0])+abs(overlap[1,1])>abs(overlap[0,1])+abs(overlap[1,0])
            V*=np.sign(np.diag(overlap))
            overlaps=np.abs(np.diag(overlap)).tolist()
        for native in natives:
            off=native.evaluate(m,density)
            max_native=max(max_native,max(np.abs(s.sound_speed_squared-off["sound_speed_squared"])))
        gap=math.sqrt(s.sound_speed_squared[1])-math.sqrt(s.sound_speed_squared[0])
        strip.append(dict(parameter=val,material_id=m.identity,speed_over_c=np.sqrt(s.sound_speed_squared).tolist(),
            co_kinetic_fraction=fraction_co.tolist(),counter_kinetic_fraction=(1-fraction_co).tolist(),
            neighboring_overlap=overlaps,gap=gap,raw_velocity_columns=V.tolist()))
        prev=V,H
    return strip,max_native
strips=[]
for npoints in (21,41,81,161):
    rows,parity=run_strip(npoints)
    assert min(min(r["co_kinetic_fraction"]) for r in rows)>-1e-13
    assert rows[0]["co_kinetic_fraction"][0]>.95 and rows[-1]["co_kinetic_fraction"][0]<.05
    assert parity<1e-13
    strips.append(dict(points=npoints,min_gap_grid=min(r["gap"] for r in rows),kernel_disagreement=parity,
        lowest_neighbor_overlap=min(min(r["neighboring_overlap"]) for r in rows[1:])))
def gap(z):
    speeds=np.sqrt(frozen_model(z).state(density).sound_speed_squared)
    return speeds[1]-speeds[0]
minimum=minimize_scalar(gap,bounds=(-20.,20.),method="bounded",options={"xatol":1e-12})
assert minimum.success and minimum.fun>1e-3

# Verify the Hessian multiplying velocity perturbations independently by
# finite differences of the invariant master function at fixed coordinate
# particle densities J^0. Then Lambda=Lambda_0+1/2 sum H_ij v_i v_j/c^2.
def energy_curvature(model,d):
    step=1e-3
    def sample(w):
        j=np.zeros((2,4))
        j[:,0]=d
        j[:,1]=np.asarray(d)*w
        return model.stress_energy(j)["lambda"]
    def diff(h):
        mat=np.zeros((2,2))
        for i in range(2):
            for j in range(2):
                a=np.eye(2)[i]*h
                b=np.eye(2)[j]*h
                mat[i,j]=(sample(a+b)-sample(a-b)-sample(-a+b)+sample(-a-b))/(4*h*h)
        return mat
    return (4*diff(step/2)-diff(step))/3
Hfd=energy_curvature(model,(.16,.04))
s=model.state((.16,.04))
err=np.linalg.norm(Hfd-s.inertia)/np.linalg.norm(s.inertia)
assert err<1e-7
out=dict(scope="local longitudinal uniform comoving backgrounds in a locally inertial frame; two independent conserved currents",
    compiled=builds,compiler=subprocess.check_output(["gfortran","--version"],text=True).splitlines()[0],
    source=sha(source),python=sha(repo/"python_frontend/compose_modes/multifluid.py"),
    bridge=dict(background=star.summary(),model=vars(model),id=model.identity,fraction=fraction.tolist(),
        stiffness_units="MeV fm^3",samples=bridge),
    local_strip=dict(control="chemical cross susceptibility K_np in MeV fm^3; fixed proper densities 0.08 fm^-3 each",
        low_branch_co_fraction=[rows[0]["co_kinetic_fraction"][0],rows[-1]["co_kinetic_fraction"][0]],
        minimum_gap_speed_over_c=minimum.fun,kcross_at_minimum=minimum.x,
        sensitivity=strips,rows=rows),
    quadratic_check=dict(fixed="J^0",H=s.inertia.tolist(),finite_difference_H=Hfd.tolist(),relative_error=err))
(here/"audit.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
print("G03 maxima", {k:max(r["errors"][k] for r in bridge) for k in bridge[0]["errors"]})
print("strip",strips[-1],"gap/c",minimum.fun,"at",minimum.x,"co_fraction",out["local_strip"]["low_branch_co_fraction"])
print("fixed-J^0 master Hessian relative error",err)
