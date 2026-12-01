"""Finite G02 L-profile audit: independent derivatives, table errors, real sources.

No stellar solve. Fixed small grids, no extrapolation and no derivative across
a Maxwell interface. High-precision direct derivatives refer to the exact
analytic fixture, not nuclear composition data.
"""
from pathlib import Path
import sys,json,math,hashlib,io,zipfile,statistics
import mpmath as mp
import sympy as sp
import numpy as np
from compose_modes.material import MaterialModel, schwarzschild_discriminant, MaterialError
mp.mp.dps=80
A=Path(__file__).resolve().parent
ROOT=A.parents[2]
# Independent symbolic differentiation, not generated from implementation.
n,x,n0,m,k,Q,S,a,b,d=sp.symbols("n x n0 m k Q S a b d",positive=True)
u=n/n0;xe=a+b*u+d*u**2
eps=n*(m+k*u+Q*u**4+S*(x-xe)**2/2)
P=n*sp.diff(eps,n)-eps
en=sp.diff(eps,n);enn=sp.diff(en,n);ex=sp.diff(eps,x);enx=sp.diff(en,x);exx=sp.diff(ex,x)
sub={x:xe}
assert sp.simplify(ex.subs(sub))==0
eqeps=eps.subs(sub);eqP=sp.simplify(P.subs(sub))
assert sp.simplify(eqP-n*sp.diff(eqeps,n)+eqeps)==0
assert sp.simplify((enn-enx**2/exx).subs(sub)-sp.diff(eqeps,n,2))==0
assert sp.simplify((enx/exx).subs(sub)+sp.diff(xe,n))==0
assert sp.simplify(n*sp.diff(P,n)-n*n*enn)==0
assert sp.simplify(sp.diff(P,x)-(n*enx-ex))==0
gap=sp.factor((n*n*enx**2/exx).subs(sub))
assert sp.simplify(gap-n*S*u*u*(b+2*d*u)**2)==0
# Numeric independent mpmath at binary64 input coordinates.
model=MaterialModel.analytic()
names=("epsilon","pressure","epsilon_n","epsilon_nn","epsilon_x","epsilon_nx","epsilon_xx","P_n","P_x")
M=lambda v:mp.mpf(float(v))
n0h,mh,kh,Qh,Sh,ah,bh,dh,*_=map(M,model._params)
def eq_x(n):return ah+bh*n/n0h+dh*(n/n0h)**2
def E(n,x):
    u=n/n0h
    return n*(mh+kh*u+Qh*u**4+Sh*(x-eq_x(n))**2/2)
def PP(n,x):return n*mp.diff(lambda t:E(t,x),n)-E(n,x)
def compare(got,ref,scale=1):
    err=abs(mp.mpf(float(got))-ref)/max(abs(ref),mp.mpf("1e-12")*scale)
    return float(err)
derivatives=[]
for ni in np.linspace(.04,.64,33):
    ni=float(ni)
    state=model.equilibrium_state(ni,0.)
    # Offset samples on either side of the declared equilibrium fraction.
    for xx in (.01,.3,.9,state.composition):
        j=model.thermodynamic_jet(ni,entropy=0.,composition=float(xx))
        nh,xh=M(ni),M(xx)
        vals=(E(nh,xh),PP(nh,xh),mp.diff(lambda t:E(t,xh),nh),
              mp.diff(lambda t:E(t,xh),nh,2),mp.diff(lambda t:E(nh,t),xh),
              mp.diff(lambda t:mp.diff(lambda y:E(t,y),xh),nh),
              mp.diff(lambda t:E(nh,t),xh,2),mp.diff(lambda t:PP(t,xh),nh),
              mp.diff(lambda t:PP(nh,t),xh))
        row={}
        for field,ref in zip(names,vals):
            # Near-zero composition force is absolute error against a
            # declared scale; exact equilibrium x rounded to binary64 may
            # differ from the 80-digit q(n) by <1 ulp.
            got=getattr(j,field)
            if field=="epsilon_x" and xx==state.composition:
                err=float(abs(M(got)-ref)/(max(1.,ni*float(Sh))))
                mode="scaled_absolute_near_zero"
            else:
                err=compare(got,ref,1)
                mode="relative_or_floor"
            assert err<=1e-8,(ni,xx,field,err)
            row[field]=dict(actual=got,reference=float(ref),error=err,error_kind=mode)
        derivatives.append(dict(n=ni,x=xx,fields=row))
    nh=M(ni)
    # Derivative along x_eq curve versus partial at frozen composition.
    px=PP(nh,eq_x(nh))
    beq=nh*mp.diff(lambda t:PP(t,eq_x(t)),nh)
    bfr=nh*mp.diff(lambda t:PP(t,eq_x(nh)),nh)
    for actual,ref in ((state.bulk_eq,beq),(state.bulk_frozen,bfr)):
        assert compare(actual,ref)<1e-8
# Explicit finite differences (ordinary float arithmetic) at off-equilibrium
# and equilibrium points. Central difference of pressure and epsilon rather
# than comparing two algebraically copied derivatives.
fd=[]
for ni in (.08,.16,.32,.56):
    state=model.equilibrium_state(ni,0.)
    for delta in (1e-3,1e-4,1e-5,1e-6):
        step=ni*delta;x0=state.composition
        lo=model.thermodynamic_jet(ni-step,entropy=0.,composition=x0)
        hi=model.thermodynamic_jet(ni+step,entropy=0.,composition=x0)
        lp=model.equilibrium_state(ni-step,0.);hp=model.equilibrium_state(ni+step,0.)
        enfd=(hi.epsilon-lo.epsilon)/(2*step)
        frfd=ni*(hi.pressure-lo.pressure)/(2*step)
        eqfd=ni*(hp.pressure-lp.pressure)/(2*step)
        fd.append(dict(n=ni,relative_step=delta,
            epsilon_n_rel=abs(enfd/state.jet.epsilon_n-1),
            frozen_bulk_rel=abs(frfd/state.bulk_frozen-1),
            equilibrium_bulk_rel=abs(eqfd/state.bulk_eq-1)))
for ni in (.08,.16,.32,.56):
    r=[v for v in fd if v["n"]==ni and v["relative_step"]==1e-4][0]
    assert max(r[k] for k in ("epsilon_n_rel","frozen_bulk_rel","equilibrium_bulk_rel"))<1e-8
# Thermodynamically consistent C1 energy interpolation. Compare independent
# piecewise-linear energy model as a diagnostic (not admitted at its knots).
grids=[]
points=np.linspace(.04,.64,257)
for N in (9,17,33,65):
    raw=model.sampled_table_bytes(N)
    h=hashlib.sha256(raw).hexdigest()
    table=MaterialModel.tabulated(raw,h)
    tablepath=Path(sys.argv[1]).resolve().parent/("fixture_table_"+str(N)+".json")
    tablepath.write_bytes(raw)
    rows=json.loads(raw)["rows"]
    errs={k:[] for k in ("epsilon","pressure","chi_eq","chi_frozen","A_r","P_linear","chi_eq_linear")}
    vals=[]
    for ni0 in points:
        ni=float(ni0)
        if ni==float(points[-1]):ni=.64
        z=model.equilibrium_state(ni,0.);t=table.equilibrium_state(ni,0.)
        f=model.perturbation_response(z,"frozen_composition",0j)
        ft=table.perturbation_response(t,"frozen_composition",0j)
        Ar=schwarzschild_discriminant(z,f,pressure_gradient=-.01)
        At=schwarzschild_discriminant(t,ft,pressure_gradient=-.01)
        for key,actual,ref in (("epsilon",t.epsilon,z.epsilon),("pressure",t.pressure,z.pressure),
             ("chi_eq",t.chi_eq,z.chi_eq),("chi_frozen",ft.chi,f.chi),("A_r",At,Ar)):
            errs[key].append(abs(actual/ref-1))
        u=ni/model._params[0]
        i=min(N-2,max(0,int(np.searchsorted([r[0] for r in rows],u,side="right")-1)))
        l,r=rows[i],rows[i+1]
        slope=(r[1]-l[1])/(r[0]-l[0])
        F=l[1]+slope*(u-l[0]);P=ni*u*slope;chi=2*u*slope/(F+u*slope)
        errs["P_linear"].append(abs(P/z.pressure-1))
        errs["chi_eq_linear"].append(abs(chi/z.chi_eq-1))
        vals.append(dict(n=ni,chi_eq=t.chi_eq,chi_frozen=ft.chi,A_r=At))
    grid=dict(nodes=N,source_sha256=h,model_identity=table.identity,
       errors={k:dict(max=max(v),rms=math.sqrt(sum(x*x for x in v)/len(v))) for k,v in errs.items()},
       scope="fixed 257-point finite comparison with exact analytic model; C1 energy Hermite second derivatives may jump at ordinary knots, right trace; no Maxwell crossing",
       domain=table.validate_material_domain(33),values=vals)
    grids.append(grid)
assert grids[-1]["errors"]["chi_eq"]["max"]<grids[0]["errors"]["chi_eq"]["max"]
assert grids[-1]["errors"]["chi_frozen"]["max"]<grids[0]["errors"]["chi_frozen"]["max"]
assert grids[-1]["errors"]["chi_eq"]["max"]<grids[-1]["errors"]["chi_eq_linear"]["max"]
# Deliberate inconsistent pressure wiggle on an otherwise barotropic curve.
# If equilibrium derivative inferred from wiggle but frozen derivative from
# original E, apparent A_r can have alternating signs. Reject this as a
# mismatched derivative source, do not interpret it as composition buoyancy.
wiggles=[]
flat=MaterialModel.analytic(x_slope=0.,x_curvature=0.)
for ni0 in np.linspace(.08,.56,25):
    ni=float(ni0);z=flat.equilibrium_state(ni,0.);fr=flat.perturbation_response(z,"frozen_composition",0.)
    assert schwarzschild_discriminant(z,fr,pressure_gradient=-.01)==0.
    # Add delta P=delta*sin(k(n-.08)); use analytic derivative.
    delta=.0005;kw=2*math.pi/.08
    pbad=z.pressure+delta*math.sin(kw*(ni-.08))
    chibad=(z.jet.P_n+delta*kw*math.cos(kw*(ni-.08)))/z.jet.epsilon_n
    bad=-.01/(z.epsilon+pbad)*(1/chibad-1/fr.chi)
    wiggles.append(dict(n=ni,relative_pressure_delta=(pbad-z.pressure)/z.pressure,
                         fake_A_r=bad,real_A_r=0.))
assert min(q["fake_A_r"] for q in wiggles)<0<max(q["fake_A_r"] for q in wiggles)
# Actual original N02 source byte identity. Old provider values are the
# existing authority, no new independent microphysical derivative claim.
srcs=[]
lock=json.loads((ROOT/"specs/production/source_baseline_lock.json").read_text())["archive"]
rawz=(ROOT/lock["path"]).read_bytes()
assert hashlib.sha256(rawz).hexdigest()==lock["sha256"]
for name in ("smooth","M2","M3"):
    if name=="smooth":
        raw=(ROOT/"data/core_support_20261117/primary_v1/REPRESENTATION.json").read_bytes()
        h="591ac27aa99448512e291684c98f8273efc729d17c63be88e331c20e83bd2653"
    else:
        row=lock["contracts"][0 if name=="M2" else 1]
        with zipfile.ZipFile(io.BytesIO(rawz)) as z,zipfile.ZipFile(io.BytesIO(z.read(lock["nested_member"]))) as z2:
            raw=z2.read(row["member"])
        h=row["sha256"]
    mat=MaterialModel.from_locked_representation(raw,h)
    domain=mat.validate_material_domain(33)
    traces=[]
    for h0,_,_,_,_,_ in mat.transitions:
        for side in ("low","high"):
            q=mat.state_at_enthalpy(h0,entropy=0.,side=side)
            a=mat.perturbation_response(q,"equilibrated",0j)
            f=mat.perturbation_response(q,"frozen_composition",0j)
            assert f.status=="INPUT_UNDERSPECIFIED"
            traces.append(dict(side=side,n=q.n,epsilon=q.epsilon,pressure=q.pressure,
                chi=a.chi,gamma=a.gamma,response_identity=a.identity,frozen_status=f.status))
    srcs.append(dict(source=name,source_sha256=h,domain=domain,traces=traces,
                     native_binary_identity=mat._binary_identity,manifest=mat.manifest()))
# Actual representative values, no claimed eigenfrequency.
rows=[]
for ni in (.04,.08,.16,.32,.64):
    z=model.equilibrium_state(ni,0.);e=model.perturbation_response(z,"equilibrated",0.)
    f=model.perturbation_response(z,"frozen_composition",0.)
    rows.append(dict(n=ni,composition=z.composition,pressure=z.pressure,epsilon=z.epsilon,
        chi_eq=e.chi,chi_frozen=f.chi,gamma_eq=e.gamma,gamma_frozen=f.gamma,
        A_r=schwarzschild_discriminant(z,f,pressure_gradient=-.01),delta_chi=f.chi-e.chi))
out=dict(schema="ns_cowling.full_gr.g02.finite_material_audit.v1",scope="L unit/toy and finite source point checks; S campaign NOT_RUN_BLOCKED_RESOURCE if preflight unavailable; no stellar background/mode",
    fixture_parameters=json.loads(model.payload)["parameters"],symbolic=dict(pressure=str(eqP),
      bulk_difference=str(gap),chemical_schur_complement=True,first_law=True,pressure_jacobian=True),
    derivative_cases=derivatives,derivative_comparisons=len(derivatives)*len(names),
    maximum_derivative_error=max(v["error"] for r in derivatives for v in r["fields"].values()),
    finite_difference=fd,grid_refinement=grids,interpolation_wiggle=wiggles,source_checks=srcs,representative_states=rows,
    precision=80,versions={"sympy":sp.__version__,"mpmath":mp.__version__,"numpy":np.__version__},
    error_scope="sampled relative/near-zero error only; G16 may use material error as an input, not as a stellar eigenvalue error bound")
Path(sys.argv[1]).write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
print("G02_DERIVATIVE",out["derivative_comparisons"],out["maximum_derivative_error"])
for g in grids:print("GRID",g["nodes"],{k:round(v["max"],10) for k,v in g["errors"].items()})
for q in srcs:print("SOURCE",q["source"],q["domain"],q["traces"])
print("REPRESENTATIVE",rows)
print("WIGGLE",min(q["fake_A_r"] for q in wiggles),max(q["fake_A_r"] for q in wiggles))
