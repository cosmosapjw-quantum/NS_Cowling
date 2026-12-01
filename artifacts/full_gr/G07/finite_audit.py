"""Bounded G07 operator validation; fixed-frequency interior, NOT QNM search."""
import math, os, sys, json, time, platform
from pathlib import Path
import numpy as np
import scipy
import mpmath as mp
from compose_modes.background import BackgroundEOS, solve_background
from compose_modes.material import MaterialModel
from compose_modes.radial import KRPolytrope
from compose_modes.polar import PolarOperator,NativePolarKernel,PolarError,C_KM,fixed_metric_cowling
from compose_modes.operators import NativeOperator,cowling_rhs
from tensor_probe import probe,sample_local,differentiate

A=Path(__file__).parent; start=time.monotonic()
native=NativePolarKernel(os.environ["G07_NATIVE_KERNEL"])
tensor=NativeOperator(os.environ["G04_NATIVE_KERNEL"])
counts=dict(background_rhs=0,ld_column_evaluations=0,tensor_probes=0,auxiliary_probes=0,cases=0)
ops=[]
def count():
    counts["ld_column_evaluations"]=sum(o.operator_evaluations for o in ops)
    return sum(v for k,v in counts.items() if k!="cases")
def check():
    assert count()<=200000 and counts["cases"]<=64 and time.monotonic()-start<7200,counts
def case():
    counts["cases"]+=1;check()
def star(h):
    b=solve_background(BackgroundEOS.from_material(MaterialModel.analytic(quartic_mev=0.),
        completion="declared_analytic_to_zero"),central_h=h,max_step_h=.01)
    counts["background_rhs"]+=b.nfev;case();return b
def op(b,ell,closure="equilibrated",use_native=True):
    o=PolarOperator(b,closure,ell,native=native if use_native else None)
    ops.append(o);return o
def solve(b,ell,f,closure="equilibrated",use_native=True,**kw):
    case();o=op(b,ell,closure,use_native)
    z=o.solve_interior(2*math.pi*f,max_evaluations=min(200000,(200000-count()-1000)//3),**kw)
    check();return o,z
def dist(u,v):
    u=np.asarray(u);v=np.asarray(v)
    if u.ndim==1:
        u=u[:,None]/np.linalg.norm(u);v=v[:,None]/np.linalg.norm(v)
    return float(np.linalg.norm(u@u.conj().T-v@v.conj().T))
def finite(z):
    if isinstance(z,np.ndarray):return finite(z.tolist())
    if isinstance(z,np.generic):return finite(z.item())
    if isinstance(z,complex):return [float(z.real),float(z.imag)]
    if isinstance(z,dict):return {str(k):finite(v) for k,v in z.items()}
    if isinstance(z,(tuple,list)):return [finite(v) for v in z]
    return z

def precision_null(M):
    """Same assembled binary64 matching matrix, 40/80 digit independent solve."""
    M=np.asarray(M);cols=list(range(5))
    j=max(cols,key=lambda j:abs(np.linalg.det(np.delete(M,j,axis=1))))
    keep=[i for i in cols if i!=j]
    out={}
    for dps in (40,80):
        with mp.workdps(dps):
            m=mp.matrix([[mp.mpc(complex(v).real,complex(v).imag) for v in row] for row in M])
            a=mp.matrix([[m[i,k] for k in keep] for i in range(4)])
            y=mp.lu_solve(a,mp.matrix([-m[i,j] for i in range(4)]))
            v=mp.matrix(5,1);v[j]=1
            for i,k in enumerate(keep):v[k]=y[i]
            residual=mp.norm(m*v)/mp.norm(v)
            out[str(dps)]=dict(vector=[complex(z) for z in v],residual=mp.nstr(residual,12))
    v=np.linalg.svd(M,full_matrices=True)[2][-1].conj()
    return dict(fixed_matrix=True,eliminated_column=j,results=out,
        distance_to_binary64=dist(v,out["80"]["vector"]),
        distance_40_80=dist(np.array(out["40"]["vector"]),np.array(out["80"]["vector"])))

def center_precision(o,omega):
    b,b2,A0,A2=o.center_coefficients(omega)
    F=2*np.eye(4)-A0;rhs=A2@b;answers={}
    for dps in (40,80):
        with mp.workdps(dps):
            mm=lambda a:mp.matrix([[mp.mpc(complex(v).real,complex(v).imag) for v in row] for row in a])
            Q=mm(F);B=mm(rhs);X=mp.matrix(4,2)
            for j in range(2):
                y=mp.lu_solve(Q,B[:,j])
                for i in range(4):X[i,j]=y[i]
            answers[str(dps)]=dict(coefficients=[[complex(X[i,j]) for j in range(2)] for i in range(4)],
                residual=mp.nstr(mp.norm(Q*X-B),12))
    return dict(fixed_matrix=True,answers=answers,relative_error=float(np.linalg.norm(b2-np.asarray(answers["80"]["coefficients"]))/max(np.linalg.norm(b2),1e-30)),
        indicial_eigenvalues=np.linalg.eigvals(A0),leading_residual=float(np.linalg.norm(A0@b)))

def weak(b,rho):
    case();o=op(b,2);C=b.compactness;R=b.radius_km;sig2=2.
    omega=math.sqrt(C*sig2)*C_KM/R;x=.55;r=x*R
    y=np.array([C*.7,C,.1,C*.03])
    rows=sample_local(o,omega,r,y,R*4e-4);v=[]
    for q,z,a in rows:
        xx=q.r_km/R;U=xx**(o.ell-1)*math.exp(-q.Lambda)*z[2]
        de=a["DeltaP"]/o.chi(q)-q.de_dr*R*U
        dp=a["DeltaP"]-q.dP_dr*R*U
        v.append([xx**o.ell*a["H0"]/(2*C),dp*R*R/C**2,de*R*R/C,U])
    z,d,dd=differentiate(np.array(v),4e-4)
    q=b.state_at_radius(r);E=q.epsilon*R*R/C;g=q.m_geom_km/R/(C*x*x)
    po=dd[0]+2/x*d[0]-o.ell*(o.ell+1)/x**2*z[0]-4*math.pi*z[2]
    eu=d[1]+z[2]*g+E*d[0]-E*sig2*z[3]
    ps=max(abs(dd[0]),abs(2/x*d[0]),abs(o.ell*(o.ell+1)/x**2*z[0]),abs(4*math.pi*z[2]))
    es=max(abs(d[1]),abs(z[2]*g),abs(E*d[0]),abs(E*sig2*z[3]))
    counts["auxiliary_probes"]+=1;check()
    return dict(rho=rho,C=C,R=R,poisson=float(abs(po)/ps),euler=float(abs(eu)/es),
         poisson_source=4*math.pi*z[2],lane_emden_density_relative=abs(E/(math.pi/4*np.sin(math.pi*x)/(math.pi*x))-1))

def main():
    b=star(.15);b2=star(.25)
    result=dict(schema="ns_cowling.full_gr.G07.audit.v1",scope="smooth n=1-like isolated interior at prescribed finite complex omega; no outgoing exterior or roots",
      native_sha256=native.sha256,g04_native_sha256=tensor.sha256,
      versions=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,mpmath=mp.__version__,platform=platform.platform()),
      backgrounds=[b.summary(),b2.summary()],interiors=[],checks={})
    # Primary finite-frequency fixtures with both closures; numerical tensor check
    # is independent of the four reduced ODE residuals.
    baseline=None;max_tensor=0.;max_pressure=0.;max_euler=0.;max_match=0.
    for ell,f,closure in [(2,1800-10j,"equilibrated"),(3,3400-17j,"frozen_composition"),(4,6000-50j,"equilibrated")]:
        o,z=solve(b,ell,f,closure,profile_points=33)
        local=[]
        for row in z["profile"][7:-5:7]:
            if not .15<row["r"]/o.R<.95:continue
            pr=probe(o,2*math.pi*f,row["r"],row["y"],tensor,step_fraction=4e-4)
            counts["tensor_probes"]+=1;local.append(pr)
        assert local
        max_tensor=max(max_tensor,max(x["tensor_relative"] for x in local))
        max_pressure=max(max_pressure,max(x["pressure_relative"] for x in local))
        max_euler=max(max_euler,max(x["radial_euler_relative"] for x in local))
        max_match=max(max_match,z["match_residual"])
        cp=center_precision(o,2*math.pi*f);npres=precision_null(z["match_matrix"])
        exponents=sorted(cp["indicial_eigenvalues"],key=lambda x:x.real)
        assert np.max(abs(np.asarray(exponents)-np.array([-2*ell-1,-2*ell-1,0,0])))<1e-8
        assert cp["relative_error"]<1e-11 and npres["distance_to_binary64"]<1e-10
        result["interiors"].append(dict(ell=ell,frequency_hz=f,closure=closure,solution=z,independent_tensor=local,
                center_precision=cp,match_precision=npres))
        if ell==2:baseline=z
        print("interior",ell,f,closure,"match",z["match_residual"],"max tensor",max(x["tensor_relative"] for x in local),"count",count(),flush=True)
    # Center/surface/ODE mesh/normalization each varied alone.
    refs={}
    for name,kw in [
        ("center_coarse",dict(center_fraction=.006)),("center_fine",dict(center_fraction=.0015)),
        ("center_order0",dict(center_order=0)),("surface_coarse",dict(surface_fraction=4e-4)),
        ("surface_fine",dict(surface_fraction=1e-4)),("surface_finest",dict(surface_fraction=5e-5)),
        ("surface_order0",dict(surface_order=0)),("loose",dict(rtol=1e-7)),("tight",dict(rtol=1e-9)),
        ("step_coarse",dict(max_step_fraction=.05)),("step_fine",dict(max_step_fraction=.0125)),
        ("basis_mix",dict(normalization=[[2,1j],[.3,1]])),("python",{}),("match_shift",dict(match_fraction=.6))]:
        o,z=solve(b,2,1800-10j,use_native=name!="python",**kw)
        refs[name]=dict(surface_line_distance=dist(baseline["surface_state"],z["surface_state"]),
            center_subspace_distance=None if name=="match_shift" else dist(baseline["center_subspace"],z["center_subspace"]),
            match=z["match_residual"],surface_state=z["surface_state"],master=z["master"],controls=z["controls"],
            near_surface_x=z["profile"][-1]["r"]/o.R,near_surface_DeltaP=z["profile"][-1]["DeltaP"])
    result["refinement"]=refs
    result["checks"]["AC-G07-02"]=all(refs[k]["surface_line_distance"]<1e-7 and refs[k]["center_subspace_distance"]<1e-7
        for k in ("center_coarse","center_fine","center_order0","basis_mix"))
    # Endpoint convergence assessed against the more refined surface line,
    # not trivially from the imposed exact X(R)=0 row.
    fine=refs["surface_finest"]["surface_state"]
    errs=[dist(refs[k]["surface_state"],fine) for k in ("surface_coarse","surface_fine")]
    result["surface_refinement_errors"]=errs
    result["checks"]["AC-G07-03"]=(max_match<1e-7 and max_tensor<1e-5 and max_pressure<1e-5 and max_euler<1e-5
         and errs[1]<errs[0]/3 and refs["surface_order0"]["surface_line_distance"]>refs["surface_fine"]["surface_line_distance"]
         and all(refs[k]["surface_line_distance"]<1e-6 for k in ("loose","tight","step_coarse","step_fine","python","match_shift")))
    print("refinement",result["checks"],"surface errors",errs,"count",count(),flush=True)
    # Exact old H1-elimination coefficient zero, in two actual G03 backgrounds.
    poles=[];parity=[];low=[]
    for j,star0 in enumerate((b,b2)):
        for ell in (2,3,4):
            case();o=op(star0,ell);p=op(star0,ell,use_native=False)
            q=star0.state_at_radius(float((.35+.2*j)*o.R))
            omega=o.legacy_pole_omega(q);y=np.array([.02+.001j,.03,.015,.04j])
            z=o.bulk(q,omega,y);v=p.bulk(q,omega,y)
            delta=max(abs(z["rhs"]-v["rhs"]))/max(max(abs(v["rhs"])),1e-30)
            z0=o.matrix(q,omega);zm=o.matrix(q,omega*(1-1e-7));zp=o.matrix(q,omega*(1+1e-7))
            continuity=max(np.linalg.norm(zm-z0),np.linalg.norm(zp-z0))/np.linalg.norm(z0)
            pr=probe(o,omega,q.r_km,y,tensor,step_fraction=4e-4);counts["tensor_probes"]+=1
            poles.append(dict(background=j,ell=ell,frequency_hz=omega/(2*math.pi),
              old_denominator=z["legacy_coefficient"],new_denominator=z["h0_denominator"],
              native_relative=delta,continuity=float(continuity),tensor=pr))
            for freq in (20.,100.,1000.,5000.):
                matrix=o.matrix(q,2*math.pi*freq)
                vrow=np.array([o.bulk(q,2*math.pi*freq,np.eye(4)[k])["V"] for k in range(4)])
                low.append(dict(background=j,ell=ell,frequency_hz=freq,V_row_norm=float(np.linalg.norm(vrow)),matrix_norm=float(np.linalg.norm(matrix))))
            check()
    # H0 sign mutation must fail independent tensor test, not just the source algebra.
    o=op(b,2);q=b.state_at_radius(.55*b.radius_km);y=np.array([.02+.001j,.03,.015,.04j])
    normal=probe(o,2*math.pi*1800,q.r_km,y,tensor,step_fraction=4e-4)
    wrong=probe(o,2*math.pi*1800,q.r_km,y,tensor,step_fraction=4e-4,mutation="H0_SIGN")
    counts["tensor_probes"]+=2
    zero_rejected=False
    try:o.bulk(q,0.,y)
    except PolarError:zero_rejected=True
    result.update(poles=poles,low_frequency_conditioning=low,mutations=dict(normal=normal,wrong_H0_sign=wrong,zero_rejected=zero_rejected))
    result["checks"]["AC-G07-01"]=all(abs(a["old_denominator"])<1e-12 and a["new_denominator"]>0 and a["native_relative"]<1e-12 and a["continuity"]<1e-4 and a["tensor"]["tensor_relative"]<1e-5 for a in poles) and normal["tensor_relative"]<1e-5 and wrong["tensor_relative"]>1e-2 and zero_rejected
    print("pole",result["checks"],"wrong H0",wrong["tensor_relative"],"count",count(),flush=True)
    # Explicit fixed metric barotropic reduction versus existing G04.
    cow=[]
    for ell in (2,3,4):
        for frac in (.2,.55,.85):
            q=b.state_at_radius(float(frac*b.radius_km));R=b.radius_km;x=q.r_km/R
            W=.03;V=-.012+.001j;omega=2*math.pi*(2100-7j)
            Wu=R**3*x**(ell+1)*W;Vu=R**2*x**ell*V
            dW,dV=cowling_rhs(q,ell,Wu,Vu,omega)
            ref=np.array([(dW/(R**2*x**ell)-(ell+1)*W)/q.r_km,
                         (dV/(R*x**(ell-1))-ell*V)/q.r_km])
            val=fixed_metric_cowling(q,ell,R,omega,W,V)
            cow.append(dict(ell=ell,x=frac,relative=float(np.linalg.norm(val-ref)/np.linalg.norm(ref))))
    counts["auxiliary_probes"]+=len(cow);case()
    newton=[]
    eos=KRPolytrope(100.,1.)
    for rho in (.02,.002):
        bb=solve_background(eos,central_h=eos.central_h_from_density(rho),max_step_h=.01)
        counts["background_rhs"]+=bb.nfev
        newton.append(weak(bb,rho))
    result["cowling"]=cow;result["newtonian"]=newton
    result["checks"]["AC-G07-04"]=(max(v["relative"] for v in cow)<1e-12 and
        newton[1]["poisson"]<newton[0]["poisson"]/5 and newton[1]["euler"]<newton[0]["euler"]/5 and
        newton[1]["poisson"]<.001 and newton[1]["euler"]<.001 and abs(newton[1]["poisson_source"])>1e-4)
    # Vacuum handoff: two-state map must be invertible, even at the legacy H1 zero.
    vacuum=[]
    for ell in (2,3,4):
        o=op(b,ell);n=(ell-1)*(ell+2)/2
        for x in (1.,1.4,2.):
            omega=math.sqrt((n+1)*b.compactness/x**3)*C_KM/o.R
            mat=np.column_stack([o.surface_state_to_master(np.eye(2)[k],omega,x=x) for k in range(2)])
            det=np.linalg.det(mat);expected=-x**(2*ell+1)*(1-2*b.compactness/x)/(n+3*b.compactness/x)
            # From symbolic determinant: -x^(2l+1)*(x-2M)/(nx+3M)
            vacuum.append(dict(ell=ell,x=x,det=det,expected=expected,relative=float(abs(det/expected-1))))
    counts["auxiliary_probes"]+=len(vacuum);case()
    result["vacuum_master"]=vacuum
    assert max(x["relative"] for x in vacuum)<1e-12,vacuum
    check();result["checks"]={k:bool(v) for k,v in result["checks"].items()}
    result["summary"]=dict(max_tensor=max_tensor,max_pressure=max_pressure,max_euler=max_euler,max_match=max_match,
        max_cowling=max(v["relative"] for v in cow),max_pole_residual=max(v["tensor"]["tensor_relative"] for v in poles))
    result["usage"]=dict(counts=counts,total_counted=count(),seconds=time.monotonic()-start,
       scope="one column per LD RHS evaluation including center/probe/matrix; background RHS and counted tensor/auxiliary probes; precision and symbolic campaigns separately logged")
    (A/"finite_audit.json").write_text(json.dumps(finite(result),indent=2,allow_nan=False)+"\n")
    print("FINAL",result["checks"],result["summary"],result["usage"],flush=True)
    assert all(result["checks"].values()),result["checks"]

if __name__=="__main__":main()
