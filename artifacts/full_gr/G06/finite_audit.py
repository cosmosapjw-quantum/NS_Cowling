"""G06 direct polar/axial/zero-current finite audit, one worker.
Scientific campaign cap is checked before every IVP; no global kernel count.
"""
from pathlib import Path
from dataclasses import asdict
import math,json,os,time,sys,platform
import numpy as np
import scipy
import mpmath as mp
from compose_modes.background import BackgroundEOS,solve_background
from compose_modes.material import MaterialModel
from compose_modes.dipole import DipoleProblem,NativeDipoleKernel,DipoleError,C_KM
from compose_modes.zero_frequency import solve_stationary_axial,zero_frequency_sector,stationary_polar_profile
from compose_modes.operators import (Jet,NativeOperator,spherical_metric_jet,
    matter_perturbation_map,tensor_residual,orthonormal,KAPPA)

A=Path(__file__).parent; start=time.monotonic()
K=NativeDipoleKernel(os.environ["G06_NATIVE_KERNEL"])
K4=NativeOperator(os.environ["G04_NATIVE_KERNEL"])
counts=dict(background_rhs=0,polar_rhs=0,axial_rhs=0,stationary_and_tensor_probes=0,cases=0)
def remaining():return 200000-sum(v for k,v in counts.items() if k!="cases")
def check():
    assert remaining()>=0 and counts["cases"]<=64 and time.monotonic()-start<7200,counts

def jet_polar(metric,amps,first,second,w,theta):
    """Independent harmonic tensor jet from component amplitude derivatives."""
    h=np.zeros((4,4),complex);d=np.zeros((4,4,4),complex);dd=np.zeros((4,4,4,4),complex)
    sn=math.sin(theta);cs=math.cos(theta);s=-1j*w
    for k,(i,j) in enumerate(((0,0),(0,1),(1,1))):
        for l,m in {(i,j),(j,i)}:
            f,fr,frr=amps[k],first[k],second[k]
            h[l,m]=f*cs
            d[:,l,m]=[s*f*cs,fr*cs,-f*sn,0]
            dd[:,:,l,m]=[[s*s*f*cs,s*fr*cs,-s*f*sn,0],
               [s*fr*cs,frr*cs,-fr*sn,0],[-s*f*sn,-fr*sn,-f*cs,0],[0,0,0,0]]
    return Jet(h,d,dd)

def report_tensor(q,theta,h,du,de=0j,dp=0j):
    metric=spherical_metric_jet(q,theta);g=metric.value
    u=np.array([math.exp(-q.Phi),0.,0.,0.]); ul=g@u
    dl=h.value@u+g@du
    H=q.epsilon+q.pressure
    T=H*np.outer(ul,ul)+q.pressure*g
    dt=(de+dp)*np.outer(ul,ul)+H*(np.outer(dl,ul)+np.outer(ul,dl))+dp*g+q.pressure*h.value
    z=tensor_residual(metric,h,T,dt,native=K4)
    err=float(np.max(abs(orthonormal(z["delta_E"],g))))
    scale=max(float(np.max(abs(orthonormal(KAPPA*dt,g)))),1e-15)
    return dict(abs_orthonormal=err,relative=err/scale)

def polar_probe(problem,w,r,y,theta=1.1):
    b=problem.background;q=b.state_at_radius(float(r))
    dy,z=problem.bulk(q,w,y)
    dr=problem.R*2e-6
    qp=b.state_at_radius(float(r+dr));qm=b.state_at_radius(float(r-dr))
    yp,zp=problem.bulk(qp,w,y+dr*dy);ym,zm=problem.bulk(qm,w,y-dr*dy)
    ddy=(yp-ym)/(2*dr);vprime=(zp["v"]-zm["v"])/(2*dr)
    bpp=(zp["bp"]-zm["bp"])/(2*dr)
    met=spherical_metric_jet(q,theta)
    g=met.value; dg=met.first[1];ddg=met.second[1,1]
    s=-1j*w
    aa,cc,U=y;ap,cp,Up=dy;app,cpp,_=ddy
    h=jet_polar(met,[g[0,0]*aa,s*z["b"],g[1,1]*cc],
       [dg[0,0]*aa+g[0,0]*ap,s*z["bp"],dg[1,1]*cc+g[1,1]*cp],
       [ddg[0,0]*aa+2*dg[0,0]*ap+g[0,0]*app,s*bpp,ddg[1,1]*cc+2*dg[1,1]*cp+g[1,1]*cpp],w,theta)
    sn,cs=math.sin(theta),math.cos(theta)
    xi=np.array([0.,z["u"]*cs,-z["v"]/r*sn,0.],complex)
    dx=np.zeros((4,4),complex); dx[0]=s*xi
    dx[1,1]=Up*problem.R*cs;dx[1,2]=-(vprime/r-z["v"]/r**2)*sn
    dx[2,1]=-z["u"]*sn;dx[2,2]=-z["v"]/r*cs
    uu=np.array([math.exp(-q.Phi),0.,0.,0.]);duu=np.zeros((4,4));duu[1,0]=-q.dPhi_dr*uu[0]
    mapped=matter_perturbation_map(met,h,uu,duu,q.n,q.epsilon,q.pressure,
        (q.epsilon+q.pressure)*problem.chi(q),[0.,q.dn_dr,0.,0.],[0.,q.de_dr,0.,0.],
        [0.,q.dP_dr,0.,0.],xi,dx)
    result=report_tensor(q,theta,h,mapped["delta_u"],mapped["delta_epsilon"],mapped["delta_pressure"])
    result.update(closure_pressure_error=float(abs(mapped["delta_pressure"]-z["dp"]*cs)),
      closure_energy_error=float(abs(mapped["delta_epsilon"]-z["de"]*cs)),
      normalization=float(abs(mapped["normalization_residual"])))
    return result

def axial_probe(b,row,theta=1.1):
    R=b.radius_km;r=row["x"]*R;q=b.state_at_radius(float(r))
    x=row["x"];om=row["Omega"];f=row["drag"];fr=row["drag_x"]/R
    frr=K.axial_rhs(x,R,math.exp(2*q.Lambda),q.epsilon+q.pressure,R*(q.dPhi_dr+q.dLambda_dr),om,f,row["drag_x"])[1]/R**2
    # h_tphi = -r^2 f sin^2 theta; independent metric jet.
    h=np.zeros((4,4));d=np.zeros((4,4,4));dd=np.zeros((4,4,4,4))
    sn,cs=math.sin(theta),math.cos(theta)
    a=-r*r*f;ap=-2*r*f-r*r*fr;app=-2*f-4*r*fr-r*r*frr
    for i,j in ((0,3),(3,0)):
        h[i,j]=a*sn*sn;d[1,i,j]=ap*sn*sn;d[2,i,j]=2*a*sn*cs
        dd[1,1,i,j]=app*sn*sn;dd[1,2,i,j]=dd[2,1,i,j]=2*ap*sn*cs
        dd[2,2,i,j]=2*a*(cs*cs-sn*sn)
    return report_tensor(q,theta,Jet(h,d,dd),np.array([0.,0.,0.,math.exp(-q.Phi)*om]))

def stationary_polar_probe(b,r,coef,theta=1.1):
    q=b.state_at_radius(float(r));z=stationary_polar_profile(b,"equilibrated",r,coef)
    dr=b.radius_km*2e-6
    zp=stationary_polar_profile(b,"equilibrated",r+dr,coef)
    zm=stationary_polar_profile(b,"equilibrated",r-dr,coef)
    bpp=(zp["h_tr_prime"]-zm["h_tr_prime"])/(2*dr)
    met=spherical_metric_jet(q,theta)
    h=jet_polar(met,[0.,z["h_tr"],0.],[0.,z["h_tr_prime"],0.],[0.,bpp,0.],0.,theta)
    du=np.array([0.,z["u"]*math.cos(theta),-z["v"]/r*math.sin(theta),0.])*math.exp(-q.Phi)
    out=report_tensor(q,theta,h,du)
    uprime=(zp["u"]-zm["u"])/(2*dr)
    out["baryon_divergence_residual"]=float(abs(uprime+(2/r+q.dLambda_dr+q.dn_dr/q.n)*z["u"]-2*z["v"]/r))
    out.update(z)
    return out

def harmonic_audit():
    # m=0 unnormalized P_l(cos theta). Tensor STF diagonal components
    # T_tt=Y''+l(l+1)Y/2; T_pp/sin^2= cot(theta)Y'+l(l+1)Y/2.
    # Odd STF is the rotated even tensor, same norm.
    x,w=np.polynomial.legendre.leggauss(48)
    norm={}
    for ell in (1,2):
        Y=x if ell==1 else (3*x*x-1)/2
        d=-np.sqrt(1-x*x)*(1 if ell==1 else 3*x)
        dd=-x if ell==1 else 3*(1-2*x*x)
        t=dd+ell*(ell+1)*Y/2
        p=x/np.sqrt(1-x*x)*d+ell*(ell+1)*Y/2
        norm[str(ell)]=float(2*math.pi*np.dot(w,t*t+p*p))
    return norm

def main():
    b=solve_background(BackgroundEOS.from_material(MaterialModel.analytic(quartic_mev=0.),
         completion="declared_analytic_to_zero"),central_h=.15,max_step_h=.01)
    counts["background_rhs"]+=b.nfev;counts["cases"]+=1;check()
    results=dict(schema="ns_cowling.full_gr.G06.audit.v1",background=b.summary(),native_sha256=K.sha256,
       g04_native_sha256=K4.sha256,versions=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,mpmath=mp.__version__,platform=platform.platform()),roots=[],checks={})
    def solve(br,closure="equilibrated",**kw):
        p=DipoleProblem(b,closure,native=K)
        controls=dict(center_fraction=.002,surface_fraction=1e-4,rtol=1e-8)
        controls.update(kw)
        m=p.solve(br,max_evaluations=remaining()-5000,profile_points=41,**controls)
        counts["polar_rhs"]+=p.evaluations;counts["cases"]+=1;check()
        print("root",closure,br,m.frequency_khz,m.match_residual,p.evaluations,flush=True)
        return p,m
    for br in ((1.74,1.75),(2.98,3.),(4.14,4.15)):
        p,m=solve(br);w=m.omega/C_KM
        probes=[]
        for row in m.profile[5:-5:5]:
            probes.append(polar_probe(p,w,row["r"],np.array([row["a"],row["c"],row["U"]])))
            counts["stationary_and_tensor_probes"]+=3
        assert max(x["relative"] for x in probes)<5e-5,probes
        assert max(x["closure_pressure_error"] for x in probes)<1e-12
        results["roots"].append(dict(mode=asdict(m),direct_tensor=probes))
    # First root: independent endpoint and integration-tolerance ladders.
    refs={}
    for label,kw in [
        ("coarse_center",dict(center_fraction=.004)),
        ("fine_center",dict(center_fraction=.001)),
        ("coarse_surface",dict(surface_fraction=2e-4)),
        ("fine_surface",dict(surface_fraction=5e-5)),
        ("loose_rtol",dict(rtol=1e-7)),
        ("tight_rtol",dict(rtol=3e-9)),
        ("gauge_mix",dict(gauge_mix=.25)),
        ("match_shift",dict(match_fraction=.6))]:
        _,m=solve((1.74,1.75),**kw)
        refs[label]=dict(frequency_khz=m.frequency_khz,match=m.match_residual,
             central_U=m.profile[0]["U"],surface_a=m.profile[-1]["a"],surface_c=m.profile[-1]["c"],
             surface_D=m.profile[-1]["D"],endpoint_controls=m.endpoint_controls)
    base=results["roots"][0]["mode"]["frequency_khz"]
    results["refinement"]=refs
    results["max_refinement_delta_khz"]=max(abs(x["frequency_khz"]-base) for x in refs.values())
    # A pure residual translation and nonzero invariant internal state.
    p=DipoleProblem(b,"equilibrated",native=K);w=base*2*math.pi*1000/C_KM
    gauges=[]
    for x in (.1,.25,.5,.8,.9):
        q=b.state_at_radius(x*b.radius_km);g=p.gauge_vector(q,w);dy,z=p.bulk(q,w,g)
        dr=b.radius_km*2e-6
        fd=(p.gauge_vector(b.state_at_radius(q.r_km+dr),w)-p.gauge_vector(b.state_at_radius(q.r_km-dr),w))/(2*dr)
        rhs=fd-(math.exp(2*q.Lambda)-1)/q.r_km*g
        probes=polar_probe(p,w,q.r_km,g)
        gauges.append(dict(x=x,quotient=float(np.linalg.norm(p.project_gauge_subspace(q,w,g))),
           gauge_rhs_error=float(np.max(abs(rhs-dy))),tensor=probes,DeltaP=abs(z["D"])))
        counts["stationary_and_tensor_probes"]+=5
    results["pure_translation"]=gauges
    results["harmonic_STF_norm"]=harmonic_audit()
    results["checks"]["AC-G06-01"]=all(x["quotient"]<1e-12 and x["gauge_rhs_error"]<1e-6 and x["tensor"]["relative"]<1e-5 for x in gauges) and all(max(np.linalg.norm(x["gauge_quotient"]) for x in c["mode"]["profile"])>.01 and c["mode"]["match_residual"]<1e-6 for c in results["roots"]) and abs(refs["gauge_mix"]["frequency_khz"]-base)<1e-6
    results["checks"]["AC-G06-02"]=all(abs(c["mode"]["profile"][0]["U"]-c["mode"]["profile"][0]["v"])<1e-4 for c in results["roots"]) and abs(results["roots"][0]["mode"]["profile"][0]["U"])>.01 and results["max_refinement_delta_khz"]<2e-5 and not p.center_regularity(1.,-.5)
    # Frame dragging for uniform and differential stationary flows.
    axial=[]
    for coef in ([1e-5],[1e-5,3e-6],[1e-5,-2e-5]):
        modes=[]
        for mesh in (24,48,96):
            a=solve_stationary_axial(b,coef,mesh=mesh,native=K)
            counts["axial_rhs"]+=a.evaluations;counts["cases"]+=1;check()
            probes=[axial_probe(b,row) for row in a.profile[mesh//4:-mesh//4:mesh//4]]
            counts["stationary_and_tensor_probes"]+=len(probes)
            modes.append(dict(mesh=mesh,solution=asdict(a),direct_tensor=probes))
        axial.append(dict(coefficients=coef,refinement=modes))
    results["stationary_axial"]=axial
    results["checks"]["AC-G06-03"]=results["harmonic_STF_norm"]["1"]<1e-24 and results["harmonic_STF_norm"]["2"]>1 and all(
        all(abs(c["solution"]["surface_residual"])<1e-10 and abs(c["solution"]["angular_momentum"]-c["solution"]["angular_momentum_integral"])<1e-7*max(abs(c["solution"]["angular_momentum"]),1e-3) and max(z["relative"] for z in c["direct_tensor"])<1e-7 and c["solution"]["omega"]==0 and c["solution"]["news_flux"]==0 for c in a["refinement"])
        and abs(a["refinement"][-1]["solution"]["angular_momentum"]-a["refinement"][0]["solution"]["angular_momentum"])<1e-6*max(abs(a["refinement"][-1]["solution"]["angular_momentum"]),1e-3)
        for a in axial)
    # Local sampled buoyancy ranks plus actual finite-basis polar stationary currents.
    ranks=[];samples=[]
    for n in (16,32,64):
        for cl in ("equilibrated","frozen"):
            for tol in (1e-8,1e-10,1e-12):
                z=zero_frequency_sector(b,cl,mesh=n,tolerance=tol)
                ranks.append(dict(mesh=n,closure=cl,tol=tol,sector=asdict(z)))
            q=z.constraints["sampled_discriminant"]
            x=np.linspace(.01,.99,n)
            mat=np.asarray(q)[:,None]*((1-x*x)**2)[:,None]*np.array([x**(2*i) for i in range(3)]).T
            vals=np.linalg.svd(mat,compute_uv=False)
            hp={}
            for digits in (40,80):
                with mp.workdps(digits):
                    m=mp.matrix(mat.tolist());v=mp.svd(m,compute_uv=False)
                    hp[str(digits)]=[mp.nstr(v[i],digits-5) for i in range(3)]
            samples.append(dict(mesh=n,closure=cl,finite_basis_singular_values=vals.tolist(),mp_fixed_matrix=hp))
            counts["stationary_and_tensor_probes"]+=4*n
    polar=[]
    for i in range(3):
        c=[0.]*(i+1);c[i]=1e-5
        polar.append(dict(coefficients=c,probes=[stationary_polar_probe(b,float(x*b.radius_km),c) for x in (.1,.3,.5,.7,.9)]))
        counts["stationary_and_tensor_probes"]+=15
    rejected=False
    try:stationary_polar_profile(b,"frozen",b.radius_km*.5,[1e-5])
    except DipoleError as exc:rejected="BUOYANCY" in str(exc)
    results["stationary_polar"]=polar;results["zero_frequency_ranks"]=ranks;results["finite_basis_ranks"]=samples
    results["checks"]["AC-G06-04"]=all(x["sector"]["physical_degeneracy"]=="UNRESOLVED_NULLSPACE" and not x["sector"]["finite_frequency_root"] and x["sector"]["polar_current_allowed"]==(x["closure"]=="equilibrated") for x in ranks) and rejected and all(max(abs(z["advection_constraint"]) for z in c["probes"])<1e-12 and max(z["baryon_divergence_residual"] for z in c["probes"])<1e-10 and max(z["relative"] for z in c["probes"])<1e-5 for c in polar) and all((max(x["finite_basis_singular_values"])<1e-10 if x["closure"]=="equilibrated" else min(x["finite_basis_singular_values"])>1e-10) for x in samples)
    check()
    results["checks"]={k:bool(v) for k,v in results["checks"].items()}
    results["usage"]=dict(counts=counts,remaining=remaining(),seconds=time.monotonic()-start,scope="actual audited RHS and counted probes; exploratory runs outside final campaign")
    (A/"finite_audit.json").write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")
    print("FINAL",results["checks"],results["usage"],"max delta kHz",results["max_refinement_delta_khz"],flush=True)
    assert all(results["checks"].values()),results["checks"]
if __name__=="__main__":main()
