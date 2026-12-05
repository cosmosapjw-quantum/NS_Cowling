"""Independent diagnostics of the actual G22 source packets.
Mass-unit coordinates; finite numerical checks, not full-domain certification.
No new 2D solver jobs. Quadrature in source compact radial cells uses
Gauss nodes, with matter integrated on the fitted surface separately.
"""
import json,math,sys,os,time
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from compose_modes.background_adapters import EquilibriumAdapter,sha
from compose_modes.background import solve_background
from compose_modes.rotating_modes import RestMassPolytrope
from compose_modes.slow_rotation import SlowRotationBackground,NativeRotationKernel,C_KM

def nodes(n,a=0,b=1):
    x,w=leggauss(n);return a+(b-a)*(x+1)/2,w*(b-a)/2
def rel(x,y):
    return abs(x-y)/max(abs(y),1e-30)

def volume(b,n):
    x,wx=nodes(n);mu,wm=nodes(n);r=x[:,None]*b.surface(mu)[None,:]
    s=r/(r+b.re);mu=np.broadcast_to(mu,r.shape)
    rho,g,a,om=b.potentials(s,mu)
    H=b.matter(s,mu);v=H["v"];p=H["p"];e=H["e"];rho0=H["rho0"]
    N=np.exp((g+rho)/2);B=np.exp((g-rho)/2)
    f=B*r*np.sqrt(1-mu**2);lor2=1/(1-v*v);j=(e+p)*lor2*v*f
    dw=4*math.pi*np.exp(2*a)*B*r*r*b.surface(mu)*wx[:,None]*wm[None,:]
    return dict(M=float(np.sum(dw*(N*((e+p)*lor2*(1+v*v)+2*p)+2*om*j))),
                J=float(np.sum(dw*j)),Mb=float(np.sum(dw*rho0*np.sqrt(lor2))))

def charges(b):
    mu,w=nodes(80);out=[]
    for fac in (2,4,8,16,32,64):
        r=fac*b.re;s=r/(r+b.re)
        rho,g,a,om=b.potentials(s,mu);rs,gs,aas,ws=b.potentials(s,mu,ds=1)
        dr=(1-s)**2/b.re
        nu=(rho+g)/2;be=(g-rho)/2
        N=np.exp(nu);B=np.exp(be);N_r=N*(rs+gs)*dr/2
        K=-B**2*r*r*(1-mu**2)*ws*dr/(2*N)
        M=float(np.dot(w,B*r*r*(N_r+om*K)))
        J=float(.5*np.dot(w,B*r*r*K))
        # ADM flux in asymptotically Cartesian isotropic coordinates.
        ar=np.exp(2*a);br=B*B
        adm=float(r*r/4*np.dot(w,-(2*ar*aas+br*(gs-rs))*dr-(br-ar)/r))
        out.append(dict(r_over_re=fac,Komar_M=M,Komar_J=J,ADM_finite_sphere=adm))
    x=np.array([1/v["r_over_re"] for v in out[-4:]])
    y=np.array([v["ADM_finite_sphere"] for v in out[-4:]])
    a=float(np.polynomial.polynomial.polyfit(x,y,2)[0])
    return dict(shells=out,ADM_extrapolated=a)

def quadrupole(b):
    mu,w=nodes(80);P2=(3*mu**2-1)/2;M=b.manifest["globals"]["M"]
    a=[]
    # Use original radial grid points for far-field fit; cubic interpolation
    # in s near the compactification endpoint can be ill conditioned.
    for lo,hi in [(8,20),(16,40),(32,100),(50,200)]:
        rr=b.radius(b.s);sel=(rr/b.re>=lo)&(rr/b.re<=hi)
        if sel.sum()<3:continue
        r=rr[sel];s=b.s[sel];m=np.broadcast_to(mu,(len(s),len(mu)))
        rho,g,_,_=b.potentials(np.broadcast_to(s[:,None],m.shape),m)
        # B0 is leading monopole of B=exp(gamma); angular avg equivalently
        # extracts leading coefficient, all higher terms decay.
        B0=(np.expm1(g)@w)*r*r
        q=.5*5*((rho-rho[:,0,None])@(w*P2))*r**3
        xx=b.re/r
        bf=float(np.polynomial.polynomial.polyfit(xx,B0,1)[0]/M**2)
        qf=float(np.polynomial.polynomial.polyfit(xx,q,1)[0])
        raw=b.manifest["globals"]["Qraw"]
        a.append(dict(shell_range=[lo,hi],samples=len(r),b=bf,Qraw_fit=qf,
            Q_GH_oblate_fit=qf+4/3*(.25+bf)*M**3,
            Q_GH_oblate_source=None if raw is None else raw+4/3*(.25+bf)*M**3))
    return a

def virial(b,n):
    # Direct continuum GRV2 and GRV3 source integrals (RNS v1.1d
    # convention), with independent Gauss angular/cell quadrature.
    # No integration beyond source outer boundary.
    x,wx=nodes(n);t,wt=nodes(96,0,math.pi/2)
    a=b.s[:-1];z=b.s[1:];ss=(a[:,None]+(z-a)[:,None]*x).ravel()
    ws=((z-a)[:,None]*wx).ravel()
    s,th=np.meshgrid(ss,t,indexing="ij");mu=np.cos(th);sin=np.sin(th)
    weights=ws[:,None]*wt[None,:]
    rho,g,A,o=b.potentials(s,mu);rs,gs,As,os=b.potentials(s,mu,ds=1);rm,gm,Am,om=b.potentials(s,mu,dm=1)
    H=b.matter(s,mu);p=H["p"];e=H["e"];v2=H["v"]**2
    r=b.radius(s);u=s*(1-s);v=sin*sin;D=(e+p)*v2/(1-v2)
    grad=(u*os)**2+v*om**2
    I2a=8*math.pi*b.re*b.re*s/(1-s)**3*np.exp(2*A)*(p+D)
    I2b=(u/4)*(gs+rs)**2+v/u*(gm+rm)**2-.75*b.re*b.re*s/(1-s)**3*v*np.exp(-2*rho)*grad
    # GRV3, dmu=sin(theta)dtheta; note factor 8pi convention.
    I3a=8*math.pi*(3*p+D)*np.exp(2*A+(g-rho)/2)*b.re**3*s*s/(1-s)**4
    T=np.exp(2*A-g+rho)
    I3b=.5*((u*(gs+rs))**2+v*(gm+rm)**2-As*(u*u*(gs-rs)+2*u)
        +Am*(v*(-gm+rm)+2*mu)+2*T*(u*As-mu*Am)
        +.5*(1-T)*(u*(gs-rs)-mu*(gm-rm))
        -1.5*np.exp(-2*rho)*r*r*v*grad)*np.exp((g-rho)/2)*b.re/(1-s)**2
    vals=[float(np.sum(weights*i)) for i in (I2a,I2b)]
    vals+= [float(np.sum(weights*sin*i)) for i in (I3a,I3b)]
    return dict(GRV2=abs(1-vals[0]/vals[1]),GRV3=abs(1-vals[2]/vals[3]),integrals=vals,n_radial_per_cell=n,n_theta=96)

def einstein(b,x,theta,h):
    # Dimensionless (ct/re, rbar/re,theta,phi). Independently differentiate
    # metric, not residual of solver iteration. Avoid surface and coordinate axes.
    cache={};D=np.diag([1.,1.,1/b.re,1/b.re])
    def metric(i,j):
        key=i,j
        if key not in cache:cache[key]=D@b.metric_mass_units((x+i*h)*b.re,theta+j*h)@D
        return cache[key]
    g=metric(0,0);gi=np.linalg.inv(g);dg=np.zeros((4,4,4));ddg=np.zeros((4,4,4,4))
    w={-2:1/12,-1:-2/3,1:2/3,2:-1/12};v={-2:-1/12,-1:4/3,0:-2.5,1:4/3,2:-1/12}
    for axis in (1,2):
        def at(i):return metric(i,0) if axis==1 else metric(0,i)
        dg[axis]=sum(c*at(i) for i,c in w.items())/h
        ddg[axis,axis]=sum(c*at(i) for i,c in v.items())/h**2
    ddg[1,2]=ddg[2,1]=sum(c*d*metric(i,j) for i,c in w.items() for j,d in w.items())/h**2
    B=np.empty((4,4,4));dB=np.empty((4,4,4,4))
    for a in range(4):
        for i in range(4):
            for j in range(4):
                B[a,i,j]=dg[i,a,j]+dg[j,a,i]-dg[a,i,j]
                dB[:,a,i,j]=ddg[:,i,a,j]+ddg[:,j,a,i]-ddg[:,a,i,j]
    G=.5*np.einsum("ad,dbc->abc",gi,B);dgi=-np.einsum("ab,kbc,cd->kad",gi,dg,gi)
    dG=.5*(np.einsum("kad,dbc->kabc",dgi,B)+np.einsum("ad,kdbc->kabc",gi,dB))
    Ric=np.empty((4,4))
    for i in range(4):
        for j in range(4):
            Ric[i,j]=sum(dG[k,k,i,j]-dG[j,k,i,k]+sum(G[k,k,l]*G[l,i,j]-G[k,j,l]*G[l,i,k] for l in range(4)) for k in range(4))
    Einstein=Ric-.5*g*np.einsum("ab,ab",gi,Ric)
    M=b.matter(x/(1+x),math.cos(theta))
    if M["inside"]:
        u=np.array([1.,0.,0.,float(M["Omega"]*b.re)]);uc=g@u/math.sqrt(-u@g@u)
        T=b.re**2*((M["e"]+M["p"])*np.outer(uc,uc)+M["p"]*g)
    else:T=np.zeros((4,4))
    return gi@(Einstein-8*math.pi*T)

def diagnostics(b):
    G=b.manifest["globals"];v0=volume(b,32);v1=volume(b,64);v=virial(b,2);v2=virial(b,4)
    surf=b.surface_diagnostics()
    pts=[(.3,.7),(.5,1.1),(1.5,.7),(2.,1.2)]
    R=[]
    for x,t in pts:
        M=einstein(b,x,t,.004);N=einstein(b,x,t,.002)
        R.append(dict(x=x,theta=t,coarse=float(np.linalg.norm(M)),fine=float(np.linalg.norm(N)),step_delta=float(np.linalg.norm(M-N))))
    return dict(globals=dict(G),raw=b.raw,surface=surf,surface_shape=b.surface_r.tolist(),surface_mu=b.surface_mu.tolist(),volume_32=v0,volume_64=v1,volume_rel={k:(0. if G[k]==0 and v1[k]==0 else rel(v1[k],G[k])) for k in v1},volume_quad_rel={k:(0. if v0[k]==v1[k]==0 else rel(v0[k],v1[k])) for k in v1},charges=charges(b),quadrupole=quadrupole(b),virial2=v,virial4=v2,
        Einstein_samples=R,Einstein_max=max(a["fine"] for a in R),metric_interpolation_scope="cubic source-potential interpolant, fixed off-axis interior/exterior samples; not native global PDE residual",
        Omega_over_K=float((G["Omega_e"] if b.law!="uniform" else b.Oc)/G["OmegaK"]),source_manifest=dict(model_id=b.manifest["model_id"],packet_sha256=b.manifest["packet_sha256"]))

def main():
    start=time.monotonic();P=Path(sys.argv[1]);A=Path("artifacts/full_gr/G22");matrix=json.loads(Path("specs/full_gr/axisymmetric_equilibrium_matrix.json").read_text())
    out=dict(schema="ns_cowling.full_gr.G22.finite_audit.v1",matrix_sha256=sha("specs/full_gr/axisymmetric_equilibrium_matrix.json"),cases={},source_scope="actual external equilibria; common KEH lineage; independent quadrature and finite tensor residual")
    for job in matrix["jobs"]:
        id=job["id"]
        try:
            b=EquilibriumAdapter.load(P/(id+".json"));d=diagnostics(b);out["cases"][id]=d
            print(id,"first",d["raw"]["first_integral_abs"],"law",d["raw"]["law_rel"],"M/J",d["volume_rel"],"virials",d["virial4"]["GRV2"],d["virial4"]["GRV3"],"E",d["Einstein_max"],flush=True)
        except Exception as exc:
            out["cases"][id]=dict(error=type(exc).__name__+": "+str(exc));print(id,"FAIL",str(exc),flush=True)
    b=EquilibriumAdapter.load(P/"id_BU0_401.json")
    L=b.L;T=solve_background(RestMassPolytrope(b.K*L**2),central_h=b.hc,rtol=2e-12,atol=1e-13,max_step_h=.001)
    m0=T.mass_geom_km/L;R0=T.radius_km/L
    C=SlowRotationBackground.solve(T,rtol=2e-11,step=.015,native=NativeRotationKernel(os.environ["G20_NATIVE_KERNEL"]))
    profile=[]
    for x in (0.,.1,.3,.5,.7,.9,1.1,1.5,2,4):
        r=x*b.re;s=r/(r+b.re);rho,g,a,o=map(float,b.potentials(s,.5));be=(g-rho)/2
        rA=r*math.exp(be);q=T.state_at_radius(rA*L)
        rs,gs,_,_=map(float,b.potentials(s,.5,ds=1));beta_r=(gs-rs)/2*(1-s)**2/b.re
        metric=dict(nu=(rho+g)/2,nu_ref=q.Phi,alpha_minus_beta=a-be,radial_factor=1+r*beta_r,radial_factor_ref=math.exp(-q.Lambda))
        profile.append(dict(x=x,r_areal=rA,metric=metric,error=max(abs(metric["nu"]-q.Phi),abs(a-be),abs(metric["radial_factor"]-metric["radial_factor_ref"]))))
    out["TOV"]=dict(M=m0,R=R0,identity=T.identity,M_rel=rel(b.manifest["globals"]["M"],m0),R_rel=rel(b.manifest["globals"]["Re"],R0),profile=profile,max_metric_abs=max(p["error"] for p in profile))
    slow=[]
    for id in ("rns_slow1_401","rns_slow2_401"):
        d=out["cases"][id];G=d["globals"];Q=d["quadrupole"];spin=C.at_spin(float(G["Omega"]*C_KM/L),rotation_tolerance=.002)
        hQ=spin.Q_oblate_geom_km3/L**3
        hs=spin.surface
        predicted=dict(M=spin.mass_geom_km/L,J=spin.J_geom_km2/L**2,Q=hQ,Re=hs["equatorial_circumference_radius_km"]/L,Rmer=hs["meridional_circumference_radius_km"]/L)
        qset=[a["Q_GH_oblate_source"] for a in Q]
        # fixed middle fit; report fit spread, not a selected closest value.
        q=qset[1]
        ref=dict(M=G["M"],J=G["J"],Q=q,Re=d["surface"]["Re_circ"],Rmer=d["surface"]["Rmer_circ"])
        slow.append(dict(id=id,spin_Hz=G["Omega"]*C_KM/L/(2*math.pi),eta=spin.eta,heuristic=spin.error_budget["truncation"],Hartle=predicted,reference=ref,
            relative={k:rel(predicted[k],ref[k]) for k in predicted},
            delta_M_relative=rel(predicted["M"]-m0,ref["M"]-m0),Q_shell_spread=max(qset)-min(qset),Qraw=G["Qraw"],Q_shell_values=qset))
    out["slow"]=slow
    out["grid_refinement"]={}
    for name in ("BU0","BU4","BU8","Bdiff"):
        ds=[out["cases"][f"id_{name}_{n}"] for n in (101,201,401)];d=ds[-1]
        def delta(a,b):return {k:(0. if a["globals"][k]==b["globals"][k]==0 else rel(a["globals"][k],b["globals"][k])) for k in ("M","Mb","J","Re","re")}
        out["grid_refinement"][name]=dict(coarse_to_mid=delta(ds[0],ds[1]),mid_to_fine=delta(ds[1],d),
            surface_coarse_mid=float(np.max(abs(np.array(ds[0]["surface_shape"])-ds[1]["surface_shape"]))/d["globals"]["re"]),
            surface_mid_fine=float(np.max(abs(np.array(ds[1]["surface_shape"])-d["surface_shape"]))/d["globals"]["re"]),
            Einstein_max=[r["Einstein_max"] for r in ds],GRV2=[r["virial4"]["GRV2"] for r in ds],GRV3=[r["virial4"]["GRV3"] for r in ds])
    a=out["cases"]["id_BU8_401"];z=out["cases"]["rns_BU8_401"];q=out["cases"]["rns_BU8_outer_401"]
    def cross(a,z):
        return {**{k:rel(a["globals"][k],z["globals"][k]) for k in ("M","J","Mb","Re","re","Omega")},**{k:rel(a["surface"][k],z["surface"][k]) for k in ("rp_coordinate","Rmer_circ")}}
    out["cross_code"]=cross(a,z);out["outer_change"]=cross(q,z)
    out["usage"]=dict(two_D_jobs=18,reference_jobs=16,pilots=2,diagnostic_wall_seconds=time.monotonic()-start)
    (A/"finite_audit.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("TOV",out["TOV"]["M_rel"],out["TOV"]["R_rel"],out["TOV"]["max_metric_abs"],"slow",slow)
    print("REFINE",out["grid_refinement"],"CROSS",out["cross_code"],"OUTER",out["outer_change"],flush=True)
if __name__=="__main__":main()
