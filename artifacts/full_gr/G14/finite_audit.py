"""Fixed G14 comparison campaign; no broad spectral sweep."""
import json,os,math,time,hashlib
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from compose_modes.background import BackgroundEOS,solve_background
from compose_modes.material import MaterialModel
from compose_modes.radial import KRPolytrope,RadialProblem,NativeRadialKernel
from compose_modes.dipole import DipoleProblem,NativeDipoleKernel
from compose_modes.interfaces import LayeredPolar,InterfaceLaw,NativeJunctionKernel
from compose_modes.polar import PolarOperator,NativePolarKernel
from compose_modes.axial import AxialOperator,NativeAxialKernel
from compose_modes.exterior import ExteriorProblem,NativeExteriorKernel
from compose_modes.lowfreq import AllVPolarMatching,NativeLowFrequencyKernel
from compose_modes.spectrum import StellarMatching,NativeMatchingKernel,SpectralWindow
from compose_modes.benchmark import BenchmarkCase,ReferenceResult,compare_benchmark,digest
from reference.fullgr.oracles import *
from dataclasses import asdict
ROOT=Path('.'); AOUT=ROOT/'artifacts/full_gr/G14'
B=Path.home()/'ns_cowling_wt/backups/full-gr-general-modes-v1-20261201'
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
mf=ROOT/'benchmarks/fullgr/benchmark_matrix.json'
assert sha(mf)=='7798bb1cf5aa3ecbbf6043b06dbd91cf2bf390a4146131b6e63b485f218738e7'
spec=json.loads(mf.read_text()); lock=ROOT/'benchmarks/fullgr/source_lock.json'
assert sha(lock)==spec['source_lock_sha256']
sources=json.loads(lock.read_text())['sources']
for key,s in sources.items():
    if 'sha256' in s:
        assert sha(Path(os.environ.get('G14_SOURCE_DIR',str(Path.home()/'ns_cowling_wt/backups/full-gr-general-modes-v1-20261201/G14_source_bytes')))/(key+'.pdf'))==s['sha256']
refcode=sha('reference/fullgr/oracles.py')
nativepaths={
 'radial':'G06_a9127363/native/libgr_radial.so',
 'dipole':'G06_a9127363/native/libgr_dipole.so',
 'polar':'G07_0755f4dc/native/libgr_polar.so',
 'axial':'G08_b58fb104/native/libgr_axial.so',
 'junction':'G09_31e0c42d/native/libgr_junctions.so',
 'exterior':'G10_75e39ec2/native/libgr_exterior.so',
 'matching':'G11_3b53eb87/native/libgr_matching.so',
 'low':'G12_01e0f91e/native/libgr_lowfreq.so'}
hashes={k:sha(B/v) for k,v in nativepaths.items()}
rn,dn,pn,an,jn,en,mn,ln=[cls(B/nativepaths[k]) for k,cls in zip(nativepaths,[NativeRadialKernel,NativeDipoleKernel,NativePolarKernel,NativeAxialKernel,NativeJunctionKernel,NativeExteriorKernel,NativeMatchingKernel,NativeLowFrequencyKernel])]
count=Counter();usage=dict(background_rhs=0,production=0,reference=count.n,FE_quadrature=0,cases=0)
def check():
    usage['reference']=count.n
    assert usage['cases']<=64 and sum(v for k,v in usage.items() if k!='cases')<=200000,usage
def bg(e,h,**kw):
    b=solve_background(e,central_h=h,**kw);usage['background_rhs']+=b.nfev;check();return b
def compare(inp,kind,unit,ca,re,referr,src,tol,prodmethod,refmethod,proddigest,cerr=None):
    identity=digest(inp);d=sources[src].get('sha256') or digest(sources[src])
    c=BenchmarkCase(sources[src]['version'],identity,kind,tol,d)
    a=ReferenceResult(prodmethod,proddigest,d,identity,kind,unit,tuple(map(float,ca)),tuple(map(float,cerr if cerr is not None else [0]*len(ca))))
    b=ReferenceResult(refmethod,refcode,d,identity,kind,unit,tuple(map(float,re)),tuple(map(float,referr)))
    return dict(case=asdict(c),candidate=asdict(a),reference=asdict(b),input=inp,
        candidate_error_scope="local root-correction estimate" if cerr is not None else "not independently estimated; zero placeholders, NOT error bounds",
        source_scope="published numerical table" if kind=="signed_lambda" else "formulation/naming only; local model is NOT the published stellar model",**compare_benchmark(c,a,b))
def save(o):
    (AOUT/'finite_audit.json').write_text(json.dumps(o,indent=2,allow_nan=False,default=lambda x:x.tolist() if isinstance(x,np.ndarray) else [x.real,x.imag] if isinstance(x,complex) else float(x))+'\n')
def chord(f,k,h,steps=1):
    z=f(k);s=(f(k+h)-z)/h
    if abs(s)==0 or not np.isfinite(s):raise ValueError('singular root slope')
    for _ in range(steps):k-=z/s;z=f(k)
    return k,abs(z/s)
def freqvals(l,R):
    return [math.sqrt(v)*C_KM/R/(2*math.pi*1000) if v>0 else None for v in l]
out=dict(schema='fullgr.G14.finite_audit.v1',manifest_sha256=sha(mf),source_lock_sha256=sha(lock),source_digest_scope='PDF bytes when available, otherwise source record only',native_hashes=hashes,radial=[],spectral=[],interfaces=[],blocked=spec['blocked'],usage=usage)
t0=time.monotonic()
weak=IndependentKR(100,1,.001,count)
out['weak_field']=dict(R_km=weak.R,expected=math.sqrt(50*math.pi),compactness=weak.M/weak.R,relative_error=abs(weak.R/math.sqrt(50*math.pi)-1))
usage['cases']+=1
for i,r in enumerate(spec['radial']):
    usage['cases']+=1;K,n,rho=r['K'],r['n'],r['rho_1e15_g_cm3']
    ref=IndependentKR(K,n,rho,count)
    rr=[ref.ritz(N,192) for N in (8,16,24)]
    lam=rr[-1][0];fr=freqvals(lam,ref.R)
    Msol=ref.M/(1.3271244e20/299792458**2/1000)
    tau=1000*ref.R/(C_KM*math.sqrt(-lam[0])) if lam[0]<0 else None
    pub=spec['published_tolerance']
    err=[abs(a-b) for a,b in zip(fr,r['f_khz']) if b is not None and a is not None]
    published_ok=abs(ref.R-r['R_km'])<=pub['radius_km_abs'] and abs(Msol-r['M_msun'])<=pub['mass_msun_abs'] and len(err)==sum(v is not None for v in r['f_khz']) and max(err)<=pub['freq_khz_abs'] and (r['tau_ms'] is None or (tau is not None and abs(tau/r['tau_ms']-1)<=pub['tau_rel']))
    row=dict(published=r,reference_R_km=ref.R,reference_M_msun=Msol,reference_lambda=lam,reference_f_khz=fr,reference_growth_tau_ms=tau,ritz=[dict(lambda_values=v,**meta) for v,meta in rr],published_frequency_errors=err,published_pass=published_ok,published_status='PASS_SCOPED' if published_ok else 'BLOCKED_VALIDATION_TABLE_MISMATCH')
    try:
        e=KRPolytrope(K,n);b=bg(e,e.central_h_from_density(rho));p=RadialProblem(b,"equilibrated",native_kernel=rn)
        # FE is G05's conforming production cross-check; signed lambda retains unstable root.
        vv,nodes,res=p.matrix(256,2);usage['FE_quadrature']+=4*256
        row.update(production_R_km=b.radius_km,production_M_km=b.mass_geom_km,production_nodes=nodes,production_residual=res,background_identity=b.identity,background_relative_error=max(abs(b.radius_km/ref.R-1),abs(b.mass_geom_km/ref.M-1)))
        row['comparison']=compare(dict(background=b.identity,K=K,n=n,rho=rho,density='total_energy/c2',closure='equilibrated',surface='vacuum',time_sign=-1),'signed_lambda','1',vv,lam,abs(rr[-1][0]-rr[-2][0]),'KR',spec['targets']['radial'],'G05_P1_FE','independent_r_TOV_Legendre_Ritz',sha('python_frontend/compose_modes/radial.py'))
        if i==0:kr=b
    except (ValueError,RuntimeError) as ex:
        row['comparison']=dict(status='BLOCKED_VALIDATION',reason=str(ex))
    out['radial'].append(row);check();print('RADIAL',i,published_ok,row['comparison']['status'],fr,usage,flush=True);save(out)
smooth=bg(BackgroundEOS.from_material(MaterialModel.analytic(quartic_mev=0.,susceptibility_mev=300.),completion="declared_analytic_to_zero"),.15,max_step_h=.01)
# Dipole: physical COM-fixed root from earlier G06, not zero-frequency translation.
usage['cases']+=1
p=DipoleProblem(smooth,'equilibrated',native=dn)
d=p.solve((1.7451,1.7454),profile_points=5,center_fraction=.002,surface_fraction=1e-5,rtol=1e-8,max_evaluations=20000)
usage['production']+=p.evaluations
pr=DipoleProblem(smooth,'equilibrated');w=d.frequency_khz*2*math.pi*1000/C_KM
ww=[chord(lambda z:dipole_residual(pr,z,N,count),w,1e-7) for N in (48,96,144)]
out['dipole']=dict(production_f_khz=d.frequency_khz,reference_f_khz=[v*C_KM/(2*math.pi*1000) for v,e in ww],correction_errors=[e for v,e in ww],comparison=compare(dict(background=smooth.identity,closure='equilibrated',sector='dipole',COM_fixed=True,center=.002,surface=1e-5),'dipole_frequency','rad/km',[w],[ww[-1][0]],[abs(ww[-1][0]-ww[-2][0])],'CT',spec['targets']['dipole'],'G06_DOP853','GL6_same_dipole_equations',hashes['dipole']))
check();print('DIPOLE',out['dipole'],usage,flush=True);save(out)
for r in spec['spectral']:
    usage['cases']+=1;g=r['id']=='stratified_g';ax=r['sector']=='axial';b=smooth if g else kr;cl='frozen_composition' if g else 'equilibrated'
    k0=complex(*r['seed']);rad=.0004 if g else .008
    win=SpectralWindow(k0,rad,ell=2,parity=r['sector'])
    cls=AllVPolarMatching if g else StellarMatching
    kw=dict(closure=cl,polar_native=pn,axial_native=an,exterior_native=en,matching_native=mn,method='complex_contour',rtol=1e-8,center=.0015,surface=1e-4,match=.45,step=.05,mesh=32,angle=1.5,max_operator=25000)
    if g:kw['low_native']=ln
    p=cls(b,win,**kw)
    try:
        k,err=chord(p.determinant,k0,1e-7 if g else 1e-6)
        residual=p.residual(k);usage['production']+=p._used();check()
        pr=AxialOperator(b,2) if ax else PolarOperator(b,cl,2);ext=ExteriorProblem.from_background(b,2,r['sector'])
        def eroot(z,N):
            v=ext.collocation(z*C_KM/b.mass_geom_km,b.radius_km,theta=1.5,points=112 if g else 96,scale=20. if g else 5.)['state'].copy();v[1]*=b.radius_km/b.mass_geom_km
            return v
        rr=[]
        for N in (48,96,144):
            def fun(z):
                if ax:return np.linalg.det(np.column_stack((axial_state(pr,z,N,count),eroot(z,N))))
                return np.linalg.det(polar_matrix(pr,z,N,count,lambda zz:eroot(zz,N),center=.0015,surface=1e-4))
            h=1e-7 if g else 1e-6
            f0=fun(k)
            if N==48:slope=(fun(k+h)-f0)/h
            zr=k-f0/slope
            errr=abs(fun(zr)/slope) if N==144 else None
            rr.append(dict(N=N,k=zr,correction_error=errr,derivative_mesh=48))
        count.add(ext.evaluations+getattr(pr,'operator_evaluations',getattr(pr,'evaluations',0)))
        z=rr[-1]['k'];z0=rr[-2]['k'];re=abs(z.real-z0.real);im=abs(z.imag-z0.imag)
        src='KHA' if g else 'AKS';inp=dict(background=b.identity,closure=cl,sector=r['sector'],ell=2,window=dict(center=list(r["seed"]),radius=rad,sheet=win.sheet,parity=win.parity,ell=win.ell),center=.0015,surface=1e-4,match=.45,time_sign=-1)
        cmp=compare(inp,'complex_real_only' if g else 'complex_k','Momega',[k.real] if g else [k.real,k.imag],[z.real] if g else [z.real,z.imag],[re] if g else [re,im],src,spec['targets']['g_real' if g else 'complex'],'G12_allV_contour' if g else 'G11_DOP853_contour','GL6_LD_collocation' if not ax else 'GL6_axial_metric_collocation',digest(hashes),[err] if g else [err,err])
        if rr[-1]['correction_error']>max(1e-9,1e-6*abs(z)) or residual['svd_relative']>1e-7 or residual['outgoing_mismatch']>1e-6:
            cmp.update(status='BLOCKED_VALIDATION',reason='root residual/correction')
        row=dict(id=r['id'],candidate=k,reference=rr,comparison=cmp,root_correction_error=err,residual={key:residual[key] for key in ('svd_relative','matching_relative','outgoing_mismatch')},damping_status='NOT_REASSESSED' if g else 'component_comparison_only',family_label=None)
    except (ValueError,RuntimeError,np.linalg.LinAlgError) as ex:
        row=dict(id=r['id'],comparison=dict(status='BLOCKED_VALIDATION',reason=str(ex)))
    out['spectral'].append(row);check();print('SPECTRAL',r['id'],row['comparison'],usage,flush=True);save(out)
css=bg(BackgroundEOS.piecewise_css(transition_h=(.1,),energy_jumps=(60.,),sound_speeds=(.3,.6)),.15)
for kind in ('slow','rapid'):
    usage['cases']+=1;law=InterfaceLaw.from_background(css,0,kind);om=2*math.pi*(2400-12j)
    p=LayeredPolar(css,'equilibrated',2,native=pn,junction_native=jn)
    z=p.solve_layered(om,[law],max_evaluations=15000)
    usage['production']+=p.operator_evaluations
    pr=LayeredPolar(css,'equilibrated',2)
    vs=[layered_polar_line(pr,[law],om,N,count)[0] for N in (48,96,144)]
    count.add(pr.operator_evaluations)
    e=line_distance(z['master'],vs[-1]);referr=line_distance(vs[-2],vs[-1])
    out['interfaces'].append(dict(kind=kind,background_identity=css.identity,law=law.record(),omega=om,production_master=z['master'],reference_masters=vs,projective_error=e,reference_refinement=referr,production_match=z['match_relative'],status='PASS_SCOPED' if max(e,referr)<spec['targets']['interface']['line_absolute'] else 'BLOCKED_VALIDATION',scope='fixed-frequency interior response, NOT interface eigenmode'))
    check();print('INTERFACE',kind,e,referr,usage,flush=True);save(out)
# One explicit reference sensitivity pilot, not uniform error certification.
k=complex(*spec['spectral'][0]['seed']);e=ExteriorProblem.from_background(kr,2,'polar')
def v(z,points):
    a=e.collocation(z*C_KM/kr.mass_geom_km,kr.radius_km,theta=1.5,points=points,scale=5.)
    y=a['state'].copy();y[1]*=kr.radius_km/kr.mass_geom_km
    return y,a
v96,m96=v(k,96);v144,m144=v(k,144)
pr=PolarOperator(kr,'equilibrated',2)
def F(z):
    return np.linalg.det(polar_matrix(pr,z,48,count,lambda zz:v(zz,96)[0],center=.001,surface=5e-5))
f0=F(k); slope=(F(k+1e-6)-f0)/1e-6
out['reference_sensitivity_pilot']=dict(id='fluid_A',scope='fixed k exterior grid and combined center/surface cut, GL48; not full arbitrary-precision or uniform root error',
 exterior_line_distance=line_distance(v96,v144),exterior_condition=[m96['matrix_condition'],m144['matrix_condition']],
 exterior_algebraic_residual=[m96['algebraic_residual'],m144['algebraic_residual']],
 shifted_cuts=dict(center=.001,surface=5e-5,local_chord_k=k-f0/slope,delta_from_GL48=abs((k-f0/slope)-complex(out['spectral'][0]['reference'][0]['k']))))
count.add(e.evaluations+pr.operator_evaluations);usage['cases']+=1
out['acausal_AKS_model4_chi_c']=2*100*6.67430e-11*1e19/299792458**2*1e6
out['wall_s']=time.monotonic()-t0;check();out['status']='EXECUTED';save(out)
print('FINAL',usage,out['wall_s'],flush=True)
