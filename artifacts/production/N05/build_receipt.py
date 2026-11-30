"""Create N05 evidence receipt from completed local executions, not fabricated statuses."""
import collections,json,hashlib,subprocess,sys,platform,gzip
from pathlib import Path
from compose_eos import stellar_cowling_native as native
A=Path('artifacts/production');D=A/'N05';S=Path('specs/production')
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):return json.loads(Path(p).read_text())
def write(p,x):Path(p).write_text(json.dumps(x,indent=2,allow_nan=False)+'\n')
def git(*a):return subprocess.check_output(['git',*a],text=True).strip()
parent='27d27e43b502bcb309c966489330c7f686e5dc08'
assert git('rev-parse','HEAD')==parent
for p,h in [(S/'dag_lock.json','c1e4d82e987661057c08dfec597a47f3a2fbb63d71fc91700be6e3405c388e53'),(S/'source_baseline_lock.json','0aa7bb02df8cd4cf8e445de77f31f6970530e194fd6b39f5ed374cb984ecda62'),(S/'benchmark_matrix.json','e61c2232824e5fa68d0a58d11dba67d52ac31e383ef6908bc2c251223262b971'),(Path('docs/production/NS_Cowling_Production_Plan_20261130.md'),'e113262474579c1700bcb5307561c69dbf1111b8fe95b710403cef19d345d312')]:assert sha(p)==h,p
for n in ('green','conformance','final','experiments','anchor','algebra'):assert (D/(n+'.exit')).read_text().strip()=='0',n
assert (D/'red.exit').read_text().strip()=='1' and '9 failed' in (D/'red.log').read_text()
assert '9 passed' in (D/'green.log').read_text() and '25 passed' in (D/'conformance.log').read_text() and '263 passed, 4 warnings' in (D/'final.log').read_text()
sym=read(D/'algebra.json');assert len(sym['checks'])==32 and set(sym['checks'].values())=={'exact_zero'}
tr=read(D/'transfer_checks.json');assert tr['tested']==len(tr['well_conditioned'])==324
assert all(tr['maxima'][x]<=1e-11 for x in ('native_vs_70digit','native_vs_python','inverse_error','traction_error','kinematic_error'))
for x in tr['zero_jump']:
    if x['relative_energy_jump']==0:assert x['identity_error']==0
cond=next(x for x in tr['low_frequency'] if x['law']=='slow' and x['k_per_km']==4e-9)
assert cond['inverse_error']>1e-3 and cond['traction_error']<1e-12
sens=read(D/'interface_sensitivity.json');cmp=read(D/'anchor/comparison.json');assert cmp['status']=='PASS_SCOPED'
identity={};hist={};release={};maxima={}
# Do NOT use suffix matching: BLOCKED_PREVIOUS_NOT_PHYSICALLY_ADMITTED
# is a rejected/unresolved status, not an admission.
admitted={'LOCAL_NODE_CONTINUATION_ADMITTED','OVERLAP_AND_NODE_CONTINUATION_ADMITTED'}
for model in ('M2','M3'):
    f=model+'.json';g=model+'_all_scan_points.json.gz';old=A/'N04/anchor_final';new=D/'anchor'
    identity[model]={'science_json_byte_equal':(old/f).read_bytes()==(new/f).read_bytes(),'decompressed_scan_content_equal':gzip.decompress((old/g).read_bytes())==gzip.decompress((new/g).read_bytes()),'science_sha256':sha(new/f)}
    assert identity[model]['science_json_byte_equal'] and identity[model]['decompressed_scan_content_equal']
    h=Path('data/cowling_c17_extended_branch_20261122/REAL_P2_INITIAL')/f; data=read(h)
    assert sha(h)=={'M2':'59ec3b385a63e20504774b89d247fc6b75dd5d301de8529ba077aee5159ec8d1','M3':'4223df35081232cfede77e7580a2ea780b75206e9071793d9a3dc2e1c76473d6'}[model]
    decisions=[{'factor':row['density_factor'],'n_c_fm3':row['n_c_fm3'],'branches':row['local_branches'],'raw_candidate_status_counts':dict(collections.Counter(x['status'] for x in row['candidate_eigenvalues']))} for row in data['densities']]
    counts=collections.Counter(x['status'] for row in decisions for x in row['branches'].values())
    n_admit=sum(n for k,n in counts.items() if k in admitted);total=sum(counts.values())
    assert all((x['frequency_hz'] is not None)==(x['status'] in admitted) for row in decisions for x in row['branches'].values())
    hist[model]={'path':str(h),'sha256':sha(h),'density_factors':data['density_factors'],'raw_candidate_count':sum(len(r['candidate_eigenvalues']) for r in data['densities']),'raw_candidate_status_counts':dict(collections.Counter(x['status'] for r in data['densities'] for x in r['candidate_eigenvalues'])),'branch_status_counts':dict(counts),'admitted':n_admit,'not_admitted':total-n_admit,'branch_decisions':decisions,'scope':'historical immutable decisions, not N05 recertification'}
    q=sens['cases'][model];base=q['baseline'];assert data['source_contract_sha256']==q['source_contract_sha256']
    assert all(v['status']=='LOCAL_NODE_LABEL' and v['native_restarts']>0 and max(v['physical_relative'])<=1e-9 for v in base['modes'].values())
    assert len(q['counterfactual']['scan'])==111
    axis_summary={}
    for k,rows in q['axes'].items():
        assert len(rows)==3
        vals=[v for row in rows for v in row['result']['modes'].values()]
        assert len(vals)==6
        axis_summary[k]={'controls':[row['control'] for row in rows],'tested_mode_decisions':len(vals),'unresolved':sum(v['status']!='LOCAL_NODE_LABEL' for v in vals),'max_frequency_delta_hz':{m:max(abs(row['result']['modes'][m]['frequency_hz']-base['modes'][m]['frequency_hz']) for row in rows if row['result']['modes'][m]['frequency_hz'] is not None) for m in ('f','p1')},'max_interface_radius_delta_km':max(abs(row['result']['interface_r_km']-base['interface_r_km']) for row in rows)}
    assert all(x['unresolved']==0 for x in axis_summary.values());maxima[model]=axis_summary
    release[model]={'status':'PASS_SCOPED_CONDITIONAL_ANCHOR','source_contract_sha256':q['source_contract_sha256'],'normalized_coefficient_sha256':base['source_coefficient_sha256'],'central_density_fm3':next(r['n_c_fm3'] for r in data['densities'] if r['density_factor']==1.0),'conversion':q['law'],'mode_families':['f','p1'],'ell':2,'closure':'Gamma1=Gamma_eq','surface':base['controls']['tov']['surface_definition'],'frequency_scan_window_hz':[500,6000],'frequency_scan_step_hz':50,'physical_crossings':1,'background':{'M_msun':base['M_msun'],'R_km':base['R_km'],'interface_r_km':base['interface_r_km'],'h_t':base['h_t']},'modes':base['modes'],'phase_counts':[{'side':x['side'],'source_derivative_restarts':len(x['source_derivative_restarts'])} for x in base['phases']],'axis_summary':axis_summary,'historical_migration':cmp['cases'][model],'counterfactual_status':'DIAGNOSTIC_ONLY_NOT_RELEASE_QUALIFIED','counterfactual_candidates':q['counterfactual']['candidates']}
assert sum(x['admitted'] for x in hist.values())==59 and sum(x['not_admitted'] for x in hist.values())==21
assert sum(x['raw_candidate_count'] for x in hist.values())==287
assert next(r for r in hist['M3']['branch_decisions'] if r['factor']==1.05)['branches']['p1']['status']=='PHASE_SHAPE_OVERLAP_BELOW_THRESHOLD'
lib=Path(native._native_library()._name)
out={'schema':'ns_cowling.n05.sharp_release_matrix.v1','status':'PASS_SCOPED','release':'NOT_CERTIFIED','scope':'one ideal Maxwell interface only; qualified discrete two anchors and recorded controls, not continuous parameter region or general frequency window completeness','source_models':release,'historical':hist,'historical_total_decisions':80,'historical_admitted':59,'historical_unresolved_or_not_admitted':21,'new_anchor_admitted':4,'new_anchor_unresolved':0,'new_refinement_decisions':36,'new_refinement_unresolved':0,'anchor_N04_identity':identity,'smooth_route':{'status':'SEPARATE_NOT_A_SHARP_CONVERSION','B07_B08':'N03/N02 verified background/no-core routing; no new spectrum claim','smooth':'N04 smooth f/p1 diagnostics retained'},'unsupported':['zero/ill-conditioned frequency','finite-rate conversion','surface-layer inertia/stress','multiple jumps','frozen composition','unqualified model/central-density ranges','full GR damping'],'native_binary':{'path':str(lib),'sha256':sha(lib)},'test_summary':{'new':25,'prior_focused':234,'additional_legacy_Maxwell':4,'passed':263,'warnings':4,'exit_code':0},'environment':{'compiler':subprocess.check_output(['gfortran','--version'],text=True).splitlines()[0],'python':sys.version,'platform':platform.platform()},'source_literature':['https://arxiv.org/html/2003.01259'],'algebra':sym,'low_frequency_counterexample':cond}
write(D/'sharp_release_matrix.json',out)
doc=Path('docs/production/N05_MAXWELL_INTERFACE_SPEC.md')
code=['fortran_eos/src/compose_eos_cowling_dvode.f90','fortran_eos/src/compose_eos_cowling_sharp_root.f90','fortran_eos/src/compose_eos_cowling_sharp_source_root.f90','fortran_eos/src/compose_eos_cowling_source_exact.f90','fortran_eos/src/compose_eos_cowling_source_scan.f90','python_frontend/compose_eos/stellar_sharp_native.py','python_frontend/compose_eos/maxwell_interface_contract.py','python_frontend/tests/production/test_maxwell_interface_contract.py']
inputs={str(p):sha(p) for p in [S/'dag_lock.json',S/'source_baseline_lock.json',S/'benchmark_matrix.json',S/'units_and_observables.json',A/'N04_node_record.json',A/'N04/center_boundary_checks.json',A/'N03/phase_events.json']}
archive=read(S/'source_baseline_lock.json')['archive'];assert sha(archive['path'])==archive['sha256'];inputs[archive['path']]=archive['sha256']
for h in hist.values():inputs[h['path']]=h['sha256']
rec={'schema':'ns_cowling.node_record.v1','epoch':'ns-cowling-production-v1-20261130','node_id':'N05','source_commit':parent,'source_tree':git('rev-parse','HEAD^{tree}'),'input_hashes':inputs,'state':'PASS_SCOPED','build':out['native_binary']}
for lane in ('R','C'):
    rec[lane]=[{'stage':f'{lane}{i}','status':'COMPLETED_SERIAL_FALLBACK' if (lane,i) in [('R',6),('C',9)] else 'COMPLETED_SCOPED','artifact':str(doc),'evidence_kind':'same-context review; native independent dispatch NOT_RUN' if (lane,i) in [('R',6),('C',9)] else 'local derivation, source and execution evidence'} for i in range(1,11)]
criteria=[(doc,'primary Tonetto-Lugones eqs and direct algebra; SymPy/Wolfram'),(D/'transfer_checks.json','324 finite well-conditioned transfers, inverse, zero jump and conditioning counterexample'),(D/'interface_sensitivity.json','actual two anchors, one-sided phase tables and source derivative restarts, metadata/source mismatch rejection'),(D/'sharp_release_matrix.json','discrete conditional anchor tier, 80 historical decisions preserved, 21 not admitted, 36 new refinement decisions, N04 exact anchor identities')]
rec['acceptance']=[{'id':f'AC-N05-{i:02d}','status':'PASS_SCOPED','evidence':str(f),'sha256':sha(f),'scope':scope} for i,(f,scope) in enumerate(criteria,1)]
tests=['production/test_maxwell_interface_contract.py','test_cowling_maxwell_native_20261119.py','production/test_cowling_operator_contract.py','production/test_tov_contract.py','test_c20_native_tov_pchip.py','test_fortran_pchip_geometry_c13_20261121.py','test_c15_tov_source_convergence.py','test_c17_extended_branch.py','test_c17_original_science.py','test_c16_source_mode_continuation.py','test_cowling_c14_native_error_budget.py','test_stellar_sharp.py','test_cowling_mode_continuation_20261119.py','test_native_cowling_tov_20261119.py','test_fortran_source_exact_cs2_20261120.py','production/test_units_and_contract.py','production/test_native_source_state.py']
env='PYTHONPATH=python_frontend:python_frontend/tests OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTEST_DISABLE_PLUGIN_AUTOLOAD=1'
cmds=[('final',env+' python3 -m pytest -q -rs '+' '.join('python_frontend/tests/'+x for x in tests)),('algebra','python3 artifacts/production/N05/algebra_checks.py artifacts/production/N05/algebra.json'),('experiments',env+' python3 artifacts/production/N05/interface_experiments.py artifacts/production/N05'),('anchor',env+' python3 artifacts/production/baseline_replay/replay_anchors.py artifacts/production/N05/anchor')]
for n in ('red','green','conformance'):cmds.append((n,env+' python3 -m pytest -q python_frontend/tests/production/test_maxwell_interface_contract.py'))
rec['commands']=[{'command':c,'exit_code':int((D/(n+'.exit')).read_text()),'artifact':str(D/(n+'.log')),'sha256':sha(D/(n+'.log')),'note':'red/green used initial 9-test subset; expanded conformance has 25' if n in ('red','green') else 'final current script'} for n,c in cmds]
rec['failures']=[{'kind':'IMPLEMENTATION','artifact':str(D/'red.log'),'reason':'zero/tiny and negative energy transfer; nonempty rejected output; raw source scan and background metadata mismatch','resolution':'nine green passes'}, {'kind':'NUMERICAL_CONDITIONING','artifact':str(D/'transfer_checks.json'),'reason':'slow inverse amplification at tiny k despite small traction residual','resolution':'excluded from qualified tier; explicit diagnostic condition failure; N06 handoff'}, {'kind':'EVIDENCE_AGGREGATION','reason':'initial suffix-based admission count erroneously included BLOCKED_PREVIOUS_NOT_PHYSICALLY_ADMITTED; assertion failed before status write','resolution':'exact allowed-status enumeration plus non-null frequency cross-check; original decisions unchanged'}, {'kind':'REVIEW_CAPABILITY','status':'native_subagent NOT_RUN'}, {'kind':'LITERATURE_TOOL','status':'Exa exact equation fetch empty; Parallel primary text accessed'}]
paths=[doc,*map(Path,code),*sorted(p for p in D.rglob('*') if p.is_file())]
rec['preserved_outputs']=[{'path':str(p),'sha256':sha(p)} for p in paths]
times={}
for p in D.glob('*.time'):times[p.name]={k:float(v) for k,v in (line.split() for line in p.read_text().splitlines())}
rec['usage']={'measured_cpu_seconds':sum(v['user']+v['sys'] for v in times.values()),'measured_wall_seconds':sum(v['real'] for v in times.values()),'cpu_budget_seconds':7200,'wall_budget_seconds':14400,'worker_limit':2,'scope':'timed commands only; excludes untimed orchestration','timed_runs':times}
rec['next']='N06';rec['release']='NOT_CERTIFIED'
write(A/'N05_node_record.json',rec)
st=read(S/'dag_status.json');assert st['nodes']['N05']=='READY';st['nodes'].update(N05='PASS_SCOPED',N06='READY');st['next_node']='N06';st['acceptance_counts']={'PASS_SCOPED':25,'NOT_RUN':34};st['evidence']=str(A/'N05_node_record.json');write(S/'dag_status.json',st)
print('N05_AC',len(rec['acceptance']),'IDENTITY',identity)
print('AXIS_MAXIMA',json.dumps(maxima))
print('LIB',lib,sha(lib),'CPU',rec['usage']['measured_cpu_seconds'],'WALL',rec['usage']['measured_wall_seconds'])
