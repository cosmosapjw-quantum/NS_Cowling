from pathlib import Path
import argparse, importlib.util, json, os, sys, traceback
import xml.etree.ElementTree as ET
R=Path('/home/cosmosapjw/ns_cowling_wt/integration_main_20261205')
S=R.with_name(R.name+'_state')
OUT=S/'ci_followup_local'
(S/'ci_followup_tmp').mkdir(exist_ok=True)
os.environ['TMPDIR']=str(S/'ci_followup_tmp')
spec=importlib.util.spec_from_file_location('unified',R/'scripts/run_unified_regression.py')
u=importlib.util.module_from_spec(spec);spec.loader.exec_module(u)
runner=u.Runner(argparse.Namespace(output=OUT,maxfail=0))
runner.receipt['verification_scope']='Actual integrated-source replay after the 00a15610 CI failures: all six failed modules, scalar-reference consumers and three one-ULP regression cases. Full current-tree CI follows at the pushed commit.'
runner.receipt['suites']['frontend']={}
targets=[
'python_frontend/tests/production/test_native_source_state.py',
'python_frontend/tests/production/test_public_solver_contract.py',
'python_frontend/tests/test_native_matching_admission.py',
'python_frontend/tests/test_all_origin_maxwell_css_20261118.py',
'python_frontend/tests/test_apr_gibbs.py',
'python_frontend/tests/test_cowling_maxwell_sources_20261119.py',
'python_frontend/tests/test_stellar_background.py',
'python_frontend/tests/test_stellar_sharp.py',
'python_frontend/tests/test_sharp_cowling_exact_source_callback_20261119.py',
'python_frontend/tests/test_sharp_native_onejump_root_20261120.py',
'python_frontend/tests/test_sharp_cowling_hybrid_cs2_20261120.py',
]
runner.receipt['selected_targets']=targets
try:
    code="import importlib.util,pathlib;p=pathlib.Path('fortran_eos/build_support.py').resolve();s=importlib.util.spec_from_file_location('bs',p);b=importlib.util.module_from_spec(s);s.loader.exec_module(b);print('DIR='+str(b.ensure(p.parent.parent,'eos')))"
    log=runner.run('frontend','native-eos',[sys.executable,'-c',code])
    directory=Path(next(x[4:] for x in log.read_text().splitlines() if x.startswith('DIR=')))
    runner.env['COMPOSE_EOS_FORTRAN_EXE']=str(directory/'compose_eos_fortran')
    runner.receipt['suites']['frontend']['eos_build_manifest']=str(directory/'build_manifest.json')
    runner.pytest('frontend',targets)
    old=list(ET.parse(S/'ci_failure_00a15610/frontend.xml').getroot().iter('testcase'))
    failed={c.get('classname','')+'.'+c.get('name','') for c in old if c.find('failure') is not None or c.find('error') is not None}
    now={c.get('classname','')+'.'+c.get('name',''):c for c in ET.parse(OUT/'frontend.xml').getroot().iter('testcase')}
    missing=sorted(failed-set(now))
    still_failed=sorted(k for k in failed & now.keys() if any(now[k].find(tag) is not None for tag in ['failure','error','skipped']))
    runner.receipt['ci_failure_replay']={'source_commit':'00a15610fa4126c0f8d548dc51b487cbc87ad6b3','original_failures':sorted(failed),'not_executed':missing,'not_passed':still_failed}
    assert len(failed)==12 and not missing and not still_failed
    runner.receipt['suites']['frontend']['status']='passed'
    rc=0
except Exception as exc:
    runner.receipt['suites']['frontend'].update(status='failed',error=str(exc))
    traceback.print_exc();rc=1
finally:
    before=runner.receipt['source_sha256'];after=u.sources()
    runner.receipt['changed_inputs']=sorted(k for k in before.keys()|after.keys() if before.get(k)!=after.get(k))
    if runner.receipt['changed_inputs']:rc=1
    runner.receipt['status']='passed' if rc==0 else 'failed'
    (OUT/'receipt.json').write_text(json.dumps(runner.receipt,indent=2)+'\n')
    print('CI_FOLLOWUP_LOCAL',runner.receipt['status'],flush=True)
sys.exit(rc)
