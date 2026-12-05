from pathlib import Path
import hashlib
import json
import os
import subprocess
import time
import xml.etree.ElementTree as ET

root = Path('/home/cosmosapjw/ns_cowling_wt/integration_main_20261205')
state = root.with_name(root.name + '_state')
stage = state/'native_matching_admission_fix'
relative = 'python_frontend/tests/test_native_matching_admission.py'
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
proposal = json.loads((stage/'proposal_manifest.json').read_text())
assert sha(root/relative) == proposal['before_sha256']
before = {relative:sha(root/relative),
          'python_frontend/compose_eos/eos_data.py':sha(root/'python_frontend/compose_eos/eos_data.py')}
exe = state/'final_local/native_cache/eos/7404afbe1300744b0c4b473e8c285791de5f4c9908729b5e7600adf8bac20e86/compose_eos_fortran'
native_manifest = json.loads((exe.parent/'build_manifest.json').read_text())
mismatches = [path for path,h in native_manifest['identity']['sources'].items()
              if not (root/path).is_file() or sha(root/path) != h]
assert not mismatches, mismatches
assert exe.read_bytes()[:4] == b'\x7fELF'
assert sha(exe) == native_manifest['artifacts'][exe.name]['sha256']
assert os.access(exe,os.X_OK)
temp = stage/'tmp'
temp.mkdir(exist_ok=True)
overrides = {
    'PYTHONDONTWRITEBYTECODE':'1','PYTEST_DISABLE_PLUGIN_AUTOLOAD':'1',
    'PYTHONPATH':':'.join(map(str,[root/'python_frontend',root,root/'scripts'])),
    'OMP_NUM_THREADS':'1','OPENBLAS_NUM_THREADS':'1','MKL_NUM_THREADS':'1',
    'COMPOSE_EOS_NATIVE_CACHE':str(stage/'native_cache'),
    'COMPOSE_EOS_FORTRAN_EXE':str(exe),'COMPOSE_EOS_FORTRAN_ROOT':str(root),
    'TMPDIR':str(temp),
}
env = dict(os.environ)
env.update(overrides)
python = str(state/'qualified_venv/bin/python')
base = [python,'-m','pytest','-q','-ra','--tb=short','-p','no:cacheprovider']
function = 'test_native_matching_rejects_invalid_cold_metadata'
red = base + [
    '--basetemp',str(stage/'red_pytest_tmp'),
    '--junitxml',str(stage/'red.xml'),
] + [str(root/relative)+'::'+function+f'[{invalid}-{side}]'
     for invalid in ('temperature','charge_fraction') for side in ('crust','core')]
green = base + [
    '--basetemp',str(stage/'green_pytest_tmp'),
    '--junitxml',str(stage/'green.xml'),
    str(stage/'candidate'/relative)+'::'+function,
]
receipt = {
    'schema':'ns_cowling.integration.native_matching_test_validation.v1',
    'status':'running','cwd':str(root),'environment_overrides':overrides,
    'native_executable':{'path':str(exe),'sha256':sha(exe),'build_key':native_manifest['key'],
                         'manifest_sha256':sha(exe.parent/'build_manifest.json'),
                         'source_files_checked':len(native_manifest['identity']['sources']),
                         'current_source_mismatches':mismatches},
    'active_source_sha256_before':before,'proposal':proposal,
    'native_cli_mocked':False,'active_source_edits_applied':False,
    'runs':[],
}
receipt_path = stage/'validation_receipt.json'
receipt_path.write_text(json.dumps(receipt,indent=2)+'\n')
for label,command in [('red',red),('green',green)]:
    started = time.monotonic()
    with (stage/(label+'.log')).open('w') as log:
        result = subprocess.run(command,cwd=root,env=env,stdout=log,stderr=subprocess.STDOUT,timeout=300)
    cases = ET.parse(stage/(label+'.xml')).findall('.//testcase')
    failures = [case for case in cases if case.find('failure') is not None]
    run = {
        'label':label,'command':command,'exit_code':result.returncode,
        'elapsed_seconds':round(time.monotonic()-started,3),'tests':len(cases),
        'failures':len(failures),'errors':sum(case.find('error') is not None for case in cases),
        'skips':sum(case.find('skipped') is not None for case in cases),
        'log_sha256':sha(stage/(label+'.log')),
    }
    if label == 'red':
        messages = [case.find('failure').text or '' for case in failures]
        run['failure_is_python_axis_scalar_guard'] = [
            'axis value disagrees with scalar slice metadata' in message for message in messages]
        assert result.returncode == 1 and len(cases) == len(failures) == 4
        assert all(run['failure_is_python_axis_scalar_guard'])
    else:
        assert result.returncode == 0 and len(cases) == 6
        assert not failures and run['errors'] == 0 and run['skips'] == 0
    receipt['runs'].append(run)
    receipt_path.write_text(json.dumps(receipt,indent=2)+'\n')
metadata_cases = []
for case in sorted((stage/'green_pytest_tmp').iterdir()):
    if not case.is_dir() or case.is_symlink():
        continue
    altered = []
    for side in ('crust','core'):
        nml = case/side/'eos_data.nml'
        if not nml.is_file():
            continue
        for line in nml.read_text().splitlines():
            key,sep,value = line.strip().partition('=')
            if sep and key in ('temperature_mev','charge_fraction_grid') and value.lower() == 'nan':
                altered.append({'side':side,'field':key,'namelist_sha256':sha(nml)})
    if altered:
        assert len(altered) == 1
        assert not (case/'output/eos_data.csv').exists()
        metadata_cases.append({'test_directory':str(case),'corrupt_fields':altered,
                               'native_output_csv_absent':True})
assert len(metadata_cases) == 4
receipt.update(
    status='expected_red_reproduced_then_green_passed',
    serialized_invalid_metadata_cases=metadata_cases,
    active_source_bytes_unchanged={path:sha(root/path)==h for path,h in before.items()},
    native_executable_bytes_unchanged=sha(exe)==receipt['native_executable']['sha256'],
)
receipt_path.write_text(json.dumps(receipt,indent=2)+'\n')
print(json.dumps({k:v for k,v in receipt.items() if k not in {
    'environment_overrides','active_source_sha256_before','proposal',
    'serialized_invalid_metadata_cases','runs'}},indent=2))
print(json.dumps([{k:v for k,v in run.items() if k!='command'} for run in receipt['runs']],indent=2))
print((stage/'green.log').read_text())
assert all(receipt['active_source_bytes_unchanged'].values())
