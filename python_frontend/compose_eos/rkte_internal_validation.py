"""Bounded INTERNAL03 integration checks; no dense stellar sequence replay."""
from __future__ import annotations
import argparse
from dataclasses import asdict
import hashlib
import json
from pathlib import Path
from .native import project_root as _package_source_root
from .package_provenance import execution_identity as _package_execution_identity
import platform
import subprocess
import time
import numpy as np
from .rkte_bridge import run_anchor, load_source, MODELS
from .stellar_cowling_native import _native_library
from .stellar_cowling_tov_native import solve_tov_contract, tov_state_at_enthalpy
from .independent_reference import IndependentReference, phase_table


def write(path, value):
    Path(path).write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')


def run(output, build_directory):
    output = Path(output)
    output.mkdir(parents=True, exist_ok=False)
    started = time.perf_counter()
    root = _package_source_root()
    library = _native_library()  # Serial source prebuild, before any worker.
    reference = IndependentReference(build_directory)
    result = dict(schema='rkte.internal03.integration.v1',
                  **_package_execution_identity(),
                  source_parents=dict(N02='c87cb20c991e63f24503a7bfa2225d96af83a5a2',
                                      N03='85dcc8395398735523dfd60a914cf895e515af90',
                                      RKTE02='d4ae08ada3e29752985275c02ac92ed8cefe2fae',
                                      independent='b21a9cb6a9d93283badbde4bc66c52b2b97a1d81'),
                  acceptance=dict(migration_modes_Hz=.005, migration_background_relative=2e-7,
                                  independent_background_relative=5e-4),
                  anchors={}, independent={}, physical_states={},
                  environment=dict(python=platform.python_version(), numpy=np.__version__,
                      compiler=subprocess.check_output(['gfortran', '--version'], text=True).splitlines()[0]),
                  native_library_sha256=hashlib.sha256(Path(library._name).read_bytes()).hexdigest())
    for model in MODELS:
        baseline = run_anchor(model, output)
        refined = run_anchor(model, output, refined=True)
        previous = json.loads((root / f'artifacts/rkte_reactive02/outputs/{model}_baseline_result.json').read_text())
        background_errors = {key: baseline['background'][key] / previous['background'][key] - 1
                             for key in ('mass_msun_nominal', 'radius_km', 'compactness_GM_over_Rc2')}
        mode_errors = {key: baseline['modes'][key]['frequency_hz'] - previous['modes'][key]['frequency_hz']
                       for key in ('f', 'p1')}
        refinement = {key: refined['modes'][key]['frequency_hz'] - baseline['modes'][key]['frequency_hz']
                      for key in ('f', 'p1')}
        controls = baseline['background']['controls']
        admitted = (max(map(abs, background_errors.values())) <= 2e-7 and
                    max(map(abs, mode_errors.values())) <= .005 and
                    all(baseline['modes'][key]['identity_admitted'] and refined['modes'][key]['identity_admitted']
                        for key in ('f', 'p1')) and
                    controls['source_state_backend'] == 'fortran_state' and
                    controls['background_contract'] == 'ns_cowling.tov_state.v1')
        result['anchors'][model] = dict(baseline=baseline, refined=refined,
            migration_background_relative=background_errors, migration_modes_Hz=mode_errors,
            joint_refinement_modes_Hz=refinement, admitted=admitted)
        eos, _ = load_source(model)
        star = solve_tov_contract(eos, MODELS[model]['nc'], surface_h=3e-8,
                                 rtol=1e-10, atol=1e-11, max_step_h=.002, native_samples=4097)
        physical = dict(surface=asdict(tov_state_at_enthalpy(star, star.surface_h)), interfaces=[])
        for event in star.interfaces:
            physical['interfaces'].append({side: asdict(tov_state_at_enthalpy(star, event['h'], side=side))
                                            for side in ('low', 'high')})
        result['physical_states'][model] = physical
        runs = []
        for samples, step in ((513, .01), (1025, .01), (1025, .005)):
            p, e, table_info = phase_table(star.eos, star.h_c, star.surface_h, samples)
            pc = star.eos.state_at_enthalpy(star.h_c)['p']
            checked = reference.solve(p, e, pc, step_limit=step)
            checked.update(samples_per_phase=samples,
                mass_relative_to_native=checked['mass_msun']/star.mass_msun - 1,
                radius_relative_to_native=checked['radius_km']/star.radius_km - 1)
            runs.append(checked)
        final = runs[-1]
        result['independent'][model] = dict(runs=runs,
            table_refinement_relative={key:runs[1][key]/runs[0][key]-1 for key in ('mass_msun','radius_km')},
            step_refinement_relative={key:runs[2][key]/runs[1][key]-1 for key in ('mass_msun','radius_km')},
            admitted=max(abs(final['mass_relative_to_native']),abs(final['radius_relative_to_native'])) <= 5e-4,
            interpretation='same finite-cutoff cold EOS; table representation and RK4 steps varied separately; no independent mode certification')
        print(json.dumps(dict(model=model, anchor_admitted=admitted, independent=result['independent'][model])), flush=True)
    result['wall_seconds'] = time.perf_counter() - started
    result['status'] = 'PASS_SCOPED' if all(x['admitted'] for x in result['anchors'].values()) and all(x['admitted'] for x in result['independent'].values()) else 'FAIL_SCOPED'
    result['limitations'] = ['Native f/p1 retain Gamma1=Gamma_eq and do not solve finite-rate chemical perturbations.',
                            'Independent kernel uses a finite positive-pressure surface and log-linear EOS representation.',
                            'One native joint refinement is sensitivity, not an absolute error bound.',
                            'Local passive chemical response is tested separately and has no inferred stellar mode status.']
    write(output / 'integration_results.json', result)
    write(output / 'optical_backgrounds.json', dict(schema='rkte.optical_backgrounds.v1',
          stars=[result['anchors'][key]['refined']['background'] for key in MODELS]))
    write(output / 'SHA256.json', {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
          for p in sorted(output.iterdir()) if p.is_file() and p.name != 'SHA256.json'})
    print(json.dumps(dict(status=result['status'], wall_seconds=result['wall_seconds'])), flush=True)
    if result['status'] != 'PASS_SCOPED':
        raise SystemExit(2)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output')
    parser.add_argument('--build-directory', required=True)
    args = parser.parse_args()
    run(args.output, args.build_directory)
