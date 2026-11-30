# Internal09
A bounded quasi-static study, not a full GR thermal transport solution.
Use the exact source archive SFHo electron-free from Internal06 and original
GFZ G30M archive from Internal08. Set PYTHONPATH to <repo>/python_frontend:<repo>.
Run from a separate data/output directory:
- extract_sfho.py <SFHo extracted directory>
- run_global_star.py (76 sequences, fixed-Mb and first-law checks)
- reaction_direction.py <SFHo extracted directory>
- thermal_shift_diagnostic.py
- closure_checks.py (bounded follow-up, uses saved profiles)
- material_moment.py (historical local GFZ source path; replace with exact archive path if relocated)
Use OPENBLAS_NUM_THREADS=1 and OMP_NUM_THREADS=1. Raw data and full run receipts
are in the separate Internal09 run directory. The source-calibrated energy is
a proxy, not the exact finite-temperature SFHo EOS; the vacuum tail and crust
thermal/chemical continuation are model choices. The high-density acausal region
is outside the validated central density range <=0.9 fm^-3. No stability or
neutrino transport qualification. The shifted-equilibrium diagnostic is not
substituted into the completed background/reaction runs.

Actual Internal09 broad sweep was terminated after seven recorded first-law cases because the bounded closure_checks.py campaign completed combined, wall, tail, and separate source checks. Preserve global_star.log and first_law_partial.json; do not infer an unexecuted full stellar_results.json.
