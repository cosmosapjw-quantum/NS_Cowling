# Internal12: blocker resolution and D/E manuscripts

Baseline: Internal11 commit 76f816c422c0779ead8cd7cc9085c1a5196a1b78, including production N13 c78870f9127ef657a88f54751b6887bf5d3a5558. Existing PR metadata and branch heads were inspected; no new multi-lepton/neutrino closure was established from those checks.

The new material certificate bounds the **supremum** over positive relaxation spectra under the original 17 frequency intervals and viscosity range. It is not a lower bound for every actual material or a statistical confidence region. The fixed verifier needs only Python and mpmath; scipy/HiGHS is used to construct a candidate, not to verify the fixed result.

The new mechanical module evaluates the exact frozen retarded internal-state response, a coordinate-invariant mechanical diagnostic and a second-order acoustic expansion. Near-zero material eigenvalues are retained. This is an extension of the conditional Internal11 model, not a correction of a previously used inverse L or a full radiation-hydrodynamics claim.

Run from the repository root:

```bash
export PYTHONPATH="$PWD/python_frontend:$PWD"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
python -m unittest python_frontend.tests.test_rkte_internal12
python validation/rkte_internal12/material/verify_certificate.py --precision 60
python validation/rkte_internal12/material/independent_exact_checks.py --output exact_checks.json
python validation/rkte_internal12/material/test_material_certificate.py
python -m compose_eos.rkte_memory_response validation/rkte_internal12/data/stellar_blocks_0_20_40ms.npz --output memory_results.json
python validation/rkte_internal12/verify_gfz_source.py --output gfz_verification.json
python validation/rkte_internal12/run_hydro_bulk_bridge.py --output /tmp/rkte12_bridge
python validation/rkte_internal12/plot_hydro_comparators.py --data /tmp/rkte12_bridge --output /tmp/rkte12_figures
```

To reproduce the material and mechanical figure pairs, run `python validation/rkte_internal12/material/plot_certificate.py --output /tmp/material_figures` and `python validation/rkte_internal12/plot_memory_response.py --results memory_results.json --output /tmp/memory_figures`.

For the four bounded upstream stellar runs add `--evolve`; this is required before plotting both stellar and constitutive figures. The adapter saves the maximum difference of individually normalized central-density curves on 2001 common times over 0--4 ms. For optional LP construction use `material/certify_continuum.py`, then `--certify`, preserving the original checked certificate before replacing it.

Dependencies are Python >=3.10, NumPy, SciPy and mpmath >=1.3. Install the optional certificate dependency with `pip install -e '.[certificate]'`. Matplotlib is only needed to remake figures. The upstream bridge additionally needs a C99 compiler (`gcc`) and libm. Run the fixed certificate verifier without Python's `-O` flag; it rejects optimized mode because its proof obligations use assertions. No optimizer is needed for fixed verification.

Exact data identities: original Internal11 full matrix bundle SHA 948602ce47f9cc9b37b5e7570a44e0e263d3c2a2177e56f8579ab1cabcdb33ce; three retained snapshots SHA f63a7a296ce7531b7271b54334ac5e6fb21fbeee7d4f90cdcde7754888127cf1. Only M,K,C,D,L,times at 0, 20, 40 ms are copied, without changing arrays. GFZ JSON SHA d9b9ade7a5bf774556b04b340db93b3df18e86ec72a1b5c73c49716d284bbdc0. Publisher archive SHA aa46dfc73bd2278f6a53d6033343c864cbd4aa861b8e234cb077da3c7aca3375.

The external MIT C code and two parameter fixtures are pinned at 3ad939d99656025fb878c8f2da44d9d2dc2365ff. Attribution and license are retained. The GFZ data are Rudolf et al. (2016), DOI 10.5880/GFZ.4.1.2016.001, CC BY 4.0; the raw archive was downloaded from its publisher.

The fixed research graph remains A->D, B->E, with independent C. E has a complete conditional certificate and manuscript draft. D has a complete restricted-method draft; physical SFHo damping still requires consistent multi-lepton/radiation/transport closure. Existing optical results are retained. No new vertices or independent fit campaigns are introduced.
