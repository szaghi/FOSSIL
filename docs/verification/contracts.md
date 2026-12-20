# Software Contracts, Goldens, GPU Twins & CI Gates

Not every verification obligation is an asymptotic grid-refinement slope. Exact geometric predicates, branch-and-bound envelopes, frozen bitwise hashes, CPU-vs-GPU twin determinism, device memory residency, and per-test CI runtime budgets are **binary software contracts**: any non-zero violation fails the build immediately.

## 1. Exact Geometric Predicates & Implicit-Point Goldens

Floating-point rounding in naive determinant evaluations corrupts coplanar triangle–triangle intersections, CDT arrangements, and Boolean CSG classification. FOSSIL enforces exactness through multi-term expansion arithmetic (`src/lib/fossil_predicates.f90`, `src/lib/fossil_implicit_points.f90`, `src/lib/fossil_tritri_exact.f90`):

- **Pinned Golden Sign Ledger (`src/tests/implicit_points_golden.txt`):** Verified by `fossil_test_implicit_points`, locking exact orientation signs on degenerate, nearly coplanar, and symbolic LPI/TPI intersection configurations. Per repository policy, golden baselines are immutable and never overwritten in place.
- **Exact Arrangement & CSG Contracts:** `fossil_test_orient3d`, `fossil_test_tritri_exact`, `fossil_test_arrangement`, and `fossil_test_boolean` assert topological manifoldness, Euler–Poincaré consistency, and exact volume additivity $V(A \cup B) + V(A \cap B) = V(A) + V(B)$.

## 2. Certified Branch-and-Bound Envelopes & Bitwise Hash Baselines

- **Hausdorff & Decimation Bounds:** `fossil_test_surface_deviation` and `fossil_test_decimate` verify that branch-and-bound surface-to-surface Hausdorff bounds bracket true point-to-surface extrema without false negatives.
- **Continuous Collision Motion Bounds:** `fossil_test_ccd` verifies that `motion_bound_3d/_2d` upper-bounds vertex trajectories over $[0, \Delta t]$, guaranteeing zero missed contacts.
- **Pinned Piece-Map & Kernel Hashes (`src/tests/validation/perf/`):**
  - `map-ref-f855194.txt` — 64-case moving-body `piece_map` bitwise output hash verified by `fossil_val_piece_map`;
  - `perf-baseline-*.txt` — 28-kernel output hash baseline checked by `fossil_val_perf` to catch unintended bit drift during performance optimizations.

## 3. Host-vs-OpenACC GPU Bitwise Twin Contract (`0` Mismatches)

FOSSIL requires its OpenACC device pipelines to reproduce the serial host pipelines **bit for bit** (`transfer(a, 0_int64) == transfer(b, 0_int64)`):

1. **Symmetric FMA Suppression:** Host builds pass `-ffp-contract=off` (`gfortran`) and device builds pass `-gpu=cc89,nofma -Mnofma` (`nvfortran >= 26.9`), eliminating 1-ULP fused-multiply-add tie flips in BVH traversal, Sutherland–Hodgman clipping, and Neumaier load summation.
2. **Resident Device-Map Lifetime Contract (`fossil_device_map`):** Every resident object (`surface_stl_object`, `curve_object`, `curvilinear_block_t`, `cut_cells_3d_t`, `cut_walls_3d_t`, `ib_closure_t`, `load_samples_t`) tracks its unstructured OpenACC mappings by host address (`c_loc`). Value copies never alias stale device pointers (`fossil_test_device_copies`, `fossil_test_resident_copies`), and every test asserts `device_map_size() == 0` before exit.
3. **Targeted NVIDIA OpenACC Verification Modes (`fobos`):**

```bash
# Build and verify targeted OpenACC suites on RTX 4070 (cc89, nvfortran 26.9)
fobis build --mode tests-nvidia        --varset local_nvf && CUDA_VISIBLE_DEVICES=0 ./exe/fossil_test_distance_bench
fobis build --mode tests-nvidia-curve  --varset local_nvf && CUDA_VISIBLE_DEVICES=0 ./exe/fossil_test_curve_bench
fobis build --mode tests-nvidia-copies --varset local_nvf && CUDA_VISIBLE_DEVICES=0 ./exe/fossil_test_resident_copies
fobis build --mode tests-nvidia-amos   --varset local_nvf && CUDA_VISIBLE_DEVICES=0 ./exe/fossil_val_amos
```

Measured RTX 4070 (`openacc_cc89`) parity across `fossil_val_amos`:

<!--@include: ./_tables/amos-gpu-parity.md-->

## 4. Tier-1 CI Hygiene, Coverage & 2-Second Budget Gates

Every pull request and push executes five automated static and dynamic gates:

| Gate Script / Mode | Contract Enforced |
| :--- | :--- |
| `python3 scripts/check_tests.py` | Parses all **276** `src/tests/fossil_test_*.f90` programs: forbids hardcoded `Are all tests passed? T` literals and requires an `error stop` guard within 5 lines of every computed verdict (`0` missing guards). |
| `fobis build --mode tests-gnu-debug --coverage` + `./scripts/run_tests.sh` | Runs all Tier-1 regression programs (including `fossil_test_amos`) under `-O0 -g3 -fcheck=all -finit-real=nan -std=f2018 --coverage`. |
| `./scripts/check_test_budgets.sh` | Enforces `<= 2.0 s` wall-clock runtime per Tier-1 test in debug-coverage mode (`fossil_test_amos` runs in `~0.48 s`). |
| `bash scripts/check_doc_snippets.sh` | Compiles and executes documentation snippets against `static/libfossil.a`, verifies landing gallery freshness (`gallery.py --check`), and runs `check_doc_coverage.py --strict` (`0` gaps, `0` missing files). |
| `python3 scripts/check_landing.py` + `fobis rule --ex makedoc` | Audits `README.md` and `docs/index.md` family metadata/link integrity, generates Formal API docs, and builds the full VitePress site with zero broken links or browser console errors. |
