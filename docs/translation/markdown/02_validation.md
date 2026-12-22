# 2. Validation framework

SIMC++ is validated against the Fortran at four levels. A fifth check, C++ against C++, proves that a refactor changed
no output. The project keeps a validation record outside the source tree: for every task it lists the date, the
Fortran reference, the C++ run, the commit, the metrics, the tolerance and the verdict.

| level | question | Fortran side | C++ side |
|---|---|---|---|
| L1 tables | does one routine give the same numbers on fixed inputs? | harness drivers → `reference/functions/<routine>/` | `tests/l1/test_l1_*.cpp` (label `l1`) |
| replays | does the whole chain give the same numbers on the Fortran's own random stream? | capture programs (`ld --wrap` recorders) → `reference/functions/event_capture*`, `reference/runs/*_cap` | `l1_*_replay_*` (labels `l1;replay`) |
| RANLUX full runs | is a complete run identical to the Fortran run of the same seed? | `reference/runs/<tag>/` (.inp .hist .geni .gen .root) | `l1_simcrun_ranlux_*`, `regression_upstream_*` |
| L2 | is the run statistically the same (the acceptance test)? | `reference/runs/<tag>_A`, `_B` | `simc_compare` |
| identity | did a refactor change any output? | none | `regression_*`, `p153_golden.sh` |

![The validation ladder: single routines on fixed inputs, the whole event chain on the random numbers of the original program, complete runs identical bit for bit, and complete runs compared statistically](../figures/validation_ladder.png)

## 2.1 The Fortran L1 harness and the tables

The Fortran test harness of the project lives next to the reference data. It links the **unmodified** SIMC object
files, built with the SIMC Makefile flags, with one driver program per routine (`<group>/drv_<routine>.f`). A driver
reads `input.txt`, fills the arguments and the COMMON fields **by column name**, calls the routine and writes
`output.txt`. Only the fortran-reference agent runs the harness. SIMC itself is never modified or rebuilt. The
conventions are in `reference/functions/README.md`.

Table format (`reference/functions/<routine>/`):

* `input.txt` and `output.txt` are whitespace-separated. The first line is a header with the column names, and `#`
  starts a comment line. There is one row per point, in the same order in both files. `output.txt` repeats the input
  columns and appends the outputs.
* Numbers are written as `%24.16E` or `ES24.16E3`: 17 significant digits, so the conversion from text to double is
  exact. Integer controls are written as reals.
* Structure fields are named `<member>_<submember>` (`e_theta` is `vertex%e%theta`). `gen_*` columns document the grid
  generator.
* The units are the internal units of SIMC: MeV, MeV/c, MeV², rad, cm.
* `README.txt` gives the routine, its file:lines, every COMMON field read, the units, the grid and notes.
  `driver.log` holds the standard output with the warnings. `check_*` files hold cross-checks against archived SIMC
  runs.

Variants:

* `<routine>_fixedrng/`: the random numbers are scripted through the columns `u1..uK` (grnd) and `g1..gK` (gauss1),
  with the outputs `n_unif`, `n_gauss` and `rng_err`. Harness stubs (`common/rng_stub_*.f`) replace grnd and gauss1.
* `distributions/`, `rad_distributions/`, `mc_distributions`: the real generator, with summary statistics and
  histograms, for routines whose random structure is checked statistically.
* `<x>_state/`: the COMMON state that a configuration leaves, e.g. `pion_state`.

## 2.2 The C++ L1 runners

`tests/l1/L1Runner.{h,cpp}` (namespace `simcl1`) provides `Table::load`, `Row` (columns by name), `ColumnSpec {name,
rel_tol, abs_tol}`, `compare(in, ref, cols, adapter)` and `report`. A column passes if |rel| ≤ rel_tol or |abs| ≤
abs_tol. The runner first checks that the input columns repeated in `output.txt` are bit-identical to `input.txt`; this
guards against a stale table. It then reports per column: the maximum |rel| and |abs|, the worst row, the number of
bitwise-equal rows and the NaN mismatches. The exit status is 0 for a pass, 1 for a failure and 77 for a missing table
(CTest SKIP).

A routine needs an adapter: given one input row, it evaluates the C++ and fills the output columns. Fixed-RNG tables
feed `ScriptedRandom` with the `u*` and `g*` columns of the row and also compare the number of draws. `ScriptedRandom`
has two modes: `Scripted` behaves like the harness stubs; `Algorithm` runs the real gauss1 on the scripted uniforms.
The default tolerance is bitwise, or 1e-12 relative; a test that needs more says why in its `.cmake` file. There is one
`.cmake` file per module (`tests/l1/{material,radiation,hms,pion,...}.cmake`). `tests/l1/CMakeLists.txt` includes them
and labels every test `l1`, plus `replay` for names with `_replay_`. The data-file tests (`l1_*_data_files`) check the
md5 sums of the copies of the Fortran data files in `data/`.

## 2.3 Captures and replays

A capture is an unmodified SIMC program linked with `ld --wrap` recorders (e.g. `cap_simc` of the harness). The real
routines run unchanged. The wrappers log every random number in `cap_rng.txt`: the try number, the phase, the kind
(grnd or gauss1), the value, and the number of grnd calls inside each gauss1. They also log the inputs and outputs of
selected routines per try (`cap_generate.txt`, `cap_complete_ev.txt`, `cap_montecarlo.txt`, ...). `montecarlo` cannot
be wrapped, because it is defined in the same object file as its caller; its outputs are recorded at the next wrapped
call. Captures exist for H(e,e'p) (`event_capture/{norad,rad,phsp,phsp_tries}`), D/A(e,e'p), the pion collimator and
decay calls, pion, kaon, Delta, SIDIS, rho, SOS, HRS, the calorimeter and the target field
(`reference/runs/p15f2_poltar_cap`). Files larger than 5 MB are compressed (`.txt.xz`).

Replays (tests/l1/test_l1_driver.cpp, test_l1_simcrun.cpp and the per-reaction test files) come in three kinds.

* **Per routine** (`l1_replay_event_capture_*`): every captured call of generate, complete_ev, ... is evaluated again
  from its recorded inputs.
* **montecarlo** (`l1_montecarlo_replay_*`): `MonteCarlo::run` on every captured try, with the captured random numbers
  of montecarlo.
* **Full run** (`l1_simcrun_replay_*`): `SimcRun` in compat mode, with `setRandom(ScriptedRandom)` fed with the whole
  captured stream. The tree, the bookkeeping of every try, the normalisation and the `.hist`, `.geni` and `.gen` files
  must equal the Fortran.

## 2.4 RANLUX full-run identity

The RANLUX port (`"rng": {"type": "ranlux"}`) reproduces the Fortran stream bit for bit. It is seeded from the
`random_seed` of the `.inp`, as at simc.f:114. With this generator and the compat mode, a SIMC++ run reproduces a
Fortran run without any capture. `tests/l1/ranlux_fullrun.sh <simc++> <simc_root_identity> <ref_run_dir> <run>
<workdir>` runs it and requires:

* the `.hist` identical except the lines with the start and end times;
* the `.geni` and `.gen` identical;
* the `h10` tree identical bit for bit (`simc_root_identity`).

It then runs the default mode and checks that its `.geni` agrees with its own summary JSON. The CTests are
`l1_simcrun_ranlux_*`.

The reference runs are runs of SIMC (October 2026): the reference inputs of the translation, re-run with that version
(`reference/runs/u59_*`), and the inputs added for the update (`reference/runs/up_*`). The script
`validation/scripts/u3_upstream_identity.sh` decides from each reference what can be compared:

* a full run: `.hist`, `.geni`, `.gen` and every tree column;
* a copy with `Nntu = 0`, which writes no tree;
* the π0 run with the target field: its 84 tree columns overflow the Fortran arrays of 80, so the tree is compared with
  the Fortran `.bin` file itself, columns 1-80 (`simc_root_identity --bin`);
* the kaon runs with `Nntu = 1`, which STOP in the Fortran: SIMC++ runs them, and its `.hist`, `.geni` and `.gen` must
  equal the `Nntu = 0` copy;
* the Fortran STOPs that SIMC++ reproduces, with the partial tree of a STOP compared through `--ngen`;
* the inputs with the old parameter names.

The CTest label `regression_upstream` (also `slow`) runs a representative subset and every shipped input. The rho runs,
which take two hours, are checked on their first 2000 events (`--ngen 2000`, `simc_root_identity --first 2000`). The L2
comparison of the default mode against the same references is `validation/scripts/u3_l2_corrected.sh`.
`tests/fortran_diff/cli_shipped_inputs.sh` covers the shipped inputs that the Fortran itself does not run as shipped:
old parameter names that lead to the same STOP, `spect_mode = 2`, rho on A = 4, and others.

When an L2 comparison in compat mode flags a quantity, the first check is a RANLUX run with the same seed. If that run
is identical to the Fortran, the flag was a statistical fluctuation.

## 2.5 simc_compare (L2)

`validation/` is its own CMake project (`simc_compare`, `simc_mode_diff`), documented in
[validation/README.md](../../../validation/README.md). Sources: simc_compare.cpp (command line, loading, exit status),
CompareCommon.{h,cpp} (configuration, tree, records, normalisation), CompareRunLevel.cpp, CompareTreeLevel.cpp,
CompareReport.cpp (verdict, summary.txt and summary.json, PDF), RunSummary.{h,cpp} (reads a summary JSON or a
`.hist` and `.geni`), Stats.

```
simc_compare --a <run A> --b <run B> --out DIR [--config CFG.json] [--mode-a compat|corrected] [--mode-b ...]
             [--skip v1,v2] [--nbins N] [--prefer-hist] [--no-pdf] [--expect PASS|FAIL|IDENTICAL]
```

A run is given as a `.summary.json`, a Fortran `.hist` (with its `.geni` and `.root`), a `.root` or a directory.

* **Run level.** The acceptance Ncontribute/Ntried (two-proportion z test). The fraction `Nco_no_rad_prot`. Every stop
  counter (binomial pull) and, per spectrometer, a 2×K homogeneity χ² of its counters. The weighted yield per tried
  event (variance of the mean of the N per-try weights). `wtcontr`, `AVERAGE.sigcc`, and `normfac` for information.
  The deterministic scalars (`sigcc_central`, charge, `targetfac`, luminosity, `genvol`, `Ngen`) must be equal within
  the print precision of the `.hist`; a mismatch is a gross failure.
* **Tree level**, for every branch present in both runs. `chi2_abs` compares the weighted histograms normalised per
  tried event, so it tests shape and normalisation. `chi2_ww` is the Gagunashvili weighted/weighted test, `chi2_uu`
  the unweighted test, and `ks_w` the unbinned weighted Kolmogorov-Smirnov test with effective sizes. Non-finite
  entries are counted and excluded. Constant branches are compared as constants.
* **Verdict.** Of the N counted tests, F have p < α = 0.01; such a test is **flagged**. The verdict is PASS if
  P(X ≥ F | Binomial(N, α)) ≥ 1e-3 and there is no gross failure (no deterministic mismatch, no p < 1e-5). The tests are
  correlated, so the binomial count is approximate.
* **The error of `wtcontr`.** The `.hist` value `wtcontr` sums only the events that pass `pass_cuts`
  (simc.f:236-248, 318-320). Its relative error is therefore that of the pass_cuts subset of the tree, not of the whole
  tree yield. The whole-tree error underestimated it (SIDIS: 0.415 instead of 0.58). The tool rebuilds the cut window
  from the edges (SPedge) and the slops printed in the `.hist`. The hadron delta maximum depends on the mode. The
  Fortran and the compat mode use the electron limit `SPedge%e%delta%max` (a Fortran bug, catalogue row 1); the
  default mode uses the hadron limit. The tool takes the mode from `run.fortran_compat` in the summary JSON, else from
  `--mode-a/--mode-b`; a Fortran `.hist` counts as compat. It prints a warning when the subset does not reproduce the
  run's own `wtcontr` within 0.2 %, which usually means a wrong mode.
* **Expected outcomes.** Compat mode against the Fortran: PASS, and identical with RANLUX and the same seed. Default
  mode against the Fortran: **consistent with the Fortran**, except for the quantities that a correction changes,
  which show an **intended difference** of measured size. FORTRAN_DIFFERENCES.md §7-§17 lists them per reaction. A
  difference that is repeatable and that no documented correction explains is an **unexplained difference**: the only
  outcome that counts as a failure. `simc_compare` has no option yet to skip run-level quantities.

The L2 scripts are in `validation/scripts/` (`p10_kaon_l2.sh`, `p11_delta_l2.sh`, `p12_sidis_l2.sh`, `p13_rho_l2.sh`,
`p14_*_l2.sh`, `p15_spect_mode_l2.sh`, `p15b_field_l2.sh`, `p154_l2.sh`, `u3_l2_corrected.sh`, and `rt2/` for the
comparison of the four external H(e,e'p) inputs). Their outputs are in the run archive and in
`reference/comparisons/`.

## 2.6 Regression baselines (C++ against C++)

* `tests/regression/output_identity.sh SIMCPP ROOT_IDENTITY INPUT SEED RUN_NAME BASELINE_DIR WORK_DIR [args]` runs
  `simc++ INPUT --seed SEED --run-name RUN_NAME -o WORK_DIR --quiet [args]`. Every output must equal the baseline: the
  `.root` trees and histograms bit for bit (`simc_root_identity`, ROOT dates ignored), the `.hist .geni .gen
  .summary.txt .summary.json` files as text apart from time stamps, and the same set of files. The families are
  H(e,e'p) with and without radiation and phase space, D and Fe-56 (e,e'p), pion, kaon, Delta, SIDIS, rho, the
  calorimeter, and the four external H(e,e'p) inputs. Each runs in compat mode (`regression_identity_*`) and in the
  default mode (`regression_corrected_*`). The baselines are in `SIMC++_Project/baselines/<prefix>_<family>_s4242/`;
  the cache variables `SIMC_*_BASELINE_COMMIT` of tests/regression/CMakeLists.txt give the prefix.
* `regression_alloff_all_equals_compat_<input>` runs the default mode with every correction switched off and requires
  the same outputs as the compat mode (tests/regression/alloff_vs_compat.sh). This proves that every difference between
  the two modes goes through a named correction (chapter 5).
* `validation/scripts/regen_baselines.sh [--commit REV] [--tag TAG] [--only SUBSTR]` builds REV in a clean worktree. It
  writes **new** folders `<rev>_<tag>_<suffix>/` with a README.txt (command, toolchain line) and MD5SUMS, and never
  overwrites a folder. Then update the `*_COMMIT` cache defaults in tests/regression/CMakeLists.txt. Regenerate only
  when an output change is intended (a correction, a new summary key) or after a toolchain update (chapter 4).
* `validation/scripts/compare_baseline_sets.sh <simc_root_identity> <baselines dir> <new prefix> <map file>` proves that
  a regenerated set differs from the previous one only by allowed added summary keys (map file:
  `validation/scripts/p151_baseline_map.txt`).
* `validation/scripts/p153_golden.sh make|check` makes a golden set of 20 inputs in both modes plus one `simc_compare`.
  The inputs cover every reaction family, every arm type and the target field. `check` compares two sets file by file
  (326 files). Use it before and after any refactor or optimisation that should change nothing.

## 2.7 Adding a new Fortran reference, end to end

1. **Specify** what is needed and ask the director, who asks the fortran-reference agent. Give the routine
   (file:lines), the input grid (columns, units, ranges with edge cases), the COMMON state to set (or the `.inp` that
   sets it), the output columns, and whether random numbers are involved (fixed-RNG table or capture). For a run, give
   the `.inp` parameters, the seed, `ngen`, and the A and B runs for L2. Never fabricate a reference with the C++
   itself.
2. The fortran-reference agent writes the driver and the grid in the harness and regenerates byte-reproducibly. It
   publishes `reference/functions/<routine>/` (README.txt with every COMMON field read) or `reference/runs/<tag>/`,
   and a findings report.
3. **C++ test.** Write an adapter in the module's `tests/l1/test_l1_<module>.cpp` with the L1 runner, and a CTest in
   `tests/l1/<module>.cmake` with `SKIP_RETURN_CODE 77` and the tolerance. For a run, add a RANLUX full-run test
   (`ranlux_fullrun.sh`) or a `regression_upstream` folder; for L2, a script in `validation/scripts/`.
4. **Evidence.** Keep the run folder (`SIMC++_Project/tools/run_simc.sh ... --label <task>` or `tools/check_all.sh`)
   and the metrics; the director records them. Findings go to FORTRAN_DIFFERENCES.md (chapter 5); the catalogue of
   chapter 6 is generated from it.
