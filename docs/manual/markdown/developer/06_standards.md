# 6. Coding standards, commits, technical debt

## 6.1 Coding standards

* **C++20**, `-Wall -Wextra -pedantic`, zero warnings. 4-space indentation, lines up to 120 characters, `#ifndef
  SIMC_<PATH>_H` include guards, the file path as the first comment line of every file.
* **Namespaces** `simc` and one sub-namespace per module (`simc::driver`, `simc::optics`, `simc::radiation`, ...).
  Classes `PascalCase`, functions and members `camelCase`, private members with a trailing `_`. Physics quantities keep
  their established short names (`delta`, `xptar`, `Em`, `sigcc`, `targ.Eloss`), so that code and documents use the
  same words; the containers that hold them have descriptive names (`main.arms.SP.p.delta`, `main.weights.sigcc`),
  and each field's comment names its Fortran variable.
* **Ownership**: `std::unique_ptr` for stages, value types for events and settings, references for collaborators that
  outlive the user, raw pointers only for optional non-owning collaborators (`StageContext`). RAII for files.
* **No global mutable state** (chapter 4 §4.8). Constants are `constexpr` (`SimcConstants.h`, `Units.h`).
* **One source per constant.** pi, twopi, degrad, the masses, alpha, hbarc, euler come from `simc/core/SimcConstants.h`
  (the constants.inc values); never re-type them in a source file, not even as a local `constexpr`. A Fortran routine
  that types its OWN, different literal (pi = 3.14159 or 3.1415928, the proton mass in GeV, ...) keeps that value in
  both modes, under one name in `simc/core/FortranLiterals.h` with the Fortran file:line; the source uses the name.
  Never replace one by the other: a constant computed differently (`4*atan(1)`, `Mp/1000`) is not the same double.
  The unit test `lint_constants` enforces this (exceptions, with a reason, in `tests/unit/lint_constants_allow.txt`,
  empty today). Spectrometer numbers are compared through `SpectrometerId` (`Is(code, SpectrometerId::HMS)`), not as
  raw integers.
* **One source for geometry and materials.** A spectrometer's geometry (aperture radii, collimator octagon and offsets,
  aperture z-positions, drift and transp lengths, aperture-plane rotations) lives in
  `simc/spectrometers/<arm>/<Arm>Geometry.h` (namespace `<arm>::geometry`), used by the kernel, the collimator, the
  layer table and the optics `ForwardChains`. Radiation lengths of the collimators and detector huts live in
  `simc/material/DetectorMaterials.h` (`material::x0`): one shared entry per Fortran value (air 30420, Mylar 28.7,
  aluminium 8.90, ...), and a named per-arm entry where an arm's Fortran uses a different number (SHMS aluminium 8.89,
  helium-bag Mylar 28.53, Kapton cathode 28.6, ...), each with its Fortran file:line. The hut constants headers
  (`<Arm>HutConstants.h`, the detector-stack positions and thicknesses) refer to these names. Copy the Fortran
  expression (`z_entr = 126.2e0 + z_off`), do not recompute it. The unit test `lint_geometry` rejects a re-typed
  radiation length or geometry number outside these homes.
* **Errors**: `FortranStop`, `NotPorted`, `std::invalid_argument` (configuration), `std::logic_error` (misuse); never
  `exit()` in library code.
* **Kernels**: keep the operation order and the random-number order of a kernel exactly. Do not "modernise" a kernel
  expression: refactor around it and prove that nothing changed with the regression tests (chapter 2 §2.6), the golden
  set (`validation/scripts/p153_golden.sh`) and the replay tests. A kernel follows the conventions of chapter 3 §3.6:
  named steps with their Fortran lines, one input struct and one result struct, an `enum class` for stop codes, tables
  for apertures, and fields of a role struct instead of copies of a routine. The numerical rules (no `std::pow(x, 2)`, which the unit test `lint_no_pow_square` enforces;
  `optics::powi` for integer powers; quad precision where required), the origin comments and the markers for
  behaviour that differs between the two modes are described in the [translation report](../../../translation/markdown/index.md),
  chapters 3-5.
* **Floating-point flags**: the build sets `-ffp-contract=off` explicitly; `-march`, `-ffast-math`, `-Ofast`,
  `-ffp-contract=fast` and `-mfma` are forbidden in every CMake file (unit test `lint_build_flags`), because they
  change results at the last bit and the identity tests of both modes are bitwise.
* **Interfaces** carry physics: return values or result structs instead of output arguments, `std::optional` or a flag
  for "written or not", 0-based arrays (with a comment where a kernel keeps another convention).
* **Corrections of Fortran bugs**: each one is a field of `CompatPolicy`, read where the behaviour differs, never the
  mode itself (chapter 3 §3.8).
* **Tests** for every change: a driver run for a new plug-in, a test on fixed inputs for a new kernel, a both-mode test
  for a new `fortran_compat` behaviour, an identity check for a refactor, the docs tests for new public headers.
* **Units**: internal units in all interfaces; the unit in a `///` comment on every member that has one.

## 6.2 Commits and working rules

* The working branch is `dev` of the SIMC++ repository; releases are tags on it, and `main` follows the releases.
  Never force-push, never rewrite history, never discard changes you did not make. Several people or agents may work
  in the same worktree: `git add <your paths>` only, never `git add -A`.
* Commit message: `[<task>] (<n>) <what>`, where `<task>` names the task and `<n>` is the commit number within the
  task, with the attribution lines required by the session at the end. Commit early and often: small commits make a
  regression easy to find with `git bisect`.
* At the end of a task: `tools/check_all.sh --commit <hash> --label <task>` (chapter 2 §2.7) and quote its
  `simc_runs/index.tsv` line in the report.
* The Fortran reference data (`$SIMC_REFERENCE`) and the directory of shipped inputs are read-only. New references
  are produced by the reference process described in the translation report.
* Do not delete run folders in `simc_runs/` or baseline folders; only reproducible build output and git-tracked files
  may be removed.
* Decisions and validation evidence are recorded in the project-control notes, which are not part of this
  repository.
* **Every behaviour change adds a history row.** A commit that changes what SIMC++ does compared with the Fortran SIMC
  adds one row to `docs/common/history.csv` (§6.6) in the same task: a corrected bug, a refused input, a new default,
  an output change, a native feature, a change of `--fortran-compat`, or a change of a public interface that plug-in
  authors must follow.

## 6.3 Known technical debt

* Reactions are only partly plug-ins: the set-up, the tree layout, the radiation set-up and the report titles are
  chosen from the `doing_*` flags (chapter 4 §4.1). `BuildRunSetup` is split by responsibility (src/setup:
  SetupReaction, SetupTheory, SetupLimits), not per reaction, so a new reaction that needs new set-up quantities edits
  src/setup.
* The arm numbers still drive logic outside the spectrometer plug-ins: the target-window materials in `hallc_cryo`,
  the `.geni` blocks and the default plug-in choice.
* Plug-ins are linked, not loaded at run time: an out-of-tree plug-in needs its own executable.
* `simc_compare` cannot skip run-level quantities (`--skip` acts on tree variables only). A `--skip-run` option would
  help when a known difference between the modes changes a run-level number such as the `.hist` wtcontr.
* The workers of `--threads N` are built one after the other (0.1-0.3 s each); `tgamma` remains the largest single
  cost of radiative runs (PERFORMANCE.md §4).
* `random_state_file` of the `.inp` is ignored (with a NOTE in the run log); the `ranlux` rng accepts a 25-integer
  state in JSON.
* Without `SIMC_REFERENCE_DIR`, `SIMC_FORTRAN_DIR` and `SIMC_BASELINE_DIR` (or the environment variables of the same
  names without `_DIR`) the tests that need them are skipped, with the reason in their output; under
  `tools/check_all.sh` they fail instead. After moving an installation, set `SIMC_DATA_DIR` or reinstall (chapter 3
  §3.9).
* Old baseline folders that no test uses any more stay in the baselines directory (67 folders, 0.9 GB in December
  2026); deleting them is the user's decision.

Open physics questions about the original program's behaviour (the expert list, the acceptance mode, the Delta weight)
are listed in the [translation report](../../../translation/markdown/06_catalogue.md).

## 6.4 Known loose ends

* The Doxygen comments of `include/` are complete for the public entities (CTest `docs_doc_coverage`); the `src/`
  files have origin comments but no Doxygen pages.
* `inp2json` writes a `"generator"` string that names the task of its first version instead of the SIMC++ version.
* The reference documents in `docs/manual/markdown/reference/` keep task identifiers in their status lines; they are
  not part of the PDF books.

## 6.5 Porting future upstream changes

SIMC++ follows one version of the official Fortran SIMC (JeffersonLab/simc_gfortran) at a time, now SIMC (October
2026). `UPSTREAM_SIMC` holds the followed commit and the deliberate exceptions. The procedure, and the first update from
SIMC (January 2026) to SIMC (October 2026), are in the translation report, chapter 7.

1. `tools/check_upstream_simc.sh` lists the newer upstream commits and the files they touch (needs `gh` or network git).
2. The Fortran impact analysis is done on a separate upstream checkout (never the frozen `simc_gfortran` tree): build,
   run old and new on the same inputs, classify each commit, produce `reference/runs/up_*` and L1 tables.
3. Port one coherent group per task on a branch of its own. Keep the code markers: an upstream fix of a catalogue
   finding becomes "fixed upstream in &lt;commit&gt;" in FORTRAN_DIFFERENCES.md, and `--fortran-compat` follows it.
   SIMC++ keeps one compat target (the followed upstream commit) and one tree layout. The old behaviour is not kept
   behind a switch: it stays reproducible with the release that followed the older version. (The option
   `--compat-target` of the first update was removed for this reason.) Mark the retired findings "retired" in
   FORTRAN_DIFFERENCES.md, do not delete them. New upstream bugs become new findings of that file.
4. Tests: add the new references to the RANLUX full-run list (`tests/l1/eep.cmake`, `ranlux_fullrun.sh`, which refuses
   a reference `.hist` of an older Fortran); point the tests of the old references at the new ones, or remove them when
   no equivalent exists; regenerate the regression baselines only with a proof that they differ just by the ported
   change (`validation/scripts/compare_baseline_sets.sh`).
5. Update `UPSTREAM_SIMC` (full sha, date, exceptions) so that the check script reports 0 newer commits, then the
   documentation in both editions (`tools/md2latex.py --write-sources --chapter ...`, catalogue generator) and the
   PDFs.

## 6.6 Recording behaviour changes (history of changes relative to the Fortran)

The user-manual appendix "Changes relative to Fortran SIMC" ([CHANGES_FROM_FORTRAN.md](../user/CHANGES_FROM_FORTRAN.md))
is generated from one file, `docs/common/history.csv`; its header comment defines the columns and the allowed values.

1. Add one row per change, after the last row of the release it will ship in (`dev` until the next release tag), in
   git order: `type` (fix, default, input, output, feature, compat, kept), the id (the FORTRAN_DIFFERENCES.md id of a
   finding, else the decision or task id), one plain sentence for the change and one for the user-visible effect,
   `modes` (default, compat, both, new), the task id, and the date and short hash of the commit that ships the change
   (commit first, then add the row in a follow-up commit of the same task). A Fortran behaviour that is kept in both
   modes on purpose and matters to users gets a `kept` row.
2. Run `python3 -I tools/gen_history.py`: it rewrites the generated blocks of the appendix in both editions (the prose
   around them is edited by hand). `ctest -L docs` runs `docs_history`, which fails when the blocks are out of date and,
   inside a git work tree, when a commit does not exist, its date differs, or it first shipped in another release.
3. At a release: add a `release` row (tag name, description, tag commit and date) before the rows of the new release,
   move the `dev` rows under it, re-run the script and rebuild the user-manual PDF.

