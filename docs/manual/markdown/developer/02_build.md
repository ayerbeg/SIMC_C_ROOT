# 2. Build system

## 2.1 Requirements and a build

The build needs:

* a C++20 compiler (gcc 16.2.1 on the reference machine);
* CMake 3.15 or newer (3.29 or newer for the toolchain hint printed by a failing L1 test);
* ROOT 6.40 or newer, with the components Core, Tree, Hist, RIO and TreePlayer;
* nlohmann/json 3.9 or newer (CMake fetches version 3.11.2 when it is not installed);
* Threads, Python 3 (only for the `docs` tests) and `xz` (for the compressed captures of the replay tests).

The manuals use this layout (the same as the user manual's installation chapter):

| variable | example | content |
|---|---|---|
| `$SIMCPP_SRC` | `~/src/simcpp` | the SIMC++ source tree |
| `$SIMCPP_BUILD` | `~/build/simcpp` | a build directory |
| `$SIMCPP_PREFIX` | `~/opt/simcpp` | an installation (`bin/`, `lib/`, `include/`, `share/simc/data`) |
| `$SIMC_FORTRAN` | `~/src/simc_gfortran` | the Fortran SIMC tree (optional, validation only: its `infiles/` are test inputs) |
| `$SIMC_REFERENCE` | `~/simc_reference` | the Fortran reference data (optional, validation only) |
| `$SIMC_BASELINES` | `~/simc_baselines` | the C++ regression baselines (optional, validation only) |

```bash
export LD_LIBRARY_PATH=$ROOTSYS/lib          # the ROOT 6.40 install; no other ROOT or libtbb in the path
cmake -S $SIMCPP_SRC -B $SIMCPP_BUILD -DCMAKE_PREFIX_PATH=$ROOTSYS -DCMAKE_BUILD_TYPE=Release
cmake --build $SIMCPP_BUILD -j8
ctest --test-dir $SIMCPP_BUILD -j8 --output-on-failure -LE slow    # everything except the long tests
```

Without the validation data every test that needs it is skipped (exit 77, "Skipped"); with them, add
`-DSIMC_REFERENCE_DIR=$SIMC_REFERENCE -DSIMC_FORTRAN_DIR=$SIMC_FORTRAN -DSIMC_BASELINE_DIR=$SIMC_BASELINES` (or export
`SIMC_REFERENCE`, `SIMC_FORTRAN`, `SIMC_BASELINES` before the first configure: they are the defaults).

Flags: `-Wall -Wextra -pedantic` everywhere (the build has 0 warnings; keep it so), the explicit `-ffp-contract=off`,
Release `-O3 -DNDEBUG`. **Do not add `-march=native`, `-ffast-math`, `-Ofast` or `-ffp-contract=fast`** (the unit test
`lint_build_flags` rejects them): FMA contraction and value-unsafe optimisations change the
floating-point results and break every bitwise reference test (the numerical rules are in the
[translation report](../../../translation/markdown/04_numerics.md)).

The comparison tool `simc_compare` is a separate CMake project in `validation/` (its own build directory and CTest
suite; the statistics are documented in [validation/README.md](../../../../validation/README.md)).

## 2.2 Layout and targets

The top-level `CMakeLists.txt` defines the ROOT-free core library and the tools, then adds one `CMakeLists.txt` per
module (so that parallel tasks never edit the same file):

| target | type | sources | content |
|---|---|---|---|
| `simcfw` | STATIC | src/core, src/input, src/output/{NtupleLayout,SummaryJson} | parameters, RunSetup, SpectrometerId, DataPath, `.inp` reader, ntuple layout, summary JSON (ROOT-free) |
| `simcfw_random` | STATIC | src/core/random | `Mt64Random` ("mt64"), `RanluxRandom` ("ranlux"), `ScriptedRandom`, `Gauss1` |
| `simcfw_root` | OBJECT | src/output/{RootTreeSink,RunSummarySink,GenHistSink} | sinks `root_tree`, `run_summary`, `gen_hist` |
| `simcfw_physics` | OBJECT | src/physics/{proton,nuclear} | models `sigep`, `deforest*`; spectral functions `theory`, `benhar` |
| `simcfw_material` | OBJECT | src/material | target `hallc_cryo`, material `simc_material` |
| `simcfw_kinematics`, `simcfw_setup` | STATIC | src/setup | `loren`, angles; `BuildRunSetup` (run set-up) |
| `simcfw_optics` | STATIC | src/optics | COSY engine, forward chains, `lfit`, target field |
| `simcfw_hms`, `_shms`, `_sos`, `_hrs`, `_calo` | OBJECT | src/spectrometers/* | the spectrometer plug-ins and kernels |
| `simcfw_pion`, `_kaon`, `_delta`, `_sidis`, `_rho` | OBJECT | src/physics/* | cross sections and their `IPhysicsModel` plug-ins |
| `simcfw_radiation` | OBJECT | src/radiation | `simc_rad` and the radiation kernel |
| `simcfw_reactions`, `simcfw_reactions_{pion,kaon,delta,sidis,rho}` | OBJECT | src/reactions | beam `standard`, the reactions, `EventChain` kernels |
| `simcfw_driver` | STATIC | src/driver | `SimcRun`, `MonteCarlo`, report, pipeline, command line |
| `simcfw_driver_sinks` | OBJECT | src/driver/ReportSink.cpp | sink `fortran_hist` |
| `simcpp` (output name `simc++`) | executable | tools/simc_main.cpp | `return simc::driver::CommandLineMain(argc, argv);` |
| `inp2json`, `hist2json` | executables | tools/ | `.inp` → JSON; `.hist` text report → summary JSON |
| `simc_root_identity` | executable | tests/regression/root_identity.cpp | bitwise comparison of trees/histograms (ignores ROOT dates) |
| `simc` / `SIMC::simc` | INTERFACE | — | everything a complete run links (the installed package's target) |

`SIMC_DRIVER_LIBS` (a cache variable set in src/driver/CMakeLists.txt) lists every library of a complete run. A test or
a program that runs the driver links `${SIMC_DRIVER_LIBS}`.

## 2.3 OBJECT libraries and registration

Plug-ins register themselves by name during static initialisation (`SIMC_REGISTER`, core/Registry.h, chapter 3). The
linker drops an object file of a static archive that nothing references, so **every library that contains a
`SIMC_REGISTER` line is an OBJECT library** and is linked directly by the executable. The exception is
`simcfw_random` (STATIC): `SimcRun::initialise` constructs `Mt64Random` / `RanluxRandom` directly when the registry
does not contain them, which pulls their object files (and so their registrations) in (`SimcRun::createStages`).

The objects of an OBJECT library reach only targets that link it *directly*. The INTERFACE target `simc` therefore
passes them explicitly as `INTERFACE_SOURCES` (`$<TARGET_OBJECTS:...>`), in the build tree and in the installed package
(top-level CMakeLists.txt, "Installation"). This is what lets an out-of-tree executable that links `SIMC::simc` get
every built-in stage without whole-archive flags.

A new module: add `src/<module>/CMakeLists.txt` with an OBJECT library if it registers plug-ins (STATIC otherwise),
`add_subdirectory` it in the top-level file, and append it to `SIMC_DRIVER_LIBS` (chapter 4).

## 2.4 Options and cache variables

| variable | default | meaning |
|---|---|---|
| `SIMC_BUILD_EXAMPLES` | ON | build `examples/` and link the example plug-ins (`ideal_box`) into `simc++` |
| `SIMC_REFERENCE_DIR` | env `SIMC_REFERENCE`, else empty | reference data of the reference tests; empty or absent: those tests are skipped (exit 77) |
| `SIMC_FORTRAN_DIR` | env `SIMC_FORTRAN`, else empty | directory whose `infiles/` provide the shipped test inputs (read-only); empty: skipped |
| `SIMC_BASELINE_DIR` | env `SIMC_BASELINES`, else empty | C++ regression baselines; empty: skipped |
| `SIMC_STRICT_TEST_DATA` | OFF | ON (set by `tools/check_all.sh`): a missing data directory stops the configuration and exit 77 is a test failure, not a skip (`cmake/SimcStrictTestData.cmake`) |
| `SIMC_BASELINE_COMMIT`, `SIMC_<FAMILY>_BASELINE_COMMIT`, `SIMC_CORRECTED_BASELINE_COMMIT`, `SIMC_RT2_BASELINE_COMMIT` | set in tests/regression/CMakeLists.txt | the folder prefix of each baseline family: the commit that wrote the baselines and the toolchain tag, `<commit>_glibc243` (§2.6) |

`src/core/DataPath.cpp` is compiled with `SIMC_SOURCE_DATA_ROOT=<source>/data`, the last fallback of the data directory
(chapter 3 §3.9).

## 2.5 Tests and CTest labels

Tests are grouped by directory and labelled. A test can have several labels. The counts are those of the full suite
in December 2026 (519 tests in all).

| label | where | what | tests |
|---|---|---|---|
| `unit` | tests/unit, tests/fortran_diff | parameters, `.inp` reader, sinks, summary and `hist2json`, stage headers and registry, the compat policy, the lints (below) | 98 |
| `l1` | tests/l1 | L1 tables (bitwise or a stated tolerance), replays, full runs compared with the Fortran references | 292 |
| `replay` | tests/l1 | subset of `l1`: the complete `MonteCarlo` or `SimcRun` driven by a recorded random stream (`ScriptedRandom`; names with `_replay_`), and the RANLUX full runs (`l1_simcrun_ranlux_*`) | 62 |
| `upstream_layout` | tests/l1 | subset of `replay`: the RANLUX full runs against references of SIMC (October 2026), tree included | 14 |
| `cli` | tests/l1, tests/fortran_diff, tests/unit, examples | the `simc++` command line: `.inp` against JSON, refusals, retired options, `--tree-names`, `--pipeline` | 22 |
| `fortran_diff` | tests/fortran_diff | one test per behaviour that differs between the default and the compat mode, run in both modes; input refusals | 54 |
| `regression` | tests/regression | output identity against the C++ baselines in both modes (§2.6), the RT2 baselines, and the runs with every correction switched off, which must equal the compat mode | 61 |
| `regression_upstream` | tests/regression | full-run identity against the references of SIMC (October 2026) in `reference/runs/u59_*` (`validation/scripts/u3_upstream_identity.sh`: every shipped input and the upstream validation runs; also `slow`) | 49 |
| `threads` | tests/regression | `--threads N` reproducibility, `--threads 1` equal to the sequential loop, refusals, corrections switched off with threads | 7 |
| `examples` | examples | the example plug-ins through the complete driver | 5 |
| `package` | examples | install into a temporary prefix, out-of-tree plug-in build with `find_package(SIMC)`, run | 1 |
| `slow` | several | long tests (distributions, shipped suite, upstream runs) | 73 |
| `docs` | tests/user_manual, tests/developer_manual, docs/ | the manuals and notes: parameter reference, header coverage, verbatim snippets, Markdown links, history table, Doxygen coverage, PDF builds | 15 |

`ctest -L l1`, `ctest -LE slow`, `ctest -R replay_pion` select subsets. Tests return 77 (`SKIP_RETURN_CODE`) when
their reference input is missing. The L1 and fortran_diff tests run through `tests/toolchain_guard.sh`
(`CMAKE_TEST_LAUNCHER`). On a failure it prints the toolchain of the references (`reference/TOOLCHAIN.txt`) next to
the current one, because a libm update changes bits. What each reference test proves is described in the
[translation report](../../../translation/markdown/02_validation.md).

**Lints.** Four unit tests read the sources instead of running code:

| test | it rejects |
|---|---|
| `lint_no_pow_square` | `std::pow(x, 2)` and similar integer powers through `pow` (use `x * x` or `optics::powi`) |
| `lint_constants` | a physical constant or a Fortran literal typed in a source file instead of taken from `SimcConstants.h` or `FortranLiterals.h` (chapter 6 §6.1) |
| `lint_build_flags` | `-march`, `-ffast-math`, `-Ofast`, `-ffp-contract=fast` and `-mfma` in any CMake file |
| `lint_geometry` | a spectrometer geometry number or a radiation length typed outside its geometry or material header (chapter 6 §6.1) |

The `docs` label has lints of the same kind for the documents: `docs_no_machine_paths` (no path of a developer's
machine in a tracked file) and `docs_physics_template_lint` (the physics-note template).

The `simc_compare` project has its own suite (`cmake -S validation -B vbuild && cmake --build vbuild && ctest
--test-dir vbuild`, 31 tests). It covers a run compared with itself, two Fortran references compared with each other,
the sensitivity (radiative against non-radiative runs, a shifted `hsdelta`), JSON against `.hist`, empty trees, NaN
entries, the wtcontr subset and the mode detection.

## 2.6 Regression baselines

A baseline is the set of output files (`.root`, `.gen.root`, `.hist`, `.geni`, `.gen`, summary) that one SIMC++
commit wrote for one input, seed 4242 and a fixed `ngen`, in one mode. A regression test runs the same command on the
current code and compares every file: the trees with `simc_root_identity` (bitwise, ignoring the dates in the ROOT file
header), the text files byte for byte except the time lines. The baselines live outside the repository, in
`$SIMC_BASELINES/<commit>_<toolchain>_<family>_<input>.../`; each folder has a `README.txt` (commit, command,
toolchain) and `MD5SUMS`.

The families:

* `regression_identity_*` (compat mode) and `regression_corrected_*` (default mode) for each reaction family (H(e,e'p),
  phase space, D and A(e,e'p), pion, kaon, Delta, SIDIS, rho, calorimeter);
* the **RT2 baselines**: the four Hall C H(e,e'p) inputs of the December 2026 comparison with the Fortran, 20000
  events, compat mode with RANLUX (`regression_identity_rt2_*`) and default mode (`regression_corrected_rt2_*`). That
  comparison found compat mode identical to the Fortran and default mode consistent with it, so these baselines
  freeze a validated state. A change that reproduces them needs no new comparison with the Fortran;
* `regression_alloff_all_equals_compat_*` (14 inputs: every family and the RT2 inputs): the default mode with every
  correction switched off must give the files of the compat mode, byte for byte apart from the time stamps. This
  proves that no code path still reads the mode instead of its correction (chapter 3 §3.8).
  `regression_rt2_alloff_equals_compat_*` is the earlier form of this check for the RT2 inputs. It switches off only
  the three corrections that change the events or the wtcontr of those runs, and it allows the `.hist` and `.geni`
  lines of the text corrections to differ.

**When to regenerate.** Never for a refactor: a refactor must reproduce every baseline. Regenerate a family only when
an output changes on purpose (a new correction, a new output column, a toolchain update), and then:

1. write new folders with `validation/scripts/regen_baselines.sh --commit <rev> --only <family>`. The script builds the
   commit in a clean worktree, runs exactly the command of the test and refuses to overwrite an existing folder;
2. prove that the new folders differ from the old ones only by the intended change:
   `validation/scripts/compare_baseline_sets.sh` compares two sets file by file and allows only the keys and tree
   leaves you name. For a correction, the old folders must also be reproduced by the new code with that correction
   switched off (`--settings` with `"corrections": {"<key>": false}`);
3. point the `*_BASELINE_COMMIT` variable of the family to the new prefix, and state in the comment above it what
   changed and how it was proved. Keep the old folders.

If a change alters the default-mode results of the RT2 inputs on purpose, repeat the full comparison with the Fortran
(statistics over several seeds, as in the translation report) before regenerating the RT2 baselines.

## 2.7 `tools/check_all.sh`

The acceptance check of every change: a clean build of everything plus both test suites, logged.

```bash
TMPDIR=<large scratch dir> ROOTSYS=<ROOT install> tools/check_all.sh --commit <hash> --label <task>
```

* Paths: ROOT from `$ROOTSYS` (else `root-config --prefix`); the validation data from the environment variables
  `SIMC_REFERENCE`, `SIMC_FORTRAN`, `SIMC_BASELINES`, or, for those not set, from the untracked file `check_all.env` in
  the project directory (the parent of the source tree; shell syntax, one `NAME=path` per line). Nothing machine-specific
  is committed. check_all configures with `-DSIMC_STRICT_TEST_DATA=ON`: missing data is an error, not a skip (a refactor
  must not "pass" with the identity tests not run), and the run is FAIL if ctest reports any skipped or not-run test
  (`summary.md` gives the count); `git.txt` records which data were used.

* `--commit REV` builds a clean detached worktree of REV (use it whenever other agents have uncommitted work).
* It takes the same lock as the run wrapper `run_simc.sh` (`simc_runs/.lock`), so runs are serialised; check `ps`
  first.
* It writes `<project>/simc_runs/<timestamp>_check_<label>/` (the project directory is the parent of the source tree) (summary.md, git.txt with the toolchain
  fingerprint, build.log, tests.log, val_build.log, val_tests.log), removes the build trees, and appends one line to
  `simc_runs/index.tsv`: `run_id overall build run tests seconds config` (`build` and `tests` are
  `<main>/<validation>` exit codes; config `check_all@<commit>`). The exit code is 0 only if both builds and both
  suites pass. It runs every test including `slow`: about two and a half hours with all validation data on the
  reference machine.
* Use a `TMPDIR` on a large disk (the worktree and the build trees are created there).

## 2.8 The installed package

```bash
cmake --install build --prefix $HOME/simc
```

installs `bin/` (`simc++`, `inp2json`, `hist2json`, `simc_root_identity`), `include/simc` (the public headers,
**without** the `kernel/` directories), `lib/simc` (static libraries) and `lib/simc/objects` (the objects of the
OBJECT libraries), `lib/cmake/SIMC` (`SIMCConfig.cmake`, `SIMCConfigVersion.cmake`, `SIMCTargets.cmake`),
`share/simc/data` (COSY maps, tables, spectral functions, field map), `share/simc/docs`, `share/simc/examples`, and
`share/simc/cmake/SimcInstalledDataRoot.cpp`.

`find_package(SIMC 2.0)` (version compatibility `SameMajorVersion`) finds ROOT 6.40, nlohmann_json and Threads, and
provides `SIMC::simc` and `SIMC_DATA_DIR`. `SIMCConfig.cmake` adds the interface source `SimcInstalledDataRoot.cpp`
to `SIMC::simc`, compiled into the consumer with `SIMC_INSTALLED_DATA_DIR=<prefix>/share/simc/data`: it registers the
package's data directory at start-up (`simc::detail::SetInstalledDataRoot`), so a consumer program finds the installed
data without `--data-dir`. The CTest `package_out_of_tree_plugin`
(`examples/out_of_tree_plugin/package_check.sh`) proves the whole chain on every `check_all`.

## 2.9 Documentation targets

| target | needs | output |
|---|---|---|
| `doc` | doxygen (graphviz `dot` for the graphs) | API reference as HTML: `<build>/docs/doxygen/html/index.html` (open it in a browser) |
| `doc_pdf` | doxygen + pdflatex and the TeX packages listed in [docs/README.md](../../../README.md) | `<build>/docs/doxygen/SIMCpp_API_Reference.pdf` |
| `pdf` | xelatex, makeindex | the three books in `<build>/docs/` |

```bash
cmake --build $SIMCPP_BUILD --target doc      # HTML API reference
cmake --build $SIMCPP_BUILD --target doc_pdf  # API reference as PDF
cmake --build $SIMCPP_BUILD --target pdf      # user manual, developer manual, translation report
```

If doxygen is not installed, `doc` only prints a message. The HTML is not committed; the PDFs in `docs/*/pdf/` are
release copies to rebuild and re-commit when the sources change.
