# 1. Introduction

## 1.1 What SIMC++ is

SIMC++ is a Monte Carlo program for coincidence electron-scattering experiments A(e,e'X) with magnetic spectrometers.
It covers the spectrometers of Jefferson Lab Hall C and the two HRS of Hall A. It generates events only in the part of
phase space that the spectrometers can see, and it weights each event with a physics model. Each event goes through
five steps:

* **beam and target**: the beam energy spread, the beam size and raster, energy loss and multiple scattering in the
  target and its windows, and the Coulomb correction;
* **reaction**: the generation of the event and the cross section of the chosen physics model;
* **radiative corrections**: the radiative tails of the incoming electron, of the scattered electron and of the hadron;
* **spectrometers**: optics maps, apertures, decay in flight, multiple scattering, detector resolution and
  reconstruction;
* **normalisation**: luminosity, generation volume and event weight, so that the weighted events give the yield for
  the simulated beam charge.

SIMC++ is not a detector simulation like GEANT4. It is not a general background generator either.

SIMC++ is a C++20 and ROOT 6 program called `simc++`. It reads the classic SIMC input files (`.inp`) unchanged. It also
reads a JSON configuration, which can in addition choose the components ("plug-ins") of the simulation. It writes a
ROOT tree with one entry per accepted event, text reports and a JSON run summary ([chapter 7](07_outputs.md)).

SIMC++ is a translation of the Fortran SIMC of Jefferson Lab. You do not need the Fortran code to build or run SIMC++.

**Sources and versions.** This table states once which programs this manual refers to. The rest of the manual uses
only the short names given here.

| item | source and version |
|---|---|
| Fortran program | SIMC of Jefferson Lab, repository `JeffersonLab/simc_gfortran`, <https://github.com/JeffersonLab/simc_gfortran> |
| Fortran version followed | the commit `59ccdf6` of 1 October 2026 on the master branch. Short name: **SIMC (October 2026)**, or simply "the Fortran". The file `UPSTREAM_SIMC` of the source tree records it |
| older Fortran version | the commit `294f662` of 16 January 2026. Short name: **SIMC (January 2026)**. The current SIMC++ no longer reproduces it. The releases `v2.0-fortran59ccdf6` and `v2.1-fortran59ccdf6` still do, with two options removed afterwards ([8.3](08_running_and_reproducibility.md#83-default-mode-and-compat-mode)); the release `v1.0-fortran294f662` reproduces only this version |
| C++ program | SIMC++, development branch `dev`, after the release `v2.1-fortran59ccdf6`. Every run records its SIMC++ version (the output of `git describe`) in the object `simc_info` of its ROOT file and in the key `output_info` of its summary JSON ([7.1.7](07_outputs.md#717-spectrometer-names-hcana-podd-and-simc_info)). The title page of the PDF edition gives the version this manual was built from |
| run modes | the default mode and the compat mode ([1.5](#15-two-run-modes-default-and-compat)) |

![A run of SIMC++: the inputs are read into SimcParameters and RunSetup, the pipeline creates the stages by name, the event loop calls them once per try, and finish() normalises and writes the outputs through the sinks](../../figures/run_flow.png)

## 1.2 Terms used in this manual

These SIMC terms are used throughout the manual. Each chapter links back here at its first use of a term.

* **Arm**: one of the two spectrometers of a run. The **electron arm** detects the scattered electron and the **hadron
  arm** detects the other particle. The inputs `electron_arm` and `hadron_arm` choose the spectrometer of each arm by
  its number ([6.1](06_spectrometers.md#61-spectrometer-numbers)).
* **Hut**: the shielded detector house of a spectrometer, after its magnets. It holds the drift chambers, hodoscopes,
  Cherenkov counters and calorimeter.
* **Try**: one pass through the event loop. SIMC++ draws one candidate event and follows it through the target, the
  radiation and both spectrometers. A try can fail at any step, for example at a spectrometer aperture.
* **Success** (also **accepted event** or **contributing event**): a try that both spectrometers accept and that passes
  every check. Each success is one entry of the event tree.
* **`ngen`**: the input that says how long to run. `ngen > 0` asks for that many successes. `ngen < 0` asks for |ngen|
  tries.
* **`Ntried`** (`ntried` in the code): the number of tries of the run. **`Ncontribute`**: the number of successes.
  Both are printed in the `.hist` report.
* **`nevent`**: the number of events used in the normalisation. It equals `Ncontribute` when `ngen > 0`, and `Ntried`
  when `ngen < 0`.
* **Acceptance**: the region of momentum and angles in which a spectrometer can detect a particle. The **acceptance of
  a run** is the fraction of tries that succeed, `Ncontribute/Ntried`.
* **`SPedge` limits** and **slop**: the inputs `SPedge%e%...` and `SPedge%p%...` give the spectrometer acceptance that
  you want to simulate. SIMC++ widens them by the slop to get the generation limits. The slop is a margin for the
  resolution, the multiple scattering and the energy loss ([4.6](04_inputs.md#spectrometer-limits-and-missing-energy-cuts)).
* **Generation volume** (`genvol`): the size of the generated phase space. It is the product of the generated ranges,
  for example the electron solid angle times the electron energy range.
* **Event weight** (`Weight`, a tree column): the cross section of the event times its generation weight. The
  generation weight collects the radiative weight, the jacobians, and the spectral-function or survival factors.
* **Normalisation factor** (`normfac`): luminosity × `genvol` × `nevent`/`Ntried`. The luminosity is computed from the
  beam charge and the target. The yield of one event for the simulated charge is `Weight` × `normfac`/`nevent`.
* **`wtcontr`**: the expected number of counts of the run, printed in the `.hist`. It is the sum of the yields of the
  successes whose reconstructed values lie inside the `SPedge` limits, narrowed by the slop. The Fortran variable that
  holds this test is `pass_cuts`, so this manual calls the narrowed limits the **pass-cuts window**.
* **Vertex** and **reconstructed** values: the vertex values are the generated ones, at the reaction point. The
  reconstructed values are those that the spectrometer optics give back after the detector resolution, as an analysis
  of real data would.
* **Tree columns** (branches): the quantities stored for each success in the ROOT tree `h10`. Their names are those of
  the classic SIMC ntuple ([7.1](07_outputs.md#71-the-event-tree-h10)).
* **`hs` and `ss` columns**: the tree columns of the spectrometer on the beam right (`hs`, for example `hsdelta`) and on
  the beam left (`ss`). Which arm fills which prefix depends on `electron_arm`
  ([7.1.2](07_outputs.md#712-arm-prefixes-hs-and-ss)).
* **delta, xptar, yptar, ytar**: the spectrometer coordinates of a track. delta is the momentum deviation from the
  central momentum, in %. xptar and yptar are the vertical and horizontal slopes at the target. ytar is the horizontal
  position at the target, transverse to the spectrometer axis.
* **Default mode** and **compat mode**: the two run modes of SIMC++ ([1.5](#15-two-run-modes-default-and-compat)).
* **Plug-in** (or **stage**): an exchangeable component of the simulation, for example one spectrometer or one physics
  model. SIMC++ chooses the plug-ins from the input flags; a JSON input can choose them by name
  ([4.3](04_inputs.md#43-the-pipeline-section-choosing-plug-ins)).
* **Input flags** (`doing_*`, `using_*`): integer inputs that switch a reaction or a feature on (> 0) or off (0), for
  example `doing_pion` or `using_rad`.

## 1.3 What it simulates

| reaction (input flags) | targets | chapter |
|---|---|---|
| elastic and quasi-elastic (e,e'p) (no reaction flag) | H, D, nuclei (theory or Benhar spectral functions) | [5.2](05_reactions.md#52-heep-elastic-deep-aeep-and-aeea) |
| exclusive pion production (`doing_pion`): π+, π−, π0, Δ final states, coherent | H, D, nuclei | [5.3](05_reactions.md#53-exclusive-pion-production-doing_pion) |
| kaon electroproduction (`doing_kaon`): K+Λ, K+Σ0, K+Σ−, hypernuclei | H, D, nuclei | [5.4](05_reactions.md#54-kaon-electroproduction-doing_kaon) |
| (e,e'p)π in the Delta region (`doing_delta`) | H, D, nuclei | [5.5](05_reactions.md#55-eepπ-in-the-delta-region-doing_delta) |
| semi-inclusive (e,e'π±/π0)X and (e,e'K±)X (`doing_semi`) | H, D, nuclei | [5.6](05_reactions.md#56-semi-inclusive-production-doing_semi) |
| exclusive ρ0 → π+π− (`doing_rho`) | H, D, ³He | [5.7](05_reactions.md#57-exclusive-ρ0-production-doing_rho) |
| phase-space (acceptance) runs (`doing_phsp`) | H only | [5.8](05_reactions.md#58-phase-space-and-acceptance-runs-doing_phsp) |

Spectrometers: HMS, SHMS, SOS, HRS-R, HRS-L, and an NPS-like calorimeter arm that detects π0 → γγ. SIMC++ can also track
the particles through the magnetic field of a polarized target ([chapter 6](06_spectrometers.md)).

## 1.4 The program and how a run starts

**The program.** The program `simc++` is built from `tools/simc_main.cpp` in the source tree. That file only calls the
function `simc::driver::CommandLineMain`, which is in `src/driver/CommandLine.cpp`. A program that links extra
plug-ins can therefore reuse the same command line. Chapter 2 builds and installs `simc++`.

**A run.** Give `simc++` one input file and, if you want, options:

```
simc++ <file.inp | file.json> [options]
```

`simc++` then works in five steps:

1. it reads the command-line options;
2. it reads the input file: a `.inp` with the same rules as the Fortran, or a SIMC++ JSON file
   ([chapter 4](04_inputs.md));
3. it merges the files given with `--pipeline FILE` and `--settings FILE` over the input;
4. it fixes the run options (mode, output names, threads) and refuses impossible combinations;
5. it builds the plug-ins, runs the event loop until `ngen` is reached, and writes the outputs
   ([chapter 7](07_outputs.md)).

The exit status says how the run ended: 0 for success, 1 for a command-line error, 2 for a refused input and 3 for a
run that stopped ([7.5](07_outputs.md#75-exit-status)).

**The options.** `simc++ --help` lists them, except `--tree-layout`, which is kept only for old scripts. This table gives each option, its default and where it is described:

| option | default | what it does |
|---|---|---|
| `-o DIR`, `--output-dir DIR` | `.` | output directory, created if needed ([4.2.2](04_inputs.md#422-run)) |
| `--run-name NAME` | the input file name without its extension | stem of the output file names ([4.2.2](04_inputs.md#422-run)) |
| `--ngen N` | the input's `ngen` | number of successes (N > 0) or of tries (N < 0) ([8.6](08_running_and_reproducibility.md#86-other-run-options)) |
| `--seed N` | the input's `random_seed` | random seed ([8.1](08_running_and_reproducibility.md#81-seeds)) |
| `--fortran-compat` | off (default mode) | the compat mode ([8.3](08_running_and_reproducibility.md#83-default-mode-and-compat-mode)) |
| `--threads N` | 1 | number of event-loop threads, 1 to 1024 ([8.5](08_running_and_reproducibility.md#85-threads---threads-n)) |
| `--pipeline FILE` | none | a JSON file that chooses plug-ins or the random-number generator ([4.3](04_inputs.md#43-the-pipeline-section-choosing-plug-ins)) |
| `--settings FILE` | none | a JSON file with the sections `materials`, `detectors` and `corrections` ([4.2.4](04_inputs.md#424-materials-detectors-corrections)) |
| `--tree-names simc\|alias\|branches` | `alias` | analyzer names of the arm columns ([7.1.7](07_outputs.md#717-spectrometer-names-hcana-podd-and-simc_info)) |
| `--tree-layout upstream` | `upstream` | accepted for old scripts; `upstream` is the only tree layout ([4.2.3](04_inputs.md#423-output)) |
| `--data-dir DIR` | none | directory of the spectral-function files and of the target-field maps ([2.5](02_installation.md#25-where-the-data-files-are-found)) |
| `--infiles-dir DIR` | the directory of the input file | where the `extra_dbase_file` is looked for ([4.1.2](04_inputs.md#412-extra_dbase_file)) |
| `--quiet` | off | silences the messages of the plug-ins ([8.6](08_running_and_reproducibility.md#86-other-run-options)) |
| `--print-pipeline` | off | prints the chosen plug-ins, then runs ([4.3](04_inputs.md#43-the-pipeline-section-choosing-plug-ins)) |
| `--print-data-dir` | — | prints the data directory and exits ([2.5](02_installation.md#25-where-the-data-files-are-found)) |
| `-h`, `--help` | — | prints the usage and exits |

Two options were removed after the release `v2.1-fortran59ccdf6`: `--compat-target` and `--tree-layout legacy`. They
are refused with exit status 2 ([8.3](08_running_and_reproducibility.md#83-default-mode-and-compat-mode)).

> **Note:** the developers of SIMC++ run the program through a wrapper script, `run_simc.sh`, which is not part of the
> source tree. It builds `simc++`, runs one input, optionally runs the test suite, and keeps the logs of every run in a
> dated folder. You do not need it: the commands of this manual call `simc++` directly.

## 1.5 Two run modes: default and compat

SIMC++ has two run modes. They differ only where the Fortran has a documented mistake.

* **Default mode**: the mode of every run unless you ask for the other one. SIMC++ corrects the documented mistakes of
  the Fortran (bugs that the project found while translating it). This manual calls it the "improved" mode only here.
  Its results are **consistent with the Fortran**: they agree within the statistical errors. Where a correction changes
  a result, the change is an **intended difference**, whose size has been measured.
* **Compat mode**: chosen with `--fortran-compat`, or `"run": {"fortran_compat": true}` in a JSON input. SIMC++ then
  keeps every Fortran mistake. With the Fortran random-number generator (RANLUX) and one thread, its output files are
  **identical** to those of SIMC (October 2026) for the same input and seed. Use it to reproduce or check an existing
  Fortran result.

Each correction of the default mode has its own switch, `corrections.<key>`, so that you can turn one correction off
and see its effect ([4.2.4](04_inputs.md#424-materials-detectors-corrections)). The run log says which mode a run used:
` SIMC++: fortran_compat = false (...)` for the default mode. [Chapter 8](08_running_and_reproducibility.md) describes
both modes, the seeds, the random-number generators and the threads.

## 1.6 Validation in brief

The project checked SIMC++ against the Fortran at three levels. Each physics routine was compared number for number
with the Fortran routine on fixed inputs. Complete runs of the example inputs distributed with the Fortran give
identical output files in the compat mode. Default-mode runs were compared statistically with Fortran runs. The test
suite repeats these checks after every change ([2.6](02_installation.md#26-running-the-tests)). The last complete
comparison, of December 2026, is summarised in [8.7](08_running_and_reproducibility.md#87-how-simc-compares-with-the-fortran):
the compat mode was identical in all 24 runs, and the default mode was consistent with the Fortran, with one intended
difference. The details of the validation are in the translation report (`docs/translation/`).

![The validation ladder: single routines on fixed inputs, the whole event chain on the random numbers of the original program, complete runs identical bit for bit, and complete runs compared statistically](../../../translation/figures/validation_ladder.png)

## 1.7 Limitations

* **Delta-region runs have no cross section in the weight.** No Delta model is implemented. The weight is phase space
  × virtual-photon flux × a jacobian, so Delta yields are not physical rates
  ([5.5](05_reactions.md#55-eepπ-in-the-delta-region-doing_delta)).
* **Acceptance runs on hydrogen keep the elastic kinematics.** Radiation also stays on unless `using_rad = 0`
  ([5.8](05_reactions.md#58-phase-space-and-acceptance-runs-doing_phsp)).
* **Some physics models are simplified.** For example, coherent pion and kaon production use the nucleon models, and
  the ρ0 on D or ³He has no Fermi motion. A π0 sent into the HMS or the SHMS is transported like a charged particle.
  Each reaction section of [chapter 5](05_reactions.md) lists its limitations.
* **No `.bin` file and no PAW ntuple.** SIMC++ writes the ROOT tree directly.
* **The `debug(2..6)` diagnostic print-outs are not implemented** ([4.6](04_inputs.md#46-parameter-reference)).
