# 1. Overview

## 1.1 What SIMC++ is

SIMC++ is a C++20 / ROOT 6 Monte Carlo for coincidence (e,e'X) experiments in Hall C, and for Hall A and NPS-like
detector configurations. It generates events for a reaction and propagates the particles through the target and the
spectrometers. It then reconstructs them, weights them with a cross-section model and writes ROOT trees, histograms and
text reports.

SIMC++ is a translation of the Fortran SIMC. Its physics and its numerical results reproduce that program, and its text
outputs keep the Fortran formats. The separate
**[translation report](../../../translation/markdown/index.md)** describes how the translation was done and validated.
It also gives the routine-by-routine map, the numerical rules for bitwise fidelity and the catalogue of every Fortran bug
and quirk. This manual is about the SIMC++ framework itself.

## 1.2 Sources and versions

This table states once which programs this manual refers to. The rest of the manual uses only the short names given
here.

| item | source and version |
|---|---|
| Fortran program | SIMC of Jefferson Lab, repository `JeffersonLab/simc_gfortran`, <https://github.com/JeffersonLab/simc_gfortran> |
| Fortran version followed | the commit `59ccdf6` of 1 October 2026 on the master branch. Short name: **SIMC (October 2026)**, or simply "the Fortran". The file `UPSTREAM_SIMC` of the source tree records it, and `tools/check_upstream_simc.sh` reads it (§6.5) |
| older Fortran version | the commit `294f662` of 16 January 2026. Short name: **SIMC (January 2026)**. The current code no longer reproduces it. The release `v1.0-fortran294f662` does, and so do the releases `v2.0-fortran59ccdf6` and `v2.1-fortran59ccdf6` with their option `--compat-target 294f662` |
| C++ program | SIMC++, development branch `dev`, after the release `v2.1-fortran59ccdf6`. `simc::SimcVersion()` (core/Version.h) holds the output of `git describe` at build time; every run writes it into the object `simc_info` of its ROOT file and the key `output_info` of its summary JSON. The title page of the PDF edition gives the version this manual was built from |
| run modes | the default mode and the compat mode (§1.3, chapter 3 §3.8) |

## 1.3 Terms used in this manual

The physics terms (arm, try, success, `ngen`, `nevent`, `genvol`, `normfac`, `wtcontr`, the tree columns) are defined in
chapter 1 of the user manual. This manual adds the terms of the code:

* **Try**: one pass through the event loop: one candidate event, followed through the target, the radiation and both
  spectrometers. **Success**: a try that both spectrometers accept and that passes every check; it is one entry of the
  event tree. **Arm**: one of the two spectrometers of a run, the electron arm or the hadron arm.
* **Stage**: one replaceable step of the event chain (random source, target, beam, reaction, cross-section model,
  radiation, spectrometer arm, output). Each stage is an abstract C++ interface in `include/simc/stages/`.
* **Plug-in**: a class that implements a stage interface and registers itself under a name. A run creates its plug-ins
  by name from the `pipeline` section of the input. The built-in stages are plug-ins too.
* **Kernel**: a function or class that implements one physics algorithm of the Fortran with the same operations in the
  same order and the same random draws. A plug-in owns its kernel and adapts it to the interface.
* **Default mode**: SIMC++ with the known Fortran bugs corrected. **Compat mode** (`--fortran-compat`): the exact
  Fortran behaviour, bugs included. **Correction**: one corrected bug. Each correction has a name, a switch in the input
  and a row in the table of chapter 3 §3.8.
* **Fortran reference**: an output of the Fortran program kept for the tests: a full run (`.hist`, tree) or a
  routine-level table (the **L1 table**: inputs and outputs of one routine, one row per call).
* **Baseline**: the outputs of an earlier SIMC++ commit for a fixed input and seed. A **regression test** (also called
  an identity test) runs the same command and requires the same files, byte for byte (§2.6).
* **Replay test**: a run driven by a recorded random-number stream instead of a generator, so that one Fortran event
  can be followed in the C++ step by step.
* **Stop counter**: the count of tries that one aperture of a spectrometer stopped. The Fortran keeps them in a COMMON
  block; their order is the order of the `.geni` report.

## 1.4 The framework in one page

* **A run** is a `driver::SimcRun`. It reads the input (`.inp` or JSON) into `SimcParameters` and builds the derived run
  constants (`RunSetup`). It creates the **stages** of the run by name and computes the central event. It then loops
  over tries (`step()`), and finally normalises and writes the outputs (`finish()`).
* **Stages are plug-ins.** Every replaceable piece of the event chain is an abstract interface in
  `include/simc/stages/`: random source (`IRandom`), target (`ITarget`), material (`IMaterialModel`), beam (`IBeam`),
  reaction (`IReaction`), cross-section model (`IPhysicsModel`), spectral function (`ISpectralFunction`), radiative
  corrections (`IRadiator`), spectrometer arm (`ISpectrometer`) and outputs (`IOutputSink`). Implementations register a
  name (`SIMC_REGISTER`) and are chosen from the JSON `pipeline` section. The driver depends only on the interfaces.
  What a new plug-in can and cannot do today is in chapter 4 §4.1.
* **Dependencies are injected** at `init()` through a `StageContext`: the run set-up and the collaborators (target,
  radiator, physics model).
* **Kernels and stages.** The numerical core consists of kernels. Kernels with internal state keep it in headers of a
  `kernel/` directory, private to their module. The stages are the classes around the kernels that implement the
  interfaces. The kernel conventions (named steps, input and result structs, stop codes, aperture tables) are in
  chapter 3 §3.6.
* **Events** are value types (`Event`, `MainEvent`) held in one `EventState` for the whole run. Fields that a try does
  not rewrite keep their previous values; this is part of the defined behaviour (chapter 3 §3.4).
* **Outputs** are sinks: the ROOT tree, the run summary JSON, the generated histograms and the text reports.
* **Parallel event loop**: `--threads N` runs N independent workers. Each has its own stages and random stream, and
  their results are merged in a fixed order (chapter 5).
* **Validation** is part of the build: unit tests, L1 tables, full-run comparisons with the Fortran, regression
  baselines and a statistical comparison tool (chapter 2 §2.5; the methodology is in the translation report).

![A run of SIMC++: the inputs are read into SimcParameters and RunSetup, the pipeline creates the stages by name, the event loop calls them once per try, and finish() normalises and writes the outputs through the sinks](../../figures/run_flow.png)

## 1.5 Design principles

1. **Stages are plug-ins** chosen by name from the JSON pipeline. A plug-in has the same possibilities as a built-in
   stage, in tree or out of tree (chapter 4). Some steps of a run are not plug-ins yet; chapter 4 §4.1 lists them.
2. **Explicit inputs and outputs, no global state.** Objects are owned through RAII and `unique_ptr`, events are value
   types and interfaces are const-correct. Collaborators come through the `StageContext`. Every mutable state belongs
   to an object, which is what makes the parallel event loop safe.
3. **Faithful kernels behind clean interfaces.** The numerical code keeps its exact operation order. Refactors happen
   around it and are proved by output identity (chapter 6).
4. **One unit convention** (`core/Units.h`): MeV, MeV/c, MeV², cm, rad, g/cm², delta in %, slopes. Input and output
   units are converted once, at the borders.
5. **Reproducibility**: a given input, seed and thread count always give the same files.
6. **Two run modes.** The default mode corrects known defects of the original program. The run option
   `fortran_compat` (`--fortran-compat`) restores the original behaviour exactly (chapter 3 §3.8).

## 1.6 Where things are

```
include/simc/core/        parameters, RunSetup, events, Registry, Errors, Units, constants, random sources
include/simc/stages/      the stage interfaces and StageContext
include/simc/<module>/    plug-in classes and kernel libraries; <module>/kernel/ = private headers
src/<module>/             one CMake target per module
src/driver/               SimcRun, MonteCarlo, reports, pipeline, command line
tools/                    simc++ main, inp2json, hist2json, check_all.sh, check_md_links.py
examples/                 ideal_box (in tree), dev_manual (this manual's examples), out_of_tree_plugin
tests/                    unit, l1, fortran_diff, regression, user_manual, developer_manual
validation/               simc_compare (own CMake project) and scripts
data/                     model tables, optics maps, spectral functions, field map
docs/                     manual/user, manual/developer, translation, physics, doxygen, common
```

![The source tree and the installed layout: cmake --build compiles the code, cmake --install puts programs, libraries, headers, data and documentation under the prefix](../../figures/source_layout.png)
