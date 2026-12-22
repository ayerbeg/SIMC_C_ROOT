# SIMC Fortran → SIMC++ translation report

SIMC++ is a C++20 / ROOT 6 translation of SIMC, the Hall C Monte Carlo program written in Fortran. This report
describes the relation between the two programs. It explains how the translation was organised and how it was proved
against the Fortran. It gives the C++ code that replaces each Fortran routine and the numerical rules that make the
results identical bit for bit. It describes the run option that restores the exact Fortran behaviour, and it lists
every Fortran bug and quirk found on the way.

The SIMC++ framework itself (architecture, interfaces, extending) is described in the
[developer manual](../../manual/markdown/developer/index.md). How to run it is in the
[user manual](../../manual/markdown/user/index.md).

## Sources and versions

* **Fortran program.** SIMC in its gfortran version, repository `JeffersonLab/simc_gfortran`
  (<https://github.com/JeffersonLab/simc_gfortran>). SIMC++ follows the master branch at commit `59ccdf6` of
  1 October 2026, called **SIMC (October 2026)** from here on. Every Fortran file:line in this report points into that
  version, unless the version is written after the file name, e.g. `results_write.f (January 2026):208-209`.
* **Older Fortran versions.** The translation was made and proved against commit `294f662` of 16 January 2026, called
  **SIMC (January 2026)**. Most findings of the catalogue were made on it. The nuclear-elastic code that a later upstream
  rewrite removed is cited in commit `20d46fc` of 30 July 2026, called **SIMC (July 2026)**. Only nine files differ
  between SIMC (January 2026) and SIMC (October 2026): simc.f, event.f, dbase.f, init.f, radc.f, results_write.f,
  NtupleInit.f, shared/transp.f and simulate.inc. Chapter 7 lists the upstream commits between them.
* **C++ program.** SIMC++; the version that built this document is printed on its title page. C++ paths are relative to
  the top of the SIMC++ source tree (`src/`, `include/simc/`, `tests/`, `validation/`).
* **Two modes.** The **default mode** of SIMC++ corrects the clear bugs of the Fortran. The **compat mode**, chosen
  with the run option `--fortran-compat`, does exactly what SIMC (October 2026) does, bugs included. With the RANLUX
  random-number generator, the compat mode then produces the same events as the Fortran.

## Terms used in this report

| term | meaning |
|---|---|
| try | one pass of the event loop: generate an event, transport it through both spectrometers, weight it |
| success | a try whose event passed every aperture of both spectrometers and the reconstruction |
| `ntried`, `nevent` | the number of tries and the number of successes of a run |
| arm | one of the two spectrometers of a run: the electron arm and the hadron arm |
| generation volume (`genvol`) | the phase-space volume from which the events are drawn |
| `normfac` | the normalisation factor of a run: luminosity × generation volume × `nevent` / `ntried`, set to 1 for phase-space runs (simc.f:375, 403-404) |
| `wtcontr` | the sum of the weights of the successes that pass the report cuts (`pass_cuts`), times `normfac` / `nevent`, printed in the `.hist` (simc.f:318-320, 405, 930) |
| `.hist`, `.geni`, `.gen` | the text outputs of a run: the report, the counters of the apertures where tries stopped, the histograms |
| COMMON block | a Fortran block of global variables shared by several routines |
| SAVEd local | a local variable of a Fortran routine that keeps its value between calls (all locals, with `-fno-automatic`) |
| finding | a place where SIMC++ differs from the Fortran, or keeps a Fortran behaviour that looks odd (chapter 6) |
| Category | the class of a finding: A clear bug, B ambiguous, C open question, D faithful quirk, DEV design choice of SIMC++ |
| L1 table | the inputs and outputs of one Fortran routine on fixed inputs, written by the Fortran itself |
| capture, replay | a recording of every random number of a Fortran run; the C++ fed with the same numbers |
| RANLUX, mt64 | the random-number generator of the Fortran (ported bit for bit) and the default one of SIMC++ |
| identical | the outputs of two runs are equal bit for bit (the only exact claim of this report; compat mode) |
| consistent with the Fortran | a default-mode run agrees with the Fortran within statistics |
| intended difference | a default-mode difference explained by a documented correction of a Fortran bug, with its size measured |
| flagged | a statistical test at p < 0.01; a flag is an alarm to look at, not a failure |

## Chapters

1. [Methodology](01_methodology.md): the Fortran SIMC in one page, how SIMC++ maps it, the design principles, how each
   subsystem was translated, and the order of the work.
2. [Validation framework](02_validation.md): the Fortran routine tables, the C++ test runners, captures and replays,
   complete runs identical to the Fortran, the statistical comparison tool `simc_compare`, the regression baselines,
   and how to add a new Fortran reference.
3. [Fortran → C++ routine map](03_routine_map.md): the conventions, the map by subsystem and the COMMON blocks. The
   generated table of all 175 routines is in [fortran_routine_map.md](fortran_routine_map.md).
4. [Numerical conventions for bitwise fidelity](04_numerics.md): units, double / real*4 / REAL(16), powers, operand
   order and NaN signs, Fortran intrinsics, libm and toolchain dependence, the order of the random numbers.
5. [The Fortran compatibility layer](05_compat.md): the Categories, the compat policy object, how `--fortran-compat`
   reaches the code, and how to add a correction.
6. [Catalogue of Fortran bugs, quirks and deviations](06_catalogue.md): every finding with its Fortran file:line,
   Category, effect and what SIMC++ does in each mode; the expert list; the cross-check with the project decisions;
   the findings fixed upstream. The catalogue is generated from the list of differences,
   [FORTRAN_DIFFERENCES.md](FORTRAN_DIFFERENCES.md).
7. [Following upstream SIMC](07_following_upstream.md): the update from SIMC (January 2026) to SIMC (October 2026) and
   how to repeat the procedure.

User-oriented chapters (maintained with the user manual):

* [Comparing SIMC++ with the Fortran](user_comparing_with_fortran.md)
* [Differences from the Fortran, for users](user_differences.md)

## Tools and data

Paths: `$SIMC_FORTRAN` is the Fortran source tree and `$SIMC_REFERENCE` the Fortran reference data, e.g.
`~/src/simc_gfortran` and `~/simc_reference` (developer manual, chapter 2). `reference/...` in this report is relative
to `$SIMC_REFERENCE`. `run-archive:<label>` is a folder of the project's run archive (`simc_runs/<timestamp>_<label>/`),
written by `tools/check_all.sh` and the run script.

| what | where |
|---|---|
| Fortran source (read-only) | `$SIMC_FORTRAN` (e.g. `~/src/simc_gfortran`) |
| Fortran references (tables, captures, runs, findings reports, toolchain) | `$SIMC_REFERENCE` (e.g. `~/simc_reference`: `functions/README.md`, `runs/`, the findings reports `*_report.md`, `TOOLCHAIN.txt`) |
| the program that writes the routine tables | the Fortran test harness of the project, next to the reference data (its README.md) |
| the differences, per item and per reaction | [FORTRAN_DIFFERENCES.md](FORTRAN_DIFFERENCES.md) |
| generators | `docs/translation/tools/gen_fortran_map.py` (routine map), `gen_catalogue.py` (catalogue) |

The project's decision log and validation record are kept outside the source tree; this report states the facts they
contain.

Re-run both generators after a port or a new finding:

```bash
python3 -I docs/translation/tools/gen_fortran_map.py --fortran $SIMC_FORTRAN --reference $SIMC_REFERENCE
python3 -I docs/translation/tools/gen_catalogue.py
```

The CTest `docs_translation` checks three things: no Fortran routine is left without a C++ citation or a reason, the
catalogue is up to date with FORTRAN_DIFFERENCES.md, and the verbatim code quotes match the code.
