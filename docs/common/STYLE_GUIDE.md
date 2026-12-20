# SIMC++ documentation style guide

For every SIMC++ document: the physics notes (`docs/physics/latex/`), the user manual, the developer manual and the
translation report. It is the checklist of every documentation review. The mechanical rules of each edition (LaTeX
macros, `feq` citations, one item per table row) stay in `docs/physics/README.md` and `docs/README.md`; this guide is
about what the reader sees.

## The reader (R6)

A nuclear physicist who knows electron scattering (cross sections, form factors, spectral functions, radiative
corrections, magnetic spectrometers). This reader does not know the internals of SIMC, does not read C++, and has not
followed the history of the SIMC++ project. Write for that person. A sentence that needs the project history to be
understood is wrong, even if it is true.

## R1 Sources stated once

* Each document has **one** "Sources and versions" box (physics notes: the `simcsources` environment, filled with the
  macros `\simcsourcesfortran`, `\simcsourcesolder`, `\simcsourcescpp`, `\simcsourcesmodes` of `simcnote.cls`) or
  section near the start. It gives:
  * the Fortran program: SIMC, `JeffersonLab/simc_gfortran`, https://github.com/JeffersonLab/simc_gfortran;
  * the commit it follows and its date: `59ccdf6`, 1 October 2026, and the **short name** used from then on:
    **SIMC (October 2026)**;
  * when the older version matters: `294f662`, 16 January 2026, short name **SIMC (January 2026)**;
  * the C++ program and where its version is printed;
  * any other historical commit that matters to the physics (for example the upstream commit that lost a branch), in
    the same box or in one footnote, once.
* After the box: **no commit hash in the running text**, in captions, in table headers or in citations. Use the short
  names. A Fortran citation that points into another version uses a short name defined in the box, e.g.
  `event.f (July 2026):517`.
* Exception: the history appendix of the user manual lists commits by design.

## R2 No internal identifiers in the running text

* Decision numbers (`D-038`), finding sub-labels (`F2`, `Q4`), task identifiers (`P13.1`, `PHYS.2C`, `DOCFIX.1`),
  upstream-tracking labels (`U-A1`) and run-folder names are replaced by a plain description of the point.
* Traceability lives in **one table per document**: the table "Differences from the Fortran" (physics notes: the
  `simcfindings` environment of the last section; manuals and report: an appendix). Columns: the Fortran behaviour in
  words, what the default mode does, what the compat mode does, and last the project identifier (the key of
  `docs/translation/markdown/FORTRAN_DIFFERENCES.md`).
* Test names (`fortran_diff_D006_pass_cuts`) are code identifiers and may appear in test tables.
* Paths outside the repository (for example the project-control ledger) are not references a reader can follow: state
  the fact and its date; put the path, if it must be kept, in a footnote.

## R3 Define at first use, in every document

* Every symbol, acronym and SIMC term is defined the first time it appears **in each note or chapter**, even when the
  glossary of note 00 also has it. A note must be readable on its own.
* Terms that need this: try, success, contributing event, `ntried`, `nevent`, generation volume (`genvol`), `normfac`,
  `wtcontr`, arm, `hs`/`ss` columns, hut, slope, slop, edge, acceptance, tail, vertex/orig/recon records, spectral
  function, jacobian, default mode, compat mode, the tree column names, the input flags (`doing_*`, `using_*`).
* A short "Terms used in this note" list placed before the first use counts as definition at first use. Later
  occurrences may then use the term freely.

## R4 Sentences

* One idea per sentence. Split long sentences; a semicolon chain of three clauses is two sentences.
* No chains of parentheses: at most one parenthesis per sentence, never nested.
* No `/`, `→`, `+` or `=` standing for a verb or a conjunction: "runs / runs (stop)" becomes "SIMC++ runs; the
  Fortran stops". In mathematics `/` is division and `min/max` in a subscript is acceptable.
* A table cell says what it means, or its column header says so. Prefer two columns ("default mode", "compat mode")
  to one column "default / compat".
* Active voice where it is clearer ("the reaction draws the slopes", not "the slopes are drawn by the reaction").
* Name the thing, then the variable: "the generated phase-space volume (`genvol`)", not "`genvol`".

## R5 Precision kept

* Equations, numbers, units, file:line references to the Fortran and statements about what each mode does are kept,
  and must stay correct. Rephrasing must not change the physics.
* File:line references go at the end of the sentence or in a footnote, never in the middle of it.
* A physics or factual error found during a review is fixed and listed in the review report with its evidence (Fortran
  file:line); it is never changed silently.

## Checks before a commit

```bash
# commit hashes outside the Sources box (should print nothing for a reviewed note)
grep -nE '\b[0-9a-f]{7}\b' docs/physics/latex/NN_name.tex | grep -v simcsources
# internal identifiers outside the "Differences from the Fortran" table (the lint of build_physics_pdf.py also checks)
grep -nE '\bD-[0-9]{3}\b|\bP[0-9]+\.[0-9A-Z]+\b|\bU-[A-Z]+[0-9]+\b' docs/physics/latex/NN_name.tex
python3 -I docs/physics/build_physics_pdf.py --source-root . --build-dir /tmp/p --note NN_name.tex
ctest --test-dir <build> -L docs
```
