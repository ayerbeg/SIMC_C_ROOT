# 5. Fortran compatibility layer

The rule of the project is simple. **Clear Fortran bugs are corrected in the default mode.** The compat mode (run
option `--fortran-compat`) restores the exact Fortran behaviour, so that the bitwise tests can still prove the
translation: the L1 tables, the captures, the RANLUX full runs and the compat regression baselines. This chapter
explains how the code keeps the two modes apart. The complete list of differences is
[FORTRAN_DIFFERENCES.md](FORTRAN_DIFFERENCES.md); chapter 6 presents it as a catalogue.

## 5.1 Categories and markers

Every finding is in one Category. The Category decides what each mode does and which marker the code carries.

| Category | meaning | default mode | compat mode | marker in the code |
|---|---|---|---|---|
| A | clear Fortran bug | corrected | Fortran | `// FORTRAN-BUG(<id>): original Fortran <file:line>: <code>; corrected because <reason>` |
| A-NP | clear bug in a path that is not ported | note only | none | none left today |
| B | ambiguous, maybe intended (the "expert list") | Fortran | Fortran | `// FORTRAN-DIFF-CANDIDATE(<id>): ... Question: ...` |
| C | open question with the user (the acceptance mode) | Fortran | Fortran | `// FORTRAN-OPEN` |
| D | faithful odd behaviour, not a bug (precision, formats, dead code, guards) | Fortran | Fortran | `// FORTRAN-QUIRK(...)` |
| DEV | deliberate design choice of SIMC++ (JSON input, exit codes, no `.bin`, arm code 6 refused, ...) | SIMC++ | SIMC++ | FORTRAN_DIFFERENCES.md §6 |

`<id>` is the project identifier of the finding: the key of its row in FORTRAN_DIFFERENCES.md, e.g. `D-006`. Findings
come from the Fortran findings reports or from reading the C++. The director classifies each one in a numbered
decision.

> **Note:** an agent that suspects a bug keeps the Fortran behaviour and reports it; it does not correct on its own.

## 5.2 The compat policy object

The difference between the two modes is one object: `simc::CompatPolicy` (include/simc/core/CompatPolicy.h). It has
**60 named corrections**, one `bool` field per Category A correction: `true` means corrected, `false` means the
Fortran. Each field has a key, the name of the field, and lists the FORTRAN_DIFFERENCES.md rows it corrects
(`CompatPolicy::Fields()`).

* **Default mode**: every field is `true`. The input can switch single corrections off with the JSON section
  `"corrections": {"<key>": false}` (user manual, chapter 4 §4.2.4). For example,
  `"corrections": {"pass_cuts_hadron_delta": false}` gives the Fortran `wtcontr` in a default-mode run.
* **Compat mode** (`--fortran-compat`, or JSON `"run": {"fortran_compat": true}`): every field is `false`
  (`CompatPolicy::Fortran()`), and the `corrections` section is ignored.
* **Nothing else depends on the mode.** Every branch of the code that differs between the modes reads exactly one field
  of the policy, never the mode itself. The tests `regression_alloff_all_equals_compat_<input>` prove it. They run the
  default mode with every key set to `false` and require outputs identical to the compat mode: the `.root`, `.gen`,
  `.hist` and `.geni` files, apart from time stamps.

The mode itself (`RunSetup::fortran_compat`) is read only by the input, the set-up, the run log, the output metadata
and the refusal of `--threads N > 1` in compat mode. The exact reproduction of the Fortran needs one random stream in
the Fortran order, so compat mode runs on one thread.

## 5.3 How the policy reaches the code

There is no global variable. The flag is set once and becomes the policy object:

```
simc++ --fortran-compat  |  JSON "run": {"fortran_compat": true}
  → driver::RunOptions::fortran_compat                         (CommandLine.cpp)
  → SetupOptions::fortran_compat → BuildRunSetup:
        RunSetup::fortran_compat   the mode: run log, output metadata, --threads refusal only
        RunSetup::corrections      simc::CompatPolicy: all true in the default mode (minus the keys the input
                                   switches off), all false in compat mode
  → every stage reads StageContext::setup.corrections in init(); each branch reads ONE field
  → kernels get it explicitly from their stage:
        function arguments            SpectrometerAngles(..., corr), rotateHaxis/rotateVaxis(..., corr),
                                      TargetFieldArmAngles(..., corr), HallCCryoTarget::extremeTripThruTarget(..., corr)
        argument structs              ExtremeTripArgs::corrections; named bools copied from the policy:
                                      optics::DecayState, proton::DeForestState, pion::PeepiConfig, the
                                      Saghai/peeK/peepiX/peerho/peedelta configs
        kernel setters                optics::CosyEngine::setCorrections (via McHms/McShms/McSos/McHrs::setCorrections),
                                      calo::McCalo::setCorrections, nuclear::SfTable::setCorrections
        driver                        PassCuts(setup, recon), MonteCarlo, PizeroCalorimeter, RunReport, the sinks
                                      (NtupleLayout, FortranHistSink, GenHistSink: report-level corrections)
```

The developer manual, chapter 3 §3.7, lists the keys and explains how the compat mode could later be deleted: delete
the struct, and the compiler lists every branch that reads it.

The run log prints the mode (` SIMC++: fortran_compat = true/false ...`). The summary JSON records it as
`run.fortran_compat`, which `simc_compare` uses to choose the pass_cuts window (chapter 2).

To find the branches, `grep -rn "corrections\.\|corrections()\.\|corr\.\|corr_\." src include` lists them (in
src/setup, src/driver, src/output, src/material, src/optics, src/radiation, src/reactions, src/physics and
src/spectrometers). `grep -rn fortran_compat src include` lists only the uses of the mode itself.

![The two behaviour modes: what each Category of finding does by default and with --fortran-compat, and how the switch reaches the code](../figures/compat_switch.png)

## 5.4 Which Fortran the compat mode reproduces

The compat mode reproduces SIMC (October 2026), the upstream commit recorded in the file `UPSTREAM_SIMC` at the top of
the source tree. Upstream fixed three findings itself between SIMC (January 2026) and SIMC (October 2026): the kaon
decay mass, the STOP of the H(e,e'π−)Δ++ reaction, and the NaN of the SIDIS `pfermi` column. The compat mode follows
those fixes. The behaviour of SIMC (January 2026) is reproduced only by the releases v1.0, v2.0 and v2.1 of SIMC++.
The options that selected it in those releases are refused. Four exceptions remain, where the compat mode does not
reproduce SIMC (October 2026) (chapter 7):

* the nuclear-elastic reaction: SIMC++ keeps the complete code of SIMC (July 2026), because SIMC (October 2026) never
  produces an event for it;
* the kaon runs with an ntuple, which STOP in the Fortran, and the π0 runs with the target field, which overflow its
  ntuple arrays: SIMC++ writes the tree;
* the pion weight of which_pion 2 and 3 on nuclei with A ≥ 3, which SIMC (October 2026) divides by Z: SIMC++ keeps
  the weight of SIMC (January 2026) until the upstream author answers the question.

## 5.5 Adding a correction (Category A)

1. **Decision.** The finding must have a decision number and Category A. Note the Fortran file:line, what the Fortran
   does, what the correction does, and whether the correction changes the number of random draws.
2. **Code.** Add a field to `simc::CompatPolicy` (default `true`) and its row to `CompatPolicy::Fields()`: the key is
   the field name, and the row names the FORTRAN_DIFFERENCES.md id. Keep the Fortran path and add the corrected one
   behind that field. Read the field from `RunSetup::corrections` or from the policy the kernel already receives; never
   read the mode `fortran_compat` or a global. The first correction of the project is an example:

   <!-- from: src/driver/SimcRun.cpp -->
   ```cpp
   // FORTRAN-BUG(D-006): original Fortran simc.f:237: `recon%p%delta .ge. (SPedge%e%delta%max-slop%MC%p%delta%used)`;
   // corrected because the hadron-arm delta must be tested against the hadron-arm limit SPedge%p%delta%max, like the
   // other five hadron-arm tests (copy-paste of l.231). corrections.pass_cuts_hadron_delta = false (compat mode, or the
   // key of that name in the default mode, task RT2.C1) keeps the electron-arm limit.
   bool PassCuts(const RunSetup& runSetup, const Event& r) {
       const auto& acceptance = runSetup.limits.acceptanceEdges;
       const auto& slopMC = runSetup.limits.slop.MC;
       const double p_delta_max =
           runSetup.corrections.pass_cuts_hadron_delta ? acceptance.p.delta.max : acceptance.e.delta.max;
   ```

   This is `driver::PassCuts`. The comment quotes the line of SIMC (January 2026); in SIMC (October 2026) the line is
   simc.f:244. The compat path must stay bitwise the Fortran, including its random draws.
3. **Both-mode test.** Add an item to `tests/fortran_diff/test_fortran_differences.cpp`: a function registered in
   `items()` under the id, e.g. `"D061_F1e_hrs_vdc_rotation"`. It must show **both** behaviours: compat mode gives the
   Fortran result, ideally against a reference table or run, and the default mode gives the corrected one. Add the id
   to `SIMC_FORTRAN_DIFF_ITEMS` in tests/fortran_diff/CMakeLists.txt (CTest `fortran_diff_<id>`, labels
   `fortran_diff;unit`). A correction that is visible only in a full run can be tested instead by a RANLUX full run in
   both modes (tests/l1, `ranlux_fullrun.sh`).
4. **The L1 and replay tests keep running in compat mode.** They pass `CompatPolicy::Fortran()`,
   `RunSetup::setFortranCompat(true)` or `--fortran-compat`. Check that they still pass bit for bit.
5. **FORTRAN_DIFFERENCES.md row** in §2 (Category A): `| id | Fortran file:line | original behaviour | C++ default |
   effect (outputs, size, configurations) | test |`. When the correction changes distributions, add the measured
   effect in the per-reaction L2 section: an L2 run in both modes, `simc_compare` of the default mode against the
   Fortran.
6. **Baselines.** A correction changes the default-mode regression baselines (`regression_corrected_*` and the
   `*_corrected_*` families). Regenerate them (chapter 2 §2.6) and state in the commit which families changed and why.
   The compat baselines must not change, and the test `regression_alloff_all_equals_compat_*` must still pass.
7. **User manual.** Add one line to the user-facing summary of corrections and the key to the list of the
   `corrections` section (chapter 4 §4.2.4), and the row to the developer-manual table (chapter 3 §3.7). The unit tests
   `compat_policy_*` check that every field has a FORTRAN_DIFFERENCES.md row and appears in both manuals.

## 5.6 Ambiguous cases, quirks and the acceptance mode

* **Category B**: keep the Fortran in both modes, write `FORTRAN-DIFF-CANDIDATE(<id>)` with the question, and add a §4
  row to FORTRAN_DIFFERENCES.md. These findings form the expert list, for the user and a physicist.
* **Category D**: keep the Fortran, write `FORTRAN-QUIRK(...)` with the reason, and add a §5 row when the behaviour can
  surprise a user.
* **Category C**: the acceptance mode (`doing_phsp`) keeps the Fortran behaviour, marked `FORTRAN-OPEN`, until the user
  decides.
