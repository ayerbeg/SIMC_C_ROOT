# 5. Fortran compatibility layer

Policy (D-031): **clear Fortran bugs are corrected by default**; the run option `fortran_compat` restores the exact
Fortran behaviour so that the bitwise tests (L1 tables, captures, RANLUX full runs, the compat regression baselines) can
still prove the translation. The complete list of differences is [FORTRAN_DIFFERENCES.md](FORTRAN_DIFFERENCES.md).

## 5.1 Categories and markers

| Category | meaning | default mode | `--fortran-compat` | marker in the code |
|---|---|---|---|---|
| A | clear Fortran bug | corrected | Fortran | `// FORTRAN-BUG(D-xxx): original Fortran <file:line>: <code>; corrected because <reason>` |
| A-NP | clear bug in a path that is not ported | note only | — | (none left at P15.D1) |
| B | ambiguous, maybe intended (the "expert list") | Fortran | Fortran | `// FORTRAN-DIFF-CANDIDATE(D-xxx): ... Question: ...` |
| C | open question with the user (acceptance mode, D-009/D-028) | Fortran | Fortran | `// FORTRAN-OPEN(D-031 flag 1)` |
| D | faithful odd behaviour, not a bug (precision, formats, dead code, guards) | Fortran | Fortran | `// FORTRAN-QUIRK(...)` |
| DEV | deliberate design deviation of SIMC++ (JSON input, exit codes, no `.bin`, arm code 6 refused, ...) | SIMC++ | SIMC++ | FORTRAN_DIFFERENCES.md §6 |

Who decides: findings come from the Fortran reports (`reference/P*.F*_report.md`) or from the C++ reading; the director
classifies them in a decision (`D-0xx`: e.g. D-057 for rho, D-061 SOS/HRS, D-067 target field).

> **Note:** an agent that suspects a bug keeps the Fortran behaviour and reports it; it does not correct on its own.

## 5.2 How the switch reaches the code

There is no global. The flag is set once and becomes one object of named corrections (task STYLE.R3, D-097):

```
simc++ --fortran-compat  |  JSON "run": {"fortran_compat": true}
  → driver::RunOptions::fortran_compat                         (CommandLine.cpp)
  → SetupOptions::fortran_compat → BuildRunSetup:
        RunSetup::fortran_compat   the mode: run log, output metadata, --threads refusal only
        RunSetup::corrections      simc::CompatPolicy (core/CompatPolicy.h): one bool per Category A correction,
                                   all false in compat mode; in the default mode all true unless the input's
                                   "corrections": {"<field>": false} switches single ones off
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

The field names, their keys and the FORTRAN_DIFFERENCES.md rows they correct are listed in core/CompatPolicy.h
(`CompatPolicy::Fields()`) and in the developer manual, chapter 3 §3.7, which also explains how compat mode would be
deleted (delete the struct: the compiler lists every branch).

**Which Fortran** (task U.R, D-080): `--fortran-compat` reproduces the upstream commit recorded in `UPSTREAM_SIMC`
(59ccdf6). Where upstream fixed a finding itself (D-006 kaon decay mass, D-038 F1 Δ++ STOP; chapter 7) the compat
mode follows the fix. The former compat target 294f662 (`--compat-target 294f662`, task U.R) was retired (D-097): the
option and its JSON key are refused, and the frozen 294f662 behaviour is reproduced only by the releases
v2.0/v2.1-fortran59ccdf6 (and v1.0-fortran294f662). Exceptions that compat does not reproduce at 59ccdf6: U-A1 nuclear elastic (the 20d46fc code is kept),
U-A2/U-A4 (no STOP, no ntuple overflow), U-A3 pion 1/Z (old weight, pending JeffersonLab/simc_gfortran#75); see
chapter 7.

The run log prints the mode (` SIMC++: fortran_compat = true/false ...`), and the summary JSON records it
(`run.fortran_compat`, D-054), which `simc_compare` uses to choose the pass_cuts window (chapter 2).
`--fortran-compat` also refuses `--threads N > 1` (the exact reproduction needs one stream in the Fortran order).

Where the switches live: `grep -rn "corrections\.\|corrections()\.\|corr\.\|corr_\." src include` lists the
branches (src/setup, src/driver, src/output, src/material, src/optics, src/radiation, src/reactions, src/physics,
src/spectrometers). `grep -rn fortran_compat src include` lists only the mode itself: the input, the set-up, the run
log, the output metadata and the `--threads` refusal.

![The two behaviour modes: what each Category of finding does by default and with --fortran-compat, and how the switch reaches the code](../figures/compat_switch.png)

## 5.3 Adding a correction (Category A)

1. **Decision.** The finding must have a D-number and Category A (DECISIONS.md). Note the Fortran file:line, what the
   Fortran does, what the correction does, and whether the correction changes the number of random draws (D-058).
2. **Code.** Add a field to `simc::CompatPolicy` (core/CompatPolicy.h, default `true`) and its row to
   `CompatPolicy::Fields()` (key = field name, the FORTRAN_DIFFERENCES.md id). Keep the Fortran path and add the
   corrected one behind that field, read from `RunSetup::corrections` or from the policy the kernel already receives
   (never read the mode `fortran_compat` or a global):

   <!-- from: src/driver/SimcRun.cpp -->
   ```cpp
   // FORTRAN-BUG(D-006): original Fortran simc.f:237: `recon%p%delta .ge. (SPedge%e%delta%max-slop%MC%p%delta%used)`;
   // corrected because the hadron-arm delta must be tested against the hadron-arm limit SPedge%p%delta%max, like the
   // other five hadron-arm tests (copy-paste of l.231). corrections.pass_cuts_hadron_delta = false (compat mode, or the
   // key of that name in the default mode, task RT2.C1) keeps the electron-arm limit.
   bool PassCuts(const RunSetup& S, const Event& r) {
       const auto& E = S.SPedge;
       const auto& M = S.slop.MC;
       const double p_delta_max = S.corrections.pass_cuts_hadron_delta ? E.p.delta.max : E.e.delta.max;
   ```

   (`driver::PassCuts`, the first correction of the project.) The compat path must stay bitwise the
   Fortran, including its random draws.
3. **Both-mode test.** Add an item to `tests/fortran_diff/test_fortran_differences.cpp` (a function registered in
   `items()` under the id, e.g. `"D061_F1e_hrs_vdc_rotation"`) that shows **both** behaviours: `fortran_compat = true`
   gives the Fortran result (ideally against a reference table or run), the default gives the corrected one. Add the id
   to `SIMC_FORTRAN_DIFF_ITEMS` in tests/fortran_diff/CMakeLists.txt (CTest `fortran_diff_<id>`, labels
   `fortran_diff;unit`). Corrections visible only in a full run can instead be tested by a RANLUX full run in both modes
   (tests/l1, `ranlux_fullrun.sh`).
4. **The L1 / replay tests keep running in compat** (they pass `CompatPolicy::Fortran()`, `RunSetup::setFortranCompat(true)` or `--fortran-compat`); check
   that they still pass bitwise.
5. **FORTRAN_DIFFERENCES.md row** in §2 (Category A): `| id | Fortran file:line | original behaviour | C++ default |
   effect (outputs, size, configurations) | test |`, plus the measured effect in the per-reaction L2 section when the
   correction changes distributions (an L2 run in both modes, `simc_compare` corrected vs Fortran).
6. **Baselines.** A correction changes the corrected-mode regression baselines (`regression_corrected_*` and the
   `*_corrected_*` families): regenerate them (chapter 2 §2.6) and state in the commit which families changed and why.
   The compat baselines must not change.
7. **User manual**: one line in the user-facing summary of corrections, and the key in the list of the `corrections`
   section (chapter 4 §4.2.4); the developer-manual table (chapter 3 §3.7). The unit tests `compat_policy_*` check
   that every field has a FORTRAN_DIFFERENCES.md row and appears in both manuals.

## 5.4 Ambiguous cases, quirks and the acceptance mode

* Category B: keep the Fortran in both modes, write `FORTRAN-DIFF-CANDIDATE(D-xxx)` with the question, add a §4 row in
  FORTRAN_DIFFERENCES.md. These items form the expert list (P15.X) for the user and a physicist.
* Category D: keep, write `FORTRAN-QUIRK(...)` with the reason (e.g. `FORTRAN-QUIRK(D-012 F2)`), add a §5 row when it
  can surprise a user.
* Category C: the acceptance mode (`doing_phsp`, D-009/D-028) stays Fortran with `FORTRAN-OPEN(D-031 flag 1)` until the
  user answers.
