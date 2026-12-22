# Differences between SIMC++ and the Fortran SIMC (user guide)

The complete, line-by-line list is [FORTRAN_DIFFERENCES.md](FORTRAN_DIFFERENCES.md), presented as a catalogue in
chapter 6. Each item there gives the Fortran file and line, the original behaviour, the C++ behaviour, the measured
effect and the test that covers it. This guide summarises it for users: **what changes in your numbers, and when**.
"The Fortran" here is SIMC (October 2026), the version that SIMC++ follows. Everything in section 1 is undone by the
compat mode (`--fortran-compat`), and each correction can also be switched off alone with its key in the
`corrections` section of a JSON input. The last column of each table is the identifier of the finding in the
catalogue.

## 1. Corrections of the default mode (Category A)

### Changes that can move yields, weights or acceptances

| finding | when it matters | what changes in the default mode | id |
|---|---|---|---|
| pass_cuts | every run where the reconstructed hadron delta can lie between `SPedge%p%delta%max` and `SPedge%e%delta%max` | the Fortran tests the hadron delta against the **electron** delta maximum (simc.f:244): its hadron upper limit is `SPedge%e%delta%max` + slop(e arm) − slop(hadron arm) (delta slop 0.5 % for HMS, SHMS and HRS, 1.0 % for SOS) instead of `SPedge%p%delta%max`. The default mode uses the hadron limit. This changes `wtcontr` (the pass_cuts sum of simc.f:318-320, computed whether or not `hard_cuts` is set), the resolutions, and with `hard_cuts` the accepted events. **Fortran too low** when `SPedge%e%delta%max` < `SPedge%p%delta%max` and accepted hadrons reach the window: in the RealTests H(e,e'p) benchmark heep_5750_q19_hms_sos (HMS e− ±10 %, SOS p ±15 %, `hard_cuts = 0`, 2e5 events; Fortran hadron limit 9.5 %) the Fortran `wtcontr` is 1.755 ± 0.020 % (norad) and 1.488 ± 0.018 % (rad) lower than with the corrected cut (measured on both the Fortran and the SIMC++ trees); the Fortran ΣWeight of the rho runs is 24 % to 34 % lower. **Fortran too high** when the electron limit is the larger one and hadrons reach beyond the hadron limit: the default mode gives −0.01 % to −0.23 % in the K3 H(e,e'p) runs and up to −24 % in spect_mode runs. 0 when no accepted hadron has a reconstructed delta between the two limits. With the Fortran (or `--fortran-compat`) the under-count is avoided by setting `SPedge%e%delta%max` ≥ `SPedge%p%delta%max` (+ 0.5 % for an SOS hadron arm with an HMS/SHMS/HRS electron arm); equal effective limits give the corrected result | D-006 |
| survival momentum | kaon and SIDIS runs with `doing_decay = 0` | the survival probability uses the hadron's own momentum, not the central momentum: the kaon **weights** (and K± SIDIS weights) and the `decdist` column | D-043 F5, D-051 F6 |
| aerogel distance | decay-OFF kaon/SIDIS runs with an HMS hadron (path length with the missing square root); SHMS unaffected | survival probability | D-043 F6, D-051 F6 |
| HRS | every HRS-L/HRS-R run | the intended transport lengths (Fortran: path length −3e232 cm, "decays" everywhere, kaon survival weight +Inf) and the 45° VDC rotation (Fortran: no rotation). HRS acceptance, FP path, decay | D-061 F1, F1e |
| Delta tail 1 | radiative Delta runs | the incoming electron radiates (the Fortran fails every such try): Ntried, wtcontr | D-048 F2 |
| Delta D/A | Delta runs on D or A | they run (the Fortran always STOPs); there is no Fortran reference for them | D-048 F1 |
| Benhar SF | A(e,e'p) with `use_benhar_sf` | the proper differential spectral function of each node instead of a bin probability divided by the event's own Pm² (divergent at small Pm): weights, wtcontr | D-033 F3 |
| SIDIS | SIDIS events with all PDFs 0, or D/A runs with `do_fermi` and a negative x_Bj | weight 0 instead of NaN; the run no longer STOPs | D-051 F1, F2 |
| π0 SIDIS | π0 SIDIS | the d̄ fragmentation function and the π0 mass | D-051 F4 |
| rho | rho runs | energy loss of the ρ with its own angles; efer of D/³He; yptar sign of far-side pions; a NaN pion (1 event per 1e5) | D-057 F1, F6, F9, F21 |
| rho decay | rho runs | no decay after a failed try: no weight change, but the **random stream** differs from the Fortran's | D-057 F2 |
| collimator / decay | pion/kaon runs with collimators or decay | a particle that ranges out in the collimator stops; the track after a decay ends at the right z (≤ 0.28 cm in the path length, no acceptance decision changed in the captures) | D-037 F4, F7 |
| π0 / calorimeter | π0 runs with `doing_decay = 1`; calorimeter as electron arm with decay; π0 photon path | photons (and an electron) never decay, so the run works (the Fortran STOPs); each photon path starts at 0 | D-062 G1, G2, G3 |
| π0 in HMS/SHMS with decay | π0 transported in the HMS/SHMS with `doing_decay = 1` | the π0 is stable (the Fortran STOPs) | D-068 |
| target field | `using_tgt_field` with `targ_Bphi` not on an arm's side, or field on the hadron side with targ_Bangle < θp | the field angles of the arms | D-067 T1, T2 |
| NaN guards | rare edge events (A(e,e'p) extreme edges; H elastic rounding) | NaN events are rejected or clamped instead of carrying NaN values | D-033 F7, D-028 F2 |
| raddeg | rotated apertures of the HMS, SHMS, SOS and HRS | π/180 exactly instead of 8 digits: one aperture decision changed in 1.8e7 tries (one event at the HMS dipole entrance in a 1e6-event H(e,e'p) run at 10600 MeV) | D-015 F9 |
| HMS Cherenkov | HMS runs with `mc_smear` | the gas between the Cherenkov mirror and the exit window is scattered as gas and the exit foil once (the Fortran scatters the foil twice and the gas never): slightly smaller scattering at the S2 hodoscope and the calorimeter (wtcontr +0.10 % in an H(e,e'p) test, within its error) | D-015 F7, D-093 |
| extreme trip | pudding can or cryo17 with a hadron angle > 45° | the hadron energy-loss limits (e.g. 1.3565 → 1.3591 MeV) | D-017 |

### Changes in tree columns only (no effect on weights)

| column | change | id |
|---|---|---|
| kaon `saghai` | the Saghai cross section (the Fortran writes 0 in every event; its tables were also read off by one line and on a wrong s grid) | D-043 F1, F2, F3 |
| Delta `sigcm` | a meaningful pion fit value (the Fortran's is garbage, NaN in 0.4 % of the events) | D-048 F3 |
| true y_tar `hsytari`, `ssytari` | the sign of the arm's own side instead of the column's side; differs only when both arms are on the same side of the beam | D-092 |
| internal values (`sigcm2` above W = 2 GeV, vertex PmPer, Mh2_final) | not written to any output | D-038 F10, D-033 F5, D-051 F9, D-057 F3 |

### Changes in the text reports only

| file | change | id |
|---|---|---|
| `.hist` `CENTRAL.sigcc` of pion, kaon and Delta runs | computed at the real central kinematics (the Fortran's is ×4.9 to ×11 off). A report value; not used anywhere else | D-038 F5, D-043 F13, D-048 F9 |
| `.geni` | SHMS "Q3 mid" shows q3_mid (Fortran: q2_mid); SOS/HRS slit hor/vert in label order; the SHMS "DC1, DC2" label; HRS "Successes" lines; a "Collimator stops (pi/mu)" line | D-011, D-060, D-061 F8, D-037 F2 |
| `.geni` HMS/SHMS slit counters with collimators | each slit counter counted once per ray (Fortran: once per collimator step) | D-021, D-037 F1 |
| `.hist` | integers written as integers (Fortran: T/F); angle offsets in mr; the Delta title | D-018 |
| `.hist` titles; rho `.geni`/`.gen`/`.hist` P-arm lines | titles for coherent π−, π0 SIDIS, A ≥ 3 kaon SIDIS (the Fortran STOPs), D/³He rho; rho P-arm histograms filled with the decay pion | D-038 F15, D-051 F12, F14, D-057 F15, F18 |
| log | the de Forest cos φ warning is printed; the Delta warning text | D-014, D-048 F6 |

### Changes in what is accepted as input

| input | default mode | id |
|---|---|---|
| arm code 6 | rejected (both modes) | D-032 |
| π0 from the neutron on hydrogen | refused (the Fortran runs it with a neutron mass on a proton target) | D-038 F2 |
| `doing_decay` with a hadron that is not π/K | refused (the Fortran STOPs silently at the first decay) | D-037 F9 |
| SHMS LSA tune | checked at every call (no valid input affected) | D-025/D-032 |

Three differences of the translation were fixed by upstream SIMC itself and are no longer differences from SIMC
(October 2026): the mass of the pion after a K → ππ decay, the run of H(e,e'π−)Δ++ (SIMC (January 2026) stops), and
the SIDIS `pfermi` column (NaN in SIMC (January 2026)). The overwritten columns of π0 and rho runs with the target field
existed only in the tree layout of SIMC (January 2026), which SIMC++ no longer writes.

## 2. Kept as in the Fortran: acceptance mode (Category C)

The user has not decided this question yet, so the Fortran behaviour is kept in both modes. On hydrogen, `doing_phsp` keeps the
elastic kinematics; radiation stays on; the target mass for the photon limits is 0
([5.8](../../manual/markdown/user/05_reactions.md#58-phase-space-and-acceptance-runs-doing_phsp)).

## 3. Questions open for experts (the expert list)

These Fortran behaviours **might** be intentional. SIMC++ keeps them in both modes (`docs/translation/markdown/FORTRAN_DIFFERENCES.md` §4).
In plain words:

* **Delta weight without cross section**: Delta yields are not rates. A related question is whether a factor 2 is
  missing when both proton-energy roots are physical.
* **Radiative corrections**: a disabled tail can still be drawn with `one_tail`. Switching off the hadron tail also
  removes the electron-proton interference term. With `intcor_mode = 0` part of a term is lost. The input `lambda` is
  overwritten. A few values are stale for specific flag settings.
* **D(e,e'p)** has no hadron-angle jacobian (≤ 1.5 %); A(e,e'p) has one. He-3 and He-4 use the C-12 spectral function.
* **Spectrometer details**: HMS hodoscope 2 is tested with the limits of hodoscope 1. The SHMS drift lengths differ from
  the COSY values. The beer-can radius differs between two routines. The last 7.62 cm of the SOS have no path length
  and no decay. SOS and HRS reconstruct with the raster position, HMS and SHMS without. The HRS aerogel distance.
* **Collimators and decay**: the collimator scattering ignores `mc_smear`; the pion absorption parameters; where a
  decay inside a magnet is applied.
* **Pion and kaon models**: coherent production uses nucleon models. The input final-nucleus mass is ignored for
  coherent production. A new Δ mass is drawn when the tail-1 radiation recomputes the event. The MAID amplitudes are
  single precision. The kaon decay model is fixed. The Saghai angles, the Saghai table records, the proton mass for Σ−.
* **SIDIS**: the missing-mass threshold formula and its use for kaons and with Fermi motion; the generated hadron range
  with radiation; R_h for deuterium.
* **Rho**: no Fermi motion for D and ³He; s without Fermi terms; t at the pole mass; the decay frame; the xptar formula;
  the radiation of the neutral ρ (70 % of the tail-3 tries fail); a new ρ when tail 1 recomputes the event.
* **Calorimeter and π0**: the calorimeter windows reuse the values of the previous trip. A `drift_to_cal` of 0 is not
  checked. A second photon pair is drawn in tail 1. A π0 in the HMS or SHMS is transported as a charged particle and is
  bent in the target field.
* **Target field**: the step limit depends on the arm side; the convergence test; the constant 90/E; a polarization
  vector without `targ_Bphi`.
* **Bookkeeping**: with ngen < 0, wtcontr is divided by the tries; `doing_herho` only for A = 3; SAVEd values in a few
  report quantities.

## 4. Deliberate differences of SIMC++ (Category DEV)

* Default generator mt64 instead of RANLUX; RANLUX available ([8.2](../../manual/markdown/user/08_running_and_reproducibility.md#82-random-number-generators-mt64-and-ranlux)); `random_state_file` ignored.
* STOP → exit status 3; rejected input → 2 (the Fortran always exits 0).
* JSON input as a superset of the `.inp`; plug-in selection; `--threads`.
* Outputs: the ROOT tree written directly, plus the summary JSON and `.gen.root`; no `.bin`.
* The model tables are read from the data directory at start-up and md5-checked by the tests; a missing file stops the run
  before it begins.
* When no spectral function exists for a nucleus, the fallback to another table prints a warning and can be overridden from the JSON.
* rho on A ≥ 4 and rho with another reaction flag or with `doing_pizero` are refused at input.
