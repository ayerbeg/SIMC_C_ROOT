# SIMC++ output formats (P1.4)

The C++ writes outputs that can be compared directly with the Fortran SIMC outputs:

| Fortran output | C++ sink (registry name) | C++ file |
|---|---|---|
| `worksim/<run>.bin` → `make_root_tree` → `<run>.root`, tree `h10` | `RootTreeSink` (`root_tree`) | `<output_dir>/<run>.root`, tree `h10` |
| `outfiles/<run>.hist` (simc.f:report) + `outfiles/<run>.geni` (stop counters) | `RunSummarySink` (`run_summary`) | `<run>.summary.json` (+ `<run>.summary.txt`) |
| `outfiles/<run>.gen` (diagnostic histograms) | `GenHistSink` (`gen_hist`) | `<run>.gen.root` (TH1D) |

`tools/hist2json` converts a Fortran `.hist` + `.geni` into the same `summary.json` layout. The comparison tool can
therefore read both codes in one format.

All sinks implement `IOutputSink` (include/simc/stages/IOutputSink.h). The driver calls `beginRun(setup)` once,
`fill(main, vertex, orig, recon, success)` once per **tried** event, and `endRun(summary)` once.
Each sink accepts an optional JSON config `{"file": "..."}`.

## 1. Tree `h10` (RootTreeSink)

- Source of truth: NtupleInit.f (tags and order), results_write.f:results_ntu_write (values),
  util/root_tree/make_root_tree.f + froot.c (tree `h10`, one `Float_t` leaf per tag, branch title = name).
- Only successful events are written (results_write.f:34).
- Each value is computed in double precision and stored as `Float_t`, like make_root_tree's `real*4 ntup_out`.
- **One layout**: the NtupleInit.f/results_write.f of upstream SIMC 59ccdf6 (rewritten by e4dd175), §1u
  (`NtupleColumnsFor(setup)`, `FillNtuple`, src/output/NtupleLayout.cpp; every column is one `NtupleColumn` entry that
  carries its tag, source, units, Fortran line and fill function, developer manual §4.4.1). The layout of SIMC 294f662,
  selected before by `--tree-layout legacy` / `"output": {"layout": "legacy"}`, was removed (task STYLE.RET, D-097):
  both are refused with exit 2, and `--tree-layout upstream` / `"layout": "upstream"` are accepted and change nothing.
  The column table below (columns 1-46) and §1b-§1g describe that **removed** 294f662 layout. They are kept because §1u
  refers to them for the formulas (columns 1-24, the (e,e'p) values, the π0 photon and field columns, which are computed
  the same way) and as the column map of the releases that still write it (v1.0-fortran294f662, v2.0/v2.1-fortran59ccdf6
  with `--tree-layout legacy`). Their column numbers are not those of the current tree.
- Column counts (§1u): (e,e'p) family (`doing_hyd_elast`, `doing_deuterium`, `doing_heavy`, `doing_nuc_elast`, and
  `doing_phsp`, which keeps `doing_hyd_elast`) 53; pion and Delta 64 (76 with `doing_pizero`); kaon 66; SIDIS 64 (76);
  rho 67; `using_tgt_field` +8 for every meson reaction. The layout is chosen from the run flags.
- **Arm assignment** (results_write.f:64 and 89; upstream 59ccdf6 l.43 and 93): `hs*` = the spectrometer on the beam
  **right** (HMS, HRSR) and `ss*` = the one on the **left** (SOS, HRSL, SHMS). The test is made on `electron_arm` only, so
  this holds when the two arms are on opposite sides of the beam; which spectrometer each side holds in a run is written in
  the file itself (§1h).
  - `electron_arm` = 1, 3, 7 (beam-right spectrometers, `core/SpectrometerId.h`): `hs*` holds the electron, `ss*` the hadron.
  - `electron_arm` = 2, 4, 5, 8: `hs*` holds the hadron and `ss*` the electron. (The Fortran also lists 6, the retired SHMS
    LSA tune; SIMC++ rejects 6 at input, D-032.)
  - Any other value: columns 1-24 keep the previous event's values. This matches the static Fortran array, which the Fortran
    reports as "results_write not yet set up".
  - In the table, R and L are the right-side and left-side particle: `e` or `p` depending on the case above.
- **Switched-off arm (`spect_mode`, D-065 S1, task P15.2)**: with `spect_mode` = 1 (both arms off), −1 (electron arm off) or
  −2 (hadron arm off) the arm Monte Carlo is not called for that arm (simc.f:1612-1618 / 1806-1812). Its `*delta`, `*yptar`,
  `*xptar` then hold the SP values (vertex after energy loss and multiple scattering, no aperture test), while its focal-plane
  columns `*xfp`, `*xpfp`, `*yfp`, `*ypfp` and the reconstructed `*ytar` are **0.0 in every event** (the Fortran never writes
  them; `main` is a zero-initialised SAVEd variable). SIMC++ writes the same 0.0 in both modes: these zeros are not
  measurements and must be excluded from any FP/ytar analysis of such runs. Any other `spect_mode` value means "both arms
  on" (dbase.f:531-532); the corrected mode warns about values outside {0, 1, −1, −2} (D-065 S2).
- Units are those of the Fortran ntuple. The `!mr` comments in results_write.f are wrong: the stored values are slopes
  (rad), as the reference tree shows (hsyptar is about ±0.03).

Removed 294f662 (e,e'p) layout, 46 columns (columns 1-24 are also those of §1u):

| # | branch | C++ source | units | Fortran |
|---|---|---|---|---|
| 1 | `hsdelta` | `recon.R.delta` | % | results_write.f:65/91 |
| 2 | `hsyptar` | `recon.R.yptar` | slope (rad) | results_write.f:66/92 |
| 3 | `hsxptar` | `recon.R.xptar` | slope (rad) | results_write.f:67/93 |
| 4 | `hsytar` | `recon.R.z` | cm | results_write.f:68/94 |
| 5 | `hsxfp` | `main.arms.FP.R.x` | cm | results_write.f:69/95 |
| 6 | `hsxpfp` | `main.arms.FP.R.dx` | slope (rad) | results_write.f:70/96 |
| 7 | `hsyfp` | `main.arms.FP.R.y` | cm | results_write.f:71/97 |
| 8 | `hsypfp` | `main.arms.FP.R.dy` | slope (rad) | results_write.f:72/98 |
| 9 | `hsdeltai` | `orig.R.delta` | % | results_write.f:73/102 |
| 10 | `hsyptari` | `orig.R.yptar` | slope (rad) | results_write.f:74/103 |
| 11 | `hsxptari` | `orig.R.xptar` | slope (rad) | results_write.f:75/104 |
| 12 | `hsytari` | `main.target.z * sin(theta_R)` | cm | results_write.f:76/105 |
| 13 | `ssdelta` | `recon.L.delta` | % | results_write.f:77/106 |
| 14 | `ssyptar` | `recon.L.yptar` | slope (rad) | results_write.f:78/107 |
| 15 | `ssxptar` | `recon.L.xptar` | slope (rad) | results_write.f:79/108 |
| 16 | `ssytar` | `recon.L.z` | cm | results_write.f:80/109 |
| 17 | `ssxfp` | `main.arms.FP.L.x` | cm | results_write.f:81/110 |
| 18 | `ssxpfp` | `main.arms.FP.L.dx` | slope (rad) | results_write.f:82/111 |
| 19 | `ssyfp` | `main.arms.FP.L.y` | cm | results_write.f:83/112 |
| 20 | `ssypfp` | `main.arms.FP.L.dy` | slope (rad) | results_write.f:84/113 |
| 21 | `ssdeltai` | `orig.L.delta` | % | results_write.f:85/114 |
| 22 | `ssyptari` | `orig.L.yptar` | slope (rad) | results_write.f:86/115 |
| 23 | `ssxptari` | `orig.L.xptar` | slope (rad) | results_write.f:87/116 |
| 24 | `ssytari` | `-main.target.z * sin(theta_L)` | cm | results_write.f:88/117 |
| 25 | `q` | `recon.q/1000` | GeV/c | results_write.f:121 |
| 26 | `nu` | `recon.nu/1000` | GeV | results_write.f:122 |
| 27 | `Q2` | `recon.Q2/1e6` | (GeV/c)^2 | results_write.f:123 |
| 28 | `W` | `recon.W/1000` | GeV | results_write.f:124 |
| 29 | `epsilon` | `recon.epsilon` |  | results_write.f:125 |
| 30 | `Em` | `recon.Em/1000` | GeV | results_write.f:126 |
| 31 | `Pm` | `recon.Pm/1000` | GeV/c | results_write.f:127 |
| 32 | `thetapq` | `recon.theta_pq` | rad | results_write.f:128 |
| 33 | `phipq` | `recon.phi_pq` | rad | results_write.f:129 |
| 34 | `corrsing` | `(recon.e.P - Mp*Ebeam/(2*Ebeam*sin^2(recon.e.theta/2)+Mp))/1000` | GeV | results_write.f:55-56,247 |
| 35 | `Pmx` | `-recon.Pmx/1000` | GeV/c | results_write.f:61,248 |
| 36 | `Pmy` | `(recon.Pmz*uq.y - recon.Pmy*uq.z)/sqrt(uq.y^2+uq.z^2)/1000` | GeV/c | results_write.f:59-60,249 |
| 37 | `Pmz` | `-(recon.Pmy*uq.y + recon.Pmz*uq.z)/sqrt(uq.y^2+uq.z^2)/1000` | GeV/c | results_write.f:57-58,250 |
| 38 | `PmPar` | `recon.PmPar/1000` | GeV/c | results_write.f:251 |
| 39 | `PmPer` | `recon.PmPer/1000` | GeV/c | results_write.f:252 |
| 40 | `PmOop` | `recon.PmOop/1000` | GeV/c | results_write.f:253 |
| 41 | `fry` | `-main.target.rastery` | cm | results_write.f:254 |
| 42 | `radphot` | `main.output.radphot/1000` | GeV | results_write.f:255 |
| 43 | `sigcc` | `main.weights.sigcc` | ub/sr (H) or ub*MeV^2/sr^2 | results_write.f:256 |
| 44 | `Weight` | `main.weights.weight` |  | results_write.f:257 |
| 45 | `theta_e` | `recon.e.theta` | rad | results_write.f:258 |
| 46 | `theta_p` | `recon.p.theta` | rad | results_write.f:259 |

Signs:
- `hsytari = +z·sinθ(right arm)` and `ssytari = −z·sinθ(left arm)`.
- `fry = −main.target.rastery`.
- `Pmx/Pmy/Pmz` are the "Heepcheck" components (results_write.f:57-61).
- `corrsing` uses the nominal `Ebeam` and Mp = 938.27231.

### 1b. Removed 294f662 layout: Pion layout (doing_pion; NtupleInit.f:101-190, results_write.f:131-186)

Columns 1-33 are those of the table above (same arm assignment). Then:

| # | branch | C++ source | units | Fortran |
|---|---|---|---|---|
| 34 | `missmass` | `main.output.mm/1000` (complete_recon_ev: sign(mm²)·sqrt\|Em²−Pm²\| with Em = ν + Mtar_struck − E_π) | GeV | results_write.f:134 |
| 35 | `mmnuc` | `main.output.mmA/1000` (missing mass on the nucleus, M instead of Mtar_struck) | GeV | results_write.f:135 |
| 36 | `phad` | `recon.p.P/1000` | GeV/c | results_write.f:136 |
| 37 | `t` | `main.output.t/1e6` (recon; SIMC sign: −t_Mandelstam) | GeV² | results_write.f:137 |
| 38 | `pmpar` | `recon.PmPar/1000` | GeV/c | results_write.f:138 |
| 39 | `pmper` | `recon.PmPer/1000` | GeV/c | results_write.f:139 |
| 40 | `pmoop` | `recon.PmOop/1000` | GeV/c | results_write.f:140 |
| 41 | `fry` | `-main.target.rastery` | cm | results_write.f:141 |
| 42 | `radphot` | `main.output.radphot/1000` | GeV | results_write.f:142 |
| 43 | `pfermi` | `pfer/1000·\|d\|/d`, d = p̂fermi·q̂(vertex) (d = 0 → 1e-20) | GeV/c | results_write.f:143-145 |
| 44 | `siglab` | `main.weights.sigcc` (d⁵σ incl. Delta factor and Coulomb factor) | µb/MeV/sr² | results_write.f:146 |
| 45 | `sigcm` | `main.output.sigcm` (peepi) | µb/MeV²/rad | results_write.f:147 |
| 46 | `Weight` | `main.weights.weight` |  | results_write.f:148 |
| 47 | `decdist` | `main.output.decdist` (0 without a decay) | cm | results_write.f:149 |
| 48 | `Mhadron` | `sqrt(main.output.Mh2_final)` (the muon mass after a π decay) | MeV | results_write.f:150 |
| 49 | `pdotqhat` | `pfer/1000·d` | GeV/c | results_write.f:151 |
| 50 | `Q2i` | `vertex.Q2/1e6` | GeV² | results_write.f:152 |
| 51 | `Wi` | `main.reaction.w/1000` (vertex, Mtar_struck) | GeV | results_write.f:153 |
| 52 | `ti` | `main.reaction.t/1e6` (vertex) | GeV² | results_write.f:154 |
| 53 | `phipqi` | `main.reaction.phi_pq` (vertex) | rad | results_write.f:155 |
| 54-65 | `xcal_gamma1`, `ycal_gamma1`, `Egamma1`, `Pgamma1x/y/z`, `xcal_gamma2`, `ycal_gamma2`, `Egamma2`, `Pgamma2x/y/z` | doing_pizero only: the calorimeter positions (written by the calorimeter arm, P14.3; −1e10 for a missed photon, 0 with HMS/SHMS) and the lab photons of pizero_decay (MeV) | cm, MeV | results_write.f:172-185 |

`pfer`, `pferx..z` are COMMON /pfermi/ (`MainEvent::fermi`) of the event. The validation captures prove the 53 columns
bit for bit (`l1_simcrun_replay_pion_*`).

### 1c. Removed 294f662 layout: Kaon layout (doing_kaon; NtupleInit.f:101-166, results_write.f:131-166)

Columns 1-53 are those of the pion layout (§1b), with the kaon meanings below, then two kaon columns:

| # | branch | C++ source | units | Fortran |
|---|---|---|---|---|
| 44 | `siglab` | `main.weights.sigcc` (peeK, incl. the Coulomb factor; without the survival probability) | µb/MeV/sr² | results_write.f:146 |
| 45 | `sigcm` | `main.output.sigcm` (= sig_factorized) | model units | results_write.f:147 |
| 46 | `Weight` | `main.weights.weight` (× survival probability when doing_decay = 0) |  | results_write.f:148 |
| 47 | `decdist` | `main.output.decdist`: the decay distance [cm] with decay ON; the **survival probability** with decay OFF (physics_kaon.f:164) | cm or 1 | results_write.f:149 |
| 48 | `Mhadron` | `sqrt(main.output.Mh2_final)` (μ or π mass after a K decay; a first-half K→ππ decay in transp gives Mπ, as SIMC (October 2026) transp.f:158, D-006) | MeV | results_write.f:150 |
| 54 | `saghai` | `main.output.sigcm1` (Saghai model; 0 for every event in fortran_compat, D-043 F1) | model units | results_write.f:164 |
| 55 | `factor` | `main.output.sigcm2` (factorized model, = `sigcm`) | model units | results_write.f:165 |

With `using_tgt_field` the two kaon columns move to 62/63 (§1g). The kaon captures proved the 55 columns bit for
bit (`l1_simcrun_replay_kaon_*`, removed with the 294f662 target, D-097; no 59ccdf6 reference possible: 59ccdf6 stops on
the first kaon event with an ntuple, results_write.f:317-319, see reference/functions/event_capture_kaon_u59/README.txt).
The kaon decay kernels are checked against the 59ccdf6 tables `decay_kaon_fixedrng_u59` and `mc_decay_kaon_fixedrng_u59` (RET.C1).

### 1d. Removed 294f662 layout: Delta layout (doing_delta; NtupleInit.f:101-158, results_write.f:131-155)

The 53 columns of the pion layout (§1b), with these meanings for H/D/A(e,e'p)π (the proton is detected, the pion missing):

| # | branch | content for doing_delta |
|---|---|---|
| 34 | `missmass` | the missing (pion) mass, recon |
| 36 | `phad` | the proton momentum, recon |
| 37, 52 | `t`, `ti` | t of the proton vertex (Mh² = Mp²), recon / vertex |
| 44 | `siglab` | `main.weights.sigcc` = peedelta: **phase space × photon flux × jacobian, NO cross section** (D-048 F4) |
| 45 | `sigcm` | `main.output.sigcm` = sig_blok (the Brauel π fit at the proton CM angles; not in the weight). fortran_compat: the Fortran value read from the low 8 bytes of binary128 arguments, meaningless, NaN/Inf in ~0.4 % of the events (D-048 F3); default: the fit with the intended arguments |
| 46 | `Weight` | `main.weights.weight` (no cross section, F4) |
| 47, 48 | `decdist`, `Mhadron` | 0 and Mp (no decay) |

The arm prefixes follow `electron_arm` as for every layout (D1: SHMS e⁻, HMS p → `hs*` = proton). The Delta captures prove the
53 columns bit for bit (`l1_simcrun_replay_delta_*`).

### 1e. Removed 294f662 layout: SIDIS layout (doing_semi; NtupleInit.f:192-237, results_write.f:187-215)

Columns 1-33 as the (e,e'p) layout, then:

| # | branch | source | units |
|---|---|---|---|
| 34 | `missmass` | `main.output.mm/1000` (complete_recon_ev, nucleon) | GeV |
| 35 | `ppi` | `recon.p.P/1000` | GeV/c |
| 36 | `t` | `main.output.t/1e6` (recon) | GeV² |
| 37 | `fry` | `-main.target.rastery` | cm |
| 38 | `radphot` | `main.output.radphot/1000` | GeV |
| 39 | `siglab` | `main.weights.sigcc` = peepiX | µb/MeV²/sr² |
| 40 | `sigcent` | `main.weights.sigcent`: never assigned, always 0 (D-051 F5) | |
| 41 | `Weight` | `main.weights.weight` (× the survival probability for K± with doing_decay = 0) | |
| 42 | `decdist` | decay distance [cm] with doing_decay = 1; the survival probability (peepiX) with doing_decay = 0 | |
| 43 | `Mhadron` | `sqrt(Mh2_final)` | MeV |
| 44, 45 | `z`, `zi` | recon / vertex z = E_h/ν | |
| 46, 47 | `pt2`, `pt2i` | recon / vertex p_T² /1e6 | GeV² |
| 48, 49 | `xbj`, `xbji` | recon / vertex x_Bj (proton mass) | |
| 50 | `thqi` | `acos(vertex.uq.z)` (the vertex q angle) | rad |
| 51 | `sighad` | `main.output.sigcm` = peepiX σ_had | GeV⁻² |
| 52 | `jacobian` | `main.reaction.davejac` (peepiX jacobian × 1000) | |
| 53 | `centjac` | `main.reaction.johnjac`: never assigned, always 0 (D-051 F5) | |
| 54 | `pfermi` | `pfer/1000 * sign(p̂_fermi·q̂)`: 0 for every event with pfer = 0 (H, A > 2) in both modes (the 294f662 Fortran wrote 0/0 = NaN, D-051 F3, fixed upstream in e4dd175) | GeV/c |
| 55 | `xfermi` | `main.output.xfermi` (x_Bj with Fermi motion; unchanged without do_fermi) | |
| 56 | `phipqi` | `main.reaction.phi_pq` | rad |

The two SIDIS captures prove the 56 columns bit for bit (`l1_simcrun_replay_semi_{h,d}`).

### 1f. Removed 294f662 layout: Rho layout (doing_rho; NtupleInit.f:192-264, results_write.f:187-229; task P13.2)

The 56 SIDIS columns (§1e, same code: results_write.f:187-215 is shared by doing_semi and doing_rho) with the rho meaning
below, then 3 more (D-057 F14):

| # | branch | source (rho) | units |
|---|---|---|---|
| 9-24 | P-arm `*i` columns | `orig.p`: the detected DECAY PION (rho_decay) | |
| 36 | `t` | `main.output.t/1e6`: the PION t (complete_recon_ev with Mh2 = Mpi2) | GeV² |
| 39 | `siglab` | `main.weights.sigcc` = peerho of the RHO vertex | µb/MeV/sr² |
| 40, 55 | `sigcent`, `xfermi` | never assigned for rho: 0 | |
| 45, 47 | `zi`, `pt2i` | vertex z = E_h/ν and p_T²/1e6 of the rho (computed for every reaction since upstream e4dd175, event.f:990-991; 0 in the 294f662 Fortran) | , GeV² |
| 43 | `Mhadron` | `sqrt(Mh2_final)` = Mpi (139.57018) | MeV |
| 51 | `sighad` | `main.output.sigcm` = peerho dσ/dΩ_cm | µb/sr |
| 52, 53 | `jacobian`, `centjac` | `main.reaction.davejac` (not applied), `main.reaction.johnjac` (peerho) | |
| 54 | `pfermi` | 0 for H (D-051 F3, fixed upstream e4dd175; NaN in the 294f662 Fortran), ±0 for D/³He (pfer = 0, D-057 F4) | GeV/c |
| 56 | `phipqi` | `main.reaction.phi_pq` of the rho | rad |
| 57 | `Mrho` | `main.output.rhomass`: the Breit-Wigner rho mass of the try (generate_rho.f:79) | MeV |
| 58 | `Thrho` | `main.output.rhotheta`: the decay polar angle in the rho rest frame w.r.t. the LAB z axis (rho_decay.f:66; D-057 F8) | rad |
| 59 | `mmnuc` | `main.output.mmA/1000` (missing mass, nucleus) | GeV |

With `using_tgt_field` the 8 columns of §1g come before Mrho (Mrho, Thrho, mmnuc = 65-67). The two rho captures (and the full-run
RANLUX replays) prove the 59 columns bit for bit (`l1_simcrun_replay_rho_{h,d}`).

### 1g. Removed 294f662 layout: Polarized-target field columns (`using_tgt_field`; NtupleInit.f:142-159, 239-256, results_write.f:154-162, 212-220; task P15.2b)

Eight columns follow `phipqi`: pion/kaon/delta 54-61 (kaon `saghai`/`factor` then 62/63, π0 photons 62-73), semi/rho
57-64 (rho `Mrho`, `Thrho`, `mmnuc` then 65-67, π0 photons 65-76). All in radians, [0, 2π) except `th_tarq` in [0, π].
The shipped example (π+ H, HMS e⁻ + SHMS π+) has 61 columns.

| # (pion/semi) | branch | C++ source | Fortran |
|---|---|---|---|
| 54/57 | `th_tarq` | `recon.theta_tarq`: angle between q and the polarization (NaN in every event for targ_pol = 0, D-067 T16) | event.f:1189-1290 (complete_recon_ev) |
| 55/58 | `phitarq` | `recon.phi_targ`: angle between the scattering plane and the polarization | event.f:1189-1290 (complete_recon_ev) |
| 56/59 | `beta` | `recon.beta`: angle between the reaction plane and the transverse polarization | event.f:1189-1290 (complete_recon_ev) |
| 57/60 | `phis` | `recon.phi_s` = φpq − φtarg (Sivers) | event.f:1189-1290 (complete_recon_ev) |
| 58/61 | `phic` | `recon.phi_c` = φpq + φtarg (Collins) | event.f:1189-1290 (complete_recon_ev) |
| 59/62 | `betai` | `main.reaction.beta` (vertex) | event.f:796-896 (complete_ev) |
| 60/63 | `phisi` | `vertex.phi_s` | event.f:796-896 (complete_ev) |
| 61/64 | `phici` | `vertex.phi_c` | event.f:796-896 (complete_ev) |

The polarization vector is always in-plane towards beam left, (−pol·sin|B|, 0, pol·cos|B|) in replay coordinates:
targ_Bphi and the sign of targ_Bangle are ignored (D-067 T15, kept). Not written: `main%phi_targ`, `main%theta_tarq`.
**π0 / rho with the field (D-067 T14, corrected by default):** the Fortran writes the photon values to the columns that
start at the angles (pion 54-65, semi 57-68), overwriting them, and leaves the last 8 photon tags at 0; with doing_rho it
never writes `mmnuc` (0). The default mode writes every value to its own tag; `--fortran-compat` reproduces the Fortran
columns.

### 1u. Upstream layout (the tree layout; upstream NtupleInit.f:84-247, results_write.f:145-320 at 59ccdf6; task U.2)

`UpstreamNtupleColumns(setup)`, `FillUpstreamNtuple` (src/output/NtupleLayout.cpp). Columns 1-24 as §1. Then for every
reaction:

| # | branch | C++ source | units |
|---|---|---|---|
| 25-28 | `q nu Q2 W` | `recon.q/1000`, `recon.nu/1000`, `recon.Q2/1e6`, `recon.W/1000` | GeV/c, GeV, GeV², GeV |
| 29-30 | `xbj epsilon` | `recon.xbj`, `recon.epsilon` | |
| 31-32 | `Em Pm` | `recon.Em/1000`, `recon.Pm/1000` | GeV, GeV/c |
| 33-35 | `qi nui Q2i` | `vertex.q/1000`, `vertex.nu/1000`, `vertex.Q2/1e6` | GeV/c, GeV, GeV² |
| 36 | `Wi` | `main.reaction.w/1000`: set only in the meson block of complete_ev, so **0 for (e,e'p)** (U-B1, kept); rho: GeV/1000 (D-056 R5) | GeV |
| 37 | `xbji` | `vertex.xbj` | |
| 38 | `epsiloni` | `main.reaction.epsilon`: **0 for (e,e'p)** (U-B1, kept) | |
| 39-40 | `Emi Pmi` | `vertex.Emiss/1000`, `vertex.Pmiss/1000` | GeV, GeV/c |

(e,e'p) (`doing_hyd_elast`, `doing_deuterium`, `doing_heavy`, so also `doing_phsp`), results_write.f:287-313: 41-53 =
`corrsing Pmx Pmy Pmz PmPar PmPer PmOop fry radphot sigcc Weight theta_e theta_p`, the sources of §1 columns 34-46.
Total **53**. `doing_nuc_elast`: upstream 59ccdf6 has no branch for it and writes only columns 1-40 (e4dd175 dropped the
4df7351 code, U-A1); SIMC++ gives it the 53 (e,e'p) columns with `corrsing`, `Pmx`, `Pmy`, `Pmz` = 0 (as at 20d46fc, U-B2).
(Its removed 294f662 layout was the 46-column one of 20d46fc.)

Meson production (`doing_pion`, `doing_kaon`, `doing_delta`, `doing_semi`, `doing_rho`), results_write.f:178-286:

| # | branch | C++ source | units |
|---|---|---|---|
| 41 | `missmass` | `main.output.mm/1000` (nucleon) | GeV |
| 42 | `mmnuc` | `main.output.mmA/1000` (nucleus) | GeV |
| 43 | `phad` | `recon.p.P/1000` | GeV/c |
| 44 | `t` | `main.output.t/1e6` (recon) | GeV² |
| 45 | `ti` | `main.reaction.t/1e6` (vertex; rho GeV²/1e6, D-056 R5) | GeV² |
| 46-47 | `z zi` | `recon.zhad`, `vertex.zhad` (every reaction since e4dd175) | |
| 48-49 | `pt2 pt2i` | `recon.pt2/1e6`, `vertex.pt2/1e6` | GeV² |
| 50-53 | `thetapq phipq thetapqi phipqi` | `recon.theta_pq`, `recon.phi_pq`, `main.reaction.theta_pq`, `main.reaction.phi_pq` | rad |
| 54-56 | `pmpar pmper pmoop` | `recon.PmPar/1000`, `recon.PmPer/1000`, `recon.PmOop/1000` | GeV/c |
| 57 | `fry` | `-main.target.rastery` | cm |
| 58 | `radphot` | `main.output.radphot/1000` | GeV |
| 59 | `pfermi` | `pfer/1000·sign(p̂fermi·q̂)` with the 1e-20 guard (0 for pfer = 0, every reaction) | GeV/c |
| 60 | `siglab` | `main.weights.sigcc` | |
| 61 | `sigcm` / SIDIS `sighad` | `main.output.sigcm` | |
| (kaon) 62-63 | `saghai factor` | `main.output.sigcm1`, `main.output.sigcm2` | |
| 62-64 (kaon 64-66) | `Weight decdist Mhadron` | `main.weights.weight`, `main.output.decdist`, `sqrt(main.output.Mh2_final)` | , cm, MeV |
| rho +3 | `Mrho Thrho mmnuc` | `main.output.rhomass`, `main.output.rhotheta`, `main.output.mmA/1000` (a second branch named `mmnuc`, as upstream NtupleInit.f:180) | MeV, rad, GeV |
| π0 +12 | `xcal_gamma1` ... `Pgamma2z` | as §1b 54-65 | |
| field +8 | `th_tarq phitarq beta phis phic betai phisi phici` | as §1g, always the LAST columns (the T14 overwrite of the removed 294f662 layout does not exist here) | rad |

Totals: pion/Delta **64** (π0 76), kaon **66**, SIDIS **64** (π0 76), rho **67**; `using_tgt_field` +8 (pion + π0 + field 84).

Upstream bugs of this layout:
* **U-A2 (Category A, corrected in both modes):** for kaons upstream NtupleInit.f:155-163 declares `saghai factor` (65 tags)
  but results_write.f:222-227 writes `sigcm`, `sigcm1`, `sigcm2` (66 values), so every kaon run with Nntu = 1 STOPs at the
  first event (results_write.f:316-320). SIMC++ declares `sigcm saghai factor` (66 columns). No Fortran tree exists to
  compare with.
* **U-A4 (Category A, latent, corrected in both modes):** π0 + `using_tgt_field` gives 84 values, beyond `ntu(80)`
  (results_write.f:10), `NtupleTag(80)` and make_root_tree's arrays. SIMC++ writes all 84.
* **U-B1 (Category B, kept in both modes):** `Wi` and `epsiloni` are 0 for (e,e'p) (main%W/main%epsilon are set only in the
  meson block, event.f:723-726).

Validation: `l1_simcrun_ranlux_up_*` (tests/l1/eep.cmake): RANLUX + `--fortran-compat`, the whole tree bitwise (every
column) and the `.hist`/`.geni`/`.gen` text against reference/runs/up_* (59ccdf6).

### 1h. Spectrometer names (hcana / Podd) and the run metadata (task OUT.1)

The SIMC column names say on which side of the tree a particle is (`hs*`/`ss*`), not in which spectrometer. SIMC++
therefore adds, **without changing the SIMC columns** (names, order, values; the `.hist`/`.geni`/`.gen` are unchanged too):

1. **The object `simc_info`** (`TObjString`, JSON text) next to the tree in `<run>.root`, and the same JSON as the key
   `output_info` of `<run>.summary.json` (and `<run>.summary.txt`): `simcxx_version` (git describe of the build),
   `fortran_reference` (`JeffersonLab/simc_gfortran 59ccdf6`),
   `mode` (`default`/`compat`), `tree` {`name`, `layout`, `names`}, `hs` and `ss` {`arm_code`, `spectrometer`, `key`,
   `particle` (electron/hadron), `beam_right`, `prefix`, `analyzer` (hcana/podd/none)}, `names` {name: {`expr`, `units`}}
   and `notes`. Read it with `((TObjString*)f.Get("simc_info"))->GetString()` or, in Python, `json.loads(file["simc_info"])`.
2. **Analyzer-style names** of the arm columns, chosen with `--tree-names simc|alias|branches` (JSON
   `"output": {"tree_names": ...}`, the option wins; `RunSetup::tree_names`, `output/HcanaNames.h`):
   * `alias` (**default**): `TTree` aliases stored with the tree. They work in `TTree::Draw`, `Scan`, `TTreeFormula`
     (`T->Draw("H.gtr.dp")`); RDataFrame and `TTreeReader` do not read `TTree` aliases (ROOT 6.40).
   * `branches`: real `Double_t` branches with those names, after the SIMC columns, filled with exactly the alias value
     (for uproot, RDataFrame, non-ROOT readers). No alias is written.
   * `simc`: no name (the metadata is still written).

**Prefix rule.** Each side gets the apparatus name its analyzer uses for that spectrometer:

| arm code | spectrometer | prefix | analyzer | analyzer source of the convention |
|---|---|---|---|---|
| 1 | HMS | `H` | hcana | THcHallCSpectrometer.cxx:7 ("H", "P", "S" for HMS, SHMS, SOS) |
| 5 | SHMS | `P` | hcana | idem; THcExtTarCor.cxx:150 |
| 2 | SOS | `S` | hcana | idem; examples/hodtest.C:53 |
| 3 | HRS-R | `R` | Podd | podd/examples/setup.C:10 |
| 4 | HRS-L | `L` | Podd | podd/examples/setup.C:21 |
| 7, 8 | calorimeter | — | — | no apparatus in hcana/Podd (NPS has its own library): no names, `notes` says so |

If both sides would get the same prefix (the same spectrometer on both arms), no name is given (`notes`). An unknown
`electron_arm` leaves the arm columns unfilled (as the Fortran): no name.

**hcana names** (HMS/SHMS/SOS; `<P>` = H, P or S, `<s>` = hs or ss):

| name | SIMC column | value | units | hcana source |
|---|---|---|---|---|
| `<P>.gtr.dp` | `<s>delta` | same | % | THaGoldenTrack.cxx:74; THcDC.cxx:679 `SetDp(delta*100)` |
| `<P>.gtr.th` | `<s>xptar` | same | rad (dx/dz) | THaGoldenTrack.cxx:72; THcDC.cxx:678 (theta = xptar) |
| `<P>.gtr.ph` | `<s>yptar` | same | rad (dy/dz) | THaGoldenTrack.cxx:73; THcDC.cxx:678 (phi = yptar) |
| `<P>.gtr.y` | `<s>ytar` | same | cm | THaGoldenTrack.cxx:71; THcDC.cxx:678 `ytar*100` |
| `<P>.gtr.p` | `<s>delta` | `P0*(1.+<s>delta/100.)` | GeV/c | THcDC.cxx:680 `pcentral*(1+dp/100)` |
| `<P>.dc.x_fp` | `<s>xfp` | same | cm | THcDC.cxx:424, 703 |
| `<P>.dc.xp_fp` | `<s>xpfp` | same | rad (dx/dz) | THcDC.cxx:426, 705 |
| `<P>.dc.y_fp` | `<s>yfp` | same | cm | THcDC.cxx:425, 704 |
| `<P>.dc.yp_fp` | `<s>ypfp` | same | rad (dy/dz) | THcDC.cxx:427, 706 |

**Podd names** (HRS; `<P>` = L or R): Podd uses metres and a fractional dp.

| name | SIMC column | value | units | Podd source |
|---|---|---|---|---|
| `<P>.gold.dp` | `<s>delta` | `<s>delta/100.` | fraction | THaGoldenTrack.cxx:74; THaVDC.cxx:964, 975 |
| `<P>.gold.th`, `<P>.gold.ph` | `<s>xptar`, `<s>yptar` | same | rad (slopes) | THaVDC.cxx:956-958, 974 |
| `<P>.gold.y` | `<s>ytar` | `<s>ytar/100.` | m | THaVDC.cxx:959-960, 974 |
| `<P>.gold.p` | `<s>delta` | `P0*(1.+<s>delta/100.)` | GeV/c | THaVDC.cxx:965 `pcentral*(1+dp)` |
| `<P>.tr.x`, `<P>.tr.y` | `<s>xfp`, `<s>yfp` | `/100.` | m | THaSpectrometer.cxx:212-213; THaVDC.cxx:882-912 (transport frame) |
| `<P>.tr.th`, `<P>.tr.ph` | `<s>xpfp`, `<s>ypfp` | same | rad (slopes) | THaSpectrometer.cxx:214-215 |

**Generated ("true") values** (no analyzer equivalent; SIMC++ names): `<P>.mc.dp`, `<P>.mc.th`, `<P>.mc.ph`, `<P>.mc.y` =
`<s>deltai`, `<s>xptari`, `<s>yptari`, `<s>ytari`, in the units of the reconstructed names of the same spectrometer (hcana:
as SIMC; Podd: dp and y divided by 100), so that `H.gtr.dp - H.mc.dp` is the resolution.

`P0` is the central momentum of that arm as SIMC holds it (`spec%e%P` or `spec%p%P`, MeV/c, a CTP float literal, D-018) /
1000, written in the alias with 17 digits. Source files: the local hcana tree (`src/`, Podd in `podd/`). The golden-track
module name `gtr` is the one of the Hall C production replays (hallc_replay, `THaGoldenTrack("H.gtr", ...)`; the hcana
examples call it `H.gold`); the DC detector is `dc` (examples/hodtest.C:42).

**Conventions checked** (why most names are the identity):

* SIMC and hcana reconstruct with the same COSY polynomial on the same focal-plane variables (x, x', y, y' in m and rad,
  transport frame: x down = dispersive, z along the central ray) and in the same order of the sums: SIMC
  mc_hms_recon.f:113-139 (sum(1) = x'tar, sum(2) = ytar, sum(3) = y'tar, sum(4) = delta, then mc_hms.f:428-431) and hcana
  THcHallCSpectrometer.cxx:532-567. hcana converts ytar to cm and delta to % (THcDC.cxx:678-679): the SIMC units. No sign
  flip. hcana's own offsets (`*_offset`, z_true_focus, det/ang offsets, default 0: THcHallCSpectrometer.cxx:177-181, 564-567)
  are analysis parameters, not part of the name mapping.
* `gtr.p` is the momentum **before** the energy-loss correction (hcana does not correct it either); SIMC's `phad` is
  recon.p.P **after** it when `correct_Eloss` (simc.f:1637-1652): `phad - P.gtr.p` is the hadron's most probable target loss
  (0.7-0.9 MeV in the test runs).
* hcana `gtr.x` (0, or the extended-target x of THcExtTarCor) has no SIMC column; the hcana kinematics modules (THcPrimaryKine
  `Q2`, `W`, `nu`, `x_bj`, `epsilon`; THcSecondaryKine `emiss`, `pmiss`, ...) are not aliased: their module names come from
  the replay scripts and their definitions differ from SIMC's in places (e.g. `W` with Mp, `emiss` vs `emiss_nuc`).
* Podd HRS: SIMC's HRS focal-plane `y` includes the ESPACE VDC offset (mc_hrsl.f:525: −0.78 cm, mc_hrsr.f:524: −0.48 cm);
  Podd's `tr.y` comes from its own VDC geometry (THaVDC.cxx:882-912), so `L.tr.y` is SIMC's value in Podd units, not a
  replay of the VDC frame. Podd reconstructs from the rotated `tr.r_*` coordinates by default (THaVDC.cxx:68, 348).
* `<s>ytari` = `+z sin θ` for `hs` and `−z sin θ` for `ss` (results_write.f:67/91/117/141). With the arms on opposite sides
  this is the sign of each arm's `ytar` (correlation `ytar`-`ytari` +0.83 HMS, +0.56 SHMS in reference/runs/eep_h_elastic_rad_A).
  If both arms were on the same side, one `*ytari` would have the wrong sign; no reference run has such a configuration.

**Tests** (`ctest -R cli_tree_names`, tests/unit/cli_tree_names.sh + simc_tree_names_check, which writes the expected
mapping independently of HcanaNames.cpp): HMS e + SOS p, HMS e + SHMS p, SHMS e + HMS p, SOS e + HMS p, HRS-L e + HRS-R p,
HRS-R e + HRS-L p, calorimeter e + HMS p; every name in alias mode (TTreeFormula) and branches mode equal to its formula,
bitwise, at every entry; `simc_info` content; the SIMC columns and `.hist`/`.geni`/`.gen` identical in the three modes;
default and Fortran-compat; the hadron momentum name against `phad`. The regression tools ignore only `simc_info`
(simc_root_identity) and the `output_info` block of the summary (output_identity.sh).

## 2. Run summary JSON (RunSummarySink, hist2json)

- Schema: [`docs/manual/markdown/reference/summary.schema.json`](summary.schema.json), JSON Schema draft-07, `schema = "simc_run_summary"`,
  `schema_version = 1`.
- The layout is the one read by the P1.5 comparison tool (validation/README.md, validation/compare/RunSummary.cpp).
- `run.producer` is `"simc++"` for the C++ and `"hist2json (Fortran .hist/.geni)"` for Fortran-derived files.
  simc_compare recognises "hist2json" and applies the `.hist` print precision.
- Units follow the `.hist` print-out.
- Acceptance: `simc_compare --a <run>.hist --b <run>.summary.json --expect IDENTICAL` passes for the 6 P1.2 runs and the
  2 P0 runs.

**Required keys** (these are what simc_compare reads):

| key | meaning | Fortran (.hist / .geni, simc.f) |
|---|---|---|
| `run.tag`, `run.producer` | run name, program | file stem |
| `run.random_seed` | seed (C++ always writes it; the Fortran prints it only when non-zero) | `Random Seed =` |
| `counters.ngen` | with the Fortran sign convention (ngen < 0 means \|ngen\| tries) | `Ngen (request)` |
| `counters.ntried`, `counters.ncontribute`, `counters.nco_no_rad_prot` | | `Ntried`, `Ncontribute`, `Nco_no_rad_prot` |
| `normalization.wtcontr` | wtcontribute·normfac / nevent | `MeV: wtcontr=` (simc.f:920) |
| `normalization.sigcc_central`, `normalization.sigcc_average` | central σ, Σσ/nevent | `CENTRAL.sigcc`, `AVERAGE.sigcc` |
| `normalization.charge_mC, targetfac, luminosity_ub, luminosity_GeV2, genvol, normfac` | | `charge`, `targetfac`, `luminosity` (ub^-1, then GeV^2), `genvol`, `normfac` |
| `flags.<name>` | every logical `name= T/F` of the FLAGS and RADIATIVE blocks, **named exactly as printed** (e.g. `using_E_arm_monteca`, `use_offshell_r`, which the Fortran truncates) | FLAGS, RADIATIVE CORRECTIONS |
| `stops.<spectrometer>.<counter>` | integer stop counters (`trials` and `successes` are required). The keys are listed below. | `.geni` |
| `tree.file, tree.name, tree.weight_branch` | the event tree. A relative `file` is relative to the JSON's folder; the C++ writes `<run>.root`, and hist2json writes the absolute path of `<run>.root` when it sits next to the `.hist`. | |

**Optional sections** (hist2json fills all of them; the C++ fills the ones marked *):

| key | content | .hist block |
|---|---|---|
| `run.reaction`*, `run.reaction_detail`, `run.begin_time`, `run.end_time`, `run.theory_file`, `run.random_state_file` | | header, MISCELLANEOUS |
| `counters.pct_no_rad_proton` | | `-> %no_rad_prot` |
| `settings`* | integer/real values of the FLAGS block: which_pion, which_kaon, pizero_ngamma, electron_arm, hadron_arm, ctau, transparency | FLAGS |
| `stop_roles`* | {spectrometer: electron/hadron/both} | from electron_arm/hadron_arm |
| `kinematics`* | Ebeam, dE_over_E, x/y_width, fr_pattern, fr1, fr2; `e`/`p`: angle_deg, momentum, offset_x/y/z, offset_xptar_mr, offset_yptar_mr | KINEMATICS |
| `central` | Q2_GeV2, q, nu, Em, Pm, W, MM; `e`/`p`: delta, xptar_mr, yptar_mr | VALUES FOR "CENTRAL" EVENT |
| `target` | A, Z, mass_amu, mass_MeV, Mrec_amu, Mrec_MeV, Mtar_struck, Mrec_struck, rho, thick_g_cm2, angle_deg, abundancy, X0, X0_cm, length, x/y/zoffset, musc_*; `losses.<name>` = [ave, lo, hi] | TARGET specs |
| `radiative` | the integer/real values (rad_flag, extrad_flag, one_tail, intcor_mode, dE_edge_test, Egamma_max) and `central` = the "Central Values" | RADIATIVE CORRECTIONS |
| `recon_summary.e/p.<delta, xptar, yptar, ytar>` | {ave_error, resolution, units} | RECON SUMMARY |
| `spedge`*.e/p.<delta, yptar, xptar> | [min, max] in % and rad. The Fortran prints these **after slop widening** (init.f:209-216); the C++ writes the converted input until the SetupBuilder exists, and says so in `notes`. | Input Spectrometer Limits |
| `limits.vertex/original/spectrometer/radiation` | rows {label, used:[min,max], found:[lo,hi], units} | the four "Limiting … values" tables |
| `slop.MC/total` | rows {label, used, min, max, units} | ACTUAL and LIMITING SLOP values |
| `notes`* | caveats | |
| `output_info`* | OUT.1: SIMC++ version, Fortran reference, mode, spectrometer/particle/prefix of `hs*` and `ss*`, the hcana/Podd name map (§1h); C++ only | — |

`RunSummary::extra` lets a later driver add or override any optional section; it is merged verbatim.

### Stop counters (per-aperture keys)

These names are shared with the P1.5 reader. `trials` and `successes` are always present.

| spectrometer | keys (in `.geni` order) | Fortran counters |
|---|---|---|
| hms | trials, slit_hor, slit_vert, slit_oct, Q1_in, Q1_mid, Q1_out, Q2_in, Q2_mid, Q2_out, Q3_in, Q3_mid, Q3_out, D1_in, D1_out, hut, dc1, dc2, scin, cal, successes (+ `coll`: not printed by the Fortran; the corrected SIMC++ .geni prints it as "Collimator stops (pi/mu)" when using_HMScoll is on, D-037 F2) | hSTOP_* (hms/mc_hms.f, struct_hms.inc) |
| shms | trials, hb_in, hb_men, hb_mex, hb_out, slit_hor, slit_vert, slit_oct, q1_in, q1_men, q1_mid, q1_mex, q1_out, q2_in, q2_men, q2_mid, q2_mex, q2_out, q3_in, q3_men, **q2_mid_dup**, q3_mex, q3_out, D1_in, D1_flr, D1_mid1…D1_mid7, D1_mex, D1_out, hut, dc1, dc2, s1, s2, s3, cal, successes (+ q3_mid, D1_men, targ_hor/vert/oct, cer1, cer2, BP_in, BP_out: not printed; coll: printed only by the corrected SIMC++ .geni ("Collimator stops (pi/mu)", using_SHMScoll, D-037 F2)) | shmsSTOP_* (shms/mc_shms.f, struct_shms.inc) |
| sos | trials, slit_hor, slit_vert, slit_oct, quad_in/mid/out, bm01_in/out, bm02_in/out, exit, hut, dc1, dc2, scin, cal, successes | sSTOP_* |
| hrsr, hrsl | trials, slit_hor, slit_vert, Q1_…, Q2_…, D1_in, D1_out, Q3_…, hut, dc1, dc2, s1, s2, cal, successes | rSTOP_*, lSTOP_* |
| calo | trials, slit_hor, slit_vert, successes | caloSTOP_* |

Fortran `.geni` label bugs (simc.f; docs/translation/markdown/FORTRAN_DIFFERENCES.md D-011):
- **l.519-520**: the SHMS "Q3 … mid" column prints `shmsSTOP_q2_mid`. It is stored as `q2_mid_dup`; the C++ summary also
  writes `q2_mid_dup = q2_mid` so that both sides carry it (for simc_compare). The C++ `.geni` prints `q3_mid` in that column
  by default and `q2_mid` with `--fortran-compat`.
- **l.477, 489, 501**: the SOS "Slit hor/vert/corners" line and the HRS "Slit hor/vert" line print `slit_vert` first. The
  counters are stored under their physical keys. The C++ SOS block (P14.1) prints slit_hor first by default and the Fortran
  order with `--fortran-compat`; the HRS blocks (P14.2) the same (and, as the Fortran, no "Successes" line).
- **l.526**: SHMS "DC1, DC2, Scin, Cal" prints only dc1 and dc2. The C++ label is "DC1, DC2" by default, the Fortran one
  with `--fortran-compat`.

## 3. Diagnostic histograms (GenHistSink)

- Histograms `<set>_<arm>_<var>`, with set ∈ {geni, gen, recon}, arm ∈ {e, p}, var ∈ {delta, yptar, xptar}, plus `<set>_Em` and
  `<set>_Pm`.
- They have 50 bins (histograms.inc nHbins). The axes come from `RunSetup::hist` (init.f:limits_init l.515-570).
- They are filled with Fortran `inc()` semantics (simc.f:624-640): `ibin = nint(0.5+(val-min)/bin)`, counted only for 1 ≤ ibin ≤ 50.
  There is no under/overflow.

| set | when | values, weight | Fortran |
|---|---|---|---|
| geni | every tried event | vertex e/p delta, yptar, **−xptar**, Em, Pm; weight 1 | simc.f:254-261 |
| recon | successes | main.arms.RECON e/p delta, yptar, xptar (**not** negated: FORTRAN-DIFF-CANDIDATE) with weight main.weights.weight; recon Em, Pm with weight 1 | simc.f:272-279 |
| gen | successes | vertex e/p delta, yptar, −xptar, Em; weight 1 (**gen_Pm is never filled**) | simc.f:280-286 |

The Fortran `.gen` text print-out has its own quirks, recorded here for the comparison tool:
- The "Original E arm Events" block prints `H%gen` for delta but `H%geni` for yptar/xptar, both on the `H%gen` bin centres
  (simc.f .gen writer).
- The `.gen` has no `gen_Pm`.
