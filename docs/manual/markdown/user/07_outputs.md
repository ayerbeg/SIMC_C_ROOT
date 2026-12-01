# 7. Outputs

A run writes into the output directory (`-o DIR`, default `.`), with `<run>` = the input file name without its extension
(or `--run-name`):

| file | written by (sink) | content |
|---|---|---|
| `<run>.root` | `root_tree` | tree `h10`, one entry per accepted event; only if `Nntu > 0` |
| `<run>.hist` | `fortran_hist` | the run report |
| `<run>.geni` | `fortran_hist` | spectrometer stop counters |
| `<run>.gen` | `fortran_hist` | diagnostic histograms (text) |
| `<run>.gen.root` | `gen_hist` | the same histograms as ROOT TH1D |
| `<run>.summary.json`, `.summary.txt` | `run_summary` | run summary (schema `docs/manual/markdown/reference/summary.schema.json`) |

`ngen = 0` writes nothing. The detailed reference of every value is `docs/manual/markdown/reference/OUTPUT_FORMAT.md`.

## 7.1 The event tree `h10`

* One entry per **accepted** event.
* Every branch is a `Float_t` (computed in double precision, stored as float). The branch names and order are those of
  the classic SIMC ntuple, so existing analysis scripts work unchanged.
* Two column layouts exist (option `--tree-layout`, JSON `"output": {"layout": ...}`,
  [4.2.3](04_inputs.md#423-output)); the events, weights and every other output file are the same in both:
  * `upstream` (**default**): the layout of current upstream SIMC (commit 59ccdf6, where every reaction shares columns
    1-40 and the vertex quantities have an `i` suffix), [7.1.3](#713-upstream-layout-default);
  * `legacy`: the layout of SIMC 294f662 used before, [7.1.4](#714-legacy-eep-layout-46-columns) to
    [7.1.7](#717-legacy-rho-layout-59-columns).
* The number of columns depends on the reaction (`NtupleColumnsFor`):

| run | upstream | legacy |
|---|---|---|
| H/D/A(e,e'p), `doing_phsp`, A(e,e')A (`doing_nuc_elast`) | 53 | 46 |
| pion (`doing_pion`), Delta (`doing_delta`) | 64; π0: 76 | 53; π0: 65 |
| kaon (`doing_kaon`) | 66 | 55 |
| SIDIS (`doing_semi`) | 64; π0: 76 | 56; π0: 68 |
| rho (`doing_rho`) | 67 | 59 |
| any of the above except (e,e'p), with `using_tgt_field` | + 8 | + 8 |

### 7.1.1 Weights and normalisation

* `Weight` is the event weight computed for each event: the cross section of the event times the generation
  weight (radiative weight, jacobians, spectral-function or survival factors, depending on the reaction).
* The yield of one event for the simulated charge `EXPER%charge` is `Weight × normfac / nevent`. `normfac` is printed in
  the `.hist` and the summary, and `nevent` = Ncontribute when ngen > 0, Ntried when ngen < 0.
  `normfac = luminosity × genvol / Ntried × nevent`, and 1 for `doing_phsp`.
* The `.hist` `wtcontr` is the sum of these yields over the accepted events that pass the `SPedge` window
  (pass_cuts): the expected number of counts.
* `sigcc` / `siglab` is the cross section of the event (units in the tables below).

### 7.1.2 Arm prefixes `hs*` and `ss*`

As in results_write.f, `hs*` is the spectrometer on the beam **right** and `ss*` the one on the **left**. The choice is
made from `electron_arm` alone:

* `electron_arm` = 1, 3, 7 (HMS, HRS-R, calorimeter HMS side): `hs*` = electron, `ss*` = hadron;
* `electron_arm` = 2, 4, 5, 8 (SOS, HRS-L, SHMS, calorimeter SHMS side): `hs*` = hadron, `ss*` = electron.

Slopes (`*yptar`, `*xptar`, `*xpfp`, `*ypfp`) are in radians (dx/dz); deltas are in %. The column names do not say
which spectrometer a side is (SOS or SHMS for `ss*`, for example): the file says it in `simc_info`, and the tree also
has the hcana/Podd names of the arm columns (`H.gtr.dp`, `P.dc.x_fp`, ...), [7.1.10](#7110-spectrometer-names-hcana-podd-and-simc_info).

### 7.1.3 Upstream layout (default)

Columns 1-24 are the arm columns of [7.1.2](#712-arm-prefixes-hs-and-ss) (`hsdelta` ... `ssytari`, as in 7.1.4). Then, for
every reaction:

| # | branches | content | units |
|---|---|---|---|
| 25-32 | `q nu Q2 W xbj epsilon Em Pm` | reconstructed kinematics, Bjorken x, missing energy and momentum | GeV/c, GeV, GeV², GeV, —, —, GeV, GeV/c |
| 33-40 | `qi nui Q2i Wi xbji epsiloni Emi Pmi` | the same at the vertex (generated) | same units |

`Wi` and `epsiloni` are always 0 for (e,e'p) (upstream SIMC fills them only for meson production; kept, finding U-B1).
For rho, `Wi` and `ti` are in GeV/1000 and GeV²/1000 (the ρ physics stores W and t in GeV; D-056 R5).

(e,e'p), `doing_phsp` and A(e,e')A then have 41-53: `corrsing Pmx Pmy Pmz PmPar PmPer PmOop fry radphot sigcc Weight
theta_e theta_p` (as columns 34-46 of 7.1.4; for A(e,e')A `corrsing` and `Pmx Pmy Pmz` are 0).

Meson production (pion, kaon, Delta, SIDIS, rho) has 41-64:

| # | branch | content | units |
|---|---|---|---|
| 41-42 | `missmass mmnuc` | missing mass on the struck nucleon and on the nucleus | GeV |
| 43 | `phad` | hadron momentum | GeV/c |
| 44-45 | `t ti` | −t reconstructed and at the vertex | GeV² |
| 46-49 | `z zi pt2 pt2i` | energy fraction and p_T² (reconstructed, vertex) | —, GeV² |
| 50-53 | `thetapq phipq thetapqi phipqi` | hadron angles w.r.t. q (reconstructed, vertex) | rad |
| 54-56 | `pmpar pmper pmoop` | missing-momentum components | GeV/c |
| 57-58 | `fry radphot` | −(raster vertical position), radiated photon energy | cm, GeV |
| 59 | `pfermi` | Fermi momentum along q (signed; 0 without Fermi motion) | GeV/c |
| 60 | `siglab` | lab cross section | |
| 61 | `sigcm` (SIDIS: `sighad`) | CM cross section (SIDIS: hadronic cross section) | |
| — | kaon: `saghai factor` after `sigcm` | Saghai-model and factorized cross sections | |
| 62-64 | `Weight decdist Mhadron` | event weight, decay distance (cm), detected-particle mass (MeV) | |

Then rho adds `Mrho Thrho mmnuc` (the tree has two branches named `mmnuc`, as upstream SIMC; both hold the same value),
π0 runs add the 12 photon columns (`xcal_gamma1` ... `Pgamma2z`, see 7.1.5), and `using_tgt_field` adds its 8 columns
last ([7.1.8](#718-polarized-target-columns-using_tgt_field)).

Two upstream SIMC bugs are corrected in this layout: for kaons upstream SIMC declares `saghai factor` but writes three
values and stops at the first event (finding U-A2): SIMC++ declares `sigcm saghai factor` (66 columns). π0 with
`using_tgt_field` (84 columns) overflows the upstream 80-column arrays (U-A4); SIMC++ writes all 84.

### 7.1.4 Legacy (e,e'p) layout (46 columns)

| # | branches | content | units |
|---|---|---|---|
| 1-4 | `hsdelta hsyptar hsxptar hsytar` | right arm, reconstructed | %, rad, rad, cm |
| 5-8 | `hsxfp hsxpfp hsyfp hsypfp` | right arm focal plane | cm, rad, cm, rad |
| 9-12 | `hsdeltai hsyptari hsxptari hsytari` | right arm, generated (at the vertex, before the spectrometer) | %, rad, rad, cm |
| 13-24 | `ssdelta ... ssytari` | the same for the left arm | |
| 25-29 | `q nu Q2 W epsilon` | reconstructed kinematics | GeV/c, GeV, GeV², GeV, — |
| 30-31 | `Em Pm` | missing energy and momentum | GeV, GeV/c |
| 32-33 | `thetapq phipq` | angles of the proton w.r.t. q | rad |
| 34 | `corrsing` | e' momentum minus the elastic value | GeV |
| 35-37 | `Pmx Pmy Pmz` | missing-momentum components ("Heepcheck" frame) | GeV/c |
| 38-40 | `PmPar PmPer PmOop` | missing momentum parallel, perpendicular, out of plane | GeV/c |
| 41 | `fry` | −(raster vertical position) | cm |
| 42 | `radphot` | radiated photon energy | GeV |
| 43 | `sigcc` | cross section (µb/sr for H, µb/MeV/sr² for D/A) | |
| 44 | `Weight` | event weight | |
| 45-46 | `theta_e theta_p` | reconstructed scattering angles | rad |

### 7.1.5 Legacy pion, kaon and Delta layouts

Columns 1-33 as above, then:

| # | branch | content | units |
|---|---|---|---|
| 34 | `missmass` | missing mass (on the struck nucleon) | GeV |
| 35 | `mmnuc` | missing mass on the nucleus | GeV |
| 36 | `phad` | hadron momentum | GeV/c |
| 37 | `t` | −t (SIMC sign), reconstructed | GeV² |
| 38-40 | `pmpar pmper pmoop` | missing-momentum components | GeV/c |
| 41 | `fry` | −(raster vertical position) | cm |
| 42 | `radphot` | radiated photon energy | GeV |
| 43 | `pfermi` | Fermi momentum along q (signed) | GeV/c |
| 44 | `siglab` | lab cross section | µb/MeV/sr² |
| 45 | `sigcm` | CM cross section | model units |
| 46 | `Weight` | event weight | |
| 47 | `decdist` | decay distance (cm); for kaons with decay OFF the survival probability | |
| 48 | `Mhadron` | mass of the detected particle (μ or π after a decay) | MeV |
| 49 | `pdotqhat` | Fermi momentum · q̂ | GeV/c |
| 50-53 | `Q2i Wi ti phipqi` | vertex (generated) Q², W, t, φpq | GeV², GeV, GeV², rad |
| 54-65 | `xcal_gamma1 ycal_gamma1 Egamma1 Pgamma1x Pgamma1y Pgamma1z` and the same for photon 2 | π0 runs only: photon positions on the calorimeter (cm; −1e10 = missed, 0 with HMS/SHMS) and lab photon energy and momentum (MeV) | |

Kaon runs add 54 `saghai` (Saghai-model cross section) and 55 `factor`
(factorized model, = `sigcm`). Delta runs use the 53 pion columns: `missmass` is the missing pion mass, `phad` the proton
momentum, `siglab` and `Weight` contain **no cross section** ([5.5](05_reactions.md#55-eepπ-in-the-delta-region-doing_delta)),
and `decdist`, `Mhadron` are 0 and Mp.

### 7.1.6 Legacy SIDIS layout (56 columns)

Columns 1-33 as (e,e'p), then: 34 `missmass` (GeV), 35 `ppi` (hadron momentum, GeV/c), 36 `t` (GeV²), 37 `fry`, 38
`radphot`, 39 `siglab` (µb/MeV²/sr²), 40 `sigcent` (always 0), 41 `Weight`, 42 `decdist` (cm, or the survival probability
with decay OFF), 43 `Mhadron` (MeV), 44-45 `z zi`, 46-47 `pt2 pt2i` (GeV²), 48-49 `xbj xbji`, 50 `thqi` (rad), 51 `sighad`
(GeV⁻²), 52 `jacobian`, 53 `centjac` (always 0), 54 `pfermi` (GeV/c), 55 `xfermi`, 56 `phipqi` (rad). π0 SIDIS appends the 12 photon columns (57-68). The `i`
suffix means vertex (generated) values.

### 7.1.7 Legacy rho layout (59 columns)

The 56 SIDIS columns with the rho meanings, then 57 `Mrho` (Breit-Wigner ρ mass of the event, MeV), 58 `Thrho` (decay
angle in the ρ rest frame w.r.t. the lab z axis, rad) and 59 `mmnuc` (GeV). The hadron-arm columns describe the detected
decay pion; `t` is the pion t; `siglab` (µb/MeV/sr) is the ρ cross section; `sigcent` and `xfermi` are 0.

### 7.1.8 Polarized-target columns (`using_tgt_field`)

Upstream layout: the eight columns are the last ones. Legacy layout: they follow `phipqi` (pion/kaon/Delta: 54-61;
SIDIS/rho: 57-64). In radians: `th_tarq` (angle between q and the
polarization, NaN when `targ_pol = 0`), `phitarq`, `beta`, `phis` (Sivers angle φpq − φtarg), `phic` (Collins angle φpq
+ φtarg), and the vertex values `betai`, `phisi`, `phici`. The kaon columns `saghai`/`factor` and the rho columns
`Mrho`/`Thrho`/`mmnuc` move after them (legacy). The shipped polarized-target pion example has 72 columns (upstream)
or 61 (legacy).

### 7.1.9 Values that are not measurements

* With an arm switched off (`spect_mode` ≠ 0), that arm's focal-plane columns and `*ytar` are 0.0 in every event
  ([6.4](06_spectrometers.md#64-spect_mode-switching-the-spectrometer-monte-carlo-off)).
* Other constant or NaN columns: [10](10_faq.md#nan-or-constant-columns-in-the-tree).

### 7.1.10 Spectrometer names (hcana, Podd) and `simc_info`

**Metadata.** `<run>.root` holds, next to the tree, the object `simc_info` (a `TObjString` with JSON text); the same JSON
is the key `output_info` of `<run>.summary.json`. It records the SIMC++ version, the Fortran SIMC version reproduced
(`JeffersonLab/simc_gfortran 59ccdf6`), the mode (`default` or `compat`), the tree layout and names mode, and for each side
`hs` and `ss`: the arm code, the spectrometer, the particle (electron or hadron), the prefix and the analyzer.

```bash
root -l run.root -e 'cout << ((TObjString*)_file0->Get("simc_info"))->GetString() << endl;'
```

**Names.** Each arm column also has the name that the analyzer of that spectrometer uses, with the analyzer's units:

| SIMC column | hcana name (HMS `H`, SHMS `P`, SOS `S`) | units | Podd name (HRS-L `L`, HRS-R `R`) | units |
|---|---|---|---|---|
| `<s>delta` | `<P>.gtr.dp` | % | `<P>.gold.dp` = delta/100 | fraction |
| `<s>xptar` | `<P>.gtr.th` | rad | `<P>.gold.th` | rad |
| `<s>yptar` | `<P>.gtr.ph` | rad | `<P>.gold.ph` | rad |
| `<s>ytar` | `<P>.gtr.y` | cm | `<P>.gold.y` = ytar/100 | m |
| `<s>delta` and P0 | `<P>.gtr.p` = P0 (1 + delta/100) | GeV/c | `<P>.gold.p` = P0 (1 + delta/100) | GeV/c |
| `<s>xfp` | `<P>.dc.x_fp` | cm | `<P>.tr.x` = xfp/100 | m |
| `<s>xpfp` | `<P>.dc.xp_fp` | rad | `<P>.tr.th` | rad |
| `<s>yfp` | `<P>.dc.y_fp` | cm | `<P>.tr.y` = yfp/100 | m |
| `<s>ypfp` | `<P>.dc.yp_fp` | rad | `<P>.tr.ph` | rad |
| `<s>deltai`, `<s>xptari`, `<s>yptari`, `<s>ytari` | `<P>.mc.dp`, `.mc.th`, `.mc.ph`, `.mc.y` | %, rad, rad, cm | `<P>.mc.dp`, `.mc.th`, `.mc.ph`, `.mc.y` | fraction, rad, rad, m |

`<s>` is `hs` or `ss`, and `<P>` is the prefix of the spectrometer that side holds in the run. For example, with
`electron_arm = 5` (SHMS) and `hadron_arm = 1` (HMS), `hs*` is the HMS proton and `ss*` the SHMS electron, so
`H.gtr.dp` = `hsdelta` and `P.gtr.dp` = `ssdelta`. P0 is the central momentum of that arm (`spec%e%P` or `spec%p%P`, in
GeV/c). `<P>.mc.*` are the generated values. They have no analyzer equivalent, so `H.gtr.dp - H.mc.dp` is the
resolution. The calorimeter arms (7, 8) have no analyzer apparatus and get no names.

SIMC and hcana use the same transport coordinates and the same reconstruction, so the hcana names are the SIMC columns
without any conversion. Podd uses metres and a fractional delta. `gtr.p` is the momentum before the energy-loss
correction, as in hcana. With `correct_Eloss`, the column `phad` includes that correction and is larger by the most
probable energy loss (about 1 MeV). The analyzer sources of every convention are listed in
`docs/manual/markdown/reference/OUTPUT_FORMAT.md` §1h.

**How they are stored** (`--tree-names`, JSON `"output": {"tree_names": ...}`, [4.2.3](04_inputs.md#423-output)):

| mode | the tree has | works with |
|---|---|---|
| `alias` (**default**) | `TTree` aliases: no extra branch | `T->Draw("H.gtr.dp")`, `Scan`, `TTreeFormula`; not RDataFrame or TTreeReader |
| `branches` | extra `Double_t` branches with those names, after the SIMC columns | everything, including uproot and RDataFrame |
| `simc` | only the SIMC columns | — |

In every mode the SIMC columns, their order and their values are the same, and so are the `.hist`, `.geni` and `.gen`.

## 7.2 `.hist`

The `.hist` is the run report, in the classic SIMC layout: the run title and
time stamps, the FLAGS block, the kinematics, the target, the central event and its cross section (`CENTRAL.sigcc`), the
radiative settings, the event counters (`Ngen (request)`, `Ntried`, `Ncontribute`, `Nco_no_rad_prot`), the
normalisation (`wtcontr`, `AVERAGE.sigcc`, `charge`, `targetfac`, luminosity, `genvol`, `normfac`), the resolutions
(RECON SUMMARY), the input spectrometer limits (printed **after** the slop widening) and the limit
tables. Lines 2-3 are the BEGIN/END times; everything else depends only on the input, the seed and the mode.

## 7.3 `.geni`, `.gen` and `.gen.root`

* `.geni`: for each spectrometer used, the number of trials and where they were stopped (slits, magnet entrances,
  middles and exits, hut, chambers, scintillators, calorimeter), and the successes. Counter keys per spectrometer are
  listed in `docs/manual/markdown/reference/OUTPUT_FORMAT.md` §2. With `using_HMScoll`/`using_SHMScoll` a `Collimator stops (pi/mu)` line is added.
* `.gen`: diagnostic histograms (50 bins) of delta, yptar, xptar of both arms, Em and Pm: `geni` (all tries,
  vertex), `gen` (accepted, vertex) and `recon` (accepted, reconstructed, weighted). `.gen.root` has the same histograms
  as TH1D named `<set>_<arm>_<var>` (for example `gen_e_delta`, `recon_Em`), filled with the `.gen` binning (no
  under/overflow). `gen` and `geni` use −xptar and `recon` uses +xptar, and `gen_Pm` is never filled.

## 7.4 Run summary (`.summary.json`, `.summary.txt`)

A JSON document (`"schema": "simc_run_summary"`, version 1, `docs/manual/markdown/reference/summary.schema.json`) with the run identification, the
counters, the normalisation, all FLAGS, the stop counters, the kinematics, the central event, the limits and the tree
location. `.summary.txt` is the same in readable form. the comparison tool `simc_compare` reads it;
`hist2json` converts a `.hist`/`.geni` into the same format. A threaded run adds `"run": {"threads": N}`. The key
`output_info` holds the run metadata of [7.1.10](#7110-spectrometer-names-hcana-podd-and-simc_info) (version, mode,
spectrometer of `hs*` and `ss*`).

## 7.5 Exit status

| status | meaning |
|---|---|
| 0 | success |
| 1 | usage error (unknown option, missing input file, bad `--threads` value) |
| 2 | input or configuration error: unreadable file, rejected value (arm code 6, π0 from the neutron on H, rho on A ≥ 4, decay of a non-π/K hadron, `--threads` with `--fortran-compat` or RANLUX, ...) |
| 3 | run error: a set-up check stopped the run (the message says `STOP during setup ...`), a missing data file, an I/O error |


