# 7. Outputs

The files a run writes and what they contain. The terms try, success, `Ntried`, `Ncontribute`, `nevent`, `genvol`,
`normfac`, `wtcontr`, arm, hut and the `hs`/`ss` columns are defined in
[1.2](01_introduction.md#12-terms-used-in-this-manual).

A run writes into the output directory (`-o DIR`, default `.`). `<run>` is the input file name without its extension,
or the name given with `--run-name`. A "sink" is the output plug-in that writes a file:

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
* The columns follow the layout of SIMC (October 2026), called `upstream`: every reaction shares columns 1-40 and the
  vertex quantities have an `i` suffix, [7.1.3](#713-column-layout). It is the only layout; the older layout of SIMC
  (January 2026) was removed ([7.1.4](#714-the-removed-layout-of-simc-january-2026)).
* The number of columns depends on the reaction (`NtupleColumnsFor`):

| run | columns |
|---|---|
| H/D/A(e,e'p), `doing_phsp`, A(e,e')A (`doing_nuc_elast`) | 53 |
| pion (`doing_pion`), Delta (`doing_delta`) | 64; π0: 76 |
| kaon (`doing_kaon`) | 66 |
| SIDIS (`doing_semi`) | 64; π0: 76 |
| rho (`doing_rho`) | 67 |
| any of the above except (e,e'p), with `using_tgt_field` | + 8 |

### 7.1.1 Weights and normalisation

* `Weight` is the event weight computed for each event: the cross section of the event times the generation
  weight (radiative weight, jacobians, spectral-function or survival factors, depending on the reaction).
* The yield of one event for the simulated charge `EXPER%charge` is `Weight × normfac / nevent`. `normfac` is printed in
  the `.hist` and the summary, and `nevent` = Ncontribute when ngen > 0, Ntried when ngen < 0.
  `normfac = luminosity × genvol × nevent / Ntried`, and 1 for `doing_phsp`.
* The `.hist` `wtcontr` is the sum of these yields over the accepted events that pass the `SPedge` window
  (pass_cuts): the expected number of counts.
* `sigcc` ((e,e'p)) and `siglab` (meson production) are the cross section of the event (units in the tables below).

### 7.1.2 Arm prefixes `hs*` and `ss*`

As in results_write.f, `hs*` is the spectrometer on the beam **right** and `ss*` the one on the **left**. The choice is
made from `electron_arm` alone:

* `electron_arm` = 1, 3, 7 (HMS, HRS-R, calorimeter HMS side): `hs*` = electron, `ss*` = hadron;
* `electron_arm` = 2, 4, 5, 8 (SOS, HRS-L, SHMS, calorimeter SHMS side): `hs*` = hadron, `ss*` = electron.

Slopes (`*yptar`, `*xptar`, `*xpfp`, `*ypfp`) are in radians (dx/dz); deltas are in %. The column names do not say
which spectrometer a side is (SOS or SHMS for `ss*`, for example): the file says it in `simc_info`, and the tree also
has the hcana/Podd names of the arm columns (`H.gtr.dp`, `P.dc.x_fp`, ...), [7.1.7](#717-spectrometer-names-hcana-podd-and-simc_info).

### 7.1.3 Column layout

Columns 1-24 are the arm columns of [7.1.2](#712-arm-prefixes-hs-and-ss):

| # | branches | content | units |
|---|---|---|---|
| 1-4 | `hsdelta hsyptar hsxptar hsytar` | right arm, reconstructed | %, rad, rad, cm |
| 5-8 | `hsxfp hsxpfp hsyfp hsypfp` | right arm focal plane | cm, rad, cm, rad |
| 9-12 | `hsdeltai hsyptari hsxptari hsytari` | right arm, generated (at the vertex, before the spectrometer) | %, rad, rad, cm |
| 13-24 | `ssdelta ... ssytari` | the same for the left arm | |

Then, for every reaction:

| # | branches | content | units |
|---|---|---|---|
| 25-32 | `q nu Q2 W xbj epsilon Em Pm` | reconstructed kinematics, Bjorken x, missing energy and momentum | GeV/c, GeV, GeV², GeV, —, —, GeV, GeV/c |
| 33-40 | `qi nui Q2i Wi xbji epsiloni Emi Pmi` | the same at the vertex (generated) | same units |

`Wi` and `epsiloni` are always 0 for (e,e'p). The Fortran fills them only for meson production, and SIMC++ keeps
this. For rho, `Wi` and `ti` are in GeV/1000 and GeV²/1000, because the ρ physics stores W and t in GeV.

(e,e'p), `doing_phsp` and A(e,e')A then have 41-53 (for A(e,e')A `corrsing` and `Pmx Pmy Pmz` are 0):

| # | branch | content | units |
|---|---|---|---|
| 41 | `corrsing` | e' momentum minus the elastic value | GeV |
| 42-44 | `Pmx Pmy Pmz` | missing-momentum components ("Heepcheck" frame) | GeV/c |
| 45-47 | `PmPar PmPer PmOop` | missing momentum parallel, perpendicular, out of plane | GeV/c |
| 48 | `fry` | −(raster vertical position) | cm |
| 49 | `radphot` | radiated photon energy | GeV |
| 50 | `sigcc` | cross section (µb/sr for H, µb/MeV/sr² for D/A) | |
| 51 | `Weight` | event weight | |
| 52-53 | `theta_e theta_p` | reconstructed scattering angles | rad |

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
π0 runs add the 12 photon columns `xcal_gamma1 ycal_gamma1 Egamma1 Pgamma1x Pgamma1y Pgamma1z` and the same for photon
2 (photon positions on the calorimeter in cm, −1e10 = missed, 0 with HMS/SHMS; lab photon energy and momentum in MeV),
and `using_tgt_field` adds its 8 columns last ([7.1.5](#715-polarized-target-columns-using_tgt_field)).
Kaon runs with decay OFF write the survival probability in `decdist`. Delta runs: `missmass` is the missing pion mass,
`phad` the proton momentum, `siglab` and `Weight` contain **no cross section**
([5.5](05_reactions.md#55-eepπ-in-the-delta-region-doing_delta)), and `decdist`, `Mhadron` are 0 and Mp.

SIMC++ corrects two Fortran bugs of this layout, in both modes. For kaons, the Fortran declares the columns
`saghai factor` but writes three values, and stops at the first event. SIMC++ declares `sigcm saghai factor`
(66 columns). A π0 run with `using_tgt_field` has 84 columns, which overflow the 80-column arrays of the Fortran.
SIMC++ writes all 84.

### 7.1.4 The removed layout of SIMC (January 2026)

Before this release the option `--tree-layout legacy` (JSON `"output": {"layout": "legacy"}`) wrote the column layout of
SIMC (January 2026): 46 columns for (e,e'p), 53 for pion and Delta (65 with π0), 55 for kaon, 56 for SIDIS (68 with π0)
and 59 for rho. That layout was removed: both forms are now refused with exit status 2. The events and every other
output file did not depend on the layout, and most of its columns are in [7.1.3](#713-column-layout) under the same
names. A few of its columns have no counterpart here (for example `pdotqhat`, the SIDIS `jacobian`, `xfermi` and the
always-zero `sigcent`, `centjac`). To get the old layout, run a release that still has the option
([8.3](08_running_and_reproducibility.md#83-default-mode-and-compat-mode)).

### 7.1.5 Polarized-target columns (`using_tgt_field`)

The eight columns are the last ones. In radians: `th_tarq` (angle between q and the
polarization, NaN when `targ_pol = 0`), `phitarq`, `beta`, `phis` (Sivers angle φpq − φtarg), `phic` (Collins angle φpq
+ φtarg), and the vertex values `betai`, `phisi`, `phici`. The shipped polarized-target pion example has 72 columns.

### 7.1.6 Values that are not measurements

* With an arm switched off (`spect_mode` ≠ 0), that arm's focal-plane columns and `*ytar` are 0.0 in every event
  ([6.4](06_spectrometers.md#64-spect_mode-switching-the-spectrometer-monte-carlo-off)).
* Other constant or NaN columns: [10](10_faq.md#nan-or-constant-columns-in-the-tree).

### 7.1.7 Spectrometer names (hcana, Podd) and `simc_info`

**Metadata.** `<run>.root` holds, next to the tree, the object `simc_info` (a `TObjString` with JSON text); the same JSON
is the key `output_info` of `<run>.summary.json`. It records the SIMC++ version, the Fortran SIMC version reproduced
(the repository and commit of [1.1](01_introduction.md#11-what-simc-is)), the mode (`default` or `compat`), the tree layout and names mode, and for each side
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
location. `.summary.txt` is the same in readable form. The comparison tool `simc_compare` reads it;
`hist2json` converts a `.hist`/`.geni` into the same format. A threaded run adds `"run": {"threads": N}`. The key
`output_info` holds the run metadata of [7.1.7](#717-spectrometer-names-hcana-podd-and-simc_info) (version, mode,
spectrometer of `hs*` and `ss*`).

## 7.5 Exit status

| status | meaning |
|---|---|
| 0 | success |
| 1 | usage error (unknown option, missing input file, bad `--threads` value) |
| 2 | input or configuration error: unreadable file, rejected value (arm code 6, π0 from the neutron on H, rho on A ≥ 4, decay of a non-π/K hadron, `--threads` with `--fortran-compat` or RANLUX, ...) |
| 3 | run error: a set-up check stopped the run (the message says `STOP during setup ...`), a missing data file, an I/O error |


