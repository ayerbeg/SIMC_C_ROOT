# 7. Following upstream SIMC

SIMC++ follows the official Fortran SIMC, [JeffersonLab/simc_gfortran](https://github.com/JeffersonLab/simc_gfortran).
The file `UPSTREAM_SIMC` at the top of the source tree records the upstream commit that the compat mode reproduces,
together with the deliberate exceptions. The translation itself (chapters 1-6) was made and proved against SIMC
(January 2026). This chapter describes the first update, to SIMC (October 2026), and the procedure for the next
updates.

## 7.1 The update from SIMC (January 2026) to SIMC (October 2026)

Upstream added 27 commits between the two versions. The Fortran impact analysis (`reference/U.F1_report.md`) built the
new version in a separate checkout (`simc_gfortran_upstream`), ran it on the existing inputs and on new ones, and
classified each commit. The table lists the upstream commits by their short hash, as in the upstream history.

| upstream commit(s) | change | effect on existing inputs | SIMC++ |
|---|---|---|---|
| a26f085, f48a112, 75b5586, 5a71480, b93f558, 805083c, e9895ec | first nuclear-elastic attempt, reverted | none | nothing to port |
| 4df7351, 60c2047 | A(e,e')A nuclear elastic (`doing_nuc_elast`, nuclear_elastic.f); new `.hist` line `doing_nuc_elast= F` | `.hist` line only | ported as in SIMC (July 2026) |
| 7f252d6, 4fa5ae1, ddbbb3e, e3f70c5 | CTP portability, .gitignore | none | nothing to port |
| 20d46fc | the STOP for H with which_pion = 3 also tests `doing_pizero` (dbase.f:832) | H(e,e'π−)Δ++ runs | already corrected in the default mode; the compat mode follows the fix |
| e4dd175, d693325 | one ntuple layout for exclusive, SIDIS and rho; vertex z and pt² always computed; a guard on pfermi | the layout of every tree | the new layout is the only one; z, pt² and the pfermi guard ported |
| 4446170, 3df944d | STOP if `worksim/` is missing | none (SIMC++ creates the output directory) | nothing to port |
| a85dc6b, 40e2867, e189bda | Benhar spectral function for Cu-64 (`benharsf_64.dat`) | A = 64 runs that use the spectral-function table | ported |
| 39d7de0, 73f5134 | which_pion 2 and 3: Z and N factors; `tgtweight` only for which_pion 0/10 and 1/11 | A ≥ 3 with which_pion 2 or 3: weight × 1/Z | not followed (pending upstream issue #75) |
| 1fae2d7, 26521e4 | transp.f:158: the mass of the K → ππ daughter becomes Mpi instead of Mk | kaon runs with decay | already corrected in the default mode; the compat mode follows the fix |
| 65d140b, 59ccdf6 | util/recon_hcana: `W_recon` sentinel 1e38 | not SIMC output | nothing to port |

### What changed in SIMC++

* **New physics and outputs.** The Cu-64 spectral function; the nuclear-elastic reaction (`doing_nuc_elast`, user
  manual chapter 5); the new `.hist` line; z and pt² for every reaction; the SIDIS warning for z > 1; pfermi = 0
  instead of NaN in both modes.
* **The tree layout.** The tree layout of SIMC (October 2026) is the only one (user manual chapter 7).
* **The compat mode** now reproduces SIMC (October 2026), as recorded in `UPSTREAM_SIMC`.
* **The reference set.** The whole reference set of the translation was re-run with SIMC (October 2026)
  (`reference/runs/u59_*`). The compat mode reproduces it (`validation/scripts/u3_upstream_identity.sh`, CTest label
  `regression_upstream`). The exceptions are the kaon STOP (SIMC++ runs; the comparison uses the `Nntu = 0` copies)
  and the π0 run with the target field (compared with the `.bin` file, columns 1-80). The L2 comparison of the default
  mode against the same set is `validation/scripts/u3_l2_corrected.sh`.
* **Retirement of SIMC (January 2026).** SIMC++ follows one Fortran version at a time. The option `--compat-target`
  (any value), the option `--tree-layout legacy` and their JSON keys were removed. They are refused with exit status 2
  and a message that names the releases v2.0 and v2.1, which still have them. The code paths that existed only for
  SIMC (January 2026) were deleted: the kaon decay mass `Mk`, the Δ++ STOP, and the fillers of the old tree layout. The
  tests against full runs of SIMC (January 2026) were pointed at the SIMC (October 2026) run of the same input
  (`regression_upstream`, `l1_simcrun_ranlux_u59_*`), or removed where none exists. The regression baselines were
  regenerated; the outputs of the default mode and of the compat mode did not change. `ranlux_fullrun.sh` refuses a
  reference of SIMC (January 2026). The routine tables of `reference/functions` stay in use: they test routines that
  are identical in both versions.

### Findings fixed upstream

Three findings of the translation were fixed by upstream itself. The catalogue marks them "fixed in SIMC (October
2026)" (chapter 6, §6.5).

| finding | SIMC (January 2026) | fixed in commit | default mode | compat mode | id |
|---|---|---|---|---|---|
| kaon decay mass | transp.f:158 `m_final = Mk` | 1fae2d7 | Mpi | Mpi | D-006 |
| Δ++ STOP | dbase.f (January 2026):823-826, STOP without `doing_pizero` | 20d46fc | runs | runs | D-038 F1 |
| SIDIS pfermi NaN | results_write.f (January 2026):208-209, 0/0 | e4dd175 | 0 | 0 | D-051 F3 |

### New findings in the upstream code

| finding | Category | SIMC++ | id |
|---|---|---|---|
| The ntuple rewrite of 30 July 2026 rebuilt event.f, NtupleInit.f and results_write.f from a copy older than the nuclear-elastic commit and lost the nuclear-elastic lines: the shipped `ee_calcium48.inp` never succeeds | A | the complete code of SIMC (July 2026) is kept, in both modes | U-A1 |
| kaon runs with an ntuple (`Nntu = 1`) STOP at the first event: 66 values written, 65 tags | A | no STOP: the kaon tree has 66 columns | U-A2 |
| π0 with the target field writes 84 values into arrays of 80 | A (latent) | the tree is sized from the layout | U-A4 |
| for A ≥ 3, which_pion 2 and 3 lose the factor Z (weight × 1/Z) | B | the old weight is kept in both modes, pending the author's answer | U-A3 |
| the new eep columns Wi and epsiloni are always 0 | B | kept | U-B1 |
| the nuclear-elastic model: W1 = 0, a Gaussian form factor, W computed with Mp | B | kept | U-B2 |
| the new `.hist` line, z and pt² always computed, the SIDIS warning for z > 1, a dead clause at init.f:344 | D | kept | U-D1 |
| `doing_nuc_elast` combined with another reaction | DEV | refused at set-up | U-DEV1 |

The four upstream bugs of Category A (the first four rows) were reported in
[JeffersonLab/simc_gfortran#75](https://github.com/JeffersonLab/simc_gfortran/issues/75) on 19 November 2026. The
question of the pion factor 1/Z waits for the answer there; the user decides when it comes.

### Exceptions: where the compat mode does not reproduce SIMC (October 2026)

* **Nuclear elastic**: SIMC++ keeps the complete code of SIMC (July 2026), because the code of SIMC (October 2026)
  never produces an event. Reference: `reference/runs/up_ee_calcium48_20d46fc`.
* **Kaon STOP and π0 overflow**: no STOP and no overflow; SIMC++ writes the tree.
* **Pion factor 1/Z**: the weight of SIMC (January 2026) for A ≥ 3 and which_pion 2 or 3. The runs
  `up_upf1_pion_c12_wp{2,3}_A` differ from SIMC (October 2026) by the factor 1/6 for C-12 and are not identity tests.

### Validation of the compat mode against SIMC (October 2026)

RANLUX full runs in compat mode are compared with the SIMC (October 2026) runs (`l1_simcrun_ranlux_up_*`, label
`upstream_layout`). The `.hist` (except the time lines), `.geni` and `.gen` files must be identical as text, and the
whole tree bit for bit. The set includes `up_upf1_pion_h_wp3_A` (H(e,e'π−)Δ++, which SIMC (January 2026) stops) and
`up_upf1_kaon_h_k1_rad_dec1_nontu` (kaon decay in flight with `Nntu = 0`, because of the kaon STOP: `.hist`, `.geni`
and `.gen` only).

## 7.2 How to follow the next upstream changes

1. **Check.** `tools/check_upstream_simc.sh` lists the upstream commits after the one in `UPSTREAM_SIMC` and the files
   they touch. It prints "Up to date." when there are none.
2. **Fortran impact analysis** (fortran-reference agent). Update the upstream checkout and build it. Run the existing
   inputs with the old and the new binary. Classify each commit: no effect, new feature, changed behaviour, fix of a
   known finding, new finding. Produce the references (`reference/runs/up_*`, L1 tables) and a report like
   `reference/U.F1_report.md`.
3. **Port**, one coherent group per task. Follow the new Fortran and keep the corrections of the catalogue. When
   upstream fixes a known finding, mark it "fixed upstream" in FORTRAN_DIFFERENCES.md and make the compat mode follow
   the fix, without keeping the old behaviour behind a switch. SIMC++ follows one Fortran version at a time: the old
   behaviour stays in the release made for the older version, and the tests of the old references are pointed at the
   new ones. A new upstream bug becomes a new finding in FORTRAN_DIFFERENCES.md (`U-*`) and is reported upstream.
4. **Validate**: RANLUX full-run identity against the new references, the L1 tables, the regression baselines
   (regenerate them only when the change is proved), `ctest -L docs`, `tools/check_all.sh`.
5. **Record**: update `UPSTREAM_SIMC` (full commit hash, date, the exceptions); `tools/check_upstream_simc.sh` must
   then report no newer commit. Update the Sources and versions section of this report, this chapter, the catalogue
   and the manuals (both editions), and rebuild the PDFs.
