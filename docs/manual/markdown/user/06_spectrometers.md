# 6. Spectrometers

The spectrometer numbers, what happens to a particle in each spectrometer, and the material it crosses. The terms arm,
hut, try, success, acceptance, `SPedge` limits, slop, `wtcontr` and the `hs`/`ss` columns are defined in
[1.2](01_introduction.md#12-terms-used-in-this-manual).

## 6.1 Spectrometer numbers

`electron_arm` and `hadron_arm` take **one number per spectrometer** (`include/simc/core/SpectrometerId.h`):

| code | spectrometer | side of the beam | plug-in | stop counters (`.geni`, summary) |
|---|---|---|---|---|
| 1 | HMS | right | `hms` | `hms` |
| 2 | SOS | left | `sos` | `sos` |
| 3 | HRS-R (Hall A) | right | `hrsr` | `hrsr` |
| 4 | HRS-L (Hall A) | left | `hrsl` | `hrsl` |
| 5 | SHMS | left | `shms` | `shms` |
| 7 | calorimeter (NPS-like), HMS side | right | `calo` | `calo` |
| 8 | calorimeter, SHMS side | left | `calo` | `calo` |

* **6 is rejected** when the input is read: `simc++: input error: ...: electron_arm = 6 was the retired SHMS LSA tune; use
  5 = SHMS` (exit status 2).
* Any other number stops the run: `I dont know what phi should be for the electron arm` (exit status 3).
* The side of the beam fixes the azimuth of the spectrometer (beam right φ = 3π/2, left φ = π/2) and which tree prefix
  holds which particle ([7.1.2](07_outputs.md#712-arm-prefixes-hs-and-ss)). The angles `spec%e%theta`, `spec%p%theta` are
  taken as absolute values.

## 6.2 The magnetic spectrometers

For the HMS, SHMS, SOS, HRS-R and HRS-L, each event goes through:

* the transport through each magnetic element with COSY optics maps, with aperture checks at the element entrance,
  middle and exit;
* decay in flight (π, K) when `doing_decay = 1`;
* multiple scattering in the materials and the wire-chamber resolution when `mc_smear = 1`;
* the detector-hut apertures (chambers, hodoscopes/scintillators, calorimeter);
* the reconstruction of delta, yptar, xptar and ytar from the smeared focal plane with the reconstruction matrix (with the
  raster position if `correct_raster = 1`).

The optics maps are in the data directory's `matrices/simc_fortran/` (md5-checked). Where a try is lost is counted in the
stop counters ([7.3](07_outputs.md#73-geni-gen-and-genroot)).

Collimators: `using_HMScoll` and `using_SHMScoll` step pions and muons through the HMS and the SHMS collimator (absorption, energy
loss, scattering). The `.geni` then has a `Collimator stops (pi/mu)` line, and each slit counter counts a ray at most once.

![One spectrometer arm: from the target through the slit or collimator, the magnetic elements and the detector hut to the reconstructed track; a track that leaves an aperture stops and is counted](../../figures/spectrometer_arm.png)

## 6.3 The calorimeter arms 7 and 8

The calorimeter arm (`calo`) is a straight drift to a calorimeter face at `drift_to_cal` cm from the target, with the
calorimeter aperture. It has no magnetic field, no smearing and no reconstruction (RECON = the values at the spectrometer
entrance, after the target). It is used for:

* **π0 → γγ** (`doing_pizero` with hadron arm 7 or 8): both photons are tracked to the face. `pizero_ngamma = 1` accepts the
  event when at least one photon hits, `2` when both hit. The tree gets the photon positions on the face (`xcal_gamma1/2`,
  `ycal_gamma1/2`, −1e10 for a miss) and the photon four-momenta. Photons are massless and never decay.
* **an electron in the calorimeter** (`electron_arm` 7 or 8).

Set `drift_to_cal`: it is not checked, and 0 puts the face at the target. The target windows seen by particles going to
the calorimeter are not modelled specifically (the values of the previous particle's trip through the target are reused).

## 6.4 `spect_mode`: switching the spectrometer Monte Carlo off

This answers the question "do I simulate the acceptance, or do I throw events at the spectrometer?":

| `spect_mode` | electron arm | hadron arm |
|---|---|---|
| 0 (default) | full Monte Carlo | full Monte Carlo |
| −1 | **off** | full Monte Carlo |
| −2 | full Monte Carlo | **off** |
| 1 | **off** | **off** |

* **Arm on**: the event is transported through the spectrometer (apertures, decay, multiple scattering, resolution,
  reconstruction). Only events that the spectrometer accepts survive. This is the normal "simulate the measured yield" mode.
* **Arm off**: no spectrometer is simulated for that arm. The event is "thrown at the spectrometer" and kept whatever the
  spectrometer would have done. The only limits for that arm are the generation limits (the `SPedge` window, without the
  spectrometer's slop) and the `SPedge` window that decides whether an event counts in wtcontr. In the tree, the arm's
  `*delta`, `*yptar`, `*xptar` hold the values at the spectrometer entrance (after the target energy loss and multiple
  scattering, no resolution). Its focal-plane columns `*xfp`, `*xpfp`, `*yfp`, `*ypfp` and its `*ytar` are **0.0 in every
  event**: they are not measurements, so leave them out of any analysis of such a run. Its `.geni` counters are 0.

So `spect_mode = 1` with `doing_phsp = 1` gives the pure generated phase space, `spect_mode = 0` with `doing_phsp = 1` the
acceptance of both spectrometers ([5.8](05_reactions.md#58-phase-space-and-acceptance-runs-doing_phsp)), and −1/−2 the
acceptance of one spectrometer with the other arm open.

Any other value means "both arms on"; a WARNING is printed.

## 6.5 Polarized-target field (`using_tgt_field`)

With `using_tgt_field = 1`, the particles are tracked through the magnetic field of a polarized target, from the vertex
to the field-free region on the way to the spectrometer, and back for the reconstruction. The field map comes from
`tgt_field_file` (`'trg_field_map.dat'` is in the data directory's `field/`; `'0'` = no field; `' '` = a uniform 5 T test
field). Its orientation comes from `targ_Bangle` and `targ_Bphi`. The tree gets 8 more columns with the angles between q,
the scattering plane and the polarization ([7.1.5](07_outputs.md#715-polarized-target-columns-using_tgt_field)).

* The calorimeter arms 7/8 cannot be used with the field (the run stops).
* Approximations to know: the polarization vector is in-plane towards beam left (`targ_Bphi` and the sign of `targ_Bangle`
  are not used for it); the tracking step limit depends on the side of the arm (about 2.5 % of the SHMS events of the
  polarized-target pion example stop early); the bending constant is 90/E (0.14 % stronger than c = 89.88).

## 6.6 π0 in the HMS or SHMS

With `doing_pizero` and hadron arm 1 or 5, the π0 itself is transported through the magnetic spectrometer as if it were
charged (apertures, optics maps, multiple scattering), and RECON = the values at the spectrometer entrance. Read such runs
as "π0 kinematics inside the HMS/SHMS acceptance", not as a detector simulation. The π0 does not decay in flight.

## 6.7 Scattering layers

Multiple scattering in the spectrometers happens in a fixed list of layers per arm, the same as in the Fortran SIMC:
foils, wire and cathode planes, drift-chamber gas, scintillators, Cherenkov radiators and mirrors, and the air between
them (the calorimeters are crossed as air; the huts compute no energy loss). Each layer has a material identity
(name, Z, A, density, X0 in g/cm²; "inferred" where the Fortran states no material and SIMC++ deduced it from the
radiation length) and the Fortran thickness and radiation length. The tables below list the layers in the order the
particle crosses them, with the X/X0 of one call; "calls" is the number of calls for a particle that crosses the whole
hut (DC planes: 6 per chamber), "thick" layers are scattered with the correlated angle and displacement (musc_ext),
"thin" layers with the angles only (musc). The ids are the keys of the expert overrides
`"detectors": {"layers": {"<id>": {"thickness_cm": ..., "radlen_cm": ...}}}` ([4.2.4](04_inputs.md#424-materials-detectors-corrections)).
The X/X0 summed to the last drift-chamber wire (with the windows between the target and the spectrometer, without the
target and the cell wall) is 1.41e-2 (HMS), 6.68e-2 (SHMS), 8.14e-3 (SOS) and 1.12e-2 (HRS); to the back of the last
detector 0.260, 0.309, 0.140 and 0.076. In the default mode the HMS Cherenkov gas between the mirror and the exit is
scattered and its exit foil once ([appendix: changes relative to Fortran SIMC](CHANGES_FROM_FORTRAN.md)); `--fortran-compat` and
`"corrections": {"hms_cherenkov_gas": false}` keep the Fortran (row `hms.cherenkov_exit_foil_at_mirror` instead of
`hms.cherenkov_gas_mirror_exit`). The SHMS helium-bag and vacuum-pipe rows are used only with
`"detectors": {"shms": {"ngc": {"mode": "helium_bag"}}}` (or `"vacuum"`).

**HMS**

| id | layer | material | X/X0 per call | calls | kind |
|---|---|---|---|---|---|
| `hms.collimator` | collimator, per 1/20 step inside the material (pi/mu with using_HMScoll) | tungsten heavy alloy (inferred) | 7.5444e-01 | 20 | collimator_step |
| `hms.exit_window` | spectrometer exit window (0.011 in preformed Al) | aluminium | 3.1393e-03 | 1 | thin |
| `hms.air_exit_dc1` | air, exit window -> DC1 | air | 6.4430e-04 | 1 | thick |
| `hms.dc1_entrance_foil` | DC1 entrance foil (1 mil Mylar) | mylar | 8.8502e-05 | 1 | thin |
| `hms.dc1_cathode` | DC1 cathode plane (x6) | Be/Cu 'average' (inferred) | 2.4583e-05 | 6 | thin |
| `hms.dc1_gas_a` | DC1 gas, first half-cell (x6) | ethane/argon 50/50 | 5.3892e-05 | 6 | thin |
| `hms.dc1_wire` | DC1 wire plane (x6; mean thickness) | tungsten | 1.4000e-05 | 6 | thin |
| `hms.dc1_gas_b` | DC1 gas, second half-cell (x6) | ethane/argon 50/50 | 5.3892e-05 | 6 | thin |
| `hms.dc1_exit_foil` | DC1 exit foil (1 mil Mylar) | mylar | 8.8502e-05 | 1 | thin |
| `hms.dc1_extra_cathode` | DC1 cathode after the aperture check | Be/Cu 'average' (inferred) | 2.4583e-05 | 1 | thin |
| `hms.air_dc1_dc2` | air, DC1 -> DC2 (crosses the focal plane z = 0) | air | 2.3198e-03 | 1 | thick |
| `hms.dc2_entrance_foil` | DC2 entrance foil (1 mil Mylar) | mylar | 8.8502e-05 | 1 | thin |
| `hms.dc2_cathode` | DC2 cathode plane (x6) | Be/Cu 'average' (inferred) | 2.4583e-05 | 6 | thin |
| `hms.dc2_gas_a` | DC2 gas, first half-cell (x6) | ethane/argon 50/50 | 5.3892e-05 | 6 | thin |
| `hms.dc2_wire` | DC2 wire plane (x6; mean thickness) | tungsten | 1.4000e-05 | 6 | thin |
| `hms.dc2_gas_b` | DC2 gas, second half-cell (x6; the last one after the last wire) | ethane/argon 50/50 | 5.3892e-05 | 6 | thin |
| `hms.dc2_exit_foil` | DC2 exit foil (1 mil Mylar) | mylar | 8.8502e-05 | 1 | thin |
| `hms.dc2_extra_cathode` | DC2 cathode after the aperture check | Be/Cu 'average' (inferred) | 2.4583e-05 | 1 | thin |
| `hms.air_dc2_aerogel` | air, DC2 -> aerogel | air | 3.4111e-05 | 1 | thick |
| `hms.aerogel_entrance_foil` | aerogel entrance foil | aluminium (inferred) | 1.6854e-02 | 1 | thin |
| `hms.aerogel_radiator` | aerogel radiator | SiO2 aerogel (inferred) | 6.0000e-02 | 1 | thick |
| `hms.aerogel_air` | aerogel diffusion box (air) | air | 5.2597e-04 | 1 | thick |
| `hms.aerogel_exit_foil` | aerogel exit foil | aluminium (inferred) | 1.1236e-02 | 1 | thin |
| `hms.air_aerogel_s1x` | air, aerogel -> S1X | air | 5.5493e-04 | 1 | thick |
| `hms.s1x` | hodoscope S1X | plastic scintillator (PVT) (inferred) | 2.5165e-02 | 1 | thin |
| `hms.air_s1x_s1y` | air, S1X -> S1Y | air | 6.4727e-04 | 1 | thick |
| `hms.s1y` | hodoscope S1Y | plastic scintillator (PVT) (inferred) | 2.5165e-02 | 1 | thin |
| `hms.air_s1y_cherenkov` | air, S1Y -> Cherenkov | air | 4.1026e-04 | 1 | thick |
| `hms.cherenkov_entrance_foil` | Cherenkov entrance foil (40 mil Al) | aluminium | 1.1416e-02 | 1 | thin |
| `hms.cherenkov_gas_entrance_mirror` | Cherenkov gas, entrance -> mirror (0.5 atm Freon) | freon-12 (CCl2F2) | 1.2474e-02 | 1 | thick |
| `hms.cherenkov_mirror` | Cherenkov mirror (75 um glass + 2 cm Rotacell) | glass + Rotacell (composite) | 5.0000e-03 | 1 | thin |
| `hms.cherenkov_exit_foil_at_mirror` | Cherenkov exit foil scattered at the mirror (Fortran; replaced by the mirror -> exit gas by default) | aluminium (inferred) | 1.1416e-02 | 1 | thin |
| `hms.cherenkov_gas_mirror_exit` | Cherenkov gas, mirror -> exit (not scattered by the Fortran; default-mode correction MSC.1c) | freon-12 (CCl2F2) | 3.6383e-03 | 0 | thick |
| `hms.cherenkov_exit_foil` | Cherenkov exit foil | aluminium (inferred) | 1.1416e-02 | 1 | thin |
| `hms.air_cherenkov_s2x` | air, Cherenkov -> S2X | air | 1.1118e-03 | 1 | thick |
| `hms.s2x` | hodoscope S2X | plastic scintillator (PVT) (inferred) | 2.5165e-02 | 1 | thin |
| `hms.air_s2x_s2y` | air, S2X -> S2Y | air | 6.4727e-04 | 1 | thick |
| `hms.s2y` | hodoscope S2Y | plastic scintillator (PVT) (inferred) | 2.5165e-02 | 1 | thin |
| `hms.air_s2y_calorimeter` | air, S2Y -> back of the calorimeter (lead glass not modelled) | air | 1.7482e-03 | 1 | thick |

**SHMS**

| id | layer | material | X/X0 per call | calls | kind |
|---|---|---|---|---|---|
| `shms.collimator` | collimator, per 1/20 step inside the material (pi/mu with using_SHMScoll) | tungsten heavy alloy (inferred) | 7.5444e-01 | 20 | collimator_step |
| `shms.exit_window` | spectrometer exit window (20 mil Al) | aluminium | 5.7143e-03 | 1 | thin |
| `shms.ngc_entrance_foil` | NGC entrance foil (2 mil Tedlar) | tedlar | 2.5879e-04 | 1 | thin |
| `shms.ngc_gas_entrance_mirror` | NGC gas, entrance -> mirror (argon, 1 atm) | argon | 1.7662e-02 | 1 | thick |
| `shms.ngc_mirror` | NGC mirror (3 mm SiO2, no backing) | SiO2 glass | 2.4410e-02 | 1 | thin |
| `shms.ngc_gas_mirror_exit` | NGC gas, mirror -> exit (argon, 1 atm) | argon | 1.9701e-03 | 1 | thick |
| `shms.ngc_exit_foil` | NGC exit foil (2 mil Tedlar) | tedlar | 2.5879e-04 | 1 | thin |
| `shms.vacuum_exit_window` | exit window, vacuum-pipe option (dead) | aluminium | 5.7143e-03 | 0 | thin |
| `shms.hebag_exit_window` | exit window, helium-bag option (dead) | aluminium | 5.7143e-03 | 0 | thin |
| `shms.hebag_entrance_al` | helium-bag entrance Al (dead) | aluminium | 3.3746e-05 | 0 | thin |
| `shms.hebag_entrance_mylar` | helium-bag entrance mylar (dead) | mylar | 8.9029e-04 | 0 | thin |
| `shms.hebag_helium` | helium bag gas (dead) | helium | 3.0481e-04 | 0 | thick |
| `shms.hebag_exit_al` | helium-bag exit Al (dead) | aluminium | 3.3746e-05 | 0 | thin |
| `shms.hebag_exit_mylar` | helium-bag exit mylar (dead) | mylar | 8.9029e-04 | 0 | thin |
| `shms.air_ngc_dc1` | air, NGC exit -> DC1 | air | 6.6022e-04 | 1 | thick |
| `shms.dc1_entrance_foil` | DC1 entrance foil (1 mil Mylar) | mylar | 8.8502e-05 | 1 | thin |
| `shms.dc1_cathode` | DC1 cathode plane (x6; 1 mil Kapton) | kapton | 8.8811e-05 | 6 | thin |
| `shms.dc1_gas_a` | DC1 gas, first half-cell (x6) | ethane/argon 50/50 | 9.5060e-06 | 6 | thin |
| `shms.dc1_wire` | DC1 wire plane (x6; mean thickness) | tungsten | 1.0114e-04 | 6 | thin |
| `shms.dc1_gas_b` | DC1 gas, second half-cell (x6) | ethane/argon 50/50 | 9.5060e-06 | 6 | thin |
| `shms.dc1_exit_foil` | DC1 exit foil (1 mil Mylar) | mylar | 8.8502e-05 | 1 | thin |
| `shms.dc1_extra_cathode` | DC1 cathode after the aperture check | kapton | 8.8811e-05 | 1 | thin |
| `shms.air_dc1_dc2` | air, DC1 -> DC2 (crosses the focal plane z = 0) | air | 2.5663e-03 | 1 | thick |
| `shms.dc2_entrance_foil` | DC2 entrance foil (1 mil Mylar) | mylar | 8.8502e-05 | 1 | thin |
| `shms.dc2_cathode` | DC2 cathode plane (x6; 1 mil Kapton) | kapton | 8.8811e-05 | 6 | thin |
| `shms.dc2_gas_a` | DC2 gas, first half-cell (x6) | ethane/argon 50/50 | 9.5060e-06 | 6 | thin |
| `shms.dc2_wire` | DC2 wire plane (x6; mean thickness) | tungsten | 1.0114e-04 | 6 | thin |
| `shms.dc2_gas_b` | DC2 gas, second half-cell (x6; the last one after the last wire) | ethane/argon 50/50 | 9.5060e-06 | 6 | thin |
| `shms.dc2_exit_foil` | DC2 exit foil (1 mil Mylar) | mylar | 8.8502e-05 | 1 | thin |
| `shms.dc2_extra_cathode` | DC2 cathode after the aperture check | kapton | 8.8811e-05 | 1 | thin |
| `shms.air_dc2_s1x` | air, DC2 -> S1X | air | 3.8816e-04 | 1 | thick |
| `shms.s1x` | hodoscope S1X | plastic scintillator (PVT) (inferred) | 2.5165e-02 | 1 | thin |
| `shms.air_s1x_s1y` | air, S1X -> S1Y | air | 3.1558e-04 | 1 | thick |
| `shms.s1y` | hodoscope S1Y | plastic scintillator (PVT) (inferred) | 2.5165e-02 | 1 | thin |
| `shms.air_s1y_hgc` | air, S1Y -> heavy-gas Cherenkov | air | 3.5832e-04 | 1 | thick |
| `shms.hgc_entrance_foil` | HGC entrance foil (40 mil Al) | aluminium | 1.1416e-02 | 1 | thin |
| `shms.hgc_gas_entrance_mirror` | HGC gas, entrance -> mirror ('2 atm of Freon', X0 1202.5 cm) | freon (HGC gas) (inferred) | 8.8815e-02 | 1 | thick |
| `shms.hgc_mirror` | HGC mirror (glass + Rotacell, as the HMS) | glass + Rotacell (composite) | 5.0000e-03 | 1 | thin |
| `shms.hgc_gas_mirror_exit` | HGC gas, mirror -> exit | freon (HGC gas) (inferred) | 1.9293e-02 | 1 | thick |
| `shms.hgc_exit_foil` | HGC exit foil (40 mil Al) | aluminium | 1.1416e-02 | 1 | thin |
| `shms.air_hgc_s2x` | air, HGC -> S2X (no aerogel detector modelled) | air | 2.2617e-03 | 1 | thick |
| `shms.s2x` | hodoscope S2X | plastic scintillator (PVT) (inferred) | 2.5165e-02 | 1 | thin |
| `shms.air_s2x_s2y` | air, S2X -> S2Y | air | 3.6160e-04 | 1 | thick |
| `shms.s2y` | hodoscope S2Y | plastic scintillator (PVT) (inferred) | 2.5165e-02 | 1 | thin |
| `shms.air_s2y_calorimeter` | air, S2Y -> back of the calorimeter (lead glass not modelled) | air | 1.9264e-03 | 1 | thick |

**SOS**

| id | layer | material | X/X0 per call | calls | kind |
|---|---|---|---|---|---|
| `sos.exit_window` | spectrometer exit window (15 mil Kevlar + 5 mil Mylar as 20 mil, X0 53.3 cm) | kevlar + mylar (composite) | 9.5310e-04 | 1 | thin |
| `sos.air_exit_dc1` | air, exit window -> DC1 | air | 2.5026e-04 | 1 | thick |
| `sos.dc1_cathode` | DC1 cathode foil (x6; 1/2 mil Mylar) | mylar | 4.4251e-05 | 6 | thin |
| `sos.dc1_gas_a` | DC1 gas, first half-cell (x6) | ethane/argon (chamber gas) (inferred) | 1.8496e-05 | 6 | thin |
| `sos.dc1_wire` | DC1 wire plane (x6; 60 um field + 30 um sense W) | tungsten | 1.0114e-04 | 6 | thin |
| `sos.dc1_gas_b` | DC1 gas, second half-cell (x6) | ethane/argon (chamber gas) (inferred) | 1.8496e-05 | 6 | thin |
| `sos.dc1_closing_cathode` | DC1 closing cathode foil | mylar | 4.4251e-05 | 1 | thin |
| `sos.air_dc1_dc2` | air, DC1 -> DC2 | air | 1.5058e-03 | 1 | thick |
| `sos.dc2_cathode` | DC2 cathode foil (x6; 1/2 mil Mylar) | mylar | 4.4251e-05 | 6 | thin |
| `sos.dc2_gas_a` | DC2 gas, first half-cell (x6) | ethane/argon (chamber gas) (inferred) | 1.8496e-05 | 6 | thin |
| `sos.dc2_wire` | DC2 wire plane (x6) | tungsten | 1.0114e-04 | 6 | thin |
| `sos.dc2_gas_b` | DC2 gas, second half-cell (x6; the last one after the last wire) | ethane/argon (chamber gas) (inferred) | 1.8496e-05 | 6 | thin |
| `sos.dc2_closing_cathode` | DC2 closing cathode foil | mylar | 4.4251e-05 | 1 | thin |
| `sos.air_dc2_s1y` | air, DC2 -> S1Y | air | 5.2541e-04 | 1 | thick |
| `sos.s1y` | hodoscope S1Y | plastic scintillator (PVT) (inferred) | 2.5896e-02 | 1 | thin |
| `sos.air_s1y_s1x` | air, S1Y -> S1X | air | 7.7252e-04 | 1 | thick |
| `sos.s1x` | hodoscope S1X | plastic scintillator (PVT) (inferred) | 2.4528e-02 | 1 | thin |
| `sos.air_s1x_cherenkov` | air, S1X -> Cherenkov | air | 1.0812e-03 | 1 | thick |
| `sos.cherenkov_entrance_foil` | Cherenkov entrance foil (0.5 mm Al, '+' guess) | aluminium | 5.6180e-03 | 1 | thin |
| `sos.cherenkov_gas_entrance_mirror` | Cherenkov gas, entrance -> mirror (Freon 12, 1 atm) | freon-12 (CCl2F2) | 5.1975e-03 | 1 | thick |
| `sos.cherenkov_mirror` | Cherenkov mirror (75 um + 2 cm Rotacell) | glass + Rotacell (composite) | 5.0000e-03 | 1 | thin |
| `sos.cherenkov_gas_mirror_exit` | Cherenkov gas, mirror -> exit (Freon 12) | freon-12 (CCl2F2) | 1.0395e-03 | 1 | thick |
| `sos.cherenkov_exit_foil` | Cherenkov exit foil (0.5 mm Al) | aluminium | 5.6180e-03 | 1 | thin |
| `sos.air_cherenkov_s2y` | air, Cherenkov -> S2Y | air | 2.9425e-03 | 1 | thick |
| `sos.s2y` | hodoscope S2Y | plastic scintillator (PVT) (inferred) | 2.5896e-02 | 1 | thin |
| `sos.air_s2y_s2x` | air, S2Y -> S2X | air | 1.3577e-03 | 1 | thick |
| `sos.s2x` | hodoscope S2X | plastic scintillator (PVT) (inferred) | 2.4528e-02 | 1 | thin |
| `sos.air_s2x_calorimeter` | air, S2X -> back of the calorimeter (lead glass not modelled) | air | 1.8146e-03 | 1 | thick |

**HRS (HRS-L and HRS-R)**

| id | layer | material | X/X0 per call | calls | kind |
|---|---|---|---|---|---|
| `hrs.exit_window` | spectrometer exit window (0.1 mm Ti) | titanium | 2.8090e-03 | 1 | thin |
| `hrs.air_exit_dc1` | air, exit window -> VDC1 | air | 3.6231e-04 | 1 | thick |
| `hrs.dc1_entrance_foil` | VDC1 entrance foil (Kapton; code 0.00018 in, comment '.18 mm') | kapton | 1.3291e-05 | 1 | thin |
| `hrs.dc1_cathode` | VDC1 cathode (x6; Be/Cu as the HMS) | Be/Cu 'average' (inferred) | 2.4583e-05 | 6 | thin |
| `hrs.dc1_gas_a` | VDC1 gas, first half (x6; 35/65 ethane/argon, thickness 'made up') | ethane/argon 35/65 | 4.4910e-05 | 6 | thin |
| `hrs.dc1_wire` | VDC1 wire plane (x6; mean thickness) | tungsten | 1.4000e-05 | 6 | thin |
| `hrs.dc1_gas_b` | VDC1 gas, second half (x6) | ethane/argon 35/65 | 4.4910e-05 | 6 | thin |
| `hrs.dc1_exit_foil` | VDC1 exit foil (Kapton) | kapton | 1.3291e-05 | 1 | thin |
| `hrs.dc1_closing_cathode` | VDC1 closing cathode | Be/Cu 'average' (inferred) | 2.4583e-05 | 1 | thin |
| `hrs.air_dc1_dc2` | air, VDC1 -> VDC2 | air | 1.3478e-03 | 1 | thick |
| `hrs.dc2_entrance_foil` | VDC2 entrance foil (Kapton) | kapton | 1.3291e-05 | 1 | thin |
| `hrs.dc2_cathode` | VDC2 cathode (x6) | Be/Cu 'average' (inferred) | 2.4583e-05 | 6 | thin |
| `hrs.dc2_gas_a` | VDC2 gas, first half (x6) | ethane/argon 35/65 | 4.4910e-05 | 6 | thin |
| `hrs.dc2_wire` | VDC2 wire plane (x6) | tungsten | 1.4000e-05 | 6 | thin |
| `hrs.dc2_gas_b` | VDC2 gas, second half (x6; the last one after the last wire) | ethane/argon 35/65 | 4.4910e-05 | 6 | thin |
| `hrs.dc2_exit_foil` | VDC2 exit foil (Kapton) | kapton | 1.3291e-05 | 1 | thin |
| `hrs.dc2_closing_cathode` | VDC2 closing cathode | Be/Cu 'average' (inferred) | 2.4583e-05 | 1 | thin |
| `hrs.air_dc2_s1` | air, VDC2 -> S1 | air | 2.1532e-03 | 1 | thick |
| `hrs.s1` | scintillator S1 | plastic scintillator (PVT) (inferred) | 1.2583e-02 | 1 | thin |
| `hrs.air_s1_cherenkov` | air, S1 -> Cherenkov | air | 1.3807e-03 | 1 | thick |
| `hrs.cherenkov_entrance_foil` | Cherenkov entrance foil (comment: 40 mil Tedlar; X0 8.90 cm = Al) | tedlar (comment) / aluminium (X0) (inferred) | 1.1416e-02 | 1 | thin |
| `hrs.cherenkov_gas_entrance_mirror` | Cherenkov gas, entrance -> mirror (CO2, 0.5 atm) | CO2 | 1.6384e-03 | 1 | thick |
| `hrs.cherenkov_mirror` | Cherenkov mirror (75 um + 2 cm Rotacell) | glass + Rotacell (composite) | 5.0000e-03 | 1 | thin |
| `hrs.cherenkov_gas_mirror_exit` | Cherenkov gas, mirror -> exit (CO2, 0.5 atm) | CO2 | 1.0923e-03 | 1 | thick |
| `hrs.cherenkov_exit_foil` | Cherenkov exit foil | aluminium (inferred) | 1.1416e-02 | 1 | thin |
| `hrs.air_cherenkov_s2` | air, Cherenkov -> S2 | air | 1.6864e-03 | 1 | thick |
| `hrs.s2` | scintillator S2 | plastic scintillator (PVT) (inferred) | 1.2583e-02 | 1 | thin |
| `hrs.air_s2_calorimeter` | air, S2 -> back of the calorimeter (lead glass not modelled) | air | 3.9119e-03 | 1 | thick |
