# 3. Fortran → C++ map

This chapter tells a maintainer which C++ code replaces which Fortran routine. The Fortran line numbers are those of
SIMC (October 2026).

## 3.1 The generated table

[fortran_routine_map.md](fortran_routine_map.md) lists **every routine** of the Fortran files that the Makefile links
into `simc`: 175 routines. For each it gives the line range, the C++ files that cite it, its status and the L1 tables
named after it. The table is generated from the code, not written by hand:

```bash
python3 -I docs/translation/tools/gen_fortran_map.py --fortran $SIMC_FORTRAN --reference $SIMC_REFERENCE
```

The script reads the Fortran Makefile (`my_objs`, `simc.f` and the module files) and finds every SUBROUTINE, FUNCTION
and PROGRAM statement. It then searches `src/` and `include/` for lines that contain `<file>.f:<routine>`, or the file
name and the routine name on the same line. Some routines have no C++ counterpart on purpose: dead code, CERNLIB error
handling, the HBOOK ntuple, the branches of F1F2IN21 that SIMC never reaches with A = 1, and a few more. They carry a
reason written by hand (`NOT_PORTED` in the script). Today 135 routines are cited by C++ code, 40 have a reason, and
none is "not cited". **Re-run the script after a port** and check that no routine is "not cited".

## 3.2 Map by subsystem

The main entry points, from the Fortran routine to the C++ function or class:

| Fortran | C++ |
|---|---|
| simc.f main program: start-up l.54-167, event loop l.176-358, end l.361-627 | `driver::SimcRun::initialise`, `step`, `finish` (src/driver/SimcRun.cpp) |
| simc.f:montecarlo | `driver::MonteCarlo::run` (MonteCarlo.cpp): `beginTry`, then `transportArm` for the hadron arm and for the electron arm; the π0 photons of l.1499-1566 in `driver::PizeroCalorimeter` |
| simc.f:calculate_central | `driver::calculateCentral` (Central.cpp) |
| simc.f:report, the `.geni` file l.469-539, the `.gen` file l.541-619, `inc` | `driver::FormatHist` (RunReportHist.cpp), `FormatGeni` (RunReportGeni.cpp), `FortranHistSink::formatGen` and `FortranHistSink::Inc` (ReportSink.cpp) |
| simc.f l.367-439, normalisation | `driver::Normalise` (RunReport.cpp) |
| simc.f l.235-248, pass_cuts | `driver::PassCuts` (SimcRun.cpp) |
| simc.f l.127-162, arm angles in the target field | `driver::TargetFieldArmAngles` (TargetFieldAngles.cpp) |
| dbase.f:dbase_read, the CTP read | `InpReader::loadRun` (src/input/InpReader.cpp) and `SimcParameters`, whose variable table follows the order of `regallvars` |
| dbase.f, the logic after the read | `BuildReactionAndKinematics` (src/setup/SetupReaction.cpp) |
| init.f:limits_init | `BuildLimits` (SetupLimits.cpp) |
| init.f:theory_init, momentum distributions | SetupTheory.cpp |
| init.f:min_max_init | the default member values of `RunSetup` (`kMinMaxInit`) |
| init.f:target_init, target.f | `material::HallCCryoTarget`: `targetInit`, `trip` (trip_thru_target), `extremeTripThruTarget`, `targetMusc`, `extremeTargetMusc`, `generateZ` (event.f:185) |
| enerloss_new.f, shared/musc.f, musc_ext.f | `material::SimcMaterial`, behind `IMaterialModel` (`energyLoss`; `musc` and `muscExt`, which return the structs `MuscAngles` and `MuscExtRay`) |
| init.f:radc_init, radc_init_ev, basicrad_init_ev | `radiation::radcInit`, `radcInitEv`, `basicradInitEv` (src/radiation/RadcInit.cpp) |
| radc.f | `radiation::generateRad`, `basicrad`, `peakedRadWeight`, `extradFriedrich`, `extradPhi`, `schwinger`, `spen`, `lambdaDave` (Radc.cpp) |
| brem.f | src/radiation/Brem.cpp (`brem`, `bremos`, `inter`, `inter_prime`, `srad`, `spence`) |
| event.f:generate, beam part (l.150-212) | `reactions::StandardBeam::generate` |
| event.f:generate, complete_ev, complete_recon_ev, complete_main for (e,e'p) | `reactions::EepReactionBase` (`completeEv`, `completeRecon`, `completeMain`, `genVolume`), `HydrogenElastic::generate`, `NuclearEep::generate` |
| event.f, the doing_pion, doing_kaon, doing_delta, doing_semi and doing_rho branches | `PionProduction`, `KaonProduction`, `DeltaProduction`, `SidisProduction`, `RhoProduction` (src/reactions/*/) |
| event.f:complete_main l.1435-1566 | `reactions::assembleWeight` (EventChain.cpp) |
| event.f:limits_update, update_range, update_slop_range | `reactions::limitsUpdate`, `updateRange`, `updateSlopRange` |
| event.f:physics_angles, spectrometer_angles; loren.f | `PhysicsAngles`, `SpectrometerAngles`, `loren` (include/simc/setup/KinematicsUtils.h) |
| jacobians.f:transform_to_cm | `reactions::transformToCm` |
| physics_proton.f | `proton::sigMott`, `fofa_best_fit`, `sigep`, `deForest` (ProtonCrossSections.cpp); plug-ins in ProtonModels.cpp |
| nuclear_elastic.f | `nuclear::SigNucElastic` and the model `nuc_elastic` (src/physics/nuclear/NuclearElastic.cpp) |
| sf_lookup.f | `nuclear::SfTable` (`lookup`, `lookupDiff`, `generateEm`) and the theory-file weight (SpectralFunctionTables.cpp) |
| physics_pion.f | `pion::peepi`, `sigBlok`, `sigParam04`, `sigParam3000`, `sigParam2021`, `exclfit`, `sigmaid` with `MaidTables`, `SigMultipole` |
| pizero_decay.f | `pion::pizeroDecay` |
| physics_kaon.f, cern/fint.f | `kaon::peeK`, `eekeek`, `eekeeks`, `phspwght`, `sigFactorized`, `fint`, `SaghaiTables` |
| physics_delta.f | `delta::peedelta` (DeltaModel.cpp) |
| semi_physics.f, semi_dilution.f | `sidis::peepiX`, `slacemcfit`, `rhadGlobal`, `semiDilution` |
| cteq5/Ctq5Pdf.f, fdss/fdss.f, F1F2IN21_v1.0.f | `sidis::Cteq5Pdf`, `FdssGrid`, `f1f2in21`, `sf`, `rescsp`, `rescsn`, `resmodp`, `resmodn` |
| rho_physics.f, generate_rho.f, rho_decay.f | `rho::peerho`, `generateRho`, `rhoDecay` (RhoPhysics.cpp) |
| shared/transp.f, project.f, rotate_haxis.f, rotate_vaxis.f, locforunt.f, mc_*_recon.f | `optics::CosyEngine` (`transp`, `loadForward`, `loadRecon`, `recon`, which returns a `ReconTarget`), `optics::project`, `rotateHaxis`, `rotateVaxis`, `powi` |
| the aperture blocks of mc_hms.f, mc_shms.f, mc_sos.f, mc_hrsl.f, mc_hrsr.f | one table per arm (`<Arm>ApertureSteps.h`), one row per Fortran block "move, project, test one aperture, count the stop", run by the stepper of the namespace `optics::aperture` (include/simc/optics/ApertureChain.h) |
| cern/lfit.f | `optics::lfit` |
| hms/mc_hms.f, mc_hms_hut.f, mc_hms_coll.f, pion_coll_absorb.f | `hms::McHms::mcHms` with `body` (the aperture table) and `hitDipole`, McHmsHut.cpp, McHmsColl.cpp; plug-in `HmsSpectrometer` |
| shms/*.f | `shms::McShms::mcShms` with `body`, hut and collimator; plug-in `ShmsSpectrometer` |
| sos/*.f | `sos::McSos::mcSos` with `body` and hut; plug-in `SosSpectrometer` |
| hrsl/*.f, hrsr/*.f | `hrs::McHrs::mcHrs` (one class with a side parameter) with `body` and hut; plug-in `HrsSpectrometer` |
| calo/mc_calo.f, mc_calo_recon.f | `calo::McCalo::mcCalo`, `mcCaloRecon`; plug-in `CaloSpectrometer` |
| `mc_<arm>_recon` called again by trg_track.f:track_to_tgt | `ISpectrometer::reconstructLastTrack(fry)`, which returns a `ReconTarget` (delta, dy/dz, dx/dz, y target) |
| trg_track.f | `optics::TargetField` (`init`, `field`, `deriv`, `rk4`, `trackToPlane`, `trackFromTgt`, `trackToTgt`) |
| call_ranlux.f, cern/ranlux.f | `RanluxRandom` (`seed` is RLUXGO, `uniform` is grnd, which skips every 1000th number) |
| gauss1.f | `gauss1Polar` and `Gauss1` (core/random/Gauss1.h) |
| results_write.f, NtupleInit.f, util/root_tree | `NtupleLayout` (`NtupleColumnsFor`, `FillNtuple`, `FillUpstreamNtuple`; one `NtupleColumn` per tag with its fill function, `FillNtupleColumns`), `RootTreeSink` |
| histograms.inc and simc.f l.257-294 | `FortranHistSink` (the text `.gen`), `GenHistSink` (`.gen.root`) |

## 3.3 COMMON blocks and SAVEd locals

| Fortran | C++ owner |
|---|---|
| `/gnrl/` (simulate.inc:92) | `RunSetup` (`reaction.Mh`, `beam.Ebeam`, ...); per try for the rho reaction: `MainEvent::hadronMass` (`HadronMass`) with `hadronMassPerTry` |
| `/target_info/ targ` | `RunSetup::targ` (`TargetSetup`, derived from `TargetInfo`; also `targ_Bangle`, `targ_Bphi`, `targ_pol`, `using_Eloss`, `correct_Eloss`, `using_Coulomb`) |
| `/ntuple_variables/ ntup, decdist` | `MainEvent::output` (`OutputExtras`) |
| `/pfermi/` | `MainEvent::fermi` (`FermiMomentum`); the tables `pval`, `mprob` in `RunSetup::reaction.pdist` (`eval` is declared but never filled or read) |
| `/theory/` | `RunSetup::reaction.theory` (theory tables read by the set-up) |
| `/decd/` | `RunSetup::reaction` (ctau, doing_decay) and `SpecInput::decay_flag` |
| `/sigkaon/` | `kaon::SaghaiTables`, the kaon model |
| `/radccom/`, `/radctest/`, brem.inc `/bremcom/` | `radiation::RadcState`, `RadcRun` (kernel/RadcState.h) |
| `/sftable/` and the SAVEd locals of sf_lookup | `nuclear::SfTable` |
| `/track/`, `/driftdistances/` | the spectrometer kernels (`optics::Track` with `x`, `y`, `z`, `dxdz`, `dydz`, `dpp` for `xs` .. `dpps`; `CosyEngine`) |
| `/spectrometer1/`, `/spectrometer_shms/`, the SOS, HRS and calorimeter counters | one `StopCounterBlock` per arm kernel, indexed by the arm's `enum class StopCode` (one value per counter, in the order of the COMMON block); exposed by `ISpectrometer::stopCounters()` |
| histograms.inc `H` | `FortranHistSink::HistSet` |
| the main-program locals `main`, `vertex`, `orig`, `recon` | `driver::EventState` (one per run) |
| the SAVEd local `tmpfact` of montecarlo (simc.f:1341) | `MonteCarlo::tmpfact_` |
| the SAVEd array `ntu(80)` of results_ntu_write (results_write.f:10) | `RootTreeSink::ntu_` (one row per run, layout size); `FillNtupleColumns` writes each column from its fill function, and a column that the Fortran does not assign for the event (columns 1-24 for an unknown electron arm) keeps its value |
| other SAVEd locals | members of the kernel object that represents the Fortran routine (`EepReactionBase::krel_`, `HallCCryoTarget::thCan_`, ...) |

The Fortran COMMON blocks start at zero. The C++ reproduces this with value-initialised members (`{0}`, `{}`).

The derived type `event_main` of structures.inc (the main-program local `main`) is one `MainEvent` (core/Event.h),
grouped by owner. Inside each group the fields keep their Fortran names and order.

| Fortran `event_main` fields | C++ |
|---|---|
| `weight`, `SF_weight`, `gen_weight`, `jacobian`, `sigcc`, `sigcc_recon`, `sigcent` | `main.weights` (`Weights`) |
| `target` (type `event_target`: `x` .. `rastery`, `teff(3)`, `Eloss(3)`, `Coulomb`), `Ein_shift`, `Ee_shift` | `main.target` (`TargetPath`; `teff` is `radiationLengths`) |
| `SP`, `RECON`, `FP` | `main.arms` (`ArmCoordinates`) |
| `epsilon` .. `beta`, `w`, `t`, `tmin`, `q2`, `pcm`, `thetacm`, `phicm`, `wcm`, `davejac`, `johnjac` | `main.reaction` (`ReactionExtras`) |
| `Trec` | `main.Trec` |

## 3.4 Naming and comment conventions

* **Origin comment.** Every ported function or block carries one at its definition:
  `// Fortran: event.f:complete_ev (l.432-1054)`. A block inside a routine has `// l.226-238 pass_cuts` or
  `// Fortran: simc.f:1334`. File headers list the routines of the file. The generator of §3.1 relies on the
  `file.f:routine` form: keep it. Most origin comments give the lines of SIMC (January 2026), the version the
  translation was made against. In the nine files that changed (Sources and versions, page "About this report"), add
  the version or convert the lines when you touch a comment.
* **Markers** (chapter 5). `FORTRAN-BUG(<id>)` marks a correction of the default mode, with the original code and the
  reason. `FORTRAN-DIFF-CANDIDATE(<id>)` marks an ambiguous case that is kept, with the question.
  `FORTRAN-OPEN` marks the acceptance mode. `FORTRAN-QUIRK` marks a faithful odd behaviour, often with the finding
  identifier. The code has about 135 FORTRAN-BUG, 85 FORTRAN-DIFF-CANDIDATE, 78 FORTRAN-QUIRK and 3 FORTRAN-OPEN marker
  lines.
* **Names.** C++ names are camelCase versions of the Fortran ones (`peaked_rad_weight` → `peakedRadWeight`,
  `trip_thru_target` → `tripThruTarget`), in one namespace per module (`simc::radiation`, `simc::optics`,
  `simc::pion`, ...). A kernel keeps the Fortran argument names and splits them into the inputs and the outputs of the
  routine (`McHmsInput`, `McHmsResult`). Fortran 1-based arrays are either shifted to 0-based with a comment
  (`teff(1:3) → radiationLengths[0..2]`) or kept 1-based with an unused element 0 where the index arithmetic matters
  (`FortranHistSink::Hist::buf[1..50]`).
* Structure fields keep their Fortran names in C++ (`delta`, `sigcc`, `targ.Eloss[i].ave`), so a reader can search both
  sources for the same word. The containers are grouped by owner and named after what they hold
  (`main.arms.SP.p.delta` for `main%SP%p%delta`, `main.weights.sigcc` for `main%sigcc`), and the comment of each field
  in the header gives its Fortran name. The COMMON-block names became physics names: /track/ `xs` is `Track::x`,
  `SPedge` is `RunSetup::limits.acceptanceEdges`, `teff` is `radiationLengths`. The run set-up is grouped the same
  way (STYLE.R9): `RunSetup::run`, `beam`, `arms` (`spec%e`, `spec%p`), `spectrometers`, `targ`, `limits`, `rad`,
  `reaction`; each field's comment names its Fortran variable.
