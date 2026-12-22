# 1. Methodology

This chapter explains what was translated, how the translation was organised, and how it was proved. The later
chapters give the details: the validation framework (chapter 2), the routine map (chapter 3), the numerical rules
(chapter 4), the compatibility switch (chapter 5) and the catalogue of every Fortran bug and quirk (chapter 6).

## 1.1 The Fortran SIMC in one page

SIMC is the Hall C Monte Carlo for coincidence (e,e'X) experiments. The translated program is the `simc_gfortran`
tree (`$SIMC_FORTRAN`), built with gfortran and the flags `-O -w -ffixed-line-length-132 -ff2c -fno-automatic
-fdefault-real-8`. Its structure, with the lines of SIMC (October 2026):

* **Main program** `simc.f` (l.1-627) in three parts.
  1. The start-up (l.54-167). `dbase_read` (dbase.f) reads the CTP `.inp` input file and derives every run constant.
     The routines of `init.f` set the limits, the target, the radiation and the theory tables. The start-up then
     computes the target factor and the luminosity and calls `calculate_central`, which computes the central event
     and its cross section `CENTRAL.sigcc`. With the target field (`using_tgt_field`) it also computes the arm angles
     in the field (l.127-162).
  2. The event loop (l.176-358), `do while (nevent < |ngen|)`. One pass is one **try**. `generate` (event.f) draws
     the event. `montecarlo` (simc.f l.1320-1862) transports it through both spectrometer arms. `complete_recon_ev`
     and `complete_main` compute the reconstructed quantities and the weight. `pass_cuts` (l.235-248) decides whether the
     event passes the report cuts, and `hard_cuts` (l.250-253) can reject the events that do not. The loop then fills the histograms (`inc`, l.257-294), writes the ntuple
     (`results_ntu_write`, l.346) and updates the sums and the limits (`limits_update`).
  3. The end (l.361-627): the normalisation (`normfac`, the generation volume `genvol`, the resolutions), the `.geni`
     and `.gen` files, and `report`, which writes the `.hist` file.
* **Event generation** `event.f`: `generate` (beam, vertex, reaction variables, `complete_ev`, `generate_rad`),
  `complete_ev`, `complete_recon_ev`, `complete_main`, `limits_update`, `physics_angles`, `spectrometer_angles`.
  Every reaction is a set of `if (doing_pion) ...` branches inside these routines.
* **Physics**: `physics_proton.f` (sigep, deForest), `physics_pion.f`, `physics_kaon.f`, `physics_delta.f`,
  `semi_physics.f` with CTEQ5, fDSS and F1F2IN21, `rho_physics.f`, `generate_rho.f`, `rho_decay.f`,
  `pizero_decay.f`, `nuclear_elastic.f`, `sf_lookup.f`, `jacobians.f`.
* **Radiation** `radc.f`, `brem.f` and the `radc_init` routines of `init.f`. **Target** `target.f`,
  `enerloss_new.f`, `shared/musc*.f`.
* **Spectrometers** `hms/`, `shms/`, `sos/`, `hrsl/`, `hrsr/`, `calo/`. Each has one single-arm Monte Carlo `mc_<arm>`
  with its detector hut and its reconstruction. They share the COSY transport `shared/transp.f`, `project.f` and
  `rotate_*axis.f`.
* **Polarized-target field** `trg_track.f`. **Random numbers** `call_ranlux.f` and `cern/ranlux.f` (RANLUX, luxury
  level 3), `gauss1.f`.
* **State** lives in COMMON blocks and in SAVEd locals. With `-fno-automatic` every local variable keeps its value
  between calls. The include files hold the COMMON blocks: `simulate.inc` (`/gnrl/` masses and beam, `/theory/`,
  `/decd/` decay, `/ntuple_variables/`, `/sigkaon/`, `/pfermi/` Fermi motion), `structures.inc` (the derived types
  `event`, `event_main`, cuts, limits), `target.inc` (`/target_info/ targ`), `radc.inc` (`/radccom/`), `brem.inc`,
  `sf_lookup.inc` (`/sftable/`), `spectrometers.inc` (`/track/`, `/driftdistances/`), `hms/struct_hms.inc` and
  `shms/struct_shms.inc` (the aperture stop counters), `histograms.inc` (the `.gen` histograms), `constants.inc`.
* **Outputs**: `<run>.hist` (the report), `<run>.geni` (the stop counters), `<run>.gen` (histograms), `<run>.bin`
  (an HBOOK-like ntuple that `util/root_tree/make_root_tree` converts to ROOT).

The machine-readable routine list is [fortran_routine_map.md](fortran_routine_map.md). It has 175 routines: those of
the files that the Makefile links into `simc`.

## 1.2 How SIMC++ maps it

| Fortran | SIMC++ |
|---|---|
| simc.f main program | `driver::SimcRun` (`initialise`, `step`, `finish`; include/simc/driver/SimcRun.h) |
| simc.f:montecarlo | `driver::MonteCarlo::run`, which calls `transportArm` once per arm; `driver::PizeroCalorimeter` for π0 → 2γ |
| simc.f:calculate_central | `driver::calculateCentral` (Central.h) |
| simc.f:report, .geni, .gen, normalisation | `driver::RunReport` (`Normalise`, `FormatHist`, `FormatGeni`) and the sink `fortran_hist` |
| dbase.f and init.f start-up | `BuildRunSetup`, which returns a `RunSetup` (include/simc/setup/SetupBuilder.h, core/RunSetup.h) |
| CTP `.inp` reader | `InpReader`, which returns `SimcParameters` (input/InpReader.h, core/SimcParameters.h) |
| event.f:generate, beam part | the `IBeam` plug-in `standard` |
| event.f:generate, complete_ev, complete_recon_ev, complete_main, per reaction | one `IReaction` plug-in per reaction (`hydrogen_elastic`, `phase_space`, `deuterium_eep`, `nucleus_eep`, `nuclear_elastic`, `pion_production`, `kaon_production`, `delta_production`, `sidis_production`, `rho_production`) |
| physics_*.f | `IPhysicsModel` plug-ins (`sigep`, `deforest*`, `pion`, `kaon`, `delta`, `sidis`, `rho`, `nuc_elastic`); `ISpectralFunction` (`theory`, `benhar`) |
| radc.f, brem.f | the `IRadiator` plug-in `simc_rad` around the radiation kernel |
| target.f, enerloss_new.f, musc*.f | the `ITarget` plug-in `hallc_cryo` with the `IMaterialModel` `simc_material` |
| mc_hms.f, mc_shms.f, mc_sos.f, mc_hrs[lr].f, mc_calo.f | the `ISpectrometer` plug-ins `hms`, `shms`, `sos`, `hrsr`, `hrsl`, `calo` around their kernels |
| transp.f, project.f, the reconstruction | `optics::CosyEngine` |
| trg_track.f | `optics::TargetField` (owned by `MonteCarlo`) |
| call_ranlux.f, ranlux.f, gauss1.f | `IRandom`: `mt64` (default), `ranlux` (the Fortran stream bit for bit), `ScriptedRandom` (tests); `Gauss1` |
| results_write.f, NtupleInit.f, make_root_tree | the sink `root_tree` (`RootTreeSink`, `NtupleLayout`) |
| (none) | the sinks `run_summary` (`.summary.json/.txt`) and `gen_hist` (`.gen.root`); the comparison tool `simc_compare` |

The COMMON blocks become members of the objects that together play the role of one Fortran process:

* `RunSetup` holds the start-up constants: `/gnrl/` except the per-try masses, `/target_info/`, the cuts, the limits;
* `EventState` holds the main-loop locals `main`, `vertex`, `orig` and `recon`;
* `MainEvent` holds `/ntuple_variables/` (`output`), `/pfermi/` (`fermi`) and the per-try `/gnrl/` masses of the rho
  reaction (`hadronMass`);
* `radiation::RadcState` holds `/radccom/`;
* the spectrometer kernels hold `/track/` and the stop counters;
* `nuclear::SfTable` holds `/sftable/` and the SAVEd locals of sf_lookup;
* `optics::TargetField` holds the COMMON blocks of trg_track.

Nothing is a global variable. The developer manual ([chapter 3](../../manual/markdown/developer/03_architecture.md))
describes these classes; chapter 3 of this report gives the map routine by routine.

## 1.3 Design principles

* **An object-oriented plug-in framework around faithful kernels.** Spectrometers, reactions, targets, physics models
  and outputs are plug-ins: an abstract interface plus a registration by name. The design must let any stage of the
  chain be replaced. The Fortran is the specification of the physics. Each ported routine reproduces the algorithm,
  the operation order and the random-number calls of the routine it replaces, so the results are identical bit for
  bit. Each ported routine also cites its origin (`// Fortran: file.f:routine (l.a-b)`). The Fortran habits (COMMON
  mirrors, 1-based arrays, SAVEd locals, stale values) stay in the **kernel layer** behind the stage interfaces. They
  can therefore be refactored without changing the interfaces that users see.
* **Clear Fortran bugs are corrected by default; `--fortran-compat` restores the Fortran.** Each correction is a named
  switch of the compat policy (chapter 5). Its code comment reads `// FORTRAN-BUG(<id>): original Fortran <file:line>:
  <code>; corrected because ...`. The compat mode exists so that the bitwise tests can still prove the translation.
  Ambiguous cases keep the Fortran behaviour in both modes and form the expert list (comment
  `FORTRAN-DIFF-CANDIDATE`). The open question of the acceptance mode is marked `FORTRAN-OPEN`. Faithful oddities are
  marked `FORTRAN-QUIRK`.
* **The acceptance test of a run is statistical.** The comparison tool `simc_compare` computes the normalisation pulls
  of the `.hist` quantities and a weighted χ² and Kolmogorov-Smirnov test per tree variable against the Fortran. This
  is the level-2 test (L2). The routine tables, compared bit for bit, are the level-1 test (L1): the tool for
  debugging and unit tests. In practice SIMC++ goes further. With the bit-for-bit RANLUX port and the compat mode, a
  complete run is identical to the Fortran run of the same seed. This is proved for every shipped input (chapter 2).
* **The JSON input is a superset of the `.inp`**, with a documented mapping and the converter `inp2json`.
* **One number per spectrometer** (`core/SpectrometerId.h`). The retired arm code 6 is rejected.
* **Bitwise references are tied to a toolchain**: the glibc libm and the compilers (`reference/TOOLCHAIN.txt`,
  chapter 4).
* **Finish the translation first, debug later.** Items that did not block the translation were collected in the
  expert list (chapter 6).

## 1.4 How the translation was done

* **Roles.** Three kinds of agents worked under a director. The *fortran-reference* agent built and ran the Fortran
  program and the routine-table harness, and produced every reference (`$SIMC_REFERENCE`). The *cpp-translator*
  agents wrote the C++ against those references. The director reviewed every task, recorded the decisions and the
  evidence, and ran `tools/check_all.sh` at the end of every task. The Fortran source was never modified. The C++ never
  wrote a reference for itself.
* **One subsystem at a time**, always in the same order.
  1. The Fortran side first: the reference tables of every routine of the subsystem, captures of real runs, pairs of
     reference runs for L2, and a findings report that lists every bug and oddity found while instrumenting the code.
  2. The C++ port, routine by routine, each with its L1 test. Then the integration into the driver, with replays of
     the captures, a regression baseline and an L2 comparison in both modes.
  3. The director's review and the classification of the findings into Categories (chapter 5).
* **Reading order of a port.** Read the whole Fortran routine and its callers, the COMMON blocks and the includes. Note
  the units, the 1-based and column-major indexing, the implicit typing (variables `i`-`n` are integers), `real*4`
  against `real*8`, the SAVEd locals of `-fno-automatic`, the `save` and `data` initialisations and the GOTO flow. Port
  the same algorithm with the same operation order and the **same number and order of random-number calls**. Cite the
  origin, then prove the port.
* **Proof levels** (chapter 2): L1 routine tables, compared bit for bit in practice; replays of captured Fortran random
  streams through the whole chain; complete runs identical to the Fortran with the bit-for-bit RANLUX port; and the
  statistical L2 comparison, which is the acceptance test. Every later refactor of the C++ is protected by
  C++-against-C++ output identity.
* **Fortran bugs** found on the way were first reproduced, so that the bitwise tests prove the port. After the user
  decided that clear bugs are corrected, each one was corrected in the default mode behind its own switch, with a test
  that shows both behaviours (chapters 5 and 6).

## 1.5 Order of the work

The project ran in the following stages:

| stage | content |
|---|---|
| audit | the C++ code that existed before the project was audited and found unfaithful; Fortran reference build and runs |
| infrastructure | L1 runner, `simc_compare`, summary JSON, `.inp` reader, first architecture |
| set-up | core, set-up (dbase.f, init.f), target and energy loss |
| H(e,e'p) | H(e,e'p) generation, radiation, HMS and SHMS (the COSY engine) |
| main loop | the event loop, the first L2 acceptance, modernisation (stage context, kernel layers, errors, units, examples), the first corrections |
| reactions | D/A(e,e'p), exclusive pion, kaon, Delta, SIDIS, rho; the RANLUX port |
| other arms | SOS, HRS-L, HRS-R, the calorimeter arms and π0 → 2γ |
| hardening | full-run identity with RANLUX, the shipped-input suite, target-field tracking, clean-up and CMake package, performance and `--threads`, manuals |
| upstream | the update to SIMC (October 2026) (chapter 7) |
| style | refactors of the C++ that change no output: named constants, geometry tables, the compat policy object, structured kernel interfaces, short functions, aperture tables, one arm-transport function |

The C++ code that existed before the translation was removed early; it is in the git history only and is not trusted.
