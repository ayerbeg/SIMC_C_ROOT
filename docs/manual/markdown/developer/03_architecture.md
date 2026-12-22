# 3. Architecture and data flow

The short reference is [ARCHITECTURE.md](../reference/ARCHITECTURE.md) (layers, stage table, wiring); the stage contracts with
code are in [EXTENDING.md](../reference/EXTENDING.md). This chapter explains how the pieces work together and ends with a
reference of every public header.

## 3.1 Layers

```
 tools        simc++ (CommandLineMain), inp2json, hist2json, simc_root_identity     validation/ simc_compare
 driver       SimcRun, MonteCarlo, PizeroCalorimeter, Central, RunReport, Pipeline, sink fortran_hist
 io           input/  InpReader, EffectiveValues          output/  RootTreeSink, GenHistSink, RunSummarySink,
                                                                   NtupleLayout, SummaryJson
 plug-ins     material/HallCCryoTarget, SimcMaterial   radiation/SimcRadiator   reactions/*   physics/*
              spectrometers/*/<Name>Spectrometer   examples/
 kernels      radiation/kernel   spectrometers/*/kernel   optics (CosyEngine, TargetField, Lfit)
              setup (BuildRunSetup)   reactions/EventChain   physics/* cross-section functions
 stages       include/simc/stages: IStage, StageContext and the interfaces
 core         SimcParameters, RunSetup, Event/MainEvent, RunSummary, Registry, Errors, Units, constants, random
```

A layer uses only the layers below it. The driver includes no plug-in header and never casts a stage to a concrete
class; the only exceptions are optional capability interfaces queried with `dynamic_cast` (`IReportSink`,
`IParallelSink`) and `Mt64Random` in the threads code (it needs the per-worker streams).

**Kernels vs stages.** A *kernel* implements a numerical algorithm exactly (fixed operation order, fixed random-number
order); kernels with internal state (per-run tables, values kept between calls, argument structs, sometimes 1-based
arrays) keep it in members. A *stage* (plug-in) is a clean class implementing an interface from
`include/simc/stages/`; it owns its kernel and adapts it. Kernel headers that expose such internal state live in a
`kernel/` directory (`radiation/kernel/`, `spectrometers/*/kernel/`), are included only by their module, its plug-in and
its tests, and are **not installed**. A plug-in header exposes its kernel at most through an opaque `kernel()` accessor
(pimpl) for the tests. The optics engine, the target field, the set-up builder and the cross-section functions are
kernel libraries shared by several plug-ins; their headers are public.

## 3.2 The registry and the plug-in life cycle

`simc::Registry<Interface>` (core/Registry.h) is a name → factory map per interface (a function-local static, so the
static-initialisation order is safe). `SIMC_REGISTER(Iface, "name", Class)` adds a factory at static-initialisation time
(duplicate names throw `std::logic_error`); `Registry<I>::create(name)` builds an instance (unknown names throw
`std::out_of_range` with the list of known names); `contains`, `names` list them. Registration requires the object
file to be linked (OBJECT libraries, chapter 2 §2.3).

Life cycle of every stage (`IStage`): `create(name)` → `configure(json, setup)` (once: the stage's JSON object from the
pipeline merged over the defaults, without `"type"`, plus the run set-up `RunSetup`) → `init(StageContext)` (once:
derived tables and the collaborators) → per-event calls.

**StageContext** (stages/StageContext.h) is the dependency injection: `{const RunSetup& setup; ITarget* target;
IRadiator* radiator; IPhysicsModel* physics}`. It is implicitly constructible from a `RunSetup`, so `stage.init(setup)`
works for stages without collaborators (tests). `requireTarget/requireRadiator/requirePhysics(who)` throw
`std::logic_error` naming the stage when a needed collaborator is missing. A stage keeps the pointers it gets and never
casts them.

**Pipeline** (driver/Pipeline.h): `PipelineConfig` has one `StageSpec {type, config}` per stage (`rng`, `target`, `beam`,
`reaction`, `physics`, `radiator`, `hadron_arm`, `electron_arm`), the list `sinks`, and `threads`.
`PipelineConfig::Defaults(setup)` derives the default choice from the input flags (reaction from the `doing_*` flags,
model from the reaction and target, arms from `electron_arm`/`hadron_arm` through `MonteCarlo::DefaultArm`, sinks
`root_tree` (only if `Nntu > 0`), `run_summary`, `gen_hist`, `fortran_hist`, rng `mt64`). `apply(json)` merges the JSON
`pipeline` section (unknown keys throw). `simc++ --print-pipeline` prints the resolved pipeline.

![Plug-ins: an implementation of a stage interface registers a name with SIMC_REGISTER, the run creates it by name from the JSON pipeline; plug-ins are linked in, in tree or out of tree](../../figures/plugin_registry.png)

## 3.3 The driver: SimcRun

`driver::SimcRun` (SimcRun.h/.cpp) is one complete run:

```cpp
SimcRun run(params, pipelineJson, options);   // nothing happens yet
run.initialise();                              // set-up, stages, central event
while (!run.done()) run.step();                // one try per step
run.finish();                                  // normalisation and outputs
// or run.run(): initialise, then the step() loop or runThreaded(N), then finish
```

`RunOptions` (run name, output directory, data directory, ngen/seed overrides, log stream, `quiet_stages`,
`fortran_compat`, `threads`) come from the command line (`driver::CommandLineMain`, CommandLine.cpp; options in
[DRIVER.md](../reference/DRIVER.md)). `setRandom(unique_ptr<IRandom>)` replaces the pipeline rng (tests use a
`ScriptedRandom`), `addSink(unique_ptr<IOutputSink>)` adds a sink created in code.

**`initialise()`**, in this order:

1. builds the `RunSetup`: `BuildRunSetup(params, SetupOptions, startupTarget)` with a *dedicated, unconfigured*
   instance of the pipeline's target as the `ITargetLossProvider` (the start-up energy losses and multiple-scattering
   limits come from the same target model as the event loop). `SetupOptions` carries the data directory,
   `fortran_compat` and the spectral-function file named in `pipeline.reaction.spectral_function` (the set-up reads it
   because it fixes the generation limits). Set-up messages are logged; a fatal set-up condition becomes
   `simc::FortranStop`;
2. resolves the pipeline (`Defaults` + `apply`);
3. creates and initialises the stages in a fixed order, each with `configure` then `init(ctx)`:
   rng → target → radiator → (ctx.target, ctx.radiator set) → beam → physics model → (ctx.physics set) → reaction →
   `MonteCarlo` (creates the two arm spectrometers; arms with the same type and the same merged config share one
   object, i.e. one set of counters) → sinks (registry ones, then the `addSink` ones);
4. `calculateCentral`: `vertex0` from the central spectrometer settings, `completeRecon`, `IReaction::prepareCentral`,
   `IRadiator::initEvent` (the radiation "Central Values" of the report are the radiator's `currentValues()` right after
   it), `completeMain(force_sigcc = true)`;
5. report bookkeeping, `beginRun(setup)` of every sink, the begin time.

**`step()`** = one try:

```
resetForTry()                                   ntup radphot radarm decdist resfac sigcm krel mm mmA t = 0, Mh2_final = Mh2
++ntried; progress line every 1000/20000 tries
IPhysicsModel::beginEvent(nevent); IReaction::beginTry(ntried)      (messages only)
reactions::generateEvent:
   IBeam::generate(main, vertex, rng)           beam energy spread, raster, vertex x/y, z (ITarget::generateZ), incoming
                                                energy loss (ITarget::tripThruTarget arm 1)
   IReaction::generate(main, vertex, orig, rng) reaction variables; completeEv (tripThruTarget arms 2/3,
                                                IRadiator::initEvent); IRadiator::radiate(..., completeEv) or orig = vertex
if ok: MonteCarlo::run(orig, main, recon, rng)  both arms (below)
if ok: IReaction::completeRecon(recon)          reconstructed kinematics
if ok: IReaction::completeMain(false, main, vertex, vertex0, recon)  the weight
pass_cuts = PassCuts(setup, recon)              acceptance window on the reconstructed event (every try)
hard_cuts                                       optional: pass_cuts (and the Em cut) required for success
sum_sigcc += main.weights.sigcc (successes)
IOutputSink::fill(main, vertex, orig, recon, success)   every sink, EVERY try (histograms of failed tries too)
successes: ncontribute, ncontribute_no_rad_proton (IRadiator::hadronRadiates), and if pass_cuts: npasscuts,
           wtcontribute += weight, the resolution sums; reactions::limitsUpdate (IRadiator::photonEnergies)
nevent += 1 for a success (ngen > 0) or for every try (ngen < 0)
```

`done()` is `nevent >= |ngen|`. Every random number is drawn inside the stages, in a fixed order, so a run is fully
determined by its random stream: a `ScriptedRandom` fed with a recorded stream reproduces a run bit for bit.

**`MonteCarlo::run`**: `beginTry` (beam multiple scattering, `ITarget::multipleScattering` with radiationLengths[0], when
`mc_smear`; the fast-raster position), then `transportArm` for the **hadron arm first** and then for the **electron
arm**, as in the Fortran. A failed arm returns at once. `transportArm` runs the same steps for both arms:
`targetToSpectrometer` (spectrometer delta after the energy loss in the target, multiple scattering in the target),
`spectrometerMonteCarlo` (conversion to the TRANSPORT frame with the offsets and the drift back to z = 0, optional
target-field tracking `optics::TargetField::trackFromTgt`, `ISpectrometer::transport`, optional `trackToTgt` with
`ISpectrometer::reconstructLastTrack`, RECON and FP), and `reconstructArm` (the reconstructed arm kinematics, physics
angles, optional most-probable energy-loss correction through `tripThruTarget`). Everything that differs between the
two arms is a field of `MonteCarlo::ArmRole` (§3.6.5). One step belongs to the hadron arm only: with `doing_pizero` and a calorimeter arm, `pizeroPhotonsToCalorimeter` sends
the two photons through `driver::PizeroCalorimeter` (two `calo` calls).

**`finish()`**: `Normalise(setup, totals, reaction.genVolume())`, the stop counters of both arms, the end-of-run target
state (`IReaction::finalTargetState`), `MakeRunSummary`, then for every sink `endRun(summary)` and, if it implements
`IReportSink`, `writeReport(setup, report)`. With `ngen = 0` nothing is written.

![One try of the event loop (SimcRun::step): the order of the stage calls, the failure path, and the bookkeeping](../../figures/event_try.png)

## 3.4 Event structures and the stale-value semantics

All in core/Event.h, in the internal units (MeV, MeV/c, cm, rad, delta in %, slopes):

* `Event` (`vertex`, `orig`, `recon`): Ein, Em, Pm, nu, q, Q2, W, epsilon, theta_pq, phi_pq, ..., the arms `e`, `p`
  (`ArmFull`: delta, xptar, yptar, z, theta, phi, E, P) and the unit vectors `ue`, `up`, `uq`.
* `MainEvent`: everything else a try produces, grouped by owner. Each field of the header names its Fortran variable
  in its comment (for example "Fortran: main%weight").
  * `weights` (`Weights`): weight, SF_weight, gen_weight, jacobian, sigcc, sigcc_recon, sigcent.
  * `target` (`TargetPath`): the vertex x, y, z, the raster offsets, the radiation lengths `radiationLengths[0..2]`
    and the energy losses `Eloss[0..2]` of the beam, the electron and the hadron, the Coulomb shift, and the energy
    shifts Ein_shift and Ee_shift.
  * `arms` (`ArmCoordinates`): `SP` and `RECON` (the true and the reconstructed arm quantities at the target) and `FP`
    (the focal plane).
  * `reaction` (`ReactionExtras`): the quantities only the meson reactions compute (epsilon, theta_pq, phi_pq, the
    polarised-target angles, w, t, tmin, q2, the centre-of-mass quantities pcm, thetacm, phicm, wcm, and the
    jacobians davejac and johnjac).
  * `Trec`, the recoil kinetic energy.
  * Three blocks that the Fortran keeps in COMMON blocks: `output` (`OutputExtras`, COMMON /ntuple_variables/: the
    values only the outputs read, such as radphot, resfac, sigcm, krel, mm, t, decdist, Mh2_final, the π0 photons and
    the rho mass), `fermi` (`FermiMomentum`, COMMON /pfermi/: the Fermi motion of the struck nucleon) and
    `hadronMass` with `hadronMassPerTry` (`HadronMass`, the per-try part of COMMON /gnrl/: the hadron mass when it
    changes per try, in rho production).
* `driver::EventState` = `{main, vertex, orig, recon}` plus `success`, `pass_cuts`, `ntried`.

**One `EventState` lives for the whole run and is handed to every stage on every try.** Several stages write only parts
of these structures (`orig` is not written when the radiation fails; the arm transport returns early on a failed arm and
leaves `main.arms.SP/RECON/FP` from an earlier try; ...), and those values reach outputs (pass_cuts and the histograms of
failed tries). State that belongs to one stage (radiation state, spectrometer counters, values kept between calls)
lives inside the stage objects.

> **Warning:** this is defined behaviour, not an accident: never "clean up" by re-creating the event per try;
> `SimcRun::resetForTry` resets exactly the fields listed above.

`RunSetup` (core/RunSetup.h) holds everything derived once before the loop, grouped by owner (STYLE.R9):

| group | type | holds (Fortran) |
|---|---|---|
| `flags` | `ReactionFlags` | the doing_* logicals |
| `run` | `RunControl` | run name, output and data directories, `ngen`, `random_seed`, `Nntu`, `charge`, `targetfac`, `luminosity` |
| `beam` | `BeamSetup` | `Ebeam`, `dEbeam`, `Ebeam_vertex_ave`, `correct_raster` |
| `arms` | `ArmPair` of `ArmSetup` | `spec%e`, `spec%p`: arm code, `P`, `theta`, `phi`, offsets, `using_E/P_arm_montecarlo` |
| `spectrometers` | `SpectrometerOptions` | `mc_smear`, `using_HMScoll`, `using_SHMScoll`, `drift_to_cal` |
| `targ` | `TargetSetup` | `/target_info/ targ` (`TargetInfo`), `targ_Bangle`, `targ_Bphi`, `targ_pol`, `using_Eloss`, `correct_Eloss`, `using_Coulomb`, `tgt_field_file`, the target input |
| `limits` | `LimitsSetup` | `SPedge` (`acceptanceEdges`), `cuts`, `edge`, `VERTEXedge`, `gen`, `slop`, `hard_cuts` |
| `rad` | `RadSetup` | radc.inc / brem.inc switches and constants (`using_rad`, `rad_flag`, `doing_tail`, `Egamma*_max`, ...) |
| `reaction` | `ReactionSetup` | `Mh`, `sign_hadron`, `which_pion`, `which_kaon`, `doing_decay`, `ctau`, `deForest_flag`, the theory table, the spectral function, the momentum distribution |
| `hist` | `DiagHistAxes` | the axes of the diagnostic histograms |

beside the run options (`fortran_compat`, `corrections`, `tree_names`, `detectors`), the messages and the `stops`.
Units: internal. `params` keeps the raw input (input units); only the set-up (src/setup, `RunSetup::FromParameters`)
and the input echo of the reports (`.hist`, summary JSON) read it. An input value that a stage uses without conversion
is copied once into its group by `RunSetup::FromParameters`, so a stage configured from a partial set-up (tests)
reads the same value as in a run.

## 3.5 Stage interfaces: contracts and call order

Per interface: header, call points, contract. Built-in plug-ins are listed in ARCHITECTURE.md §3.

* **`IStage`** (stages/IStage.h): `name()`, `configure(Json, RunSetup)`, `init(StageContext)`. Every built-in
  stage understands `"verbose": false` (added by the driver for `--quiet`).
* **`IRandom`** (stages/IRandom.h): `uniform()` in (0,1), `gauss1(nsig_max)` (standard normal truncated at nsig_max by
  rejection), `seed(uint64)`. Called only by the stages, in a fixed order. Implementations: core/random/Mt64Random.h
  (`mt64`, default, `seedStream(seed, k)` for the threads), RanluxRandom.h (`ranlux`, RANLUX luxury 3),
  ScriptedRandom.h (FIFO queues for tests; counts every call; NaN and `error()` when exhausted), Gauss1.h (the
  truncated gaussian on any uniform source).
* **`ITarget`** (stages/ITarget.h) + **`ITargetLossProvider`** (stages/ITargetLossProvider.h): per event
  `generateZ(rng)` (vertex z, cm, including zoffset; called by the beam), `tripThruTarget(arm 1/2/3, z, E, theta,
  mass, LossMode, rng) → {eloss MeV, radlen}` (beam: by the beam; arms 2/3: by `completeEv`; most-probable mode: by
  the arm energy-loss correction), `multipleScattering(p, beta, teff, rng) → {dyptar, dxptar}` (arm transport).
  Start-up: `targetInit(TargetInitArgs, TargetInfo&, messages)` and `extremeLosses(ExtremeTripArgs, TargetInfo&)` are
  called by `BuildRunSetup`; they get everything through their arguments (the provider instance is never configured).
  Plug-in: `hallc_cryo` (material/HallCCryoTarget.h), which uses an `IMaterialModel`.
* **`IMaterialModel`** (stages/IMaterialModel.h): `energyLoss(len, density, zeff, aeff, E, m, typeflag, rng)`,
  `musc(m2, p, rad_len, MuscAngles, rng) → MuscAngles` (thin slab: the two angles before and after),
  `muscExt(m2, p, rad_len, x_len, MuscExtRay, rng) → MuscExtRay` (thick slab: angles and positions before and after),
  the layer-aware `muscLayer(layer, ...)`/`muscExtLayer(layer, ...)` (they also pass the
  `material::LayerSpec` of the layer: its material identity and Fortran origin), `targetMusc(p, beta, teff, ...)` and
  `extremeTargetMusc(...)` (target.f), `lastEnergyLossClamped()`, `setLog()`. **All multiple scattering goes through
  it**: the target (`hallc_cryo` → `targetMusc`) and the spectrometer huts and collimators (each kernel
  owns an injected model, default `simc_material`; `McHms::setMaterialModel`, ...). Plug-in `simc_material`
  (material/SimcMaterial.h), chosen for the whole run by JSON `"materials": {"model": "simc"}` (or `--settings FILE`;
  the target's own `"material"` key still overrides it for the target). `--fortran-compat` requires `simc`.
* **Scattering layers** (material/Layer.h): every layer a spectrometer kernel scatters in is a row of its
  table (`hms::LayerTable()`, ... in `<arm>/kernel/<Arm>Layers.h`, rows in the order the particle crosses them): id,
  Fortran file:line, material identity (`MaterialId`, "inferred" where the Fortran does not state it), thickness and
  radiation length as the Fortran PARAMETER expressions, kind (thin `musc`, thick `musc_ext`, collimator step), stage
  and calls per event. A kernel owns a `LayerStack` copy and takes every X/X0 from it (`radw(i)` = thickness/radlen,
  `radw(i, drift)` = drift/radlen): without an override the value is bit-for-bit the Fortran `radw`. The target-side
  windows have descriptor tables too (material/TargetLayers.h; they are summed into `teff` by `trip_thru_target` and
  scattered once by `targetMusc`).
* **`IBeam`** (stages/IBeam.h): `generate(main, vertex, rng)`: beam spread, raster, vertex x/y/z, incoming energy.
  Called first in every try by `reactions::generateEvent`. Plug-in `standard` (reactions/StandardBeam.h).
* **`IReaction`** (stages/IReaction.h): `generate(main, vertex, orig, rng)` (after the beam: generated variables,
  `completeEv`, then `radiator->radiate(main, vertex, orig, rng, completeEvFn)` or `orig = vertex`; `orig` is written
  only on success of the radiation), `completeEv(main, vertex, rng)` (vertex kinematics, `tripThruTarget` arms 2/3, must
  end with `radiator->initEvent(main, vertex)`; it is also the `CompleteEvFn` that the radiator calls after reducing
  Ein), `completeRecon(recon)`, `completeMain(force_sigcc, main, vertex, vertex0, recon)` (sets `SF_weight`, `sigcc`,
  `sigcc_recon`, `weight` with `ctx.physics`; returns false if the event cannot contribute unless `force_sigcc`),
  `genVolume()` (normalisation). Optional hooks: `prepareCentral(main0, vertex0)`, `finalTargetState(targ)`,
  `beginTry(ntried)`. The (e,e'p) family shares `reactions::EepReactionBase`; pion, kaon, Delta and SIDIS share the
  `PionProduction` plumbing; rho has its own.
* **`IPhysicsModel`** (stages/IPhysicsModel.h): `sigcc(vertex, main)`, `sigccRecon(recon, main)`, `sigccMain(vertex,
  main&)` (for models that also write `main`, e.g. CM angles and jacobians; the reactions call this one; default =
  `sigcc`), `beginEvent(nevent)`. Called by `completeMain` (directly or through `reactions::assembleWeight`), also for
  the central event.
* **`ISpectralFunction`** (stages/ISpectralFunction.h): `weight(vertex)` = SF_weight at (Em, Pm), `file()`. A component of
  the D/A(e,e'p) reactions, created in their `init()` from `reaction.spectral_function`. Plug-ins `theory`, `benhar`
  (physics/nuclear/SpectralFunctions.h).
* **`IRadiator`** (stages/IRadiator.h): `initEvent(main, vertex)` (per-event radiation set-up; called by `completeEv`),
  `radiate(main, vertex, orig, rng, completeEv)` (multiplies `main.weights.gen_weight`, may reduce `vertex.Ein` and re-call
  `completeEv`); read-back `currentValues()` (`RadiationValues`, central values for the report), `photonEnergies()`
  (for `limitsUpdate`), `hadronRadiates()`. Plug-in `simc_rad` (radiation/SimcRadiator.h).
* **`ISpectrometer`** (stages/ISpectrometer.h): `transport(SpecInput, rng) → SpecResult` (the single-arm Monte Carlo:
  input track in the TRANSPORT frame at z = 0, central momentum and angle, mass², smearing and decay flags, recon
  arguments; output `ok`/`stop_reason`, focal plane, reconstructed target quantities, path length, optional
  `resolution_factor`, mass² after decay, decay distance), `stopCounters()` (name → count incl. `trials` and
  `successes`; they go to the `.geni` and the summary), `reconstructLastTrack(fry) → ReconTarget` (re-reconstruction of
  the last focal-plane track for the target field: delta, dy/dz, dx/dz, y target; default throws `NotPorted`). Called
  by `MonteCarlo::run`.
* **`IOutputSink`** (stages/IOutputSink.h): `beginRun(setup)` (after `initialise`), `fill(main, vertex, orig, recon,
  success)` (every try), `endRun(summary)` (in `finish`). Optional capability interfaces:
  **`driver::IReportSink`** (driver/ReportSink.h: `writeReport(setup, RunReport)`, called after `endRun`; used by
  `fortran_hist` for `.hist/.geni/.gen`) and **`IParallelSink`** (stages/IParallelSink.h: `makeWorkerSink(k, n)`,
  `mergeWorkerSink(worker)`; required for `--threads N > 1`, chapter 5).

![One spectrometer arm: from the target through the slit or collimator, the magnetic elements and the detector hut to the reconstructed track; a track that leaves an aperture stops and is counted](../../figures/spectrometer_arm.png)

## 3.6 Kernel conventions

The kernels keep the Fortran algorithms. Since December 2026 they also follow five conventions that make them readable
without the Fortran at hand. A new kernel, or a change to an existing one, follows them too.

### 3.6.1 Named steps

A long Fortran routine becomes a short top-level function that calls one function per step, in the Fortran order.
For example, `radiation::generateRad` (radc.f:generate_rad) reads `chooseTail`, then for each tail `tail1Limits`,
`drawPhoton` and `tailWeight`, then `buildOrig`. `driver::CommandLineMain` reads `parseOptions`, `readJsonInput` or
`readInpInput`, `readOverrideFiles`, `resolveRunOptions` and the run itself. The rules:

* a step keeps the expressions, the order of operations and the random draws of the Fortran lines it covers; the
  split changes no bit of any output (the regression tests of §2.6 prove it);
* a step is a function in an anonymous namespace or a private member, named after the physics step, with a comment
  `// Fortran: <file>:<routine> (l.a-b)` that gives the lines it covers;
* state goes in and out through arguments or small structs, never through new globals or wide lambda captures;
* a function longer than about 100 lines is split, unless it is a flat table or a switch of independent one-line cases;
* steps that several routines share are written once. The steps of event.f:complete_ev (the electron and hadron
  directions, the virtual photon, the missing momentum, the angle jacobians, the target energy losses) are protected
  static members of `reactions::EepReactionBase`, used by the `completeEv` of every reaction.

### 3.6.2 Input and result structs

A kernel routine takes one `const` input struct and returns one result struct, instead of the in/out argument list of
the Fortran. For the spectrometer kernels (`<arm>/kernel/Mc<Arm>.h`, behind the plug-ins `hms`, `shms`, `sos`,
`hrsr`/`hrsl` and `calo`):

* `Mc<Arm>Result mc<Arm>(const Mc<Arm>Input& in, IRandom& rng)`. The input holds the in-arguments of the Fortran
  routine and the start values of its in/out arguments: `pathlen`, `m2`, and the decay variables `decdist` and
  `Mh2_final` of COMMON /simulate/. The kernel never writes it.
* The result holds everything the routine writes: `ok_spec`, the stop code `stop`, the flags `reached_hut` and
  `fit_done`, and the in/out arguments after the call (`dpp`, `y`, `dxdz`, `dydz`). These are the reconstructed values
  on success, otherwise the input values, or the slopes forced through a sieve hole. It also holds the focal plane
  (`x_fp` ... `dy_fp`, valid if `fit_done`), `resmult` (valid if `reached_hut`), `pathlen`, `m2`, `decdist` and
  `Mh2_final`. A field that the Fortran would leave untouched keeps its default (0); the flags say which fields were
  written.
* The COSY reconstruction (`optics::CosyEngine::recon(spectr, track, fry)`) and `calo::mcCaloRecon` return a
  `ReconTarget` (core/ReconTarget.h): delta, dy/dz, dx/dz and y at the target. The target-field tracking takes and
  returns structs as well: `TargetField::trackFromTgt(TgtTrack, mom, mass, spect) → TgtTrackResult` and
  `trackToTgt(ReconTarget start, frx, fry, mom, mass, ctheta, stheta, spect, ok, arm, recon) → TgtReconResult` (the
  target quantities, the final momentum, ok and the number of iterations).
* The multiple-scattering calls of `IMaterialModel` work the same way: `musc` takes and returns `MuscAngles`, `muscExt`
  takes and returns `MuscExtRay` (chapter 4 §4.9 lists the old and new signatures).
* The order and number of random draws, and the point at which each counter is incremented, are those of the Fortran
  routine. The interface carries no numerics.

### 3.6.3 Stop codes and stop counters

* The stop code is an `enum class StopCode` per arm. Its values are the 1-based positions ("slots") of the counters in
  the Fortran COMMON block, and `StopCode::Success` = 0 for a ray that passed. The slot numbers are the column order of
  the reference tables and of the `.geni` stop lines; they are never renumbered.
* The counters are one `spectrometers::StopCounterBlock<StopCode, N>` per kernel
  (spectrometers/kernel/StopCounterBlock.h). `count(code)` counts trials, hut and successes. `stop(code)` counts a stop
  at an aperture and returns the code. `set(code, value)` writes a slot that holds a value (the SHMS `stop_id`). A
  counter is read by code or by slot number.
* The plug-ins build the `stopCounters()` map with `spectrometers::FillCounterMap` and the kernel's
  `counterName(slot)`, so the `.geni` attribution is the one of the Fortran COMMON block.

### 3.6.4 Aperture tables

The path of a ray from the target to the detector hut is a table of steps per arm (`<arm>/kernel/<Arm>ApertureSteps.h`),
run by one loop, `optics::aperture::run` (optics/ApertureChain.h). Each row is one block of the Fortran routine, in the
Fortran order, with the Fortran file:line in a comment. A row holds four things:

1. the move: a drift (`project`), a drift to the end of a COSY drift class, a COSY map (`transp`), or no move for a
   second test in the same plane;
2. the plane of the test: the track itself, or a plane rotated with `rotate_haxis` or `rotate_vaxis` and shifted by an
   offset;
3. the aperture: a named predicate that keeps the Fortran expression (`outsideOctagon`, `outsideCircle`, the HMS
   `outsideDipole`, ...), with its numbers from the arm's geometry header;
4. the stop code of the counter.

Two optional fields hold the SHMS `stop_id` or the HRS stop position tag, and the SHMS trace slot. The loop returns the
first row whose test fails, and the kernel counts that stop. The aperture-free forward chains (optics/ForwardChains.h)
run the HMS and SHMS tables with the tests switched off.

What is not a row stays as code in the kernel body: the mock sieve, the collimator stepping of the HMS and SHMS and the
choice between the collimator variants, the drift into the hut, the hut itself (drift chambers, multiple scattering,
track fit, hodoscope trigger) and the reconstruction. Chapter 4 §4.5 shows how to add an aperture.

### 3.6.5 One transport routine for both arms

The Fortran repeats the arm transport of simc.f:montecarlo twice, once for the hadron arm and once for the electron
arm, with small differences. SIMC++ has one sequence, `MonteCarlo::transportArm(role, ...)`, and
`MonteCarlo::run` calls it with `hadronRole()` and then with `electronRole()` (§3.3). Every difference between the two
Fortran blocks is a named field of `MonteCarlo::ArmRole`, with the Fortran lines in its comment:

| field | hadron arm | electron arm |
|---|---|---|
| `mass`, `mass2` | `Mh`, `Mh2` (per try for rho) | `Me`, `me2` |
| `ultra_relativistic` | false: beta = P/E, delta from the momentum after the energy loss | true: beta = 1, delta from the energy, E = P |
| `target_arm` | target arm 3: `Eloss(3)`, `teff(3)` | target arm 2: `Eloss(2)`, `teff(2)` |
| `applies_coulomb` | false | true: the Coulomb shift is subtracted from the delta |
| `charge`, `field_particle` | `sign_hadron`, 1 | −1, −1 |
| `decay_allowed` | `doing_decay` | false (the calorimeter electron arm: see the correction `calo_electron_no_decay`) |
| `recon_mass_from_arm` | true: the mass after the arm call (a decay changes it) | false: `me` |
| `resmult_via_saved_local` | false: the arm writes the resolution factor | true: it is added to it |
| `fills_decay_ntuple` | true: decay distance and final mass | false |

The other fields say where the arm lives in the event records (`orig.p` or `orig.e`, `main.arms.SP.p` or `main.arms.SP.e`, ...),
which plug-in transports it, and the warning texts, which differ between the two Fortran blocks. A difference found
later between the arms becomes a new field, never an `if` on the arm.

## 3.7 The weight and the normalisation

1. Per success, `IReaction::completeMain` computes `main.weights.weight`: for the (e,e'p) family `SF_weight` from the reaction
   (`ISpectralFunction` for D/A, 1 otherwise), then `reactions::assembleWeight`: `sigcc`/`sigcc_recon` from the model
   (phase space: 1), the Coulomb focusing factor, and `weight = SF_weight * jacobian * gen_weight * sigcc * (nucleon
   count)`. The other reactions assemble their own weight (cross section, target weight, Coulomb factor, decay survival).
2. The loop sums `wtcontribute += weight` over successes that pass `pass_cuts`, `sum_sigcc += sigcc` over successes, and
   the counters `ntried`, `nevent`, `ncontribute`, `npasscuts` (`RunTotals`, driver/RunReport.h).
3. `Normalise` (RunReport.cpp): `normfac = luminosity / ntried * nevent`, times `genvol = IReaction::genVolume()`
   (phase-space mode: `normfac = 1`); `wtcontribute *= normfac`; the resolutions from the sums (`npasscuts > 1`).
4. The reports: `.hist` prints `wtcontr = wtcontribute / nevent` and `AVERAGE.sigcc = sum_sigcc / nevent`, the
   luminosity, genvol, normfac, the central values and limits (`FormatHist`); `.geni` the stop counters (`FormatGeni`);
   the summary JSON the same numbers at full precision (`MakeRunSummary`, output/SummaryJson.h); the tree stores
   `Weight` per event (output/NtupleLayout.h). With `ngen < 0` `nevent` counts tries.

## 3.8 How compat mode works, errors

SIMC++ corrects a number of known bugs of the original Fortran program by default (the **default mode**). The run
option `fortran_compat` (`simc++ --fortran-compat`, JSON `"run": {"fortran_compat": true}`) gives the **compat mode**:
the exact Fortran behaviour, bugs included, used by the reference tests. In compat mode with the RANLUX generator
(`"rng": "ranlux"` in the pipeline) SIMC++ is identical to SIMC (October 2026): the same events and the same output
files, apart from the time stamps and the deliberate exceptions listed in `UPSTREAM_SIMC`. The default mode is consistent with the Fortran within statistics, except where a correction changes a
result on purpose. The translation report lists what each correction changes
([chapter 5](../../../translation/markdown/05_compat.md) and the
[catalogue](../../../translation/markdown/06_catalogue.md)).

**The mode and the corrections.** The mode is set once: `RunOptions::fortran_compat` → `SetupOptions::fortran_compat`
→ `BuildRunSetup`, which writes two members of `RunSetup`:

* `RunSetup::fortran_compat`, the mode itself. Only the run log line, the output metadata (summary JSON `run.fortran_compat`,
  the `simc_info` object of the `.root` file), the refusal of `--threads N > 1` and the command-line checks read it.
* `RunSetup::corrections`, a `simc::CompatPolicy` (core/CompatPolicy.h): one `bool` per corrected bug, `true` =
  corrected. In compat mode every field is `false`. In the default mode every field is `true`, except the ones the input
  switches off with the JSON section `"corrections": {"<field>": false}` (user manual, chapter 4 §4.2.4). Compat mode
  ignores that section; its run log says so in one line.

Every branch of the code that depends on the mode reads exactly one field, so a reader sees which correction it is:

<!-- from: src/driver/SimcRun.cpp -->
```cpp
bool PassCuts(const RunSetup& runSetup, const Event& r) {
    const auto& acceptance = runSetup.limits.acceptanceEdges;
    const auto& slopMC = runSetup.limits.slop.MC;
    const double p_delta_max =
        runSetup.corrections.pass_cuts_hadron_delta ? acceptance.p.delta.max : acceptance.e.delta.max;
```

The policy reaches the code in four ways; there is no global.

* **Stages** read `StageContext::setup.corrections` in `init()`.
* **Kernel setters** keep a copy: `optics::CosyEngine::setCorrections` (also through `McHms`, `McShms`, `McSos`,
  `McHrs::setCorrections`, which share the engine), `calo::McCalo::setCorrections`, `nuclear::SfTable::setCorrections`.
* **Function arguments** take `const CompatPolicy&`: `optics::rotateHaxis` / `rotateVaxis`, `SpectrometerAngles`,
  `HallCCryoTarget::extremeTripThruTarget` (through `ExtremeTripArgs::corrections`), `driver::TargetFieldArmAngles`,
  the `driver::PizeroCalorimeter` constructor.
* **Config structs** of physics kernels get named bools copied from the policy, e.g. `rho::RhoDecayConfig::yptar_sign_fixed
  = corrections.rho_yptar_sign`, `optics::DecayState::decay_pi_k_only`, `proton::DeForestState::cos_phi_warning_unclamped`.

Code that builds a `RunSetup` by hand (tests) calls `RunSetup::setFortranCompat(bool)`, which sets the mode and the
matching policy together. A default-constructed `CompatPolicy` is the default mode; `CompatPolicy::Fortran()` is the
compat mode.

**Adding a correction.** (1) Add a field to `CompatPolicy` (default `true`) and its row to `CompatPolicy::Fields()`:
the key (the field name), the field, the id of its row in FORTRAN_DIFFERENCES.md. (2) Branch on the field where the
behaviour differs; keep the Fortran side bitwise, including its random draws. (3) Add a row to the table below and to
the user manual list (chapter 4 §4.2.4). (4) Follow the rest of the translation report, chapter 5 §5.3 (both-mode test,
FORTRAN_DIFFERENCES.md row, baselines, history row). The unit tests `compat_policy_*` check the table: every bool of
the struct has a row, `Fortran()` turns every field off, each key toggles exactly its field, every id is a row of
FORTRAN_DIFFERENCES.md and every key appears in this table and in the user manual.

**Deleting compat mode later.** Delete core/CompatPolicy.h and the `fortran_compat` options. The compiler then lists
every branch: keep the corrected side of each. The config-struct bools and the `setCorrections` setters go with them.
The tests that need the Fortran side go too: the compat regression baselines, the Fortran half of each `fortran_diff`
test, and the L1 and replay tests that compare with Fortran tables. The modules whose compat numerics differ from a
modern default (real*4 fits, binary128 emulation) are a separate step.

**The corrections.** This table is the list of the differences from the Fortran in this manual. Each row is one
correction: its key, what the default mode does, and the identifier of the finding in
[FORTRAN_DIFFERENCES.md](../../../translation/markdown/FORTRAN_DIFFERENCES.md), which describes the Fortran behaviour
with its file and line. The compat mode keeps the Fortran behaviour for every row. The identifiers appear only in this
table.

| key (`CompatPolicy` field) | what the default mode does (the compat mode keeps the Fortran) | identifier |
|---|---|---|
| `ytar_truth_sign_from_arm` | the true y_tar column takes its sign from the side of the arm that fills it | D-092 |
| `hms_cherenkov_gas` | HMS Cherenkov: the gas between mirror and exit is scattered, the exit foil once | D-015 F7, D-093 |
| `pass_cuts_hadron_delta` | pass_cuts tests the hadron delta against the hadron-arm limit | D-006 |
| `rotate_exact_raddeg` | rotate_haxis/rotate_vaxis use π/180 instead of 0.017453292 | D-015 F9 |
| `coll_slit_count_once` | HMS/SHMS collimator slit stops counted once per ray, not per step | D-021, D-037 F1 |
| `coll_ranged_out_stops` | a particle that ranges out in a collimator stops | D-037 F4 |
| `decay_drift_parent_slopes` | project.f: the drift after a decay uses the parent slopes for the part already covered | D-037 F7 |
| `decay_pi_k_only` | only pions and kaons decay; other decaying hadrons are refused at start-up | D-037 F9 |
| `hrs_transp_lengths` | HRS transport gets the written element lengths | D-061 F1 |
| `hrs_vdc_rotation` | HRS VDC acceptance rotated by 45 degrees | D-061 F1e |
| `pizero_photons_massless` | the π0 photons go through the calorimeter massless and stable | D-062 G1 |
| `calo_electron_no_decay` | the calorimeter electron arm never decays | D-062 G2 |
| `pizero_pathlen_per_photon` | each π0 photon starts at path length 0 | D-062 G3 |
| `field_opposite_side_abs` | target field: the "opposite side" test has the outer abs | D-067 T1 |
| `field_p_arm_sign` | target field: the hadron-arm angle uses the electron-arm formula | D-067 T2 |
| `extreme_trip_hadron_angle` | extreme_trip_thru_target: hadron section uses the hadron angle | D-017 |
| `spectrometer_angles_clamp` | spectrometer_angles: the dy argument is clamped to ≥ 0 (no NaN) | D-028 F2 |
| `pmper_current_pm` | PmPer uses the missing momentum of this event | D-033 F5, D-051 F9 |
| `heavy_mrec_guard` | A(e,e'p): a try with Emiss² < Pmiss² fails | D-033 F7 |
| `benhar_sf_bin_density` | sf_lookup_diff divides by the bin volume of the table | D-033 F3 |
| `sf_lookup_last_interval` | sf_lookup keeps no state between calls; the last node is in the last interval | D-033 F6 |
| `deforest_cos_phi_warning` | the deForest cos_phi warning tests the value before the clamp | D-014 |
| `pion_sigcm2_reset` | ntup%sigcm2 = 0 for W ≥ 2 GeV | D-038 F10 |
| `central_sigcc_kinematics` | CENTRAL.sigcc at the central kinematics (pion, kaon, Delta) | D-038 F5, D-043 F13, D-048 F9 |
| `pizero_neutron_on_hydrogen_refused` | π0 production from the neutron on hydrogen is refused | D-038 F2 |
| `kaon_fint_value` | Saghai tables interpolated with the fint value | D-043 F1 |
| `kaon_sigma0_records` | saghai_sigma0.dat records read in step with the file | D-043 F2 |
| `kaon_proton_s_grid` | Saghai proton s nodes 9 and 10 at 5.1 and 5.4 GeV² | D-043 F3 |
| `kaon_survival_p` | kaon survival probability with the kaon momentum | D-043 F5 |
| `kaon_survival_zaero` | kaon survival path: zaero = 0 for the SHMS, with the square root | D-043 F6 |
| `delta_da_flags` | D/A Delta runs test the Delta flags (no STOP, data files read) | D-048 F1 |
| `delta_tail1_limits` | Delta: incident-electron tail limits as for the pion | D-048 F2 |
| `delta_sigblok_double_args` | sig_blok gets the double arguments | D-048 F3 |
| `delta_warning_text` | the Delta warning without the quote debris | D-048 F6 |
| `sidis_sum_sq_guard` | SIDIS: dsigdz = 0 when every PDF is 0 | D-051 F1 |
| `sidis_negative_xbj_zero` | SIDIS: weight 0 for x_Bj ≤ 0 (no STOP) | D-051 F2 |
| `sidis_pizero_ff` | SIDIS π0 fragmentation functions as the π+/π− average | D-051 F4 |
| `sidis_survival_p` | SIDIS survival probability with the hadron momentum | D-051 F6 |
| `sidis_survival_zaero` | SIDIS survival path: zaero = 0 for the SHMS, with the square root | D-051 F6 |
| `rho_stale_angle` | rho: no hadron angle of the previous try | D-057 F1 |
| `rho_decay_on_success` | rho_decay only after a successful generate_rad | D-057 F2 |
| `rho_mh2_final` | generate_rho: Mh2_final = Mh2 | D-057 F3 |
| `rho_efer_from_common` | peerho keeps the COMMON efer | D-057 F6 |
| `rho_yptar_sign` | rho_decay: yptar sign for a beam-left arm | D-057 F9 |
| `rho_p_arm_report_from_orig` | rho: P-arm histograms, resolutions and limits from the decay pion | D-057 F18 |
| `rho_nan_guard` | peerho: a NaN cross section becomes 0 | D-057 F20 |
| `rho_acos_clamp` | rho_decay: acos argument clamped | D-057 F21 |
| `spect_mode_warning` | a warning for a spect_mode other than 0, 1, −1, −2 | D-065 S2 |
| `geni_coll_stops_line` | `.geni`: the line "Collimator stops (pi/mu)" | D-037 F2 |
| `geni_sos_slit_order` | `.geni`: SOS slit_hor before slit_vert | D-011, D-061 F8 |
| `geni_hrs_blocks` | `.geni`: HRS slit order, "Successes" line, blank line | D-061 F8 |
| `geni_shms_q3_mid` | `.geni`: SHMS Q3 mid prints q3_mid | D-011 |
| `geni_shms_dc_label` | `.geni`: SHMS label "DC1, DC2" | D-011 |
| `hist_offsets_mrad` | `.hist`: xptar/yptar offsets in mrad | D-018 |
| `hist_integer_flags` | `.hist`: deForest_flag, use_first_cer, use_expon as integers | D-018 |
| `hist_delta_title` | `.hist`: the Delta reaction title | D-018 |
| `hist_which_pion_11` | `.hist`: final-state line for which_pion = 11 | D-038 F15 |
| `hist_sidis_pizero_title` | `.hist`: title (e,e'pi0)X for π0 SIDIS | D-051 F12 |
| `hist_sidis_kaon_a3` | `.hist`: title of kaon SIDIS on A ≥ 3 (no STOP) | D-051 F14 |
| `hist_rho_title` | `.hist`: title of D and A rho runs | D-057 F15 |

**Errors** (core/Errors.h): `simc::Error` (base, `std::runtime_error`), `simc::FortranStop` (a fatal condition of the
original program, reported with its message), `simc::NotPorted` (an unsupported feature). Misuse is `std::logic_error`, a
bad configuration `std::invalid_argument`. `simc++` reports them and exits with status 3 (rejected inputs and refusals:
2; DRIVER.md).

## 3.9 Data files

core/DataPath.h: `DataRoot()` / `DataDir(sub)` (optics maps `matrices/simc_fortran`, `pion`, `kaon`, `sidis`,
`spectral`, `field`): env `SIMC_DATA_DIR` → the installed package's `share/simc/data` (registered by
`SimcInstalledDataRoot.cpp`) → `<exe>/../share/simc/data` → `<source>/data`. `--data-dir` and the stages'
`data_dir`/`matrix_dir` JSON keys override it. The files are checked by md5 tests (`l1_*_data_files`).

## 3.10 Public header reference

Every header under `include/simc/` (the CTest `docs_dev_manual` fails when a header is missing here). "kernel" =
private header of a module, not installed.

### core

| header | content |
|---|---|
| `simc/core/CompatPolicy.h` | `CompatPolicy`: the named corrections of the Fortran bugs, all off in compat mode (§3.8) |
| `simc/core/DataPath.h` | default data directory (`DataRoot`, `DataDir`) |
| `simc/core/DetectorOptions.h` | `DetectorOptions`: material model, detector configuration and the correction switches of a run (JSON `materials`, `detectors`, `corrections`) |
| `simc/core/Errors.h` | `Error`, `FortranStop`, `NotPorted` |
| `simc/core/Event.h` | `Event`, `MainEvent` and its parts `Weights`, `TargetPath`, `ArmCoordinates`, `ReactionExtras`, `OutputExtras`, `FermiMomentum`, `HadronMass`; `GeneratedHadronArm` |
| `simc/core/FortranLiterals.h` | the named Fortran literals that differ from constants.inc (truncated pi, GeV masses, ...), each with its Fortran file:line |
| `simc/core/Fwd.h` | forward declarations of the data model |
| `simc/core/Json.h` | the JSON library choice (`simc::Json` = nlohmann::json) |
| `simc/core/ReconTarget.h` | `ReconTarget`: the four reconstructed target quantities (delta, dy/dz, dx/dz, y) |
| `simc/core/Registry.h` | `Registry<I>`, `SIMC_REGISTER` |
| `simc/core/RunSetup.h` | `RunSetup` and its parts (flags, target, cuts, limits, slops, axes) |
| `simc/core/RunSummary.h` | end-of-run numbers handed to the sinks (`RunSummary`, `StopCounters`) |
| `simc/core/SimcConstants.h` | physical constants (masses, alpha, hbarc, ...) |
| `simc/core/SimcParameters.h` | every input variable of the `.inp` (CTP names, input units, defaults) |
| `simc/core/SpectrometerId.h` | one number per spectrometer (1 HMS, 2 SOS, 3 HRS-R, 4 HRS-L, 5 SHMS, 7/8 calorimeter) and its name table |
| `simc/core/Units.h` | the unit convention and the named conversion factors |
| `simc/core/Version.h` | `SimcVersion()` (git describe at build time) and `UpstreamFortranCommit()` (UPSTREAM_SIMC), for the output metadata |
| `simc/core/random/Gauss1.h` | truncated gaussian (polar method with rejection) on any uniform source |
| `simc/core/random/Mt64Random.h` | IRandom `mt64` (default; `seedStream` for worker threads) |
| `simc/core/random/RanluxRandom.h` | IRandom `ranlux`: RANLUX luxury 3 (reproduces the original program's stream) |
| `simc/core/random/ScriptedRandom.h` | IRandom replaying scripted numbers (reference tests) |

### stages

| header | content |
|---|---|
| `simc/stages/IStage.h` | common base: `name`, `configure`, `init` |
| `simc/stages/StageContext.h` | the dependency injection at `init` |
| `simc/stages/IRandom.h` | random-number source |
| `simc/stages/ITarget.h` | target model (per event) |
| `simc/stages/ITargetLossProvider.h` | target model (start-up losses for the set-up) |
| `simc/stages/IMaterialModel.h` | energy loss and multiple scattering |
| `simc/stages/IBeam.h` | beam and vertex |
| `simc/stages/IReaction.h` | reaction: generation, completion, weight, genvol |
| `simc/stages/IPhysicsModel.h` | cross-section model |
| `simc/stages/ISpectralFunction.h` | spectral function of D/A(e,e'p) |
| `simc/stages/IRadiator.h` | radiative corrections (`CompleteEvFn`, `RadiationValues`) |
| `simc/stages/ISpectrometer.h` | single-arm Monte Carlo (`SpecInput`, `SpecResult`) |
| `simc/stages/IOutputSink.h` | output sink |
| `simc/stages/IParallelSink.h` | worker sinks and merge for `--threads N` |

### driver

| header | content |
|---|---|
| `simc/driver/SimcRun.h` | one complete run (`RunOptions`, `PassCuts`, `SimcRun`) |
| `simc/driver/MonteCarlo.h` | transport of both arms per try (`ArmChoice`, `DefaultArm`) |
| `simc/driver/EventState.h` | the main-loop event state (stale-value semantics) |
| `simc/driver/Central.h` | the central event (`calculateCentral`) |
| `simc/driver/Pipeline.h` | the plug-in choice (`StageSpec`, `PipelineConfig`) |
| `simc/driver/RunReport.h` | `RunTotals`, `Normalisation`, `Normalise`, `FormatHist`, `FormatGeni`, `MakeRunSummary` |
| `simc/driver/ReportSink.h` | `IReportSink`, the sink `fortran_hist` (`.hist/.geni/.gen`) |
| `simc/driver/FortranWriter.h` | formatted text output in the layout of the `.hist/.geni` reports |
| `simc/driver/PizeroCalorimeter.h` | π0 → 2γ in a calorimeter arm |
| `simc/driver/TargetFieldAngles.h` | arm angles relative to the polarized-target field |
| `simc/driver/CommandLine.h` | `CommandLineMain` (the `simc++` command line as a library function) |
| `simc/driver/DetectorConfig.h` | `ParseDetectorOptions` (the JSON sections `materials`, `detectors`, `corrections`; `--settings FILE`) |

### input, output, setup

| header | content |
|---|---|
| `simc/input/InpReader.h` | CTP `.inp` reader → `SimcParameters` |
| `simc/input/EffectiveValues.h` | the effective (converted) value of every input (inp2json, tests) |
| `simc/output/RootTreeSink.h` | sink `root_tree`: TTree `h10`, Float_t branches |
| `simc/output/NtupleLayout.h` | the ntuple column layout per reaction: one `NtupleColumn` (tag, source, units, Fortran line, fill function) per column; `FillNtupleColumns` fills a row |
| `simc/output/HcanaNames.h` | hcana/Podd names of the `hs*`/`ss*` columns (`BuildOutputNaming`, `TreeNames` modes) and the run metadata (`OutputInfoJson`: ROOT `simc_info`, summary `output_info`) |
| `simc/output/GenHistSink.h` | sink `gen_hist`: H%geni/H%gen/H%RECON as `.gen.root` |
| `simc/output/RunSummarySink.h` | sink `run_summary`: `.summary.json/.txt` |
| `simc/output/SummaryJson.h` | the summary JSON builder/reader (`docs/manual/markdown/reference/summary.schema.json`) |
| `simc/setup/SetupBuilder.h` | `BuildRunSetup`, `SetupOptions` (the run set-up) |
| `simc/setup/KinematicsUtils.h` | Lorentz boost (`loren`), `PhysicsAngles`, `SpectrometerAngles` |

### material, radiation, optics

| header | content |
|---|---|
| `simc/material/HallCCryoTarget.h` | ITarget `hallc_cryo` (cryogenic cells and solid targets) |
| `simc/material/SimcMaterial.h` | IMaterialModel `simc_material` (energy loss, multiple scattering) |
| `simc/material/MaterialConstants.h` | window and wall materials and geometry constants |
| `simc/material/DetectorMaterials.h` | radiation lengths of the collimators and detector huts (`material::x0`: shared values, per-arm values where the Fortran differs) and the collimator alloy |
| `simc/material/TargetInfo.h` | `TargetInfo` (target description and start-up losses) |
| `simc/material/FortranFormat.h` | number formatting of warning messages |
| `simc/material/Layer.h` | scattering-layer descriptors (`LayerSpec`, `MaterialId`, `LayerTable`) and the run-time `LayerStack` |
| `simc/material/Materials.h` | material identities of the scattering layers (Z, A, density, X0; "inferred" flags) |
| `simc/material/TargetLayers.h` | descriptor tables of the target-side windows and cell walls |
| `simc/radiation/SimcRadiator.h` | IRadiator `simc_rad` |
| `simc/radiation/kernel/Radc.h` | kernel: radiative-correction routines (`generateRad`, `peakedRadWeight`, ...) |
| `simc/radiation/kernel/Brem.h` | kernel: bremsstrahlung routines |
| `simc/radiation/kernel/RadcState.h` | kernel: radiation state per event and per run, tgamma memo |
| `simc/optics/CosyEngine.h` | COSY transport engine (transp, project, recon, rotate_*axis, `powi`) |
| `simc/optics/ForwardChains.h` | aperture-free forward chains (L1 tests) |
| `simc/optics/ApertureChain.h` | the aperture-chain stepper (`optics::aperture::run`, the row type `Step`, the generic aperture predicates) |
| `simc/optics/Lfit.h` | CERNLIB LFIT in real*4 |
| `simc/optics/TargetField.h` | polarized-target field tracking |
| `simc/optics/TransportTrace.h` | optional per-step diagnostics of the transport kernels (L1 tests) |

### reactions

| header | content |
|---|---|
| `simc/reactions/EventChain.h` | `generateEvent`, `assembleWeight`, `limitsUpdate`, `transformToCm`, merge helpers |
| `simc/reactions/StandardBeam.h` | IBeam `standard` |
| `simc/reactions/EepReactionBase.h` | shared (e,e'p) complete_ev / complete_recon_ev / complete_main / genvol |
| `simc/reactions/HydrogenElastic.h` | IReaction `hydrogen_elastic`, `phase_space`, `nuclear_elastic` |
| `simc/reactions/NuclearEep.h` | IReaction `deuterium_eep`, `nucleus_eep` |
| `simc/reactions/PionProduction.h` | IReaction `pion_production` |
| `simc/reactions/KaonProduction.h` | IReaction `kaon_production` |
| `simc/reactions/DeltaProduction.h` | IReaction `delta_production` |
| `simc/reactions/SidisProduction.h` | IReaction `sidis_production` |
| `simc/reactions/RhoProduction.h` | IReaction `rho_production` |

### physics

| header | content |
|---|---|
| `simc/physics/proton/ProtonCrossSections.h` | sigMott, fofa, sigep, deForest |
| `simc/physics/nuclear/SpectralFunctions.h` | ISpectralFunction `theory`, `benhar` |
| `simc/physics/nuclear/SpectralFunctionTables.h` | spectral-function tables (`SfTable`), theory-file weight |
| `simc/physics/nuclear/NuclearElastic.h` | A(e,e')A cross section (upstream nuclear_elastic.f), IPhysicsModel `nuc_elastic` |
| `simc/physics/pion/PionCrossSections.h` | exclusive pion cross sections (peepi and the models) |
| `simc/physics/pion/PionModel.h` | IPhysicsModel `pion` |
| `simc/physics/pion/PizeroDecay.h` | π0 → 2γ decay |
| `simc/physics/kaon/KaonCrossSections.h` | kaon cross sections (peeK, Saghai tables, fint interpolation) |
| `simc/physics/kaon/KaonModel.h` | IPhysicsModel `kaon` |
| `simc/physics/delta/DeltaModel.h` | IPhysicsModel `delta` (peedelta: phase space × flux, no cross section) |
| `simc/physics/sidis/SidisCrossSection.h` | semi-inclusive cross section (peepiX, dilution) |
| `simc/physics/sidis/SidisModel.h` | IPhysicsModel `sidis` |
| `simc/physics/sidis/Cteq5Pdf.h` | CTEQ5 PDFs |
| `simc/physics/sidis/Fdss.h` | fDSS fragmentation functions |
| `simc/physics/sidis/F1F2In21.h` | Christy 2021 inclusive fit (free nucleon) |
| `simc/physics/rho/RhoPhysics.h` | peerho, generate_rho, rho_decay kernels |
| `simc/physics/rho/RhoModel.h` | IPhysicsModel `rho` |

### spectrometers

| header | content |
|---|---|
| `simc/spectrometers/hms/HmsSpectrometer.h` | ISpectrometer `hms` |
| `simc/spectrometers/hms/kernel/McHms.h` | kernel: `McHms` (transport, hut, collimator, pion absorption; track state and counters) |
| `simc/spectrometers/shms/ShmsSpectrometer.h` | ISpectrometer `shms` |
| `simc/spectrometers/shms/kernel/McShms.h` | kernel: `McShms` (transport, hut, collimator) |
| `simc/spectrometers/sos/SosSpectrometer.h` | ISpectrometer `sos` |
| `simc/spectrometers/sos/kernel/McSos.h` | kernel: `McSos` (transport, hut) |
| `simc/spectrometers/hrs/HrsSpectrometer.h` | ISpectrometer `hrsr`, `hrsl` |
| `simc/spectrometers/hrs/kernel/McHrs.h` | kernel: `McHrs` (both sides; transport, hut) |
| `simc/spectrometers/calo/CaloSpectrometer.h` | ISpectrometer `calo` (arms 7/8) |
| `simc/spectrometers/calo/kernel/McCalo.h` | kernel: `McCalo` |
| `simc/spectrometers/kernel/StopCounterBlock.h` | kernel: `StopCounterBlock` (the stop counters of every arm kernel, indexed by its `enum class StopCode`), `FillCounterMap`, `slot` |
| `simc/spectrometers/hms/kernel/HmsLayers.h` | kernel: the HMS scattering-layer table (collimator and hut) |
| `simc/spectrometers/shms/kernel/ShmsLayers.h` | kernel: the SHMS scattering-layer table |
| `simc/spectrometers/sos/kernel/SosLayers.h` | kernel: the SOS scattering-layer table |
| `simc/spectrometers/hrs/kernel/HrsLayers.h` | kernel: the HRS scattering-layer table (HRS-L = HRS-R) |
| `simc/spectrometers/hms/kernel/HmsApertureSteps.h` | kernel: the HMS aperture tables (entrance, fixed slit, magnets and pipes; `hms::steps`) |
| `simc/spectrometers/shms/kernel/ShmsApertureSteps.h` | kernel: the SHMS aperture tables (HB, collimator, Q1 entrance, magnets; `shms::steps`) |
| `simc/spectrometers/sos/kernel/SosApertureSteps.h` | kernel: the SOS aperture table (`sos::steps`) |
| `simc/spectrometers/hrs/kernel/HrsApertureSteps.h` | kernel: the HRS aperture table of one side (`hrs::steps::apertureSteps`) |
| `simc/spectrometers/hms/HmsGeometry.h` | HMS geometry (`hms::geometry`): apertures, collimator, aperture z-positions, transp lengths, dipole plane angles; used by McHms, McHmsColl, HmsLayers and the optics `ForwardChains` |
| `simc/spectrometers/shms/ShmsGeometry.h` | SHMS geometry (`shms::geometry`): apertures, collimator, 2017-ME drift lengths, rotated HB/D1 aperture planes; used by McShms, McShmsColl, ShmsLayers and `ForwardChains` |
| `simc/spectrometers/sos/SosGeometry.h` | SOS geometry (`sos::geometry`): apertures, collimator, transp lengths, aperture-plane angles |
| `simc/spectrometers/hrs/HrsGeometry.h` | HRS geometry (`hrs::geometry`): apertures, collimator, per-side values (R/L), D1 plane angles |
