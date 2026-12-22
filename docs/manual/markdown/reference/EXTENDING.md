# Extending SIMC++ with plug-ins

Status: P7.4 (2026-10-01), updated in P8.2 (reaction-owned weight, spectral functions), P15.3/P15.4 (package, threads) and P15.D1 (compiled examples, stale notes). The step-by-step recipes are in the developer manual, [chapter 4](../developer/04_extending.md). This page shows how to add a spectrometer, reaction, physics model, target or output
sink without touching the driver. The worked example is `examples/ideal_box/`, a complete ISpectrometer plug-in
with its test. Read [ARCHITECTURE.md](ARCHITECTURE.md) first for the layers and the per-event data flow.

## 1. The mechanism in three steps

1. **Implement an interface** from `include/simc/stages/` (one class).
2. **Register it under a name**, in its `.cpp`:
   ```cpp
   SIMC_REGISTER(simc::ISpectrometer, "ideal_box", simc::examples::IdealBoxSpectrometer)
   ```
3. **Select it in the JSON pipeline** of a run (the `pipeline` section of a run JSON, or a file passed with
   `simc++ ... --pipeline FILE`). A stage is a name or `{"type": name, <config keys>...}`:
   ```json
   {"pipeline": {"spectrometers": {"hadron": {"type": "ideal_box", "delta_min": -8, "delta_max": 8}}}}
   ```

The driver (`driver::SimcRun`) creates every stage by name through `Registry<I>::create`, calls
`configure(config, setup)` with the stage's JSON object (without `"type"`) and the run set-up, then
`init(StageContext)`. It never casts a stage to a concrete class, so a plug-in has exactly the same possibilities
as the built-in stages.

### Build: make the registration reach the executable

`SIMC_REGISTER` registers during static initialisation. The linker drops an object file that nothing references,
so a plug-in must be compiled into an **OBJECT library** that the executable links directly. This is how
`examples/CMakeLists.txt` does it:

```cmake
add_library(simcfw_example_ideal_box OBJECT ideal_box/IdealBoxSpectrometer.cpp)
target_link_libraries(simcfw_example_ideal_box PUBLIC simcfw)
list(APPEND SIMC_EXAMPLE_PLUGINS simcfw_example_ideal_box)
set(SIMC_EXAMPLE_PLUGINS ${SIMC_EXAMPLE_PLUGINS} PARENT_SCOPE)
```

The top-level `CMakeLists.txt` links `${SIMC_DRIVER_LIBS} ${SIMC_EXAMPLE_PLUGINS}` into `simc++`
(option `SIMC_BUILD_EXAMPLES`, default ON). For a new plug-in, either add it to an existing module library
(for example `src/spectrometers/<name>/` with its own OBJECT target added to `SIMC_DRIVER_LIBS` in
`src/driver/CMakeLists.txt`), or follow the `examples/` pattern. A test or a program of your own links
`${SIMC_DRIVER_LIBS}` plus your OBJECT library.

### Out of tree: the installed package (P15.3)

Plug-ins are **linked, not loaded**: there is no run-time plug-in loading (dlopen). A plug-in developed outside the
SIMC++ sources is compiled into the user's own executable, which links the installed package and calls the simc++
command line as a library function. Complete example: `examples/out_of_tree_plugin/` (an ISpectrometer "toy_window",
tested by the CTest `package_out_of_tree_plugin`):

```bash
cmake --install build --prefix $HOME/simc                       # SIMC++ build -> package lib/cmake/SIMC
cmake -S my_plugin -B my_plugin/build -DCMAKE_PREFIX_PATH=$HOME/simc -DROOT_DIR=<ROOT>/cmake
cmake --build my_plugin/build
my_plugin/build/my_simc run.inp --pipeline toy_window.json -o out   # the plug-in chosen by the JSON pipeline
```

```cmake
find_package(SIMC 2.0 REQUIRED)
add_executable(my_simc main.cpp ToyWindowSpectrometer.cpp)   # sources compiled into the executable: registration kept
target_link_libraries(my_simc PRIVATE SIMC::simc)            # all built-in stages + their registrations
```

```cpp
// main.cpp
#include "simc/driver/CommandLine.h"
int main(int argc, char** argv) { return simc::driver::CommandLineMain(argc, argv); }
```

Only the installed public headers are available (include/simc without the kernel/ directories). A program linked with
`SIMC::simc` finds the installed data (`${SIMC_DATA_DIR}` = \<prefix\>/share/simc/data) by default (D-069/D-070,
`include/simc/core/DataPath.h`); the environment variable `SIMC_DATA_DIR`, `--data-dir` and the `matrix_dir`/`data_dir` JSON
keys override it.

## 2. What every stage has (`IStage`)

```cpp
class IStage {
    virtual std::string name() const = 0;                                   // the registry name
    virtual void configure(const Json& config, const RunSetup& setup) = 0;   // once
    virtual void init(const StageContext& ctx) = 0;                         // once, after configure
};
```

* `config` is the stage's JSON object from the pipeline, merged over the driver's default config for that stage.
  Unknown keys are ignored. Every built-in stage understands `"verbose": false` (the driver adds it for
  `simc++ --quiet`); a plug-in that prints messages should honour it.
* `setup` (`RunSetup`, the same object as `ctx.setup`) holds the derived run quantities in **internal units** (MeV,
  MeV/c, cm, rad, delta in %; see `core/Units.h`), grouped by owner: `run`, `beam`, `arms`, `spectrometers`, `targ`,
  `limits`, `rad`, `reaction`, `flags` (developer manual §3.4). Read these groups; `setup.params`, the raw input in
  .inp units, is for the set-up and the input echo only. `configure` may read `setup` but must not keep a reference
  to it (keep what it needs, or take `ctx.setup` in `init`).
* `ctx.target` and `ctx.radiator` are the run's target and radiator, through their interfaces. They are null when
  the target or the radiator itself is initialised. Use `ctx.requireTarget(name())` to get a clear error if missing.
* Keep the state of one run inside the object. There are no global variables. Fortran COMMON blocks and SAVEd
  locals become members (see the kernels).

Errors: throw `simc::FortranStop` (a Fortran STOP reached), `simc::NotPorted` (a supported Fortran feature that is
not there yet), `std::invalid_argument` (bad configuration) or `std::logic_error` (misuse). All are in
`core/Errors.h` or the standard library. `simc++` reports them and exits with status 3.

## 3. Spectrometer (`ISpectrometer`) — the worked example

```cpp
struct SpecInput  { double p_spec, th_spec, delta, x, y, z, dxdz, dydz, m2; bool ms_flag, wcs_flag, decay_flag;
                    double fry, raster_fry, raster_frx; };   // fry = xtar_init (HMS/SHMS); raster_* = simc.f fry/frx (SOS, HRS)
struct SpecResult { bool ok; std::string stop_reason; double x_fp, dx_fp, y_fp, dy_fp;
                    double delta_recon, dxdz_recon, dydz_recon, y_recon, pathlen;
                    std::optional<double> resolution_factor; double m2_final, decay_distance, Mh2_final; };
class ISpectrometer : public IStage {
    virtual SpecResult transport(const SpecInput& in, IRandom& rng) = 0;
    virtual const std::map<std::string, long>& stopCounters() const = 0;
    virtual ReconTarget reconstructLastTrack(double fry);   // optional (target field); default throws NotPorted
};
struct ReconTarget { double delta, dydz, dxdz, y; };       // core/ReconTarget.h
```

The input is the track in the spectrometer TRANSPORT frame (x down, y left, z along the central ray), already
drifted to the plane z = 0 through the target centre: positions in cm, slopes dx/dz and dy/dz, delta in %, the
central momentum in MeV/c and the mass squared in MeV^2. `driver::MonteCarlo` builds it from the event
(simc.f:montecarlo), so a plug-in does not need to know about the target or the beam. Fill `SpecResult`:

* `ok`. If false, set `stop_reason` to the name of the counter that stopped the track.
* The reconstructed target quantities (`*_recon`) and the focal plane (`*_fp`). The driver reads them only if `ok`.
* `resolution_factor`: set it if your detector model defines one (it goes to the ntuple `resfac`). Leave it empty
  otherwise.
* `m2_final`, `Mh2_final`: the mass squared after a possible decay (= `in.m2` without decay). `decay_distance` is in
  cm (0 without decay).
* `stopCounters()`: name → count. It should contain `trials` and `successes`. The counters appear in the
  `.summary.json` (`stops.<name>`) and, for non-Fortran spectrometers, in a generic block of the `.geni`.
* `reconstructLastTrack(fry)`: only for the polarized-target field tracking. It reconstructs the focal-plane track of
  the last `transport()` again with another vertical raster position and returns delta [%], dy/dz, dx/dz and y [cm].

`examples/ideal_box/IdealBoxSpectrometer.cpp` (about 90 lines) has perfect resolution and a rectangular
acceptance in delta, xptar and yptar (JSON `delta_min/max` in %, `xptar_min/max` and `yptar_min/max` in rad,
`path_length` in cm). It draws no random numbers. Run it with:

```bash
simc++ $SIMC_FORTRAN/infiles/eep_h_elastic_rad_A.inp \
       --pipeline examples/ideal_box/hadron_arm.json --ngen 2000 -o out --print-pipeline
```

`examples/ideal_box/both_arms.json` uses it for both arms, with different boxes. Two arms with the same type
**and** the same config share one object (one Fortran COMMON block of counters, as HMS used for both arms).
Different configs give two objects, reported as `ideal_box_hadron` and `ideal_box_electron`.

Test: `examples/ideal_box/test_ideal_box.cpp` (CTest `example_ideal_box_{hadron_arm,both_arms}`, label
`examples`) runs the full driver and checks the pipeline resolution, the counters (trials = successes + cuts),
perfect resolution (RECON = SP − offset, bitwise) inside the box, and the output files. `example_ideal_box_cli`
does the same through `simc++ --pipeline`.

Notes:

* The arm **codes** of the input (`electron_arm`, `hadron_arm`) still select the default plug-in (through the single
  table `core/SpectrometerId.h`, D-032: 1 → `hms`, 2 → `sos`, 3 → `hrsr`, 4 → `hrsl`, 5 → `shms`, 7/8 → `calo`; 6 is rejected at input). They also select the Fortran target-window materials in `hallc_cryo` (trip_thru_target) and the
  Fortran `.geni` blocks. A plug-in replaces the single-arm Monte Carlo only.
* To reuse the HMS/SHMS optics in a new spectrometer, use the COSY engine `optics::CosyEngine`
  (`include/simc/optics/`; transp, project, recon with the Fortran map files).

## 4. Reaction (`IReaction`)

```cpp
class IReaction : public IStage {
    virtual bool generate(MainEvent& main, Event& vertex, Event& orig, IRandom& rng) = 0;   // event.f:generate
    virtual bool completeEv(MainEvent& main, Event& vertex, IRandom& rng) = 0;             // complete_ev
    virtual bool completeRecon(Event& recon) = 0;                                          // complete_recon_ev
    virtual bool completeMain(bool force_sigcc, MainEvent& main, const Event& vertex,      // complete_main
                              const Event& vertex0, const Event& recon) = 0;
    virtual double genVolume() const = 0;                                                  // simc.f:383-396
    virtual void beginTry(long ntried) {}                                                  // optional (messages)
};
```

* `generate` runs after `IBeam::generate` has set the vertex position and `vertex.Ein`. It generates the reaction
  variables, completes the vertex (`completeEv`), and then either radiates through
  `ctx.radiator->radiate(main, vertex, orig, rng, completeEvFn)` or copies `orig = vertex`. Keep the radiator and
  target pointers from `init(ctx)`.
* `completeEv` must compute the target traversal of the outgoing particles with `ctx.target->tripThruTarget(...)`
  (`main.target.Eloss[1..2]` and `main.target.radiationLengths[1..2]`) and call `radiator->initEvent(main, vertex)` at the end, like event.f:1045.
* `completeMain` (task P8.2, D-030) owns the event weight: set `main.weights.SF_weight` (the reaction's spectral function, 1 if
  none), return false if the event cannot contribute (unless `force_sigcc`, the central event), and assemble
  `main.weights.sigcc`, `main.weights.sigcc_recon` and `main.weights.weight` with the run's physics model `ctx.physics`. The kernel
  `reactions::assembleWeight(force_sigcc, main, vertex, vertex0, recon, model, MainContext::FromSetup(setup))` does the
  Fortran part after the SF weight (cross section, Coulomb focusing factor, weight).
* `genVolume()` is the generated phase-space volume used in the normalisation.
* Select it with `"reaction": "my_reaction"`. The default comes from the run flags (`hydrogen_elastic`,
  `phase_space`, `nuclear_elastic`, `deuterium_eep`, `nucleus_eep`, `pion_production`, `kaon_production`, `delta_production`,
  `sidis_production`, `rho_production`).
* Optional hooks: `beginTry(ntried)` (messages), `prepareCentral(main0, vertex0)` (called by calculate_central before
  the central complete_main: set the main0 quantities your cross section reads) and `finalTargetState(targ)` (target
  COMMON values your reaction changed during the run, for the report).

Every reaction comes with a physics note written from `docs/physics/latex/template_reaction.tex`
([docs/physics/README.md](../../../physics/README.md)): the formulas it evaluates, each citing its C++ function, its
selection and JSON keys, inputs, tree columns and validation. The notes of the built-in reactions are in
`docs/physics/pdf/` (bound as the *SIMC++ Physics Reference*) with copies in the plug-in folders.

The (e,e'p) plug-ins share `reactions::EepReactionBase` (complete_ev, complete_recon_ev, complete_main, genvol of
event.f/simc.f); a new (e,e'p)-like reaction can derive from it and implement `generate()` and `spectralWeight()`.
`assembleWeight` serves the (e,e'p) family; the other reactions assemble their own weight. The exclusive pion reaction `pion_production` (P9.2, `include/simc/reactions/PionProduction.h`)
also derives from `EepReactionBase` (it reuses complete_recon_ev and genvol) and overrides `generate`, `completeEv` and
`completeMain`: an example of a reaction with its own kinematics, Fermi motion (`MainEvent::fermi`), extra random
numbers (Delta mass, pi0 decay) and its own weight assembly. Its JSON keys: `data_dir` (delta_relativistic_bw.inp),
`verbose`.

The kaon reaction `kaon_production` (P10.2, `include/simc/reactions/KaonProduction.h`) is the same event.f code with the
kaon flags (`PionProduction(name, kaon = true)`) and its own `completeMain` (peeK, tgtweight, survival probability).

The Delta-region reaction `delta_production` (P11.1, `include/simc/reactions/DeltaProduction.h`) is the same event.f code
with the delta flags (the proton is the detected hadron, one extra grnd for the choice between the two roots of the
proton-energy quadratic) and its own `completeMain` (peedelta, tgtweight 1). Its physics model `delta`
(`include/simc/physics/delta/DeltaModel.h`) reproduces physics_delta.f:peedelta, which contains no cross section
(D-048 F4): a real Delta cross-section model would be a new `IPhysicsModel` selected with `"physics": "my_delta_model"`.

The semi-inclusive reaction `sidis_production` (P12.2, `include/simc/reactions/SidisProduction.h`) shares the PionProduction
plumbing but has its own generate (the hadron energy is generated, not solved for), complete_ev (two-pion threshold, z,
p_T²) and completeMain (the run's model, `sidis` = peepiX; the survival weight for kaons without decay). A different SIDIS
cross section (other PDFs or fragmentation functions) is a new `IPhysicsModel` selected with `"physics": "my_sidis_model"`.

The exclusive-rho reaction `rho_production` (P13.2, `include/simc/reactions/RhoProduction.h`) generates the rho in 4π in the
photon-nucleon CM (`rho::generateRho`), decays it into the detected pion before the spectrometers (`rho::rhoDecay`) and
changes the hadron mass per try (`MainEvent::hadronMass`, which the radiator and the montecarlo read); its weight uses the run's
model (`rho` = peerho) and tgtweight Z+N.

Templates: `include/simc/reactions/HydrogenElastic.h`, `include/simc/reactions/NuclearEep.h`,
`include/simc/reactions/PionProduction.h`, `include/simc/reactions/KaonProduction.h`,
`include/simc/reactions/DeltaProduction.h`, `include/simc/reactions/SidisProduction.h`.

### Spectral function (`ISpectralFunction`, component of the D/A(e,e'p) reactions)

```cpp
class ISpectralFunction : public IStage {
    virtual double weight(const Event& vertex) = 0;   // main%SF_weight at the vertex (Em, Pm)
    virtual std::string file() const = 0;
};
```

Built in: `theory` (init.f theory files h2/c12/fe56/au197.theory, read by the set-up) and `benhar` (Benhar tables
benharsf_*.dat, use_benhar_sf). Choose it in the reaction's JSON:

```json
{"pipeline": {"reaction": {"type": "nucleus_eep",
                           "spectral_function": {"type": "benhar", "file": "benharsf_4.dat", "transparency": 0.36}}}}
```

The files are looked up in `--data-dir` (default `data/spectral`, byte-identical copies of the Fortran files). Without
a `file` the Fortran choice for the target A is used; for an A without its own file (He-3, He-4, Ca-40, ...) that is
the C-12 file, and SIMC++ prints a warning (D-033 F1). A new spectral-function plug-in registers with
`SIMC_REGISTER(simc::ISpectralFunction, "name", Class)` and is selected with `"spectral_function": {"type": "name"}`;
it receives the set-up (target, flags, `RunSetup::sf`) in `init(ctx)`.

## 5. Physics model (`IPhysicsModel`)

```cpp
class IPhysicsModel : public IStage {
    virtual double sigcc(const Event& vertex, const MainEvent& main) = 0;       // main%sigcc
    virtual double sigccRecon(const Event& recon, const MainEvent& main) = 0;   // main%sigcc_recon
    virtual void beginEvent(long nevent) {}                                     // optional (messages)
};
```

A cross-section model takes the completed vertex (MeV, rad) and returns the cross section in the units of the
Fortran routine it replaces (for H(e,e'p): those of physics_proton.f:sigep). Section 5 of the reaction's physics note
(`docs/physics/pdf/`) states what the reaction requires from a model (the vertex quantities read and the units); a new
model is documented in a physics note as well (`docs/physics/latex/template_reaction.tex`). Select it with `"physics": "name"`.
Minimal, compiled and tested example: `examples/dev_manual/FlatModel.cpp` (IPhysicsModel `example_flat`, a constant
cross section; CTest `example_dev_manual_plugins`; quoted in the developer manual, chapter 4):
`{"pipeline": {"physics": {"type": "example_flat", "value": 2.5}}}`. Templates: `src/physics/proton/ProtonModels.cpp`;
`src/physics/pion/PionModel.cpp`, `src/physics/kaon/KaonModel.cpp`, `src/physics/sidis/SidisModel.cpp` and `src/physics/rho/RhoModel.cpp` (models that also
write `main` through `sigccMain` and read data tables, JSON key `data_dir`; `sidis` also refuses unsupported input
combinations in `init()`, `sidis::checkSupported`).

## 6. Target (`ITarget`)

```cpp
class ITarget : public IStage, public ITargetLossProvider {
    virtual double generateZ(IRandom& rng) = 0;                                 // vertex z (cm)
    virtual Traversal tripThruTarget(Arm arm, double zpos, double energy, double theta, double mass,
                                     LossMode mode, IRandom& rng) = 0;          // {eloss MeV, radlen}
    virtual ScatteringAngles multipleScattering(double p, double beta, double teff, IRandom& rng) = 0;
    // ITargetLossProvider: the start-up losses of the set-up
    virtual void targetInit(const TargetInitArgs&, TargetInfo&, std::vector<std::string>& messages) = 0;
    virtual void extremeLosses(const ExtremeTripArgs&, TargetInfo&) = 0;
};
```

A target model provides the per-event traversals and the **start-up** quantities that the set-up uses for the
limits and the `.hist` (init.f:target_init: radiation length, average losses, Coulomb energy;
extreme_trip_thru_target: min/max losses and the maximum multiple-scattering angles). `SimcRun` creates a
dedicated instance of the pipeline's target for the set-up, so `targetInit`/`extremeLosses` get everything through
their arguments and must not rely on `configure()`. Select it with `"target": "name"`. Template:
`material::HallCCryoTarget` (`hallc_cryo`).

## 7. Output sink (`IOutputSink`)

```cpp
class IOutputSink : public IStage {
    virtual void beginRun(const RunSetup& setup) = 0;
    virtual void fill(const MainEvent& main, const Event& vertex, const Event& orig, const Event& recon,
                      bool success) = 0;     // every try; success = the event contributes
    virtual void endRun(const RunSummary& summary) = 0;
};
```

`fill` sees every try, including failed ones (the Fortran fills its `geni` histograms with them). Use `success`
to select the contributing events and `main.weights.weight` as their weight. A sink that needs the complete driver report
(central event, limits, resolutions) can also implement `driver::IReportSink::writeReport(setup, report)`
(`include/simc/driver/ReportSink.h`). The pipeline key `sinks` **replaces** the default list:

```json
{"pipeline": {"sinks": ["root_tree", "run_summary", {"type": "my_sink", "file": "out.csv"}]}}
```

Templates: `src/output/RunSummarySink.cpp` (simplest), `src/output/RootTreeSink.cpp`; a compiled and tested sink with
`IParallelSink`: `examples/dev_manual/CountSink.cpp` (`example_count`). A sink created in code
(tests, a user program) can be added with `SimcRun::addSink(std::make_unique<MySink>())`, no registration needed.

**Threads (P15.4).** With `--threads N > 1` every worker thread fills its own sinks. A sink takes part by also
implementing `IParallelSink` (`include/simc/stages/IParallelSink.h`): `makeWorkerSink(k, n)` returns a new, configured
sink of the same kind for worker k (it gets `beginRun` and `fill`, never `endRun`; return `nullptr` if `fill` does
nothing), and `mergeWorkerSink(w)` adds a worker's content to the run's sink (called in the worker order 0..n-1 after
all workers have finished, before `endRun`). A worker sink must keep its state to itself (no shared files, no globals)
and sees only the `fill` arguments. A sink without `IParallelSink` makes `--threads N > 1` stop with a clear message;
the one-thread run does not need it. Examples: `RootTreeSink` (worker temporary file, entries appended in order),
`GenHistSink`, `driver::FortranHistSink` (histograms summed), `RunSummarySink` (`nullptr`: works at `endRun` only).

## 8. Other stages

`IBeam` (`standard`: beam spread, raster, vertex z; template `StandardBeam`), `IRadiator` (`simc_rad`; it must also
report `currentValues()`, `photonEnergies()` and `hadronRadiates()` if the driver should report them, the
defaults are zero/false), `IMaterialModel` (`simc_material`, used inside `hallc_cryo` via its `"material"` key) and
`IRandom` (`mt64`, `ranlux`). They follow the same three steps.

## 9. Checklist for a new plug-in

* [ ] One class, one `SIMC_REGISTER` line, in an OBJECT library linked by `simc++` and your tests.
* [ ] Internal units (`core/Units.h`). Convert input units in `configure`/`init` only.
* [ ] No globals. Run state lives in the object, collaborators come from the `StageContext`. (With `--threads N` every
      worker builds its own instance of every stage: a `static` mutable cache would be shared between threads.)
* [ ] If it ports a Fortran routine: cite it (`// Fortran: file.f:routine (l.a-b)`), keep the operation order, put
      the Fortran-mirror structures in a `kernel/` header of its module, and add an L1 test against a Fortran
      reference table.
* [ ] A CTest that runs the driver with the plug-in selected through the JSON (see `examples/ideal_box`).
* [ ] A new reaction or physics model: a physics note from `docs/physics/latex/template_reaction.tex`, listed in
      `docs/physics/latex/notes.json` with its plug-in folders as copy folders, a `README.md` in each folder, and
      `cmake --build <build> --target physics_pdf` run before the commit (CTests `docs_physics_*`;
      [docs/physics/README.md](../../../physics/README.md)).
