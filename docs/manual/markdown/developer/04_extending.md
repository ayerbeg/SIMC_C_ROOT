# 4. Extending SIMC++

The mechanics of every stage interface (signatures, configuration keys, the in-tree and out-of-tree build) are in
[EXTENDING.md](../reference/EXTENDING.md). This chapter says first what can be a plug-in today. It then gives the
step-by-step recipes, with code that is compiled and tested: `examples/dev_manual/` (CTest
`example_dev_manual_plugins`), `examples/ideal_box/` (`example_ideal_box_*`) and `examples/out_of_tree_plugin/`
(`package_out_of_tree_plugin`).

## 4.1 What can be a plug-in today

Every stage of the event chain is a C++ interface, and every built-in stage is a plug-in that registers a name. A new
class of the same interface, registered under another name and selected in the `pipeline` section of the input,
replaces it for one run without any change to the driver. How far this goes depends on the stage:

| stage | interface | a new plug-in today | template to copy |
|---|---|---|---|
| random numbers | `IRandom` | yes; `--threads N` needs `mt64` | src/core/random/Mt64Random.cpp |
| target | `ITarget` | yes; the window materials still follow the arm numbers of the input | src/material/HallCCryoTarget.cpp |
| material (energy loss, multiple scattering) | `IMaterialModel` | yes, chosen with `"materials": {"model": "<name>"}`; the compat mode needs the built-in model | src/material/SimcMaterial.cpp |
| beam | `IBeam` | yes | src/reactions/StandardBeam.cpp |
| cross-section model | `IPhysicsModel` | yes, for an existing reaction; it returns the units that reaction expects | examples/dev_manual/FlatModel.cpp (§4.3) |
| spectral function | `ISpectralFunction` | yes, chosen with `pipeline.reaction.spectral_function` | src/physics/nuclear/SpectralFunctions.cpp |
| radiative corrections | `IRadiator` | yes | src/radiation/SimcRadiator.cpp |
| spectrometer arm | `ISpectrometer` | yes, for either arm; limits below | examples/ideal_box/IdealBoxSpectrometer.cpp (in tree), examples/out_of_tree_plugin/ToyWindowSpectrometer.cpp (out of tree) (§4.5) |
| output | `IOutputSink` | yes | examples/dev_manual/CountSink.cpp (§4.4) |
| reaction | `IReaction` | partly; limits below | no example; the smallest built-in reaction is src/reactions/HydrogenElastic.cpp (§4.6) |

**Spectrometers.** A new spectrometer replaces the single-arm Monte Carlo of one arm: the transport from the target to
the detectors, the apertures and the reconstruction. The input must still give a known spectrometer number for that arm
(`hadron_arm`, `electron_arm`), because the number also chooses the target windows on the way out, the default
plug-in and the `.geni` block. The counters of a new spectrometer go to a generic `.geni` block and to the summary
JSON.

**Reactions.** A new reaction class can be registered and selected (`"pipeline": {"reaction": "my_reaction"}`), and it
owns its event generation, its vertex completion and its weight. Everything else of the run still comes from the
`doing_*` flags of the input, which choose one of the built-in reaction families: the particle masses, the generation
limits and slops, the spectral function or theory files, the radiation tails, the tree columns and the report titles.
A new reaction therefore runs inside the set-up of an existing family. A reaction that needs its own input block, its
own masses or limits, or its own tree columns must today also edit the set-up (src/setup/SetupReaction.cpp,
SetupLimits.cpp), the tree layout (src/output/NtupleLayout.cpp), the radiation set-up and the report code.

**Planned, not done.** Three steps would make reactions full plug-ins: (1) the reaction declares its inputs, masses,
generation limits and tree columns, and the `doing_*` flags remain only an input and report format that selects the
built-in reactions; (2) the reactions are built from shared kinematic pieces (two-body final state, deuteron recoil,
meson final state) instead of deriving from each other; (3) a generator creates the directory of a new reaction with
its registration, CMake file, tests, example input and physics note, together with checks (numerical against analytic
jacobian, four-momentum conservation, generation volume). The first two are planned changes of the code that have not
started; the third is a proposal. None of them has a date. Until then, the recipe of §4.6 applies.

**Loading.** Plug-ins are linked, not loaded at run time: an out-of-tree plug-in needs its own executable, which
links the installed package (§4.7). There is no `--plugin lib.so` option.

## 4.2 The three steps (every plug-in)

1. Implement one interface from `include/simc/stages/` (§3.5 of chapter 3 gives the contracts).
2. Register it under a name in its `.cpp`: `SIMC_REGISTER(simc::<Interface>, "<name>", <Class>)`, and compile it into an
   **OBJECT** library that the executable links directly (chapter 2 §2.3).
3. Select it in the JSON `pipeline` of a run (or a file given to `simc++ --pipeline FILE`). A stage is `"name"` or
   `{"type": "name", <config keys>}`; the keys reach `configure()`.

Where to put the code:

* **in tree** (a new built-in stage): `src/<module>/` with its own `CMakeLists.txt` (OBJECT library), added with
  `add_subdirectory` in the top-level CMakeLists.txt and appended to `SIMC_DRIVER_LIBS` in src/driver/CMakeLists.txt; the
  public header in `include/simc/<module>/`, private kernel state in `include/simc/<module>/kernel/`; then add the header
  to the reference table of chapter 3 §3.10 (the `docs_dev_manual` test checks it).
* **examples**: an OBJECT library in examples/CMakeLists.txt; append it to `SIMC_EXAMPLE_PLUGINS` to make it available in
  `simc++` (like `ideal_box`), or link it only into its test (like `dev_manual`).
* **out of tree**: compile the plug-in source into your own executable that links `SIMC::simc` from the installed
  package and calls `simc::driver::CommandLineMain` (§4.7).

## 4.3 A new physics model (`IPhysicsModel`)

The model receives the completed vertex and returns the cross section in the units the reaction expects
(for H(e,e'p): those of the `sigep` model). Complete example:

<!-- from: examples/dev_manual/FlatModel.cpp -->
```cpp
class FlatModel : public simc::IPhysicsModel {
public:
    std::string name() const override { return "example_flat"; }
    void configure(const simc::Json& config, const simc::RunSetup&) override {
        if (config.is_object()) value_ = config.value("value", value_);
    }
    void init(const simc::StageContext&) override {}
    double sigcc(const simc::Event&, const simc::MainEvent&) override { return value_; }
    double sigccRecon(const simc::Event&, const simc::MainEvent&) override { return value_; }

private:
    double value_{1.0};
};

}  // namespace mylab

SIMC_REGISTER(simc::IPhysicsModel, "example_flat", mylab::FlatModel)
```

Select it with `{"pipeline": {"physics": {"type": "example_flat", "value": 2.5}}}`. The test runs H(e,e'p) with it and
checks that every success has `sigcc = 2.5`. A model that must also write event fields (CM angles, jacobians,
`output.sigcm`, as the `pion` model does) overrides `sigccMain(vertex, main&)`; the reactions call that one. Models
that read tables take a `data_dir` key and default to `simc::DataDir("<sub>")`, and read the tables in `init()` (a missing
file is a start-up error). Templates: src/physics/proton/ProtonModels.cpp, src/physics/pion/PionModel.cpp.

Put the numerical part in a kernel function (`double peeX(const Event&, MainEvent&, const XConfig&)`) with a config
struct for the run constants (and one named bool per correction if the model corrects a Fortran bug, copied in `init()`
from `RunSetup::corrections`, chapter 3 §3.8), and test it on fixed inputs. A
model ported from the Fortran also needs a reference table (see the
[translation report](../../../translation/markdown/02_validation.md#27-adding-a-new-fortran-reference-end-to-end)).

**Physics note.** A new physics model comes with a physics note: a LaTeX note written from
[docs/physics/latex/template_reaction.tex](../../../physics/latex/template_reaction.tex) (nine sections; section 5 gives
every formula of the model, each display citing the C++ function and, for a ported model, the Fortran lines), added to
`docs/physics/latex/notes.json` with the model's folder as copy folder, plus a `README.md` in that folder. The target
`physics_pdf` builds it, copies it into the folder and binds it into the *SIMC++ Physics Reference*; the CTests
`docs_physics_*` check it ([docs/physics/README.md](../../../physics/README.md)).

## 4.4 A new output sink (`IOutputSink`, `IParallelSink`)

`fill` sees **every** try (use `success` to select contributing events, `main.weights.weight` as their weight); `endRun` gets
the `RunSummary`. To work with `--threads N`, also implement `IParallelSink`: `makeWorkerSink` returns a new, configured
sink (it gets `beginRun` and `fill`, never `endRun`; return `nullptr` if `fill` does nothing) and `mergeWorkerSink` adds a
worker's content, called in the worker order 0..N−1 before `endRun`:

<!-- from: examples/dev_manual/CountSink.cpp -->
```cpp
    void fill(const simc::MainEvent& main, const simc::Event&, const simc::Event&, const simc::Event&,
              bool success) override {
        ++tries_;
        if (success) {
            ++successes_;
            sumWeight_ += main.weights.weight;
        }
    }
    void endRun(const simc::RunSummary& summary) override {
        std::ofstream f(file_);
        if (!f) throw std::runtime_error("example_count: cannot write " + file_);
        f << "tries " << tries_ << "\nsuccesses " << successes_ << "\nsum_weight " << sumWeight_ << "\nntried "
          << summary.ntried << "\n";
    }

    // --threads N: a fresh sink per worker (fill only), merged in the worker order 0..N-1 before endRun().
    std::unique_ptr<simc::IOutputSink> makeWorkerSink(int, int) const override {
        auto w = std::make_unique<CountSink>();
        w->file_ = file_;   // configured like this one; a worker sink never writes (no endRun)
        return w;
    }
    void mergeWorkerSink(simc::IOutputSink& sink) override {
        const auto& w = dynamic_cast<const CountSink&>(sink);
        tries_ += w.tries_;
        successes_ += w.successes_;
        sumWeight_ += w.sumWeight_;
    }
```

The pipeline key `sinks` **replaces** the default list, so name the defaults you still want:
`{"pipeline": {"sinks": ["run_summary", "example_count"], "threads": 2}}`. The test checks that the one-thread counts equal
the run totals and that the two-thread merged counts equal `ngen` and the merged `ntried`. A sink created in code is added
with `SimcRun::addSink(std::make_unique<MySink>())` (no registration). A sink that needs the full report (central event,
limits) also implements `driver::IReportSink::writeReport`. Templates: src/output/RunSummarySink.cpp (simplest),
RootTreeSink.cpp (worker temporary files), GenHistSink.cpp (histograms summed).

### 4.4.1 A new column of the tree `h10`

The sink `root_tree` writes the layout of the run (`NtupleColumnsFor(setup)`, output/NtupleLayout.h). A layout is an
ordered `std::vector<NtupleColumn>`, and each entry is one whole column: the tag (the branch name), the C++ source and
the units (for the documentation and the summary), the Fortran line, and the fill function that computes the value of
the column for one event. The position in the vector is the column number; no code addresses a column by index.

<!-- from: src/output/NtupleLayout.cpp -->
```cpp
{"thetapq", "recon.theta_pq", "rad", "results_write.f:198", [](const View& v) { return v.recon.theta_pq; }},
```

`View` is `NtupleEventView`: the run set-up and the four event records `main`, `vertex`, `orig`, `recon`, as
`IOutputSink::fill` receives them. To add a column:

1. Add the entry to the block that holds it, at the place where the column goes: `NtupleCommonColumns()` (columns 1-40,
   every reaction), `EepBlockColumns()` (the (e,e'p) family), `UpstreamMesonColumns()` (pion, kaon, Delta, SIDIS, rho;
   the reaction-specific columns are added there under the reaction's flag), `PhotonColumns()` or
   `TargetFieldNtupleColumns()`. The columns after it move by one; nothing else changes.
2. The fill function returns the value in double precision; the tree stores it as `Float_t`. Return `std::nullopt` when
   the column is not written for this event: the row then keeps its previous value. The Fortran row is a static array,
   and only the arm columns 1-24 use this (unknown electron arm). The function only reads its arguments. It keeps no
   state, because the tables are shared by the worker threads of `--threads N`.
3. A new column changes the tree. Update the column table of
   [OUTPUT_FORMAT.md](../reference/OUTPUT_FORMAT.md) §1u, the column counts in the user manual chapter 7, the
   regression baselines (the tree identity tests compare every branch), and add a row of type `output` to the history
   table. An arm column also needs its analyzer-style name in output/HcanaNames.cpp.

`FillNtupleColumns(cols, view, row)` fills one row from any layout; `NtupleCommonColumns()` is the block that every
layout starts with. The layout is chosen today from the `doing_*` flags (`UpstreamNtupleColumns`). The plan (§4.1) is
that a reaction declares its own block as such a vector, appended to `NtupleCommonColumns()`.

## 4.5 A new spectrometer (`ISpectrometer`)

The input is the track in the TRANSPORT frame at z = 0 (cm, slopes, delta %, central momentum MeV/c, mass² MeV²);
return `SpecResult` with `ok`/`stop_reason`, the reconstructed target quantities, the focal plane, the path length,
optionally `resolution_factor`, and `m2_final`/`Mh2_final` (= `in.m2` without decay). `stopCounters()` must contain
`trials` and `successes`. The minimal out-of-tree example:

<!-- from: examples/out_of_tree_plugin/ToyWindowSpectrometer.cpp -->
```cpp
    simc::SpecResult transport(const simc::SpecInput& in, simc::IRandom&) override {
        simc::SpecResult r;
        r.m2_final = in.m2;
        r.Mh2_final = in.m2;
        ++counts_["trials"];
        if (std::fabs(in.delta) > deltaMax_) {
            ++counts_["delta"];
            r.stop_reason = "delta";
            return r;
        }
        ++counts_["successes"];
        r.ok = true;
        r.delta_recon = in.delta;
        r.dxdz_recon = in.dxdz;
        r.dydz_recon = in.dydz;
        r.y_recon = in.y;
        r.x_fp = in.x;
        r.dx_fp = in.dxdz;
        r.y_fp = in.y;
        r.dy_fp = in.dydz;
        r.resolution_factor = 1.0;
        return r;
    }
```

Select it per arm: `{"pipeline": {"spectrometers": {"hadron": {"type": "toy_window", "delta_max": 8.0}}}}`. Arms with the
same type and the same config share one object (one counter block). The arm *codes* of the input still select the
default plug-in, the target-window materials in `hallc_cryo` and the built-in `.geni` blocks; a plug-in replaces the
single-arm Monte Carlo only, and its counters appear in a generic `.geni` block and in the summary JSON. For real optics
reuse `optics::CosyEngine` (COSY maps, `transp`, `project`, `recon` returning a `ReconTarget`); put the kernel state
(track, counters) in `include/simc/spectrometers/<name>/kernel/` behind a pimpl, as `HmsSpectrometer` does: an input
struct and a result struct for the routine, an `enum class StopCode` with the counter slots, and a
`spectrometers::StopCounterBlock` for the counters (chapter 3 §3.6). A spectrometer ported from the Fortran
also needs reference ray tables and a full-run identity test (translation report). For the target-field tracking
implement `reconstructLastTrack(fry)`, which returns a `ReconTarget`.

**Adding an aperture to an arm.** The apertures between the target and the hut are rows of the arm's table
(`<arm>/kernel/<Arm>ApertureSteps.h`, chapter 3 §3.6.4). To add one:

1. Put its numbers in the arm's geometry header (`<Arm>Geometry.h`), as the Fortran writes them. The unit test
   `lint_geometry` rejects a geometry number typed elsewhere.
2. Choose the shape. The generic predicates are in `optics/ApertureChain.h`: half gaps in x and y, octagon, circle
   (radius or squared radius), circle tested on the radius, off-centre circle, rectangle. A new shape is a function
   `bool outsideX(const Aperture& ap, double x, double y)` next to the table, which returns true when the point is
   outside. It holds the Fortran expression unchanged: the same comparisons, the same order of the x and y tests.
3. Insert the row at the place of the Fortran block, with a comment `// Fortran: <file> (l.a-b)`. Give the move, the
   plane (with the rotation angle and offset of the Fortran), the aperture and the stop code. A test that the Fortran
   makes in the same plane as the previous one is a further row with no move.
4. Use the counter the Fortran increments. A new counter is a new slot of the arm's `StopCode`. It changes the `.geni`
   lines and the columns of the reference tables, so it needs new references.
5. Run the L1 kernel tests and the identity tests. An aperture changes the acceptance, so a new aperture needs a
   Fortran reference that has it.

## 4.6 A new reaction (`IReaction`)

A reaction is the largest plug-in: it owns the generation, the vertex completion and the weight. Steps:

1. **Choose a base.** An (e,e'p)-like reaction derives from `reactions::EepReactionBase` and implements `generate()` and
   `spectralWeight()`; `completeEv`, `completeRecon`, `completeMain` and `genVolume` are shared by the family.
   The structure, from `include/simc/reactions/HydrogenElastic.h`:

   <!-- from: include/simc/reactions/HydrogenElastic.h -->
   ```cpp
   class HydrogenElastic : public EepReactionBase {
   public:
       /// @param name registry name ("hydrogen_elastic" or "phase_space").
       explicit HydrogenElastic(std::string name = "hydrogen_elastic");

       void init(const StageContext& ctx) override;
       bool generate(MainEvent& main, Event& vertex, Event& orig, IRandom& rng) override;
       double spectralWeight(const Event& vertex) override;
   };
   ```

   A reaction with its own kinematics derives from `IReaction` directly or from `PionProduction` (its own `completeEv`
   and `completeMain`), like the kaon, Delta and SIDIS reactions; rho is the example of a reaction that changes the hadron
   mass per try (`MainEvent::hadronMass`).
2. **`init(ctx)`**: refuse set-ups it cannot handle (check `ctx.setup.flags`, throw `std::invalid_argument` or
   `NotPorted`), keep `ctx.target`, `ctx.radiator`, `ctx.physics` (`requireTarget(name())` ...).
3. **`generate`** (called after `IBeam::generate`): set `main.weights.gen_weight`, draw the generated variables from the
   generation limits in `RunSetup::gen` (every draw through `rng`, in a fixed order), call `completeEv`, then
   `radiator->radiate(main, vertex, orig, rng, completeEvFn)` when `using_rad`, else `orig = vertex`.
4. **`completeEv`**: the vertex kinematics, `target->tripThruTarget` for arms 2 and 3 (`main.target.Eloss` and `main.target.radiationLengths`), and
   finally `radiator->initEvent(main, vertex)`.
5. **`completeRecon`**: the reconstructed kinematics from the spectrometer quantities in `recon`.
6. **`completeMain`**: `main.weights.SF_weight`, then `sigcc`/`sigcc_recon`/`weight` with the model (for the (e,e'p) family
   `reactions::assembleWeight(force_sigcc, main, vertex, vertex0, recon, model, MainContext::FromSetup(setup))`); return
   false when the event cannot contribute unless `force_sigcc` (the central event).
7. **`genVolume`**: the generated phase-space volume.
8. Optional: `prepareCentral`, `finalTargetState`, `beginTry`.
9. **Register and select.** Register the class with `SIMC_REGISTER(IReaction, "my_reaction", MyReaction)` and select
   it with `{"pipeline": {"reaction": "my_reaction", "physics": "my_model"}}`. `PipelineConfig::Defaults` picks the
   built-in reactions from the `doing_*` flags. A new reaction is selected through the JSON, or you add its flag rule to
   `Defaults` in src/driver/Pipeline.cpp. The tree layout follows the reaction flags (output/NtupleLayout.h), so a
   reaction with new columns needs a layout there (§4.1, §4.4.1).
10. **Tests**: a run through the driver (like `example_dev_manual_plugins`), tests of the kernels on fixed inputs (with a
    `ScriptedRandom`), a regression baseline in both modes (`tests/regression`) and a statistical comparison with
    `simc_compare`. A reaction ported from the Fortran needs the reference tests of the translation report.
11. **Physics note**: write the reaction's note from
    [docs/physics/latex/template_reaction.tex](../../../physics/latex/template_reaction.tex) (the reaction in SIMC++,
    kinematics and generation, event completion, jacobians, cross-section model, radiation, inputs and outputs,
    validation, Fortran origin), list it in `docs/physics/latex/notes.json` with its plug-in folders
    (`src/reactions/<r>/`, `src/physics/<r>/`) as copy folders, give each folder a `README.md`, and run
    `cmake --build <build> --target physics_pdf` ([docs/physics/README.md](../../../physics/README.md)).

## 4.7 Out of tree

<!-- from: examples/out_of_tree_plugin/CMakeLists.txt -->
```cmake
find_package(SIMC 2.0 REQUIRED)

add_executable(my_simc main.cpp ToyWindowSpectrometer.cpp)
target_link_libraries(my_simc PRIVATE SIMC::simc)
```

<!-- from: examples/out_of_tree_plugin/main.cpp -->
```cpp
#include "simc/driver/CommandLine.h"

int main(int argc, char** argv) { return simc::driver::CommandLineMain(argc, argv); }
```

`cmake -S my_plugin -B build -DCMAKE_PREFIX_PATH="<prefix>;<ROOT install>"`, then `build/my_simc run.inp --pipeline
toy_window.json -o out`. The installed data are found without `--data-dir` (chapter 2 §2.7). Only the installed public
headers are available (no `kernel/` headers). Plug-ins are linked, not loaded at run time (no dlopen).

## 4.8 Rules: state and thread safety

* **No global or static mutable state.** Values kept between calls become members of the object; caches
  are members too. With `--threads N` every worker builds its own instance of every stage, so a `static` cache would be
  shared between threads (a data race) and between runs. The only process-wide mutable state is the Registry (filled at
  static initialisation, read-only afterwards) and the column lists of `NtupleLayout` (under a mutex; their fill
  functions keep no state).
* A stage takes its collaborators from the `StageContext` and never casts them to concrete classes.
* All random numbers come from the `IRandom` passed to the call, never from another generator.
* A worker sink sees only the `fill` arguments; it must not write the run's files or use the master's collaborators.
* Internal units everywhere; convert input units in `configure`/`init` only.
* Honour `"verbose": false` (`--quiet`) for messages; write messages to the log stream the driver gives, not to stderr.
* ROOT objects: each worker owns its `TFile`/`TTree`/`TH1` (`SetDirectory(nullptr)`); call
  `ROOT::EnableThreadSafety()` in `makeWorkerSink`.

## 4.9 Interface changes for plug-in authors

The public interfaces changed after the release `v2.1-fortran59ccdf6`. A plug-in written for that release compiles
against the current code only after these changes. The random draws and the numbers are the same; only the way the
values travel changed. The history table of the user manual has one row for them.

| function | in `v2.1-fortran59ccdf6` | now |
|---|---|---|
| `ISpectrometer::reconstructLastTrack` | `void reconstructLastTrack(double fry, double& delta, double& dydz, double& dxdz, double& y)` | `ReconTarget reconstructLastTrack(double fry)` |
| `IMaterialModel::musc` | `void musc(double m2, double p, double rad_len, double& dth, double& dph, IRandom& rng)` | `MuscAngles musc(double m2, double p, double rad_len, MuscAngles s, IRandom& rng)` |
| `IMaterialModel::muscExt` | `void muscExt(double m2, double p, double rad_len, double x_len, double& dph, double& dth, double& y, double& x, IRandom& rng)` | `MuscExtRay muscExt(double m2, double p, double rad_len, double x_len, MuscExtRay s, IRandom& rng)` |
| `IMaterialModel::targetMusc` | (absent) | `void targetMusc(double p, double beta, double teff, double dangles[2], IRandom& rng)`, pure virtual |
| `IMaterialModel::extremeTargetMusc` | (absent) | `void extremeTargetMusc(double p, double beta, double teff, double& dangle, double& nsig) const`, pure virtual |
| `optics::TargetField::trackFromTgt` | `void trackFromTgt(double& x, double& y, double& z, double& dx, double& dy, double mom, double mass, int spect, bool& ok)` | `TgtTrackResult trackFromTgt(const TgtTrack& vertex, double mom, double mass, int spect)` |
| `optics::TargetField::trackToTgt` | `void trackToTgt(double& delta, double& y, double& dx, double& dy, double frx, double fry, double& mom, double mass, double ctheta, double stheta, int spect, bool& ok, int arm, const ReconFn& recon, int* n_recon = nullptr)` | `TgtReconResult trackToTgt(const ReconTarget& start, double frx, double fry, double mom, double mass, double ctheta, double stheta, int spect, bool ok, int arm, const ReconFn& recon)` |
| `optics::TargetField::ReconFn` | `std::function<void(double fry, double& delta, double& dy, double& dx, double& y)>` | `std::function<ReconTarget(double fry)>` |
| `ExtremeTripArgs` (stages/ITargetLossProvider.h) | member `bool fortran_compat` | member `CompatPolicy corrections` |
| `MainEvent` (core/Event.h), the `main` argument of the stages | flat fields `weight`, `SF_weight`, `gen_weight`, `jacobian`, `sigcc`, `sigcc_recon`, `sigcent` | the same names in `main.weights` (`Weights`) |
| `MainEvent` | `target` (`EventTarget`) with `teff[3]`; flat `Ein_shift`, `Ee_shift` | `target` (`TargetPath`) with `radiationLengths[3]`, `Ein_shift`, `Ee_shift` |
| `MainEvent` | flat `SP`, `RECON`, `FP` | `main.arms.SP`, `main.arms.RECON`, `main.arms.FP` (`ArmCoordinates`) |
| `MainEvent` | flat `epsilon`, `theta_pq`, `theta_tarq`, `phi_pq`, `phi_targ`, `beta`, `w`, `t`, `tmin`, `q2`, `pcm`, `thetacm`, `phicm`, `wcm`, `davejac`, `johnjac` | the same names in `main.reaction` (`ReactionExtras`) |
| `MainEvent` | `ntup` (`NtupVars`), `pfermi`, `gnrl`, `gnrl_per_event` | `output` (`OutputExtras`), `fermi`, `hadronMass`, `hadronMassPerTry` |
| `RhoProduction::initGnrl` | `void initGnrl(MainEvent& main) const` | `void initHadronMass(MainEvent& main) const` |
| `RunSetup` (core/RunSetup.h) | `SPedge`; `targ.teff` | `limits.acceptanceEdges`; `targ.radiationLengths` |
| `IStage::configure` (every stage) | `void configure(const Json& config, const SimcParameters& params)` | `void configure(const Json& config, const RunSetup& setup)`; read the groups of `setup`, not `setup.params` |
| `Mt64Random::BaseSeed` | `static uint64_t BaseSeed(const Json& config, const SimcParameters& params)` | `static uint64_t BaseSeed(const Json& config, const RunSetup& setup)` |
| `RunSetup` groups | `run_name`; `spec.e`, `spec.p` (`SpecArm`), `e_theta`, `e_cos_th`, `e_sin_th`, `p_theta`, `p_cos_th`, `p_sin_th`; `sw` (`RunSwitches`); `targ` (`TargetInfo`), `targ_Bangle`, `targ_Bphi`; `acceptanceEdges`, `cuts`, `edge`, `VERTEXedge`, `gen`, `slop`; `Mh`, `Mh2`, `Mh2_final`, `sign_hadron`, `theory`, `sf`, `pdist` | `run.name`; `arms.e`, `arms.p` (`ArmSetup`, with `theta`, `cos_th`, `sin_th`, `code`); `sw` split into `spectrometers.mc_smear`, `targ.using_Eloss` / `correct_Eloss` / `using_Coulomb`, `rad.*`; `targ` (`TargetSetup`), `targ.Bangle`, `targ.Bphi`; `limits.*`; `reaction.*` |
| input values read by stages | `params.ngen`, `random_seed`, `Ebeam`, `ctau`, `doing_decay`, `which_pion`, `targ_pol`, `one_tail`, `hard_cuts`, ... | the copies `run.ngen`, `run.random_seed`, `beam.Ebeam`, `reaction.ctau`, `reaction.doing_decay`, `reaction.which_pion`, `targ.pol`, `rad.one_tail`, `limits.hard_cuts`, ... (developer manual §3.4) |
| `optics::Track` (optics/CosyEngine.h) | `xs`, `ys`, `zs`, `dxdzs`, `dydzs`, `dpps` | `x`, `y`, `z`, `dxdz`, `dydz`, `dpp` |
| `NtupleColumn` (output/NtupleLayout.h) | `{name, source, units, fortran}` | `{name, source, units, fortran, fill}`: `fill` is an `NtupleFill`, `std::function<std::optional<double>(const NtupleEventView&)>`; new: `NtupleEventView`, `NtupleCommonColumns()`, `FillNtupleColumns()` (§4.4.1) |

The structs keep the order of the old arguments: `ReconTarget {delta, dydz, dxdz, y}` (core/ReconTarget.h),
`MuscAngles {dth, dph}` and `MuscExtRay {dph, dth, y, x}` (stages/IMaterialModel.h), `TgtTrack {x, y, z, dx, dy}`
(optics/TargetField.h). An implementation of `musc` changes like this:

```cpp
// v2.1: the angles were in/out arguments
void musc(double m2, double p, double rad_len, double& dth, double& dph, simc::IRandom& rng) override;
// now: the start angles come in by value and the result is returned; draw the random numbers in the same order
simc::MuscAngles musc(double m2, double p, double rad_len, simc::MuscAngles s, simc::IRandom& rng) override;
```

The event and set-up fields only moved or got a new name: the values, their order inside each struct and the
moments at which the stages write them are those of `v2.1-fortran59ccdf6`. A plug-in that read `main.weight` now reads
`main.weights.weight`.

Four methods are new and have a default, so a plug-in may ignore them: `muscLayer` and `muscExtLayer` (they also pass
the layer descriptor and call `musc`/`muscExt` by default), `lastEnergyLossClamped` and `setLog`. The other stage
interfaces (`IStage`, `IRandom`, `ITarget`, `IBeam`, `IReaction`, `IPhysicsModel`, `ISpectralFunction`, `IRadiator`,
`IOutputSink`, `IParallelSink`, `StageContext`) did not change.
