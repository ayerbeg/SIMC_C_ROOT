# SIMC++ driver (task P7.2, updated in P7.4)

The driver is the C++ counterpart of the `simc.f` main program (l.1-623): set-up, central event, event loop,
normalisation and outputs. It is built from the validated stage components (P2-P7.1) and does not change their
numerics. Code: `include/simc/driver/`, `src/driver/`, CLI `src/driver/CommandLine.cpp` (`simc::driver::CommandLineMain`, called by `tools/simc_main.cpp`, binary `simc++`).

## 1. Running it

```
simc++ <file.inp | file.json> [-o OUTDIR] [--seed N] [--ngen N] [--pipeline overrides.json]
       [--run-name NAME] [--data-dir DIR] [--infiles-dir DIR] [--quiet] [--print-pipeline]
       [--fortran-compat] [--threads N] [--print-data-dir]
       [--tree-layout upstream] [--tree-names simc|alias|branches] [--settings FILE]
```

* `--settings FILE` (task MSC.1): a JSON file with the sections `materials` (`{"model": "simc"}`: the material model of
  the target and the spectrometers), `detectors` (Cherenkov gases and pressures, the SHMS NGC slot, per-layer
  thickness/X0 overrides) and `corrections` (one default-mode switch per field of `simc::CompatPolicy`, STYLE.R3:
  `ytar_truth_sign_from_arm`, `hms_cherenkov_gas` (MSC.1), `pass_cuts_hadron_delta` (RT2.C1, D-006; with `false` the
  summary JSON records `run.pass_cuts_window = "fortran"`) and the 57 others of the developer manual §3.8). A JSON input
  may carry the same sections at the top level; the file's sections are read after them. Parsed by
  `driver::ParseDetectorOptions` into `RunOptions::detectors` → `RunSetup::detectors` (the `corrections` keys in
  `DetectorOptions::correction_keys`); `BuildRunSetup` turns them into `RunSetup::corrections` (all off with
  `--fortran-compat`, which ignores the section). Bad keys, gases,
  layer ids or an unknown model: exit 2; a model other than `simc` with `--fortran-compat`: exit 2. User manual §4.2.4.

* `--fortran-compat` reproduces upstream SIMC 59ccdf6 (the commit in `UPSTREAM_SIMC`), including its fixes of D-006
  (kaon decay mass, 1fae2d7) and D-038 F1 (Δ++ STOP, 20d46fc).

* **Removed options (task STYLE.RET, D-097).** `--compat-target` (any value; it selected 294f662 or 59ccdf6 for
  `--fortran-compat`, task U.R) and `--tree-layout legacy` (the 294f662 tree layout, task U.2) are refused with exit 2
  and a message on stderr naming the releases that still have them (v2.0-fortran59ccdf6, v2.1-fortran59ccdf6;
  v1.0-fortran294f662 for 294f662 alone). Their JSON forms `"run": {"compat_target": ...}` and
  `"output": {"layout": "legacy"}` are refused the same way (exit 2). `--tree-layout upstream` and
  `"output": {"layout": "upstream"}` are still accepted and change nothing (the tree has one layout, OUTPUT_FORMAT.md
  §1u); any other `--tree-layout` value is a usage error (exit 1), any other JSON `layout` value exit 2. The parsing is
  in src/driver/CommandLine.cpp (`RetiredCompatTarget`, `RetiredLegacyLayout`).

* `--tree-names simc|alias|branches` (task OUT.1; JSON `"output": {"tree_names": ...}`, the option wins): the hcana/Podd
  names of the arm columns `hs*`/`ss*` (`H.gtr.dp`, `P.dc.x_fp`, `L.gold.dp`, ...; `RunSetup::tree_names`,
  output/HcanaNames.h, OUTPUT_FORMAT.md §1h). `alias` (default) = TTree aliases, `branches` = extra Double_t branches
  after the SIMC columns, `simc` = none. The SIMC columns and every other output are the same in all modes; the metadata
  object `simc_info` (and summary `output_info`) is written in all modes. A bad value: exit 1 (option) or 2 (JSON).

* `--threads N` (P15.4, docs/manual/markdown/reference/PERFORMANCE.md): the event loop on N threads, each with its own stages and its own mt64
  stream (`seed_seq(seed, worker)`); the outputs are the deterministic merge of the workers (a given seed and N always
  give the same files; they are statistically equivalent to, not bitwise equal to, the one-thread run). Also
  `"pipeline": {"threads": N}`; the option wins. Refused (exit 2) with `--fortran-compat` and with an rng other than
  `mt64`. Default 1: the sequential loop, unchanged.
* `--print-data-dir` prints the default data directory and exits (env `SIMC_DATA_DIR` > the installed package's
  `share/simc/data` > the source tree; `include/simc/core/DataPath.h`, D-069).

* A Fortran `.inp` is read exactly like `dbase.f` (`InpReader`, CTP rules, `extra_dbase_file`, float rounding of
  real literals, D-018).
* A JSON file has up to three sections: `parameters` (the `inp2json` output, every `regallvars` variable in `.inp`
  units, D-003), `pipeline` (plug-in choice, below) and `run` (`name`, `output_dir`). Examples:
  `data/config/h_elastic_norad.json`, `h_elastic_rad.json`, `acceptance_phsp_hms_shms.json`.
* `--ngen` and `--seed` override `ngen` and `random_seed` (the `.hist` then prints the overridden values).
  `random_seed = -1` means time() (dbase.f:119). `random_state_file` is ignored (RANLUX state, D-002).
* Outputs in OUTDIR, `<run>` = the input file stem unless `--run-name`/`run.name`:

| file | content | Fortran |
|---|---|---|
| `<run>.root` | tree `h10`, 46 Float_t branches, successes only (only if `Nntu > 0`) | `worksim/<run>.bin` → `make_root_tree` |
| `<run>.summary.json`, `.summary.txt` | run summary (docs/manual/markdown/reference/OUTPUT_FORMAT.md §2, schema-valid) | `.hist` + `.geni` |
| `<run>.gen.root` | the diagnostic histograms as TH1D | `.gen` |
| `<run>.hist`, `<run>.geni`, `<run>.gen` | the Fortran text reports, same gfortran layout | `outfiles/` |

`ngen = 0` writes nothing (simc.f:446).

## 2. Design

```
SimcParameters ──BuildRunSetup(target model's ITargetLossProvider)──> RunSetup (const for the stages, init.f/dbase.f)
PipelineConfig::Defaults(setup) ⊕ JSON "pipeline"
SimcRun owns (unique_ptr, created by name through Registry<I>):
   IRandom rng · ITarget target · IRadiator radiator · IBeam beam · IReaction reaction · IPhysicsModel model
   MonteCarlo (owns the ISpectrometer arms) · IOutputSink sinks[]
wiring: StageContext{setup, target, radiator} at init() — interfaces only, no casts
calculate_central → CentralResult {central, vertex0}
loop: EventState ev (ONE object for the run) ──> stages ──> RunTotals
finish: Normalise → RunReport → RunSummary → sinks (endRun; IReportSink::writeReport)
```

* **Stages and plug-ins.** Every stage is chosen by registry name in the `pipeline` JSON. A stage is a string or
  `{"type": name, <config>...}`; config keys are merged over the defaults. `sinks` replaces the list.
  ```json
  "pipeline": {
    "rng": {"type": "mt64", "seed": 12345}, "target": "hallc_cryo", "beam": "standard",
    "reaction": "hydrogen_elastic", "physics": "sigep", "radiator": "simc_rad",
    "spectrometers": {"hadron": "hms", "electron": {"type": "shms"}},
    "sinks": ["root_tree", "run_summary", "gen_hist", "fortran_hist"]
  }
  ```
  `PipelineConfig::Defaults` reproduces the Fortran choices from the flags: `phase_space` if `doing_phsp`
  (D-009: on hydrogen it still runs the elastic kinematics with sigcc = 1), `hydrogen_elastic` for H(e,e'p),
  `deuterium_eep` (D) / `nucleus_eep` (A > 2), `nuclear_elastic` (doing_nuc_elast, upstream SIMC 4df7351; model `nuc_elastic`), `pion_production` (doing_pion, P9.2), `kaon_production` (doing_kaon, P10.2), `delta_production` (doing_delta, P11.1), `sigep` (H) / `deforest` (D, A) / `pion`
  (doing_pion) / `kaon` (doing_kaon) / `delta` (doing_delta; no cross section, D-048 F4), `simc_rad` (radc_init_ev runs for every event, even without radiation), the arms
  from `electron_arm`/`hadron_arm` (`MonteCarlo::DefaultArm`), `root_tree` only if `Nntu > 0`.
  `simc++ --print-pipeline` prints the resolved pipeline, then runs.
* **Wiring (P7.4).** `SimcRun::initialise` creates the stages by name, initialises the target and the radiator
  first and passes them to the other stages in the `StageContext` of `init()` (beam, reaction: `ctx.target`,
  `ctx.radiator`; the spectrometers get the context from `MonteCarlo`). What the driver reads back from the radiator
  (central%rad, Egamma_used, rad_proton_this_ev) goes through `IRadiator::currentValues()`, `photonEnergies()` and
  `hadronRadiates()`. The set-up's start-up losses (target_init, extreme_trip_thru_target) come from a dedicated
  instance of the pipeline target through `ITargetLossProvider`. The driver never casts a stage to a concrete class.
* **D/A(e,e'p) (P8.2).** `deuterium_eep` / `nucleus_eep` (NuclearEep) with a spectral-function component
  (`reaction.spectral_function`: `theory` or `benhar`, optional `file`). The choice reaches the set-up before it is built
  (`PipelineConfig::SpectralFunction`, `SetupOptions::sf_file`, `use_benhar_sf`) because the set-up reads the theory file
  (init.f:theory_init) and uses it for the generation limits. Data files: `--data-dir DIR`, default `DataDir("spectral")`
  (`include/simc/core/DataPath.h`: the source tree's `data/spectral` for an in-tree build, the installed
  `share/simc/data/spectral` for an installed one; env `SIMC_DATA_DIR` overrides the data root; P15.4). The physics model is created before the reaction, which
  assembles the event weight with it (`IReaction::completeMain`, D-030).
* **Arms.** Two arms with the same type and the same merged config share one spectrometer object (one Fortran COMMON
  block of counters, e.g. HMS for both arms); otherwise each arm has its own object.
* **Quiet.** `--quiet` adds `"verbose": false` to every stage config (stage messages only).
* **Per-event state.** `EventState {main, vertex, orig, recon, success, pass_cuts, ntried}` is a single object
  passed to every stage on every try. This is deliberate: the Fortran keeps stale values in these structures across
  tries (orig after a failed generate_rad, main.arms.SP/RECON/FP after an early montecarlo return, ...; D-024) and some of
  them reach the outputs. `SimcRun::resetForTry` applies the per-try resets of simc.f:174-183. All other Fortran
  state (COMMON blocks and SAVEd locals) is inside the stage objects (radiator: RadcState; spectrometers: stop
  counters and COSY maps; montecarlo: tmpfact; target: enerloss statics and th_can).
* **Run state.** `RunTotals` (counters, sums, contrib "found" ranges, slop ranges), `Normalisation`
  (simc.f:360-432) and `RunReport` (also the central event and the stop counters). No globals.
* **Reports.** `IReportSink` is an optional extension of `IOutputSink` for sinks that need the whole `RunReport`.
  `FortranHistSink` ("fortran_hist") writes `.hist`, `.geni` and `.gen` with a small gfortran format emulator
  (`FortranWriter.h`: A/F/E/I/L/X/T edits, list-directed records).

## 3. Fortran correspondence

| simc.f | C++ |
|---|---|
| l.53-101 min_max_init, dbase_read, radc_init, targetfac, luminosity | `BuildRunSetup` (P2) in `SimcRun::initialise` |
| l.85 calculate_central (l.1143-1309) | `driver::calculateCentral` (Central.h); central%rad = `IRadiator::currentValues()` |
| l.105-110 sgrnd(random_seed) | the `rng` stage (`mt64`, seeded with random_seed; or `ranlux`, the Fortran RANLUX stream itself, P13.2) |
| l.169-352 loop | `SimcRun::step` (one try) |
| l.203 generate | `reactions::generateEvent(beam, reaction, ...)` |
| l.211 montecarlo | `MonteCarlo::run` |
| l.216 complete_recon_ev, l.224 complete_main | `IReaction::completeRecon`, `reactions::completeMain` |
| l.226-243 pass_cuts, hard_cuts | `driver::PassCuts`, `SimcRun::step` (FORTRAN-BUG D-006 corrected unless fortran_compat) |
| l.250-287 inc() histograms, l.335 results_ntu_write | the sinks' `fill` (`gen_hist`, `fortran_hist`, `root_tree`) |
| l.295-333 ncontribute, sums, limits_update | `SimcRun::step`, `reactions::limitsUpdate` |
| l.341-347 nevent (ngen < 0 counts tries) | `SimcRun::step` |
| l.360-432 normfac, genvol, resolutions | `driver::Normalise` |
| l.462-620 .geni, .gen, .hist (report l.644-1142) | `FormatGeni`, `FortranHistSink::formatGen`, `FormatHist` |

## 4. Validation

* **Replay (bitwise).** `tests/l1/test_l1_simcrun.cpp` runs the complete driver on the four P4.F1 capture inputs
  with a `ScriptedRandom` holding the captured RANLUX stream. It requires the stream to be consumed exactly, the
  per-try bookkeeping, the normalisation, the 46 ntuple values (double, vs `.bin`) and the `h10` tree (Float_t,
  vs the Fortran `.root`) to be bit-identical, and `.hist` (except the time lines), `.geni`, `.gen` to be
  text-identical (CTest `l1_simcrun_replay_{norad,rad,phsp,phsp_tries}`).
* **CLI.** `cli_json_vs_inp_*`: the `.inp` and the JSON form of the same run give identical outputs.
* **L2.** `simc_compare` of 200k-event C++ runs (Mt64Random) against the Fortran A/B runs
  (reference/comparisons/CPP_vs_F/).

## 5. Not supported

Every reaction family of the Fortran is available: H/D/A(e,e'p), `doing_phsp`, exclusive pion, kaon, Delta-region
(e,e'p)pi, semi-inclusive (`sidis_production`) and exclusive rho (`rho_production`), with their ntuple layouts; every
spectrometer arm (HMS, SOS, HRS-R/L, SHMS, calorimeter 7/8 with pi0 -> 2 gamma) and the polarized-target field
(`using_tgt_field`, optics::TargetField owned by driver::MonteCarlo). Not supported:

* `random_state_file` (the RANLUX state file is not read; a RANLUX state can be given as `pipeline.rng.state`);
* input combinations that the Fortran itself cannot run (they are refused at set-up with a message, e.g. (e,e'rho)
  with A >= 4 or `doing_rho` together with another reaction flag; see docs/translation/markdown/06_catalogue.md).
