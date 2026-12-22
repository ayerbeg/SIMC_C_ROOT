# 8. Running modes and reproducibility

This chapter uses the terms of [1.2](01_introduction.md#12-terms-used-in-this-manual): try, success, `Ntried`,
`Ncontribute`, `wtcontr`, default mode and compat mode. "The Fortran" is SIMC (October 2026), the Fortran version that
SIMC++ follows ([1.1](01_introduction.md#11-what-simc-is)).

## 8.1 Seeds

SIMC++ takes the seed from the first of these that is set:

1. the seed of the pipeline section, `"rng": {"seed": N}`;
2. the option `--seed N`;
3. the input's `random_seed`.

`--seed` overrides `random_seed`, and the `.hist` prints the value that was used. With the default generator:

* `random_seed > 0` seeds `std::mt19937_64` with that value;
* `random_seed = 0`, or no `random_seed`, gives the fixed seed 5489, so the run is still reproducible. Other values
  ≤ 0, except −1, do the same;
* `random_seed = −1` takes the current time as the seed. The log line ` Use random seed = ...` shows the value.

A given input, seed, mode and number of threads always produce the same output files.

## 8.2 Random-number generators: `mt64` and `ranlux`

| generator | how to choose it | properties |
|---|---|---|
| `mt64` (default) | nothing to do; or `"rng": "mt64"`, or `{"type": "mt64", "seed": N}` in the pipeline section | `std::mt19937_64`, the 64-bit Mersenne Twister of the C++ standard library. Allows `--threads N` |
| `ranlux` | `"rng": {"type": "ranlux"}` in the pipeline section, optionally with `"seed": N` or `"state": [25 integers]` | RANLUX at luxury level 3, the generator of the Fortran. It is seeded from `random_seed` in the same way as in the Fortran. `"state"` takes the 25 integers of a saved generator state, for example a Fortran `*_start_random_state.dat` file. One thread only |

The generator is chosen in the pipeline section of a JSON input, or in a small file given with `--pipeline`
([8.4](#84-reproducing-legacy-simc-results-exactly) has an example).

**Why the default is `mt64`.** Both generators are good enough for SIMC. The reasons for the choice are practical:

* **Speed.** In the project's measurements, runs with RANLUX took roughly 20 % longer than the same runs with `mt64`.
  The figure is rough: it depends on the input and on the load of the machine.
* **Granularity.** `mt64` gives uniform numbers with 53 random bits, the full precision of a `double`. The Fortran
  RANLUX gives 24 random bits, so its uniform numbers are multiples of 2⁻²⁴ (about 6·10⁻⁸).
* **Standard library.** `std::mt19937_64` is part of every C++ compiler. Its output for a given seed is fixed by the C++
  standard, so it is the same on every platform.
* **Threads.** `mt64` can give each thread its own independent stream, which `--threads` needs
  ([8.5](#85-threads---threads-n)).

RANLUX has one real advantage: its decorrelation is proven mathematically, which the Mersenne Twister does not offer.
The December 2026 comparison with the Fortran measured no effect of the generator on the results
([8.7](#87-how-simc-compares-with-the-fortran)). Use RANLUX when you need to reproduce a Fortran run exactly.

## 8.3 Default mode and compat mode

The Fortran has a number of known mistakes. An example is the pass-cuts window, which decides whether a success counts
in the `.hist` `wtcontr`. For the upper limit of the hadron-arm delta, the Fortran uses the electron-arm limit
`SPedge%e%delta%max` (simc.f:244). In the default mode, SIMC++ uses the hadron-arm limit `SPedge%p%delta%max`.

* **The default mode corrects these mistakes.** Its results are consistent with the Fortran. A correction that changes
  a result gives an intended difference, whose size is measured.
* **The compat mode keeps them.** It is chosen with `--fortran-compat`, or with `"run": {"fortran_compat": true}` in a
  JSON input. With RANLUX and one thread, its output files are identical to those of the Fortran.

| | default mode | compat mode (`--fortran-compat`) |
|---|---|---|
| known mistakes of the Fortran | corrected | kept |
| with `ranlux` and one thread: output files identical to a Fortran run of the same input | no | yes |
| `--threads N` with N > 1 | yes | refused |
| the section `corrections` | read: each key turns one correction off | ignored: every correction is off, and the run log says so |
| use it for | physics | reproducing or checking an existing Fortran result |

The log says which mode is active. In the compat mode it prints
` SIMC++: fortran_compat = true (exact Fortran behaviour of upstream 59ccdf6, known Fortran bugs kept)`.

**One switch per correction.** Every correction of the default mode has a key in the section `corrections`, for
example `"corrections": {"pass_cuts_hadron_delta": false}`. Setting a key to `false` gives the Fortran behaviour for
that one point and keeps every other correction. This lets you measure the effect of one correction, or reproduce a
Fortran number in the default mode. The 60 keys are listed in [4.2.4](04_inputs.md#424-materials-detectors-corrections).

**Which Fortran.** The compat mode reproduces SIMC (October 2026). That version fixed two mistakes of the older
SIMC (January 2026) itself: the kaon decay-product mass and the stop of H(e,e'π−)Δ++ runs. The compat mode follows
these fixes. A few problems of SIMC (October 2026) are not reproduced, because the Fortran cannot complete such runs:
the nuclear-elastic code removed by mistake, the stop of kaon runs when the tree is written, and the pion 1/Z weight
for A ≥ 3. Chapter 7 of the translation report describes them.

**Options removed after the release v2.1.** The releases `v2.0-fortran59ccdf6` and `v2.1-fortran59ccdf6` could also
reproduce SIMC (January 2026). They had two options for it: `--compat-target 294f662` chose the older Fortran
behaviour, and `--tree-layout legacy` chose the older column layout of the tree `h10`. SIMC++ now follows one Fortran
version only, so both options were removed. These four forms are refused with exit status 2:

* `--compat-target`, with any value;
* the JSON key `"run": {"compat_target": ...}`;
* `--tree-layout legacy`;
* the JSON key `"output": {"layout": "legacy"}`.

The error message names the releases that still have the options. To reproduce a run of SIMC (January 2026), build
one of those releases:

```bash
git -C $SIMCPP_SRC checkout v2.1-fortran59ccdf6   # or v2.0-fortran59ccdf6
# build as in chapter 2, then:
simc++ run.inp --fortran-compat --compat-target 294f662 --tree-layout legacy --pipeline ranlux.json
```

The release `v1.0-fortran294f662` reproduces only SIMC (January 2026), with its own tree layout and without these
options. `--tree-layout upstream` and `"output": {"layout": "upstream"}` are still accepted. They select the only
layout and change nothing.

> **Legacy SIMC:** the guide `docs/translation/markdown/user_differences.md` lists what each correction changes in the
> results and which runs it affects. The guide `docs/translation/markdown/user_comparing_with_fortran.md` explains how
> to compare SIMC++ with Fortran runs statistically.

![The two behaviour modes: what each Category of finding does by default and with --fortran-compat, and how the switch reaches the code](../../../translation/figures/compat_switch.png)

## 8.4 Reproducing legacy SIMC results exactly

Run the same `.inp` with `ranlux`, `--fortran-compat` and one thread. The output files are then identical to those of
the Fortran: the `.hist` apart from its two time lines, the `.geni`, the `.gen`, and every entry of the tree. The
example below uses a stored run of SIMC (October 2026) with 1000 events and an `extra_dbase_file`. The folders
`$SIMC_REFERENCE/runs/...` hold the project's reference runs of the Fortran.

```bash
echo '{"pipeline": {"rng": {"type": "ranlux"}}}' > ranlux.json
R=$SIMC_REFERENCE/runs/u59_eep_h_test_pctnames        # the Fortran run: .inp, extra file, .hist, .geni, .gen, .root
simc++ $R/eep_h_test_pctnames.inp -o exact --fortran-compat --pipeline ranlux.json > exact.log
diff <(sed 2,3d exact/eep_h_test_pctnames.hist) <(sed 2,3d $R/eep_h_test_pctnames.hist) && echo ".hist: identical apart from the time lines"
cmp exact/eep_h_test_pctnames.geni $R/eep_h_test_pctnames.geni && cmp exact/eep_h_test_pctnames.gen $R/eep_h_test_pctnames.gen && echo ".geni, .gen: identical"
simc_root_identity exact/eep_h_test_pctnames.root $R/eep_h_test_pctnames.root | tail -1
```

Output:

```
.hist: identical apart from the time lines
.geni, .gen: identical
exact/eep_h_test_pctnames.root vs .../reference/runs/u59_eep_h_test_pctnames/eep_h_test_pctnames.root: IDENTICAL
```

Notes:

* Use the same input, including its `random_seed`. Without a `random_seed`, both programs use the RANLUX default seed.
* Identical files also need the same C math library (glibc `libm`) as the machine that made the Fortran run.
* Without `--fortran-compat`, the `.hist` differs. In this example the HMS is the electron arm, and the correction
  `hms_cherenkov_gas` scatters in the gas of its Cherenkov. That uses random numbers, so the tries differ one by one
  and `Ntried` is 3954 instead of 3874. Two more lines print as integers what the Fortran writes as `T` or `F`. With
  `"corrections": {"hms_cherenkov_gas": false}` in a `--settings` file, only those two lines differ.
* This holds for every example input distributed with the Fortran that the Fortran can run (CTest label
  `regression_upstream`).

## 8.5 Threads: `--threads N`

By default the event loop runs on one thread. `--threads N` runs it on N threads, with N from 1 to 1024. The pipeline
key `"threads": N` does the same, and the option wins over the key
(`docs/manual/markdown/reference/PERFORMANCE.md` §3). With N threads:

* each thread has its own copy of every plug-in and its own `mt64` random stream, derived from the seed and the thread
  number;
* the events are split between the threads. Thread k makes ngen/N events, plus one for k < (ngen mod N). The total is
  exactly `ngen`: successes for `ngen > 0`, tries for `ngen < 0`;
* the outputs are merged in a fixed thread order. The tree entries come thread after thread, the histograms and
  counters are summed, and the normalisation is computed from the merged totals;
* the summary JSON records `"run": {"threads": N}`;
* the messages of the threads may be interleaved in the log. `--quiet` silences them.

**Reproducibility depends on N.** A given seed and N always give the same files. A run with another N, or the
one-thread run, uses other random streams. Its results are consistent within statistics but not equal.
`--threads 1` is exactly the ordinary one-thread run.

```
$ simc++ run.json -o out_t4 --ngen 5000 --threads 4 > out_t4.log; grep -E "Ntried|Ncontribute" out_t4/run.hist
            Ntried         =     103084
            Ncontribute    =       5000
$ simc++ run.json -o out_t4b --ngen 5000 --threads 4 > /dev/null && simc_root_identity out_t4/run.root out_t4b/run.root | tail -1
out_t4/run.root vs out_t4b/run.root: IDENTICAL
```

> **Warning:** `--threads N` with N > 1 is refused with the compat mode and with RANLUX, before the run starts (exit
> status 2). The exact reproduction of a Fortran run needs one random stream, used in the Fortran order. N threads use
> N streams.

```
$ simc++ run.json -o out_compat --ngen 5000 --threads 4 --fortran-compat
simc++: --threads 4 (more than one event-loop thread) cannot be used with --fortran-compat: the exact Fortran reproduction needs the single random stream in the Fortran order (run with --threads 1)
```

Statistical comparisons of 8-thread runs with one-thread runs agree (`docs/manual/markdown/reference/PERFORMANCE.md`
§3).

![The parallel event loop: the master builds N workers with their own stages and random streams, the workers run independently, and the results are merged in a fixed order](../../figures/parallel_mode.png)

## 8.6 Other run options

* `--ngen N` overrides `ngen`. Use a small N for a test. A negative N gives |N| tries, so the run always ends.
* `--quiet` silences the messages of the plug-ins. The progress lines stay.
* `--print-pipeline` prints the chosen plug-ins and then continues with the run.
* `--run-name` and `-o` set the output names ([4.2.2](04_inputs.md#422-run)).

[1.4](01_introduction.md#14-the-program-and-how-a-run-starts) lists every option.

## 8.7 How SIMC++ compares with the Fortran

The project compared SIMC++ with the Fortran on four external H(e,e'p) inputs in December 2026. Two inputs are at a
beam energy of 5750 MeV, with the electron in the HMS and the proton in the SOS. Two are at 10600 MeV, with the
electron in the SHMS and the proton in the HMS. Each energy has one input with radiative corrections and one without.
Each input ran with six seeds, which gives 24 Fortran runs. The full report, with figures, is the file
`RealTests/RT2_SIMCpp_vs_Fortran.pdf` of the project folder, outside the source tree.

**Compat mode: identical in 24 of 24 runs.** With RANLUX and one thread, SIMC++ wrote the same `.hist` (apart from the
date and time lines), `.gen` and `.geni` files as the Fortran. Every value of every event in the tree was the same as
well, with no tolerance.

**Default mode: consistent with the Fortran, with one intended difference.** The distributions, the acceptance and the
normalisation agree within the statistical errors. Each tree variable was compared with several statistical tests. A
test with a probability p < 0.01 is called **flagged**: it is a statistical alarm, not a failure. SIMC++ and the
Fortran had 1.71 % of the tests flagged. Two Fortran runs with different seeds had 1.73 %, the same rate.

The intended difference is the pass-cuts window of [8.3](#83-default-mode-and-compat-mode). At 5750 MeV the default
mode reports a `wtcontr` higher than the Fortran's by 1.49 % with radiative corrections and by 1.79 % without. The
statistical error of each number is 0.006 %. The reason is the hadron-arm delta cut. SIMC++ cuts at the hadron
spectrometer's own limit, 15 %, where the Fortran uses the electron spectrometer's limit, 9.5 %. No event and no tree
value changes, only the `.hist` number. At 10600 MeV no event reaches that limit, so nothing changes. To get the
Fortran number in the default mode, set `"corrections": {"pass_cuts_hadron_delta": false}`.

**No unexplained difference** was found. An unexplained difference would be a repeatable difference that no
documented correction explains.

**Limits of this comparison.** It covers only H(e,e'p) on hydrogen with two spectrometer pairs. Nuclear targets,
spectral functions, meson production, decay in flight, collimators and the HRS were not tested. With 10⁶ events per
sample, relative changes below about 0.3 % of the acceptance or of `wtcontr` cannot be detected. The test suite keeps
2·10⁴-event versions of these 4 inputs, in both modes, as regression tests that must reproduce their stored outputs
byte for byte.
