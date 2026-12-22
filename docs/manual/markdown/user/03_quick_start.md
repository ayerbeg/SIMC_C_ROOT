# 3. Quick start

The commands below were run as shown on the commit of this manual. The full transcript is in
[VERIFIED_EXAMPLES.md](VERIFIED_EXAMPLES.md). They assume the environment of
[2.1](02_installation.md#21-directory-layout-used-in-this-manual) and:

```bash
export EX=$SIMCPP_PREFIX/share/simc/docs/manual/markdown/user/examples    # the example inputs of this manual
```

> **Tip:** without installing, use `$SIMCPP_BUILD/bin/simc++` and `EX=$SIMCPP_SRC/docs/manual/markdown/user/examples`.

The terms try, success, `Ntried`, `Ncontribute`, `nevent`, `genvol`, `normfac`, `wtcontr`, arm and the `hs`/`ss` columns
are defined in [1.2](01_introduction.md#12-terms-used-in-this-manual).

## 3.1 Run an input file

[`examples/h_elastic_rad.inp`](examples/h_elastic_rad.inp) is H(e,e'p) at Ebeam = 10.6 GeV with the SHMS on the electron
and the HMS on the proton, radiative corrections on, `random_seed = 12345`, 200000 events requested. For a quick look, ask
for 5000:

```
$ simc++ $EX/h_elastic_rad.inp -o out --ngen 5000 > out.log; echo "exit status $?"
exit status 0
$ grep -E "fortran_compat|random seed" out.log
 Use random seed = 12345
 SIMC++: fortran_compat = false (default mode: known Fortran bugs corrected; each correction has a switch in the section "corrections", user manual chapter 4)
```

The log shows the set-up messages and progress lines ("Generating Event ... successes so far - Monitor: ...") and ends
with `Come back soon!`. A run takes about 16 µs per try on one core for this input; here
105153 tries gave 5000 accepted events ([chapter 9](09_performance.md)).

## 3.2 What it writes

```
$ ls out
h_elastic_rad.gen
h_elastic_rad.geni
h_elastic_rad.gen.root
h_elastic_rad.hist
h_elastic_rad.root
h_elastic_rad.summary.json
h_elastic_rad.summary.txt
```

| file | content |
|---|---|
| `.hist` | the run report: inputs, central event, normalisation (`wtcontr`, `normfac`, luminosity, `genvol`), limits |
| `.geni` | the spectrometer stop counters (where the tries were lost) |
| `.gen` | diagnostic histograms (text); `.gen.root` the same as ROOT TH1D |
| `.root` | the event tree `h10`, one entry per accepted event (written when `Nntu > 0`) |
| `.summary.json`, `.summary.txt` | the run summary in machine-readable form (the input of `simc_compare`) |

The normalisation is in the `.hist`:

```
$ grep -E "^ *(Ngen|Ntried|Ncontribute)|wtcontr|normfac" out/h_elastic_rad.hist
            Ngen (request) =       5000
            Ntried         =     105153
            Ncontribute    =       5000
               MeV: wtcontr=   0.20404995E+03
                   normfac =     0.398819E+06
```

[Chapter 7](07_outputs.md) explains every output and every branch.

## 3.3 Look at the tree in ROOT

The `Weight` branch is the event weight. `Weight` × normfac / nevent is the yield of one event for the
simulated charge (nevent = Ncontribute when ngen > 0) ([7.1.1](07_outputs.md#711-weights-and-normalisation)). A small macro:

```cpp
// peek_h10.C: open a SIMC++ tree, print its size and the weighted Em distribution
void peek_h10(const char* file = "out/h_elastic_rad.root") {
  TFile f(file);
  TTree* t = (TTree*)f.Get("h10");
  std::cout << t->GetEntries() << " events, " << t->GetListOfBranches()->GetEntries() << " branches" << std::endl;
  t->Scan("hsdelta:ssdelta:W:Em:Weight", "", "", 5);
  TH1D h("h", "E_{m} (weighted);E_{m} [GeV]", 100, -0.02, 0.2);
  t->Project("h", "Em", "Weight");
  std::cout << "sum of weights in [-0.02, 0.2] GeV: " << h.Integral() << ", mean Em " << h.GetMean() << " GeV" << std::endl;
}
```

```
$ root -l -b -q peek_h10.C
Processing peek_h10.C...
5000 events, 53 branches
************************************************************************
*    Row   *   hsdelta *   ssdelta *         W *        Em *    Weight *
************************************************************************
*        0 * 6.8000464 * -2.976511 * 0.9873931 * 0.0496569 * 0.0002927 *
*        1 * -2.744465 * -9.423458 * 1.4552797 * 0.8659409 * 0.0004998 *
*        2 * 4.4045887 * -1.482762 * 0.9711990 * -0.005449 * 0.0003684 *
*        3 * 0.8542715 * -0.342475 * 0.9602257 * 0.0023997 * 0.0004803 *
*        4 * 0.9987937 * -1.192270 * 0.9957998 * 0.0692565 * 0.0004664 *
************************************************************************
sum of weights in [-0.02, 0.2] GeV: 2.23639, mean Em 0.0178782 GeV
```

Here the electron is in the SHMS (`electron_arm = 5`, a beam-left spectrometer), so `hs*` holds the proton (HMS) and `ss*`
the electron ([7.1.2](07_outputs.md#712-arm-prefixes-hs-and-ss)). Event 1 has radiated: W = 1.46 GeV, Em = 0.87 GeV.

## 3.4 The same run from JSON

```
$ inp2json -o run.json $EX/h_elastic_rad.inp
$ simc++ run.json -o out_json --ngen 5000 > out_json.log && diff <(sed 2,3d out/h_elastic_rad.hist) <(sed 2,3d out_json/run.hist) && echo ".hist identical (apart from the time lines)"
.hist identical (apart from the time lines)
$ simc_root_identity out/h_elastic_rad.root out_json/run.root
  h10                      TTree  5000 entries x 53 leaves: identical
out/h_elastic_rad.root vs out_json/run.root: IDENTICAL
```

(The output names follow the input file name, here `run`; use `--run-name` or `"run": {"name": ...}` to change them.)
Edit `run.json` to change parameters, add a `pipeline` section to change plug-ins, or add `"run": {"fortran_compat":
true}` for the compat mode ([chapter 4](04_inputs.md), [1.5](01_introduction.md#15-two-run-modes-default-and-compat)).

The same run is also shipped as a ready JSON configuration, `$SIMCPP_PREFIX/share/simc/data/config/h_elastic_rad.json`, with the
plug-in choice written out; `simc++ $SIMCPP_PREFIX/share/simc/data/config/h_elastic_rad.json -o out_cfg --ngen 5000` runs it.

## 3.5 Next steps

* More events, faster: `--threads N` ([chapter 8](08_running_and_reproducibility.md), [chapter 9](09_performance.md)).
* Reproduce the results of a Fortran run exactly: [8.4](08_running_and_reproducibility.md#84-reproducing-legacy-simc-results-exactly).
* An old input stops with `bad targ.can value`: [4.1.3](04_inputs.md#413-old--names).
