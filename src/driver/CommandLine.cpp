// src/driver/CommandLine.cpp — the `simc++` command line (a library function, CommandLineMain, so that a program that
// links extra plug-ins can reuse it: tools/simc_main.cpp, examples/out_of_tree_plugin).
//
//   simc++ <file.inp | file.json> [-o|--output-dir OUTDIR] [--seed N] [--ngen N] [--pipeline overrides.json]
//          [--run-name NAME] [--data-dir DIR] [--infiles-dir DIR] [--quiet] [--print-pipeline] [--fortran-compat]
//          [--threads N] [--print-data-dir] [--tree-names simc|alias|branches] [--settings FILE] [-h|--help]
//   (usage() below prints one line per option; DOCREV.3: every accepted option is listed, the retired
//   --tree-layout is accepted silently for old scripts and not listed.)
//
// Input:
//   * a Fortran .inp (CTP syntax, + its extra_dbase_file), read exactly like dbase.f (InpReader), or
//   * a SIMC++ JSON: {"parameters": {...} (inp2json output), "pipeline": {...} (optional, docs/manual/markdown/reference/DRIVER.md),
//                     "run": {"name": ..., "output_dir": ..., "fortran_compat": false} (optional)}.
// --fortran-compat (or "run": {"fortran_compat": true}) keeps the exact Fortran behaviour, including the clear Fortran
// bugs that SIMC++ corrects by default (D-031, docs/translation/markdown/FORTRAN_DIFFERENCES.md). It exists for the bitwise validation.
// --threads N (docs/manual/markdown/reference/PERFORMANCE.md): the event loop on N threads with independent mt64 streams (reproducible for a
// given seed and N; statistically equivalent to, not bitwise equal to, the one-thread run). Default 1 (or the pipeline
// "threads"). Refused (exit 2) with --fortran-compat and with an rng other than mt64.
// The tree h10 has one column layout, that of upstream SIMC 59ccdf6 (NtupleInit.f/results_write.f after e4dd175;
// docs/manual/markdown/reference/OUTPUT_FORMAT.md), and --fortran-compat reproduces 59ccdf6 (STYLE.RET, D-097).
// Retired (exit 2, the message names the releases that still have them): --compat-target and JSON "run":
// {"compat_target"} (removed), --tree-layout legacy and JSON "output": {"layout": "legacy"}; --tree-layout upstream and
// "layout": "upstream" (the only layout) are still accepted and change nothing.
// --tree-names simc|alias|branches (or JSON "output": {"tree_names": ...}; task OUT.1): the hcana/Podd names of the
// hs*/ss* columns (H.gtr.dp, P.dc.x_fp, L.gold.dp, ...; output/HcanaNames.h). alias (default) = TTree aliases,
// branches = real Double_t branches after the SIMC columns (for uproot/RDataFrame), simc = none. The SIMC columns are
// the same in every mode. The CLI option wins over the JSON.
// --settings FILE (task MSC.1): a JSON file with the sections "materials" ({"model": "simc"}), "detectors" (gas and
// pressure of the Cherenkovs, SHMS NGC slot, per-layer overrides) and "corrections" (MSC.1c default-mode switches), read
// after the input's own sections of the same names (a JSON input may carry them at the top level)
// (include/simc/driver/DetectorConfig.h). --fortran-compat requires the model "simc" and ignores "corrections".
// --print-data-dir prints the default data directory (include/simc/core/DataPath.h: env SIMC_DATA_DIR, the installed
// package's, <exe>/../share/simc/data, or the source tree) and exits.
// --pipeline FILE merges a pipeline JSON (either the section itself or {"pipeline": {...}}) over the input's.
// Outputs in OUTDIR (default "."): <run>.root (tree h10, if Nntu > 0), <run>.summary.json/.txt, <run>.gen.root,
// <run>.hist and <run>.geni (simc.f report layout). <run> defaults to the input file stem (Fortran `base`).
// Exit status: 0 ok, 1 usage, 2 input error, 3 run error (Fortran STOP, not-ported feature, I/O).
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "simc/core/DataPath.h"
#include "simc/core/Json.h"
#include "simc/core/SimcParameters.h"
#include "simc/core/Registry.h"
#include "simc/driver/DetectorConfig.h"
#include "simc/driver/SimcRun.h"
#include "simc/stages/IMaterialModel.h"
#include "simc/input/InpReader.h"
#include "simc/output/HcanaNames.h"

#include "simc/driver/CommandLine.h"

namespace simc {
namespace driver {

namespace {

void usage() {
    std::cerr << "usage: simc++ <file.inp|file.json> [options]\n"
                 "  -o, --output-dir DIR  write the outputs into DIR (default: the current directory)\n"
                 "  --run-name NAME       base name of the output files (default: the input file name without\n"
                 "                        its extension)\n"
                 "  --seed N              random seed (replaces random_seed of the input)\n"
                 "  --ngen N              number of events (replaces ngen of the input; N < 0: number of tries)\n"
                 "  --pipeline FILE       JSON file with a \"pipeline\" section (plug-in choice), merged over\n"
                 "                        the input's\n"
                 "  --settings FILE       JSON file with the sections \"materials\", \"detectors\" and\n"
                 "                        \"corrections\" (material model, detector configuration, the switches of\n"
                 "                        the default-mode corrections of Fortran bugs); read after the same\n"
                 "                        sections of the input\n"
                 "  --fortran-compat      compat mode: the exact behaviour of the Fortran SIMC (October 2026),\n"
                 "                        upstream 59ccdf6, known Fortran bugs kept (used for the bitwise validation)\n"
                 "  --threads N           event loop on N threads, 1..1024 (independent mt64 streams; a given\n"
                 "                        seed and N always give the same output; not with --fortran-compat or\n"
                 "                        rng ranlux). Default 1\n"
                 "  --tree-names MODE     hcana-style names of the hs*/ss* columns (H.gtr.dp, P.dc.x_fp, ...): alias\n"
                 "                        (default, TTree aliases), branches (real Double_t branches, for uproot or\n"
                 "                        RDataFrame) or simc (none)\n"
                 "  --data-dir DIR        data directory (optics maps, model tables, spectral functions, field maps)\n"
                 "  --infiles-dir DIR     directory in which the input's extra_dbase_file is looked for\n"
                 "  --quiet               silence the messages of the plug-ins\n"
                 "  --print-pipeline      print the resolved pipeline (JSON), then run\n"
                 "  --print-data-dir      print the default data directory (env SIMC_DATA_DIR overrides it) and exit\n"
                 "  -h, --help            print this help and exit\n";
}

std::string stem(const std::string& path) {
    std::string b = path.substr(path.find_last_of('/') == std::string::npos ? 0 : path.find_last_of('/') + 1);
    const auto dot = b.find_last_of('.');
    return dot == std::string::npos ? b : b.substr(0, dot);
}

bool endsWith(const std::string& s, const std::string& e) {
    return s.size() >= e.size() && s.compare(s.size() - e.size(), e.size(), e) == 0;
}

// STYLE.RET (D-097): the retired compat target and tree layout. The releases that still have them are named so that a
// user who needs the SIMC (January 2026) behaviour knows where to find it. Returns the message (no trailing newline).
const char* const kRetiredReleases =
    "the options --compat-target 294f662 and --tree-layout legacy are still in the releases v2.0-fortran59ccdf6 and "
    "v2.1-fortran59ccdf6, and the release v1.0-fortran294f662 reproduces SIMC (January 2026), 294f662, with its own tree "
    "layout";

std::string RetiredCompatTarget(const std::string& where) {
    return "simc++: " + where +
           " was removed: --fortran-compat always reproduces SIMC (October 2026), upstream 59ccdf6, and the compat "
           "target SIMC (January 2026), 294f662, is retired; " + kRetiredReleases;
}

std::string RetiredLegacyLayout(const std::string& where) {
    return "simc++: " + where +
           " was removed: the tree h10 has one layout, that of SIMC (October 2026), upstream 59ccdf6 (\"upstream\"); "
           "the SIMC (January 2026) layout is retired; " + kRetiredReleases;
}

bool readJson(const std::string& path, Json& j) {
    std::ifstream f(path);
    if (!f) return false;
    try {
        f >> j;
    } catch (const std::exception& e) {
        std::cerr << "simc++: " << path << ": " << e.what() << "\n";
        return false;
    }
    return true;
}

// Exit status "carry on" of the steps of CommandLineMain (the others are the program's exit codes 0-3).
constexpr int kContinue = -1;

// The command-line options that are not RunOptions fields (or that are merged into them later).
struct CliArgs {
    std::string input, outdir = ".", pipelineFile, runName, dataDir, infilesDir, settingsFile;
    bool quiet = false, printPipeline = false, compatFlag = false;
    bool namesFlag = false;
    TreeNames namesCli = TreeNames::Alias;
};

// The value of an option (argv[++i]); usage and exit status 1 if it is missing.
void next(int argc, char** argv, int& i, std::string& v) {
    if (i + 1 >= argc) { usage(); std::exit(1); }
    v = argv[++i];
}

// One command-line argument (argv[i]); option values advance i. Returns kContinue or the exit status.
int parseOneOption(int argc, char** argv, int& i, CliArgs& c, driver::RunOptions& opt) {
    const std::string a = argv[i];
    std::string v;
    if (a == "-o" || a == "--output-dir") next(argc, argv, i, c.outdir);
    else if (a == "--seed") { next(argc, argv, i, v); opt.override_seed = true; opt.seed = std::stol(v); }
    else if (a == "--ngen") { next(argc, argv, i, v); opt.override_ngen = true; opt.ngen = std::stol(v); }
    else if (a == "--pipeline") next(argc, argv, i, c.pipelineFile);
    else if (a == "--settings") next(argc, argv, i, c.settingsFile);   // task MSC.1
    else if (a == "--run-name") next(argc, argv, i, c.runName);
    else if (a == "--data-dir") next(argc, argv, i, c.dataDir);
    else if (a == "--infiles-dir") next(argc, argv, i, c.infilesDir);
    else if (a == "--quiet") c.quiet = true;
    else if (a == "--print-pipeline") c.printPipeline = true;
    else if (a == "--fortran-compat") c.compatFlag = true;
    else if (a == "--compat-target") {   // STYLE.RET (D-097): retired, refused whatever the value
        std::cerr << RetiredCompatTarget("--compat-target") << "\n";
        return 2;
    }
    else if (a == "--tree-layout") {   // STYLE.RET (D-097): only "upstream" (the one layout) is accepted
        next(argc, argv, i, v);
        if (v == "legacy") {
            std::cerr << RetiredLegacyLayout("--tree-layout legacy") << "\n";
            return 2;
        }
        if (v != "upstream") {
            std::cerr << "simc++: --tree-layout: the only layout is 'upstream', got '" << v << "'\n";
            return 1;
        }
    }
    else if (a == "--tree-names") {   // task OUT.1
        next(argc, argv, i, v);
        if (!ParseTreeNames(v, c.namesCli)) {
            std::cerr << "simc++: --tree-names: expected 'simc', 'alias' or 'branches', got '" << v << "'\n";
            return 1;
        }
        c.namesFlag = true;
    }
    else if (a == "--threads") {
        next(argc, argv, i, v);
        char* end = nullptr;
        const long n = std::strtol(v.c_str(), &end, 10);
        if (end == v.c_str() || *end != '\0' || n < 1 || n > 1024) {
            std::cerr << "simc++: --threads: expected an integer 1..1024, got '" << v << "'\n";
            return 1;
        }
        opt.threads = static_cast<int>(n);
    }
    else if (a == "--print-data-dir") { std::cout << DataRoot() << "\n"; return 0; }
    else if (a == "-h" || a == "--help") { usage(); return 0; }
    else if (!a.empty() && a[0] == '-') { usage(); return 1; }
    else if (c.input.empty()) c.input = a;
    else { usage(); return 1; }
    return kContinue;
}

// --- 1. the options
int parseOptions(int argc, char** argv, CliArgs& c, driver::RunOptions& opt) {
    for (int i = 1; i < argc; ++i)
        if (const int rc = parseOneOption(argc, argv, i, c, opt); rc != kContinue) return rc;
    if (c.input.empty()) { usage(); return 1; }
    return kContinue;
}

// JSON "output" section: the retired "layout" and the task OUT.1 "tree_names".
int readJsonOutputSection(const CliArgs& c, const Json& o, driver::RunOptions& opt) {
    if (!o.is_object()) {
        std::cerr << "simc++: input error: " << c.input << ": \"output\" must be a JSON object\n";
        return 2;
    }
    // STYLE.RET (D-097): "layout": "upstream" (the one layout) is accepted; "legacy" is retired
    if (o.contains("layout")) {
        if (o["layout"].is_string() && o["layout"].get<std::string>() == "legacy") {
            std::cerr << RetiredLegacyLayout(c.input + ": \"output\": {\"layout\": \"legacy\"}") << "\n";
            return 2;
        }
        if (!o["layout"].is_string() || o["layout"].get<std::string>() != "upstream") {
            std::cerr << "simc++: input error: " << c.input
                      << ": \"output\": {\"layout\"}: the only layout is \"upstream\"\n";
            return 2;
        }
    }
    // task OUT.1: "output": {"tree_names": "simc" | "alias" | "branches"}
    if (o.contains("tree_names") && (!o["tree_names"].is_string() ||
                                     !ParseTreeNames(o["tree_names"].get<std::string>(), opt.tree_names))) {
        std::cerr << "simc++: input error: " << c.input
                  << ": \"output\": {\"tree_names\"} must be \"simc\", \"alias\" or \"branches\"\n";
        return 2;
    }
    return kContinue;
}

// --- 2a. a SIMC++ JSON input: parameters + optional pipeline/run/output sections (and MSC.1 sections at the top level)
int readJsonInput(CliArgs& c, SimcParameters& params, Json& pipeline, driver::RunOptions& opt) {
    Json j;
    if (!readJson(c.input, j)) { std::cerr << "simc++: cannot read " << c.input << "\n"; return 2; }
    std::vector<std::string> warnings;
    try {
        FromJson(j.contains("parameters") ? j["parameters"] : Json::object(), params, &warnings);
    } catch (const std::invalid_argument& e) {   // rejected input (D-032: arm code 6)
        std::cerr << "simc++: input error: " << c.input << ": " << e.what() << "\n";
        return 2;
    }
    for (const auto& w : warnings) std::cerr << "simc++: warning: " << w << "\n";
    if (j.contains("pipeline")) pipeline = j["pipeline"];
    {   // task MSC.1: "materials", "detectors", "corrections" at the top level of the JSON input
        std::string err;
        if (!ParseDetectorOptions(j, opt.detectors, err)) {
            std::cerr << "simc++: input error: " << c.input << ": " << err << "\n";
            return 2;
        }
    }
    if (j.contains("run")) {
        if (c.runName.empty()) c.runName = j["run"].value("name", std::string());
        if (c.outdir == ".") c.outdir = j["run"].value("output_dir", c.outdir);
        opt.fortran_compat = j["run"].value("fortran_compat", false);
        if (j["run"].contains("compat_target")) {   // STYLE.RET (D-097): retired key
            std::cerr << RetiredCompatTarget(c.input + ": \"run\": {\"compat_target\"}") << "\n";
            return 2;
        }
    }
    if (j.contains("output")) return readJsonOutputSection(c, j["output"], opt);
    return kContinue;
}

// --- 2b. a Fortran .inp, read exactly like dbase.f (InpReader); the names it does not register are returned
int readInpInput(const CliArgs& c, SimcParameters& params, std::vector<std::string>& ignoredNames) {
    InpReader::Options ro;
    ro.infiles_dir = c.infilesDir;
    InpReader rd(params, ro);
    if (!rd.loadRun(c.input)) {
        for (const auto& e : rd.errors()) std::cerr << "simc++: input error: " << c.input << ": " << e << "\n";
        if (rd.errors().empty()) {
            // Say which file failed: the main input or the extra_dbase_file it names (looked up next to the
            // main input, or in --infiles-dir).
            std::cerr << "simc++: cannot read " << c.input << "\n";
            for (const auto& m : rd.messages()) std::cerr << "simc++:   " << m.text << "\n";
            if (!params.extra_dbase_file.empty())
                std::cerr << "simc++:   the input names extra_dbase_file='" << params.extra_dbase_file
                          << "': put that file next to the input, or give its folder with --infiles-dir DIR\n";
        }
        return 2;
    }
    for (const auto& m : rd.messages()) std::cout << m.text << "\n";   // CTP messages, like the Fortran
    ignoredNames = rd.notRegistered();
    if (!ignoredNames.empty()) {
        // D-065 W1: the Fortran ignores unregistered names silently (CTP registers them as dummy ints); a run
        // with legacy '.' names (targ.A, spec.e.P, ...) keeps the defaults of those variables. Same behaviour here,
        // but said loudly.
        std::cerr << "simc++: WARNING: " << ignoredNames.size()
                  << " input variable(s) are not SIMC variables and are IGNORED (legacy SIMC behaviour; their defaults are "
                     "used):\n  ";
        for (std::size_t i = 0; i < ignoredNames.size(); ++i)
            std::cerr << ignoredNames[i] << (i + 1 < ignoredNames.size() ? (i % 6 == 5 ? "\n  " : ", ") : "\n");
        std::cerr << "  Legacy '.' names (targ.A, spec.e.P, ...) must be converted to '%' names with "
                     "simc_gfortran/infiles/convert_inputfile.sh.\n";
    }
    return kContinue;
}

// --- 3. --pipeline overrides, merged key by key over the input's pipeline section; 3b. task MSC.1: --settings FILE
// ("materials", "detectors", "corrections"), over the input's
int readOverrideFiles(const CliArgs& c, Json& pipeline, driver::RunOptions& opt) {
    if (!c.pipelineFile.empty()) {
        Json j;
        if (!readJson(c.pipelineFile, j)) { std::cerr << "simc++: cannot read " << c.pipelineFile << "\n"; return 2; }
        const Json& sec = j.contains("pipeline") ? j["pipeline"] : j;
        for (auto it = sec.begin(); it != sec.end(); ++it) pipeline[it.key()] = it.value();
    }
    // --- 3b. task MSC.1: --settings FILE ("materials", "detectors", "corrections"), over the input's
    if (!c.settingsFile.empty()) {
        Json j;
        if (!readJson(c.settingsFile, j)) { std::cerr << "simc++: cannot read " << c.settingsFile << "\n"; return 2; }
        std::string err;
        if (!j.is_object() || !ParseDetectorOptions(j, opt.detectors, err)) {
            std::cerr << "simc++: input error: " << c.settingsFile << ": " << (err.empty() ? "expected a JSON object" : err)
                      << "\n";
            return 2;
        }
    }
    return kContinue;
}

// --- 4. run options (the run name defaults to the input file name without extension, as the Fortran)
int resolveRunOptions(const CliArgs& c, driver::RunOptions& opt) {
    opt.run_name = c.runName.empty() ? stem(c.input) : c.runName;
    opt.output_dir = c.outdir;
    opt.data_dir = c.dataDir;
    opt.quiet_stages = c.quiet;
    if (c.compatFlag) opt.fortran_compat = true;   // the CLI flag wins over the JSON
    if (c.namesFlag) opt.tree_names = c.namesCli;      // idem (task OUT.1)
    {   // task MSC.1: the material model must exist; the exact Fortran reproduction needs the SIMC model
        const std::string reg = MaterialModelRegistryName(opt.detectors.material_model);
        if (!Registry<IMaterialModel>::contains(reg)) {
            std::cerr << "simc++: input error: materials.model: unknown model '" << opt.detectors.material_model
                      << "' (known: simc)\n";
            return 2;
        }
        if (opt.fortran_compat && opt.detectors.material_model != "simc") {
            std::cerr << "simc++: input error: materials.model = '" << opt.detectors.material_model
                      << "' cannot be used with --fortran-compat (the Fortran reproduction needs the model \"simc\")\n";
            return 2;
        }
    }
    if (opt.threads > 1 && opt.fortran_compat) {  // refused before the run starts (also SimcRun::threadsRefusal)
        std::cerr << "simc++: --threads " << opt.threads
                  << " (more than one event-loop thread) cannot be used with --fortran-compat: the exact Fortran "
                     "reproduction needs the single random stream in the Fortran order (run with --threads 1)\n";
        return 2;
    }
    return kContinue;
}

// --- 5. the run
int executeRun(const CliArgs& c, const SimcParameters& params, const Json& pipeline, const driver::RunOptions& opt,
               const std::vector<std::string>& ignoredNames) {
    try {
        std::filesystem::create_directories(c.outdir);   // like the Fortran outfiles/, but created on demand
        driver::SimcRun run(params, pipeline, opt);
        run.initialise();
        if (c.printPipeline) std::cout << run.pipeline().toJson().dump(2) << "\n";
        const int nthreads = run.threadCount();
        if (nthreads > 1) {   // the parallel event loop (refused with a message for compat / ranlux)
            if (const std::string why = run.threadsRefusal(nthreads); !why.empty()) {
                std::cerr << "simc++: " << why << "\n";
                return 2;
            }
            run.runThreaded(nthreads);
        } else {
            while (!run.done()) run.step();
            run.finish();
        }
    } catch (const std::invalid_argument& e) {   // a configuration rejected at start-up (e.g. D-037 F9)
        std::cerr << "simc++: configuration error: " << e.what() << "\n";
        return 2;
    } catch (const std::exception& e) {
        std::cerr << "simc++: " << e.what() << "\n";
        if (!ignoredNames.empty())
            std::cerr << "simc++: note: the input has " << ignoredNames.size()
                      << " ignored variable(s) (listed above), so their defaults were used — the likely cause of this "
                         "STOP. Convert legacy '.' names with simc_gfortran/infiles/convert_inputfile.sh.\n";
        return 3;
    }
    return 0;
}

}  // namespace

// The simc++ program: parse the options, read the input (.inp or JSON), run, write the outputs. Exit status 0 on
// success, 1 for a command-line error, 2 for an unreadable or rejected input/configuration, 3 when the run stops
// (a Fortran STOP, a refused feature or any other error during the run).
int CommandLineMain(int argc, char** argv) {
    CliArgs c;
    driver::RunOptions opt;
    if (const int rc = parseOptions(argc, argv, c, opt); rc != kContinue) return rc;

    SimcParameters params;
    std::vector<std::string> ignoredNames;   // InpReader::notRegistered()
    Json pipeline = Json::object();
    const int rc = endsWith(c.input, ".json") ? readJsonInput(c, params, pipeline, opt)
                                              : readInpInput(c, params, ignoredNames);
    if (rc != kContinue) return rc;
    if (const int r = readOverrideFiles(c, pipeline, opt); r != kContinue) return r;
    if (const int r = resolveRunOptions(c, opt); r != kContinue) return r;
    return executeRun(c, params, pipeline, opt, ignoredNames);
}

}  // namespace driver
}  // namespace simc
