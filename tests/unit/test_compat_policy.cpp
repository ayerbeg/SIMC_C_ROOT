// tests/unit/test_compat_policy.cpp - task STYLE.R3: the compat policy object simc::CompatPolicy
// (include/simc/core/CompatPolicy.h).
//
//   test_compat_policy struct
//       the field table is complete (one row per bool of the struct, no duplicate key or field); Fortran() = every
//       field off, Corrected() = default-constructed = every field on; set(key) toggles exactly its field.
//   test_compat_policy setup
//       BuildRunSetup: compat -> every correction off (also when the input switches some on or off); default -> every
//       correction on; the JSON key "corrections": {"<key>": false} (driver::ParseDetectorOptions) switches exactly
//       that field off in the default mode and is ignored in compat mode; an unknown key is rejected.
//   test_compat_policy docs FORTRAN_DIFFERENCES.md DEVELOPER_CHAPTER.md USER_INPUTS.md
//       every id of every field is a row of FORTRAN_DIFFERENCES.md (a line "| <id>..."), every key is listed in the
//       developer-manual table ("| `<key>` |") and in the user manual ("`<key>`").
//   test_compat_policy alloff-json FILE
//       writes a --settings file with every correction off (regression_alloff_all_equals_compat_*).
// Exit status: 0 pass, 1 fail, 2 usage, 77 a document is missing.
#include <cstdio>
#include <fstream>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "simc/core/CompatPolicy.h"
#include "simc/core/Json.h"
#include "simc/core/RunSetup.h"
#include "simc/core/SimcParameters.h"
#include "simc/driver/DetectorConfig.h"
#include "simc/setup/SetupBuilder.h"

using simc::CompatPolicy;

namespace {

int failures = 0;

void check(bool ok, const std::string& what) {
    if (!ok) {
        ++failures;
        std::printf("FAIL: %s\n", what.c_str());
    }
}

// The values of every field, in table order.
std::vector<bool> values(const CompatPolicy& p) {
    std::vector<bool> v;
    for (const auto& f : CompatPolicy::Fields()) v.push_back(p.*(f.member));
    return v;
}

bool allEqual(const CompatPolicy& p, bool b) {
    for (bool v : values(p))
        if (v != b) return false;
    return true;
}

// Exactly the field `key` differs from `all`.
bool onlyKeyIs(const CompatPolicy& p, const std::string& key, bool keyValue, bool others) {
    for (const auto& f : CompatPolicy::Fields()) {
        const bool want = key == f.key ? keyValue : others;
        if (p.*(f.member) != want) return false;
    }
    return true;
}

int testStruct() {
    const auto& F = CompatPolicy::Fields();
    // The struct holds only bools: its size is the number of fields. A field added to the struct but not to Fields()
    // would stay true in compat mode; this catches it.
    check(sizeof(CompatPolicy) == F.size() * sizeof(bool),
          "sizeof(CompatPolicy) = " + std::to_string(sizeof(CompatPolicy)) + " bytes but Fields() has " +
              std::to_string(F.size()) + " rows (a field is missing from the table)");
    std::set<std::string> keys;
    for (const auto& f : F) {
        check(keys.insert(f.key).second, std::string("duplicate key ") + f.key);
        check(!f.ids.empty(), std::string("no FORTRAN_DIFFERENCES id for ") + f.key);
    }
    // two rows pointing to the same member: setting one key would change another key's value
    for (std::size_t i = 0; i < F.size(); ++i)
        for (std::size_t j = i + 1; j < F.size(); ++j)
            check(F[i].member != F[j].member, std::string("keys ") + F[i].key + " and " + F[j].key + " share a field");
    check(allEqual(CompatPolicy{}, true), "default-constructed CompatPolicy: every correction on");
    check(allEqual(CompatPolicy::Corrected(), true), "Corrected(): every correction on");
    check(allEqual(CompatPolicy::Fortran(), false), "Fortran(): every correction off");
    check(allEqual(CompatPolicy::ForMode(true), false) && allEqual(CompatPolicy::ForMode(false), true), "ForMode()");
    check(CompatPolicy::Fortran().offKeys().size() == F.size() && CompatPolicy{}.offKeys().empty(), "offKeys()");
    for (const auto& f : F) {
        CompatPolicy p;
        check(p.set(f.key, false) && onlyKeyIs(p, f.key, false, true), std::string("set(") + f.key + ", false)");
        CompatPolicy q = CompatPolicy::Fortran();
        check(q.set(f.key, true) && onlyKeyIs(q, f.key, true, false), std::string("set(") + f.key + ", true)");
        check(CompatPolicy::Find(f.key) == &f, std::string("Find(") + f.key + ")");
    }
    CompatPolicy p;
    check(!p.set("no_such_correction", false) && allEqual(p, true), "set() of an unknown key changes nothing");
    std::printf("struct: %zu corrections\n", F.size());
    return failures ? 1 : 0;
}

simc::RunSetup build(bool compat, const simc::DetectorOptions& d) {
    simc::SetupOptions o;
    o.fortran_compat = compat;
    o.detectors = d;
    try {
        return simc::BuildRunSetup(simc::SimcParameters{}, o);
    } catch (const std::exception& e) {
        // the default parameters are not a complete run; the corrections are set before any check
        std::printf("note: BuildRunSetup threw (%s)\n", e.what());
        throw;
    }
}

int testSetup() {
    const simc::DetectorOptions none;
    check(allEqual(build(false, none).corrections, true), "BuildRunSetup default mode: every correction on");
    check(allEqual(build(true, none).corrections, false), "BuildRunSetup compat mode: every correction off");
    simc::RunSetup r;
    r.setFortranCompat(true);
    check(r.fortran_compat && allEqual(r.corrections, false), "RunSetup::setFortranCompat(true)");
    r.setFortranCompat(false);
    check(!r.fortran_compat && allEqual(r.corrections, true), "RunSetup::setFortranCompat(false)");
    for (const auto& f : CompatPolicy::Fields()) {
        simc::DetectorOptions d;
        std::string err;
        const simc::Json j = simc::Json::parse(std::string("{\"corrections\": {\"") + f.key + "\": false}}");
        check(simc::driver::ParseDetectorOptions(j, d, err), std::string("parse corrections.") + f.key + ": " + err);
        check(onlyKeyIs(build(false, d).corrections, f.key, false, true),
              std::string("default mode: corrections.") + f.key + " = false switches exactly that field off");
        check(allEqual(build(true, d).corrections, false),
              std::string("compat mode ignores corrections.") + f.key);
        // the run-log lines: default mode, the note of the switched-off key; compat mode, one line that the section
        // is ignored (DOCREV.3)
        const std::vector<std::string> lines = simc::driver::CorrectionsLogLines(d, false);
        check(lines.size() == 1 && lines[0] == std::string("corrections.") + f.key + " = false",
              std::string("run-log note for corrections.") + f.key);
        const std::vector<std::string> compatLines = simc::driver::CorrectionsLogLines(d, true);
        check(compatLines.size() == 1 && compatLines[0].find("ignored in compat mode") != std::string::npos,
              std::string("compat run log: corrections section ignored (") + f.key + ")");
        simc::DetectorOptions t;
        const simc::Json jt = simc::Json::parse(std::string("{\"corrections\": {\"") + f.key + "\": true}}");
        check(simc::driver::ParseDetectorOptions(jt, t, err) && allEqual(build(false, t).corrections, true),
              std::string("corrections.") + f.key + " = true keeps the default");
    }
    check(simc::driver::CorrectionsLogLines(none, false).empty() &&
              simc::driver::CorrectionsLogLines(none, true).empty(),
          "no corrections section: no run-log line in either mode");
    {
        simc::DetectorOptions d;
        std::string err;
        check(!simc::driver::ParseDetectorOptions(simc::Json::parse("{\"corrections\": {\"no_such\": false}}"), d, err) &&
                  err.find("unknown key 'no_such'") != std::string::npos,
              "unknown corrections key rejected (" + err + ")");
        check(!simc::driver::ParseDetectorOptions(
                  simc::Json::parse("{\"corrections\": {\"pass_cuts_hadron_delta\": 0}}"), d, err),
              "non-boolean corrections value rejected");
    }
    std::printf("setup: %zu keys\n", CompatPolicy::Fields().size());
    return failures ? 1 : 0;
}

bool readFile(const std::string& path, std::string& out) {
    std::ifstream in(path);
    if (!in) return false;
    std::stringstream ss;
    ss << in.rdbuf();
    out = ss.str();
    return true;
}

int testDocs(const std::string& diffPath, const std::string& devPath, const std::string& userPath) {
    std::string diff, dev, user;
    if (!readFile(diffPath, diff) || !readFile(devPath, dev) || !readFile(userPath, user)) {
        std::printf("SKIP: a document is missing (%s, %s, %s)\n", diffPath.c_str(), devPath.c_str(), userPath.c_str());
        return 77;
    }
    for (const auto& f : CompatPolicy::Fields()) {
        for (const auto& id : f.ids)
            check(diff.find("\n| " + id) != std::string::npos,
                  std::string(f.key) + ": id '" + id + "' is not a row of " + diffPath);
        check(dev.find(std::string("| `") + f.key + "` |") != std::string::npos,
              std::string(f.key) + ": not in the correction table of " + devPath);
        check(user.find(std::string("`") + f.key + "`") != std::string::npos,
              std::string(f.key) + ": not listed in " + userPath);
    }
    std::printf("docs: %zu corrections checked\n", CompatPolicy::Fields().size());
    return failures ? 1 : 0;
}

}  // namespace

int main(int argc, char** argv) {
    const std::string what = argc > 1 ? argv[1] : "";
    int rc = 2;
    if (what == "struct") rc = testStruct();
    else if (what == "setup") rc = testSetup();
    else if (what == "docs" && argc == 5) rc = testDocs(argv[2], argv[3], argv[4]);
    else if (what == "alloff-json" && argc == 3) {   // a --settings file with every correction off
        std::ofstream o(argv[2]);
        o << "{\"corrections\": {";
        bool first = true;
        for (const auto& f : CompatPolicy::Fields()) {
            o << (first ? "" : ", ") << "\"" << f.key << "\": false";
            first = false;
        }
        o << "}}\n";
        rc = o ? 0 : 1;
    }
    else std::printf("usage: test_compat_policy struct | setup | docs DIFFERENCES.md DEV.md USER.md | alloff-json FILE\n");
    if (rc == 0) std::printf("PASS\n");
    return rc;
}
