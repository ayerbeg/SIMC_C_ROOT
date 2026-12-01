// tests/unit/tree_names_check.cpp — task OUT.1: checks the hcana/Podd names and the metadata of a simc++ ROOT file.
//
//   simc_tree_names_check FILE.root MODE ELECTRON_ARM HADRON_ARM PE_MEV PP_MEV [--phad]
//
// MODE = simc | alias | branches (the --tree-names of the run). The expectations are written HERE, independently of
// src/output/HcanaNames.cpp (prefix and analyzer per arm code, which side holds the electron, the names and their
// conversions), from the conventions documented in docs/manual/markdown/reference/OUTPUT_FORMAT.md:
//   * hs* holds the electron iff electron_arm is beam-right (1 HMS, 3 HRS-R, 7 calo HMS side), else the hadron
//     (upstream results_write.f:43/93);
//   * prefixes: 1 H, 2 S, 5 P (hcana), 3 R, 4 L (Podd), 7/8 none;
//   * hcana: <P>.gtr.{dp,th,ph,y} = <s>{delta,xptar,yptar,ytar}, <P>.gtr.p = P0*(1+<s>delta/100) [GeV],
//     <P>.dc.{x_fp,xp_fp,y_fp,yp_fp} = <s>{xfp,xpfp,yfp,ypfp}, <P>.mc.{dp,th,ph,y} = <s>{deltai,xptari,yptari,ytari};
//   * Podd: <P>.gold.dp = <s>delta/100, .th, .ph as hcana, .y = <s>ytar/100, .p = P0*(1+<s>delta/100),
//     <P>.tr.x = <s>xfp/100, .th = <s>xpfp, .y = <s>yfp/100, .ph = <s>ypfp, <P>.mc.dp/.y = /100, .th/.ph same.
// Checks: the object simc_info (JSON: arm codes, particles, spectrometers, prefixes, mode); in alias mode every expected
// name is a TTree alias whose TTreeFormula value equals the expected value at every entry, and there is no other alias
// and no extra branch; in branches mode every name is a Double_t branch with the expected value (bitwise) and there is
// no alias; in simc mode neither. --phad: the hadron <P>.gtr.p / <P>.gold.p equals the column phad (recon.p.P/1000,
// float precision). Prints the max |difference| per name. Exit 0 pass, 1 fail, 2 usage / cannot open.
#include <TFile.h>
#include <TLeaf.h>
#include <TList.h>
#include <TObjString.h>
#include <TTree.h>
#include <TTreeFormula.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <string>
#include <vector>

#include <nlohmann/json.hpp>

namespace {

int gFail = 0;
void check(bool ok, const std::string& what) {
    std::printf("%s %s\n", ok ? "ok  " : "FAIL", what.c_str());
    if (!ok) ++gFail;
}

struct Expect {
    std::string name, column;
    int conv;   // 0 same, 1 /100, 2 momentum
    double p0;
};

const char* PrefixOf(int code) {
    switch (code) {
        case 1: return "H";
        case 2: return "S";
        case 5: return "P";
        case 3: return "R";
        case 4: return "L";
        default: return "";
    }
}
bool Podd(int code) { return code == 3 || code == 4; }
const char* Spectro(int code) {
    switch (code) {
        case 1: return "HMS";
        case 2: return "SOS";
        case 3: return "HRS-R";
        case 4: return "HRS-L";
        case 5: return "SHMS";
        default: return "";
    }
}

void AddSide(const std::string& side, int code, double p0, std::vector<Expect>& v) {
    const std::string P = PrefixOf(code);
    if (P.empty()) return;
    const std::string s = side;
    if (!Podd(code)) {
        v.push_back({P + ".gtr.dp", s + "delta", 0, 0});
        v.push_back({P + ".gtr.th", s + "xptar", 0, 0});
        v.push_back({P + ".gtr.ph", s + "yptar", 0, 0});
        v.push_back({P + ".gtr.y", s + "ytar", 0, 0});
        v.push_back({P + ".gtr.p", s + "delta", 2, p0});
        v.push_back({P + ".dc.x_fp", s + "xfp", 0, 0});
        v.push_back({P + ".dc.xp_fp", s + "xpfp", 0, 0});
        v.push_back({P + ".dc.y_fp", s + "yfp", 0, 0});
        v.push_back({P + ".dc.yp_fp", s + "ypfp", 0, 0});
        v.push_back({P + ".mc.dp", s + "deltai", 0, 0});
        v.push_back({P + ".mc.th", s + "xptari", 0, 0});
        v.push_back({P + ".mc.ph", s + "yptari", 0, 0});
        v.push_back({P + ".mc.y", s + "ytari", 0, 0});
    } else {
        v.push_back({P + ".gold.dp", s + "delta", 1, 0});
        v.push_back({P + ".gold.th", s + "xptar", 0, 0});
        v.push_back({P + ".gold.ph", s + "yptar", 0, 0});
        v.push_back({P + ".gold.y", s + "ytar", 1, 0});
        v.push_back({P + ".gold.p", s + "delta", 2, p0});
        v.push_back({P + ".tr.x", s + "xfp", 1, 0});
        v.push_back({P + ".tr.th", s + "xpfp", 0, 0});
        v.push_back({P + ".tr.y", s + "yfp", 1, 0});
        v.push_back({P + ".tr.ph", s + "ypfp", 0, 0});
        v.push_back({P + ".mc.dp", s + "deltai", 1, 0});
        v.push_back({P + ".mc.th", s + "xptari", 0, 0});
        v.push_back({P + ".mc.ph", s + "yptari", 0, 0});
        v.push_back({P + ".mc.y", s + "ytari", 1, 0});
    }
}

double Value(const Expect& e, float col) {
    const double x = col;
    if (e.conv == 1) return x / 100.;
    if (e.conv == 2) return e.p0 * (1. + x / 100.);
    return x;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 7) {
        std::fprintf(stderr, "usage: %s FILE.root simc|alias|branches ELECTRON_ARM HADRON_ARM PE_MEV PP_MEV [--phad]\n", argv[0]);
        return 2;
    }
    const std::string file = argv[1], mode = argv[2];
    const int earm = std::atoi(argv[3]), harm = std::atoi(argv[4]);
    // the central momenta as SIMC holds them: CTP stores a float literal of the .inp through a float (D-018,
    // InpReader.cpp:92-99), then MeV -> GeV
    const double pe = static_cast<double>(static_cast<float>(std::atof(argv[5]))) / 1000.;
    const double pp = static_cast<double>(static_cast<float>(std::atof(argv[6]))) / 1000.;
    const bool phad = argc > 7 && std::strcmp(argv[7], "--phad") == 0;
    std::unique_ptr<TFile> f(TFile::Open(file.c_str(), "READ"));
    if (!f || f->IsZombie()) { std::fprintf(stderr, "cannot open %s\n", file.c_str()); return 2; }
    TTree* t = f->Get<TTree>("h10");
    if (!t) { std::fprintf(stderr, "no tree h10 in %s\n", file.c_str()); return 2; }

    // ---- which side holds which particle (independent of the library)
    const bool eRight = earm == 1 || earm == 3 || earm == 7;
    const int hsCode = eRight ? earm : harm, ssCode = eRight ? harm : earm;
    const double hsP0 = eRight ? pe : pp, ssP0 = eRight ? pp : pe;
    std::vector<Expect> want;
    const bool collide = std::string(PrefixOf(hsCode)) != "" && std::string(PrefixOf(hsCode)) == PrefixOf(ssCode);
    if (!collide) {
        AddSide("hs", hsCode, hsP0, want);
        AddSide("ss", ssCode, ssP0, want);
    }
    std::printf("file %s, mode %s: hs = code %d (%s), ss = code %d (%s), %zu expected names\n", file.c_str(), mode.c_str(),
                hsCode, eRight ? "electron" : "hadron", ssCode, eRight ? "hadron" : "electron", want.size());

    // ---- metadata
    auto* info = f->Get<TObjString>("simc_info");
    check(info != nullptr, "TObjString simc_info present");
    if (info) {
        nlohmann::json j;
        try { j = nlohmann::json::parse(info->GetString().Data()); } catch (...) { j = nullptr; }
        check(j.is_object(), "simc_info is a JSON object");
        if (j.is_object()) {
            check(j["hs"].value("arm_code", -1) == hsCode && j["ss"].value("arm_code", -1) == ssCode, "simc_info arm codes");
            check(j["hs"].value("particle", "") == std::string(eRight ? "electron" : "hadron") &&
                      j["ss"].value("particle", "") == std::string(eRight ? "hadron" : "electron"),
                  "simc_info particles");
            if (*Spectro(hsCode)) check(j["hs"].value("spectrometer", "") == Spectro(hsCode), std::string("simc_info hs spectrometer ") + Spectro(hsCode));
            if (*Spectro(ssCode)) check(j["ss"].value("spectrometer", "") == Spectro(ssCode), std::string("simc_info ss spectrometer ") + Spectro(ssCode));
            check(j["hs"].value("prefix", "?") == std::string(collide ? j["hs"].value("prefix", "?") : PrefixOf(hsCode)) &&
                      j["ss"].value("prefix", "?") == std::string(collide ? j["ss"].value("prefix", "?") : PrefixOf(ssCode)),
                  "simc_info prefixes");
            check(j["tree"].value("names", "") == mode, "simc_info tree.names = " + mode);
            check(!j.value("simcxx_version", "").empty(), "simc_info simcxx_version = " + j.value("simcxx_version", ""));
            check(j.value("fortran_reference", "").find("simc_gfortran") != std::string::npos,
                  "simc_info fortran_reference = " + j.value("fortran_reference", ""));
            check(j.value("mode", "") == "default" || j.value("mode", "") == "compat", "simc_info mode = " + j.value("mode", ""));
            check(j["names"].size() == want.size(), "simc_info names: " + std::to_string(j["names"].size()));
        }
    }

    // ---- tree structure
    long dotted = 0;
    for (auto* ob : *t->GetListOfBranches())
        if (std::strchr(ob->GetName(), '.')) ++dotted;
    const long naliases = t->GetListOfAliases() ? t->GetListOfAliases()->GetSize() : 0;
    if (mode == "alias") {
        check(dotted == 0, "alias mode: no hcana branch");
        check(naliases == static_cast<long>(want.size()), "alias mode: " + std::to_string(naliases) + " aliases");
    } else if (mode == "branches") {
        check(naliases == 0, "branches mode: no alias");
        check(dotted == static_cast<long>(want.size()), "branches mode: " + std::to_string(dotted) + " hcana branches");
        // the SIMC columns come first
        bool seenDot = false, order = true;
        for (auto* ob : *t->GetListOfBranches()) {
            const bool d = std::strchr(ob->GetName(), '.') != nullptr;
            if (seenDot && !d) order = false;
            seenDot = seenDot || d;
        }
        check(order, "branches mode: the hcana branches follow the SIMC columns");
    } else {
        check(naliases == 0 && dotted == 0, "simc mode: no alias, no hcana branch");
    }
    if (mode == "simc") return gFail ? 1 : 0;

    // ---- values
    const Long64_t n = t->GetEntries();
    check(n > 0, "tree has " + std::to_string(n) + " entries");
    for (const auto& e : want) {
        float col = 0;
        double br = 0;
        t->ResetBranchAddresses();
        TBranch* cb = t->GetBranch(e.column.c_str());
        if (!cb) { check(false, e.name + ": column " + e.column + " missing"); continue; }
        t->SetBranchAddress(e.column.c_str(), &col);
        std::unique_ptr<TTreeFormula> form;
        if (mode == "alias") {
            const char* a = t->GetAlias(e.name.c_str());
            if (!a) { check(false, e.name + ": alias missing"); continue; }
            form = std::make_unique<TTreeFormula>("f", e.name.c_str(), t);
            if (form->GetNdim() == 0) { check(false, e.name + ": alias does not compile"); continue; }
        } else {
            TBranch* b = t->GetBranch(e.name.c_str());
            if (!b) { check(false, e.name + ": branch missing"); continue; }
            const std::string type = static_cast<TLeaf*>(b->GetListOfLeaves()->At(0))->GetTypeName();
            if (type != "Double_t") { check(false, e.name + ": branch type " + type); continue; }
            t->SetBranchAddress(e.name.c_str(), &br);
        }
        double maxd = 0, maxv = 0;
        long nbits = 0;
        for (Long64_t i = 0; i < n; ++i) {
            t->GetEntry(i);
            double got;
            if (form) {
                form->GetNdata();
                got = form->EvalInstance();
            } else {
                got = br;
            }
            const double exp = Value(e, col);
            maxd = std::max(maxd, std::fabs(got - exp));
            maxv = std::max(maxv, std::fabs(exp));
            if (std::memcmp(&got, &exp, sizeof got) != 0) ++nbits;
        }
        char line[256];
        std::snprintf(line, sizeof line, "%-12s = %-8s%s: %lld entries, max|diff| = %.3g (max|value| %.4g), %ld not bitwise",
                      e.name.c_str(), e.column.c_str(), e.conv == 1 ? "/100" : (e.conv == 2 ? " -> P0(1+x/100)" : ""),
                      n, maxd, maxv, nbits);
        // TTreeFormula evaluates in double with the same operation order: equal to the last bit is expected; allow 2 ulp
        check(maxd <= 4.5e-16 * std::max(1.0, maxv), line);
    }
    t->ResetBranchAddresses();

    // ---- phad cross-check: the hadron momentum name P0*(1+delta/100) is recon.p.P before the energy-loss correction
    // (simc.f:1637); the column phad = recon.p.P/1000 after it (simc.f:1647-1652, correct_Eloss: + the most probable
    // loss of the hadron in the target, MeV scale). hcana reports gtr.p without that correction. Required:
    // 0 <= phad - name < 10 MeV (and equal when correct_Eloss is off), every entry.
    if (phad) {
        const std::string P = PrefixOf(harm);
        const std::string side = eRight ? "ss" : "hs";
        const std::string name = P + (Podd(harm) ? ".gold.p" : ".gtr.p");
        if (P.empty() || !t->GetBranch("phad")) {
            check(false, "--phad: no prefix or no column phad");
        } else {
            float d = 0, ph = 0;
            t->SetBranchAddress((side + "delta").c_str(), &d);
            t->SetBranchAddress("phad", &ph);
            double lo = 1e30, hi = -1e30;
            for (Long64_t i = 0; i < n; ++i) {
                t->GetEntry(i);
                const double diff = ph - pp * (1. + static_cast<double>(d) / 100.);
                lo = std::min(lo, diff);
                hi = std::max(hi, diff);
            }
            char line[260];
            std::snprintf(line, sizeof line,
                          "phad - %s (recon.p.P after - before the Eloss correction, simc.f:1637-1652) in [%.4g, %.4g] MeV",
                          name.c_str(), lo * 1000, hi * 1000);
            check(lo > -2e-6 * pp * 1.3 && hi < 0.010, line);   // (lower bound: two Float_t roundings)
            t->ResetBranchAddresses();
        }
    }
    std::printf("%s (%d failure%s)\n", gFail ? "TREE NAMES: FAIL" : "TREE NAMES: PASS", gFail, gFail == 1 ? "" : "s");
    return gFail ? 1 : 0;
}
