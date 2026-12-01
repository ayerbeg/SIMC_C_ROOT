// src/output/HcanaNames.cpp — see include/simc/output/HcanaNames.h (task OUT.1).
// The spectrometer / particle of the SIMC columns hs* and ss*, the hcana (Hall C) and Podd (Hall A) names of those
// columns, and the output metadata (ROOT object simc_info, summary.json "output_info").
//
// SIMC side: the hs/ss choice is made on electron_arm only (upstream results_write.f:43/93; 294f662 results_write.f:
// 64/89): electron arm beam-right (HMS, HRS-R, calorimeter HMS side) -> hs = electron, ss = hadron; otherwise hs = hadron,
// ss = electron. ElectronArmSide() (NtupleLayout.cpp) is that test; this file only follows it.
// Analyzer side (local sources, /home/.../hcana at the time of OUT.1):
//   hcana: apparatus names H/P/S = HMS/SHMS/SOS (src/THcHallCSpectrometer.cxx:7, src/THcDummySpectrometer.cxx:18);
//          golden-track variables x,y,th,ph,dp,p (podd/Podd/THaGoldenTrack.cxx:69-81), filled from
//          track->SetTarget(0, ytar*100 [cm], xptar, yptar), SetDp(delta*100 [%]), p = pcentral*(1+dp/100) [GeV]
//          (src/THcDC.cxx:678-681); DC golden track at the focal plane x_fp, y_fp, xp_fp, yp_fp in cm and slopes
//          (src/THcDC.cxx:424-427, 700-706); the DC detector is "dc" (examples/hodtest.C:42).
//   Podd:  HRS apparatus names L/R (podd/examples/setup.C:10/21), golden track "<arm>.gold"
//          (podd/tests/integration/replay.cxx:72); THaVDC::CalcTargetCoords: dp = fraction, y in m, p = pcentral*(1+dp)
//          (podd/HallA/THaVDC.cxx:917-976); tr.x/y (m), tr.th/ph (slopes) in the transport frame
//          (podd/Podd/THaSpectrometer.cxx:211-215, podd/HallA/THaVDC.cxx:882-913).
#include "simc/output/HcanaNames.h"

#include <cstdio>
#include <optional>

#include "simc/core/SpectrometerId.h"
#include "simc/core/Version.h"
#include "simc/output/NtupleLayout.h"

namespace simc {

namespace {

struct PrefixInfo {
    const char* prefix;
    Analyzer analyzer;
};

// The analyzer apparatus of each spectrometer (none for the calorimeters: NPS is analysed by a separate library,
// not in the hcana sources).
PrefixInfo PrefixOf(SpectrometerId id) {
    switch (id) {
        case SpectrometerId::HMS: return {"H", Analyzer::Hcana};
        case SpectrometerId::SHMS: return {"P", Analyzer::Hcana};
        case SpectrometerId::SOS: return {"S", Analyzer::Hcana};
        case SpectrometerId::HRSR: return {"R", Analyzer::Podd};
        case SpectrometerId::HRSL: return {"L", Analyzer::Podd};
        case SpectrometerId::CALO_HMS_SIDE:
        case SpectrometerId::CALO_SHMS_SIDE: return {"", Analyzer::None};
    }
    return {"", Analyzer::None};
}

ArmNaming MakeSide(const char* side, int code, const char* particle) {
    ArmNaming a;
    a.side = side;
    a.arm_code = code;
    a.particle = particle;
    const std::optional<SpectrometerId> id = SpectrometerFromCode(code);
    if (!id) {
        a.spectrometer = "unknown";
        a.key = "unknown";
        return a;
    }
    a.spectrometer = Label(*id);
    a.key = Key(*id);
    a.beam_right = IsBeamRight(*id);
    const PrefixInfo p = PrefixOf(*id);
    a.prefix = p.prefix;
    a.analyzer = p.analyzer;
    return a;
}

std::string Num17(double v) {
    char b[40];
    std::snprintf(b, sizeof b, "%.17g", v);
    return b;
}

std::string Expr(const std::string& col, NameConversion c, double p0) {
    switch (c) {
        case NameConversion::Same: return col;
        case NameConversion::Div100: return col + "/100.";
        case NameConversion::Momentum: return Num17(p0) + "*(1.+" + col + "/100.)";
    }
    return col;
}

// The names of one side, in the order: reconstructed target, focal plane, truth.
void AddSide(const ArmNaming& a, double p0_GeV, std::vector<HcanaName>& out) {
    if (a.prefix.empty()) return;
    const std::string P = a.prefix + ".";
    const std::string s = a.side;
    auto add = [&](std::string name, std::string col, NameConversion c, const char* units, const char* meaning,
                   const char* source, bool truth) {
        HcanaName n;
        n.name = P + name;
        n.column = s + col;
        n.conv = c;
        n.p0 = c == NameConversion::Momentum ? p0_GeV : 0.0;
        n.expr = Expr(n.column, c, n.p0);
        n.units = units;
        n.meaning = meaning;
        n.source = source;
        n.truth = truth;
        out.push_back(n);
    };
    using C = NameConversion;
    if (a.analyzer == Analyzer::Hcana) {
        const char* gtr = "hcana podd/Podd/THaGoldenTrack.cxx:69-81 + src/THcDC.cxx:678-679";
        const char* dc = "hcana src/THcDC.cxx:424-427, 700-706";
        add("gtr.dp", "delta", C::Same, "%", "momentum deviation from the central momentum", gtr, false);
        add("gtr.th", "xptar", C::Same, "rad (slope dx/dz)", "x'tar, dispersive (vertical) angle", gtr, false);
        add("gtr.ph", "yptar", C::Same, "rad (slope dy/dz)", "y'tar, non-dispersive (horizontal) angle", gtr, false);
        add("gtr.y", "ytar", C::Same, "cm", "ytar, horizontal position at the target", gtr, false);
        add("gtr.p", "delta", C::Momentum, "GeV/c", "momentum = P0*(1+dp/100)",
            "hcana src/THcDC.cxx:680; SIMC simc.f:1637/1833", false);
        add("dc.x_fp", "xfp", C::Same, "cm", "x at the focal plane (dispersive)", dc, false);
        add("dc.xp_fp", "xpfp", C::Same, "rad (slope dx/dz)", "x' at the focal plane", dc, false);
        add("dc.y_fp", "yfp", C::Same, "cm", "y at the focal plane", dc, false);
        add("dc.yp_fp", "ypfp", C::Same, "rad (slope dy/dz)", "y' at the focal plane", dc, false);
        add("mc.dp", "deltai", C::Same, "%", "generated delta (SIMC truth)", "SIMC++ (no hcana equivalent)", true);
        add("mc.th", "xptari", C::Same, "rad (slope dx/dz)", "generated x'tar (SIMC truth)", "SIMC++ (no hcana equivalent)", true);
        add("mc.ph", "yptari", C::Same, "rad (slope dy/dz)", "generated y'tar (SIMC truth)", "SIMC++ (no hcana equivalent)", true);
        add("mc.y", "ytari", C::Same, "cm", "generated ytar (SIMC truth)", "SIMC++ (no hcana equivalent)", true);
    } else if (a.analyzer == Analyzer::Podd) {
        const char* gold = "Podd podd/Podd/THaGoldenTrack.cxx:69-81 + podd/HallA/THaVDC.cxx:956-975";
        const char* tr = "Podd podd/Podd/THaSpectrometer.cxx:211-215 + podd/HallA/THaVDC.cxx:882-913";
        add("gold.dp", "delta", C::Div100, "fraction", "momentum deviation (dp = delta[%]/100)", gold, false);
        add("gold.th", "xptar", C::Same, "rad (slope dx/dz)", "x'tar, dispersive (vertical) angle", gold, false);
        add("gold.ph", "yptar", C::Same, "rad (slope dy/dz)", "y'tar, non-dispersive (horizontal) angle", gold, false);
        add("gold.y", "ytar", C::Div100, "m", "ytar, horizontal position at the target (cm/100)", gold, false);
        add("gold.p", "delta", C::Momentum, "GeV/c", "momentum = P0*(1+dp)",
            "Podd podd/HallA/THaVDC.cxx:965; SIMC simc.f:1637/1833", false);
        add("tr.x", "xfp", C::Div100, "m", "x at the focal plane, transport frame (cm/100)", tr, false);
        add("tr.th", "xpfp", C::Same, "rad (slope dx/dz)", "x' at the focal plane, transport frame", tr, false);
        add("tr.y", "yfp", C::Div100, "m", "y at the focal plane, transport frame (cm/100)", tr, false);
        add("tr.ph", "ypfp", C::Same, "rad (slope dy/dz)", "y' at the focal plane, transport frame", tr, false);
        add("mc.dp", "deltai", C::Div100, "fraction", "generated delta (SIMC truth, /100)", "SIMC++ (no Podd equivalent)", true);
        add("mc.th", "xptari", C::Same, "rad (slope dx/dz)", "generated x'tar (SIMC truth)", "SIMC++ (no Podd equivalent)", true);
        add("mc.ph", "yptari", C::Same, "rad (slope dy/dz)", "generated y'tar (SIMC truth)", "SIMC++ (no Podd equivalent)", true);
        add("mc.y", "ytari", C::Div100, "m", "generated ytar (SIMC truth, cm/100)", "SIMC++ (no Podd equivalent)", true);
    }
}

const char* AnalyzerKey(Analyzer a) {
    switch (a) {
        case Analyzer::Hcana: return "hcana";
        case Analyzer::Podd: return "podd";
        case Analyzer::None: break;
    }
    return "none";
}

}  // namespace

OutputNaming BuildOutputNaming(const RunSetup& s) {
    const SimcParameters& p = s.params;
    OutputNaming n;
    // upstream results_write.f:43/93 (294f662: l.64/89) through ElectronArmSide(): the electron is in hs* when its arm
    // is beam-right; any other (known) code puts the hadron in hs*. An unknown electron code leaves columns 1-24
    // unfilled (the Fortran writes nothing there): both sides "unknown".
    const ArmSide side = ElectronArmSide(p.electron_arm);
    double p0_hs = 0, p0_ss = 0;
    if (side == ArmSide::ElectronRight) {
        n.hs = MakeSide("hs", p.electron_arm, "electron");
        n.ss = MakeSide("ss", p.hadron_arm, "hadron");
        p0_hs = p.spec.e.P / 1000.;
        p0_ss = p.spec.p.P / 1000.;
    } else if (side == ArmSide::ElectronLeft) {
        n.hs = MakeSide("hs", p.hadron_arm, "hadron");
        n.ss = MakeSide("ss", p.electron_arm, "electron");
        p0_hs = p.spec.p.P / 1000.;
        p0_ss = p.spec.e.P / 1000.;
    } else {
        n.hs = MakeSide("hs", 0, "unknown");
        n.ss = MakeSide("ss", 0, "unknown");
        n.notes.push_back("electron_arm " + std::to_string(p.electron_arm) +
                          " is not a spectrometer: the columns hs*/ss* are not filled, no names");
        return n;
    }
    for (const ArmNaming* a : {&n.hs, &n.ss})
        if (a->prefix.empty())
            n.notes.push_back(a->side + "* = " + a->spectrometer + " (" + a->particle +
                              "): no analyzer apparatus, no hcana/Podd names for this side");
    if (!n.hs.prefix.empty() && n.hs.prefix == n.ss.prefix) {
        // the same spectrometer on both arms: the names would collide, none is given
        n.notes.push_back("both sides are " + n.hs.spectrometer + " (prefix " + n.hs.prefix +
                          "): the names would collide, none is given");
        return n;
    }
    AddSide(n.hs, p0_hs, n.names);
    AddSide(n.ss, p0_ss, n.names);
    return n;
}

double EvaluateName(const HcanaName& n, float column) {
    const double x = column;   // TTreeFormula reads the Float_t leaf as a double
    switch (n.conv) {
        case NameConversion::Same: return x;
        case NameConversion::Div100: return x / 100.;
        case NameConversion::Momentum: return n.p0 * (1. + x / 100.);
    }
    return x;
}

const char* TreeNamesKey(TreeNames t) {
    switch (t) {
        case TreeNames::Simc: return "simc";
        case TreeNames::Alias: return "alias";
        case TreeNames::Branches: return "branches";
    }
    return "alias";
}

bool ParseTreeNames(const std::string& v, TreeNames& out) {
    if (v == "simc") { out = TreeNames::Simc; return true; }
    if (v == "alias") { out = TreeNames::Alias; return true; }
    if (v == "branches") { out = TreeNames::Branches; return true; }
    return false;
}

Json OutputInfoJson(const RunSetup& s) {
    const OutputNaming n = BuildOutputNaming(s);
    auto side = [](const ArmNaming& a) {
        return Json{{"arm_code", a.arm_code},     {"spectrometer", a.spectrometer}, {"key", a.key},
                    {"particle", a.particle},     {"beam_right", a.beam_right},     {"prefix", a.prefix},
                    {"analyzer", AnalyzerKey(a.analyzer)}};
    };
    Json names = Json::object();
    for (const auto& x : n.names) names[x.name] = {{"expr", x.expr}, {"units", x.units}};
    const std::string fortran = s.compat294f662() ? std::string("294f662") : std::string(UpstreamFortranCommit());
    Json j = {{"simcxx_version", SimcVersion()},
              {"fortran_reference", "JeffersonLab/simc_gfortran " + fortran},
              {"mode", s.fortran_compat ? "compat" : "default"},
              {"tree", {{"name", "h10"},
                        {"layout", s.tree_layout == TreeLayout::Legacy ? "legacy" : "upstream"},
                        {"names", TreeNamesKey(s.tree_names)}}},
              {"hs", side(n.hs)},
              {"ss", side(n.ss)},
              {"names", names},
              {"notes", n.notes}};
    return j;
}

}  // namespace simc
