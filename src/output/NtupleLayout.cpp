// src/output/NtupleLayout.cpp — see include/simc/output/NtupleLayout.h.
// The ntuple layout of upstream SIMC 59ccdf6 and the per-event fill: columns 1-24 (the two arms), 25-40 (common to every
// reaction), then the (e,e'p) block 41-53 or the meson block (pion, kaon, Delta, SIDIS, rho), optionally followed by the
// 12 pi0-photon columns and the 8 polarized-target angles. Column order and values are those of NtupleInit.f /
// results_write.f, so the h10 trees of the two codes compare tag by tag. Used by RootTreeSink (the tree), the summary
// (column list) and the documentation.
// STYLE.R12: each table entry is one column: tag, source, units, Fortran line(s) and the fill function that computes
// its value (the Fortran assignment ntu(m) = ... of results_write.f). The column number is the position in the table;
// FillNtupleColumns walks the table, so there is no positional ntu[...] index. The fill functions are the Fortran
// expressions unchanged (same operations in the same order: the values are bit-for-bit those of the positional fill).
// Fortran (upstream simc_gfortran @ 59ccdf6, after e4dd175): NtupleInit.f:84-247 (tags), results_write.f:1-326 (values).
// STYLE.RET (D-097): the one layout. The SIMC (January 2026) layout of 294f662 (46 (e,e'p) columns, pion 53, SIDIS 56,
// rho 59; formerly RunSetup::tree_layout = Legacy) was retired; it is in the releases v2.0-fortran59ccdf6 / v2.1-fortran59ccdf6.
#include "simc/output/NtupleLayout.h"

#include <map>
#include <mutex>

#include "simc/core/SimcConstants.h"
#include "simc/core/SpectrometerId.h"
#include "simc/core/Units.h"

#include <cmath>
#include <stdexcept>

namespace simc {

// results_write.f:43/92 through the spectrometer table: beam-right arms (HMS, HRS-R, calo HMS side) put the
// electron in the "hs" columns. results_write.f:92 also lists the retired code 6, which the input rejects.
ArmSide ElectronArmSide(int electron_arm) {
    const std::optional<SpectrometerId> id = SpectrometerFromCode(electron_arm);
    if (!id) return ArmSide::Unknown;
    return IsBeamRight(*id) ? ArmSide::ElectronRight : ArmSide::ElectronLeft;
}

bool UsesEepLayout(const ReactionFlags& f) {
    // results_write.f:178/287: the meson branch comes first, then (e,e'p).
    if (f.doing_pion || f.doing_kaon || f.doing_delta) return false;
    if (f.doing_semi || f.doing_rho) return false;
    // upstream NtupleInit.f:293 / results_write.f:246 at 20d46fc: doing_nuc_elast uses the (e,e'p) block
    return f.doing_hyd_elast || f.doing_deuterium || f.doing_heavy || f.doing_nuc_elast;
}

namespace {

using View = NtupleEventView;

/// The sign of the true y_tar column of an arm (ntu 12 hsytari / ntu 24 ssytari). The Fortran (results_write.f:67/91
/// and :117/141) ties it to the COLUMN: +z sin(th) in hs (beam-right side), -z sin(th) in ss.
/// MSC.1c (i), D-092/D-093 (key corrections.ytar_truth_sign_from_arm, default mode only): the sign of the arm's OWN
/// side (beam right +, beam left -). The same for every real pair (one arm on each side: HMS/SHMS, HMS/SOS,
/// HRS-R/HRS-L, HMS/calorimeter SHMS side); it differs only for two arms on the same side. (+-1) * z is exact, so the
/// value is bit-for-bit the Fortran one whenever the signs agree. An arm code outside the table keeps the column sign.
/// @param s the run set-up. @param arm the arm code that fills the column. @param columnSign the Fortran sign.
/// @return +1 or -1.
double TrueYtarSign(const RunSetup& s, int arm, double columnSign) {
    if (!s.corrections.ytar_truth_sign_from_arm) return columnSign;
    const std::optional<SpectrometerId> id = SpectrometerFromCode(arm);
    if (!id) return columnSign;
    return IsBeamRight(*id) ? 1. : -1.;
}

// ----------------------------------------------------------------------------------------- columns 1-24: the arms
/// The records of the particle in one side's columns: the electron (recon.e, main.arms.FP.e, orig.e, arm e) or the
/// hadron (p). Fortran: results_write.f:43-91 (electron right) / 92-141 (electron left).
struct SideArm {
    const ArmFull& recon;     ///< recon.e or recon.p
    const ArmFP& fp;          ///< main.arms.FP.e or .p
    const ArmFull& orig;      ///< orig.e or orig.p
    const ArmSetup& arm;      ///< s.arms.e or s.arms.p (code, sin_th)
    double columnSign;        ///< the Fortran sign of the true y_tar column: +1 hs, -1 ss
};

enum class Side { Right /**< "hs" columns 1-12 */, Left /**< "ss" columns 13-24 */ };

/// The particle in the columns of `side`, or none for an unknown electron arm (results_write.f:43/92: no branch taken,
/// columns 1-24 keep their content).
std::optional<SideArm> ArmOn(const View& v, Side side) {
    const ArmSide es = ElectronArmSide(v.setup.arms.e.code);
    if (es == ArmSide::Unknown) return std::nullopt;
    const bool electron = (es == ArmSide::ElectronRight) == (side == Side::Right);
    const double sign = side == Side::Right ? +1. : -1.;
    if (electron) return SideArm{v.recon.e, v.main.arms.FP.e, v.orig.e, v.setup.arms.e, sign};
    return SideArm{v.recon.p, v.main.arms.FP.p, v.orig.p, v.setup.arms.p, sign};
}

/// An arm column: `value` of the particle on `side`; not written for an unknown electron arm.
template <class F>
NtupleColumn ArmColumn(const char* name, Side side, const char* source, const char* units, const char* fortran,
                       F value) {
    return {name, source, units, fortran, [side, value](const View& v) -> std::optional<double> {
                const std::optional<SideArm> a = ArmOn(v, side);
                if (!a) return std::nullopt;
                return value(v, *a);
            }};
}

// the true y_tar of the side: (+-1) z sin(theta) (results_write.f:67/91, 117/141)
double TrueYtar(const View& v, const SideArm& a) {
    return TrueYtarSign(v.setup, a.arm.code, a.columnSign) * v.main.target.z * a.arm.sin_th;
}

std::vector<NtupleColumn> ArmColumns() {
    using A = SideArm;
    const Side R = Side::Right, L = Side::Left;
    return {
        ArmColumn("hsdelta", R, "recon.R.delta", "%", "results_write.f:45/95", [](const View&, const A& a) { return a.recon.delta; }),
        ArmColumn("hsyptar", R, "recon.R.yptar", "slope (rad)", "results_write.f:47/97", [](const View&, const A& a) { return a.recon.yptar; }),
        ArmColumn("hsxptar", R, "recon.R.xptar", "slope (rad)", "results_write.f:49/99", [](const View&, const A& a) { return a.recon.xptar; }),
        ArmColumn("hsytar", R, "recon.R.z", "cm", "results_write.f:51/101", [](const View&, const A& a) { return a.recon.z; }),
        ArmColumn("hsxfp", R, "main.arms.FP.R.x", "cm", "results_write.f:53/103", [](const View&, const A& a) { return a.fp.x; }),
        ArmColumn("hsxpfp", R, "main.arms.FP.R.dx", "slope (rad)", "results_write.f:55/105", [](const View&, const A& a) { return a.fp.dx; }),
        ArmColumn("hsyfp", R, "main.arms.FP.R.y", "cm", "results_write.f:57/107", [](const View&, const A& a) { return a.fp.y; }),
        ArmColumn("hsypfp", R, "main.arms.FP.R.dy", "slope (rad)", "results_write.f:59/109", [](const View&, const A& a) { return a.fp.dy; }),
        ArmColumn("hsdeltai", R, "orig.R.delta", "%", "results_write.f:61/111", [](const View&, const A& a) { return a.orig.delta; }),
        ArmColumn("hsyptari", R, "orig.R.yptar", "slope (rad)", "results_write.f:63/113", [](const View&, const A& a) { return a.orig.yptar; }),
        ArmColumn("hsxptari", R, "orig.R.xptar", "slope (rad)", "results_write.f:65/115", [](const View&, const A& a) { return a.orig.xptar; }),
        ArmColumn("hsytari", R, "main.target.z * sin(theta_R)", "cm", "results_write.f:67/117", TrueYtar),
        ArmColumn("ssdelta", L, "recon.L.delta", "%", "results_write.f:69/119", [](const View&, const A& a) { return a.recon.delta; }),
        ArmColumn("ssyptar", L, "recon.L.yptar", "slope (rad)", "results_write.f:71/121", [](const View&, const A& a) { return a.recon.yptar; }),
        ArmColumn("ssxptar", L, "recon.L.xptar", "slope (rad)", "results_write.f:73/123", [](const View&, const A& a) { return a.recon.xptar; }),
        ArmColumn("ssytar", L, "recon.L.z", "cm", "results_write.f:75/125", [](const View&, const A& a) { return a.recon.z; }),
        ArmColumn("ssxfp", L, "main.arms.FP.L.x", "cm", "results_write.f:77/127", [](const View&, const A& a) { return a.fp.x; }),
        ArmColumn("ssxpfp", L, "main.arms.FP.L.dx", "slope (rad)", "results_write.f:79/129", [](const View&, const A& a) { return a.fp.dx; }),
        ArmColumn("ssyfp", L, "main.arms.FP.L.y", "cm", "results_write.f:81/131", [](const View&, const A& a) { return a.fp.y; }),
        ArmColumn("ssypfp", L, "main.arms.FP.L.dy", "slope (rad)", "results_write.f:83/133", [](const View&, const A& a) { return a.fp.dy; }),
        ArmColumn("ssdeltai", L, "orig.L.delta", "%", "results_write.f:85/135", [](const View&, const A& a) { return a.orig.delta; }),
        ArmColumn("ssyptari", L, "orig.L.yptar", "slope (rad)", "results_write.f:87/137", [](const View&, const A& a) { return a.orig.yptar; }),
        ArmColumn("ssxptari", L, "orig.L.xptar", "slope (rad)", "results_write.f:89/139", [](const View&, const A& a) { return a.orig.xptar; }),
        ArmColumn("ssytari", L, "-main.target.z * sin(theta_L)", "cm", "results_write.f:91/141", TrueYtar),
    };
}

// ------------------------------------------------------------------------------- columns 41-53: the (e,e'p) block
// results_write.f:32-40: corrsing and Pm_Heep* (FORTRAN-QUIRK(U-B2): upstream results_write.f:32 (20d46fc) tests only
// hyd_elast/deuterium/heavy, so for doing_nuc_elast they are never assigned (SAVEd locals: 0). Kept in both modes
// (corrsing is defined with the proton mass, meaningless for a nucleus).)
double Corrsing(const View& v) {
    if (v.setup.flags.doing_nuc_elast) return 0.0;
    const double Ebeam = v.setup.beam.Ebeam;
    // sin(..)**2 is x*x in gfortran; std::pow(x,2) is NOT folded to x*x by gcc 16 under -fmath-errno (not bitwise)
    const double sinh2 = std::sin(v.recon.e.theta / 2.);
    const double poftheta = constants::Mp * Ebeam / (2 * Ebeam * (sinh2 * sinh2) + constants::Mp);
    return v.recon.e.P - poftheta;
}
double UqYZ(const Event& r) { return std::sqrt(r.uq.y * r.uq.y + r.uq.z * r.uq.z); }
double PmHeepX(const View& v) { return v.setup.flags.doing_nuc_elast ? 0.0 : -v.recon.Pmx; }
double PmHeepY(const View& v) {
    const Event& r = v.recon;
    return v.setup.flags.doing_nuc_elast ? 0.0 : (r.Pmz * r.uq.y - r.Pmy * r.uq.z) / UqYZ(r);
}
double PmHeepZ(const View& v) {
    const Event& r = v.recon;
    return v.setup.flags.doing_nuc_elast ? 0.0 : -(r.Pmy * r.uq.y + r.Pmz * r.uq.z) / UqYZ(r);
}

// Columns 41-53 of the (e,e'p) family (doing_hyd_elast, doing_deuterium, doing_heavy; SIMC++ also doing_nuc_elast).
// Fortran: results_write.f:32-40 (corrsing, Pm_Heep*), 287-313 (values).
std::vector<NtupleColumn> EepBlockColumns() {
    constexpr double GeV = units::kMeVPerGeV;
    return {
        {"corrsing", "(recon.e.P - Mp*Ebeam/(2*Ebeam*sin^2(recon.e.theta/2)+Mp))/1000", "GeV", "results_write.f:33-34,289",
         [](const View& v) { return Corrsing(v) / GeV; }},
        {"Pmx", "-recon.Pmx/1000", "GeV/c", "results_write.f:39,291", [](const View& v) { return PmHeepX(v) / GeV; }},
        {"Pmy", "(recon.Pmz*uq.y - recon.Pmy*uq.z)/sqrt(uq.y^2+uq.z^2)/1000", "GeV/c", "results_write.f:37-38,293",
         [](const View& v) { return PmHeepY(v) / GeV; }},
        {"Pmz", "-(recon.Pmy*uq.y + recon.Pmz*uq.z)/sqrt(uq.y^2+uq.z^2)/1000", "GeV/c", "results_write.f:35-36,295",
         [](const View& v) { return PmHeepZ(v) / GeV; }},
        {"PmPar", "recon.PmPar/1000", "GeV/c", "results_write.f:297", [](const View& v) { return v.recon.PmPar / GeV; }},
        {"PmPer", "recon.PmPer/1000", "GeV/c", "results_write.f:299", [](const View& v) { return v.recon.PmPer / GeV; }},
        {"PmOop", "recon.PmOop/1000", "GeV/c", "results_write.f:301", [](const View& v) { return v.recon.PmOop / GeV; }},
        {"fry", "-main.target.rastery", "cm", "results_write.f:303", [](const View& v) { return -v.main.target.rastery; }},
        {"radphot", "main.output.radphot/1000", "GeV", "results_write.f:305",
         [](const View& v) { return v.main.output.radphot / GeV; }},
        {"sigcc", "main.weights.sigcc", "ub/sr (H) or ub*MeV^2/sr^2", "results_write.f:307",
         [](const View& v) { return v.main.weights.sigcc; }},
        {"Weight", "main.weights.weight", "", "results_write.f:309", [](const View& v) { return v.main.weights.weight; }},
        {"theta_e", "recon.e.theta", "rad", "results_write.f:311", [](const View& v) { return v.recon.e.theta; }},
        {"theta_p", "recon.p.theta", "rad", "results_write.f:313", [](const View& v) { return v.recon.p.theta; }},
    };
}

// ------------------------------------------------------------------------------------ the 12 pi0-photon columns
// (doing_pizero). Fortran: results_write.f:243-267.
std::vector<NtupleColumn> PhotonColumns() {
    const char* f = "results_write.f:243-267";
    return {
        {"xcal_gamma1", "main.output.xcal_gamma1 (calorimeter only; 0 with HMS/SHMS)", "cm", f,
         [](const View& v) { return v.main.output.xcal_gamma1; }},
        {"ycal_gamma1", "main.output.ycal_gamma1", "cm", f, [](const View& v) { return v.main.output.ycal_gamma1; }},
        {"Egamma1", "main.output.gamma1[0]", "MeV", f, [](const View& v) { return v.main.output.gamma1[0]; }},
        {"Pgamma1x", "main.output.gamma1[1]", "MeV/c", f, [](const View& v) { return v.main.output.gamma1[1]; }},
        {"Pgamma1y", "main.output.gamma1[2]", "MeV/c", f, [](const View& v) { return v.main.output.gamma1[2]; }},
        {"Pgamma1z", "main.output.gamma1[3]", "MeV/c", f, [](const View& v) { return v.main.output.gamma1[3]; }},
        {"xcal_gamma2", "main.output.xcal_gamma2", "cm", f, [](const View& v) { return v.main.output.xcal_gamma2; }},
        {"ycal_gamma2", "main.output.ycal_gamma2", "cm", f, [](const View& v) { return v.main.output.ycal_gamma2; }},
        {"Egamma2", "main.output.gamma2[0]", "MeV", f, [](const View& v) { return v.main.output.gamma2[0]; }},
        {"Pgamma2x", "main.output.gamma2[1]", "MeV/c", f, [](const View& v) { return v.main.output.gamma2[1]; }},
        {"Pgamma2y", "main.output.gamma2[2]", "MeV/c", f, [](const View& v) { return v.main.output.gamma2[2]; }},
        {"Pgamma2z", "main.output.gamma2[3]", "MeV/c", f, [](const View& v) { return v.main.output.gamma2[3]; }},
    };
}

}  // namespace

// NtupleInit.f (using_tgt_field): the 8 polarized-target angle columns. Fortran: results_write.f:269-285.
const std::vector<NtupleColumn>& TargetFieldNtupleColumns() {
    static const std::vector<NtupleColumn> c = [] {
        const char* f = "results_write.f:269-285";
        return std::vector<NtupleColumn>{
            {"th_tarq", "recon.theta_tarq (angle q - polarization; NaN for targ_pol = 0, D-067 T16)", "rad", f,
             [](const View& v) { return v.recon.theta_tarq; }},
            {"phitarq", "recon.phi_targ", "rad", f, [](const View& v) { return v.recon.phi_targ; }},
            {"beta", "recon.beta", "rad", f, [](const View& v) { return v.recon.beta; }},
            {"phis", "recon.phi_s (Sivers angle)", "rad", f, [](const View& v) { return v.recon.phi_s; }},
            {"phic", "recon.phi_c (Collins angle)", "rad", f, [](const View& v) { return v.recon.phi_c; }},
            {"betai", "main.reaction.beta", "rad", f, [](const View& v) { return v.main.reaction.beta; }},
            {"phisi", "vertex.phi_s", "rad", f, [](const View& v) { return v.vertex.phi_s; }},
            {"phici", "vertex.phi_c", "rad", f, [](const View& v) { return v.vertex.phi_c; }},
        };
    }();
    return c;
}

// Fortran (upstream simc_gfortran @ 59ccdf6): NtupleInit.f:84-247 (tags), results_write.f:145-320 (values).
// Columns 1-24 the arms; 25-40 common to every reaction; then either the meson block (pion, kaon, delta, semi, rho:
// 41-64 [+ rho 3] [+ pi0 12] [+ target field 8]) or the (e,e'p) block (41-53).
const std::vector<NtupleColumn>& NtupleCommonColumns() {
    static const std::vector<NtupleColumn> c = [] {
        std::vector<NtupleColumn> v = ArmColumns();
        // results_write.f:146-177
        const std::vector<NtupleColumn> tail = {
            {"q", "recon.q/1000", "GeV/c", "results_write.f:147", [](const View& v) { return v.recon.q / 1000.; }},
            {"nu", "recon.nu/1000", "GeV", "results_write.f:149", [](const View& v) { return v.recon.nu / 1000.; }},
            {"Q2", "recon.Q2/1e6", "(GeV/c)^2", "results_write.f:151", [](const View& v) { return v.recon.Q2 / 1.e6; }},
            {"W", "recon.W/1000", "GeV", "results_write.f:153", [](const View& v) { return v.recon.W / 1000.; }},
            {"xbj", "recon.xbj", "", "results_write.f:155", [](const View& v) { return v.recon.xbj; }},
            {"epsilon", "recon.epsilon", "", "results_write.f:157", [](const View& v) { return v.recon.epsilon; }},
            {"Em", "recon.Em/1000", "GeV", "results_write.f:159", [](const View& v) { return v.recon.Em / 1000.; }},
            {"Pm", "recon.Pm/1000", "GeV/c", "results_write.f:161", [](const View& v) { return v.recon.Pm / 1000.; }},
            {"qi", "vertex.q/1000", "GeV/c", "results_write.f:163", [](const View& v) { return v.vertex.q / 1000.; }},
            {"nui", "vertex.nu/1000", "GeV", "results_write.f:165", [](const View& v) { return v.vertex.nu / 1000.; }},
            {"Q2i", "vertex.Q2/1e6", "(GeV/c)^2", "results_write.f:167", [](const View& v) { return v.vertex.Q2 / 1.e6; }},
            // FORTRAN-QUIRK(U-B1): 0 for (e,e'p) (main%W set in the meson block only)
            {"Wi", "main.reaction.w/1000 (set in the meson block only: 0 for (e,e'p), U-B1; rho: GeV/1000, D-056 R5)",
             "GeV", "results_write.f:169", [](const View& v) { return v.main.reaction.w / 1000.; }},
            {"xbji", "vertex.xbj", "", "results_write.f:171", [](const View& v) { return v.vertex.xbj; }},
            // FORTRAN-QUIRK(U-B1): idem
            {"epsiloni", "main.epsilon (set in the meson block only: 0 for (e,e'p), U-B1)", "", "results_write.f:173",
             [](const View& v) { return v.main.reaction.epsilon; }},
            {"Emi", "vertex.Emiss/1000", "GeV", "results_write.f:175", [](const View& v) { return v.vertex.Emiss / 1000.; }},
            {"Pmi", "vertex.Pmiss/1000", "GeV/c", "results_write.f:177", [](const View& v) { return v.vertex.Pmiss / 1000.; }},
        };
        v.insert(v.end(), tail.begin(), tail.end());
        return v;
    }();
    return c;
}

namespace {

// results_write.f:215-218: pfermi with the sign of pfermi_hat . vertex uq (1e-20 for a zero product)
double SignedPfermi(const View& v) {
    const FermiMomentum& F = v.main.fermi;
    double dummy = F.pferx * v.vertex.uq.x + F.pfery * v.vertex.uq.y + F.pferz * v.vertex.uq.z;
    if (dummy == 0) dummy = 1.e-20;
    return F.pfer / 1000. * std::fabs(dummy) / dummy;
}

// NtupleInit.f:114-224 for the given flags (the tag list exactly as results_write.f:178-286 writes the values)
std::vector<NtupleColumn> UpstreamMesonColumns(bool semi, bool kaon, bool rho, bool pizero, bool field) {
    std::vector<NtupleColumn> c = NtupleCommonColumns();
    // results_write.f:178-220
    const std::vector<NtupleColumn> mid = {
        {"missmass", "main.output.mm/1000 (nucleon)", "GeV", "results_write.f:180",
         [](const View& v) { return v.main.output.mm / 1000.; }},
        {"mmnuc", "main.output.mmA/1000 (nucleus)", "GeV", "results_write.f:182",
         [](const View& v) { return v.main.output.mmA / 1000.; }},
        {"phad", "recon.p.P/1000", "GeV/c", "results_write.f:184", [](const View& v) { return v.recon.p.P / 1000.; }},
        {"t", "main.output.t/1e6 (recon)", "GeV^2", "results_write.f:186", [](const View& v) { return v.main.output.t / 1.e6; }},
        {"ti", "main.reaction.t/1e6 (vertex; rho: GeV^2/1e6, D-056 R5)", "GeV^2", "results_write.f:188",
         [](const View& v) { return v.main.reaction.t / 1.e6; }},
        {"z", "recon.zhad", "", "results_write.f:190", [](const View& v) { return v.recon.zhad; }},
        {"zi", "vertex.zhad", "", "results_write.f:192", [](const View& v) { return v.vertex.zhad; }},
        {"pt2", "recon.pt2/1e6", "GeV^2", "results_write.f:194", [](const View& v) { return v.recon.pt2 / 1.e06; }},
        {"pt2i", "vertex.pt2/1e6", "GeV^2", "results_write.f:196", [](const View& v) { return v.vertex.pt2 / 1.e06; }},
        {"thetapq", "recon.theta_pq", "rad", "results_write.f:198", [](const View& v) { return v.recon.theta_pq; }},
        {"phipq", "recon.phi_pq", "rad", "results_write.f:200", [](const View& v) { return v.recon.phi_pq; }},
        {"thetapqi", "main.reaction.theta_pq", "rad", "results_write.f:202",
         [](const View& v) { return v.main.reaction.theta_pq; }},
        {"phipqi", "main.reaction.phi_pq", "rad", "results_write.f:204", [](const View& v) { return v.main.reaction.phi_pq; }},
        {"pmpar", "recon.PmPar/1000", "GeV/c", "results_write.f:206", [](const View& v) { return v.recon.PmPar / 1000.; }},
        {"pmper", "recon.PmPer/1000", "GeV/c", "results_write.f:208", [](const View& v) { return v.recon.PmPer / 1000.; }},
        {"pmoop", "recon.PmOop/1000", "GeV/c", "results_write.f:210", [](const View& v) { return v.recon.PmOop / 1000.; }},
        {"fry", "-main.target.rastery", "cm", "results_write.f:212", [](const View& v) { return -v.main.target.rastery; }},
        {"radphot", "main.output.radphot/1000", "GeV", "results_write.f:214",
         [](const View& v) { return v.main.output.radphot / 1000.; }},
        {"pfermi", "pfer/1000*sign(pfermi_hat.uq) (vertex uq; 0 for pfer = 0)", "GeV/c", "results_write.f:215-218",
         SignedPfermi},
        {"siglab", "main.weights.sigcc", "ub/MeV/sr^2 (or /MeV^2)", "results_write.f:220",
         [](const View& v) { return v.main.weights.sigcc; }},
    };
    c.insert(c.end(), mid.begin(), mid.end());
    // results_write.f:222 (the same value, tag sighad for SIDIS)
    if (semi)
        c.push_back({"sighad", "main.output.sigcm (SIDIS sig_had)", "GeV^-2", "results_write.f:222",
                     [](const View& v) { return v.main.output.sigcm; }});
    else
        c.push_back({"sigcm", "main.output.sigcm", "ub/MeV^2/rad", "results_write.f:222",
                     [](const View& v) { return v.main.output.sigcm; }});
    if (kaon) {
        // FORTRAN-BUG(U-A2): upstream NtupleInit.f:155-163 declares only saghai, factor for doing_kaon (no sigcm) while
        // results_write.f:222-227 writes sigcm, sigcm1, sigcm2, so the Fortran STOPs at the first event
        // (results_write.f:316-320). Corrected in both modes: every written value has its tag (66 columns).
        c.push_back({"saghai", "main.output.sigcm1 (Saghai model; 0 as built, D-043 F1)", "ub/MeV^2/rad",
                     "results_write.f:225", [](const View& v) { return v.main.output.sigcm1; }});   // sigcm - saghai model
        c.push_back({"factor", "main.output.sigcm2 (factorized model)", "ub/MeV^2/rad", "results_write.f:227",
                     [](const View& v) { return v.main.output.sigcm2; }});   // sigcm - factorized
    }
    c.push_back({"Weight", "main.weights.weight", "", "results_write.f:230", [](const View& v) { return v.main.weights.weight; }});
    c.push_back({"decdist", "main.output.decdist", "cm", "results_write.f:232", [](const View& v) { return v.main.output.decdist; }});
    c.push_back({"Mhadron", "sqrt(main.output.Mh2_final)", "MeV", "results_write.f:234",
                 [](const View& v) { return std::sqrt(v.main.output.Mh2_final); }});
    if (rho) {
        c.push_back({"Mrho", "main.output.rhomass", "MeV", "results_write.f:237", [](const View& v) { return v.main.output.rhomass; }});
        c.push_back({"Thrho", "main.output.rhotheta", "rad", "results_write.f:239",
                     [](const View& v) { return v.main.output.rhotheta; }});
        // (a second tag "mmnuc", as upstream NtupleInit.f:180: the tree has two branches of that name)
        c.push_back({"mmnuc", "main.output.mmA/1000 (missing mass, nucleus; same value as column 42)", "GeV",
                     "results_write.f:241", [](const View& v) { return v.main.output.mmA / 1000; }});
    }
    if (pizero) {
        const std::vector<NtupleColumn> g = PhotonColumns();
        c.insert(c.end(), g.begin(), g.end());
    }
    if (field) {
        // FORTRAN-BUG(U-A4): upstream results_write.f:10 ntu(80) (and NtupleTag(80), make_root_tree) overflow with pi0 +
        // using_tgt_field (84 values); SIMC++ sizes the row to the layout (no overflow), in both modes.
        const auto& t = TargetFieldNtupleColumns();
        c.insert(c.end(), t.begin(), t.end());
    }
    return c;
}

const std::vector<NtupleColumn>& UpstreamEepColumns() {
    static const std::vector<NtupleColumn> c = [] {
        std::vector<NtupleColumn> v = NtupleCommonColumns();
        const std::vector<NtupleColumn> e = EepBlockColumns();
        v.insert(v.end(), e.begin(), e.end());   // corrsing ... theta_p (results_write.f:287-313)
        return v;
    }();
    return c;
}

// (flags.using_tgt_field = the input using_tgt_field, DeriveReactionFlags)
bool UpstreamField(const RunSetup& s) { return s.flags.using_tgt_field; }
bool UpstreamMeson(const ReactionFlags& f) {
    return f.doing_pion || f.doing_kaon || f.doing_delta || f.doing_semi || f.doing_rho;   // results_write.f:178
}
}  // namespace

const std::vector<NtupleColumn>& NtupleColumnsFor(const RunSetup& s) { return UpstreamNtupleColumns(s); }

bool FillNtuple(const RunSetup& s, const MainEvent& main, const Event& vertex, const Event& orig, const Event& recon,
                std::vector<double>& ntu) {
    return FillUpstreamNtuple(s, main, vertex, orig, recon, ntu);
}

const std::vector<NtupleColumn>& UpstreamNtupleColumns(const RunSetup& s) {
    const ReactionFlags& f = s.flags;
    if (UpstreamMeson(f)) {
        static std::map<int, std::vector<NtupleColumn>> cache;
        static std::mutex mutex;   // the sinks of the parallel loop's worker threads may ask at the same time
        std::lock_guard<std::mutex> lock(mutex);
        const bool field = UpstreamField(s);
        const int key = (f.doing_semi ? 1 : 0) | (f.doing_kaon ? 2 : 0) | (f.doing_rho ? 4 : 0) |
                        (f.doing_pizero ? 8 : 0) | (field ? 16 : 0);
        auto it = cache.find(key);
        if (it == cache.end())
            it = cache.emplace(key, UpstreamMesonColumns(f.doing_semi, f.doing_kaon, f.doing_rho, f.doing_pizero, field)).first;
        return it->second;
    }
    // results_write.f:287 (doing_hyd_elast, doing_deuterium, doing_heavy). doing_nuc_elast: upstream 59ccdf6 writes only
    // columns 1-40 (e4dd175 dropped the 4df7351 nuc_elast branch, U-A1); SIMC++ gives it the (e,e'p) block (53 columns,
    // corrsing/Pmx/Pmy/Pmz = 0 as at 20d46fc, U-B2).
    if (UsesEepLayout(f)) return UpstreamEepColumns();
    throw std::runtime_error("ntuple: no layout for this reaction");
}

// results_write.f:1-326: ntu(m) = value, column by column in the layout order. A column whose fill returns no value
// keeps its previous content (static row, D-024).
void FillNtupleColumns(const std::vector<NtupleColumn>& cols, const NtupleEventView& event, std::vector<double>& ntu) {
    if (ntu.size() != cols.size()) throw std::logic_error("FillNtupleColumns: row size does not match the layout");
    for (std::size_t i = 0; i < cols.size(); ++i) {
        if (!cols[i].fill) continue;
        if (const std::optional<double> value = cols[i].fill(event)) ntu[i] = *value;
    }
}

// Fortran: upstream results_write.f:1-326 (59ccdf6)
bool FillUpstreamNtuple(const RunSetup& s, const MainEvent& main, const Event& vertex, const Event& orig,
                        const Event& recon, std::vector<double>& ntu) {
    FillNtupleColumns(UpstreamNtupleColumns(s), NtupleEventView{s, main, vertex, orig, recon}, ntu);
    return ElectronArmSide(s.arms.e.code) != ArmSide::Unknown;   // results_write.f:43/92 (unknown arm: 1-24 untouched)
}

}  // namespace simc
