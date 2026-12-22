// src/output/NtupleLayout.cpp — see include/simc/output/NtupleLayout.h.
// The ntuple layout of upstream SIMC 59ccdf6 (column names, sources, units, origin) and the per-event fill: columns 1-24
// (the two arms), 25-40 (common to every reaction), then the (e,e'p) block 41-53 or the meson block (pion, kaon, Delta,
// SIDIS, rho), optionally followed by the 12 pi0-photon columns and the 8 polarized-target angles. Column order and
// values are those of NtupleInit.f / results_write.f, so the h10 trees of the two codes compare tag by tag. Used by
// RootTreeSink (the tree), the summary (column list) and the documentation.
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

namespace {

// Columns 1-24: right-side arm ("hs", 1-12) and left-side arm ("ss", 13-24). "R" below = the particle of the
// right-side arm (recon.e if the electron arm is beam-right, else recon.p), "L" the other one.
// Fortran: results_write.f:43-91 (electron right) / 92-141 (electron left).
const std::vector<NtupleColumn>& ArmColumns() {
    static const std::vector<NtupleColumn> cols = {
        {"hsdelta", "recon.R.delta", "%", "results_write.f:45/95"},
        {"hsyptar", "recon.R.yptar", "slope (rad)", "results_write.f:47/97"},
        {"hsxptar", "recon.R.xptar", "slope (rad)", "results_write.f:49/99"},
        {"hsytar", "recon.R.z", "cm", "results_write.f:51/101"},
        {"hsxfp", "main.arms.FP.R.x", "cm", "results_write.f:53/103"},
        {"hsxpfp", "main.arms.FP.R.dx", "slope (rad)", "results_write.f:55/105"},
        {"hsyfp", "main.arms.FP.R.y", "cm", "results_write.f:57/107"},
        {"hsypfp", "main.arms.FP.R.dy", "slope (rad)", "results_write.f:59/109"},
        {"hsdeltai", "orig.R.delta", "%", "results_write.f:61/111"},
        {"hsyptari", "orig.R.yptar", "slope (rad)", "results_write.f:63/113"},
        {"hsxptari", "orig.R.xptar", "slope (rad)", "results_write.f:65/115"},
        {"hsytari", "main.target.z * sin(theta_R)", "cm", "results_write.f:67/117"},
        {"ssdelta", "recon.L.delta", "%", "results_write.f:69/119"},
        {"ssyptar", "recon.L.yptar", "slope (rad)", "results_write.f:71/121"},
        {"ssxptar", "recon.L.xptar", "slope (rad)", "results_write.f:73/123"},
        {"ssytar", "recon.L.z", "cm", "results_write.f:75/125"},
        {"ssxfp", "main.arms.FP.L.x", "cm", "results_write.f:77/127"},
        {"ssxpfp", "main.arms.FP.L.dx", "slope (rad)", "results_write.f:79/129"},
        {"ssyfp", "main.arms.FP.L.y", "cm", "results_write.f:81/131"},
        {"ssypfp", "main.arms.FP.L.dy", "slope (rad)", "results_write.f:83/133"},
        {"ssdeltai", "orig.L.delta", "%", "results_write.f:85/135"},
        {"ssyptari", "orig.L.yptar", "slope (rad)", "results_write.f:87/137"},
        {"ssxptari", "orig.L.xptar", "slope (rad)", "results_write.f:89/139"},
        {"ssytari", "-main.target.z * sin(theta_L)", "cm", "results_write.f:91/141"},
    };
    return cols;
}

// Columns 41-53 of the (e,e'p) family (doing_hyd_elast, doing_deuterium, doing_heavy; SIMC++ also doing_nuc_elast).
// Fortran: results_write.f:32-40 (corrsing, Pm_Heep*), 287-313 (values).
const std::vector<NtupleColumn>& EepBlockColumns() {
    static const std::vector<NtupleColumn> cols = {
        {"corrsing", "(recon.e.P - Mp*Ebeam/(2*Ebeam*sin^2(recon.e.theta/2)+Mp))/1000", "GeV", "results_write.f:33-34,289"},
        {"Pmx", "-recon.Pmx/1000", "GeV/c", "results_write.f:39,291"},
        {"Pmy", "(recon.Pmz*uq.y - recon.Pmy*uq.z)/sqrt(uq.y^2+uq.z^2)/1000", "GeV/c", "results_write.f:37-38,293"},
        {"Pmz", "-(recon.Pmy*uq.y + recon.Pmz*uq.z)/sqrt(uq.y^2+uq.z^2)/1000", "GeV/c", "results_write.f:35-36,295"},
        {"PmPar", "recon.PmPar/1000", "GeV/c", "results_write.f:297"},
        {"PmPer", "recon.PmPer/1000", "GeV/c", "results_write.f:299"},
        {"PmOop", "recon.PmOop/1000", "GeV/c", "results_write.f:301"},
        {"fry", "-main.target.rastery", "cm", "results_write.f:303"},
        {"radphot", "main.output.radphot/1000", "GeV", "results_write.f:305"},
        {"sigcc", "main.weights.sigcc", "ub/sr (H) or ub*MeV^2/sr^2", "results_write.f:307"},
        {"Weight", "main.weights.weight", "", "results_write.f:309"},
        {"theta_e", "recon.e.theta", "rad", "results_write.f:311"},
        {"theta_p", "recon.p.theta", "rad", "results_write.f:313"},
    };
    return cols;
}

// The 12 pi0-photon columns (doing_pizero). Fortran: results_write.f:243-267.
const std::vector<NtupleColumn>& PhotonColumns() {
    static const std::vector<NtupleColumn> cols = {
        {"xcal_gamma1", "main.output.xcal_gamma1 (calorimeter only; 0 with HMS/SHMS)", "cm", "results_write.f:243-267"},
        {"ycal_gamma1", "main.output.ycal_gamma1", "cm", "results_write.f:243-267"},
        {"Egamma1", "main.output.gamma1[0]", "MeV", "results_write.f:243-267"},
        {"Pgamma1x", "main.output.gamma1[1]", "MeV/c", "results_write.f:243-267"},
        {"Pgamma1y", "main.output.gamma1[2]", "MeV/c", "results_write.f:243-267"},
        {"Pgamma1z", "main.output.gamma1[3]", "MeV/c", "results_write.f:243-267"},
        {"xcal_gamma2", "main.output.xcal_gamma2", "cm", "results_write.f:243-267"},
        {"ycal_gamma2", "main.output.ycal_gamma2", "cm", "results_write.f:243-267"},
        {"Egamma2", "main.output.gamma2[0]", "MeV", "results_write.f:243-267"},
        {"Pgamma2x", "main.output.gamma2[1]", "MeV/c", "results_write.f:243-267"},
        {"Pgamma2y", "main.output.gamma2[2]", "MeV/c", "results_write.f:243-267"},
        {"Pgamma2z", "main.output.gamma2[3]", "MeV/c", "results_write.f:243-267"},
    };
    return cols;
}

}  // namespace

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

/// results_write.f:43-141: columns 1-24 (right-side "hs", left-side "ss" arm). Unknown arm: untouched (the Fortran
/// ntu array is static, -fno-automatic).
ArmSide FillArms(const RunSetup& s, const MainEvent& main, const Event& orig, const Event& recon, double* ntu) {
    const ArmSide side = ElectronArmSide(s.arms.e.code);
    auto fillArm = [&](int off, const ArmFull& r, const ArmFP& fp, const ArmFull& o, double ytari) {
        ntu[off + 0] = r.delta;
        ntu[off + 1] = r.yptar;
        ntu[off + 2] = r.xptar;
        ntu[off + 3] = r.z;
        ntu[off + 4] = fp.x;
        ntu[off + 5] = fp.dx;
        ntu[off + 6] = fp.y;
        ntu[off + 7] = fp.dy;
        ntu[off + 8] = o.delta;
        ntu[off + 9] = o.yptar;
        ntu[off + 10] = o.xptar;
        ntu[off + 11] = ytari;
    };
    if (side == ArmSide::ElectronRight) {          // results_write.f:43-91
        fillArm(0, recon.e, main.arms.FP.e, orig.e, TrueYtarSign(s, s.arms.e.code,
                                                                 +1.) * main.target.z * s.arms.e.sin_th);
        fillArm(12, recon.p, main.arms.FP.p, orig.p, TrueYtarSign(s, s.arms.p.code,
                                                                  -1.) * main.target.z * s.arms.p.sin_th);
    } else if (side == ArmSide::ElectronLeft) {    // results_write.f:92-141
        fillArm(0, recon.p, main.arms.FP.p, orig.p, TrueYtarSign(s, s.arms.p.code,
                                                                 +1.) * main.target.z * s.arms.p.sin_th);
        fillArm(12, recon.e, main.arms.FP.e, orig.e, TrueYtarSign(s, s.arms.e.code,
                                                                  -1.) * main.target.z * s.arms.e.sin_th);
    }
    return side;
}

/// results_write.f:32-40 and 287-313: the (e,e'p) block, columns 41-53 (ntu[at .. at+12]).
void FillEepBlock(const RunSetup& s, const MainEvent& main, const Event& recon, std::vector<double>& ntu,
                  std::size_t at) {
    const double Ebeam = s.beam.Ebeam;
    // sin(..)**2 is x*x in gfortran; std::pow(x,2) is NOT folded to x*x by gcc 16 under -fmath-errno (not bitwise)
    const double sinh2 = std::sin(recon.e.theta / 2.);
    const double poftheta = constants::Mp * Ebeam / (2 * Ebeam * (sinh2 * sinh2) + constants::Mp);
    double corrsing = recon.e.P - poftheta;
    const double uqyz = std::sqrt(recon.uq.y * recon.uq.y + recon.uq.z * recon.uq.z);
    double Pm_Heepz = -(recon.Pmy * recon.uq.y + recon.Pmz * recon.uq.z) / uqyz;
    double Pm_Heepy = (recon.Pmz * recon.uq.y - recon.Pmy * recon.uq.z) / uqyz;
    double Pm_Heepx = -recon.Pmx;
    if (s.flags.doing_nuc_elast) {
        // FORTRAN-QUIRK(U-B2): upstream results_write.f:32 (20d46fc) tests only hyd_elast/deuterium/heavy, so for
        // doing_nuc_elast corrsing and Pm_Heep* are never assigned (SAVEd locals: 0). Kept in both modes (corrsing is
        // defined with the proton mass, meaningless for a nucleus).
        corrsing = Pm_Heepx = Pm_Heepy = Pm_Heepz = 0.0;
    }
    ntu[at + 0] = corrsing / units::kMeVPerGeV;
    ntu[at + 1] = Pm_Heepx / units::kMeVPerGeV;
    ntu[at + 2] = Pm_Heepy / units::kMeVPerGeV;
    ntu[at + 3] = Pm_Heepz / units::kMeVPerGeV;
    ntu[at + 4] = recon.PmPar / units::kMeVPerGeV;
    ntu[at + 5] = recon.PmPer / units::kMeVPerGeV;
    ntu[at + 6] = recon.PmOop / units::kMeVPerGeV;
    ntu[at + 7] = -main.target.rastery;
    ntu[at + 8] = main.output.radphot / units::kMeVPerGeV;
    ntu[at + 9] = main.weights.sigcc;
    ntu[at + 10] = main.weights.weight;
    ntu[at + 11] = recon.e.theta;
    ntu[at + 12] = recon.p.theta;
}

// results_write.f:269-285: the polarized-target angles (using_tgt_field)
void FillTargetFieldColumns(const MainEvent& main, const Event& vertex, const Event& recon, std::vector<double>& ntu,
                            std::size_t at) {
    ntu[at + 0] = recon.theta_tarq;
    ntu[at + 1] = recon.phi_targ;
    ntu[at + 2] = recon.beta;
    ntu[at + 3] = recon.phi_s;
    ntu[at + 4] = recon.phi_c;
    ntu[at + 5] = main.reaction.beta;
    ntu[at + 6] = vertex.phi_s;
    ntu[at + 7] = vertex.phi_c;
}
// results_write.f:243-267: the pi0 photons (12 columns from `at`)
void FillPhotonColumns(const MainEvent& main, std::vector<double>& ntu, std::size_t at) {
    ntu[at + 0] = main.output.xcal_gamma1;
    ntu[at + 1] = main.output.ycal_gamma1;
    for (std::size_t i = 0; i < 4; ++i) ntu[at + 2 + i] = main.output.gamma1[i];
    ntu[at + 6] = main.output.xcal_gamma2;
    ntu[at + 7] = main.output.ycal_gamma2;
    for (std::size_t i = 0; i < 4; ++i) ntu[at + 8 + i] = main.output.gamma2[i];
}
}  // namespace

// NtupleInit.f (using_tgt_field): the 8 polarized-target angle columns
const std::vector<NtupleColumn>& TargetFieldNtupleColumns() {
    static const std::vector<NtupleColumn> c = {
        {"th_tarq", "recon.theta_tarq (angle q - polarization; NaN for targ_pol = 0, D-067 T16)", "rad",
         "results_write.f:269-285"},
        {"phitarq", "recon.phi_targ", "rad", "results_write.f:269-285"},
        {"beta", "recon.beta", "rad", "results_write.f:269-285"},
        {"phis", "recon.phi_s (Sivers angle)", "rad", "results_write.f:269-285"},
        {"phic", "recon.phi_c (Collins angle)", "rad", "results_write.f:269-285"},
        {"betai", "main.reaction.beta", "rad", "results_write.f:269-285"},
        {"phisi", "vertex.phi_s", "rad", "results_write.f:269-285"},
        {"phici", "vertex.phi_c", "rad", "results_write.f:269-285"},
    };
    return c;
}

const std::vector<NtupleColumn>& NtupleColumnsFor(const RunSetup& s) { return UpstreamNtupleColumns(s); }

bool FillNtuple(const RunSetup& s, const MainEvent& main, const Event& vertex, const Event& orig, const Event& recon,
                std::vector<double>& ntu) {
    return FillUpstreamNtuple(s, main, vertex, orig, recon, ntu);
}

// Fortran (upstream simc_gfortran @ 59ccdf6): NtupleInit.f:84-247 (tags), results_write.f:145-320 (values).
// Columns 1-24 the arms; 25-40 common to every reaction; then either the meson block (pion, kaon, delta, semi, rho:
// 41-64 [+ rho 3] [+ pi0 12] [+ target field 8]) or the (e,e'p) block (41-53).

namespace {
const std::vector<NtupleColumn>& UpstreamCommonColumns() {
    static const std::vector<NtupleColumn> c = [] {
        std::vector<NtupleColumn> v = ArmColumns();
        const std::vector<NtupleColumn> tail = {
            {"q", "recon.q/1000", "GeV/c", "results_write.f:147"},
            {"nu", "recon.nu/1000", "GeV", "results_write.f:149"},
            {"Q2", "recon.Q2/1e6", "(GeV/c)^2", "results_write.f:151"},
            {"W", "recon.W/1000", "GeV", "results_write.f:153"},
            {"xbj", "recon.xbj", "", "results_write.f:155"},
            {"epsilon", "recon.epsilon", "", "results_write.f:157"},
            {"Em", "recon.Em/1000", "GeV", "results_write.f:159"},
            {"Pm", "recon.Pm/1000", "GeV/c", "results_write.f:161"},
            {"qi", "vertex.q/1000", "GeV/c", "results_write.f:163"},
            {"nui", "vertex.nu/1000", "GeV", "results_write.f:165"},
            {"Q2i", "vertex.Q2/1e6", "(GeV/c)^2", "results_write.f:167"},
            {"Wi", "main.reaction.w/1000 (set in the meson block only: 0 for (e,e'p), U-B1; rho: GeV/1000, D-056 R5)",
             "GeV", "results_write.f:169"},
            {"xbji", "vertex.xbj", "", "results_write.f:171"},
            {"epsiloni", "main.epsilon (set in the meson block only: 0 for (e,e'p), U-B1)", "", "results_write.f:173"},
            {"Emi", "vertex.Emiss/1000", "GeV", "results_write.f:175"},
            {"Pmi", "vertex.Pmiss/1000", "GeV/c", "results_write.f:177"},
        };
        v.insert(v.end(), tail.begin(), tail.end());
        return v;
    }();
    return c;
}

// NtupleInit.f:114-224 for the given flags (the tag list exactly as results_write.f:178-286 writes the values)
std::vector<NtupleColumn> UpstreamMesonColumns(bool semi, bool kaon, bool rho, bool pizero, bool field) {
    std::vector<NtupleColumn> c = UpstreamCommonColumns();
    const std::vector<NtupleColumn> mid = {
        {"missmass", "main.output.mm/1000 (nucleon)", "GeV", "results_write.f:180"},
        {"mmnuc", "main.output.mmA/1000 (nucleus)", "GeV", "results_write.f:182"},
        {"phad", "recon.p.P/1000", "GeV/c", "results_write.f:184"},
        {"t", "main.output.t/1e6 (recon)", "GeV^2", "results_write.f:186"},
        {"ti", "main.reaction.t/1e6 (vertex; rho: GeV^2/1e6, D-056 R5)", "GeV^2", "results_write.f:188"},
        {"z", "recon.zhad", "", "results_write.f:190"},
        {"zi", "vertex.zhad", "", "results_write.f:192"},
        {"pt2", "recon.pt2/1e6", "GeV^2", "results_write.f:194"},
        {"pt2i", "vertex.pt2/1e6", "GeV^2", "results_write.f:196"},
        {"thetapq", "recon.theta_pq", "rad", "results_write.f:198"},
        {"phipq", "recon.phi_pq", "rad", "results_write.f:200"},
        {"thetapqi", "main.reaction.theta_pq", "rad", "results_write.f:202"},
        {"phipqi", "main.reaction.phi_pq", "rad", "results_write.f:204"},
        {"pmpar", "recon.PmPar/1000", "GeV/c", "results_write.f:206"},
        {"pmper", "recon.PmPer/1000", "GeV/c", "results_write.f:208"},
        {"pmoop", "recon.PmOop/1000", "GeV/c", "results_write.f:210"},
        {"fry", "-main.target.rastery", "cm", "results_write.f:212"},
        {"radphot", "main.output.radphot/1000", "GeV", "results_write.f:214"},
        {"pfermi", "pfer/1000*sign(pfermi_hat.uq) (vertex uq; 0 for pfer = 0)", "GeV/c", "results_write.f:215-218"},
        {"siglab", "main.weights.sigcc", "ub/MeV/sr^2 (or /MeV^2)", "results_write.f:220"},
    };
    c.insert(c.end(), mid.begin(), mid.end());
    if (semi)
        c.push_back({"sighad", "main.output.sigcm (SIDIS sig_had)", "GeV^-2", "results_write.f:222"});
    else
        c.push_back({"sigcm", "main.output.sigcm", "ub/MeV^2/rad", "results_write.f:222"});
    if (kaon) {
        // FORTRAN-BUG(U-A2): upstream NtupleInit.f:155-163 declares only saghai, factor for doing_kaon (no sigcm) while
        // results_write.f:222-227 writes sigcm, sigcm1, sigcm2, so the Fortran STOPs at the first event
        // (results_write.f:316-320). Corrected in both modes: every written value has its tag (66 columns).
        c.push_back({"saghai", "main.output.sigcm1 (Saghai model; 0 as built, D-043 F1)", "ub/MeV^2/rad",
                     "results_write.f:225"});
        c.push_back({"factor", "main.output.sigcm2 (factorized model)", "ub/MeV^2/rad", "results_write.f:227"});
    }
    c.push_back({"Weight", "main.weights.weight", "", "results_write.f:230"});
    c.push_back({"decdist", "main.output.decdist", "cm", "results_write.f:232"});
    c.push_back({"Mhadron", "sqrt(main.output.Mh2_final)", "MeV", "results_write.f:234"});
    if (rho) {
        c.push_back({"Mrho", "main.output.rhomass", "MeV", "results_write.f:237"});
        c.push_back({"Thrho", "main.output.rhotheta", "rad", "results_write.f:239"});
        // (a second tag "mmnuc", as upstream NtupleInit.f:180: the tree has two branches of that name)
        c.push_back({"mmnuc", "main.output.mmA/1000 (missing mass, nucleus; same value as column 42)", "GeV",
                     "results_write.f:241"});
    }
    if (pizero) {
        const auto& g = PhotonColumns();
        c.insert(c.end(), g.begin(), g.end());
    }
    if (field) {
        // FORTRAN-BUG(U-A4): upstream results_write.f:10 ntu(80) (and NtupleTag(80), make_root_tree) overflow with pi0 +
        // using_tgt_field (84 values); SIMC++ sizes the row to the layout (no overflow), in both modes.
        for (const auto& f : TargetFieldNtupleColumns()) c.push_back({f.name, f.source, f.units, "results_write.f:269-285"});
    }
    return c;
}

const std::vector<NtupleColumn>& UpstreamEepColumns() {
    static const std::vector<NtupleColumn> c = [] {
        std::vector<NtupleColumn> v = UpstreamCommonColumns();
        const auto& e = EepBlockColumns();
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

// Fortran: upstream results_write.f:1-326 (59ccdf6)
bool FillUpstreamNtuple(const RunSetup& s, const MainEvent& main, const Event& vertex, const Event& orig,
                        const Event& recon, std::vector<double>& ntu) {
    const ReactionFlags& f = s.flags;
    const bool meson = UpstreamMeson(f);
    // results_write.f:43-141 (unknown arm: 1-24 keep their content)
    const ArmSide side = FillArms(s, main, orig, recon, ntu.data());
    if (!meson) FillEepBlock(s, main, recon, ntu, 40);   // results_write.f:32-40, 287-313: columns 41-53
    std::size_t m = 24;
    // results_write.f:146-177
    ntu[m++] = recon.q / 1000.;
    ntu[m++] = recon.nu / 1000.;
    ntu[m++] = recon.Q2 / 1.e6;
    ntu[m++] = recon.W / 1000.;
    ntu[m++] = recon.xbj;
    ntu[m++] = recon.epsilon;
    ntu[m++] = recon.Em / 1000.;
    ntu[m++] = recon.Pm / 1000.;
    ntu[m++] = vertex.q / 1000.;
    ntu[m++] = vertex.nu / 1000.;
    ntu[m++] = vertex.Q2 / 1.e6;
    // FORTRAN-QUIRK(U-B1): 0 for (e,e'p) (main%W set in the meson block only)
    ntu[m++] = main.reaction.w / 1000.;
    ntu[m++] = vertex.xbj;
    ntu[m++] = main.reaction.epsilon;          // FORTRAN-QUIRK(U-B1): idem
    ntu[m++] = vertex.Emiss / 1000.;
    ntu[m++] = vertex.Pmiss / 1000.;
    if (!meson) return side != ArmSide::Unknown;   // (e,e'p) block already in ntu[40..52]

    // results_write.f:178-286
    const FermiMomentum& F = main.fermi;
    ntu[m++] = main.output.mm / 1000.;
    ntu[m++] = main.output.mmA / 1000.;
    ntu[m++] = recon.p.P / 1000.;
    ntu[m++] = main.output.t / 1.e6;
    ntu[m++] = main.reaction.t / 1.e6;
    ntu[m++] = recon.zhad;
    ntu[m++] = vertex.zhad;
    ntu[m++] = recon.pt2 / 1.e06;
    ntu[m++] = vertex.pt2 / 1.e06;
    ntu[m++] = recon.theta_pq;
    ntu[m++] = recon.phi_pq;
    ntu[m++] = main.reaction.theta_pq;
    ntu[m++] = main.reaction.phi_pq;
    ntu[m++] = recon.PmPar / 1000.;
    ntu[m++] = recon.PmPer / 1000.;
    ntu[m++] = recon.PmOop / 1000.;
    ntu[m++] = -main.target.rastery;
    ntu[m++] = main.output.radphot / 1000.;
    double dummy = F.pferx * vertex.uq.x + F.pfery * vertex.uq.y + F.pferz * vertex.uq.z;
    if (dummy == 0) dummy = 1.e-20;
    ntu[m++] = F.pfer / 1000. * std::fabs(dummy) / dummy;
    ntu[m++] = main.weights.sigcc;
    ntu[m++] = main.output.sigcm;
    if (f.doing_kaon) {
        ntu[m++] = main.output.sigcm1;   // sigcm - saghai model
        ntu[m++] = main.output.sigcm2;   // sigcm - factorized.
    }
    ntu[m++] = main.weights.weight;
    ntu[m++] = main.output.decdist;
    ntu[m++] = std::sqrt(main.output.Mh2_final);
    if (f.doing_rho) {
        ntu[m++] = main.output.rhomass;
        ntu[m++] = main.output.rhotheta;
        ntu[m++] = main.output.mmA / 1000;
    }
    if (f.doing_pizero) {
        FillPhotonColumns(main, ntu, m);
        m += 12;
    }
    if (UpstreamField(s)) {
        FillTargetFieldColumns(main, vertex, recon, ntu, m);
        m += 8;
    }
    if (m != ntu.size()) throw std::logic_error("FillUpstreamNtuple: row size does not match the layout");
    return side != ArmSide::Unknown;
}

}  // namespace simc
