// src/core/RunSetup.cpp — see include/simc/core/RunSetup.h.
// The derived reaction flags of dbase.f (doing_hydpi, doing_deutkaon, doing_eep, ...: which reaction family on which
// target class), the reaction title of the .hist report and the minimal RunSetup made from the raw parameters. The
// full set-up (limits, theory tables, radiative corrections) is built by setup/SetupBuilder.cpp on top of this.
#include "simc/core/RunSetup.h"

#include <cmath>

#include "simc/core/SimcConstants.h"

namespace simc {

namespace {
using constants::degrad;   // constants.inc degrad
int nint(double x) { return static_cast<int>(std::lround(x)); }
// Collects the dbase.f STOP conditions (the caller decides whether a problem is fatal: the set-up refuses the run).
void problem(std::vector<std::string>* v, const std::string& s) { if (v) v->push_back(s); }
}  // namespace

// Fortran: dbase.f l.124-234
ReactionFlags DeriveReactionFlags(const SimcParameters& p, std::vector<std::string>* problems) {
    ReactionFlags f;
    f.doing_pion = p.doing_pion;
    f.doing_kaon = p.doing_kaon;
    f.doing_delta = p.doing_delta;
    f.doing_semi = p.doing_semi;
    f.doing_rho = p.doing_rho;
    f.doing_phsp = p.doing_phsp;
    f.doing_pizero = p.doing_pizero;
    f.doing_hplus = p.doing_hplus;
    f.do_fermi = p.do_fermi;
    f.using_tgt_field = p.using_tgt_field;
    f.doing_nuc_elast = p.doing_nuc_elast;   // stays set like the Fortran logical (tested on its own in event.f/init.f)
    const int A = nint(p.targ.A);   // the target class is decided on nint(targ%A): 1 = H, 2 = D, >= 3 nucleus

    // --- 1. semi-inclusive: doing_pion/doing_kaon with doing_semi select the SIDIS hadron (dbase.f:127-134)
    if (f.doing_pion && f.doing_semi) { f.doing_semipi = true; f.doing_semika = false; f.doing_pion = false; }
    if (f.doing_kaon && f.doing_semi) { f.doing_semika = true; f.doing_semipi = false; f.doing_kaon = false; }

    // SIMC++ (finding U-D2): the Fortran keeps doing_nuc_elast set when another family wins the if-chain below and then
    // mixes the elastic kinematics into that reaction (event.f:517/546 at 20d46fc); such an input is refused.
    if (f.doing_nuc_elast && (f.doing_pion || f.doing_kaon || f.doing_delta || f.doing_semi || f.doing_rho ||
                              f.doing_semipi || f.doing_semika || f.doing_phsp))
        problem(problems, "STOP doing_nuc_elast cannot be combined with another doing_* reaction flag or doing_phsp");

    // --- 2. one reaction family per run (the first true flag of the dbase.f if-chain wins), split by target class;
    //        the coherent channels (which_* >= 10) are run as on a single nucleon (the doing_hyd* flag)
    if (f.doing_pion) {
        if (A == 1 && p.which_pion == 1 && !f.doing_pizero) problem(problems, "STOP Pi- production from Hydrogen not allowed!");
        if (A <= 2 && p.which_pion >= 10) problem(problems, "STOP Coherent production from Hydrogen/Deuterium not allowed!");
        if (A == 3 && p.which_pion == 11) problem(problems, "STOP Coherent Pi- production from 3He not allowed!");  // dbase.f:142-143
        if (A == 4 && p.which_pion >= 10) problem(problems, "STOP Coherent production from 4He not allowed!");     // dbase.f:144-145
        f.doing_hydpi = A == 1;
        f.doing_deutpi = A == 2;
        f.doing_hepi = A >= 3;
        if (p.which_pion >= 10) { f.doing_hydpi = true; f.doing_deutpi = false; f.doing_hepi = false; }
    } else if (f.doing_kaon) {
        if (A == 1 && p.which_kaon == 2) problem(problems, "STOP Sigma- production from Hydrogen not allowed!");
        if (A <= 2 && p.which_kaon >= 10) problem(problems, "STOP Coherent production from Hydrogen/Deuterium not allowed!");
        f.doing_hydkaon = A == 1;
        f.doing_deutkaon = A == 2;
        f.doing_hekaon = A >= 3;
        if (p.which_kaon >= 10) { f.doing_hydkaon = true; f.doing_deutkaon = false; f.doing_hekaon = false; }
    } else if (f.doing_delta) {
        f.doing_hyddelta = A == 1;
        f.doing_deutdelta = A == 2;
        f.doing_hedelta = A >= 3;
    } else if (f.doing_semi) {
        f.doing_hydsemi = A == 1;
        f.doing_deutsemi = A == 2;
        f.doing_hesemi = A >= 3;
        if (f.doing_hydsemi && f.do_fermi) f.do_fermi = false;
    } else if (f.doing_rho) {
        f.doing_hydrho = A == 1;
        f.doing_deutrho = A == 2;
        f.doing_herho = A == 3;   // FORTRAN-DIFF-CANDIDATE(D-018): dbase.f:213 uses .eq.3 (other he* flags .ge.3). Intended? (rho A >= 4 is refused by the set-up)
    } else if (f.doing_nuc_elast) {   // upstream dbase.f:216-218 (4df7351): A(e,e')A, no hyd_elast/deuterium/heavy
        f.doing_eep = true;
    } else {   // no production flag: (e,e'p)
        f.doing_eep = true;
        f.doing_hyd_elast = A == 1;
        f.doing_deuterium = A == 2;
        f.doing_heavy = A >= 3;
    }
    // --- 3. dbase.f:227-234: phsp switches the reaction flags off but keeps doing_hyd_elast & co. (the elastic
    //        kinematics of complete_ev still run for H + phsp, see FORTRAN_DIFFERENCES.md D-031)
    if (f.doing_phsp) {
        f.doing_eep = f.doing_pion = f.doing_kaon = f.doing_delta = f.doing_rho = false;
    }
    return f;
}

// Fortran: simc.f:report l.664-790 (the title line of the .hist; also used in the 'reaction not available' message)
std::string ReactionTitle(const ReactionFlags& f, const SimcParameters& p) {
    const bool plus = f.doing_hplus;
    if (f.doing_eep) {
        if (f.doing_hyd_elast) return "H(e,e'p)";
        if (f.doing_deuterium) return "D(e,e'p)";
        if (f.doing_heavy) return "A(e,e'p)";
        if (f.doing_nuc_elast) return "A(e,e')A";   // upstream simc.f:682-683
    } else if (f.doing_semi) {
        const char* h = f.doing_semipi ? (plus ? "pi+" : "pi-") : (plus ? "k+" : "k-");
        const std::string t = p.targ.A == 1 ? "H" : (p.targ.A == 2 ? "D" : "A");
        return t + "(e,e'" + h + ")X";
    } else if (f.doing_rho) {
        return "H(e,e'rho)";
    } else if (f.doing_delta) {
        return f.doing_hyddelta ? "H(e,e'p)pi" : (f.doing_deutdelta ? "D(e,e'p)pi" : "A(e,e'p)pi");
    } else if (f.doing_pion) {
        return f.doing_deutpi ? "D(e,e'pi)" : ((f.doing_hydpi && p.targ.A == 1) ? "H(e,e'pi)" : "A(e,e'pi)");
    } else if (f.doing_kaon) {
        return f.doing_deutkaon ? "D(e,e'K)" : ((f.doing_hydkaon && p.targ.A == 1) ? "H(e,e'K)" : "A(e,e'K)");
    } else if (f.doing_phsp) {
        return "PHASE SPACE";
    }
    return "unknown";
}

namespace {
// Fortran: dbase.f:dbase_read (l.238-244, kinematics_main): code, momentum and central angle of one arm
void centralArm(int code, const SimcParameters::Arm& a, ArmSetup& o) {
    o.code = code;
    o.P = a.P;
    o.theta = std::abs(a.theta) / degrad;
    o.cos_th = std::cos(o.theta);
    o.sin_th = std::sin(o.theta);
}
}  // namespace

RunSetup RunSetup::FromParameters(const SimcParameters& p, const std::string& run_name) {
    RunSetup s;
    s.params = p;
    s.flags = DeriveReactionFlags(p);
    s.run.name = run_name;
    // STYLE.R9: the input values that code outside the set-up reads, copied once here (no conversion)
    s.run.ngen = p.ngen;
    s.run.random_seed = p.random_seed;
    s.run.random_state_file = p.random_state_file;
    s.run.Nntu = p.Nntu;
    s.run.charge = p.EXPER.charge;
    s.beam.Ebeam = p.Ebeam;   // dbase.f:238 (kinematics_main)
    s.beam.correct_raster = p.correct_raster;
    // dbase.f:238-244 (kinematics_main): arm codes, central momenta and angles in rad (the input is in degrees; the
    // sign of theta only selects the side of the beam, which is carried by the arm phi, set by BuildRunSetup)
    centralArm(p.electron_arm, p.spec.e, s.arms.e);
    centralArm(p.hadron_arm, p.spec.p, s.arms.p);
    s.spectrometers.using_HMScoll = p.using_HMScoll;
    s.spectrometers.using_SHMScoll = p.using_SHMScoll;
    s.spectrometers.drift_to_cal = p.drift_to_cal;
    s.targ.input = p.targ;
    s.targ.pol = p.targ_pol;
    s.targ.using_Eloss = p.using_Eloss;       // (+ dbase.f:542-547 adjustments in BuildRunSetup)
    s.targ.correct_Eloss = p.correct_Eloss;
    s.targ.using_Coulomb = p.using_Coulomb;
    s.targ.field_file = p.tgt_field_file;
    s.rad.one_tail = p.one_tail;
    s.rad.intcor_mode = p.intcor_mode;
    s.rad.use_expon = p.use_expon;
    s.rad.use_offshell_rad = p.use_offshell_rad;
    s.rad.Egamma_gen_max = p.Egamma_gen_max;
    s.rad.dE_edge_test = p.dE_edge_test;
    s.limits.hard_cuts = p.hard_cuts;
    s.reaction.which_pion = p.which_pion;
    s.reaction.which_kaon = p.which_kaon;
    s.reaction.pizero_ngamma = p.pizero_ngamma;
    s.reaction.doing_decay = p.doing_decay;
    s.reaction.ctau = p.ctau;
    s.reaction.deForest_flag = p.deForest_flag;
    s.reaction.transparency = p.transparency;
    s.reaction.requested = {p.doing_pion, p.doing_kaon, p.doing_delta, p.doing_rho, p.doing_semi};
    s.reaction.sidis = {p.pt_b_param, p.sigc_flag, p.sigc_nbin, p.sigc_kin_min, p.sigc_kin_max, p.sigc_kin_ind};
    return s;
}

}  // namespace simc
