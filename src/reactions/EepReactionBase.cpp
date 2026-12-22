// src/reactions/EepReactionBase.cpp — see include/simc/reactions/EepReactionBase.h.
// The (e,e'p) event chain common to H, D and A targets (and the base of the meson-production reactions):
// complete_ev (from the generated angles and energies, solve the kinematics: q, the hadron momentum, missing energy
// and momentum, the spectrometer quantities), complete_recon_ev (the same from the reconstructed arms) and the weight
// of complete_main (spectral function x Jacobian x generation weight x cross section).
// Fortran: simc_gfortran/event.f. Operation order follows the Fortran source; x**2 is x*x (D-024), x**3 is (x*x)*x
// (__powidf2).
#include "simc/reactions/EepReactionBase.h"

#include <cmath>
#include <iostream>
#include <stdexcept>

#include "simc/core/Errors.h"
#include "simc/core/Event.h"
#include "simc/core/SimcConstants.h"
#include "simc/material/FortranFormat.h"
#include "simc/setup/KinematicsUtils.h"
#include "simc/stages/IRandom.h"

namespace simc {
namespace reactions {

namespace {
inline double sq(double x) { return x * x; }
// gfortran MAX/MIN of two reals: mvar = a; if (b > mvar || isnan(mvar)) mvar = b  (resp. b < mvar)
inline double fmaxF(double a, double b) { return (b > a || std::isnan(a)) ? b : a; }
inline double fminF(double a, double b) { return (b < a || std::isnan(a)) ? b : a; }
}  // namespace

EepReactionBase::EepReactionBase(std::string name) : name_(std::move(name)), log_(&std::cout) {}

void EepReactionBase::configure(const Json& config, const RunSetup& setup) {
    targ_pol_ = setup.targ.pol;
    if (config.is_object() && config.contains("verbose") && !config.at("verbose").get<bool>()) log_ = nullptr;
}

void EepReactionBase::init(const StageContext& ctx) {
    s_ = &ctx.setup;
    target_ = &ctx.requireTarget("reaction '" + name_ + "'");
    radiator_ = &ctx.requireRadiator("reaction '" + name_ + "'");
    physics_ = ctx.physics;   // required by completeMain only
    mainCtx_ = MainContext::FromSetup(ctx.setup);
}

const RunSetup& EepReactionBase::setup() const {
    if (!s_) throw std::logic_error("reaction '" + name_ + "': init() was not called");
    return *s_;
}

CompleteEvFn EepReactionBase::completeEvFn() {
    return [this](MainEvent& m, Event& v, IRandom& r) { return completeEv(m, v, r); };
}

namespace {
// Fortran: event.f:complete_ev (l.517-524, upstream 20d46fc: also doing_nuc_elast, Mh = the nucleus mass): the
// elastic electron energy. False when E' > Ein.
bool elasticElectronEnergy(const RunSetup& s, Event& vertex) {
    vertex.e.E = vertex.Ein * s.reaction.Mh / (s.reaction.Mh + vertex.Ein * (1. - vertex.ue.z));
    // FORTRAN-QUIRK(D-024): the only failure; at theta = 0 Ein*Mh/Mh can round 1 ulp above Ein.
    if (vertex.e.E > vertex.Ein) return false;
    vertex.e.P = vertex.e.E;
    vertex.e.delta = (vertex.e.P - s.arms.e.P) * 100. / s.arms.e.P;
    return true;
}

// Fortran: event.f:complete_ev (l.546-563; upstream 20d46fc: also doing_nuc_elast): elastic, p = q
void elasticHadron(const RunSetup& s, Event& vertex, std::ostream* log) {
    using constants::pi;
    vertex.Em = 0.0;
    vertex.Pm = 0.0;
    vertex.Mrec = 0.0;
    vertex.up.x = vertex.uq.x;
    vertex.up.y = vertex.uq.y;
    vertex.up.z = vertex.uq.z;
    vertex.p.P = vertex.q;
    vertex.p.theta = std::acos(vertex.up.z);
    if (std::fabs(vertex.up.x / std::sin(vertex.p.theta)) > 1 && log)
        *log << " cos(phi)=" << fortran::listReal(vertex.up.x / std::sin(vertex.p.theta)) << "\n";
    vertex.p.phi = std::atan2(vertex.up.y, vertex.up.x);
    if (vertex.p.phi < 0.) vertex.p.phi = vertex.p.phi + 2. * pi;
    SpectrometerAngles(s.arms.p.theta, s.arms.p.phi, vertex.p.xptar, vertex.p.yptar, vertex.p.theta, vertex.p.phi,
                       s.corrections);   // FORTRAN-BUG(D-028 F2) corrected inside (spectrometer_angles_clamp)
    vertex.p.E = std::sqrt(sq(vertex.p.P) + s.reaction.Mh2);
    vertex.p.delta = (vertex.p.P - s.arms.p.P) * 100. / s.arms.p.P;
}

// Fortran: event.f:complete_ev (l.565-609): D(e,e'p): the proton energy from the two-body recoil, and the jacobian
// |dEp'/dEm|. False without a (physical) solution.
bool deuteriumHadron(const RunSetup& s, MainEvent& main, Event& vertex, long ntried, std::ostream* log) {
    const double Mh2 = s.reaction.Mh2;
    vertex.Em = s.targ.Mtar_struck + s.targ.Mrec - s.targ.M;   // =2.2249 MeV
    vertex.Mrec = s.targ.M - s.targ.Mtar_struck + vertex.Em;   // =targ.Mrec
    const double a = -1. * vertex.q * (vertex.uq.x * vertex.up.x + vertex.uq.y * vertex.up.y + vertex.uq.z * vertex.up.z);
    const double b = sq(vertex.q);
    const double c = vertex.nu + s.targ.M;
    const double t = sq(c) - b + Mh2 - sq(vertex.Mrec);
    const double QA = 4. * (sq(a) - sq(c));
    const double QB = 4. * c * t;
    const double QC = -4. * sq(a) * Mh2 - sq(t);
    const double radical = sq(QB) - 4. * QA * QC;
    if (radical < 0) return false;
    vertex.p.E = (-QB - std::sqrt(radical)) / 2. / QA;
    // Check for two solutions, but only print warning if both are within event generation limits (l.588-593).
    const double Ehad2 = (-QB + std::sqrt(radical)) / 2. / QA;
    if (Ehad2 > s.limits.edge.p.E.min && Ehad2 < s.limits.edge.p.E.max && ntried <= 5000 && log) {
        *log << " The low-momentum solution to E_hadron is within the spectrometer generation\n"
             << " limits.  If it is in the acceptance, Its the end of the world as we know it!!!\n"
             << " E_hadron solns=" << fortran::listReal(vertex.p.E) << fortran::listReal(Ehad2) << "\n";
    }
    if (vertex.p.E <= s.reaction.Mh) return false;
    vertex.p.P = std::sqrt(sq(vertex.p.E) - Mh2);
    vertex.p.delta = (vertex.p.P - s.arms.p.P) * 100. / s.arms.p.P;
    // ........ the Jacobian here is |dEp'/dEm|
    main.weights.jacobian = (t * (c - vertex.p.E)
                             + 2 * c * vertex.p.E * (vertex.p.E - c)) / (2 * (sq(a) - sq(c)) * vertex.p.E + c * t);
    main.weights.jacobian = std::fabs(main.weights.jacobian);
    return true;
}

// Fortran: event.f:complete_ev (l.937-955, upstream 20d46fc: also doing_nuc_elast): Pm, recoil mass, Em and Trec by
// reaction. False for an unphysical heavy-target recoil (corrected mode).
bool vertexRecoil(const RunSetup& s, Event& vertex) {
    const ReactionFlags& f = s.flags;
    if (f.doing_hyd_elast || f.doing_nuc_elast) {
        vertex.Trec = 0.0;
    } else if (f.doing_deuterium) {
        vertex.Pm = vertex.Pmiss;
        vertex.Trec = std::sqrt(sq(vertex.Mrec) + sq(vertex.Pm)) - vertex.Mrec;
    } else if (f.doing_heavy) {
        vertex.Pm = vertex.Pmiss;
        // FORTRAN-BUG(D-033 F7): original Fortran event.f:944: `vertex%Mrec = sqrt(vertex%Emiss**2-vertex%Pmiss**2)`
        // without a guard: Emiss**2 < Pmiss**2 gives NaN Mrec/Em/Trec and the try still succeeds (a NaN Em even passes
        // the VERTEXedge tests of generate_rad, NaN comparisons being false); corrected because such a kinematics has
        // no physical recoil system: the try fails.
        const double mm2 = sq(vertex.Emiss) - sq(vertex.Pmiss);
        if (s.corrections.heavy_mrec_guard && !(mm2 >= 0)) return false;
        vertex.Mrec = std::sqrt(mm2);
        vertex.Em = s.targ.Mtar_struck + vertex.Mrec - s.targ.M;
        vertex.Trec = std::sqrt(sq(vertex.Mrec) + sq(vertex.Pm)) - vertex.Mrec;
    }
    if ((f.doing_deuterium || f.doing_heavy) && s.corrections.pmper_current_pm) {
        // FORTRAN-BUG(D-033 F5): original Fortran event.f:926: `vertex%PmPer = sqrt( max(0.e0, vertex%Pm**2 - ...) )` is
        // computed BEFORE vertex%Pm is assigned (l.940/943), i.e. from the previous try's Pm; corrected because PmPer
        // is the component of this event's missing momentum: recomputed with the current Pm.
        vertex.PmPer = std::sqrt(fmaxF(0.e0, sq(vertex.Pm) - sq(vertex.PmPar) - sq(vertex.PmOop)));
    }
    return true;
}

}  // namespace

// Fortran: event.f:complete_ev (l.504-506)
void EepReactionBase::electronDirection(Event& vertex) {
    vertex.ue.x = std::sin(vertex.e.theta) * std::cos(vertex.e.phi);
    vertex.ue.y = std::sin(vertex.e.theta) * std::sin(vertex.e.phi);
    vertex.ue.z = std::cos(vertex.e.theta);
}

// Fortran: event.f:complete_ev (l.507-511)
void EepReactionBase::hadronDirection(Event& vertex) {
    vertex.up.x = std::sin(vertex.p.theta) * std::cos(vertex.p.phi);
    vertex.up.y = std::sin(vertex.p.theta) * std::sin(vertex.p.phi);
    vertex.up.z = std::cos(vertex.p.theta);
}

// Fortran: event.f:complete_ev (l.530-539): nu, Q2, |q|, xbj and the direction of q
void EepReactionBase::virtualPhoton(Event& vertex) {
    using constants::Mp;
    vertex.nu = vertex.Ein - vertex.e.E;
    vertex.Q2 = 2 * vertex.Ein * vertex.e.E * (1. - vertex.ue.z);
    vertex.q = std::sqrt(vertex.Q2 + sq(vertex.nu));
    vertex.xbj = vertex.Q2 / 2. / Mp / vertex.nu;
    vertex.uq.x = -vertex.e.P * vertex.ue.x / vertex.q;
    vertex.uq.y = -vertex.e.P * vertex.ue.y / vertex.q;
    vertex.uq.z = (vertex.Ein - vertex.e.P * vertex.ue.z) / vertex.q;
    // FORTRAN-QUIRK(D-024): NaN (theta = 0, q = 0) does not trigger the STOP.
    if (std::fabs(sq(vertex.uq.x) + sq(vertex.uq.y) + sq(vertex.uq.z) - 1) > 0.01)
        throw FortranStop("Error in q vector normalization (event.f:538-539)");
}

// Fortran: event.f:complete_ev (l.914-926): missing momentum and its components (PmPer from the vertex%Pm on entry)
void EepReactionBase::vertexMissingMomentum(const RunSetup& s, Event& vertex) {
    vertex.Pmx = vertex.p.P * vertex.up.x - vertex.q * vertex.uq.x;
    vertex.Pmy = vertex.p.P * vertex.up.y - vertex.q * vertex.uq.y;
    vertex.Pmz = vertex.p.P * vertex.up.z - vertex.q * vertex.uq.z;
    vertex.Pmiss = std::sqrt(sq(vertex.Pmx) + sq(vertex.Pmy) + sq(vertex.Pmz));
    vertex.Emiss = vertex.nu + s.targ.M - vertex.p.E;
    const double oop_x = -vertex.uq.y;
    const double oop_y = vertex.uq.x;
    vertex.PmPar = (vertex.Pmx * vertex.uq.x + vertex.Pmy * vertex.uq.y + vertex.Pmz * vertex.uq.z);
    vertex.PmOop = (vertex.Pmx * oop_x + vertex.Pmy * oop_y) / std::sqrt(sq(oop_x) + sq(oop_y));
    // FORTRAN-QUIRK(D-024): for H elastic vertex%Pm is 0 (l.547), so PmPer = 0. For D/A see FORTRAN-BUG(D-033 F5);
    // the meson branches use the stale vertex%Pm as well (see their completeEv).
    vertex.PmPer = std::sqrt(fmaxF(0.e0, sq(vertex.Pm) - sq(vertex.PmPar) - sq(vertex.PmOop)));
}

// Fortran: event.f:complete_ev (l.1013-1016): r = cos(theta-theta0) of the electron, jacobian / r**3 (powi: (r*r)*r)
void EepReactionBase::electronAngleJacobian(MainEvent& main, const Event& vertex) {
    const double r = std::sqrt(1. + sq(vertex.e.yptar) + sq(vertex.e.xptar));
    main.weights.jacobian = main.weights.jacobian / (r * r * r);
}

// Fortran: event.f:complete_ev (l.1020-1024): the same for the hadron
void EepReactionBase::hadronAngleJacobian(MainEvent& main, const Event& vertex) {
    const double r = std::sqrt(1. + sq(vertex.p.yptar) + sq(vertex.p.xptar));
    main.weights.jacobian = main.weights.jacobian / (r * r * r);
}

// Fortran: event.f:complete_ev (l.1029-1040): energy loss and radiation length of both particles in the target
// (trip_thru_target, electron first: the order of the random draws)
void EepReactionBase::targetTraversals(MainEvent& main, const Event& vertex, double hadron_mass, IRandom& rng) {
    const RunSetup& s = setup();
    const ITarget::Traversal te = target_->tripThruTarget(ITarget::kElectron, main.target.z - s.targ.zoffset, vertex.e.E,
                                                          vertex.e.theta, constants::Me, ITarget::kSample, rng);
    main.target.Eloss[1] = te.eloss;
    main.target.radiationLengths[1] = te.radlen;
    const ITarget::Traversal tp = target_->tripThruTarget(ITarget::kHadron, main.target.z - s.targ.zoffset, vertex.p.E,
                                                          vertex.p.theta, hadron_mass, ITarget::kSample, rng);
    main.target.Eloss[2] = tp.eloss;
    main.target.radiationLengths[2] = tp.radlen;
    if (!s.targ.using_Eloss) {
        main.target.Eloss[1] = 0.0;
        main.target.Eloss[2] = 0.0;
    }
}

// Fortran: event.f:complete_ev (l.961-968): krel of the two-nucleon recoil system (deuterium meson production)
void EepReactionBase::krelDeuteron(const Event& vertex, double Mrec_struck) {
    const double mm2 = sq(vertex.Emiss) - sq(vertex.Pmiss);
    if (mm2 < 0 && log_)
        *log_ << " BAD MM!!!!! Emiss,Pmiss=" << fortran::listReal(vertex.Emiss) << fortran::listReal(vertex.Pmiss) << "\n";
    const double MM = std::sqrt(fmaxF(0.e0, mm2));
    krel_ = std::sqrt(fmaxF(0.e0, sq(MM) - 4. * sq(Mrec_struck)));
}

// Fortran: event.f:complete_ev (l.969-977): krel of the spectator pair (3He meson production)
void EepReactionBase::krelHelium(const Event& vertex, const simc::FermiMomentum& F) {
    const double mm2 = sq(vertex.Emiss) - sq(vertex.Pmiss);
    if (mm2 < 0 && log_)
        *log_ << " BAD MM!!!!! Emiss,Pmiss=" << fortran::listReal(vertex.Emiss) << fortran::listReal(vertex.Pmiss) << "\n";
    const double krelx = vertex.Pmx + 1.5 * F.pferx * F.pfer;
    const double krely = vertex.Pmy + 1.5 * F.pfery * F.pfer;
    const double krelz = vertex.Pmz + 1.5 * F.pferz * F.pfer;
    krel_ = std::sqrt(sq(krelx) + sq(krely) + sq(krelz));
    if (vertex.Em < 6.0) krel_ = -krel_;   // bound state test???
}

// Fortran: event.f:complete_ev (l.432-1054), branches doing_hyd_elast / doing_deuterium / doing_heavy / doing_phsp and the
// common part. (The pion/kaon/delta/rho/semi branches l.611-903 are the completeEv overrides of PionProduction & co.)
bool EepReactionBase::completeEv(MainEvent& main, Event& vertex, IRandom& rng) {
    const RunSetup& s = setup();
    const ReactionFlags& f = s.flags;

    main.weights.jacobian = 1.0;   // l.498
    electronDirection(vertex);
    if (!f.doing_hyd_elast && !f.doing_rho && !f.doing_nuc_elast) hadronDirection(vertex);   // upstream l.507 adds nuc_elast
    if ((f.doing_hyd_elast || f.doing_nuc_elast) && !elasticElectronEnergy(s, vertex)) return false;
    virtualPhoton(vertex);

    if (f.doing_hyd_elast || f.doing_nuc_elast) {
        elasticHadron(s, vertex, log_);
    } else if (f.doing_deuterium) {
        if (!deuteriumHadron(s, main, vertex, ntried_, log_)) return false;
    } else if (f.doing_phsp) {   // l.709-716
        vertex.p.P = s.arms.p.P;
        vertex.p.E = std::sqrt(s.reaction.Mh2 + sq(vertex.p.P));
        vertex.p.delta = (vertex.p.P - s.arms.p.P) * 100. / s.arms.p.P;
    }
    // doing_heavy: no p-side block (E_p, P_p, delta were generated); pion/kaon/delta/rho/semi (l.611-903): in the
    // completeEv overrides of PionProduction and its subclasses

    vertexMissingMomentum(s, vertex);
    if (!vertexRecoil(s, vertex)) return false;

    // l.964-977: krel only for deut/he pion/kaon. FORTRAN-QUIRK(D-033 F8): ntup%krel = the SAVEd local krel, never
    // assigned on the (e,e'p) branches (0).
    main.output.krel = krel_;

    // upstream event.f:990-991 (e4dd175): z and pt^2 of the vertex are computed for every reaction (no random numbers).
    // main.reaction.theta_pq is the value of the meson block (event.f:727), i.e. the previous value for the (e,e'p)
    // branches.
    vertex.zhad = vertex.p.E / vertex.nu;
    vertex.pt2 = sq(vertex.p.P) * (1.0 - sq(std::cos(main.reaction.theta_pq)));

    // l.1013-1024
    electronAngleJacobian(main, vertex);
    // FORTRAN-DIFF-CANDIDATE(D-033 F4): event.f:1020-1024 applies the hadron 1/cos**3(theta-theta0) jacobian only for
    // doing_heavy/pion/kaon/delta/semi, NOT for D(e,e'p), although the proton angles are generated in xptar/yptar and
    // genvol contains dOmega_p (simc.f:388). Question for an expert: is the missing jacobian for D intended?
    // Kept as the Fortran in both modes.
    if (f.doing_heavy || f.doing_pion || f.doing_kaon || f.doing_delta || f.doing_semi) hadronAngleJacobian(main, vertex);
    targetTraversals(main, vertex, s.reaction.Mh, rng);

    radiator_->initEvent(main, vertex);   // l.1045 radc_init_ev
    return true;
}

namespace {
// The x and y axes of a frame (event.f new_x_* / new_y_*).
struct FrameAxes {
    double x_x{0}, x_y{0}, x_z{0}, y_x{0}, y_y{0}, y_z{0};
};

// Fortran: event.f:complete_recon_ev (l.1099-1115): unit vectors of the reconstructed electron and hadron, then the
// virtual photon: nu, Q2, |q| and its direction (electron mass neglected)
void reconDirectionsAndPhoton(Event& recon) {
    recon.ue.x = std::sin(recon.e.theta) * std::cos(recon.e.phi);
    recon.ue.y = std::sin(recon.e.theta) * std::sin(recon.e.phi);
    recon.ue.z = std::cos(recon.e.theta);
    recon.up.x = std::sin(recon.p.theta) * std::cos(recon.p.phi);
    recon.up.y = std::sin(recon.p.theta) * std::sin(recon.p.phi);
    recon.up.z = std::cos(recon.p.theta);

    recon.nu = recon.Ein - recon.e.E;
    recon.Q2 = 2 * recon.Ein * recon.e.E * (1 - recon.ue.z);
    recon.q = std::sqrt(recon.Q2 + sq(recon.nu));
    recon.uq.x = -recon.e.P * recon.ue.x / recon.q;
    recon.uq.y = -recon.e.P * recon.ue.y / recon.q;
    recon.uq.z = (recon.Ein - recon.e.P * recon.ue.z) / recon.q;
}

// Fortran: event.f:complete_recon_ev (l.1160-1186): phi_pq, the azimuth of the hadron around q, in the frame where y
// is normal to the scattering plane
void reconPhiPq(Event& recon) {
    using constants::pi;
    const double qx = -recon.uq.y;
    const double qy = recon.uq.x;
    const double qz = recon.uq.z;
    const double px = -recon.up.y;
    const double py = recon.up.x;
    const double pz = recon.up.z;
    double dummy = std::sqrt((sq(qx) + sq(qy)) * (sq(qx) + sq(qy) + sq(qz)));
    const double dummy_x = dummy;
    FrameAxes a;
    a.x_x = -qx * qz / dummy;
    a.x_y = -qy * qz / dummy;
    a.x_z = (sq(qx) + sq(qy)) / dummy;
    dummy = std::sqrt(sq(qx) + sq(qy));
    a.y_x = qy / dummy;
    a.y_y = -qx / dummy;
    a.y_z = 0.0;
    // U.3: gfortran -O folds the two signs of px*new_x_x = (-up%y)*(-qx*qz/dummy) into up%y*(qx*qz/dummy)
    // (objdump of event.o, complete_recon_ev 0x4587/0x45d7). For a finite up%y the product is the same number; for a
    // failed hadron reconstruction (recon%up NaN) the NaN of p_new_x, and so of phi_pq, keeps the sign of up%y instead
    // of the flipped one (u59_rho_h_k1_rad_A entry 57257: phipq +nan in the Fortran).
    const double p_new_x = recon.up.y * (qx * qz / dummy_x) + py * a.x_y + pz * a.x_z;
    const double p_new_y = px * a.y_x + py * a.y_y + pz * a.y_z;
    if ((sq(p_new_x) + sq(p_new_y)) == 0.)
        recon.phi_pq = 0.0;
    else
        recon.phi_pq = std::acos(p_new_x / std::sqrt(sq(p_new_x) + sq(p_new_y)));
    if (p_new_y < 0.) recon.phi_pq = 2 * pi - recon.phi_pq;
}

// Fortran: event.f:complete_recon_ev (l.1189-1271): polarized-target angles phi_targ, beta, phi_s, phi_c, theta_tarq
void reconTargetPolarizationAngles(Event& recon, double targ_Bangle, double targ_pol) {
    using constants::pi;
    double qx = -recon.uq.y;
    double qy = recon.uq.x;
    double qz = recon.uq.z;
    double targx = -targ_pol * std::sin(std::fabs(targ_Bangle));
    double targy = 0.0;
    double targz = targ_pol * std::cos(std::fabs(targ_Bangle));
    double dummy = std::sqrt((sq(qx) + sq(qy)) * (sq(qx) + sq(qy) + sq(qz)));
    double new_x_x = -qx * qz / dummy;
    double new_x_y = -qy * qz / dummy;
    double new_x_z = (sq(qx) + sq(qy)) / dummy;
    dummy = std::sqrt(sq(qx) + sq(qy));
    double new_y_x = qy / dummy;
    double new_y_y = -qx / dummy;
    double new_y_z = 0.0;
    const double p_new_x = targx * new_x_x + targy * new_x_y + targz * new_x_z;
    const double p_new_y = targx * new_y_x + targy * new_y_y + targz * new_y_z;
    recon.phi_targ = std::atan2(p_new_y, p_new_x);
    if (recon.phi_targ < 0.) recon.phi_targ = 2. * pi + recon.phi_targ;

    qx = -recon.uq.y;
    qy = recon.uq.x;
    qz = recon.uq.z;
    targx = -targ_pol * std::sin(std::fabs(targ_Bangle));
    targy = 0.0;
    targz = targ_pol * std::cos(std::fabs(targ_Bangle));
    const double px = -recon.up.y;
    const double py = recon.up.x;
    const double pz = recon.up.z;
    dummy = std::sqrt(sq(qy * pz - qz * py) + sq(qz * px - qx * pz) + sq(qx * py - qy * px));
    new_y_x = (qy * pz - qz * py) / dummy;
    new_y_y = (qz * px - qx * pz) / dummy;
    new_y_z = (qx * py - qy * px) / dummy;
    dummy = std::sqrt(sq(new_y_y * qz - new_y_z * qy) + sq(new_y_z * qx - new_y_x * qz) + sq(new_y_x * qy - new_y_y * qx));
    new_x_x = (new_y_y * qz - new_y_z * qy) / dummy;
    new_x_y = (new_y_z * qx - new_y_x * qz) / dummy;
    new_x_z = (new_y_x * qy - new_y_y * qx) / dummy;
    const double targ_new_x = targx * new_x_x + targy * new_x_y + targz * new_x_z;
    const double targ_new_y = targx * new_y_x + targy * new_y_y + targz * new_y_z;
    recon.beta = std::atan2(targ_new_y, targ_new_x);
    if (recon.beta < 0.) recon.beta = 2. * pi + recon.beta;
    recon.phi_s = recon.phi_pq - recon.phi_targ;
    if (recon.phi_s < 0.) recon.phi_s = 2 * pi + recon.phi_s;
    recon.phi_c = recon.phi_pq + recon.phi_targ;
    if (recon.phi_c > 2. * pi) recon.phi_c = recon.phi_c - 2 * pi;
    if (recon.phi_c < 0.) recon.phi_c = 2 * pi + recon.phi_c;
    dummy = std::sqrt((sq(qx) + sq(qy) + sq(qz))) * std::sqrt((sq(targx) + sq(targy) + sq(targz)));
    recon.theta_tarq = std::acos((qx * targx + qy * targy + qz * targz) / dummy);
}

// Fortran: event.f:complete_recon_ev (l.1291-1301): missing momentum Pm = p - q and its components along q, out of
// plane and perpendicular
void reconMissingMomentum(Event& recon) {
    recon.Pmx = recon.p.P * recon.up.x - recon.q * recon.uq.x;
    recon.Pmy = recon.p.P * recon.up.y - recon.q * recon.uq.y;
    recon.Pmz = recon.p.P * recon.up.z - recon.q * recon.uq.z;
    recon.Pm = std::sqrt(sq(recon.Pmx) + sq(recon.Pmy) + sq(recon.Pmz));
    const double oop_x = -recon.uq.y;
    const double oop_y = recon.uq.x;
    recon.PmPar = (recon.Pmx * recon.uq.x + recon.Pmy * recon.uq.y + recon.Pmz * recon.uq.z);
    recon.PmOop = (recon.Pmx * oop_x + recon.Pmy * oop_y) / std::sqrt(sq(oop_x) + sq(oop_y));
    recon.PmPer = std::sqrt(fmaxF(0.e0, sq(recon.Pm) - sq(recon.PmPar) - sq(recon.PmOop)));
}

// Fortran: event.f:complete_recon_ev (l.1325-1335, upstream 20d46fc l.1344: also doing_nuc_elast): Trec and Em by
// reaction
void reconMissingEnergy(const RunSetup& s, Event& recon) {
    const ReactionFlags& f = s.flags;
    if (f.doing_hyd_elast || f.doing_nuc_elast) {
        recon.Trec = 0.0;
        recon.Em = recon.nu + s.targ.M - recon.p.E - recon.Trec;
    } else if (f.doing_deuterium || f.doing_heavy) {
        recon.Trec = std::sqrt(sq(recon.Pm) + sq(s.targ.Mrec)) - s.targ.Mrec;
        recon.Em = recon.nu + s.targ.Mtar_struck - recon.p.E - recon.Trec;
    } else if (f.doing_pion || f.doing_kaon || f.doing_delta || f.doing_rho) {
        recon.Em = recon.nu + s.targ.Mtar_struck - recon.p.E;
    }
}
}  // namespace

// Fortran: event.f:complete_recon_ev (l.1056-1359)
bool EepReactionBase::completeRecon(Event& recon) {
    using constants::Mp;
    const RunSetup& s = setup();
    const ReactionFlags& f = s.flags;

    // --- 1. the beam energy used in the reconstruction: the average vertex energy, without the Coulomb shift
    recon.Ein = s.beam.Ebeam_vertex_ave;                          // l.1087
    recon.Ein = s.beam.Ebeam_vertex_ave - s.targ.Coulomb.ave;     // l.1096 (overwrites)

    // --- 2./3. unit vectors of the electron and hadron, the virtual photon (l.1099-1115)
    reconDirectionsAndPhoton(recon);

    // l.1124-1127 (W with the proton mass); W carries the sign of W2 (unphysical W2 < 0 kept visible)
    const double W2 = sq(Mp) + 2. * Mp * recon.nu - recon.Q2;
    recon.W = std::sqrt(std::fabs(W2)) * W2 / std::fabs(W2);
    recon.xbj = recon.Q2 / 2. / Mp / recon.nu;

    // l.1132-1136. FORTRAN-QUIRK(D-024): phsp overwrites the reconstructed hadron momentum.
    if (f.doing_phsp) {
        recon.p.P = s.arms.p.P;
        recon.p.E = std::sqrt(s.reaction.Mh2 + sq(recon.p.P));
    }

    // l.1140-1141
    recon.epsilon = 1. / (1. + 2. * (1 + sq(recon.nu) / recon.Q2) * sq(std::tan(recon.e.theta / 2.)));
    recon.theta_pq =
        std::acos(fminF(1.0, recon.up.x * recon.uq.x + recon.up.y * recon.uq.y + recon.up.z * recon.uq.z));

    // --- 4. phi_pq and the polarized-target angles
    reconPhiPq(recon);
    if (f.using_tgt_field) reconTargetPolarizationAngles(recon, s.targ.Bangle, targ_pol_);

    // --- 5. missing momentum
    reconMissingMomentum(recon);

    // --- 6. missing energy / masses by reaction (meson production: mm, mmA, t for the ntuple) (l.1303-1320)
    if (f.doing_pion || f.doing_kaon || f.doing_delta || f.doing_rho || f.doing_semi) {
        recon.Em = recon.nu + s.targ.Mtar_struck - recon.p.E;
        const double mm2 = sq(recon.Em) - sq(recon.Pm);
        const double mm = std::sqrt(std::fabs(mm2)) * std::fabs(mm2) / mm2;
        const double mmA2 = sq(recon.nu + s.targ.M - recon.p.E) - sq(recon.Pm);
        const double mmA = std::sqrt(std::fabs(mmA2)) * std::fabs(mmA2) / mmA2;
        const double t = recon.Q2 - commonMh2() + 2 * (recon.nu * recon.p.E - recon.p.P * recon.q * std::cos(recon.theta_pq));
        reconNtup_ = {mm, mmA, t};
    }
    // upstream event.f:1338-1342 (e4dd175, "Always calculate z and pt"): no longer only for doing_semi/doing_rho
    recon.zhad = recon.p.E / recon.nu;
    recon.pt2 = sq(recon.p.P) * (1.0 - sq(std::cos(recon.theta_pq)));

    reconMissingEnergy(s, recon);
    return true;
}

// Fortran: event.f:complete_main (l.1363-1569). The reaction's part (main%SF_weight, l.1397-1430) is spectralWeight();
// the rest is reactions::assembleWeight (tgtweight = 1 for (e,e'p)).
bool EepReactionBase::completeMain(bool force_sigcc, MainEvent& main, const Event& vertex, const Event& vertex0,
                                   const Event& recon) {
    if (!physics_) throw std::logic_error("reaction '" + name_ + "': no physics model (StageContext::physics)");
    main.weights.SF_weight = spectralWeight(vertex);
    return assembleWeight(force_sigcc, main, vertex, vertex0, recon, *physics_, mainCtx_);
}

// Fortran: simc.f:383-396
double EepReactionBase::genVolume() const {
    using constants::pi;
    const RunSetup& s = setup();
    const ReactionFlags& f = s.flags;
    const double domega_e = (s.limits.gen.e.yptar.max - s.limits.gen.e.yptar.min) * (s.limits.gen.e.xptar.max - s.limits.gen.e.xptar.min);
    double domega_p;
    if (f.doing_rho)
        domega_p = 4. * pi;
    else
        domega_p = (s.limits.gen.p.yptar.max - s.limits.gen.p.yptar.min) * (s.limits.gen.p.xptar.max - s.limits.gen.p.xptar.min);
    double genvol = domega_e;
    if (f.doing_deuterium || f.doing_heavy || f.doing_pion || f.doing_kaon || f.doing_delta || f.doing_rho ||
        f.doing_semi)
        genvol = genvol * domega_p * (s.limits.gen.e.E.max - s.limits.gen.e.E.min);
    if (f.doing_heavy || f.doing_semi) genvol = genvol * (s.limits.gen.p.E.max - s.limits.gen.p.E.min);
    return genvol;
}

}  // namespace reactions
}  // namespace simc
