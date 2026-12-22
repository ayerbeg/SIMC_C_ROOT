// src/driver/MonteCarlo.cpp — see include/simc/driver/MonteCarlo.h.
// The spectrometer stage of the event chain (simc.f:montecarlo): for each arm (hadron first, as the Fortran) apply
// the target energy loss and multiple scattering, rotate the vertex track into the spectrometer (TRANSPORT)
// coordinates with the arm offsets, run the arm's ISpectrometer plug-in (apertures, detectors, reconstruction), and
// fill the reconstructed event (recon) and the focal-plane values. Also the pi0 photons into the calorimeter
// (PizeroCalorimeter) and the polarized-target field (optics/TargetField). The arm plug-ins are chosen by their code.
// Fortran: simc.f:montecarlo (l.1320-1862). Operation order kept for bitwise results.
#include "simc/driver/MonteCarlo.h"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <stdexcept>

#include "simc/core/DataPath.h"
#include "simc/core/Json.h"
#include "simc/core/Registry.h"
#include "simc/core/SimcConstants.h"
#include "simc/core/SpectrometerId.h"
#include "simc/setup/KinematicsUtils.h"
#include "simc/driver/PizeroCalorimeter.h"
#include "simc/driver/TargetFieldAngles.h"
#include "simc/stages/IRandom.h"

namespace simc {
namespace driver {

namespace {
// gfortran MAX of two reals: the second argument wins when the first is NaN (not std::max, which returns the NaN;
// docs/translation/markdown/04_numerics.md §4.4). U.3: simc.f:1651 below.
inline double fmaxF(double a, double b) { return (b > a || std::isnan(a)) ? b : a; }
constexpr double beta_electron = 1.;   // simc.f:1339-1340
constexpr double zero = 0.0e0;         // simc.f:1352-1353
}  // namespace

// The default plug-in of an arm code, through the spectrometer table (D-032).
MonteCarlo::ArmChoice MonteCarlo::DefaultArm(int code) {
    const std::optional<SpectrometerId> id = SpectrometerFromCode(code);
    if (!id) throw std::invalid_argument("montecarlo: " + ArmCodeError(code, "spectrometer"));
    ArmChoice c;
    switch (*id) {
        case SpectrometerId::HMS:
        case SpectrometerId::SOS:
        case SpectrometerId::HRSR:
        case SpectrometerId::HRSL:
        case SpectrometerId::SHMS:
            c.type = Key(*id);   // plug-ins "hms", "sos", "hrsr", "hrsl", "shms"
            break;
        case SpectrometerId::CALO_HMS_SIDE:
        case SpectrometerId::CALO_SHMS_SIDE:
            c.type = "calo";   // one plug-in for both sides (mc_calo ignores spect_side, D-062 G7)
            break;
    }
    return c;
}

ISpectrometer* MonteCarlo::makeArm(int code, const ArmChoice& choice) {
    std::string name = choice.type;
    Json cfg = Json::object();
    if (name.empty()) {
        const ArmChoice d = DefaultArm(code);
        name = d.type;
        cfg = d.config;
    } else {
        // an explicit type keeps the default config of the arm code when it is the same type (e.g. SHMS "spectr")
        try {
            const ArmChoice d = DefaultArm(code);
            if (d.type == name) cfg = d.config;
        } catch (const NotPorted&) {
        }
    }
    if (choice.config.is_object())
        for (auto it = choice.config.begin(); it != choice.config.end(); ++it) cfg[it.key()] = it.value();
    // Both arms with the same type AND the same config share one object: one Fortran COMMON block of counters (e.g.
    // HMS for both arms). Different configs (e.g. two ideal_box arms with different acceptances) get two objects.
    const std::string key = name + "\n" + cfg.dump();
    auto it = specs_.find(key);
    if (it != specs_.end()) return it->second.get();
    std::unique_ptr<ISpectrometer> s = Registry<ISpectrometer>::create(name);
    s->configure(cfg, setup_);
    StageContext ctx(setup_);
    ctx.target = &target_;
    s->init(ctx);
    ISpectrometer* raw = s.get();
    specs_[key] = std::move(s);
    return raw;
}

MonteCarlo::MonteCarlo(const RunSetup& setup, ITarget& target) : MonteCarlo(setup, target, ArmChoice{}, ArmChoice{}) {}

MonteCarlo::MonteCarlo(const RunSetup& setup, ITarget& target, const ArmChoice& hadron, const ArmChoice& electron)
    : setup_(setup), target_(target), log_(&std::cout) {
    // Fortran order of the calls: hadron arm first, then electron arm.
    pArm_ = makeArm(setup.arms.p.code, hadron);
    eArm_ = makeArm(setup.arms.e.code, electron);
    if (setup.flags.using_tgt_field) initTargetField();   // (= the input using_tgt_field, DeriveReactionFlags)
}

// Fortran: simc.f:127-162 (after the random-number initialisation, before the event loop): the arm angles of the
// polarized-target field and trgInit.
void MonteCarlo::initTargetField() {
    const RunSetup& runSetup = setup_;
    const ArmFieldAngles a = TargetFieldArmAngles(runSetup.targ.Bangle, runSetup.targ.Bphi, runSetup.arms.e.theta,
                                                  runSetup.arms.e.phi, runSetup.arms.p.theta, runSetup.arms.p.phi,
                                                          runSetup.corrections);
    fieldLog_ = a.log;
    // tgt_field_file: '0' = zero field, ' ' = uniform test field, else a file in the Fortran working directory
    std::string file = runSetup.targ.field_file;
    while (!file.empty() && file.back() == ' ') file.pop_back();
    const bool blank = runSetup.targ.field_file.find_first_not_of(' ') == std::string::npos;
    if (runSetup.targ.field_file.empty())
        throw std::invalid_argument("using_tgt_field = 1 needs tgt_field_file (a field map such as 'trg_field_map.dat', "
                                    "'0' for no field or ' ' for the uniform test field; the Fortran default is unset)");
    std::string path = blank ? std::string(" ") : file;
    if (!blank && file != "0" && !std::filesystem::path(file).is_absolute()) {
        namespace fs = std::filesystem;
        std::vector<fs::path> cands;
        if (!runSetup.run.data_dir.empty()) cands.push_back(fs::path(runSetup.run.data_dir) / file);
        cands.push_back(fs::path(file));
        cands.push_back(fs::path(DataDir("field")) / file);   // (the data tree: core/DataPath.h)
        path = cands.back().string();
        for (const auto& c : cands)
            if (fs::is_regular_file(c)) {
                path = c.string();
                break;
            }
    }
    field_ = std::make_unique<optics::TargetField>();
    field_->init(path, a.earm * constants::degrad, 0., a.parm * constants::degrad, 0.);
}

// Fortran: simc.f:1583-1597 / 1787-1801: the spectrometer side decides the sign of stheta (right: HMS, HRSR; left: SOS,
// HRSL, SHMS); any other arm STOPs (T17).
double MonteCarlo::fieldStheta(int arm, double stheta) const {
    if (Is(arm, SpectrometerId::HMS) || Is(arm, SpectrometerId::HRSR)) return stheta;
    if (Is(arm, SpectrometerId::SOS) || Is(arm, SpectrometerId::HRSL) || Is(arm, SpectrometerId::SHMS)) return -stheta;
    if (log_) *log_ << " Target field reconstruction not set up for your spectrometer\n";
    throw FortranStop("Target field reconstruction not set up for your spectrometer (simc.f:1583-1585, 1787-1789)");
}

// The two arms of simc.f:montecarlo (STYLE.R7). All line numbers in this file are those of SIMC (October 2026); the
// routine is the same in SIMC (January 2026), 10 lines earlier.

// Fortran: simc.f:montecarlo, the hadron block (l.1389-1655).
MonteCarlo::ArmRole MonteCarlo::hadronRole(double Mh, double Mh2) const {
    const RunSetup& runSetup = setup_;
    const int code = runSetup.arms.p.code;
    const bool calo = Is(code, SpectrometerId::CALO_HMS_SIDE) || Is(code, SpectrometerId::CALO_SHMS_SIDE);
    ArmRole r{};
    r.track = &Event::p;
    r.sp = &DoubleArm::p;
    r.fp = &DoubleArmFP::p;
    r.called = &MonteCarloInfo::p_called;
    r.stop = &MonteCarloInfo::p_stop;
    r.fail_arm = 1;
    r.spec = &runSetup.arms.p;
    r.spectrometer = pArm_;
    r.arm_code = code;
    r.mc_enabled = runSetup.arms.p.using_montecarlo;
    r.phi_warning = "y_P_arm, z_P_arm will be incorrect if spec.p.phi <> pi/2 or 3*pi/2";
    r.spec_label = "spec%p%phi=";
    r.mass = Mh;
    r.mass2 = Mh2;
    r.ultra_relativistic = false;
    r.target_arm = ITarget::kHadron;
    r.applies_coulomb = false;
    r.charge = runSetup.reaction.sign_hadron;
    r.field_particle = 1;
    r.decay_allowed = runSetup.reaction.doing_decay;
    r.recon_mass_from_arm = true;
    r.resmult_via_saved_local = false;
    r.fills_decay_ntuple = true;
    r.pizero_hadron = runSetup.flags.doing_pizero;
    r.pizero_photons_to_calo = calo && runSetup.flags.doing_pizero;
    return r;
}

// Fortran: simc.f:montecarlo, the electron block (l.1665-1853).
MonteCarlo::ArmRole MonteCarlo::electronRole() const {
    const RunSetup& runSetup = setup_;
    const int code = runSetup.arms.e.code;
    const bool calo = Is(code, SpectrometerId::CALO_HMS_SIDE) || Is(code, SpectrometerId::CALO_SHMS_SIDE);
    ArmRole r{};
    r.track = &Event::e;
    r.sp = &DoubleArm::e;
    r.fp = &DoubleArmFP::e;
    r.called = &MonteCarloInfo::e_called;
    r.stop = &MonteCarloInfo::e_stop;
    r.fail_arm = 2;
    r.spec = &runSetup.arms.e;
    r.spectrometer = eArm_;
    r.arm_code = code;
    r.mc_enabled = runSetup.arms.e.using_montecarlo;
    r.phi_warning = "y_E_arm, z_E_arm will be incorrect if spec.e.phi <> pi/2 or 3*pi/2";
    r.spec_label = "spec.e.phi=";
    r.mass = constants::Me;
    r.mass2 = constants::Me2;   // simc.f:1737-1742: the PARAMETER me2 is passed
    r.ultra_relativistic = true;
    r.target_arm = ITarget::kElectron;
    r.applies_coulomb = true;
    r.charge = -1.0;
    r.field_particle = -1;
    r.decay_allowed = false;
    if (!runSetup.corrections.calo_electron_no_decay && calo)
        // FORTRAN-BUG(D-062 G2): original Fortran simc.f:1771-1775: the calorimeter electron arm passes `doing_decay`
        // (every other electron arm .false.), so with doing_decay = 1 the electron can "decay" and project.f STOPs;
        // corrected: .false. as for the other electron arms. corrections.calo_electron_no_decay = false keeps
        // doing_decay.
        r.decay_allowed = runSetup.reaction.doing_decay;
    r.recon_mass_from_arm = false;
    r.resmult_via_saved_local = true;
    r.fills_decay_ntuple = false;
    r.pizero_hadron = false;
    r.pizero_photons_to_calo = false;
    return r;
}

// Fortran: simc.f:montecarlo
bool MonteCarlo::run(const Event& orig, MainEvent& main, Event& recon, IRandom& rng) {
    info_ = MonteCarloInfo{};
    // COMMON /gnrl/ Mh, Mh2: the set-up values, or the per-try values of doing_rho (the decay pion)
    const double Mh = main.hadronMassPerTry ? main.hadronMass.Mh : setup_.reaction.Mh;
    const double Mh2 = main.hadronMassPerTry ? main.hadronMass.Mh2 : setup_.reaction.Mh2;
    const TryFrame frame = beginTry(orig, main, rng);                       // simc.f:1357-1379
    if (!transportArm(hadronRole(Mh, Mh2), frame, orig, main, recon, rng)) return false;   // simc.f:1389-1655
    if (!transportArm(electronRole(), frame, orig, main, recon, rng)) return false;        // simc.f:1665-1853
    // Made it! (simc.f:1859)
    info_.success = true;
    return true;
}

// Fortran: simc.f:montecarlo (l.1357-1379): reset resfac, the fast-raster position, the beam multiple scattering.
MonteCarlo::TryFrame MonteCarlo::beginTry(const Event& orig, MainEvent& main, IRandom& rng) {
    const RunSetup& runSetup = setup_;
    TryFrame f;
    main.output.resfac = 0.0;   // resfac (see simulate.inc)
    if (runSetup.beam.correct_raster) {
        f.fry = -main.target.rastery;
        f.frx = -main.target.rasterx;   // frx positive for beam left
    }
    // fry is the recon argument of mc_sos/mc_hrs* (SpecInput::raster_fry); HMS/SHMS get xtar_init (SpecInput::fry)
    // dang_in.dyptar: yp offset, goes directly to yp of both arms; dang_in.dxptar: xp offset, mult. by cos_th
    if (runSetup.spectrometers.mc_smear) f.dang_in = target_.multipleScattering(orig.Ein, beta_electron,
                                                                     main.target.radiationLengths[0], rng);
    return f;
}

// Fortran: simc.f:montecarlo, one arm block (hadron l.1389-1655, electron l.1665-1853).
bool MonteCarlo::transportArm(const ArmRole& role, const TryFrame& frame, const Event& orig, MainEvent& main,
                              Event& recon, IRandom& rng) {
    ArmSP& SP = main.arms.SP.*role.sp;
    ArmSP& RECON = main.arms.RECON.*role.sp;
    targetToSpectrometer(role, frame, orig.*role.track, main, rng);   // l.1389-1409 / 1665-1678
    if (role.mc_enabled) {
        if (!spectrometerMonteCarlo(role, frame, main, rng)) {         // l.1413-1619 / 1682-1816
            info_.fail_arm = role.fail_arm;
            return false;
        }
    } else {
        // CASE 2: Not using the detailed Monte Carlo, just copy the IN event to the OUT record (l.1625-1629 / 1821-1825)
        RECON.delta = SP.delta;
        RECON.yptar = SP.yptar;
        RECON.xptar = SP.xptar;
    }
    reconstructArm(role, main, recon.*role.track, rng);                // l.1633-1655 / 1829-1853
    return true;
}

// Fortran: simc.f:montecarlo (l.1389-1409 hadron, l.1665-1678 electron): the spectrometer delta after the energy loss
// in the target, and the multiple scattering in the target added to the slopes.
void MonteCarlo::targetToSpectrometer(const ArmRole& role, const TryFrame& frame, const ArmFull& o, MainEvent& main,
                                      IRandom& rng) {
    const ArmSetup& spec = *role.spec;
    ArmSP& SP = main.arms.SP.*role.sp;
    const double Eloss = main.target.Eloss[role.target_arm - 1];
    const double coulomb = role.applies_coulomb ? main.target.Coulomb : 0.0;
    if (role.ultra_relativistic) {   // l.1665-1666
        SP.delta = 100 * (o.E - Eloss - coulomb - spec.P) / spec.P;
    } else if (setup_.targ.using_Eloss) {   // l.1389-1397
        const double d = o.E - Eloss - coulomb;
        SP.delta = (std::sqrt(std::fabs(d * d - role.mass2)) - spec.P) / spec.P * 100.;
    } else {
        SP.delta = o.delta;
    }
    // ... multiple scattering (l.1401-1409 / 1670-1678)
    ITarget::ScatteringAngles dangles;   // 0 unless mc_smear
    if (setup_.spectrometers.mc_smear) {
        const double beta = role.ultra_relativistic ? beta_electron : o.P / o.E;
        dangles = target_.multipleScattering(o.P, beta, main.target.radiationLengths[role.target_arm - 1], rng);
    }
    SP.yptar = o.yptar + dangles.dyptar + frame.dang_in.dyptar;
    SP.xptar = o.xptar + dangles.dxptar + frame.dang_in.dxptar * spec.cos_th;
}

// Fortran: simc.f:montecarlo (l.1413-1619 hadron, l.1682-1816 electron): the vertex in the TRANSPORT frame of the arm,
// the single-arm Monte Carlo, the optional target-field tracking both ways, RECON and FP. false = the arm failed.
bool MonteCarlo::spectrometerMonteCarlo(const ArmRole& role, const TryFrame& frame, MainEvent& main, IRandom& rng) {
    const RunSetup& runSetup = setup_;
    const ArmSetup& spec = *role.spec;
    ArmSP& SP = main.arms.SP.*role.sp;
    ArmSP& RECON = main.arms.RECON.*role.sp;
    ArmFP& FP = main.arms.FP.*role.fp;
    const bool mc_smear = runSetup.spectrometers.mc_smear;
    // ... change to arm spectrometer coordinates (TRANSPORT system) (l.1417-1431 / 1686-1700)
    if (std::fabs(std::cos(spec.phi)) > 0.0001 && log_) {
        *log_ << " " << role.phi_warning << "\n";
        *log_ << " " << role.spec_label << " " << spec.phi << " = " << spec.phi * 180 / constants::pi << " degrees\n";
    }
    const double delta_arm = SP.delta;
    double x_arm = -main.target.y;
    double y_arm = -main.target.x * spec.cos_th - main.target.z * spec.sin_th * std::sin(spec.phi);
    double z_arm = main.target.z * spec.cos_th + main.target.x * spec.sin_th * std::sin(spec.phi);
    // %.. Apply spectrometer offset (using spectrometer coordinate system).
    x_arm = x_arm - spec.offset.x;
    y_arm = y_arm - spec.offset.y;
    z_arm = z_arm - spec.offset.z;
    double dx_arm = SP.xptar - spec.offset.xptar;
    double dy_arm = SP.yptar - spec.offset.yptar;
    if (field_) {   // do target field tracking - GAW (l.1435-1442 / 1703-1711); the returned ok is ignored (T11)
        const optics::TgtTrack at = field_->trackFromTgt({x_arm, y_arm, z_arm, dx_arm, dy_arm},
                                                         role.charge * spec.P * (1 + delta_arm / 100.), role.mass,
                                                         role.field_particle)
                                        .track;
        x_arm = at.x;
        y_arm = at.y;
        z_arm = at.z;
        dx_arm = at.dx;
        dy_arm = at.dy;
    }
    // ........ drift this position back to z=0, the plane through the target center (l.1448-1453 / 1715-1720)
    x_arm = x_arm - z_arm * dx_arm;
    y_arm = y_arm - z_arm * dy_arm;
    z_arm = 0.0;
    const double xtar_init = x_arm;
    SP.z = y_arm;

    // ... Monte Carlo through the arm (l.1471-1574: m2 = Mh2, resmult = ntup%resfac; l.1737-1776: m2 = me2,
    // resmult = tmpfact; pathlen = 0)
    SpecInput in;
    in.p_spec = spec.P;
    in.th_spec = spec.theta;
    in.delta = delta_arm;
    in.x = x_arm;
    in.y = y_arm;
    in.z = z_arm;
    in.dxdz = dx_arm;
    in.dydz = dy_arm;
    in.m2 = role.mass2;
    in.ms_flag = mc_smear;
    in.wcs_flag = mc_smear;
    in.decay_flag = role.decay_allowed;
    in.fry = xtar_init;
    in.raster_fry = frame.fry;   // mc_sos/mc_hrs* (l.1482, 1487, 1492 / 1748, 1753, 1758)
    in.raster_frx = frame.frx;
    info_.*role.called = true;
    if (role.pizero_photons_to_calo) return pizeroPhotonsToCalorimeter(role, in, y_arm, main, rng);   // l.1500-1566

    const SpecResult r = role.spectrometer->transport(in, rng);
    if (role.resmult_via_saved_local) {
        // FORTRAN-DIFF-CANDIDATE(D-015): simc.f:1341 tmpfact is a SAVEd local; when the arm routine did not reach the
        // hut it keeps the previous event's value, which is still added to ntup%resfac (l.1777). Question: intended?
        if (r.resolution_factor) tmpfact_ = *r.resolution_factor;
        main.output.resfac = main.output.resfac + tmpfact_;
    } else if (r.resolution_factor) {
        // the resmult argument IS ntup%resfac: written only when the routine writes it
        main.output.resfac = *r.resolution_factor;
    }
    if (role.fills_decay_ntuple) {
        main.output.decdist = r.decay_distance;
        main.output.Mh2_final = r.Mh2_final;
    }
    info_.*role.stop = r.stop_reason;
    const double stheta_field = field_ ? fieldStheta(role.arm_code, std::sin(spec.theta)) : 0.0;   // (STOP check first)
    if (!r.ok) return false;   // (track_to_tgt returns at once for ok = .false.; l.1600-1603 / 1803-1806)
    double delta_rec = r.delta_recon, y_rec = r.y_recon, dx_rec = r.dxdz_recon, dy_rec = r.dydz_recon;
    if (field_) {   // reconstruction through the target field (l.1583-1597 / 1787-1801)
        const double p_arm = spec.P * (1. + delta_rec / 100.0);
        const double ctheta = std::cos(spec.theta);
        const double mom = role.charge * p_arm;
        const double mass = role.recon_mass_from_arm ? std::sqrt(r.m2_final) : std::sqrt(role.mass2);
        ISpectrometer* arm = role.spectrometer;
        const optics::TgtReconResult tr =
            field_->trackToTgt({delta_rec, dy_rec, dx_rec, y_rec}, frame.frx, -frame.fry, mom, mass, ctheta,
                               stheta_field, role.field_particle, true, role.arm_code,
                               [arm](double f) { return arm->reconstructLastTrack(f); });
        delta_rec = tr.recon.delta;
        y_rec = tr.recon.y;
        dx_rec = tr.recon.dxdz;
        dy_rec = tr.recon.dydz;
        if (!tr.ok) {
            info_.*role.stop = "target_field";
            return false;
        }
    }
    // l.1605-1613 / 1808-1816
    RECON.delta = delta_rec;
    RECON.yptar = dy_rec;
    RECON.xptar = dx_rec;
    RECON.z = y_rec;
    FP.x = r.x_fp;
    FP.dx = r.dx_fp;
    FP.y = r.y_fp;
    FP.dy = r.dy_fp;
    FP.path = r.pathlen;
    if (role.pizero_hadron) {   // l.1615-1619 (no pi0 reconstruction yet)
        RECON.delta = SP.delta;
        RECON.yptar = SP.yptar;
        RECON.xptar = SP.xptar;
    }
    return true;
}

// Fortran: simc.f:montecarlo (l.1500-1566, 1600-1619): doing_pizero with a calorimeter hadron arm, the two pi0 photons
// through the calorimeter (PizeroCalorimeter, D-062 G1/G3/G4). One-off step of the hadron role.
bool MonteCarlo::pizeroPhotonsToCalorimeter(const ArmRole& role, const SpecInput& in, double y_arm, MainEvent& main,
                                            IRandom& rng) {
    ArmSP& SP = main.arms.SP.*role.sp;
    ArmSP& RECON = main.arms.RECON.*role.sp;
    ArmFP& FP = main.arms.FP.*role.fp;
    const PizeroCalorimeter pc(role.arm_code, setup_.reaction.pizero_ngamma, setup_.corrections);
    const PizeroCaloResult g = pc.detect(*role.spectrometer, in, main.output.gamma1, main.output.gamma2, rng);
    if (field_) fieldStheta(role.arm_code, 0.0);   // l.1593-1595: STOP for a calorimeter arm (T17)
    main.output.xcal_gamma1 = g.xcal_gamma1;
    main.output.ycal_gamma1 = g.ycal_gamma1;
    main.output.xcal_gamma2 = g.xcal_gamma2;
    main.output.ycal_gamma2 = g.ycal_gamma2;
    info_.*role.stop = g.stop_reason;
    if (!g.ok) return false;
    // l.1605-1619: RECON%p%z = y_P_arm, FP%p = the last photon hit, FP%p%path = pathlen; no pi0 reconstruction:
    // RECON%p = SP%p
    RECON.z = y_arm;
    FP.x = g.fp.x_fp;
    FP.dx = g.fp.dx_fp;
    FP.y = g.fp.y_fp;
    FP.dy = g.fp.dy_fp;
    FP.path = g.pathlen;
    RECON.delta = SP.delta;
    RECON.yptar = SP.yptar;
    RECON.xptar = SP.xptar;
    return true;
}

// Fortran: simc.f:montecarlo (l.1633-1655 hadron, l.1829-1853 electron): the reconstructed arm (recon%p / recon%e),
// physics angles, and the most-probable energy-loss correction (Coulomb deceleration is not corrected, l.1850-1852).
void MonteCarlo::reconstructArm(const ArmRole& role, const MainEvent& main, ArmFull& rec, IRandom& rng) {
    const ArmSetup& spec = *role.spec;
    const ArmSP& RECON = main.arms.RECON.*role.sp;
    rec.delta = RECON.delta;
    rec.yptar = RECON.yptar;
    rec.xptar = RECON.xptar;
    rec.z = RECON.z;
    rec.P = spec.P * (1. + rec.delta / 100.);
    rec.E = role.ultra_relativistic ? rec.P : std::sqrt(rec.P * rec.P + role.mass2);
    {
        const double dx_tmp = rec.xptar + spec.offset.xptar;
        const double dy_tmp = rec.yptar + spec.offset.yptar;
        PhysicsAngles(spec.theta, spec.phi, dx_tmp, dy_tmp, rec.theta, rec.phi, log_);
    }
    // ... correct for energy loss - use most probable (last flag = 4)
    if (setup_.targ.correct_Eloss) {
        const double eloss =
            target_.tripThruTarget(role.target_arm, zero, rec.E, rec.theta, role.mass, ITarget::kMostProbable, rng)
                .eloss;
        rec.E = rec.E + eloss;
        if (!role.ultra_relativistic) {
            // Fortran: simc.f:1651 (January 2026: l.1641) recon%p%E = max(recon%p%E,sqrt(Mh2+0.000001)). A hadron
            // ray whose reconstruction failed (recon%p%delta NaN, e.g. a rho event outside the hadron-arm matrix
            // range) has recon%p%E = NaN here; gfortran MAX then returns sqrt(Mh2+1e-6), i.e. recon%p%P = 1e-3 MeV,
            // and Em, t, z, pt2 are finite (U.3: entry 57257 of u59_rho_h_k1_rad_A was NaN with std::max).
            rec.E = fmaxF(rec.E, std::sqrt(role.mass2 + 0.000001));
            rec.P = std::sqrt(rec.E * rec.E - role.mass2);
        }
    }
    // recon%e%E = recon%e%E (l.1852, no-op); recon%e%P = recon%e%E (l.1853)
    if (role.ultra_relativistic) rec.P = rec.E;
}

}  // namespace driver
}  // namespace simc
