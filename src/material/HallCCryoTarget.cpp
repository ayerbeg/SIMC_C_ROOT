// src/material/HallCCryoTarget.cpp — see include/simc/material/HallCCryoTarget.h.
// The "hallc_cryo" ITarget plug-in, the Fortran target model (target.f, init.f:target_init): the Hall C cryogenic
// or solid target with its cell walls, the scattering-chamber and spectrometer windows and the air gaps. It gives the
// vertex position, the energy loss, the Coulomb correction and the multiple scattering of the beam and of both
// outgoing particles (trip_thru_target), and, for the set-up (ITargetLossProvider), target_init and the extreme
// losses that widen the generation limits (extreme_trip_thru_target). The material physics comes from the
// IMaterialModel (SimcMaterial by default).
#include "simc/material/HallCCryoTarget.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>

#include "simc/core/Registry.h"
#include "simc/core/RunSetup.h"
#include "simc/core/SimcConstants.h"
#include "simc/core/SimcParameters.h"
#include "simc/core/SpectrometerId.h"
#include "simc/material/FortranFormat.h"
#include "simc/material/MaterialConstants.h"
#include "simc/material/SimcMaterial.h"
#include "simc/stages/IRandom.h"
#include "simc/core/Units.h"

namespace simc {
namespace material {

namespace {

/// RNG for calls that must not consume random numbers (typeflags 2-4).
class NoRandom : public IRandom {
public:
    std::string name() const override { return "none"; }
    void configure(const Json&, const RunSetup&) override {}
    void init(const StageContext&) override {}
    double uniform() override { throw std::logic_error("hallc_cryo: unexpected random-number request"); }
    double gauss1(double) override { throw std::logic_error("hallc_cryo: unexpected random-number request"); }
    void seed(std::uint64_t) override {}
};

}  // namespace

HallCCryoTarget::HallCCryoTarget() : material_(std::make_unique<SimcMaterial>()), log_(&std::cout) {}

void HallCCryoTarget::setLog(std::ostream* os) {
    log_ = os;
    material_->setLog(os);
}

// Fortran: dbase.f:451-468 (targ conversions and checks), 239-244 (spectrometer angles),
//          547 (no Coulomb correction for Z=1), 551 (target_init arguments).
void HallCCryoTarget::configure(const Json& config, const RunSetup& setup) {
    if (config.is_object() && config.contains("verbose") && !config.at("verbose").get<bool>()) log_ = nullptr;
    const auto& t = setup.targ.input;   // the target as given in the input (RunSetup::FromParameters)
    targ_ = TargetInfo{};
    targ_.A = t.A;
    targ_.Z = t.Z;
    targ_.N = t.A - t.Z;
    targ_.mass_amu = t.mass_amu;
    targ_.mrec_amu = t.mrec_amu;
    targ_.rho = t.rho;
    targ_.xoffset = t.xoffset;
    targ_.yoffset = t.yoffset;
    targ_.fr_pattern = t.fr_pattern;
    targ_.fr1 = t.fr1;
    targ_.fr2 = t.fr2;
    targ_.zoffset = t.zoffset;
    targ_.abundancy = t.abundancy;
    targ_.can = t.can;
    targ_.thick = t.thick / units::kMgPerG;                      // dbase.f:451 mg/cm2 -> g/cm2
    targ_.length = targ_.thick / targ_.rho;              // dbase.f:452
    targ_.angle = t.angle / units::kDegPerRad;           // dbase.f:453
    if (targ_.Z < 2.4) {                                 // liquid target (dbase.f:456-462)
        if (std::fabs(targ_.angle) > 0.0001) {
            targ_.angle = 0.0;
            if (log_) *log_ << " Forcing target angle to zero for cryotarget.\n";
        }
        if (targ_.can != 1 && targ_.can != 2 && targ_.can != 3)
            throw FortranStop("bad targ.can value (dbase.f:461)");
    }
    if (std::sin(targ_.angle) > 0.85) {                  // dbase.f:463-468
        if (log_) {
            *log_ << " BAD targ.angle (0 is perp. to beam, +ve is rotated towards SOS)\n";
            *log_ << " If the target really is >60 degrees from normal to the beam, then\n";
            *log_ << " comment out this error checking code.\n";
        }
        throw FortranStop("BAD targ.angle (dbase.f:463-468)");
    }

    setArms(setup.arms.e.code, setup.arms.p.code);

    double Mh = constants::Mp;
    if (config.is_object() && config.contains("Mh")) Mh = config.at("Mh").get<double>();
    init_.using_Eloss = setup.targ.using_Eloss;
    init_.using_Coulomb = setup.targ.using_Coulomb;
    if (std::lround(targ_.Z) == 1) init_.using_Coulomb = false;   // dbase.f:547
    init_.the_cent = setup.arms.e.theta;   // dbase.f:239 (RunSetup::FromParameters)
    init_.thp_cent = setup.arms.p.theta;   // dbase.f:242 (RunSetup::FromParameters)
    init_.Pp_cent = setup.arms.p.P;
    init_.Pe_cent = setup.arms.e.P;
    init_.Ebeam = setup.beam.Ebeam;
    init_.Mh2 = Mh * Mh;

    std::string mat = "simc_material";
    if (config.is_object() && config.contains("material")) mat = config.at("material").get<std::string>();
    material_ = Registry<IMaterialModel>::create(mat);
    material_->configure(config.is_object() && config.contains("material_config") ? config.at("material_config")
                                                                                  : Json::object(),
                         setup);
    setLog(log_);
}

void HallCCryoTarget::init(const StageContext& ctx) {
    material_->init(StageContext(ctx.setup));
    targetInit(init_.using_Eloss, init_.using_Coulomb, init_.the_cent, init_.thp_cent, init_.Pp_cent, init_.Mh2,
               init_.Ebeam, init_.Pe_cent);
}

// Fortran: event.f:185  main%target%z = (0.5-grnd())*targ%length+targ%zoffset
double HallCCryoTarget::generateZ(IRandom& rng) { return (0.5 - rng.uniform()) * targ_.length + targ_.zoffset; }

ITarget::Traversal HallCCryoTarget::tripThruTarget(Arm arm, double zpos, double energy, double theta, double mass,
                                                   LossMode mode, IRandom& rng) {
    Traversal t;
    trip(static_cast<int>(arm), zpos, energy, theta, t.eloss, t.radlen, mass, static_cast<int>(mode), rng);
    return t;
}

ITarget::ScatteringAngles HallCCryoTarget::multipleScattering(double p, double beta, double teff, IRandom& rng) {
    double dangles[2];
    targetMusc(p, beta, teff, dangles, rng);
    return {dangles[0], dangles[1]};
}

// Fortran: target.f:trip_thru_target (l.24-31): warning for a vertex outside the target
void HallCCryoTarget::warnZOutsideTarget(double zpos) const {
    if (std::fabs(zpos) > (targ_.length / 2. + 1.e-5)) {
        if (log_) {
            *log_ << " call to trip_thru_target has |zpos| > targ.length/2.\n";
            *log_ << " could be numerical error, or could be error in target offset\n";
            *log_ << " zpos= " << fortran::listReal(zpos) << "   targ%length/2.= " << fortran::listReal(targ_.length / 2.)
                  << "\n";
        }
    }
}

// Fortran: target.f:trip_thru_target (l.33-68, label 10): the incoming electron, target material and the entrance
// endcap of a liquid cell
void HallCCryoTarget::beamTrip(double zpos, double energy, double mass, int typeflag, IRandom& rng, double& Eloss,
                               double& radlen) {
    IMaterialModel& mat = *material_;
    const TargetInfo& targ = targ_;
    double s_Al = 0.0;
    const double s_target = (targ.length / 2. + zpos) / std::fabs(std::cos(targ.angle));
    if (targ.Z < 2.4) {
        if (targ.can == 1) {            // beer can (2.8 mil endcap)
            s_Al = s_Al + 0.0028 * inch_cm;
        } else if (targ.can == 2) {     // pudding can (5 mil Al, for now)
            s_Al = s_Al + 0.0050 * inch_cm;
        } else if (targ.can == 3) {     // 2017 target 10 cm cells
            s_Al = s_Al + 0.013;        // avg. of 3 loops
        }
    }
    // ... compute distance in radiation lengths and energy loss
    radlen = s_target / targ.X0_cm + s_Al / X0_cm_Al;
    const double Eloss_target = mat.energyLoss(s_target, targ.rho, targ.Z, targ.A, energy, mass, typeflag, rng);
    const double Eloss_Al = mat.energyLoss(s_Al, rho_Al, Z_Al, A_Al, energy, mass, typeflag, rng);
    Eloss = Eloss_target + Eloss_Al;
}

// Fortran: target.f:trip_thru_target (l.73-102 / 189-222): window materials per spectrometer and the forward path in
// the target, through the spectrometer table (D-032). The Fortran also lists the retired code 6 with the SHMS
// (target.f:97/217); the input rejects 6.
HallCCryoTarget::TripPath HallCCryoTarget::spectrometerWindows(int narm, double zpos, double theta) {
    const TargetInfo& targ = targ_;
    const int arm = (narm == 2) ? electron_arm_ : hadron_arm_;
    const std::optional<SpectrometerId> spec = SpectrometerFromCode(arm);
    if (!spec) {
        throw std::invalid_argument("hallc_cryo trip_thru_target: " + std::string(narm == 2 ? "electron" : "hadron") +
                                    "_arm = " + std::to_string(arm) + " is not a spectrometer");
    }
    // FORTRAN-DIFF-CANDIDATE(D-012 F4): no branch for the calorimeter arms 7/8 (target.f:73-102/189-222): s_air,
    // s_kevlar, s_mylar and forward_path keep the previous narm 2/3 call's values (static locals); s_Al = 0 (l.20).
    // Kept in both modes (the calorimeter windows need the NPS geometry). Question for the user/expert.
    TripPath w;
    w.s_Al = 0.0;
    w.s_air = win_air_;
    w.s_kevlar = win_kevlar_;
    w.s_mylar = win_mylar_;
    w.forward_path = win_forward_;
    switch (*spec) {
        case SpectrometerId::HMS:
            w.s_Al = 0.016 * inch_cm;
            w.s_air = 15;
            w.s_kevlar = 0.015 * inch_cm;
            w.s_mylar = 0.005 * inch_cm;
            w.forward_path = (targ.length / 2. - zpos) / std::fabs(std::cos(theta + targ.angle));
            break;
        case SpectrometerId::SOS:
            w.s_Al = 0.008 * inch_cm;
            w.s_air = 15;
            w.s_kevlar = 0.005 * inch_cm;
            w.s_mylar = 0.003 * inch_cm;
            w.forward_path = (targ.length / 2. - zpos) / std::fabs(std::cos(theta - targ.angle));
            break;
        case SpectrometerId::HRSR:
        case SpectrometerId::HRSL:
            w.s_Al = 0.013 * inch_cm;
            w.s_air = 15;
            w.s_kevlar = 0. * inch_cm;
            w.s_mylar = 0.010 * inch_cm;
            w.forward_path = (targ.length / 2. - zpos) / std::fabs(std::cos(theta - targ.angle));
            break;
        case SpectrometerId::SHMS:
            w.s_Al = (0.02 + 0.01) * inch_cm;   // 20mil scattering chamber window + 10 mil entrance window
            w.s_air = 57.27;
            w.s_kevlar = 0.0;
            w.s_mylar = 0.0;
            w.forward_path = (targ.length / 2. - zpos) / std::fabs(std::cos(theta - targ.angle));
            break;
        default:
            break;   // calorimeters: the stale values set above
    }
    win_air_ = w.s_air;
    win_kevlar_ = w.s_kevlar;
    win_mylar_ = w.s_mylar;
    win_forward_ = w.forward_path;
    w.s_target = w.forward_path;
    return w;
}

// Fortran: target.f:trip_thru_target (l.103-131 / 223-275): side wall or end cap of a liquid cell (beer can, pudding
// can, 2017 10 cm cells): the path in the liquid and the Al of the wall
void HallCCryoTarget::liquidCellWalls(int narm, double zpos, double theta, TripPath& path) {
    const TargetInfo& targ = targ_;
    if (targ.can == 1) {                // beer can
        const double side_path = 1.325 * inch_cm / std::fabs(std::sin(theta));
        if (path.forward_path < side_path) {
            path.s_Al = path.s_Al + 0.005 * inch_cm / std::fabs(std::cos(theta));
        } else {
            path.s_target = side_path;
            path.s_Al = path.s_Al + 0.005 * inch_cm / std::fabs(std::sin(theta));
        }
    } else if (targ.can == 2) {         // pudding can (5 mil Al, for now)
        const double tt = std::tan(theta);
        const double t = tt * tt;
        const double atmp = 1 + t;
        const double btmp = -2 * zpos * t;
        const double half = targ.length / 2.;
        const double ctmp = zpos * zpos * t - half * half;
        const double z_can = (-btmp + std::sqrt(btmp * btmp - 4. * atmp * ctmp)) / 2. / atmp;
        const double side_path = (z_can - zpos) / std::fabs(std::cos(theta));
        path.s_target = side_path;
        const double costmp = z_can / (targ.length / 2.);
        if (std::fabs(costmp) <= 1) {
            thCan_ = std::acos(z_can / (targ.length / 2.));
        } else if (std::fabs(costmp - 1.) <= 0.000001) {
            thCan_ = 0.;   // extreme_trip_thru_target can give z/R SLIGHTLY>1.0
        } else {
            // FORTRAN-DIFF-CANDIDATE(D-012 F4): target.f:236-244, th_can keeps its previous value (only a warning).
            // Question: should the event be rejected, or th_can clamped?
            if (log_) {
                if (narm == 2)
                    *log_ << " z_can > can radius in target.f !!! " << fortran::listReal(z_can) << "\n";
                else
                    *log_ << " z_can > can radius in target.f !!! " << fortran::listReal(t) << " "
                          << fortran::listReal(theta) << "\n";
            }
        }
        path.s_Al = path.s_Al + 0.0050 * inch_cm / std::fabs(std::sin(target_pi / 2 - (theta - thCan_)));
    } else if (targ.can == 3) {         // 2017 10 cm cryo cells
        const double ecir = 1.315 * 2.54;              // endcap inner radius (cm)
        const double ecor = (1.315 + 0.0071) * 2.54;   // endcap outer radius (cm)
        const double entec = targ.length - ecir;       // entrance to end cap (cm)
        const double twall = ecor - ecir;
        const double tcm = zpos + targ.length / 2.0;   // length of target already traversed in cm
        double tliquid, tal;
        if ((tcm + ecir / std::tan(theta)) < entec) {  // e goes through sidewall
            tliquid = ecir / std::sin(theta);
            tal = twall / std::sin(theta);
        } else {                                       // e goes through end cap
            const double a = (targ.length - ecir - tcm) * std::sin(theta);
            tliquid = (std::sqrt(ecir * ecir - a * a) + (targ.length - ecir - tcm) * std::cos(theta));
            tal = +(std::sqrt(ecor * ecor - a * a) - std::sqrt(ecir * ecir - a * a)) * twall / (ecor - ecir);
        }
        path.s_Al = path.s_Al + tal;
        path.s_target = tliquid;
    }
}

// Fortran: target.f:trip_thru_target (l.276-306): radiation length and energy loss summed over target, Al, air,
// kevlar and mylar (in this order: the order of the straggling draws)
void HallCCryoTarget::sumTripLosses(const TripPath& w, double energy, double mass, int typeflag, IRandom& rng,
                                    double& Eloss, double& radlen) {
    IMaterialModel& mat = *material_;
    const TargetInfo& targ = targ_;
    radlen = w.s_target / targ.X0_cm + w.s_Al / X0_cm_Al + w.s_air / X0_cm_air + w.s_kevlar / X0_cm_kevlar +
             w.s_mylar / X0_cm_mylar;
    const double Eloss_target = mat.energyLoss(w.s_target, targ.rho, targ.Z, targ.A, energy, mass, typeflag, rng);
    const double Eloss_Al = mat.energyLoss(w.s_Al, rho_Al, Z_Al, A_Al, energy, mass, typeflag, rng);
    const double Eloss_air = mat.energyLoss(w.s_air, rho_air, Z_air, A_air, energy, mass, typeflag, rng);
    const double Eloss_kevlar = mat.energyLoss(w.s_kevlar, rho_kevlar, Z_kevlar, A_kevlar, energy, mass, typeflag, rng);
    const double Eloss_mylar = mat.energyLoss(w.s_mylar, rho_mylar, Z_mylar, A_mylar, energy, mass, typeflag, rng);
    Eloss = Eloss_target + Eloss_Al + Eloss_air + Eloss_kevlar + Eloss_mylar;
}

// Fortran: target.f:trip_thru_target (l.1-306)
void HallCCryoTarget::trip(int narm, double zpos, double energy, double theta, double& Eloss, double& radlen,
                           double mass, int typeflag, IRandom& rng) {
    warnZOutsideTarget(zpos);

    // goto (10,20,30) narm — FORTRAN-QUIRK: out-of-range narm falls through to label 10 (beam).
    if (narm != 2 && narm != 3) {
        beamTrip(zpos, energy, mass, typeflag, rng, Eloss, radlen);
        return;
    }

    // 20: the scattered electron / 30: the scattered hadron (identical code, different arm and warning)
    TripPath path = spectrometerWindows(narm, zpos, theta);
    if (targ_.Z < 2.4) liquidCellWalls(narm, zpos, theta, path);
    sumTripLosses(path, energy, mass, typeflag, rng, Eloss, radlen);
}

namespace {
// Fortran: target.f:extreme_trip_thru_target (l.368-385 / 456-473): the beer-can corner shot. If the angle range
// [th.min, th.max] reaches the corner of the can (radius 1.25"), the vertex at the corner and two angles around it;
// otherwise z.min and the two angle limits.
// FORTRAN-DIFF-CANDIDATE(D-017): the corner uses a 1.25" can radius (target.f:368-376, 456-464) while
// trip_thru_target uses 1.325" (target.f:108, 228). Question: which radius is right?
void beerCanCorner(const TargetInfo& targ, const Limits& th, const Limits& z, double& zz, double& th1, double& th2) {
    double th_corner_max;
    if (z.max >= targ.length / 2.) {
        th_corner_max = target_pi / 2.;
    } else {
        th_corner_max = std::atan(1.25 * inch_cm / (targ.length / 2. - z.max));
    }
    const double th_corner_min = std::atan(1.25 * inch_cm / (targ.length / 2. - z.min));

    // ... max loss: do we have access to a corner shot?
    if (th_corner_min <= th.max && th_corner_max >= th.min) {
        const double th_corner = std::max(th_corner_min, th.min);
        zz = targ.length / 2. - 1.25 * inch_cm / std::tan(th_corner);
        th1 = th_corner - .0001;
        th2 = th_corner + .0001;
    } else {
        zz = z.min;
        th1 = th.min;
        th2 = th.max;
    }
}
}  // namespace

// Fortran: target.f:extreme_trip_thru_target (l.337-433): scattered electron
void HallCCryoTarget::extremeElectronLosses(const Limits& the, const Limits& pe, const Limits& z, IRandom& none) {
    TargetInfo& targ = targ_;
    constexpr double Me = constants::Me;
    double E1, E2, t1, t2;
    double zz = 0, th1 = 0, th2 = 0;
    const double energymin = pe.min;
    const double energymax = pe.max;
    // ........ min loss: try all possibilities (the four corners of the (z, theta) range)
    auto minLoss = [&]() {
        targ.Eloss[1].min = 1.e10;
        for (int i = 0; i <= 3; ++i) {
            trip(2, z.min + (i / 2) * (z.max - z.min), energymin, the.min + (i % 2) * (the.max - the.min), E1, t1, Me,
                 2, none);
            if (E1 < targ.Eloss[1].min) {
                targ.Eloss[1].min = E1;
                targ.radiationLengths[1].min = t1;
            }
        }
    };
    if (!(targ.Z < 2.4)) {   // ... solid target is infinitely wide
        trip(2, z.min, energymax, the.max, targ.Eloss[1].max, targ.radiationLengths[1].max, Me, 3, none);
        trip(2, z.max, energymin, the.min, targ.Eloss[1].min, targ.radiationLengths[1].min, Me, 2, none);
    } else if (targ.can == 1) {   // beer can
        beerCanCorner(targ, the, z, zz, th1, th2);
        trip(2, zz, energymax, th1, E1, t1, Me, 3, none);
        trip(2, zz, energymax, th2, E2, t2, Me, 3, none);
        targ.Eloss[1].max = std::max(E1, E2);
        targ.radiationLengths[1].max = std::max(t1, t2);
        minLoss();
    } else if (targ.can == 2 || targ.can == 3) {   // pudding can or cryo 17
        zz = -(targ.length / 2.) / std::tan(the.min);
        zz = std::max(zz, (-targ.length / 2.));
        trip(2, zz, energymax, the.min, targ.Eloss[1].max, targ.radiationLengths[1].max, Me, 3, none);
        minLoss();
    }
}

// Fortran: target.f:extreme_trip_thru_target (l.435-531): scattered hadron
void HallCCryoTarget::extremeHadronLosses(const Limits& the, const Limits& thp, const Limits& pp, const Limits& z,
                                          double m, const CompatPolicy& corr, IRandom& none) {
    TargetInfo& targ = targ_;
    double E1, E2, E3, E4, t1, t2, t3, t4;
    double zz = 0, th1 = 0, th2 = 0;
    const double energymin = std::sqrt(pp.min * pp.min + m * m);
    const double energymax = std::sqrt(pp.max * pp.max + m * m);
    // min loss over the four corners of the (z, theta) range (remembering the corner), then at the highest energy
    auto minLoss = [&]() {
        targ.Eloss[2].min = 1.e10;
        for (int i = 0; i <= 3; ++i) {
            trip(3, z.min + (i / 2) * (z.max - z.min), energymin, thp.min + (i % 2) * (thp.max - thp.min), E1, t1, m,
                 2, none);
            if (E1 < targ.Eloss[2].min) {
                targ.Eloss[2].min = E1;
                targ.radiationLengths[2].min = t1;
                zz = z.min + (i / 2) * (z.max - z.min);
                th1 = thp.min + (i % 2) * (thp.max - thp.min);
            }
        }
        trip(3, zz, energymax, th1, E1, t1, m, 2, none);
        targ.Eloss[2].min = std::min(targ.Eloss[2].min, E1);
    };
    if (!(targ.Z < 2.4)) {   // ... solid target is infinitely wide
        trip(3, z.min, energymin, thp.max, E1, t1, m, 3, none);
        trip(3, z.min, energymax, thp.max, E2, t2, m, 3, none);
        targ.Eloss[2].max = std::max(E1, E2);
        targ.radiationLengths[2].max = std::max(t1, t2);

        trip(3, z.max, energymin, thp.min, E1, t1, m, 2, none);
        trip(3, z.max, energymax, thp.min, E2, t2, m, 2, none);
        targ.Eloss[2].min = std::min(E1, E2);
        targ.radiationLengths[2].min = std::min(t1, t2);
    } else if (targ.can == 1) {   // beer can
        beerCanCorner(targ, thp, z, zz, th1, th2);
        trip(3, zz, energymin, th1, E1, t1, m, 3, none);
        trip(3, zz, energymin, th2, E2, t2, m, 3, none);
        trip(3, zz, energymax, th1, E3, t3, m, 3, none);
        trip(3, zz, energymax, th2, E4, t4, m, 3, none);
        targ.Eloss[2].max = std::max(std::max(std::max(E1, E2), E3), E4);
        targ.radiationLengths[2].max = std::max(std::max(std::max(t1, t2), t3), t4);
        minLoss();
    } else if (targ.can == 2 || targ.can == 3) {   // pudding can or cryo17
        // FORTRAN-BUG(D-017): original Fortran target.f:501: `zz = -(targ%length/2.)/tan(the%min)` in the HADRON
        // section; corrected because the hadron leaves the can at the hadron angle: the trip_thru_target calls below
        // use thp%min (copy-paste of the electron section, target.f:408). corr.extreme_trip_hadron_angle = false keeps
        // the%min.
        zz = -(targ.length / 2.) / std::tan(corr.extreme_trip_hadron_angle ? thp.min : the.min);
        zz = std::max(zz, (-targ.length / 2.));

        trip(3, zz, energymin, thp.min, E1, t1, m, 3, none);
        trip(3, zz, energymax, thp.min, E2, t2, m, 3, none);
        targ.Eloss[2].max = std::max(E1, E2);
        targ.radiationLengths[2].max = std::max(t1, t2);
        minLoss();
    }
}

// Fortran: target.f:extreme_trip_thru_target (l.310-544)
void HallCCryoTarget::extremeTripThruTarget(double ebeam, const Limits& the, const Limits& thp, const Limits& pe,
                                            const Limits& pp, const Limits& z, double m, const CompatPolicy& corr) {
    NoRandom none;
    TargetInfo& targ = targ_;
    constexpr double zero = 0.0e0;

    // Incoming electron
    trip(1, z.max, ebeam, zero, targ.Eloss[0].max, targ.radiationLengths[0].max, constants::Me, 3, none);
    trip(1, z.min, ebeam, zero, targ.Eloss[0].min, targ.radiationLengths[0].min, constants::Me, 2, none);

    extremeElectronLosses(the, pe, z, none);
    extremeHadronLosses(the, thp, pp, z, m, corr, none);

    // Extreme multiple scattering. Use nominal beam energy rather than minimum.
    Limits betap;
    betap.min = pp.min / std::sqrt(pp.min * pp.min + m * m);
    betap.max = pp.max / std::sqrt(pp.max * pp.max + m * m);
    extremeTargetMusc(ebeam, 1.e0, targ.radiationLengths[0].max, targ.musc_max[0], targ.musc_nsig_max);
    extremeTargetMusc(pe.min, 1.e0, targ.radiationLengths[1].max, targ.musc_max[1], targ.musc_nsig_max);
    extremeTargetMusc(pp.min, betap.min, targ.radiationLengths[2].max, targ.musc_max[2], targ.musc_nsig_max);
}

// Fortran: target.f:target_musc (l.548-577). Task MSC.1: routed through the injected material model (default
// SimcMaterial::targetMusc, the same code, the same two gauss1(3.5) draws).
void HallCCryoTarget::targetMusc(double p, double beta, double teff, double dangles[2], IRandom& rng) {
    material_->targetMusc(p, beta, teff, dangles, rng);
}

// Fortran: target.f:extreme_target_musc (entry, l.581-588), through the material model (task MSC.1).
void HallCCryoTarget::extremeTargetMusc(double p, double beta, double teff, double& dangle, double& r) const {
    material_->extremeTargetMusc(p, beta, teff, dangle, r);
}

// Fortran: init.f:target_init (l.1-88)
void HallCCryoTarget::targetInit(bool using_Eloss, bool using_Coulomb, double the_cent, double thp_cent,
                                 double Pp_cent, double Mh2, double ebeam, double Pe_cent) {
    NoRandom none;
    TargetInfo& targ = targ_;
    constexpr double zero = 0.0e0;
    constexpr double alpha = constants::alpha;

    // The radiation length of the target
    targ.L1 = std::log(184.15) - std::log(targ.Z) / 3.0;
    targ.L2 = std::log(1194.) - 2. * std::log(targ.Z) / 3.0;
    if (targ.Z == 1) {
        targ.L1 = 5.31;
        targ.L2 = 6.144;
    }
    const double za2 = (targ.Z * alpha) * (targ.Z * alpha);
    const double fc = za2 * (1.202 + za2 * (-1.0369 + za2 * 1.008 / (za2 + 1)));

    // PDB values (1999) for H, D, 4He; Tsai formula otherwise
    const long nA = std::lround(targ.A);
    if (nA == 1) {
        targ.X0 = 61.28;
    } else if (nA == 2) {
        targ.X0 = 122.4;
    } else if (nA == 4) {
        targ.X0 = 94.32;
    } else if (nA == 3) {
        if (log_) *log_ << " Using Tsai formula for He-3 radiation length!!! (is there a better value?)\n";
        targ.X0 = 716.405 * targ.A / targ.Z / (targ.Z * (targ.L1 - fc) + targ.L2);
    } else {
        targ.X0 = 716.405 * targ.A / targ.Z / (targ.Z * (targ.L1 - fc) + targ.L2);
    }
    targ.X0_cm = targ.X0 / targ.rho;

    // 'Average' ionization losses (MOST PROBABLE, REALLY)
    double energy = ebeam;
    trip(1, zero, energy, zero, targ.Eloss[0].ave, targ.radiationLengths[0].ave, constants::Me, 4, none);
    energy = Pe_cent;
    trip(2, zero, energy, the_cent, targ.Eloss[1].ave, targ.radiationLengths[1].ave, constants::Me, 4, none);
    energy = std::sqrt(Pp_cent * Pp_cent + Mh2);
    trip(3, zero, energy, thp_cent, targ.Eloss[2].ave, targ.radiationLengths[2].ave, std::sqrt(Mh2), 4, none);
    if (!using_Eloss) {
        for (int i = 0; i < 3; ++i) targ.Eloss[i].ave = 0.0;
    }

    // Coulomb potential energy (Aste et al., Eur. Phys. J. A 26, 167 (2005), 5/15/06 version)
    if (using_Coulomb) {
        targ.Coulomb.ave = 0.75 * 1.5 * (targ.Z - 1.) * alpha * constants::hbarc /
                           (1.1 * std::pow(targ.A, 1. / 3.) + 0.86 * std::pow(targ.A, -1. / 3.));
        targ.Coulomb_constant = targ.Coulomb.ave;
        targ.Coulomb.min = targ.Coulomb_constant;
        targ.Coulomb.max = targ.Coulomb_constant;
    } else {
        targ.Coulomb.ave = 0.0;
        targ.Coulomb_constant = 0.0;
        targ.Coulomb.min = 0.0;
        targ.Coulomb.max = 0.0;
    }
}

// ---- ITargetLossProvider: the set-up's view (target_init and the extreme losses on the set-up's TargetInfo) ---------
namespace {
void splitLines(const std::string& text, std::vector<std::string>& out) {
    std::istringstream is(text);
    std::string l;
    while (std::getline(is, l)) {
        const auto a = l.find_first_not_of(' ');
        if (a != std::string::npos) out.push_back(l.substr(a));
    }
}
}  // namespace

// Fortran: init.f:target_init (l.1-88), called at dbase.f:551, on the set-up's target description. The messages that
// target_init prints are returned in `messages`. Overwrites this object's target state (SimcRun uses a dedicated
// instance for the set-up).
void HallCCryoTarget::targetInit(const TargetInitArgs& a, simc::TargetInfo& t, std::vector<std::string>& messages) {
    std::ostream* const saved = log_;
    std::ostringstream log;
    setArms(a.electron_arm, a.hadron_arm);
    setLog(&log);
    targ_ = t;   // the set-up target description
    targetInit(a.using_Eloss, a.using_Coulomb, a.the_cent, a.thp_cent, a.Pp_cent, a.Mh2, a.Ebeam, a.Pe_cent);
    t.L1 = targ_.L1;
    t.L2 = targ_.L2;
    t.X0 = targ_.X0;
    t.X0_cm = targ_.X0_cm;
    for (int i = 0; i < 3; ++i) {
        t.Eloss[i].ave = targ_.Eloss[i].ave;
        t.radiationLengths[i].ave = targ_.radiationLengths[i].ave;
    }
    t.Coulomb = {targ_.Coulomb.ave, targ_.Coulomb.min, targ_.Coulomb.max};
    t.Coulomb_constant = targ_.Coulomb_constant;
    setLog(saved);
    splitLines(log.str(), messages);
}

// Fortran: target.f:extreme_trip_thru_target (+ extreme_target_musc), called at init.f:245. Silent (prints nothing).
void HallCCryoTarget::extremeLosses(const ExtremeTripArgs& x, simc::TargetInfo& t) {
    std::ostream* const saved = log_;
    setArms(x.electron_arm, x.hadron_arm);
    setLog(nullptr);
    targ_ = t;   // the set-up target description
    extremeTripThruTarget(x.Ebeam, Limits{x.the.min, x.the.max}, Limits{x.thp.min, x.thp.max},
                          Limits{x.pe.min, x.pe.max}, Limits{x.pp.min, x.pp.max}, Limits{x.z.min, x.z.max}, x.m,
                          x.corrections);
    for (int i = 0; i < 3; ++i) {
        t.Eloss[i].min = targ_.Eloss[i].min;
        t.Eloss[i].max = targ_.Eloss[i].max;
        t.radiationLengths[i].min = targ_.radiationLengths[i].min;
        t.radiationLengths[i].max = targ_.radiationLengths[i].max;
        t.musc_max[i] = targ_.musc_max[i];
    }
    t.musc_nsig_max = targ_.musc_nsig_max;
    setLog(saved);
}

}  // namespace material
}  // namespace simc

SIMC_REGISTER(simc::ITarget, "hallc_cryo", simc::material::HallCCryoTarget)
