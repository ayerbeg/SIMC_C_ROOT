// src/material/SimcMaterial.cpp — see include/simc/material/SimcMaterial.h.
// The "simc_material" IMaterialModel plug-in: the SIMC material physics shared by the target and the spectrometers —
// the most-probable/Landau-sampled ionisation energy loss (enerloss_new.f) and the Highland multiple-scattering
// angles (musc.f) and angles plus displacements in a thick layer (musc_ext.f). Energies and momenta in MeV,
// thicknesses in cm and g/cm^2, angles in rad.
#include "simc/material/SimcMaterial.h"

#include <cmath>
#include <iostream>
#include <string>

#include "simc/core/Registry.h"
#include "simc/core/RunSetup.h"
#include "simc/stages/StageContext.h"
#include "simc/material/FortranFormat.h"
#include "simc/material/MaterialConstants.h"
#include "simc/stages/IRandom.h"

namespace simc {
namespace material {

SimcMaterial::SimcMaterial() : log_(&std::cout) {}

// Fortran: enerloss_new.f:enerloss_new (l.1-85). Operation order kept for bitwise results.
// typeflag (enerloss_new.f:9-12): 1 = sampled (|gaussian| as the Landau variable), 2 = minimum, 3 = maximum,
// 4 = most probable; only 1 draws a random number.
double SimcMaterial::energyLoss(double len, double dens, double zeff, double aeff, double epart, double mpart,
                                int typeflag, IRandom& rng) {
    const double me = me_eloss;
    double Eloss;
    const double thick = len * dens;
    const double gamma = epart / mpart;
    const double beta = std::sqrt(1. - 1. / (gamma * gamma));

    double I;   // ionization potential in MeV
    if (zeff == 1) {
        I = 21.8e-06;
    } else {
        I = (16. * std::pow(zeff, 0.9)) * 1.0e-06;
    }

    const double hnup = 28.816e-06 * std::sqrt(dens * zeff / aeff);   // plasma frequency
    const double log10bg = std::log(beta * gamma) / std::log(10.);
    const double CO = std::log(hnup) - std::log(I) + 0.5;

    // DJG density effect correction
    double denscorr;
    if (log10bg < 0.) {
        denscorr = 0.;
    } else if (log10bg < 3.) {
        const double t = 3. - log10bg;
        denscorr = CO + std::log(10.) * log10bg + std::fabs(CO / 27.) * (t * t * t);
    } else if (log10bg < 4.7) {
        denscorr = CO + std::log(10.) * log10bg;
    } else {
        denscorr = CO + std::log(10.) * 4.7;
    }

    if (thick <= 0.) {
        Eloss = 0.;
    } else {
        const double b2 = beta * beta;
        // (Eloss_mp, the old formula, is computed and overwritten in the Fortran: no side effects.)
        const double Eloss_mp_new = 0.1536e-03 * zeff / aeff * thick / b2 *
                                    (std::log(me / (I * I)) + 1.063 + 2. * std::log(gamma * beta) +
                                     std::log(0.1536 * zeff / aeff * thick / b2) - b2 - denscorr);
        const double Eloss_mp = Eloss_mp_new * 1000.;   // convert to MeV
        const double chsi = 0.307075 / 2. * zeff / aeff * thick / b2;
        if (typeflag == 1) {
            x_ = std::fabs(rng.gauss1(kEnerlossNsig));
        } else if (typeflag == 2) {
            x_ = 3;
        } else if (typeflag == 3) {
            x_ = 0.0067;
        } else if (typeflag == 4) {
            x_ = 1;
        }
        // FORTRAN-QUIRK(D-012 F3): any other typeflag keeps x from the previous call.
        double lambda;
        if (x_ > 0.0) {
            lambda = -2.0 * std::log(x_);
        } else {
            lambda = 100000.;   // FORTRAN-QUIRK(D-012 F2): replaces -2 ln 0
        }
        Eloss = lambda * chsi + Eloss_mp;
    }

    // a loss larger than the kinetic energy stops the particle: clamped just below KE (callers may test lastClamped_)
    lastClamped_ = Eloss > (epart - mpart);
    if (Eloss > (epart - mpart)) {
        Eloss = (epart - mpart) - 0.0000001;
        ++numerr_;
        if (numerr_ <= 10 && log_) {
            *log_ << " Eloss>Total KE; forcing Eloss=KE\n";
            if (numerr_ == 10) *log_ << "      FURTHER ELOSS ERRORS SUPPRESSED\n";
        }
    }
    return Eloss;
}

// Fortran: shared/musc.f:musc (l.1-58)
void SimcMaterial::musc(double m2, double p, double rad_len, double& dth, double& dph, IRandom& rng) {
    constexpr double Es = 13.6;         // MeV
    constexpr double epsilon = 0.088;
    if (rad_len == 0) return;
    if (p < 25. && log_)
        *log_ << " Momentum passed to musc.f should be in MeV, but p= " << fortran::listReal(p) << "\n";

    const double beta = p / std::sqrt(m2 + p * p);
    // Highland formula (13.6 MeV, 0.088 log10 term) for the plane-projected r.m.s. angle
    const double theta_sigma = Es / p / beta * std::sqrt(rad_len) * (1 + epsilon * std::log10(rad_len / (beta * beta)));

    // Compute new trajectory angles (units are rad)
    dth = dth + theta_sigma * rng.gauss1(kMuscNsig);
    dph = dph + theta_sigma * rng.gauss1(kMuscNsig);
}

// Fortran: shared/musc_ext.f:musc_ext (l.1-54). Note the argument order (dph before dth, y before x).
void SimcMaterial::muscExt(double m2, double p, double rad_len, double x_len, double& dph, double& dth, double& y,
                           double& x, IRandom& rng) {
    constexpr double Es = 13.6;
    constexpr double epsilon = 0.088;
    if (rad_len == 0) return;
    if (x_len <= 0 || rad_len < 0) {
        if (log_) {
            *log_ << " x_len or rad_len < 0 in musc_ext.f\n";
            *log_ << " This is bad.  Really bad.  Dont even ask how bad it is.\n";
            *log_ << " Just fix it now.\n";
        }
        throw FortranStop("musc_ext.f: x_len <= 0 or rad_len < 0 (Fortran STOP); x_len=" + std::to_string(x_len) +
                          " rad_len=" + std::to_string(rad_len));
    }
    if (p < 10. && log_)
        *log_ << " Momentum passed to musc_ext.f should be in MeV, but p= " << fortran::listReal(p) << "\n";

    const double beta = p / std::sqrt(m2 + p * p);
    const double theta_sigma = Es / p / beta * std::sqrt(rad_len) * (1 + epsilon * std::log10(rad_len / (beta * beta)));

    // Compute new trajectory angles and displacements (units are rad and cm): the correlated angle/position pair of a
    // thick scatterer (PDG: y = x_len*theta0*(g2/sqrt(12) + g1/2), theta = theta0*g1)
    double g1 = rng.gauss1(kMuscNsig);   // gaussian, truncated at 99 sigma
    double g2 = rng.gauss1(kMuscNsig);
    dth = dth + theta_sigma * g1;
    x = x + theta_sigma * x_len * g2 / std::sqrt(12.) + theta_sigma * x_len * g1 / 2.;

    g1 = rng.gauss1(kMuscNsig);
    g2 = rng.gauss1(kMuscNsig);
    dph = dph + theta_sigma * g1;
    y = y + theta_sigma * x_len * g2 / std::sqrt(12.) + theta_sigma * x_len * g1 / 2.;
}

// Fortran: target.f:target_musc (l.548-577); moved here from HallCCryoTarget::targetMusc (task MSC.1), unchanged.
void SimcMaterial::targetMusc(double p, double beta, double teff, double dangles[2], IRandom& rng) {
    constexpr double Es = 13.6;   // MeV
    constexpr double epsilon = 0.088;
    if (p < 25. && log_)
        *log_ << " Momentum passed to target_musc should be in MeV, but p= " << fortran::listReal(p) << "\n";
    // Lynch and Dahl, NIM B58 (1991) p.6-10, Eqn. 6
    const double theta_sigma = Es / p / beta * std::sqrt(teff) * (1 + epsilon * std::log10(teff / (beta * beta)));
    dangles[0] = theta_sigma * rng.gauss1(kTargetMuscNsig);
    dangles[1] = theta_sigma * rng.gauss1(kTargetMuscNsig);
}

// Fortran: target.f:extreme_target_musc (entry, l.581-588)
void SimcMaterial::extremeTargetMusc(double p, double beta, double teff, double& dangle, double& nsig) const {
    constexpr double Es = 13.6;
    constexpr double epsilon = 0.088;
    const double theta_sigma = Es / p / beta * std::sqrt(teff) * (1 + epsilon * std::log10(teff / (beta * beta)));
    dangle = theta_sigma * kTargetMuscNsig;
    nsig = kTargetMuscNsig;
}

std::unique_ptr<IMaterialModel> MakeSpectrometerMaterialModel(const RunSetup& setup) {
    if (setup.detectors.material_model == "simc") return nullptr;
    std::unique_ptr<IMaterialModel> m =
        Registry<IMaterialModel>::create(MaterialModelRegistryName(setup.detectors.material_model));
    m->configure(Json::object(), setup.params);
    m->init(StageContext(setup));
    return m;
}

}  // namespace material
}  // namespace simc

SIMC_REGISTER(simc::IMaterialModel, "simc_material", simc::material::SimcMaterial)
