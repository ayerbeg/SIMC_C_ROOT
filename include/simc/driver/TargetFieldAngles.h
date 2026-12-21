/**
 * @file
 * @ingroup driver
 * @brief Angle between the polarized-target field and each spectrometer arm (simc.f:120-155, task P15.2b).
 *
 * simc.f:120-155 (task P15.2b): the angle between the polarized-target field and each spectrometer arm, passed to
 * trgInit (optics::TargetField::init) in degrees.
 */
#ifndef SIMC_DRIVER_TARGETFIELDANGLES_H
#define SIMC_DRIVER_TARGETFIELDANGLES_H

#include <string>
#include <vector>

#include "simc/core/CompatPolicy.h"

namespace simc {
namespace driver {

/// @addtogroup driver
/// @{

/// @brief Result of TargetFieldArmAngles(): the field angle of each arm and the log of the computation.
///
/// simc.f:120-155: the angle between the target field and each arm (radians), from targ_Bangle/targ_Bphi and the
/// central angles (all in radians). `log` receives the Fortran write(*,*) lines. The angle of an arm stays 0 (the
/// SAVEd, zero-initialised local of the Fortran main program) when the error branch is taken (T3: no STOP).
/// The corrections (CompatPolicy) field_opposite_side_abs (T1, simc.f:127/141: the opposite-side test without the
/// outer abs in the Fortran) and field_p_arm_sign (T2, simc.f:139: the p-arm same-side sign for targ_Bangle < theta_p)
/// select the corrected formulas: abs(abs(dphi)-180) < .01 and the e-arm formula for the p arm. Off = the Fortran.
struct ArmFieldAngles {
    double earm{0.0} /**< @copydoc parm */, parm{0.0};   ///< ang_targ_earm, ang_targ_parm [rad]
    std::vector<std::string> log;  ///< Fortran write(*,*) lines produced while computing the angles (one string per line).
};
/// @brief Compute the angle between the target field and each arm.
/// @param targ_Bangle field polar angle [rad].
/// @param targ_Bphi field azimuthal angle [rad].
/// @param e_theta central polar angle of the electron arm [rad].
/// @param e_phi central azimuthal angle of the electron arm [rad].
/// @param p_theta central polar angle of the hadron arm [rad].
/// @param p_phi central azimuthal angle of the hadron arm [rad].
/// @param corr the corrections (T1, T2 described for ArmFieldAngles).
/// @return the two angles [rad] and the log lines.
ArmFieldAngles TargetFieldArmAngles(double targ_Bangle, double targ_Bphi, double e_theta, double e_phi, double p_theta,
                         double p_phi, const CompatPolicy& corr);

/// @}
}  // namespace driver
}  // namespace simc

#endif  // SIMC_DRIVER_TARGETFIELDANGLES_H
