/**
 * @file
 * @ingroup driver
 * @brief Parsing of the JSON sections "materials", "detectors" and "corrections" into simc::DetectorOptions (task MSC.1).
 *
 * The sections may appear at the top level of a SIMC++ JSON input, or in a separate file given with
 * `simc++ --settings FILE` (any input type; its sections replace the input's). Layer ids are validated against the
 * spectrometer layer tables (hms/shms/sos/hrs kernel/ArmLayers.h). The format, the gas table and every key:
 * docs/manual/markdown/user/04_inputs.md "Materials, detector configuration and corrections".
 */
#ifndef SIMC_DRIVER_DETECTORCONFIG_H
#define SIMC_DRIVER_DETECTORCONFIG_H

#include <string>
#include <vector>

#include "simc/core/DetectorOptions.h"
#include "simc/core/Json.h"

namespace simc {
namespace driver {

/// @addtogroup driver
/// @{

/// One gas of the detector-configuration keys: its radiation length at 1 atm [cm], X0(P) = X0(1 atm)/P.
struct GasInfo {
    const char* key;          ///< JSON value of "gas".
    double X0_1atm_cm;        ///< radiation length at 1 atm [cm] (implied by the Fortran comments).
    const char* origin;       ///< where the value comes from.
};

/// @return the gases accepted by "gas" (freon12, co2, argon), with their 1-atm radiation lengths.
/// @param n [out] number of entries.
const GasInfo* Gases(int& n);

/// Read the sections "materials", "detectors", "corrections" of `root` (absent sections keep `out`).
/// @param root a JSON object (an input file or a --settings file).
/// @param[in,out] out the options (defaults = Fortran).
/// @param[out] err the error message when the function returns false.
/// @return false on a malformed or unknown key/value (the caller exits with status 2).
bool ParseDetectorOptions(const Json& root, DetectorOptions& out, std::string& err);

/// The run-log lines of the "corrections" section (without the " SIMC++: " prefix): nothing when no section was given;
/// in the default mode one line "corrections.<key> = false" per switched-off key; in the compat mode, which ignores the
/// section, one line saying so.
/// @param d the parsed options (DetectorOptions::corrections_given, DetectorOptions::correction_keys).
/// @param fortran_compat the run mode.
/// @return the lines, in the order of CompatPolicy::Fields().
std::vector<std::string> CorrectionsLogLines(const DetectorOptions& d, bool fortran_compat);

/// @}

}  // namespace driver
}  // namespace simc

#endif  // SIMC_DRIVER_DETECTORCONFIG_H
