/**
 * @file
 * @ingroup driver
 * @brief Parsing of the JSON section "materials" into simc::DetectorOptions (task MSC.1).
 *
 * The section may appear at the top level of a SIMC++ JSON input, or in a separate file given with
 * `simc++ --settings FILE` (any input type; its sections replace the input's). The format:
 * docs/manual/markdown/user/04_inputs.md "Materials, detector configuration and corrections".
 */
#ifndef SIMC_DRIVER_DETECTORCONFIG_H
#define SIMC_DRIVER_DETECTORCONFIG_H

#include <string>

#include "simc/core/DetectorOptions.h"
#include "simc/core/Json.h"

namespace simc {
namespace driver {

/// @addtogroup driver
/// @{

/// Read the section "materials" of `root` (absent sections keep `out`).
/// @param root a JSON object (an input file or a --settings file).
/// @param[in,out] out the options (defaults = Fortran).
/// @param[out] err the error message when the function returns false.
/// @return false on a malformed or unknown key/value (the caller exits with status 2).
bool ParseDetectorOptions(const Json& root, DetectorOptions& out, std::string& err);

/// @}

}  // namespace driver
}  // namespace simc

#endif  // SIMC_DRIVER_DETECTORCONFIG_H
