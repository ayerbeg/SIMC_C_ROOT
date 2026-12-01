/**
 * @file
 * @ingroup core
 * @brief simc::DetectorOptions: the material model of a run (task MSC.1), read from the JSON section "materials".
 *
 * Parsed by driver::ParseDetectorOptions (src/driver/DetectorConfig.cpp), copied into RunSetup::detectors and read by
 * the target and the spectrometer plug-ins. The default reproduces the Fortran, so a run without the section is
 * unchanged (docs/manual/markdown/user/04_inputs.md "Materials, detector configuration and corrections").
 */
#ifndef SIMC_CORE_DETECTOROPTIONS_H
#define SIMC_CORE_DETECTOROPTIONS_H

#include <string>
#include <vector>

namespace simc {

/// @addtogroup core
/// @{

/// The MSC.1 run options (see the file description). Defaults = the Fortran.
struct DetectorOptions {
    /// "materials": {"model": ...}: the multiple-scattering / energy-loss model of the spectrometers and the target
    /// ("simc" = the SIMC routines, IMaterialModel "simc_material"); --fortran-compat requires "simc".
    std::string material_model{"simc"};
    /// Lines for the run log (what was set), empty when nothing was set.
    std::vector<std::string> notes;
};

/// The IMaterialModel registry name of a "materials.model" value: "simc" -> "simc_material" (any other value is
/// taken as a registry name).
/// @param model the JSON value.
/// @return the registry name.
inline std::string MaterialModelRegistryName(const std::string& model) {
    return model == "simc" ? std::string("simc_material") : model;
}

/// @}

}  // namespace simc

#endif  // SIMC_CORE_DETECTOROPTIONS_H
