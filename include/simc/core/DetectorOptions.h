/**
 * @file
 * @ingroup core
 * @brief simc::DetectorOptions: the material model, detector-configuration keys and the MSC.1 default-mode corrections
 *        of a run (task MSC.1), read from the JSON sections "materials", "detectors" and "corrections".
 *
 * Parsed and validated by driver::ParseDetectorOptions (src/driver/DetectorConfig.cpp; layer ids are checked against
 * the layer tables), copied into RunSetup::detectors and read by the spectrometer plug-ins and the ntuple writer.
 * Every default reproduces the Fortran values, so a run without these sections is unchanged
 * (docs/manual/markdown/user/04_inputs.md "Materials, detector configuration and corrections").
 */
#ifndef SIMC_CORE_DETECTOROPTIONS_H
#define SIMC_CORE_DETECTOROPTIONS_H

#include <string>
#include <vector>

#include "simc/core/CompatPolicy.h"

namespace simc {

/// @addtogroup core
/// @{

/// One resolved layer override (from a gas choice or an expert per-layer key).
struct LayerOverride {
    std::string id;                  ///< layer id, "ARM.LAYER" (the layer tables, e.g. "hms.cherenkov_mirror").
    bool set_thickness{false};       ///< true: thickness_cm replaces the Fortran thickness (drifts: the drift in radw).
    double thickness_cm{0};          ///< thickness [cm].
    bool set_radlen{false};          ///< true: radlen_cm replaces the Fortran radiation length.
    double radlen_cm{0};             ///< radiation length [cm].
    std::string source;              ///< the JSON key that produced it (for the run log).
};

/// SHMS noble-gas Cherenkov slot (mc_shms.f:257-258 cer_flag / vac_flag, hard-wired in the Fortran).
enum class ShmsNgcMode {
    Ngc,        ///< cer_flag = .true. (the Fortran): the noble-gas Cherenkov tank
    HeliumBag,  ///< cer_flag = .false., vac_flag = .false.: helium bag
    Vacuum      ///< cer_flag = .false., vac_flag = .true.: vacuum pipe
};

/// The MSC.1 run options (see the file description). Defaults = the Fortran.
struct DetectorOptions {
    /// "materials": {"model": ...}: the multiple-scattering / energy-loss model of the spectrometers and the target
    /// ("simc" = the SIMC routines, IMaterialModel "simc_material"); --fortran-compat requires "simc".
    std::string material_model{"simc"};
    /// Resolved overrides (gas choices first, then "detectors": {"layers": {...}}), in input order.
    std::vector<LayerOverride> layers;
    /// "detectors": {"shms": {"ngc": {"mode": ...}}}.
    ShmsNgcMode shms_ngc_mode{ShmsNgcMode::Ngc};
    /// "corrections": {"<key>": bool, ...} (MSC.1c, RT2.C1, STYLE.R3; default mode only): the corrections as read from
    /// the input, one key per CompatPolicy field (CompatPolicy.h). Every key absent = true (corrected). BuildRunSetup
    /// turns it into RunSetup::corrections (all false with --fortran-compat, which ignores this section); the code reads
    /// RunSetup::corrections, never this copy.
    CompatPolicy correction_keys;
    /// true if the input or the --settings file has a "corrections" section (for the run log: the default mode lists
    /// the keys set to false, the compat mode says in one line that the section is ignored).
    bool corrections_given{false};
    /// Lines for the run log (what was set in "materials" and "detectors"), empty when nothing was set. The
    /// "corrections" lines are written by the driver from correction_keys and corrections_given.
    std::vector<std::string> notes;
    /// @return true if any detector key changes a Fortran value (layers or the SHMS NGC slot).
    bool anyDetectorChange() const { return !layers.empty() || shms_ngc_mode != ShmsNgcMode::Ngc; }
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
