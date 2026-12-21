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
    /// "corrections": {"ytar_truth_sign_from_arm": bool} (MSC.1c i; default mode only, D-092): the sign of the true
    /// y_tar columns (hsytari/ssytari) from the side of the arm that fills them, not from the column.
    bool ytar_truth_sign_from_arm{true};
    /// "corrections": {"hms_cherenkov_gas": bool} (MSC.1c ii; default mode only, D-092): HMS Cherenkov mirror -> exit
    /// scattered as gas (musc_ext, hcer_radlen) and the exit foil once (mc_hms_hut.f:523-529).
    bool hms_cherenkov_gas{true};
    /// "corrections": {"pass_cuts_hadron_delta": bool} (task RT2.C1; default mode only, D-006): pass_cuts (simc.f:237)
    /// tests the hadron-arm delta maximum against SPedge%p%delta%max; false keeps the Fortran SPedge%e%delta%max.
    /// Changes only the .hist wtcontr (and the resolutions of the pass_cuts events), never the events.
    bool pass_cuts_hadron_delta{true};
    /// Lines for the run log (what was set), empty when nothing was set.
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
