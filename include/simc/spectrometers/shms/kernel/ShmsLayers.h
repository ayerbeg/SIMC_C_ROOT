/**
 * @file
 * @ingroup spectrometers
 * @brief simc::shms::LayerTable: the SHMS scattering layers (collimator + hut), task MSC.1.
 *
 * KERNEL header. One row per physical layer, in the order the particle crosses them; the enum is the row index the
 * kernel uses (McShms owns a material::LayerStack built from this table). The helium-bag / vacuum-pipe rows are the
 * branch that mc_shms.f:257-258 disables (cer_flag = .true.); they run only with "detectors": {"shms": {"ngc_mode"}}.
 * Rows, Fortran file:line and materials: project_control/reports/msc/MSC0_catalogue.md §2.2 "SHMS".
 */
#ifndef SIMC_SPECTROMETERS_SHMS_KERNEL_SHMSLAYERS_H
#define SIMC_SPECTROMETERS_SHMS_KERNEL_SHMSLAYERS_H

#include "simc/material/Layer.h"

namespace simc {
namespace shms {

/// @addtogroup spectrometers
/// @{

/// Row index of the SHMS layer table.
enum ShmsLayer : int {
    kLColl,                                              ///< collimator step (mc_shms_coll.f)
    kLExitWindow,                                        ///< exit window (NGC branch)
    kLNgcEntr, kLNgcGasEntrMirror, kLNgcMirror, kLNgcGasMirrorExit, kLNgcExit,
    kLVacExitWindow,                                     ///< exit window, vacuum-pipe branch (dead in SIMC)
    kLHeExitWindow, kLHeAlEntr, kLHeMylarEntr, kLHeGas, kLHeAlExit, kLHeMylarExit,   ///< helium-bag branch (dead)
    kLAirNgcDc1,
    kLDc1Entr, kLDc1Cath, kLDc1GasA, kLDc1Wire, kLDc1GasB, kLDc1Exit, kLDc1ExtraCath,
    kLAirDc1Dc2,
    kLDc2Entr, kLDc2Cath, kLDc2GasA, kLDc2Wire, kLDc2GasB, kLDc2Exit, kLDc2ExtraCath,
    kLAirDc2S1x, kLS1x, kLAirS1xS1y, kLS1y, kLAirS1yHgc,
    kLHgcEntr, kLHgcGasEntrMirror, kLHgcMirror, kLHgcGasMirrorExit, kLHgcExit,
    kLAirHgcS2x, kLS2x, kLAirS2xS2y, kLS2y, kLAirS2yCal,
    kShmsNumLayers
};

/// @return the SHMS layer table (static storage).
const material::LayerTable& LayerTable();

/// @}

}  // namespace shms
}  // namespace simc

#endif  // SIMC_SPECTROMETERS_SHMS_KERNEL_SHMSLAYERS_H
