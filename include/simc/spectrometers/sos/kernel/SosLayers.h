/**
 * @file
 * @ingroup spectrometers
 * @brief simc::sos::LayerTable: the SOS scattering layers (hut; the SOS has no collimator stepping), task MSC.1.
 *
 * KERNEL header. One row per physical layer, in the order the particle crosses them; the enum is the row index the
 * kernel uses (McSos owns a material::LayerStack built from this table). Rows, Fortran file:line and materials:
 * project_control/reports/msc/MSC0_catalogue.md §2.2 "SOS".
 */
#ifndef SIMC_SPECTROMETERS_SOS_KERNEL_SOSLAYERS_H
#define SIMC_SPECTROMETERS_SOS_KERNEL_SOSLAYERS_H

#include "simc/material/Layer.h"

namespace simc {
namespace sos {

/// @addtogroup spectrometers
/// @{

/// Row index of the SOS layer table.
enum SosLayer : int {
    kLExitWindow, kLAirExitDc1,
    kLDc1Cath, kLDc1GasA, kLDc1Wire, kLDc1GasB, kLDc1CloseCath,
    kLAirDc1Dc2,
    kLDc2Cath, kLDc2GasA, kLDc2Wire, kLDc2GasB, kLDc2CloseCath,
    kLAirDc2S1y, kLS1y, kLAirS1yS1x, kLS1x, kLAirS1xCer,
    kLCerEntr, kLCerGasEntrMirror, kLCerMirror, kLCerGasMirrorExit, kLCerExit,
    kLAirCerS2y, kLS2y, kLAirS2yS2x, kLS2x, kLAirS2xCal,
    kSosNumLayers
};

/// @return the SOS layer table (static storage).
const material::LayerTable& LayerTable();

/// @}

}  // namespace sos
}  // namespace simc

#endif  // SIMC_SPECTROMETERS_SOS_KERNEL_SOSLAYERS_H
