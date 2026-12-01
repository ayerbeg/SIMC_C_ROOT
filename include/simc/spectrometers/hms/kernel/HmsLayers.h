/**
 * @file
 * @ingroup spectrometers
 * @brief simc::hms::LayerTable: the HMS scattering layers (collimator + hut), task MSC.1.
 *
 * KERNEL header. One row per physical layer (DC1 and DC2 separately), in the order the particle crosses them; the
 * enum is the row index the kernel uses (McHms owns a material::LayerStack built from this table). Rows, Fortran
 * file:line and materials: project_control/reports/msc/MSC0_catalogue.md §2.2 "HMS".
 */
#ifndef SIMC_SPECTROMETERS_HMS_KERNEL_HMSLAYERS_H
#define SIMC_SPECTROMETERS_HMS_KERNEL_HMSLAYERS_H

#include "simc/material/Layer.h"

namespace simc {
namespace hms {

/// @addtogroup spectrometers
/// @{

/// Row index of the HMS layer table.
enum HmsLayer : int {
    kLColl,                                    ///< collimator step (mc_hms_coll.f)
    kLExitWindow, kLAirExitDc1,                ///< exit window, air to DC1
    kLDc1Entr, kLDc1Cath, kLDc1GasA, kLDc1Wire, kLDc1GasB, kLDc1Exit, kLDc1ExtraCath,
    kLAirDc1Dc2,
    kLDc2Entr, kLDc2Cath, kLDc2GasA, kLDc2Wire, kLDc2GasB, kLDc2Exit, kLDc2ExtraCath,
    kLAirDc2Aer, kLAerEntr, kLAerRadiator, kLAerAir, kLAerExit,
    kLAirAerS1x, kLS1x, kLAirS1xS1y, kLS1y, kLAirS1yCer,
    kLCerEntr, kLCerGasEntrMirror, kLCerMirror,
    kLCerExitAtMirror,     ///< Fortran: the exit-foil call made at the mirror (mc_hms_hut.f:523-525); compat and the
                           ///< corrections.hms_cherenkov = false default
    kLCerGasMirrorExit,    ///< mirror -> exit gas: not scattered by the Fortran; default-mode correction (MSC.1c ii)
    kLCerExit,
    kLAirCerS2x, kLS2x, kLAirS2xS2y, kLS2y, kLAirS2yCal,
    kHmsNumLayers
};

/// @return the HMS layer table (static storage).
const material::LayerTable& LayerTable();

/// @}

}  // namespace hms
}  // namespace simc

#endif  // SIMC_SPECTROMETERS_HMS_KERNEL_HMSLAYERS_H
