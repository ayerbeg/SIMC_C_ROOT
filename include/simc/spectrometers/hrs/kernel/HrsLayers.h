/**
 * @file
 * @ingroup spectrometers
 * @brief simc::hrs::LayerTable: the HRS scattering layers (hut; HRS-L = HRS-R), task MSC.1.
 *
 * KERNEL header. One row per physical layer, in the order the particle crosses them; the enum is the row index the
 * kernel uses (McHrs owns a material::LayerStack built from this table). hrsl/mc_hrsl_hut.f and hrsr/mc_hrsr_hut.f
 * are identical apart from the names, so one table serves both arms. Rows, Fortran file:line and materials:
 * project_control/reports/msc/MSC0_catalogue.md §2.2 "HRS-R".
 */
#ifndef SIMC_SPECTROMETERS_HRS_KERNEL_HRSLAYERS_H
#define SIMC_SPECTROMETERS_HRS_KERNEL_HRSLAYERS_H

#include "simc/material/Layer.h"

namespace simc {
namespace hrs {

/// @addtogroup spectrometers
/// @{

/// Row index of the HRS layer table.
enum HrsLayer : int {
    kLExitWindow, kLAirExitDc1,
    kLDc1Entr, kLDc1Cath, kLDc1GasA, kLDc1Wire, kLDc1GasB, kLDc1Exit, kLDc1CloseCath,
    kLAirDc1Dc2,
    kLDc2Entr, kLDc2Cath, kLDc2GasA, kLDc2Wire, kLDc2GasB, kLDc2Exit, kLDc2CloseCath,
    kLAirDc2S1, kLS1, kLAirS1Cer,
    kLCerEntr, kLCerGasEntrMirror, kLCerMirror, kLCerGasMirrorExit, kLCerExit,
    kLAirCerS2, kLS2, kLAirS2Cal,
    kHrsNumLayers
};

/// @return the HRS layer table (static storage).
const material::LayerTable& LayerTable();

/// @}

}  // namespace hrs
}  // namespace simc

#endif  // SIMC_SPECTROMETERS_HRS_KERNEL_HRSLAYERS_H
