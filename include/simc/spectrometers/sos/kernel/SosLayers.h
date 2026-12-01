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
    kLExitWindow,  ///< `sos.exit_window`: spectrometer exit window (15 mil Kevlar + 5 mil Mylar as 20 mil, X0 53.3 cm)
    kLAirExitDc1,  ///< `sos.air_exit_dc1`: air, exit window -> DC1
    kLDc1Cath,  ///< `sos.dc1_cathode`: DC1 cathode foil (x6; 1/2 mil Mylar)
    kLDc1GasA,  ///< `sos.dc1_gas_a`: DC1 gas, first half-cell (x6)
    kLDc1Wire,  ///< `sos.dc1_wire`: DC1 wire plane (x6; 60 um field + 30 um sense W)
    kLDc1GasB,  ///< `sos.dc1_gas_b`: DC1 gas, second half-cell (x6)
    kLDc1CloseCath,  ///< `sos.dc1_closing_cathode`: DC1 closing cathode foil
    kLAirDc1Dc2,  ///< `sos.air_dc1_dc2`: air, DC1 -> DC2
    kLDc2Cath,  ///< `sos.dc2_cathode`: DC2 cathode foil (x6; 1/2 mil Mylar)
    kLDc2GasA,  ///< `sos.dc2_gas_a`: DC2 gas, first half-cell (x6)
    kLDc2Wire,  ///< `sos.dc2_wire`: DC2 wire plane (x6)
    kLDc2GasB,  ///< `sos.dc2_gas_b`: DC2 gas, second half-cell (x6; the last one after the last wire)
    kLDc2CloseCath,  ///< `sos.dc2_closing_cathode`: DC2 closing cathode foil
    kLAirDc2S1y,  ///< `sos.air_dc2_s1y`: air, DC2 -> S1Y
    kLS1y,  ///< `sos.s1y`: hodoscope S1Y
    kLAirS1yS1x,  ///< `sos.air_s1y_s1x`: air, S1Y -> S1X
    kLS1x,  ///< `sos.s1x`: hodoscope S1X
    kLAirS1xCer,  ///< `sos.air_s1x_cherenkov`: air, S1X -> Cherenkov
    kLCerEntr,  ///< `sos.cherenkov_entrance_foil`: Cherenkov entrance foil (0.5 mm Al, '+' guess)
    kLCerGasEntrMirror,  ///< `sos.cherenkov_gas_entrance_mirror`: Cherenkov gas, entrance -> mirror (Freon 12, 1 atm)
    kLCerMirror,  ///< `sos.cherenkov_mirror`: Cherenkov mirror (75 um + 2 cm Rotacell)
    kLCerGasMirrorExit,  ///< `sos.cherenkov_gas_mirror_exit`: Cherenkov gas, mirror -> exit (Freon 12)
    kLCerExit,  ///< `sos.cherenkov_exit_foil`: Cherenkov exit foil (0.5 mm Al)
    kLAirCerS2y,  ///< `sos.air_cherenkov_s2y`: air, Cherenkov -> S2Y
    kLS2y,  ///< `sos.s2y`: hodoscope S2Y
    kLAirS2yS2x,  ///< `sos.air_s2y_s2x`: air, S2Y -> S2X
    kLS2x,  ///< `sos.s2x`: hodoscope S2X
    kLAirS2xCal,  ///< `sos.air_s2x_calorimeter`: air, S2X -> back of the calorimeter (lead glass not modelled)
    kSosNumLayers  ///< number of rows
};

/// @return the SOS layer table (static storage).
const material::LayerTable& LayerTable();

/// @}

}  // namespace sos
}  // namespace simc

#endif  // SIMC_SPECTROMETERS_SOS_KERNEL_SOSLAYERS_H
