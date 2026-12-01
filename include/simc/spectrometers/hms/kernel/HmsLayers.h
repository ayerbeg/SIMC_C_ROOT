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
    kLColl,  ///< `hms.collimator`: collimator, per 1/20 step inside the material (pi/mu with using_HMScoll)
    kLExitWindow,  ///< `hms.exit_window`: spectrometer exit window (0.011 in preformed Al)
    kLAirExitDc1,  ///< `hms.air_exit_dc1`: air, exit window -> DC1
    kLDc1Entr,  ///< `hms.dc1_entrance_foil`: DC1 entrance foil (1 mil Mylar)
    kLDc1Cath,  ///< `hms.dc1_cathode`: DC1 cathode plane (x6)
    kLDc1GasA,  ///< `hms.dc1_gas_a`: DC1 gas, first half-cell (x6)
    kLDc1Wire,  ///< `hms.dc1_wire`: DC1 wire plane (x6; mean thickness)
    kLDc1GasB,  ///< `hms.dc1_gas_b`: DC1 gas, second half-cell (x6)
    kLDc1Exit,  ///< `hms.dc1_exit_foil`: DC1 exit foil (1 mil Mylar)
    kLDc1ExtraCath,  ///< `hms.dc1_extra_cathode`: DC1 cathode after the aperture check
    kLAirDc1Dc2,  ///< `hms.air_dc1_dc2`: air, DC1 -> DC2 (crosses the focal plane z = 0)
    kLDc2Entr,  ///< `hms.dc2_entrance_foil`: DC2 entrance foil (1 mil Mylar)
    kLDc2Cath,  ///< `hms.dc2_cathode`: DC2 cathode plane (x6)
    kLDc2GasA,  ///< `hms.dc2_gas_a`: DC2 gas, first half-cell (x6)
    kLDc2Wire,  ///< `hms.dc2_wire`: DC2 wire plane (x6; mean thickness)
    kLDc2GasB,  ///< `hms.dc2_gas_b`: DC2 gas, second half-cell (x6; the last one after the last wire)
    kLDc2Exit,  ///< `hms.dc2_exit_foil`: DC2 exit foil (1 mil Mylar)
    kLDc2ExtraCath,  ///< `hms.dc2_extra_cathode`: DC2 cathode after the aperture check
    kLAirDc2Aer,  ///< `hms.air_dc2_aerogel`: air, DC2 -> aerogel
    kLAerEntr,  ///< `hms.aerogel_entrance_foil`: aerogel entrance foil
    kLAerRadiator,  ///< `hms.aerogel_radiator`: aerogel radiator
    kLAerAir,  ///< `hms.aerogel_air`: aerogel diffusion box (air)
    kLAerExit,  ///< `hms.aerogel_exit_foil`: aerogel exit foil
    kLAirAerS1x,  ///< `hms.air_aerogel_s1x`: air, aerogel -> S1X
    kLS1x,  ///< `hms.s1x`: hodoscope S1X
    kLAirS1xS1y,  ///< `hms.air_s1x_s1y`: air, S1X -> S1Y
    kLS1y,  ///< `hms.s1y`: hodoscope S1Y
    kLAirS1yCer,  ///< `hms.air_s1y_cherenkov`: air, S1Y -> Cherenkov
    kLCerEntr,  ///< `hms.cherenkov_entrance_foil`: Cherenkov entrance foil (40 mil Al)
    kLCerGasEntrMirror,  ///< `hms.cherenkov_gas_entrance_mirror`: Cherenkov gas, entrance -> mirror (0.5 atm Freon)
    kLCerMirror,  ///< `hms.cherenkov_mirror`: Cherenkov mirror (75 um glass + 2 cm Rotacell)
    kLCerExitAtMirror,  ///< `hms.cherenkov_exit_foil_at_mirror`: Cherenkov exit foil scattered at the mirror (Fortran; replaced by the mirror -> exit gas by default)
    kLCerGasMirrorExit,  ///< `hms.cherenkov_gas_mirror_exit`: Cherenkov gas, mirror -> exit (not scattered by the Fortran; default-mode correction MSC.1c)
    kLCerExit,  ///< `hms.cherenkov_exit_foil`: Cherenkov exit foil
    kLAirCerS2x,  ///< `hms.air_cherenkov_s2x`: air, Cherenkov -> S2X
    kLS2x,  ///< `hms.s2x`: hodoscope S2X
    kLAirS2xS2y,  ///< `hms.air_s2x_s2y`: air, S2X -> S2Y
    kLS2y,  ///< `hms.s2y`: hodoscope S2Y
    kLAirS2yCal,  ///< `hms.air_s2y_calorimeter`: air, S2Y -> back of the calorimeter (lead glass not modelled)
    kHmsNumLayers  ///< number of rows
};

/// @return the HMS layer table (static storage).
const material::LayerTable& LayerTable();

/// @}

}  // namespace hms
}  // namespace simc

#endif  // SIMC_SPECTROMETERS_HMS_KERNEL_HMSLAYERS_H
