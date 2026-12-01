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
    kLExitWindow,  ///< `hrs.exit_window`: spectrometer exit window (0.1 mm Ti)
    kLAirExitDc1,  ///< `hrs.air_exit_dc1`: air, exit window -> VDC1
    kLDc1Entr,  ///< `hrs.dc1_entrance_foil`: VDC1 entrance foil (Kapton; code 0.00018 in, comment '.18 mm')
    kLDc1Cath,  ///< `hrs.dc1_cathode`: VDC1 cathode (x6; Be/Cu as the HMS)
    kLDc1GasA,  ///< `hrs.dc1_gas_a`: VDC1 gas, first half (x6; 35/65 ethane/argon, thickness 'made up')
    kLDc1Wire,  ///< `hrs.dc1_wire`: VDC1 wire plane (x6; mean thickness)
    kLDc1GasB,  ///< `hrs.dc1_gas_b`: VDC1 gas, second half (x6)
    kLDc1Exit,  ///< `hrs.dc1_exit_foil`: VDC1 exit foil (Kapton)
    kLDc1CloseCath,  ///< `hrs.dc1_closing_cathode`: VDC1 closing cathode
    kLAirDc1Dc2,  ///< `hrs.air_dc1_dc2`: air, VDC1 -> VDC2
    kLDc2Entr,  ///< `hrs.dc2_entrance_foil`: VDC2 entrance foil (Kapton)
    kLDc2Cath,  ///< `hrs.dc2_cathode`: VDC2 cathode (x6)
    kLDc2GasA,  ///< `hrs.dc2_gas_a`: VDC2 gas, first half (x6)
    kLDc2Wire,  ///< `hrs.dc2_wire`: VDC2 wire plane (x6)
    kLDc2GasB,  ///< `hrs.dc2_gas_b`: VDC2 gas, second half (x6; the last one after the last wire)
    kLDc2Exit,  ///< `hrs.dc2_exit_foil`: VDC2 exit foil (Kapton)
    kLDc2CloseCath,  ///< `hrs.dc2_closing_cathode`: VDC2 closing cathode
    kLAirDc2S1,  ///< `hrs.air_dc2_s1`: air, VDC2 -> S1
    kLS1,  ///< `hrs.s1`: scintillator S1
    kLAirS1Cer,  ///< `hrs.air_s1_cherenkov`: air, S1 -> Cherenkov
    kLCerEntr,  ///< `hrs.cherenkov_entrance_foil`: Cherenkov entrance foil (comment: 40 mil Tedlar; X0 8.90 cm = Al)
    kLCerGasEntrMirror,  ///< `hrs.cherenkov_gas_entrance_mirror`: Cherenkov gas, entrance -> mirror (CO2, 0.5 atm)
    kLCerMirror,  ///< `hrs.cherenkov_mirror`: Cherenkov mirror (75 um + 2 cm Rotacell)
    kLCerGasMirrorExit,  ///< `hrs.cherenkov_gas_mirror_exit`: Cherenkov gas, mirror -> exit (CO2, 0.5 atm)
    kLCerExit,  ///< `hrs.cherenkov_exit_foil`: Cherenkov exit foil
    kLAirCerS2,  ///< `hrs.air_cherenkov_s2`: air, Cherenkov -> S2
    kLS2,  ///< `hrs.s2`: scintillator S2
    kLAirS2Cal,  ///< `hrs.air_s2_calorimeter`: air, S2 -> back of the calorimeter (lead glass not modelled)
    kHrsNumLayers  ///< number of rows
};

/// @return the HRS layer table (static storage).
const material::LayerTable& LayerTable();

/// @}

}  // namespace hrs
}  // namespace simc

#endif  // SIMC_SPECTROMETERS_HRS_KERNEL_HRSLAYERS_H
