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
    kLColl,  ///< `shms.collimator`: collimator, per 1/20 step inside the material (pi/mu with using_SHMScoll)
    kLExitWindow,  ///< `shms.exit_window`: spectrometer exit window (20 mil Al)
    kLNgcEntr,  ///< `shms.ngc_entrance_foil`: NGC entrance foil (2 mil Tedlar)
    kLNgcGasEntrMirror,  ///< `shms.ngc_gas_entrance_mirror`: NGC gas, entrance -> mirror (argon, 1 atm)
    kLNgcMirror,  ///< `shms.ngc_mirror`: NGC mirror (3 mm SiO2, no backing)
    kLNgcGasMirrorExit,  ///< `shms.ngc_gas_mirror_exit`: NGC gas, mirror -> exit (argon, 1 atm)
    kLNgcExit,  ///< `shms.ngc_exit_foil`: NGC exit foil (2 mil Tedlar)
    kLVacExitWindow,  ///< `shms.vacuum_exit_window`: exit window, vacuum-pipe option (dead)
    kLHeExitWindow,  ///< `shms.hebag_exit_window`: exit window, helium-bag option (dead)
    kLHeAlEntr,  ///< `shms.hebag_entrance_al`: helium-bag entrance Al (dead)
    kLHeMylarEntr,  ///< `shms.hebag_entrance_mylar`: helium-bag entrance mylar (dead)
    kLHeGas,  ///< `shms.hebag_helium`: helium bag gas (dead)
    kLHeAlExit,  ///< `shms.hebag_exit_al`: helium-bag exit Al (dead)
    kLHeMylarExit,  ///< `shms.hebag_exit_mylar`: helium-bag exit mylar (dead)
    kLAirNgcDc1,  ///< `shms.air_ngc_dc1`: air, NGC exit -> DC1
    kLDc1Entr,  ///< `shms.dc1_entrance_foil`: DC1 entrance foil (1 mil Mylar)
    kLDc1Cath,  ///< `shms.dc1_cathode`: DC1 cathode plane (x6; 1 mil Kapton)
    kLDc1GasA,  ///< `shms.dc1_gas_a`: DC1 gas, first half-cell (x6)
    kLDc1Wire,  ///< `shms.dc1_wire`: DC1 wire plane (x6; mean thickness)
    kLDc1GasB,  ///< `shms.dc1_gas_b`: DC1 gas, second half-cell (x6)
    kLDc1Exit,  ///< `shms.dc1_exit_foil`: DC1 exit foil (1 mil Mylar)
    kLDc1ExtraCath,  ///< `shms.dc1_extra_cathode`: DC1 cathode after the aperture check
    kLAirDc1Dc2,  ///< `shms.air_dc1_dc2`: air, DC1 -> DC2 (crosses the focal plane z = 0)
    kLDc2Entr,  ///< `shms.dc2_entrance_foil`: DC2 entrance foil (1 mil Mylar)
    kLDc2Cath,  ///< `shms.dc2_cathode`: DC2 cathode plane (x6; 1 mil Kapton)
    kLDc2GasA,  ///< `shms.dc2_gas_a`: DC2 gas, first half-cell (x6)
    kLDc2Wire,  ///< `shms.dc2_wire`: DC2 wire plane (x6; mean thickness)
    kLDc2GasB,  ///< `shms.dc2_gas_b`: DC2 gas, second half-cell (x6; the last one after the last wire)
    kLDc2Exit,  ///< `shms.dc2_exit_foil`: DC2 exit foil (1 mil Mylar)
    kLDc2ExtraCath,  ///< `shms.dc2_extra_cathode`: DC2 cathode after the aperture check
    kLAirDc2S1x,  ///< `shms.air_dc2_s1x`: air, DC2 -> S1X
    kLS1x,  ///< `shms.s1x`: hodoscope S1X
    kLAirS1xS1y,  ///< `shms.air_s1x_s1y`: air, S1X -> S1Y
    kLS1y,  ///< `shms.s1y`: hodoscope S1Y
    kLAirS1yHgc,  ///< `shms.air_s1y_hgc`: air, S1Y -> heavy-gas Cherenkov
    kLHgcEntr,  ///< `shms.hgc_entrance_foil`: HGC entrance foil (40 mil Al)
    kLHgcGasEntrMirror,  ///< `shms.hgc_gas_entrance_mirror`: HGC gas, entrance -> mirror ('2 atm of Freon', X0 1202.5 cm)
    kLHgcMirror,  ///< `shms.hgc_mirror`: HGC mirror (glass + Rotacell, as the HMS)
    kLHgcGasMirrorExit,  ///< `shms.hgc_gas_mirror_exit`: HGC gas, mirror -> exit
    kLHgcExit,  ///< `shms.hgc_exit_foil`: HGC exit foil (40 mil Al)
    kLAirHgcS2x,  ///< `shms.air_hgc_s2x`: air, HGC -> S2X (no aerogel detector modelled)
    kLS2x,  ///< `shms.s2x`: hodoscope S2X
    kLAirS2xS2y,  ///< `shms.air_s2x_s2y`: air, S2X -> S2Y
    kLS2y,  ///< `shms.s2y`: hodoscope S2Y
    kLAirS2yCal,  ///< `shms.air_s2y_calorimeter`: air, S2Y -> back of the calorimeter (lead glass not modelled)
    kShmsNumLayers  ///< number of rows
};

/// @return the SHMS layer table (static storage).
const material::LayerTable& LayerTable();

/// @}

}  // namespace shms
}  // namespace simc

#endif  // SIMC_SPECTROMETERS_SHMS_KERNEL_SHMSLAYERS_H
