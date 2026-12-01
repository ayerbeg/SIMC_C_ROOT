/**
 * @file
 * @ingroup material
 * @brief Target-side scattering layers (task MSC.1): the fixed windows between the target and each spectrometer, and
 *        the cryo-cell windows/walls, as descriptor tables.
 *
 * These layers are not scattered one by one: trip_thru_target (HallCCryoTarget::trip, target.f:1-302) sums their X/X0
 * with the target material into teff, and target_musc scatters once (IMaterialModel::targetMusc). The tables carry
 * the same expressions as trip() (thickness in cm, the target.inc radiation lengths) for the material identity and the
 * per-arm totals; they do not drive the computation. Rows: MSC0_target_layers.csv.
 */
#ifndef SIMC_MATERIAL_TARGETLAYERS_H
#define SIMC_MATERIAL_TARGETLAYERS_H

#include "simc/material/Layer.h"

namespace simc {
namespace material {

/// @addtogroup material
/// @{

/// Fixed windows between the target and a spectrometer (arm "hms", "sos", "hrs", "shms"; HRS-L = HRS-R).
/// @param arm the spectrometer key.
/// @return the table (static storage); an empty table for an unknown key.
const LayerTable& TargetWindowTable(const std::string& arm);

/// The cryo-cell entrance windows (beam) and walls (scattered particles), per cell type `targ%can` (liquid targets
/// only; the wall path depends on the angle, so `calls` = 0 and thickness = the nominal wall).
/// @return the table (static storage).
const LayerTable& TargetCellTable();

/// @}

}  // namespace material
}  // namespace simc

#endif  // SIMC_MATERIAL_TARGETLAYERS_H
