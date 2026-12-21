#pragma once
/**
 * @file ReconTarget.h
 * @ingroup core
 * @brief simc::ReconTarget: the four target quantities a spectrometer reconstruction returns.
 *
 * The output of every reconstruction routine of SIMC (mc_hms_recon, mc_shms_recon, mc_sos_recon, mc_hrsr_recon,
 * mc_hrsl_recon, mc_calo_recon: arguments delta_p, delta_t, delta_phi, y_tgt) in the spectrometer TRANSPORT system.
 * Returned by optics::CosyEngine::recon(), calo::mcCaloRecon() and ISpectrometer::reconstructLastTrack(), and carried
 * through the target-field iteration (optics::TargetField::trackToTgt()).
 *
 * Header-only (used by kernel libraries that do not link the core library).
 */

namespace simc {

/// @addtogroup core
/// @{

/// @brief Reconstructed target quantities of one track (Fortran recon arguments delta_p, delta_t, delta_phi, y_tgt).
struct ReconTarget {
    double delta{0};   ///< dp/p [%] (Fortran delta_p)
    double dydz{0};    ///< yptar: dy/dz at the target (Fortran delta_t)
    double dxdz{0};    ///< xptar: dx/dz at the target (Fortran delta_phi)
    double y{0};       ///< ytar [cm] (Fortran y_tgt)
};

/// @}

}  // namespace simc
