/**
 * @file
 * @ingroup spectrometers
 * @brief simc::calo::McCalo: the Fortran-faithful calorimeter arm kernel (calo/mc_calo.f, mc_calo_recon.f).
 *
 * KERNEL header (not installed; included only by
 * src/spectrometers/calo and the L1 tests). The public plug-in is CaloSpectrometer.h (ISpectrometer "calo").
 *
 * McCalo: the calorimeter "spectrometer" of SIMC (arm codes 7 = HMS side, 8 = SHMS side; NPS-like), task P14.3.
 *   McCalo::mcCalo   Fortran: calo/mc_calo.f:mc_calo (l.1-191)
 *   mcCaloRecon      Fortran: calo/mc_calo_recon.f (l.1-60) — NOT called by SIMC as built (mc_calo.f:167 commented out);
 *                    ported as a library function for its L1 table only.
 * What the routine does as built (reference/functions/calo/mc_calo/README.txt): copy the ray to COMMON /track/, ONE
 * project() by drift_to_cal (decay check only with decay_flag), stop if |ys| > 30.75 (slit_hor) else |xs| > 36.9
 * (slit_vert); otherwise x_fp = xs, y_fp = ys, dx_fp = dxdzs, dy_fp = dydzs. dpp/dxdz/dydz/y are returned UNCHANGED (no
 * reconstruction). FORTRAN-QUIRK(D-062 G7): ms_flag, wcs_flag, resmult, frx, fry, th_spec, using_tgt_field, prot_zbeam
 * and spect_side change nothing; no random numbers unless decay_flag.
 * State: COMMON /spectrometer_calo/ caloSTOP_{trials, slit_hor, slit_vert, successes} (struct_calo.inc); COMMON /track/.
 */
#ifndef SIMC_SPECTROMETERS_CALO_KERNEL_MCCALO_H
#define SIMC_SPECTROMETERS_CALO_KERNEL_MCCALO_H

#include <array>
#include <iosfwd>

#include "simc/optics/CosyEngine.h"
#include "simc/spectrometers/kernel/StopCounterBlock.h"

namespace simc {
namespace calo {

/// @addtogroup spectrometers
/// @{

/// Stop codes of mc_calo: the 1-based slot of each counter in COMMON /spectrometer_calo/ (struct_calo.inc);
/// Success = 0.
enum class StopCode : int {
    Success = 0,     ///< the ray passed (no stop).
    Trials = 1,      ///< counter of the trials.
    SlitHor = 2,     ///< stop outside the horizontal extent of the calorimeter.
    SlitVert = 3,    ///< stop outside the vertical extent of the calorimeter.
    Successes = 4    ///< counter of the successes.
};
/// Number of calorimeter stop counters.
constexpr int kNumCounters = 4;
/// "trials", "slit_hor", "slit_vert", "successes" (the .geni block 'Calo Trials' / 'Extent hor/vert' / 'Successes').
/// @param idx counter index (1..4).
/// @return the key (a string literal).
const char* counterName(int idx);
/// @param c a stop code (not Success).
/// @return counterName(slot(c)).
inline const char* counterName(StopCode c) { return counterName(spectrometers::slot(c)); }

/// Fortran: COMMON /spectrometer_calo/ counters (long here), indexed by StopCode (kernel/StopCounterBlock.h).
using CaloCounters = spectrometers::StopCounterBlock<StopCode, kNumCounters>;

/// Inputs of mc_calo (mc_calo.f:1-5): the in-arguments, the start values of the in/out arguments and the decay COMMON
/// variables. FORTRAN-QUIRK(D-062 G7): ms_flag, wcs_flag, frx, fry, th_spec, using_tgt_field, prot_zbeam and spect_side
/// change nothing; resmult is neither read nor written (not mirrored).
struct McCaloInput {
    double p_spec{0} /**< @copydoc th_spec */, th_spec{0};  ///< central momentum [MeV/c] and angle [rad].
    double dpp{0};  ///< dp/p [%].
    double x{0} /**< @copydoc z */, y{0} /**< @copydoc z */, z{0};  ///< position [cm].
    double dxdz{0} /**< @copydoc dydz */, dydz{0};  ///< slopes.
    double m2{0};                                  ///< mass squared [MeV^2]
    bool ms_flag{false} /**< @copydoc decay_flag */, wcs_flag{false} /**< @copydoc decay_flag */,
        decay_flag{false};  ///< multiple scattering, smearing, decay switches.
    double frx{0} /**< @copydoc fry */, fry{0};  ///< beam (raster) position [cm].
    double pathlen{0};   ///< path length already accumulated [cm]
    bool using_tgt_field{false};  ///< polarized-target field in use.
    double prot_zbeam{0};  ///< prot_zbeam argument of mc_calo (only in commented-out code of the Fortran).
    int spect_side{0};  ///< 7 (HMS side) or 8 (SHMS side).
    double drift_to_cal{0};  ///< drift distance from the target to the calorimeter face [cm].
    double ctau{0} /**< @copydoc Mh2_final */, decdist{0} /**< @copydoc Mh2_final */,
        Mh2_final{0};  ///< decay COMMON (simulate.inc) at the call.
};

/// Outputs of one mc_calo call. Each field states when the kernel writes it.
struct McCaloResult {
    bool ok_spec{false};               ///< the ray hit the calorimeter.
    StopCode stop{StopCode::Success};  ///< counter incremented at the stop (Success if ok_spec).
    /// The arguments dpp, y, dxdz, dydz after the call: always the input values (no reconstruction, mc_calo.f:167).
    double dpp{0};
    double y{0};      ///< @copydoc dpp
    double dxdz{0};   ///< @copydoc dpp
    double dydz{0};   ///< @copydoc dpp
    double x_fp{0} /**< @copydoc dy_fp */, dx_fp{0} /**< @copydoc dy_fp */, y_fp{0} /**< @copydoc dy_fp */,
        dy_fp{0};   ///< track at the calorimeter face; if ok_spec, else 0
    double pathlen{0};   ///< accumulated path length [cm], always written
    double m2{0};        ///< mass squared after the call (decay), always written
    double decdist{0};   ///< COMMON decdist after the call, always written
    double Mh2_final{0}; ///< COMMON Mh2_final after the call, always written
};

/// Fortran: calo/mc_calo_recon.f(delta_p,delta_t,delta_phi,y_tgt,fry,delta_y,delta_z,drift_to_cal) on COMMON /track/.
/// @param t the track at the calorimeter.
/// @param fry vertical beam position [cm].
/// @param delta_y,delta_z vertex offsets used by the reconstruction [cm].
/// @param drift_to_cal drift distance to the calorimeter [cm].
/// @return delta_p [%] (delta), delta_t (dydz), delta_phi (dxdz), y_tgt [cm] (y).
ReconTarget mcCaloRecon(const optics::Track& t, double fry, double delta_y, double delta_z, double drift_to_cal);

/// @brief The calorimeter arm (smearing and extent test) with the Fortran COMMON counters. Not thread-safe.
class McCalo {
public:
    /// Creates the kernel with zero counters.
    McCalo() = default;
    /// Fortran: mc_calo(...). Updates the counters and track() as the Fortran COMMON blocks.
    /// @param in the inputs.
    /// @param rng the random generator.
    /// @return the outputs of the call.
    McCaloResult mcCalo(const McCaloInput& in, IRandom& rng);
    /// @return the stop counters.
    const CaloCounters& counters() const { return cnt_; }
    /// @return COMMON /track/ after the last call.
    const optics::Track& track() const { return track_; }
    /// The corrections (STYLE.R3, RunSetup::corrections) of the project.f decay: decay_drift_parent_slopes (D-037 F7)
    /// and decay_pi_k_only (D-037 F9). Default: corrected.
    /// @param c the corrections.
    void setCorrections(const CompatPolicy& c) { corr_ = c; }
    /// @return the corrections.
    const CompatPolicy& corrections() const { return corr_; }

private:
    CaloCounters cnt_;
    optics::Track track_;
    CompatPolicy corr_;
};

/// @}

}  // namespace calo
}  // namespace simc

#endif  // SIMC_SPECTROMETERS_CALO_KERNEL_MCCALO_H
