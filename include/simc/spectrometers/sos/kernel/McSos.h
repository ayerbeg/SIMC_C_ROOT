/**
 * @file
 * @ingroup spectrometers
 * @brief simc::sos::McSos: the Fortran-faithful SOS single-arm Monte Carlo kernel (mc_sos.f and its hut, recon).
 *
 * KERNEL header (not installed; included only by src/spectrometers/sos
 * and the L1 tests). The public plug-in is SosSpectrometer.h (ISpectrometer "sos").
 *
 * McSos: the SOS (Hall C Short Orbit Spectrometer) single-arm Monte Carlo as the Fortran routines (task P14.1), on top
 * of the shared COSY engine. The Fortran argument list is split into McSosInput (in) and McSosResult (out); the COMMON
 * blocks are mirrored here (SosCounters, track()).
 *   McSos::mcSos             Fortran: sos/mc_sos.f:mc_sos (l.1-394)
 *   mcSosHut (private)       Fortran: sos/mc_sos_hut.f:mc_sos_hut (l.1-548), with cern/lfit.f (simc::cern::lfit)
 *   recon                    Fortran: sos/mc_sos_recon.f -> optics::CosyEngine::recon(2, ...)
 * Constants: sos/apertures_sos.inc and the PARAMETERs of mc_sos.f / mc_sos_hut.f (copied verbatim; -fdefault-real-8
 * makes every real literal real*8, so they are plain doubles here).
 * Matrix files: sos/forward_cosy.dat (transp.f:302, 10 classes, mc_sos.f:158 STOPs otherwise) and sos/recon_cosy.dat
 * (mc_sos_recon.f:73); byte copies in data/matrices/simc_fortran/sos (MD5SUMS).
 *
 * Units and coordinates as in the Fortran: TRANSPORT (x down, y left, z downstream), cm, slopes, dp/p in %,
 * momenta MeV/c, m2 MeV^2. The ray enters at the plane z = 0 through the target centre (simc.f:montecarlo
 * l.1446-1449). `fry` is what simc.f passes to mc_sos: the RASTER fry (simc.f:1349-1355: -main%target%rastery if
 * correct_raster, else 0; simc.f:1472/1738), NOT xtar_init as for HMS/SHMS.
 *
 * State that mirrors Fortran COMMON / SAVE (one McSos object = one Fortran process):
 *   * counters()   : COMMON /spectrometer2/ (struct_sos.inc), 18 integer*4 counters sSTOP_*;
 *   * track()      : COMMON /track/ (spectrometers.inc) after the last call (where the ray stopped);
 *   * the COSY maps (transp_init on the first call, mc_sos.f:155-160; recon file on the first recon).
 * The event-level COMMON variables that project/transp use for decay (ctau, decdist, Mh2_final) are passed
 * explicitly through McSosInput / McSosResult (simc.f:174-177 resets decdist and Mh2_final at the start of every
 * event).
 *
 * Random numbers (same order and number as the Fortran):
 *   * 1 grnd() per ray that reaches the hut (resmult draw, mc_sos_hut.f:251), even with smearing off;
 *   * ms_flag: musc = 2 gauss1(99), musc_ext = 4 gauss1(99); wcs_flag: 2 gauss1(99) per wire plane (both drawn,
 *     one of them discarded). A success with ms = wcs = on draws 1 grnd and 180 gauss1 (dc1 stop 66, dc2 stop 132, scin stop 176);
 *   * decay: grnd() in project/transp (optics::project, CosyEngine::transp);
 *   * the mock sieve (use_sieve, a compile-time .false. in mc_sos.f:50): 2 grnd per call.
 *
 * Fortran behaviour (see the .cpp for file:line and the marker; docs/translation/markdown/FORTRAN_DIFFERENCES.md, D-060, D-061):
 *   * the calorimeter cuts are commented out (mc_sos_hut.f:519-525, 535-539): sSTOP_cal is never incremented;
 *   * the last 7.62 cm to the new exit window are a straight line WITHOUT project (mc_sos.f:339-340): no pathlength,
 *     no decay check, zs unchanged;
 *   * the hut starts at zinit = -3.206267 cm, the exit foil is at -3.22 cm, so the first drift is negative and is
 *     clamped to 0.001 cm (mc_sos_hut.f:283-284; the code comment calls the 3.22 cm "double counted");
 *   * lfit ignores DC hits that are exactly 0.0 as float (see Lfit.h); the focal-plane values are real*4 (lfit)
 *     converted back to real*8, and the recon runs on those;
 *   * mc_sos_recon.f replaces EVERY hut value |v| <= 1e-30 by 1e-30 (HMS/SHMS: only fry), see CosyEngine::recon;
 *   * the hut is entered even if the particle decayed; x_fp..dy_fp are written only if both chambers are passed.
 */
#ifndef SIMC_SPECTROMETERS_SOS_KERNEL_MCSOS_H
#define SIMC_SPECTROMETERS_SOS_KERNEL_MCSOS_H

#include <array>
#include <iosfwd>
#include <memory>
#include <string>

#include "simc/material/Layer.h"
#include "simc/material/SimcMaterial.h"
#include "simc/spectrometers/sos/kernel/SosLayers.h"
#include "simc/optics/CosyEngine.h"
#include "simc/spectrometers/kernel/StopCounterBlock.h"

namespace simc {
namespace sos {

/// @addtogroup spectrometers
/// @{

/// Index of each counter in COMMON /spectrometer2/ (struct_sos.inc l.36-52), 1-based in declaration order.
/// The "stop code" of a ray is the index of the counter incremented at the `goto 500` that ended it (0 = success).
enum class StopCode : int {
    Success = 0,  ///< the ray passed (no stop).
    Trials = 1,  ///< counter of the trials.
    SlitHor = 2,  ///< stop at the SlitHor aperture.
    SlitVert = 3,  ///< stop at the SlitVert aperture.
    SlitOct = 4,  ///< stop at the SlitOct aperture.
    QuadIn = 5,  ///< stop at the QuadIn aperture.
    QuadMid = 6,  ///< stop at the QuadMid aperture.
    QuadOut = 7,  ///< stop at the QuadOut aperture.
    Bm01In = 8,  ///< stop at the Bm01In aperture.
    Bm01Out = 9,  ///< stop at the Bm01Out aperture.
    Bm02In = 10,  ///< stop at the Bm02In aperture.
    Bm02Out = 11,  ///< stop at the Bm02Out aperture.
    Exit = 12,  ///< stop at the spectrometer exit aperture.
    Hut = 13,  ///< counter of the rays that reach the detector hut.
    Dc1 = 14,  ///< stop at drift chamber 1.
    Dc2 = 15,  ///< stop at drift chamber 2.
    Scin = 16,  ///< stop at the scintillators.
    Cal = 17,  ///< stop at the calorimeter.
    Successes = 18,  ///< counter of the successes.
};
/// Number of SOS stop counters.
constexpr int kNumCounters = 18;

/// Key of counter `idx` (1..18) in the summary JSON / .geni: trials, slit_hor, slit_vert, slit_oct, quad_in, quad_mid,
/// quad_out, bm01_in, bm01_out, bm02_in, bm02_out, exit, hut, dc1, dc2, scin, cal, successes (the sSTOP_* names).
/// @param idx counter index (1..18).
/// @return the key (a string literal).
const char* counterName(int idx);

/// @param c a stop code (not Success).
/// @return counterName(slot(c)).
inline const char* counterName(StopCode c) { return counterName(spectrometers::slot(c)); }

/// Fortran: COMMON /spectrometer2/ sSTOP_* (integer*4 in the Fortran; long here), indexed by StopCode
/// (kernel/StopCounterBlock.h).
using SosCounters = spectrometers::StopCounterBlock<StopCode, kNumCounters>;

/// Inputs of mc_sos (mc_sos.f:1-3): the in-arguments, the start values of the in/out arguments, and the COMMON
/// variables of the decay code (simulate.inc). Read only by the kernel.
struct McSosInput {
    double p_spec{0};    ///< central momentum (MeV/c)
    double th_spec{0};   ///< central angle (rad); not used (mc_sos.f:118 xt = th_spec)
    double dpp{0};       ///< dp/p (%)
    double x{0} /**< @copydoc z */, y{0} /**< @copydoc z */, z{0};   ///< position at the z = 0 plane (cm)
    double dxdz{0} /**< @copydoc dydz */, dydz{0};   ///< slopes
    double m2{0};        ///< mass^2 (MeV^2)
    bool ms_flag{false} /**< @copydoc decay_flag */, wcs_flag{false} /**< @copydoc decay_flag */,
        decay_flag{false};  ///< multiple scattering, wire-chamber smearing, decay switches.
    double fry{0};       ///< simc.f passes the raster fry (cm), see the file header
    double pathlen{0};   ///< path length already accumulated (caller sets 0)
    double ctau{0};        ///< c*tau (cm), COMMON (simulate.inc)
    double decdist{0};     ///< decay distance accumulator at the call (simc.f:177 sets 0 per event)
    double Mh2_final{0};   ///< Mh2_final at the call (simc.f:174 sets Mh2 per event)
};

/// Outputs of one mc_sos call: the out and in/out arguments after the call (mc_sos.f:1-3), the decay COMMON variables,
/// and what the reference tables record besides the arguments. Each field states when the kernel writes it.
struct McSosResult {
    bool ok_spec{false};               ///< the ray passed and was reconstructed
    StopCode stop{StopCode::Success};  ///< counter incremented at the stop (Success if ok_spec)
    bool reached_hut{false};           ///< sSTOP_hut incremented (resmult written)
    bool fit_done{false};              ///< both chambers passed: x_fp..dy_fp and xfp4..dyfp4 written
    /// The arguments dpp, y, dxdz, dydz after the call: reconstructed delta (%), ytar (cm), xptar, yptar if ok_spec;
    /// otherwise the input values (dxdz, dydz: forced through a sieve hole with use_sieve, mc_sos.f:135-136).
    double dpp{0};
    double y{0};      ///< @copydoc dpp
    double dxdz{0};   ///< @copydoc dpp
    double dydz{0};   ///< @copydoc dpp
    double x_fp{0} /**< @copydoc dy_fp */, dx_fp{0} /**< @copydoc dy_fp */, y_fp{0} /**< @copydoc dy_fp */,
        dy_fp{0};   ///< fitted focal plane (real*4 values); if fit_done, else 0
    float xfp4{0} /**< @copydoc dyfp4 */, dxfp4{0} /**< @copydoc dyfp4 */, yfp4{0} /**< @copydoc dyfp4 */,
        dyfp4{0};   ///< the real*4 lfit results; if fit_done, else 0
    double resmult{0};   ///< DC resolution factor (1 or 2); if reached_hut, else 0
    double pathlen{0};   ///< accumulated path length (cm), always written
    double m2{0};        ///< mass^2 after the call (changed on decay), always written
    double decdist{0};   ///< COMMON decdist after the call, always written
    double Mh2_final{0}; ///< COMMON Mh2_final after the call, always written
};

/// @brief The SOS single-arm Monte Carlo with the Fortran COMMON counters and SAVEd state.
///
/// Owns its material model; the COSY engine may be shared. Not thread-safe (one object per worker).
class McSos {
public:
    /// Default directory with sos/forward_cosy.dat and sos/recon_cosy.dat (the repository copies of the Fortran
    /// files, data/matrices/simc_fortran), fixed at build time.
    /// @return the directory.
    static std::string defaultMatrixDir();

    /// Creates the kernel with its own COSY engine (maps loaded on demand).
    McSos();

    /// Fortran: mc_sos(...). Updates the counters and track() as the Fortran COMMON blocks.
    /// @param in the inputs (the in-arguments and the start values of the in/out ones).
    /// @param rng the random generator.
    /// @return the outputs of the call (out arguments, decay COMMON, stop code, diagnostics).
    McSosResult mcSos(const McSosInput& in, IRandom& rng);
    /// Load the COSY maps now (the Fortran does it on the first call; loading earlier only moves the file reading).
    void loadMaps() {
        ensureForward();
        ensureRecon();
    }

    /// @return the stop counters.
    const SosCounters& counters() const { return cnt_; }
    /// Reset all stop counters to 0.
    void resetCounters() { cnt_.reset(); }
    /// COMMON /track/ after the last call.
    /// @return the track.
    const optics::Track& track() const { return track_; }

    /// Share an engine (e.g. with the HMS); by default the object owns one. Maps are loaded on demand.
    /// @param eng the engine (shared ownership).
    void setEngine(std::shared_ptr<optics::CosyEngine> eng) { eng_ = std::move(eng); }
    /// @return the COSY engine.
    optics::CosyEngine& engine() { return *eng_; }
    /// Directory of the COSY map files (default defaultMatrixDir()).
    /// @param d the directory.
    void setMatrixDir(const std::string& d) { matrixDir_ = d; }
    /// mc_sos.f:50 'logical use_sieve /.false./' (mock sieve slit; a compile-time option in the Fortran).
    /// @param b true to use the mock sieve.
    void setUseSieve(bool b) { useSieve_ = b; }
    /// The corrections (STYLE.R3, RunSetup::corrections), kept in the (possibly shared) COSY engine: rotate_exact_raddeg,
    /// decay_pi_k_only, decay_drift_parent_slopes, and the kernel fields (collimator, HRS).
    /// Default: every correction on. Call it after setEngine().
    /// @param c the corrections.
    void setCorrections(const CompatPolicy& c) { eng_->setCorrections(c); }
    /// @return the corrections (kept in the COSY engine).
    const CompatPolicy& corrections() const { return eng_->corrections(); }
    /// Where the Fortran write(6,*) messages go (default std::cout; nullptr = silent). Also used by the
    /// owned material model and the engine.
    /// @param os the stream (not owned), or nullptr.
    void setLog(std::ostream* os);
    /// Optional diagnostics (optics/TransportTrace.h), reset at the start of every call; nullptr = off (default).
    /// @param t the trace (not owned), or nullptr.
    void setTransportTrace(optics::TransportTrace* t) { transportTrace_ = t; }
    /// @return the material model (owned by the kernel; default SimcMaterial "simc_material").
    IMaterialModel& materialModel() { return *mat_; }
    /// Task MSC.1: replace the material model (JSON "materials": {"model"}); every hut/collimator scattering and the
    /// collimator energy loss go through it. The SIMC model is required for fortran_compat.
    /// @param m the model (owned; not null).
    void setMaterialModel(std::unique_ptr<IMaterialModel> m);
    /// Task MSC.1: the scattering layers (SosLayers.h) with their current thickness/radiation length; the hut takes
    /// every X/X0 from here.
    /// @return the layer stack (modifiable: detector-configuration overrides).
    material::LayerStack& layers() { return layers_; }
    /// @return the layer stack.
    const material::LayerStack& layers() const { return layers_; }

    /// L1 hook (reference/functions/sos/hut_sos): mc_sos_hut alone. The ray is the COMMON /track/ (setTrack); `d`
    /// carries m2, p, dflag, decay_flag and the decay COMMON; `in` the flags; `r` receives resmult, pathlen (in/out:
    /// set r.pathlen before the call) and the focal-plane outputs.
    /// @param d the decay state.
    /// @param in the inputs (ms_flag, wcs_flag).
    /// @param[in,out] r the outputs.
    /// @param zinit zinit as mc_sos passes it to mc_sos_hut [cm].
    /// @param rng the random generator.
    /// @return Success (ok_hut) or the StopCode of the hut counter incremented.
    StopCode mcSosHutDirect(optics::DecayState& d, const McSosInput& in, McSosResult& r, double zinit, IRandom& rng) {
        return mcSosHut(d, in, r, zinit, rng);
    }
    /// Set COMMON /track/ (for mcSosHutDirect()).
    /// @param t the track.
    void setTrack(const optics::Track& t) { track_ = t; }

private:
    StopCode body(const McSosInput& in, McSosResult& r, optics::DecayState& d, IRandom& rng);
    /// Returns Success (ok_hut) or the StopCode of the hut counter incremented (Dc1, Dc2, Scin).
    StopCode mcSosHut(optics::DecayState& d, const McSosInput& in, McSosResult& r, double zinit, IRandom& rng);
    void ensureForward();
    void ensureRecon();
    StopCode stop(StopCode code) { return cnt_.stop(code); }

    std::shared_ptr<optics::CosyEngine> eng_;
    std::unique_ptr<IMaterialModel> mat_;   ///< task MSC.1: injected model (default SimcMaterial "simc_material")
    material::LayerStack layers_;   ///< task MSC.1: X/X0 of every layer (SosLayers.h)
    SosCounters cnt_;
    optics::Track track_;
    std::string matrixDir_;
    std::ostream* log_;
    bool useSieve_{false};
    optics::TransportTrace* transportTrace_{nullptr};
};

/// @}

}  // namespace sos
}  // namespace simc

#endif  // SIMC_SPECTROMETERS_SOS_KERNEL_MCSOS_H
