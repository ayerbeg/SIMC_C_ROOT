/**
 * @file
 * @ingroup spectrometers
 * @brief simc::hms::McHms: the Fortran-faithful HMS single-arm Monte Carlo kernel (mc_hms.f and its hut, collimator, recon).
 *
 * KERNEL header (not installed; included only by src/spectrometers/hms
 * and the L1 tests). The public plug-in is HmsSpectrometer.h (ISpectrometer "hms").
 *
 * McHms: the HMS single-arm Monte Carlo as the Fortran routines (task P6.2; split from the plug-in in P7.4), on top of
 * the shared COSY engine (P6.1). The Fortran argument list is split into McHmsInput (in) and McHmsResult (out); the
 * COMMON blocks are mirrored here (HmsCounters, track()).
 *   McHms::mcHms             Fortran: hms/mc_hms.f:mc_hms (l.1-441) + hit_dipole (l.445-492)
 *   mcHmsColl (private)      Fortran: hms/mc_hms_coll.f (l.1-147)
 *   mcHmsHut  (private)      Fortran: hms/mc_hms_hut.f  (l.1-608), with cern/lfit.f (simc::cern::lfit)
 *   recon                    Fortran: hms/mc_hms_recon.f -> optics::CosyEngine::recon(1, ...)
 *   pionCollAbsorb           Fortran: hms/pion_coll_absorb.f (l.1-95)
 * Constants: hms/apertures_hms.inc, the PARAMETERs of mc_hms.f / mc_hms_coll.f / mc_hms_hut.f (copied verbatim).
 *
 * Units and coordinates as in the Fortran: TRANSPORT (x down, y left, z downstream), cm, slopes, dp/p in %,
 * momenta MeV/c, m2 MeV^2. The ray enters at the plane z = 0 through the target centre (simc.f:montecarlo
 * l.1446-1449 drifts it there); `fry` must be what simc.f passes, i.e. xtar_init = the x at z = 0.
 *
 * State that mirrors Fortran COMMON / SAVE (one McHms object = one Fortran process):
 *   * counters()   : COMMON /spectrometer1/ (struct_hms.inc), 22 integer*4 counters hSTOP_* (HmsCounters, indexed by
 *                    the enum class StopCode, kernel/StopCounterBlock.h);
 *   * track()      : COMMON /track/ (spectrometers.inc) after the last call (where the ray stopped);
 *   * the COSY maps (transp_init on the first call, mc_hms.f:185-190; recon file on the first recon);
 *   * mc_hms_coll's static thick_temp (-fno-automatic), enerloss_new's statics (inside the owned SimcMaterial).
 * The event-level COMMON variables that project/transp use for decay (ctau, decdist, Mh2_final) are passed
 * explicitly through McHmsInput / McHmsResult (simc.f:174-177 resets decdist and Mh2_final at the start of every
 * event).
 *
 * Random numbers (same order and number as the Fortran):
 *   * 1 grnd() per ray that reaches the hut (resmult draw, mc_hms_hut.f:292), even with smearing off;
 *   * ms_flag: musc = 2 gauss1(99), musc_ext = 4 gauss1(99); wcs_flag: 2 gauss1(99) per wire plane (both drawn,
 *     one of them discarded); a success with ms=wcs=on uses 202 gauss1;
 *   * decay: grnd() in project/transp (optics::project); collimator: 1 grnd per hit step for pions
 *     (pion_coll_absorb) + musc + enerloss_new gauss1(10).
 *
 * Fortran behaviour (see the .cpp for file:line and the marker; docs/translation/markdown/FORTRAN_DIFFERENCES.md):
 *   * the calorimeter aperture test is commented out (mc_hms_hut.f:582-588): hSTOP_cal is never incremented;
 *   * the second hodoscope planes are tested with the FIRST hodoscope limits/offsets (mc_hms_hut.f:537-551);
 *   * multiple scattering in the Cherenkov exit foil is applied twice and the mirror -> exit gas is skipped
 *     (mc_hms_hut.f:523-529): FORTRAN-BUG(D-015 F7, re-classified D-093), corrected by the plug-in in the default mode
 *     (setCherenkovGasCorrection, task MSC.1c); the kernel default keeps the Fortran;
 *   * lfit ignores DC hits that are exactly 0.0 as float (see Lfit.h);
 *   * the focal-plane values are real*4 (lfit) converted back to real*8, and the recon runs on those;
 *   * FORTRAN-BUG(D-021), corrected unless fortran_compat: mc_hms_coll increments hSTOP_slit_* for every 1/20 step
 *     outside the octagon (several counts per ray, even for rays that finally pass); corrected: at most once per ray
 *     and counter. hSTOP_coll counts the rays absorbed / ranged out (both modes).
 *   * FORTRAN-BUG(D-037 F4), corrected unless fortran_compat: a particle whose energy loss in a collimator step is
 *     clamped by enerloss_new (it ranges out) stops in the collimator (hSTOP_coll); the Fortran lets it continue.
 *   * FORTRAN-BUG(D-037 F7, F9) in project/transp (CosyEngine.cpp): drift remainder after a decay; only pi/K decay.
 *   * FORTRAN-DIFF-CANDIDATE(D-037 F3, F5): collimator musc/eloss regardless of ms_flag; pion_coll_absorb parameters.
 *   * Validated bitwise (fortran_compat) against reference/functions/mc_hms_coll, mc_hms_decay, pion_coll_absorb and
 *     the replay of every recorded mc call of runs/p6f2_pi_{hms,shms}_cap (task P6.4, tests/l1/colldecay.cmake).
 */
#ifndef SIMC_SPECTROMETERS_HMS_KERNEL_MCHMS_H
#define SIMC_SPECTROMETERS_HMS_KERNEL_MCHMS_H

#include <array>
#include <iosfwd>
#include <memory>
#include <string>

#include "simc/material/Layer.h"
#include "simc/material/SimcMaterial.h"
#include "simc/spectrometers/hms/kernel/HmsLayers.h"
#include "simc/optics/CosyEngine.h"
#include "simc/spectrometers/kernel/StopCounterBlock.h"

namespace simc {
namespace hms {

/// @addtogroup spectrometers
/// @{

/// Stop codes of mc_hms: the 1-based slot of each counter in COMMON /spectrometer1/ (struct_hms.inc l.66-74), as in the
/// harness tables. The stop code of a ray is the slot of the counter incremented at the `goto 500` that ended it
/// (Success = 0: the ray passed). The counters themselves: HmsCounters (kernel/StopCounterBlock.h).
enum class StopCode : int {
    Success = 0,  ///< the ray passed (no stop).
    Trials = 1,  ///< counter of the trials.
    SlitHor = 2,  ///< stop at the SlitHor aperture.
    SlitVert = 3,  ///< stop at the SlitVert aperture.
    SlitOct = 4,  ///< stop at the SlitOct aperture.
    Q1In = 5,  ///< stop at the Q1In aperture.
    Q1Mid = 6,  ///< stop at the Q1Mid aperture.
    Q1Out = 7,  ///< stop at the Q1Out aperture.
    Q2In = 8,  ///< stop at the Q2In aperture.
    Q2Mid = 9,  ///< stop at the Q2Mid aperture.
    Q2Out = 10,  ///< stop at the Q2Out aperture.
    Q3In = 11,  ///< stop at the Q3In aperture.
    Q3Mid = 12,  ///< stop at the Q3Mid aperture.
    Q3Out = 13,  ///< stop at the Q3Out aperture.
    D1In = 14,  ///< stop at the D1In aperture.
    D1Out = 15,  ///< stop at the D1Out aperture.
    Hut = 16,  ///< counter of the rays that reach the detector hut.
    Dc1 = 17,  ///< stop at drift chamber 1.
    Dc2 = 18,  ///< stop at drift chamber 2.
    Scin = 19,  ///< stop at the scintillators.
    Cal = 20,  ///< stop at the calorimeter.
    Successes = 21,  ///< counter of the successes.
    Coll = 22,  ///< stop in the collimator.
};
/// Number of HMS stop counters.
constexpr int kNumCounters = 22;

/// Key of counter `idx` (1..22) in the summary JSON / .geni (docs/manual/markdown/reference/OUTPUT_FORMAT.md "Stop counters"):
/// trials, slit_hor, slit_vert, slit_oct, Q1_in, ..., D1_out, hut, dc1, dc2, scin, cal, successes, coll.
/// @param idx counter index (1..22).
/// @return the key (a string literal).
const char* counterName(int idx);
/// @param c a stop code (not Success).
/// @return counterName(slot(c)).
inline const char* counterName(StopCode c) { return counterName(spectrometers::slot(c)); }

/// Fortran: COMMON /spectrometer1/ hSTOP_* (integer*4 in the Fortran; long here), indexed by StopCode.
using HmsCounters = spectrometers::StopCounterBlock<StopCode, kNumCounters>;

/// Inputs of mc_hms (mc_hms.f:1-4): the in-arguments, the start values of the in/out arguments, and the COMMON
/// variables of the decay code (simulate.inc). Read only by the kernel.
struct McHmsInput {
    double p_spec{0};    ///< central momentum (MeV/c)
    double th_spec{0};   ///< central angle (rad); not used (mc_hms.f:153 xt = th_spec)
    double dpp{0};       ///< dp/p (%)
    double x{0} /**< @copydoc z */, y{0} /**< @copydoc z */, z{0};   ///< position at the z = 0 plane (cm)
    double dxdz{0} /**< @copydoc dydz */, dydz{0};   ///< slopes
    double m2{0};        ///< mass^2 (MeV^2)
    bool ms_flag{false} /**< @copydoc decay_flag */, wcs_flag{false} /**< @copydoc decay_flag */,
        decay_flag{false};  ///< multiple scattering, wire-chamber smearing, decay switches.
    double fry{0};       ///< simc.f passes xtar_init (cm)
    double pathlen{0};   ///< path length already accumulated (caller sets 0)
    bool using_HMScoll{false};  ///< use the collimator instead of the fixed slit.
    double ctau{0};        ///< c*tau (cm), COMMON (simulate.inc)
    double decdist{0};     ///< decay distance accumulator at the call (simc.f:177 sets 0 per event)
    double Mh2_final{0};   ///< Mh2_final at the call (simc.f:174 sets Mh2 per event)
};

/// Outputs of one mc_hms call: the out and in/out arguments after the call (mc_hms.f:1-4), the decay COMMON
/// variables, and what the reference tables record besides the arguments. Each field states when the kernel writes
/// it; the others hold the documented default.
struct McHmsResult {
    bool ok_spec{false};               ///< the ray passed and was reconstructed
    StopCode stop{StopCode::Success};  ///< counter incremented at the stop (Success if ok_spec)
    bool reached_hut{false};           ///< hSTOP_hut incremented (resmult written)
    bool fit_done{false};              ///< both chambers passed: x_fp..dy_fp and xfp4..dyfp4 written
    /// The arguments dpp, y, dxdz, dydz after the call: the reconstructed delta (%), ytar (cm), xptar, yptar if
    /// ok_spec; otherwise the input values (dxdz, dydz: the slopes forced through a sieve hole with use_sieve,
    /// mc_hms.f:166-167).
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
    double Mh2_final{0}; ///< COMMON Mh2_final after the call (set on decay), always written
};

/// Fortran: hms/pion_coll_absorb.f:pion_coll_absorb(ppi,thick,transmission) — returns transmission.
/// @param ppi pion momentum [MeV/c].
/// @param thick collimator thickness traversed [cm].
/// @return the transmission probability.
double pionCollAbsorb(double ppi, double thick);

/// CollTrace bookkeeping of one pion_coll_absorb call / one enerloss_new call in the collimator stepping (shared with
/// the SHMS collimator).
/// @param c the trace to update.
/// @param p momentum [MeV/c].
/// @param thick thickness [cm].
/// @param trans transmission.
/// @param u the uniform random number used.
void traceAbsorb(optics::CollTrace& c, double p, double thick, double trans, double u);
/// Record one enerloss_new call of the collimator stepping.
/// @param c the trace to update.
/// @param len step length [cm].
/// @param epart particle energy [MeV].
/// @param mpart particle mass [MeV].
/// @param eloss energy loss [MeV].
void traceEloss(optics::CollTrace& c, double len, double epart, double mpart, double eloss);

/// Fortran: hms/mc_hms.f:hit_dipole(x,y) (l.445-492): true if (x,y) is OUTSIDE the dipole aperture.
/// @param x,y position [cm].
/// @return true if outside the aperture.
bool hitDipole(double x, double y);

/// @brief The HMS single-arm Monte Carlo with the Fortran COMMON counters and SAVEd state.
///
/// Owns its material model; the COSY engine may be shared. Not thread-safe (one object per worker).
class McHms {
public:
    /// Default directory with hms/forward_cosy.dat and hms/recon_cosy.dat (the repository copies of the Fortran
    /// files, data/matrices/simc_fortran), fixed at build time.
    /// @return the directory.
    static std::string defaultMatrixDir();

    /// Creates the kernel with its own COSY engine (maps loaded on demand).
    McHms();

    /// Fortran: mc_hms(...). Updates the counters and track() as the Fortran COMMON blocks.
    /// @param in the inputs (the in-arguments and the start values of the in/out ones).
    /// @param rng the random generator.
    /// @return the outputs of the call (out arguments, decay COMMON, stop code, diagnostics).
    McHmsResult mcHms(const McHmsInput& in, IRandom& rng);
    /// Load the COSY maps now (the Fortran does it on the first call; loading earlier only moves the file reading).
    void loadMaps() {
        ensureForward();
        ensureRecon();
    }

    /// @return the stop counters.
    const HmsCounters& counters() const { return cnt_; }
    /// Reset all stop counters to 0.
    void resetCounters() { cnt_.reset(); }
    /// COMMON /track/ after the last call.
    /// @return the track.
    const optics::Track& track() const { return track_; }

    /// Share an engine (e.g. with the SHMS); by default the object owns one. Maps are loaded on demand.
    /// @param eng the engine (shared ownership).
    void setEngine(std::shared_ptr<optics::CosyEngine> eng) { eng_ = std::move(eng); }
    /// @return the COSY engine.
    optics::CosyEngine& engine() { return *eng_; }
    /// Directory of the COSY map files (default defaultMatrixDir()).
    /// @param d the directory.
    void setMatrixDir(const std::string& d) { matrixDir_ = d; }
    /// Use the sieve slit.
    /// @param b true to use the sieve.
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
    /// Optional collimator diagnostics (reset at the start of every call); nullptr = off.
    /// @param t the trace (not owned), or nullptr.
    void setCollTrace(optics::CollTrace* t) { collTrace_ = t; }
    /// COMMON /save_coll/ save_Hcollsuccess: set to 1.5 by a collimator stop (mc_hms.f), never reset or read in SIMC
    /// (D-037 F10: dead state, mirrored only for the L1 tables).
    /// @return save_Hcollsuccess.
    double saveCollSuccess() const { return saveCollSuccess_; }
    /// @param v save_Hcollsuccess.
    void setSaveCollSuccess(double v) { saveCollSuccess_ = v; }
    /// @return the material model (owned by the kernel; default SimcMaterial "simc_material").
    IMaterialModel& materialModel() { return *mat_; }
    /// Task MSC.1: replace the material model (JSON "materials": {"model"}); every hut/collimator scattering and the
    /// collimator energy loss go through it. The SIMC model is required for fortran_compat.
    /// @param m the model (owned; not null).
    void setMaterialModel(std::unique_ptr<IMaterialModel> m);
    /// Task MSC.1c (ii), D-092/D-093: true = scatter the Cherenkov mirror -> exit gas as musc_ext with hcer_radlen and
    /// the exit foil once (default mode); false (default of the kernel, and --fortran-compat) = the Fortran
    /// mc_hms_hut.f:523-529 (exit foil at the mirror and again at the exit, no gas).
    /// @param b true for the correction.
    void setCherenkovGasCorrection(bool b) { cerGasCorr_ = b; }
    /// @return the MSC.1c (ii) switch.
    bool cherenkovGasCorrection() const { return cerGasCorr_; }
    /// Task MSC.1: the scattering layers (HmsLayers.h) with their current thickness/radiation length; the hut and the
    /// collimator take every X/X0 from here.
    /// @return the layer stack (modifiable: detector-configuration overrides).
    material::LayerStack& layers() { return layers_; }
    /// @return the layer stack.
    const material::LayerStack& layers() const { return layers_; }

private:
    StopCode body(const McHmsInput& in, McHmsResult& r, optics::DecayState& d, IRandom& rng);
    bool mcHmsColl(optics::DecayState& d, double p_spec, double& pathlen, IRandom& rng);
    /// mc_hms_coll.f stop-counter flags of one ray (D-021: at most one count per kind unless perStep).
    struct CollSlitFlags {
        bool perStep{false}, h{false}, v{false}, o{false};
    };
    /// mc_hms_coll.f:83-104: is the ray outside the opening at this step (counters, thick_temp)?
    bool collStepOutside(double h_step, double v_step, CollSlitFlags& f);
    /// mc_hms_coll.f:106-128: absorption, multiple scattering and energy loss in one step of material; false = stopped.
    bool collStepMaterial(optics::DecayState& d, double p_spec, double thick, IRandom& rng);
    /// Returns Success (ok_hut) or the StopCode of the hut counter incremented (Dc1, Dc2, Scin).
    StopCode mcHmsHut(optics::DecayState& d, const McHmsInput& in, McHmsResult& r, double zinit, IRandom& rng);
    void ensureForward();
    void ensureRecon();
    StopCode stop(StopCode code) { return cnt_.stop(code); }

    std::shared_ptr<optics::CosyEngine> eng_;   ///< shared on purpose: several spectrometers may use one engine
    std::unique_ptr<IMaterialModel> mat_;   ///< task MSC.1: injected model (default SimcMaterial "simc_material")
    material::LayerStack layers_;   ///< task MSC.1: X/X0 of every layer (HmsLayers.h)
    HmsCounters cnt_;
    optics::Track track_;
    std::string matrixDir_;
    std::ostream* log_;
    bool useSieve_{false};
    optics::TransportTrace* transportTrace_{nullptr};
    optics::CollTrace* collTrace_{nullptr};
    double saveCollSuccess_{0};
    double thick_temp_{0};
    bool cerGasCorr_{false};   ///< MSC.1c (ii): HMS Cherenkov mirror -> exit as gas (default mode only)   ///< mc_hms_coll.f local thick_temp (static under -fno-automatic)
};

/// @}

}  // namespace hms
}  // namespace simc

#endif  // SIMC_SPECTROMETERS_HMS_KERNEL_MCHMS_H
