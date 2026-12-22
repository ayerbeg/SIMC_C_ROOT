/**
 * @file
 * @ingroup driver
 * @brief simc::driver::MonteCarlo: per-event transport of both arms through the spectrometers (simc.f:montecarlo).
 *
 * Per-event transport of both arms (task P7.1).
 * Fortran: simc.f:montecarlo(orig,main,recon,success) (l.1320-1862).
 *   * beam multiple scattering (target_musc with teff(1)) when mc_smear;
 *   * hadron arm first (l.1384-1655): SP quantities (Eloss, target_musc with teff(3)), the conversion to
 *     TRANSPORT coordinates (spectrometer phi, offsets, drift back to z = 0, xtar_init passed as fry to HMS/SHMS, the
 *     raster fry to SOS/HRS), the single-arm MC (ISpectrometer "hms"/"sos"/"hrsr"/"hrsl"/"shms" by hadron_arm), RECON/FP, then the
 *     recon arm quantities
 *     (physics_angles, optional most-probable energy-loss correction);
 *   * electron arm (l.1657-1856): the same with Eloss(2), Coulomb, teff(2), m2 = me2, decay off;
 *   * success = .true. only if both arms pass.
 * (Line numbers of SIMC (October 2026), as everywhere in this file.)
 * STYLE.R7: run() is beginTry() then transportArm(hadronRole()) and transportArm(electronRole()). The two Fortran
 * blocks are one sequence of steps (targetToSpectrometer, spectrometerMonteCarlo, reconstructArm); what differs
 * between the hadron and the electron is a field of ArmRole. pizeroPhotonsToCalorimeter is the one step of the
 * hadron role only (doing_pizero with a calorimeter arm).
 *
 * How the main loop calls it (simc.f:204-221): after a successful generate,
 *     bool ok = mc.run(orig, main, recon, rng);
 * with the SAME `main` and `recon` objects for every try: montecarlo writes main.arms.SP/RECON/FP and the recon arm
 * fields in place and returns early on a failed arm, so (as in SIMC) those structures keep partly stale values of
 * earlier tries; main.output.resfac is reset here (simc.f:1358) and must also be reset by the loop (simc.f:185).
 * main.output.decdist / Mh2_final are set from the hadron arm (the loop resets them per event, simc.f:181-184).
 *
 * Calorimeter arms 7/8 (P14.3): "calo"; with doing_pizero the two photons go through driver::PizeroCalorimeter.
 * Polarized-target field (using_tgt_field, P15.2b): optics::TargetField (trg_track.f), owned here: track_from_tgt on
 * the vertex before the drift to z = 0 (simc.f:1435-1442, 1703-1711) and track_to_tgt after a successful arm
 * (simc.f:1583-1597, 1787-1801, ISpectrometer::reconstructLastTrack). A calorimeter arm with the field STOPs (T17).
 *
 * Fortran behaviour reproduced (docs/translation/markdown/FORTRAN_DIFFERENCES.md):
 *   * the electron-arm resmult goes through the SAVEd local tmpfact (simc.f:1341 declaration, 1777 use): if the electron-arm MC stops
 *     before writing it (HMS before the hut), ntup%resfac gets the value of an EARLIER call; it is added before
 *     the ok check, so it also happens for failed electron arms;
 *   * the hadron-arm resmult is the argument ntup%resfac itself: left at 0 if the HMS/SOS hut is not reached;
 *   * RECON%p%z / RECON%e%z are not written when the arm Monte Carlo is off (using_*_arm_montecarlo false): the
 *     recon z keeps the previous value;
 *   * recon%e%E is not corrected for Coulomb (l.1850-1852).
 */
#ifndef SIMC_DRIVER_MONTECARLO_H
#define SIMC_DRIVER_MONTECARLO_H

#include <iosfwd>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "simc/core/Event.h"
#include "simc/core/RunSetup.h"
#include "simc/optics/TargetField.h"
#include "simc/stages/ISpectrometer.h"
#include "simc/stages/ITarget.h"
#include "simc/core/Errors.h"

namespace simc {

class IRandom;

namespace driver {


/// @addtogroup driver
/// @{

/// Diagnostics of one montecarlo call.
struct MonteCarloInfo {
    bool success{false};  ///< both arms passed.
    int fail_arm{0};                  ///< 0 none, 1 hadron arm, 2 electron arm
    bool p_called{false} /**< @copydoc e_called */, e_called{false};   ///< the arm MC was called
    std::string p_stop /**< @copydoc e_stop */, e_stop;       ///< ISpectrometer stop reason ("" = passed / not called)
};

/// @brief Transport of one event through the hadron and electron arms (beam multiple scattering, energy loss,
///        TRANSPORT conversion, single-arm Monte Carlo, reconstruction); see the file description.
///
/// Owns the arm spectrometer plug-ins and the optional target-field tracking. Holds per-run Fortran state
/// (tmpfact, spectrometer counters): not thread-safe; use one object per worker.
class MonteCarlo {
public:
    /// P7.2 (additive): an arm plug-in = ISpectrometer registry name + its JSON config.
    struct ArmChoice {
        std::string type;               ///< "" = from the Fortran arm code (DefaultArm)
        Json config = Json::object();   ///< merged over the default config of the arm code
    };
    /// The Fortran choice for an arm code (simc.f:montecarlo dispatch, core/SpectrometerId.h): HMS -> "hms",
    /// SOS -> "sos", HRS-R/L -> "hrsr"/"hrsl", SHMS -> "shms", calorimeter 7/8 -> "calo". std::invalid_argument for a
    /// code that is not a spectrometer.
    /// @param code arm code (1-5, 7, 8; core/SpectrometerId.h).
    /// @return the registry name of the arm with an empty config.
    /// @throws std::invalid_argument if @p code is not a spectrometer.
    static ArmChoice DefaultArm(int code);

    /// Creates (through Registry<ISpectrometer>) and initialises the arm spectrometers of setup.arms
    /// (e.code = electron_arm, p.code = hadron_arm). `target` provides target_musc and trip_thru_target (correct_Eloss).
    /// With using_tgt_field: computes the arm angles (simc.f:127-158) and loads the field map (trgInit).
    /// @param setup the run set-up; must outlive this object.
    /// @param target the target model; must outlive this object.
    MonteCarlo(const RunSetup& setup, ITarget& target);
    /// P7.2 (additive): the same with the arm plug-ins chosen explicitly (e.g. from the JSON "pipeline").
    /// Arms with the same type and the same (merged) config share one object (one Fortran COMMON block of counters);
    /// otherwise each arm has its own object (P7.4).
    /// @param setup the run set-up; must outlive this object.
    /// @param target the target model; must outlive this object.
    /// @param hadron plug-in of the hadron arm.
    /// @param electron plug-in of the electron arm.
    MonteCarlo(const RunSetup& setup, ITarget& target, const ArmChoice& hadron, const ArmChoice& electron);

    /// Fortran: simc.f:montecarlo(orig,main,recon,success). Returns success.
    /// @param orig the event after radiation (input).
    /// @param main per-event main record; arms.SP/RECON/FP and output fields written in place (may keep stale values).
    /// @param recon reconstructed event, written in place (may keep stale values on a failed arm).
    /// @param rng the random generator of the run.
    /// @return true if both arms passed.
    bool run(const Event& orig, MainEvent& main, Event& recon, IRandom& rng);

    /// @return diagnostics of the last run() call.
    const MonteCarloInfo& info() const { return info_; }
    /// The spectrometer used for the hadron / electron arm (the same object if both arms are the same type).
    /// @return the hadron-arm spectrometer (owned by this object).
    ISpectrometer& hadronArm() { return *pArm_; }
    /// @return the electron-arm spectrometer (owned by this object; may be the hadron-arm object).
    ISpectrometer& electronArm() { return *eArm_; }

    /// Where the Fortran write(6,*) messages go (default std::cout; nullptr = silent).
    /// @param os output stream (not owned; must outlive this object), or nullptr for silence.
    void setLog(std::ostream* os) { log_ = os; }
    /// using_tgt_field: the field tracking (nullptr otherwise) and the simc.f:127-158 log lines.
    /// @return the field tracking (owned by this object), or nullptr without using_tgt_field.
    const optics::TargetField* targetField() const { return field_.get(); }
    /// @return the log lines of the field-angle computation (simc.f:127-158).
    const std::vector<std::string>& targetFieldLog() const { return fieldLog_; }

private:
    /// @brief One arm as simc.f:montecarlo treats it (STYLE.R7). The hadron block (l.1389-1655 of SIMC (October 2026))
    /// and the electron block (l.1665-1853) are the same sequence of steps; every difference between them is a field
    /// here, set once by hadronRole() / electronRole(), and transportArm() runs the sequence for either role.
    struct ArmRole {
        // --- where the arm lives in the records
        ArmFull Event::*track;              ///< orig%p / orig%e and recon%p / recon%e
        ArmSP DoubleArm::*sp;               ///< main%SP%p, main%RECON%p / %e
        ArmFP DoubleArmFP::*fp;             ///< main%FP%p / %e
        bool MonteCarloInfo::*called;       ///< MonteCarloInfo::p_called / e_called
        std::string MonteCarloInfo::*stop;  ///< MonteCarloInfo::p_stop / e_stop
        int fail_arm;                       ///< MonteCarloInfo::fail_arm: 1 hadron, 2 electron
        const ArmSetup* spec;                ///< spec%p / spec%e
        ISpectrometer* spectrometer;        ///< the plug-in of hadron_arm / electron_arm
        int arm_code;                       ///< hadron_arm / electron_arm (target-field side, calorimeter test)
        bool mc_enabled;                    ///< using_P_arm_montecarlo / using_E_arm_montecarlo (l.1413 / 1682)
        const char* phi_warning;            ///< the phi warning (l.1418 / 1687), text as in the Fortran
        const char* spec_label;             ///< "spec%p%phi=" / "spec.e.phi=" (l.1419 / 1688; the Fortran texts differ)
        // --- the particle
        double mass;                        ///< Mh (per try for rho) / Me: track_from_tgt, trip_thru_target
        double mass2;                       ///< Mh2 / me2: m2 of the arm call (l.1471 / 1737), recon%E
        /// true for the electron: beta = 1 in target_musc (l.1671), SP delta from the energy
        /// 100*(E - Eloss - Coulomb - P0)/P0 (l.1665-1666, no using_Eloss switch), recon%E = recon%P and, after the
        /// energy-loss correction, recon%P = recon%E (l.1834, 1852-1853). false for the hadron: beta = P/E (l.1402),
        /// SP delta from the momentum sqrt(|(E - Eloss)**2 - Mh2|) when using_Eloss, else orig%p%delta (l.1389-1397),
        /// recon%E = sqrt(P**2 + Mh2), and after the correction the floor max(E, sqrt(Mh2+1e-6)) and P = sqrt(E**2 -
        /// Mh2) (l.1638, 1650-1652).
        bool ultra_relativistic;
        /// trip_thru_target arm code 3 (hadron) / 2 (electron); also the Fortran index of main%target%Eloss and
        /// main%target%teff for this arm (Eloss(3), teff(3) at l.1392, 1403; Eloss(2), teff(2) at l.1665, 1672).
        ITarget::Arm target_arm;
        bool applies_coulomb;               ///< main%target%Coulomb subtracted from the SP delta (electron only, l.1666)
        double charge;                      ///< momentum sign of the target-field tracking: sign_hadron / -1 (l.1441, 1710)
        int field_particle;                 ///< the trg_track particle flag: 1 hadron, -1 electron (l.1441, 1710)
        /// decay in flight in the arm: doing_decay for the hadron (l.1476); .false. for the electron (l.1742), except
        /// the calorimeter electron arm, which passes doing_decay in the Fortran (l.1773, D-062 G2, CompatPolicy
        /// calo_electron_no_decay).
        bool decay_allowed;
        /// track_to_tgt mass: sqrt(m2) after the arm call for the hadron (m2 is in/out, a decay changes it; l.1589),
        /// sqrt(me2) for the electron (l.1793).
        bool recon_mass_from_arm;
        /// the resolution factor (resmult) goes through the SAVEd local tmpfact and is ADDED to ntup%resfac (electron,
        /// l.1743, 1777); otherwise the arm writes ntup%resfac itself (hadron, l.1477).
        bool resmult_via_saved_local;
        bool fills_decay_ntuple;            ///< ntup%decdist and Mh2_final come from this arm (hadron)
        bool pizero_hadron;                 ///< doing_pizero: no pi0 reconstruction, RECON = SP (l.1615-1619; hadron)
        bool pizero_photons_to_calo;        ///< doing_pizero with a calorimeter arm: the two photons (l.1500-1566)
    };
    /// The per-try frame shared by both arms: beam multiple scattering and the fast-raster position.
    struct TryFrame {
        ITarget::ScatteringAngles dang_in;  ///< beam multiple scattering (l.1374-1379)
        double fry{0}, frx{0};              ///< fast raster y, x (l.1359-1365)
    };

    ISpectrometer* makeArm(int code, const ArmChoice& choice);
    void initTargetField();
    double fieldStheta(int arm, double stheta) const;

    ArmRole hadronRole(double Mh, double Mh2) const;
    ArmRole electronRole() const;
    TryFrame beginTry(const Event& orig, MainEvent& main, IRandom& rng);
    bool transportArm(const ArmRole& role, const TryFrame& frame, const Event& orig, MainEvent& main, Event& recon,
                      IRandom& rng);
    void targetToSpectrometer(const ArmRole& role, const TryFrame& frame, const ArmFull& o, MainEvent& main,
                              IRandom& rng);
    bool spectrometerMonteCarlo(const ArmRole& role, const TryFrame& frame, MainEvent& main, IRandom& rng);
    bool pizeroPhotonsToCalorimeter(const ArmRole& role, const SpecInput& in, double y_arm, MainEvent& main,
                                    IRandom& rng);
    void reconstructArm(const ArmRole& role, const MainEvent& main, ArmFull& rec, IRandom& rng);

    const RunSetup& setup_;
    ITarget& target_;
    std::map<std::string, std::unique_ptr<ISpectrometer>> specs_;   ///< owned, one per (type, config): COMMON counters
    ISpectrometer* pArm_{nullptr};   ///< the hadron arm (points into specs_)
    ISpectrometer* eArm_{nullptr};   ///< the electron arm (may be the same object as pArm_)
    MonteCarloInfo info_;
    std::unique_ptr<optics::TargetField> field_;   ///< using_tgt_field (trg_track.f COMMON blocks)
    std::vector<std::string> fieldLog_;
    double tmpfact_{0};   ///< simc.f:1341 local tmpfact (static under -fno-automatic)
    std::ostream* log_;
};

/// @}

}  // namespace driver
}  // namespace simc

#endif  // SIMC_DRIVER_MONTECARLO_H
