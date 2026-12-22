/**
 * @file
 * @ingroup core
 * @brief The event data model: kinematics of one try (simc::Event) and everything else the try produces
 *        (simc::MainEvent).
 *
 * A try of the Monte Carlo fills three simc::Event values (the run keeps them in one simc::driver::EventState):
 *  - `vertex`: the kinematics generated at the interaction vertex (before radiation and energy loss);
 *  - `orig`:   the same event after radiation, energy loss and Coulomb corrections, i.e. what enters the spectrometers;
 *  - `recon`:  the kinematics reconstructed from the spectrometer tracks (with the energy-loss correction applied).
 * and one simc::MainEvent with the weights (simc::Weights), the target path (simc::TargetPath), the spectrometer and
 * focal-plane coordinates (simc::ArmCoordinates), the reaction-specific values (simc::ReactionExtras) and the
 * output-only values (simc::OutputExtras).
 *
 * Units are the internal units of the framework (simc::units): MeV, MeV/c, MeV^2, cm, rad; delta in %; xptar/yptar and
 * the focal-plane dx/dy are slopes (dx/dz, dy/dz). The structs are plain aggregates with zero defaults; a try
 * overwrites only what it computes, so values that a try does not rewrite keep those of the previous try (defined
 * behaviour, as in the original program). Not thread-safe: each worker of the parallel loop has its own events.
 *
 * Every field names its Fortran counterpart in its comment ("Fortran: main%weight").
 *
 * @note Origin: Fortran SIMC structures.inc (derived types event, event_main, arm, ...), field by field; event_main is
 *       regrouped by owner (simc::MainEvent). The COMMON blocks /ntuple_variables/, /pfermi/ and the per-try part of
 *       /gnrl/ (simulate.inc) are carried per event in MainEvent::output, MainEvent::fermi and MainEvent::hadronMass
 *       instead of globals.
 */
#ifndef SIMC_CORE_EVENT_H
#define SIMC_CORE_EVENT_H

#include <array>

namespace simc {

/** @addtogroup core
 *  @{ */

/**
 * @brief A 3-vector in the SIMC lab frame (used for unit direction vectors).
 *
 * Lab-frame components: z along the beam; the arm at phi = pi/2 lies at +y, the one at 3 pi/2 at -y. Unit vectors are
 * normalised.
 * @note Origin: Fortran SIMC structures.inc type Cartesian.
 */
struct Cartesian {
    double x{0};   ///< x component. Fortran: Cartesian%x.
    double y{0};   ///< y component. Fortran: Cartesian%y.
    double z{0};   ///< z component (along the beam). Fortran: Cartesian%z.
};

/**
 * @brief Full description of one particle (electron or hadron arm) of an simc::Event.
 * @note Origin: Fortran SIMC structures.inc type arm_full.
 */
struct ArmFull {
    double delta{0};   ///< (P - P_central)/P_central [%]. Fortran: arm_full%delta.
    double xptar{0};   ///< Target slope dx/dz in the spectrometer frame. Fortran: arm_full%xptar.
    double yptar{0};   ///< Target slope dy/dz in the spectrometer frame. Fortran: arm_full%yptar.
    double z{0};       ///< Vertex position along the spectrometer axis ("ytar" coordinate) [cm]. Fortran: arm_full%z.
    double theta{0};   ///< Lab polar angle [rad]. Fortran: arm_full%theta.
    double phi{0};     ///< Lab azimuthal angle [rad]. Fortran: arm_full%phi.
    double E{0};       ///< Total energy [MeV]. Fortran: arm_full%E.
    double P{0};       ///< Momentum [MeV/c]. Fortran: arm_full%P.
};

/**
 * @brief The kinematics of one event: beam, both arms, momentum transfer and the derived missing quantities.
 *
 * Used three times per try (vertex, orig, recon; see the file description). The reaction stage fills the vertex
 * event, the radiation and the event completion the orig event, the reconstruction the recon event.
 * @note Origin: Fortran SIMC structures.inc type event.
 */
struct Event {
    double Ein{0};          ///< Incident beam energy at the vertex [MeV]. Fortran: event%Ein.
    double Em{0};           ///< Missing energy [MeV] (definition per reaction family). Fortran: event%Em.
    double Pm{0};           ///< Missing momentum [MeV/c] (definition per reaction family). Fortran: event%Pm.
    double Emiss{0};        ///< Missing energy nu + M_target - E_hadron [MeV]. Fortran: event%Emiss.
    double Pmiss{0};        ///< Magnitude of the missing-momentum vector [MeV/c]. Fortran: event%Pmiss.
    double Pmx{0};          ///< Missing-momentum vector p_hadron - q, lab x [MeV/c]. Fortran: event%Pmx.
    double Pmy{0};          ///< Missing-momentum vector, lab y [MeV/c]. Fortran: event%Pmy.
    double Pmz{0};          ///< Missing-momentum vector, lab z [MeV/c]. Fortran: event%Pmz.
    double PmPar{0};        ///< Missing-momentum component parallel to q [MeV/c]. Fortran: event%PmPar.
    double PmPer{0};        ///< Missing-momentum component perpendicular to q, in plane [MeV/c]. Fortran: event%PmPer.
    double PmOop{0};        ///< Missing-momentum component out of the scattering plane [MeV/c]. Fortran: event%PmOop.
    double nu{0};           ///< Energy transfer [MeV]. Fortran: event%nu.
    double q{0};            ///< |q| [MeV/c]. Fortran: event%q.
    double Q2{0};           ///< Q^2 [MeV^2]. Fortran: event%Q2.
    double Trec{0};         ///< Recoil kinetic energy [MeV]. Fortran: event%Trec.
    double W{0};            ///< Invariant mass [MeV]. Fortran: event%W.
    double Mrec{0};         ///< Recoil mass [MeV]. Fortran: event%Mrec.
    double epsilon{0};      ///< Virtual-photon polarisation. Fortran: event%epsilon.
    double theta_pq{0};     ///< Angle between the hadron and q [rad]. Fortran: event%theta_pq.
    double theta_tarq{0};   ///< Angle between the target polarisation and q [rad]. Fortran: event%theta_tarq.
    double phi_pq{0};       ///< Azimuth of the hadron around q [rad]. Fortran: event%phi_pq.
    double phi_targ{0};     ///< Azimuth of the target polarisation [rad]. Fortran: event%phi_targ.
    /// Angle of the target polarisation in the (q, hadron) frame [rad], folded into [0, 2 pi). Fortran: event%beta.
    double beta{0};
    double phi_s{0};        ///< Sivers angle phi_pq - phi_targ [rad], folded into [0, 2 pi). Fortran: event%phi_s.
    double phi_c{0};        ///< Collins angle phi_pq + phi_targ [rad], folded into [0, 2 pi). Fortran: event%phi_c.
    double zhad{0};         ///< SIDIS hadron energy fraction z. Fortran: event%zhad.
    double pt2{0};          ///< SIDIS transverse momentum squared [MeV^2]. Fortran: event%pt2.
    double xbj{0};          ///< Bjorken x. Fortran: event%xbj.
    ArmFull e;              ///< The electron arm. Fortran: event%e.
    ArmFull p;              ///< The hadron arm. Fortran: event%p.
    Cartesian ue;           ///< Unit vector of the scattered electron in the lab. Fortran: event%ue.
    Cartesian up;           ///< Unit vector of the hadron in the lab. Fortran: event%up.
    Cartesian uq;           ///< Unit vector of the momentum transfer in the lab. Fortran: event%uq.
};

/**
 * @brief The path of a try through the target: interaction point, material traversed, energy losses, Coulomb shift.
 *
 * Also carries the resulting shifts of the beam and scattered-electron energies, which the generation-limit
 * bookkeeping subtracts.
 * @note Origin: Fortran SIMC structures.inc type event_target (main%target) and the fields Ein_shift, Ee_shift of
 *       type event_main.
 */
struct TargetPath {
    double x{0};         ///< Vertex position, lab x [cm]. Fortran: main%target%x.
    double y{0};         ///< Vertex position, lab y [cm]. Fortran: main%target%y.
    double z{0};         ///< Vertex position, lab z [cm]. Fortran: main%target%z.
    double rasterx{0};   ///< Raster offset x [cm]. Fortran: main%target%rasterx.
    double rastery{0};   ///< Raster offset y [cm]. Fortran: main%target%rastery.
    /// Material traversed [radiation lengths]: [0] beam, [1] electron, [2] hadron. Fortran: main%target%teff(1:3).
    std::array<double, 3> radiationLengths{};
    /// Energy loss [MeV]: [0] beam, [1] electron, [2] hadron. Fortran: main%target%Eloss(1:3).
    std::array<double, 3> Eloss{};
    /// Coulomb energy shift of the electron in the field of the nucleus [MeV]. Fortran: main%target%Coulomb.
    double Coulomb{0};
    /// Shift of the vertex beam energy from its run average (Coulomb + energy loss) [MeV]; used to compare generated
    /// energies with the generation limits. Fortran: main%Ein_shift.
    double Ein_shift{0};
    /// Shift of the scattered-electron energy from the run-average Coulomb correction [MeV]. Fortran: main%Ee_shift.
    double Ee_shift{0};
};

/**
 * @brief Spectrometer target coordinates of one arm (delta, slopes, ytar).
 * @note Origin: Fortran SIMC structures.inc types arm / arm2.
 */
struct ArmSP {
    double delta{0};   ///< (P - P_central)/P_central [%]. Fortran: arm%delta.
    double yptar{0};   ///< Target slope dy/dz. Fortran: arm%yptar.
    double xptar{0};   ///< Target slope dx/dz. Fortran: arm%xptar.
    double z{0};       ///< Target coordinate along the spectrometer axis ("ytar") [cm]. Fortran: arm%z.
};

/**
 * @brief Spectrometer target coordinates of both arms.
 * @note Origin: Fortran SIMC structures.inc type double_arm.
 */
struct DoubleArm {
    ArmSP e;   ///< Electron arm. Fortran: double_arm%e.
    ArmSP p;   ///< Hadron arm. Fortran: double_arm%p.
};

/**
 * @brief Focal-plane track of one arm.
 * @note Origin: Fortran SIMC structures.inc type arm_FP.
 */
struct ArmFP {
    double x{0};      ///< Focal-plane position x [cm]. Fortran: arm_FP%x.
    double dx{0};     ///< Focal-plane slope dx/dz. Fortran: arm_FP%dx.
    double y{0};      ///< Focal-plane position y [cm]. Fortran: arm_FP%y.
    double dy{0};     ///< Focal-plane slope dy/dz. Fortran: arm_FP%dy.
    double path{0};   ///< Path length through the spectrometer [cm]. Fortran: arm_FP%path.
};

/**
 * @brief Focal-plane tracks of both arms.
 * @note Origin: Fortran SIMC structures.inc type double_arm_FP.
 */
struct DoubleArmFP {
    ArmFP e;   ///< Electron arm. Fortran: double_arm_FP%e.
    ArmFP p;   ///< Hadron arm. Fortran: double_arm_FP%p.
};

/**
 * @brief The spectrometer coordinates of a try: true and reconstructed target coordinates, focal-plane tracks.
 *
 * Written by the spectrometer stage. An arm that stops early leaves the remaining fields at the values of an earlier
 * try (see simc::driver::EventState).
 * @note Origin: Fortran SIMC structures.inc type event_main, fields SP, RECON, FP.
 */
struct ArmCoordinates {
    DoubleArm SP;      ///< True target coordinates of both arms (what entered the spectrometers). Fortran: main%SP.
    DoubleArm RECON;   ///< Reconstructed target coordinates of both arms. Fortran: main%RECON.
    DoubleArmFP FP;    ///< Focal-plane tracks of both arms. Fortran: main%FP.
};

/**
 * @brief The weights of a try: event weight, its factors and the model cross sections.
 * @note Origin: Fortran SIMC structures.inc type event_main, fields weight .. sigcent.
 */
struct Weights {
    /// Event weight: cross section x jacobians x spectral-function and generation weights (normalised at the end of
    /// the run). Fortran: main%weight.
    double weight{0};
    double SF_weight{0};     ///< Spectral-function weight. Fortran: main%SF_weight.
    double gen_weight{0};    ///< Generation weight (phase-space volume factor). Fortran: main%gen_weight.
    double jacobian{0};      ///< Jacobian of the generation variables. Fortran: main%jacobian.
    /// Cross section of the try at the vertex kinematics [units of the physics model]. Fortran: main%sigcc.
    double sigcc{0};
    double sigcc_recon{0};   ///< Cross section at the reconstructed kinematics. Fortran: main%sigcc_recon.
    double sigcent{0};       ///< Cross section at the central kinematics (never assigned: 0). Fortran: main%sigcent.
};

/**
 * @brief Per-try quantities that only some reactions compute (meson production, polarised target).
 *
 * The meson reactions (pion, kaon, delta, rho, SIDIS) fill them; for the other reactions they stay 0. The copies of
 * the simc::Event angles exist for the outputs and the meson cross sections.
 * @note Origin: Fortran SIMC structures.inc type event_main, fields epsilon .. johnjac.
 */
struct ReactionExtras {
    double epsilon{0};      ///< Copy of event%epsilon (meson reactions only). Fortran: main%epsilon.
    double theta_pq{0};     ///< Copy of event%theta_pq [rad]. Fortran: main%theta_pq.
    double theta_tarq{0};   ///< Angle between the target polarisation and q [rad]. Fortran: main%theta_tarq.
    double phi_pq{0};       ///< Copy of event%phi_pq [rad]. Fortran: main%phi_pq.
    double phi_targ{0};     ///< Azimuth of the target polarisation [rad]. Fortran: main%phi_targ.
    double beta{0};         ///< Angle of the target polarisation in the (q, hadron) frame [rad]. Fortran: main%beta.
    double w{0};            ///< Meson production: invariant mass [MeV]. Fortran: main%w.
    double t{0};            ///< Meson production: Mandelstam t [MeV^2]. Fortran: main%t.
    double tmin{0};         ///< Meson production: minimum of t [MeV^2]. Fortran: main%tmin.
    double q2{0};           ///< Meson production: Q^2 [MeV^2]. Fortran: main%q2.
    double pcm{0};          ///< Meson momentum in the centre-of-mass frame [MeV/c]. Fortran: main%pcm.
    double thetacm{0};      ///< Meson polar angle in the centre-of-mass frame [rad]. Fortran: main%thetacm.
    double phicm{0};        ///< Meson azimuth in the centre-of-mass frame [rad]. Fortran: main%phicm.
    double wcm{0};          ///< Energy in the centre-of-mass frame [MeV]. Fortran: main%wcm.
    double davejac{0};      ///< Meson/SIDIS jacobian written to the ntuple. Fortran: main%davejac.
    double johnjac{0};      ///< Second (approximate) jacobian written to the ntuple. Fortran: main%johnjac.
};

/**
 * @brief Values of a try that the outputs (ntuple, histograms) read, plus a few the cross sections share.
 * @note Origin: Fortran SIMC simulate.inc type ntupvars (COMMON /ntuple_variables/ ntup, decdist, l.161-183) and
 *       the per-try Mh2_final of COMMON /gnrl/; only the fields used by the outputs.
 */
struct OutputExtras {
    double radphot{0};   ///< Total radiated photon energy [MeV]. Fortran: ntup%radphot.
    /// Which tail radiated: 0 none, 1 incoming electron, 2 scattered electron, 3 hadron, 12 forced two tails.
    /// Fortran: ntup%radarm.
    double radarm{0};
    /// Resolution factor of the reaction (reaction-specific, written as the ntuple column "resfac"). Fortran:
    /// ntup%resfac.
    double resfac{0};
    /// Model cross section in the centre-of-mass frame of the reaction (units of the model, e.g. [ub/MeV^2/rad]).
    /// Fortran: ntup%sigcm.
    double sigcm{0};
    /// Relative momentum of the recoil system [MeV/c] (reaction-specific; may keep a previous value). Fortran:
    /// ntup%krel.
    double krel{0};
    double mm{0};          ///< Missing mass on the nucleon [MeV]. Fortran: ntup%mm.
    double mmA{0};         ///< Missing mass on the nucleus [MeV]. Fortran: ntup%mmA.
    double t{0};           ///< Mandelstam t [MeV^2]. Fortran: ntup%t.
    /// Decay distance [cm] (or survival probability without decay). Fortran: decdist (COMMON /ntuple_variables/).
    double decdist{0};
    double Mh2_final{0};   ///< Hadron mass^2 after the decay [MeV^2]. Fortran: Mh2_final (COMMON /gnrl/).
    /// Pion/kaon: first model cross section (physics_pion.f:126 sig_param_2021) [ub/MeV^2/rad]. Fortran: ntup%sigcm1.
    double sigcm1{0};
    /// Pion/kaon: second model (physics_pion.f:148 MAID, W < 2 GeV only) [ub/MeV^2/rad]. Fortran: ntup%sigcm2.
    double sigcm2{0};
    /// SIDIS dilution (event.f:1525 sets 1.0; semi_dilution is dead code). Not an ntuple column. Fortran: ntup%dilu.
    double dilu{0};
    /// SIDIS with Fermi motion: x_Bjorken = Q2/(2 P.q) (semi_physics.f:250, ntuple column 55). Fortran: ntup%xfermi.
    double xfermi{0};
    /// First pi0 photon (pizero_decay.f, event.f:899-901): (E, px, py, pz) in the lab [MeV]. Fortran: ntup%gamma1.
    std::array<double, 4> gamma1{};
    std::array<double, 4> gamma2{};   ///< Second pi0 photon, as #gamma1. Fortran: ntup%gamma2.
    /// pi0 photon 1 x position at the calorimeter [cm] (simc.f:1500-1560, mc_calo only; never written with HMS/SHMS).
    /// Fortran: ntup%xcal_gamma1.
    double xcal_gamma1{0};
    double ycal_gamma1{0};   ///< pi0 photon 1 y position at the calorimeter [cm]. Fortran: ntup%ycal_gamma1.
    double xcal_gamma2{0};   ///< pi0 photon 2 x position at the calorimeter [cm]. Fortran: ntup%xcal_gamma2.
    double ycal_gamma2{0};   ///< pi0 photon 2 y position at the calorimeter [cm]. Fortran: ntup%ycal_gamma2.
    /// rho: the Breit-Wigner rho mass of the try [MeV] (generate_rho.f:79; ntuple column Mrho). Fortran: ntup%rhomass.
    double rhomass{0};
    /// rho: decay polar angle in the rho rest frame [rad] (rho_decay.f:66; ntuple column Thrho). Fortran:
    /// ntup%rhotheta.
    double rhotheta{0};
};

/**
 * @brief Fermi motion of the struck nucleon of this try.
 *
 * Read by the pion/kaon cross sections and the pion ntuple.
 * @note Origin: Fortran SIMC COMMON /pfermi/ (simulate.inc l.212-217), filled by event.f:generate (l.330-371); read by
 *       physics_pion.f:peepi, jacobians.f:transform_to_cm and results_write.f:141-149.
 */
struct FermiMomentum {
    double pfer{0};    ///< Fermi momentum [MeV/c]. Fortran: pfer (COMMON /pfermi/).
    double pferx{0};   ///< Lab x component of its unit vector. Fortran: pferx (COMMON /pfermi/).
    double pfery{0};   ///< Lab y component of its unit vector. Fortran: pfery (COMMON /pfermi/).
    double pferz{0};   ///< Lab z component of its unit vector. Fortran: pferz (COMMON /pfermi/).
    /// Energy of the struck nucleon [MeV] (its mass in the target without Fermi motion). Fortran: efer (COMMON
    /// /pfermi/).
    double efer{0};
};

/**
 * @brief Hadron mass of the try when it changes per try (rho production).
 *
 * The set-up fixes the hadron mass once for every reaction except rho production, where the Breit-Wigner rho mass of
 * the try and the decay pion change it per try. The values persist across tries.
 * @note Origin: Fortran SIMC the mutable part of COMMON /gnrl/ (simulate.inc:42, 91), set by dbase.f, generate_rho
 *       and rho_decay.
 */
struct HadronMass {
    double Mh{0};          ///< Hadron mass [MeV]. Fortran: Mh (COMMON /gnrl/).
    double Mh2{0};         ///< Hadron mass squared [MeV^2]. Fortran: Mh2 (COMMON /gnrl/).
    double Mh2_final{0};   ///< Final-state mass squared after the decay [MeV^2]. Fortran: Mh2_final (COMMON /gnrl/).
};

/**
 * @brief Everything a try produces besides the three event kinematics: weights, target path, spectrometer
 *        coordinates, reaction-specific values and the values only the outputs read.
 *
 * One object per run (simc::driver::EventState); a try overwrites only what it computes.
 * @note Origin: Fortran SIMC structures.inc type event_main (regrouped: #weights, #target, #arms, #reaction, #Trec),
 *       plus the COMMON blocks /ntuple_variables/ (#output), /pfermi/ (#fermi) and the per-try part of /gnrl/
 *       (#hadronMass).
 */
struct MainEvent {
    /// Event weight, its factors and the cross sections. Fortran: main%weight .. main%sigcent.
    Weights weights;
    /// Interaction point, material, energy losses. Fortran: main%target, main%Ein_shift, main%Ee_shift.
    TargetPath target;
    ArmCoordinates arms;      ///< Spectrometer and focal-plane coordinates. Fortran: main%SP, main%RECON, main%FP.
    ReactionExtras reaction;  ///< Meson and polarised-target quantities. Fortran: main%epsilon .. main%johnjac.
    double Trec{0};           ///< Recoil kinetic energy of the try [MeV]. Fortran: main%Trec.
    OutputExtras output;      ///< Values only the outputs read. Fortran: COMMON /ntuple_variables/ (ntup, decdist).
    FermiMomentum fermi;      ///< Fermi motion of the struck nucleon. Fortran: COMMON /pfermi/.
    /// Hadron mass of the try when it changes per try (rho production): used by the radiation (generate_rad) and the
    /// spectrometer stage (spectrometer mass, recon energy, energy loss) instead of the set-up values when
    /// #hadronMassPerTry is true. Fortran: Mh, Mh2, Mh2_final of COMMON /gnrl/.
    HadronMass hadronMass;
    /// True when #hadronMass holds the hadron mass of this try (set by the reaction; rho production only). SIMC++ only:
    /// the Fortran writes COMMON /gnrl/ directly.
    bool hadronMassPerTry{false};
};

/**
 * @brief The hadron arm that the reports and limits treat as "generated".
 *
 * That is vertex.p, except for rho production in the default (corrected) mode: there vertex.p holds the rho (with its
 * lab theta/phi in the slope fields) and the detected particle is the decay pion in orig.p.
 * @param rho_corrected True for rho production with `fortran_compat` off.
 * @param vertex The vertex event of the try.
 * @param orig The orig event of the try.
 * @return `orig.p` if @p rho_corrected, else `vertex.p` (a reference into the argument).
 * @note Origin: Fortran SIMC simc.f:259-261, 283-285, 316-317, event.f:limits_update l.22-24; FORTRAN-BUG D-057 F18
 *       (fortran_compat: vertex.p as the Fortran).
 */
inline const ArmFull& GeneratedHadronArm(bool rho_corrected, const Event& vertex, const Event& orig) {
    return rho_corrected ? orig.p : vertex.p;
}

/** @} */

}  // namespace simc

#endif  // SIMC_CORE_EVENT_H
