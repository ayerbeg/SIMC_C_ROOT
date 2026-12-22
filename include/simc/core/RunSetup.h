/**
 * @file
 * @ingroup core
 * @brief simc::RunSetup: every constant of a run derived once, before the event loop, from the input parameters.
 *
 * The set-up converts the raw input (simc::SimcParameters, in `.inp` units) into the internal units and derives the
 * reaction flags, the spectrometer settings, the target, the generation limits and acceptance edges, the radiative
 * set-up, the spectral function and the normalisation constants. It is filled by simc::BuildRunSetup
 * (setup/SetupBuilder.h); RunSetup::FromParameters fills only the direct conversions and copies (see there). Every
 * stage reads it (read-only) through simc::StageContext::setup.
 *
 * Since STYLE.R9 the fields are grouped by owner: flags (ReactionFlags), run (RunControl), beam (BeamSetup), arms
 * (ArmPair of ArmSetup), spectrometers (SpectrometerOptions), targ (TargetSetup), limits (LimitsSetup), rad
 * (RadSetup), reaction (ReactionSetup), hist (DiagHistAxes), plus the run options (fortran_compat, corrections,
 * tree_names, detectors). Code outside the set-up reads these groups, not `params`: `params` keeps the raw input
 * untouched and is read only by the set-up and by the input echo of the reports (.hist, summary JSON). An input
 * value used outside the set-up without conversion is copied once into its group by RunSetup::FromParameters.
 *
 * Units are the internal units after conversion: MeV, MeV/c, cm, rad, g/cm^2, delta in %. The structs mirror the
 * derived types and COMMON blocks of the original program; each field names its Fortran origin.
 * @note Origin: Fortran SIMC dbase.f:dbase_read (post-read logic), init.f:min_max_init / target_init / limits_init /
 *       radc_init / theory_init, simc.f:95-101; types from structures.inc, target.inc, simulate.inc, radc.inc,
 *       brem.inc.
 */
#ifndef SIMC_CORE_RUNSETUP_H
#define SIMC_CORE_RUNSETUP_H

#include <array>
#include <string>
#include <vector>

#include "simc/core/CompatPolicy.h"
#include "simc/core/DetectorOptions.h"
#include "simc/core/SimcParameters.h"

namespace simc {

/** @addtogroup core
 *  @{ */

/**
 * @brief Which reaction family (and target type) the run simulates.
 *
 * The family flags (doing_eep, doing_pion, doing_kaon, doing_delta, doing_semi, doing_rho, doing_phsp) come from the
 * input; the target-specific flags (hydrogen `hyd*`, deuterium `deut*`, heavier `he*`) are derived from the target A.
 * At most one family is set for a valid input.
 * @note Origin: Fortran SIMC dbase.f:dbase_read l.124-234 (the doing_* logicals).
 */
struct ReactionFlags {
    bool doing_eep{false};        ///< (e,e'p) on any target. Fortran: doing_eep
    bool doing_hyd_elast{false};  ///< Hydrogen elastic H(e,e'p). Fortran: doing_hyd_elast
    bool doing_deuterium{false};  ///< D(e,e'p). Fortran: doing_deuterium
    bool doing_heavy{false};      ///< A(e,e'p), A > 2. Fortran: doing_heavy
    bool doing_pion{false};       ///< Exclusive pion production, any target. Fortran: doing_pion
    bool doing_hydpi{false};      ///< Pion production on hydrogen. Fortran: doing_hydpi
    bool doing_deutpi{false};     ///< Pion production on deuterium. Fortran: doing_deutpi
    bool doing_hepi{false};       ///< Pion production on a heavier nucleus. Fortran: doing_hepi
    bool doing_kaon{false};       ///< Exclusive kaon production, any target. Fortran: doing_kaon
    bool doing_hydkaon{false};    ///< Kaon production on hydrogen. Fortran: doing_hydkaon
    bool doing_deutkaon{false};   ///< Kaon production on deuterium. Fortran: doing_deutkaon
    bool doing_hekaon{false};     ///< Kaon production on a heavier nucleus. Fortran: doing_hekaon
    bool doing_delta{false};      ///< Delta production, any target. Fortran: doing_delta
    bool doing_hyddelta{false};   ///< Delta production on hydrogen. Fortran: doing_hyddelta
    bool doing_deutdelta{false};  ///< Delta production on deuterium. Fortran: doing_deutdelta
    bool doing_hedelta{false};    ///< Delta production on a heavier nucleus. Fortran: doing_hedelta
    bool doing_semi{false};       ///< Semi-inclusive (SIDIS) production, any hadron. Fortran: doing_semi
    bool doing_semipi{false};     ///< SIDIS pion. Fortran: doing_semipi
    bool doing_semika{false};     ///< SIDIS kaon. Fortran: doing_semika
    bool doing_hydsemi{false};    ///< SIDIS on hydrogen. Fortran: doing_hydsemi
    bool doing_deutsemi{false};   ///< SIDIS on deuterium. Fortran: doing_deutsemi
    bool doing_hesemi{false};     ///< SIDIS on a heavier nucleus. Fortran: doing_hesemi
    bool doing_rho{false};        ///< Exclusive rho production, any target. Fortran: doing_rho
    bool doing_hydrho{false};     ///< Rho production on hydrogen. Fortran: doing_hydrho
    bool doing_deutrho{false};    ///< Rho production on deuterium. Fortran: doing_deutrho
    bool doing_herho{false};      ///< Rho production on a heavier nucleus. Fortran: doing_herho
    bool doing_phsp{false};       ///< Phase-space (acceptance) mode. Fortran: doing_phsp
    bool doing_pizero{false};     ///< Neutral-pion detection. Fortran: doing_pizero
    bool doing_hplus{false};      ///< Positive hadron. Fortran: doing_hplus
    bool do_fermi{false};         ///< Fermi motion of the struck nucleon. Fortran: do_fermi
    bool using_tgt_field{false};  ///< Polarised-target magnetic field tracking is on. Fortran: using_tgt_field
    /// A(e,e')A nuclear elastic scattering (upstream SIMC commit 4df7351, dbase.f:216-218): the raw input flag. With it
    /// doing_eep is true and none of doing_hyd_elast / doing_deuterium / doing_heavy is set.
    bool doing_nuc_elast{false};      ///< Fortran: doing_nuc_elast
};

/**
 * @brief Derives the reaction flags from the input parameters.
 * @param p The input parameters.
 * @param problems If not null, receives one message per condition where the original program stops (inconsistent
 *        family / target combinations); the flags are still returned.
 * @return The derived flags.
 * @note Origin: Fortran SIMC dbase.f l.124-234 (the STOP checks become messages in @p problems).
 */
ReactionFlags DeriveReactionFlags(const SimcParameters& p, std::vector<std::string>* problems = nullptr);

/**
 * @brief The reaction title line printed in the `.hist` report (e.g. "H(e,e'p)").
 * @param f The reaction flags.
 * @param p The input parameters (hadron species, target).
 * @return The title text.
 * @note Origin: Fortran SIMC simc.f:report l.664-790.
 */
std::string ReactionTitle(const ReactionFlags& f, const SimcParameters& p);

/**
 * @brief One axis of the diagnostic 1-D histograms (50 bins starting at min, of width bin).
 * @note Origin: Fortran SIMC histograms.inc (min, bin; nHbins = 50).
 */
struct HistAxis {
    double min{0};   ///< Lower edge of the first bin (unit of the histogrammed quantity). Fortran: H%?%min
    double bin{1};   ///< Bin width (same unit). Fortran: H%?%bin
};

/**
 * @brief Axes of the generated / generated-inside / reconstructed diagnostic histograms (all three share them).
 * @note Origin: Fortran SIMC H%gen, H%geni, H%RECON; init.f:limits_init l.515-570.
 */
struct DiagHistAxes {
    /// Axes of one arm.
    struct Arm {
        HistAxis delta;   ///< [%] Fortran: H%?%e%delta / H%?%p%delta
        HistAxis yptar;   ///< [rad] Fortran: H%?%e%yptar / H%?%p%yptar
        HistAxis xptar;   ///< [rad] Fortran: H%?%e%xptar / H%?%p%xptar
    };
    Arm e;         ///< Electron arm. Fortran: H%?%e
    Arm p;         ///< Hadron arm. Fortran: H%?%p
    HistAxis Em;   ///< [MeV] missing energy. Fortran: H%?%Em
    HistAxis Pm;   ///< [MeV/c] missing momentum. Fortran: H%?%Pm
};

// ---------------------------------------------------------------------------------------------
// Derived types (structures.inc / target.inc). Defaults = init.f:min_max_init (l.921-1193):
// every min/max pair that min_max_init touches starts at -/+1e10; everything else is zero
// (zero-initialised COMMON).
// ---------------------------------------------------------------------------------------------

constexpr double kMinMaxInit = 1.0e10;   ///< Fortran: min_max_init xmax (init.f:936-937)

/**
 * @brief A [min, max] interval (a cut, a limit or an acceptance edge), unbounded (-/+1e10) by default.
 * @note Origin: Fortran SIMC structures.inc cutstype, initialised by init.f:min_max_init.
 */
struct Cut {
    double min{-kMinMaxInit};   ///< Lower bound (unit of the quantity). Fortran: %min
    double max{kMinMaxInit};    ///< Upper bound (unit of the quantity). Fortran: %max
};

/**
 * @brief A "slop": the extra range added to a generation limit to cover resolution and radiation effects.
 * @note Origin: Fortran SIMC structures.inc slop_item (lo, hi, used).
 */
struct SlopItem {
    double lo{0};     ///< Run accumulator of the smallest value seen (0 at start). Fortran: %lo
    double hi{0};     ///< Run accumulator of the largest value seen (0 at start). Fortran: %hi
    double used{0};   ///< The slop applied. Fortran: %used
};

/**
 * @brief Average and extreme values of a target quantity (energy loss, thickness, Coulomb shift).
 * @note Origin: Fortran SIMC target.inc target_function.
 */
struct TargetFunction {
    double ave{0};   ///< Average over the target (unit of the quantity). Fortran: %ave
    double min{0};   ///< Minimum over the target. Fortran: %min
    double max{0};   ///< Maximum over the target. Fortran: %max
};

/// Fortran: target.inc type target_info (COMMON /target_info/ targ), after the dbase.f conversions.
struct TargetInfo {
    double A{0};                        ///< [nucleons] Fortran: targ%A
    double Z{0};                        ///< [charge] Fortran: targ%Z
    double N{0};                        ///< dbase.f:250 N = A - Z. Fortran: targ%N
    double mass_amu{0};                 ///< [amu] input. Fortran: targ%mass_amu
    double M{0};                        ///< [MeV] dbase.f:251 (+ forced Mp/Md l.256-266). Fortran: targ%M
    double mrec_amu{0};                 ///< [amu] input. Fortran: targ%mrec_amu
    double Mrec{0};                     ///< [MeV] dbase.f:252 (+ l.256-272, 410-412, 437-439, 445-450). Fortran: targ%Mrec
    double rho{0};                      ///< [g/cm^3] Fortran: targ%rho
    double thick{0};                    ///< [g/cm^2] dbase.f:452 thick/1000. Fortran: targ%thick
    double angle{0};                    ///< [rad] dbase.f:454 (forced 0 for liquid, l.458-461). Fortran: targ%angle
    double abundancy{0};                ///< [%] Fortran: targ%abundancy
    double length{0};                   ///< [cm] dbase.f:453 thick/rho. Fortran: targ%length
    double zoffset{0};                  ///< [cm] Fortran: targ%zoffset
    double xoffset{0};                  ///< [cm] Fortran: targ%xoffset
    double yoffset{0};                  ///< [cm] Fortran: targ%yoffset
    double X0{0};                       ///< [g/cm^2] init.f:target_init l.33-42. Fortran: targ%X0
    double X0_cm{0};                    ///< [cm] init.f:43. Fortran: targ%X0_cm
    double L1{0};                       ///< init.f:19-24. Fortran: targ%L1
    double L2{0};                       ///< init.f:19-24. Fortran: targ%L2
    double fr1{0};                      ///< [cm] raster. Fortran: targ%fr1
    double fr2{0};                      ///< [cm] raster. Fortran: targ%fr2
    int fr_pattern{0};                  ///< Raster pattern: 1 bedpost, 2 circle, 3 flat square. Fortran: targ%fr_pattern
    int can{0};                         ///< Target can: 1 beer can, 2 pudding can, 3 cryo17. Fortran: targ%can
    /// [MeV] energy loss: 1 beam, 2 e', 3 hadron. ave: target_init (hook), min/max: extreme_trip_thru_target (hook);
    /// zeroed if !using_Eloss. Fortran: targ%Eloss(1:3)
    std::array<TargetFunction, 3> Eloss{};
    /// Material traversed [radiation lengths]: 1 beam, 2 e', 3 hadron; same origin as Eloss (never zeroed).
    /// Fortran: targ%teff(1:3).
    std::array<TargetFunction, 3> radiationLengths{};
    TargetFunction Coulomb;             ///< [MeV] init.f:target_init l.62-82. Fortran: targ%Coulomb
    double Coulomb_constant{0};         ///< [MeV] init.f:75/79. Fortran: targ%Coulomb_constant
    /// [rad] extreme_target_musc (hook); zeroed if !mc_smear (init.f:254-258). Fortran: targ%musc_max(1:3)
    std::array<double, 3> musc_max{};
    double musc_nsig_max{0};            ///< extreme_target_musc (hook). Fortran: targ%musc_nsig_max
    double Mtar_struck{0};              ///< [MeV] dbase.f:277-450. Fortran: targ%Mtar_struck
    double Mrec_struck{0};              ///< [MeV] dbase.f:277-450. Fortran: targ%Mrec_struck
};

/**
 * @brief The target of the run (STYLE.R9 group): the target_info of the Fortran plus the target-owned switches, the
 *        polarised-target field and the target input as given.
 *
 * The TargetInfo part is filled by simc::BuildRunSetup; Bangle and Bphi too; the other fields are copied by
 * RunSetup::FromParameters (using_Coulomb and correct_Eloss are then adjusted by BuildRunSetup, dbase.f:542-547).
 */
struct TargetSetup : TargetInfo {
    double Bangle{0};                   ///< [rad] polarised-target field angle, dbase.f:455. Fortran: targ_Bangle
    double Bphi{0};                     ///< [rad] polarised-target field azimuth, dbase.f:456. Fortran: targ_Bphi
    double pol{0};                      ///< Target polarisation (input). Fortran: targ_pol
    bool using_Eloss{false};            ///< Energy loss in the target is simulated (input). Fortran: using_Eloss
    bool correct_Eloss{false};          ///< dbase.f:542-545 forced .false. if !using_Eloss. Fortran: correct_Eloss
    bool using_Coulomb{false};          ///< dbase.f:547 forced .false. for nint(Z)=1. Fortran: using_Coulomb
    std::string field_file;             ///< Field map of the polarised target (input). Fortran: tgt_field_file
    /// The target as given in the input (.inp units: mg/cm^2, deg), for target models that make the dbase.f
    /// conversions themselves (material::HallCCryoTarget). Fortran: targ (before dbase.f:451-468)
    SimcParameters::Target input;
};

/// Fortran: structures.inc spectrometer offsets (after dbase.f:472-475 xptar/yptar mrad -> rad).
struct SpecOffset {
    double x{0};       ///< [cm] Fortran: spec%?%offset%x
    double y{0};       ///< [cm] Fortran: spec%?%offset%y
    double z{0};       ///< [cm] Fortran: spec%?%offset%z
    double xptar{0};   ///< [rad] (the .hist prints it under 'mr' without *1000). Fortran: spec%?%offset%xptar
    double yptar{0};   ///< [rad] (the .hist prints it under 'mr' without *1000). Fortran: spec%?%offset%yptar
};

/**
 * @brief One spectrometer arm: its code, central settings and Monte Carlo switch (STYLE.R9 group; was ArmSetup).
 *
 * code, P, theta, cos_th and sin_th are filled by RunSetup::FromParameters; phi, offset and using_montecarlo by
 * simc::BuildRunSetup.
 * @note Origin: Fortran SIMC structures.inc spec%e / spec%p (after dbase.f:238-262), dbase.f:533-534.
 */
struct ArmSetup {
    int code{0};                    ///< simc::SpectrometerId code of the arm. Fortran: electron_arm / hadron_arm
    double P{0};                    ///< [MeV/c] central momentum. Fortran: spec%?%P
    double theta{0};                ///< [rad] dbase.f:239/242 abs(theta)/degrad. Fortran: spec%?%theta
    double cos_th{0};               ///< cos(theta). Fortran: spec%?%cos_th
    double sin_th{0};               ///< sin(theta). Fortran: spec%?%sin_th
    double phi{0};                  ///< [rad] dbase.f:247-262: 3pi/2 (beam-right arms) or pi/2. Fortran: spec%?%phi
    SpecOffset offset;              ///< Mispointing offsets of the arm. Fortran: spec%?%offset
    bool using_montecarlo{false};   ///< The arm Monte Carlo runs (dbase.f:533-534). Fortran: using_E_arm_montecarlo /
                                    ///< using_P_arm_montecarlo
};

/// The two arms: e = electron arm, p = hadron arm. Fortran: spec (spec%e, spec%p).
struct ArmPair {
    ArmSetup e;   ///< Electron arm. Fortran: spec%e, electron_arm
    ArmSetup p;   ///< Hadron arm. Fortran: spec%p, hadron_arm
};

/// Options of the spectrometer Monte Carlos shared by the arms (STYLE.R9 group).
struct SpectrometerOptions {
    bool mc_smear{false};         ///< Multiple scattering and detector smearing are simulated. Fortran: mc_smear
    bool using_HMScoll{false};    ///< Pions/muons stepped through the HMS collimator. Fortran: using_HMScoll
    bool using_SHMScoll{false};   ///< Pions/muons stepped through the SHMS collimator. Fortran: using_SHMScoll
    double drift_to_cal{0};       ///< [cm] target to calorimeter face (arm codes 7/8). Fortran: drift_to_cal
};

/// Fortran: arm cuts in double_arm_cuts (SPedge%e / SPedge%p): delta [%], yptar/xptar [rad], z.
struct ArmCuts {
    Cut delta;   ///< [%] Fortran: SPedge%?%delta
    Cut yptar;   ///< [rad] Fortran: SPedge%?%yptar
    Cut xptar;   ///< [rad] Fortran: SPedge%?%xptar
    Cut z;       ///< [cm] Fortran: SPedge%?%z
};

/// Fortran: edge_arm (E, yptar, xptar).
struct EdgeArm {
    Cut E;       ///< [MeV] energy. Fortran: %E
    Cut yptar;   ///< [rad] Fortran: %yptar
    Cut xptar;   ///< [rad] Fortran: %xptar
};

/// Fortran: edge_true (edge, VERTEXedge).
struct EdgeTrue {
    EdgeArm e;         ///< Electron arm. Fortran: %e
    EdgeArm p;         ///< Hadron arm. Fortran: %p
    Cut Em;            ///< [MeV] missing energy. Fortran: %Em
    Cut Pm;            ///< [MeV/c] missing momentum. Fortran: %Pm
    Cut Mrec;          ///< [MeV] recoil mass. Fortran: %Mrec
    Cut Trec;          ///< [MeV] recoil kinetic energy. Fortran: %Trec
    Cut Trec_struck;   ///< [MeV] kinetic energy of the struck nucleon. Fortran: %Trec_struck
};

/// Fortran: arm_limits (gen%e / gen%p).
struct GenArm {
    Cut delta;   ///< [%] Fortran: gen%?%delta
    Cut yptar;   ///< [rad] Fortran: gen%?%yptar
    Cut xptar;   ///< [rad] Fortran: gen%?%xptar
    Cut E;       ///< [MeV] Fortran: gen%?%E
};

/// Fortran: gen_limits (gen).
struct GenLimits {
    GenArm e;          ///< Electron arm. Fortran: gen%e
    GenArm p;          ///< Hadron arm. Fortran: gen%p
    Cut sumEgen;       ///< [MeV] sum of the generated energies. Fortran: gen%sumEgen
    Cut Trec;          ///< [MeV] recoil kinetic energy. Fortran: gen%Trec
    double xwid{0};    ///< [cm] beam width in x (input). Fortran: gen%xwid
    double ywid{0};    ///< [cm] beam width in y (input). Fortran: gen%ywid
};

/// Fortran: sloptype (slop%total, slop%MC).
struct Slops {
    /// Slops of the missing energy [MeV] and missing momentum [MeV/c].
    struct Total {
        SlopItem Em;   ///< [MeV] missing-energy slop. Fortran: slop%total%Em
        SlopItem Pm;   ///< [MeV/c] missing-momentum slop. Fortran: slop%total%Pm
    } total;               ///< Slops on the missing quantities. Fortran: slop%total
    /// Slops of one arm.
    struct Arm {
        SlopItem delta;   ///< [%] Fortran: slop%MC%?%delta
        SlopItem yptar;   ///< [rad] Fortran: slop%MC%?%yptar
        SlopItem xptar;   ///< [rad] Fortran: slop%MC%?%xptar
    };
    /// Monte Carlo (resolution) slops of the two arms.
    struct MC {
        Arm e;   ///< Electron arm. Fortran: slop%MC%e
        Arm p;   ///< Hadron arm. Fortran: slop%MC%p
    } MC;           ///< Monte Carlo (resolution) slops per arm. Fortran: slop%MC
};

/// The acceptance edges of both arms. Fortran: type double_arm_cuts (SPedge).
struct DoubleArmCuts {
    ArmCuts e;   ///< Electron arm. Fortran: SPedge%e
    ArmCuts p;   ///< Hadron arm. Fortran: SPedge%p
};

/// Cuts on the missing quantities. Fortran: cuts (cuts%Em, cuts%Pm).
struct MissingCuts {
    Cut Em;   ///< [MeV] dbase.f:536-540 (+-1e6 for pion/kaon/delta or Em.min=Em.max). Fortran: cuts%Em
    Cut Pm;   ///< [MeV/c] Fortran: cuts%Pm
};

/**
 * @brief Generation limits, acceptance edges, cuts and slops (STYLE.R9 group).
 *
 * Set by simc::BuildRunSetup, except hard_cuts (input copy, RunSetup::FromParameters).
 * @note Origin: Fortran SIMC dbase.f:479-490, 521-540; init.f:limits_init (l.98-512), min_max_init.
 */
struct LimitsSetup {
    /// Acceptance edges of the spectrometer target coordinates (pass_cuts): dbase.f:479-490, then + slop%MC
    /// (init.f:209-220). Fortran: SPedge (type double_arm_cuts).
    DoubleArmCuts acceptanceEdges;
    MissingCuts cuts;             ///< Missing-energy / missing-momentum cuts. Fortran: cuts
    EdgeTrue edge;                ///< Limits of the reconstructed quantities, init.f:limits_init. Fortran: edge
    EdgeTrue VERTEXedge;          ///< Limits of the vertex quantities, init.f:limits_init. Fortran: VERTEXedge
    GenLimits gen;                ///< init.f:limits_init (+ dbase.f:524-531 /1000 of the +-1e10 defaults). Fortran: gen
    Slops slop;                   ///< init.f:limits_init. Fortran: slop
    bool hard_cuts{false};        ///< Events that fail pass_cuts are rejected (input). Fortran: hard_cuts
};

/// Fortran: theory_init (init.f:828-920) — spectral-function table for D(e,e'p) / A(e,e'p).
struct TheoryData {
    /// Missing-momentum axis of one distribution (structures.inc axis).
    struct PmAxis {
        double min{0};   ///< [MeV/c] lower edge. Fortran: Pm_theory(m)%min
        double max{0};   ///< [MeV/c] upper edge. Fortran: Pm_theory(m)%max
        double bin{0};   ///< [MeV/c] bin width. Fortran: Pm_theory(m)%bin
        int n{0};        ///< Number of bins. Fortran: Pm_theory(m)%n
    };
    std::string file;                          ///< h2.theory, c12.theory, ... Fortran: theory_file
    bool loaded{false};                        ///< True when the file was read (SIMC++ only).
    int nrhoPm{0};                             ///< Number of momentum distributions (shells). Fortran: nrhoPm
    double E_Fermi{0};                         ///< [MeV] Fermi energy of the nucleus (file). Fortran: E_Fermi
    std::vector<double> nprot;                 ///< Protons per shell m (0-based). Fortran: nprot_theory(m)
    std::vector<double> Em;                    ///< [MeV] binding energy per shell. Fortran: Em_theory(m)
    std::vector<double> Emsig;                 ///< [MeV] width per shell. Fortran: Emsig_theory(m)
    std::vector<double> bs_norm;               ///< Normalisation per shell. Fortran: bs_norm_theory(m)
    std::vector<double> Em_int;                ///< Em integral per shell. Fortran: Em_int_theory(m)
    std::vector<PmAxis> Pm;                    ///< Missing-momentum axis per shell. Fortran: Pm_theory(m)
    std::vector<std::vector<double>> theory;   ///< theory(m, n) (0-based both). Fortran: theory
};

/// The spectral function of D(e,e'p) / A(e,e'p) (task P8.1): which kind and which file, as chosen at start-up
/// (dbase.f:555-558 theory_init, dbase.f:592-621 sf_lookup_init), possibly named explicitly in the JSON
/// (pipeline.reaction.spectral_function, SetupOptions::sf_file).
struct SpectralFunctionChoice {
    /// "theory" (init.f:theory_init), "benhar" (sf_lookup_init), "" = none (H, phsp, ...). Fortran: use_benhar_sf
    std::string type;
    std::string file;            ///< File (in RunSetup::data_dir). Fortran: theory_file / tmpfile (dbase.f:613)
    bool fallback{false};        ///< D-033 F1: the Fortran default file for an A without its own file (C-12)
    bool explicit_file{false};   ///< The file was named in the input (no fallback warning; SIMC++ only)
    bool proton{true};           ///< Benhar: proton column SFp (Mtar_struck = Mp) or neutron SFn (dbase.f:610-620)
};

/// Fortran: dbase.f:571-596 momentum distribution (pval, mprob, nump) for deut/he pion/kaon/semi.
struct MomentumDistribution {
    std::string file;            ///< File name of the distribution (in RunSetup::data_dir).
    std::vector<double> pval;    ///< [MeV/c] momentum points. Fortran: pval(1:nump)
    std::vector<double> mprob;   ///< Integral of p^2 f(p) dp, normalised to mprob(nump). Fortran: mprob(1:nump)
};

/**
 * @brief The radiative corrections (STYLE.R9 group): switches, input values and constants fixed before the event
 *        loop (was RadSetup + the radiative part of RunSwitches).
 *
 * one_tail, intcor_mode, use_expon, use_offshell_rad, Egamma_gen_max and dE_edge_test are copied by
 * RunSetup::FromParameters; the rest is set by simc::BuildRunSetup.
 * @note Origin: Fortran SIMC radc.inc / brem.inc quantities set by dbase.f:228, 494-525 and init.f:radc_init,
 *       limits_init (the per-event ones live in the radiator).
 */
struct RadSetup {
    bool using_rad{false};              ///< Radiative corrections are on (input). Fortran: using_rad
    int rad_flag{0};                    ///< dbase.f:228 forced 0 by doing_phsp. Fortran: rad_flag
    int extrad_flag{0};                 ///< init.f:radc_init l.619-627 default 3 (rad_flag 0) or 1 (1..3). Fortran: extrad_flag
    std::array<bool, 3> doing_tail{};   ///< dbase.f:500-519. Fortran: doing_tail(1:3)
    bool hardwired_rad{false};          ///< dbase.f:521-525 Egamma_gen_max > 0.01. Fortran: hardwired_rad
    int one_tail{0};                    ///< Tail selection (input; doing_tail derives from it). Fortran: one_tail
    int intcor_mode{0};                 ///< Internal-correction mode (input). Fortran: intcor_mode
    int use_expon{0};                   ///< Exponentiation switch (input, tested == 0/1). Fortran: use_expon
    bool use_offshell_rad{false};       ///< Off-shell radiation (input). Fortran: use_offshell_rad
    double Egamma_gen_max{0};           ///< [MeV] generated photon energy limit (input). Fortran: Egamma_gen_max
    double dE_edge_test{0};             ///< [MeV] edge test of the radiative weight (input). Fortran: dE_edge_test
    bool produce_output{false};         ///< = debug(1), radc_init (init.f:634-645). Fortran: produce_output (brem.inc)
    bool exponentiate{false};           ///< use_expon == 1, radc_init. Fortran: exponentiate (brem.inc)
    bool include_hard{true};            ///< Hard-photon correction in the weight (always true). Fortran: include_hard
    bool calculate_spence{true};        ///< Spence function in the weight (always true). Fortran: calculate_spence
    double etatzai{0};                  ///< init.f:630 (12+(Z+1)/(Z*L1+L2))/9. Fortran: etatzai
    double Egamma_tot_max{0};           ///< [MeV] init.f:limits_init l.408-418. Fortran: Egamma_tot_max
    double Egamma1_max{0};              ///< [MeV] init.f:419 (0 if tail 1 off). Fortran: Egamma1_max
    double Egamma2_max{0};              ///< [MeV] init.f:420 (0 if tail 2 off). Fortran: Egamma2_max
    double Egamma3_max{0};              ///< [MeV] init.f:421 (0 if tail 3 off). Fortran: Egamma3_max
};

/// The reaction families as given in the input, before doing_phsp clears them (dbase.f:227-234; ReactionFlags holds
/// the flags after it). Copied by RunSetup::FromParameters.
struct RequestedReaction {
    bool doing_pion{false};       ///< Fortran: doing_pion (input)
    bool doing_kaon{false};       ///< Fortran: doing_kaon (input)
    bool doing_delta{false};      ///< Fortran: doing_delta (input)
    bool doing_rho{false};        ///< Fortran: doing_rho (input)
    bool doing_semi{false};       ///< Fortran: doing_semi (input)
};

/// SIDIS inputs that the Fortran reads but semi_physics.f does not use (D-051 F5); kept for the start-up notes and
/// the peepiX configuration. Copied by RunSetup::FromParameters.
struct SidisInputs {
    double pt_b_param{0};      ///< [GeV^-2] Fortran: pt_b_param
    int sigc_flag{0};          ///< Fortran: sigc_flag
    int sigc_nbin{0};          ///< Fortran: sigc_nbin
    double sigc_kin_min{0};    ///< [z or pt2 GeV^2] Fortran: sigc_kin_min
    double sigc_kin_max{0};    ///< [z or pt2 GeV^2] Fortran: sigc_kin_max
    double sigc_kin_ind{0};    ///< [pt2 GeV^2 or z] Fortran: sigc_kin_ind
};

/**
 * @brief The reaction (STYLE.R9 group): the produced hadron, the final-state choices, the hadron decay and the
 *        nuclear inputs (spectral function, momentum distribution) of the reactions.
 *
 * Mh, Mh2, Mh2_final, sign_hadron, theory, sf and pdist are set by simc::BuildRunSetup; the input copies by
 * RunSetup::FromParameters. The reaction family itself is RunSetup::flags.
 * @note Origin: Fortran SIMC dbase.f:136-450 (Mh, sign_hadron), 555-621 (theory_init, sf_lookup_init), 571-596.
 */
struct ReactionSetup {
    double Mh{0};                       ///< [MeV] hadron mass, dbase.f:136-219. Fortran: Mh
    double Mh2{0};                      ///< [MeV^2] Mh*Mh, dbase.f:221. Fortran: Mh2
    double Mh2_final{0};                ///< [MeV^2] dbase.f:222. Fortran: Mh2_final
    double sign_hadron{0};              ///< dbase.f:277-446 (0 if no branch sets it, e.g. doing_phsp). Fortran: sign_hadron
    int which_pion{0};                  ///< Pion final state (input). Fortran: which_pion
    int which_kaon{0};                  ///< Kaon final state (input). Fortran: which_kaon
    int pizero_ngamma{0};               ///< Photons required for a pi0 (input). Fortran: pizero_ngamma
    bool doing_decay{false};      ///< The hadron decays in flight (input). Fortran: doing_decay
    double ctau{0};                     ///< [cm] c*tau of the hadron (input). Fortran: ctau
    int deForest_flag{0};               ///< (e,e'p) off-shell prescription (input). Fortran: deForest_flag
    double transparency{0};             ///< A(e,e'p) Benhar spectral-function weight factor (input). Fortran: transparency
    RequestedReaction requested;        ///< The family flags as given in the input (before doing_phsp).
    SidisInputs sidis;                  ///< Unused SIDIS inputs (start-up notes, peepiX configuration).
    TheoryData theory;                  ///< Spectral-function table, only for doing_deuterium / doing_heavy (no Benhar SF).
    SpectralFunctionChoice sf;          ///< D(e,e'p) / A(e,e'p) spectral function (type, file).
    MomentumDistribution pdist;         ///< Fermi momentum distribution, only for deut/he pion, kaon, semi.
};

/**
 * @brief Run identity, output places, event count, random seed and normalisation (STYLE.R9 group).
 * @note Origin: Fortran SIMC simc.f:53-101 (base, ngen, random_seed, targetfac, luminosity), dbase.f:119.
 */
struct RunControl {
    std::string name{"simc"};        ///< File stem of the outputs. Fortran: base
    std::string output_dir{"."};     ///< Directory of the outputs. Fortran: 'outfiles/' and 'worksim/'
    std::string data_dir;            ///< SetupOptions::data_dir: the Fortran working-directory data files.
    int ngen{0};                     ///< > 0: successes to generate, < 0: tries. Fortran: ngen
    int random_seed{0};              ///< Seed (after the driver's -1 -> time() rule, dbase.f:119). Fortran: random_seed
    std::string random_state_file;   ///< Not used by SIMC++ (D-002), only logged. Fortran: random_state_file
    int Nntu{0};                     ///< > 0: the tree h10 is written. Fortran: Nntu
    double charge{0};                ///< [mC] beam charge of the normalisation. Fortran: EXPER%charge
    double targetfac{0};             ///< Target factor (simc.f:94-95). Fortran: targetfac
    double luminosity{0};            ///< [ub^-1] EXPER%charge/targetfac (simc.f:101). Fortran: luminosity
};

/**
 * @brief The beam (STYLE.R9 group).
 * @note Origin: Fortran SIMC dbase.f:238 (kinematics_main), init.f:283 (limits_init).
 */
struct BeamSetup {
    double Ebeam{0};                 ///< [MeV] beam energy. Fortran: Ebeam
    double dEbeam{0};                ///< [MeV] full width, dbase.f:238 Ebeam*dEbeam/100. Fortran: dEbeam
    double Ebeam_vertex_ave{0};      ///< [MeV] init.f:283 Ebeam + Coulomb.ave - Eloss(1).ave. Fortran: Ebeam_vertex_ave
    bool correct_raster{false};      ///< Reconstruction corrected for the raster position. Fortran: correct_raster
};

/// Task OUT.1: the analyzer-style (hcana / Podd) names added to the tree h10 next to the SIMC hs*/ss* columns
/// (output/HcanaNames.h, docs/manual/markdown/reference/OUTPUT_FORMAT.md). CLI --tree-names simc|alias|branches, JSON
/// "output": {"tree_names": ...}. The SIMC columns, their order and values are the same in every mode.
enum class TreeNames {
    Simc,      ///< the SIMC columns only (no hcana name; the metadata object simc_info is still written)
    Alias,     ///< DEFAULT: + TTree aliases \<prefix\>.gtr.dp, ... (TTree::Draw/Scan/TTreeFormula; no new branch)
    Branches,  ///< + real Double_t branches with those names, after the SIMC columns (uproot, RDataFrame); no alias
};

/**
 * @brief Every constant of a run, derived from the input before the event loop (see the file description).
 *
 * Built once by simc::BuildRunSetup and then read-only: shared by all stages and, in the parallel event loop, by all
 * workers (concurrent reads are safe). Copyable value type.
 */
struct RunSetup {
    SimcParameters params;          ///< Raw input (.inp units); read only by the set-up and the input echo (reports).
    ReactionFlags flags;            ///< Reaction family and target type. Fortran: the doing_* logicals
    RunControl run;                 ///< Run name, output places, event count, seed and normalisation.
    BeamSetup beam;                 ///< The beam. Fortran: Ebeam, dEbeam, Ebeam_vertex_ave
    /// Run option `fortran_compat` (D-031, task P7.5). false (default) = the clear Fortran bugs listed in
    /// docs/translation/markdown/FORTRAN_DIFFERENCES.md are CORRECTED (code marked `FORTRAN-BUG(D-xxx)`); true = the exact Fortran
    /// behaviour of upstream SIMC 59ccdf6 (the one compat target since STYLE.RET, D-097), used by the bitwise
    /// L1/replay/regression tests. Set once from SetupOptions::fortran_compat by BuildRunSetup (no global). Since STYLE.R3
    /// the code branches read `corrections` below, never this flag; it is read only for the run log, the output
    /// metadata and the --threads refusal. The tree h10 has one layout, upstream 59ccdf6 (NtupleLayout.h).
    bool fortran_compat{false};
    /// Task STYLE.R3: the corrections in force (CompatPolicy.h), one named field per corrected Fortran bug. Every
    /// mode-dependent branch reads one field of it. Built by BuildRunSetup: CompatPolicy::Fortran() (all off) with
    /// fortran_compat, else the "corrections" keys of the input (DetectorOptions::correction_keys, all on by default).
    CompatPolicy corrections;
    /// Set the mode and the matching corrections (all on, or all off for compat), for code that builds a RunSetup
    /// without BuildRunSetup (tests).
    /// @param compat true for the compat mode.
    void setFortranCompat(bool compat) {
        fortran_compat = compat;
        corrections = CompatPolicy::ForMode(compat);
    }
    /// Task OUT.1: hcana-style names in the tree (alias by default). Set from SetupOptions::tree_names.
    TreeNames tree_names{TreeNames::Alias};
    /// Task MSC.1: material model (JSON "materials"), detector configuration ("detectors") and the MSC.1 default-mode
    /// corrections ("corrections"). Set from SetupOptions::detectors; defaults = the Fortran.
    DetectorOptions detectors;

    DiagHistAxes hist;              ///< Diagnostic histogram axes, init.f:515-570. Fortran: H%gen / H%geni / H%RECON

    // ---------------- STYLE.R9 groups, filled by FromParameters and BuildRunSetup ----------------
    ArmPair arms;                         ///< The two arms (dbase.f:238-262, 472-475, 533-534). Fortran: spec
    SpectrometerOptions spectrometers;    ///< Options shared by the arm Monte Carlos.
    TargetSetup targ;                     ///< The target after the dbase.f/init.f conversions. Fortran: targ
    LimitsSetup limits;                   ///< Generation limits, acceptance edges, cuts and slops.
    RadSetup rad;                         ///< Run constants of the radiative corrections.
    ReactionSetup reaction;               ///< The hadron, the final-state choices, the decay, the nuclear inputs.

    /// True when filled by BuildRunSetup (false for RunSetup::FromParameters only).
    bool built{false};
    /// Provenance of the energy-loss/multiple-scattering numbers (see setup/TargetLossProvider.h).
    bool target_losses_from_provider{false};
    /// Fortran STOP conditions reached (the Fortran aborts: the fields after it are not meaningful).
    std::vector<std::string> stops;
    /// Informational messages the Fortran prints (WARNING/NOTE lines of dbase.f/init.f).
    std::vector<std::string> messages;
    /// Pieces that are not ported yet and were skipped (e.g. sf_lookup_init).
    std::vector<std::string> not_ported;
    /**
     * @brief Tells whether the set-up is usable.
     * @return True if no stop condition was reached (#stops is empty).
     */
    bool ok() const { return stops.empty(); }

    /**
     * @brief A partial set-up: the parameters, the reaction flags, the run name and the direct conversions and copies.
     *
     * Fills #params, #flags, the arm codes and central settings (theta in rad), and every input value that code
     * outside the set-up reads without conversion (run.ngen, run.random_seed, beam.Ebeam, targ.using_Eloss,
     * rad.one_tail, reaction.ctau, limits.hard_cuts, ...). simc::BuildRunSetup starts from it, so a stage configured
     * from a partial set-up (tests, tools) reads the same values as in a run. A run uses simc::BuildRunSetup.
     * @param p The input parameters (copied into #params).
     * @param run_name The run name (file stem of the outputs).
     * @return The set-up with #built false.
     */
    static RunSetup FromParameters(const SimcParameters& p, const std::string& run_name = "simc");
};

/** @} */

}  // namespace simc

#endif  // SIMC_CORE_RUNSETUP_H
