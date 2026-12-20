/**
 * @file
 * @ingroup core
 * @brief The Fortran literals of pi, alpha, masses and hbar c that DIFFER from constants.inc (SimcConstants.h).
 *
 * Several Fortran SIMC routines do not use the constants of constants.inc but type their own value: a truncated pi
 * (3.14159, 3.1415928, 3.141592654, ...), a mass in GeV, an older pion mass, a rounded hbar c. SIMC++ keeps each value
 * exactly (both modes: the Fortran-compat output is bitwise, and the default output agrees with it to the last digit),
 * but gives it one name and one home here, with the Fortran file:line it comes from. Do not replace one of them by
 * simc::constants (that changes results); do not re-type them in a source file (tests/unit/lint_constants.sh).
 *
 * Values that EQUAL a constants.inc constant (brem.f pi, alpha; radc.f eul; enerloss_new.f me, ...) are not here:
 * they use simc::constants directly.
 * @note Origin: the Fortran files named on each entry (simc_gfortran, compiled with -fdefault-real-8: every literal
 *       is a double).
 */
#ifndef SIMC_CORE_FORTRANLITERALS_H
#define SIMC_CORE_FORTRANLITERALS_H

namespace simc {
/**
 * @ingroup core
 * @brief Named Fortran literals that differ from the constants.inc values (see the file comment). Units as in the
 *        Fortran routine (GeV where the name says so).
 */
namespace fortran_literals {

// ---- pi, truncated or rounded differently from constants.inc pi = 3.141592653589793 -------------------------------
/// physics_pion.f:851 (peepi): sig = sig / 2.0 / 3.1415928 / 1.0d+06.
constexpr double pi_physics_pion = 3.1415928;
/// rho_physics.f:225: if (phicm.lt.0.) phicm = 2.*3.141592654+phicm.
constexpr double pi_rho_physics = 3.141592654;
/// sos/mc_sos_hut.f:27: parameter (pi = 3.141592654) (d_r = pi/180., l.28).
constexpr double pi_mc_sos_hut = 3.141592654;
/// simc.f:1292: write(6,*) 'thpq', vertex0%theta_pq*180.0/3.1415926536 (SIDIS central-event printout).
constexpr double pi_simc_thpq = 3.1415926536;
/// sf_lookup.f:93: SFd = SF/4/3.1415926535/(Pm*Pm)/5.0/20.0.
constexpr double pi_sf_lookup = 3.1415926535;
/// target.inc:32: parameter (target_pi = 3.14159265358979) ("stupid name to avoid conflict with constants.inc").
constexpr double pi_target_inc = 3.14159265358979;
/// trg_track.f:273: PARAMETER (pi180 = 3.141592653/180.) (the pi of the target-field tracking).
constexpr double pi_trg_track = 3.141592653;
/// F1F2IN21_v1.0.f:2355 (SF): pi = 3.14159.
constexpr double pi_f1f2in21_sf = 3.14159;

// ---- alpha, hbar c ---------------------------------------------------------------------------------------------------
/// F1F2IN21_v1.0.f:2357 (SF): alpha = 1/137.03599 (constants.inc: 1./137.0359895).
constexpr double alpha_f1f2in21_sf = 1 / 137.03599;
/// physics_pion.f:252 (sig_multipole): mpi_to_microbarn = 197.327/mh (constants.inc hbarc = 197.327053).
constexpr double hbarc_physics_pion_multipole = 197.327;

// ---- masses ----------------------------------------------------------------------------------------------------------
/// brem.f:13 (brem, am) and brem.f:364 (bremos, mp): the proton mass in GeV, .93827231. Not constants.inc Mp/1000
/// (a division that need not round to this double).
constexpr double Mp_GeV_brem = .93827231;
/// brem.f:14 (brem) and brem.f:362 (bremos): parameter (ame= .00051099906), the electron mass in GeV.
constexpr double Me_GeV_brem = .00051099906;
/// physics_kaon.f:219 and :227 (peeK, Saghai/factorized model): w2val-0.93827**2, the proton mass in GeV of the fit.
constexpr double Mp_GeV_physics_kaon = 0.93827;
/// hms/pion_coll_absorb.f:16: parameter(mpi = 139.56995) [MeV] (constants.inc Mpi = 139.57018).
constexpr double Mpi_pion_coll_absorb = 139.56995;
/// F1F2IN21_v1.0.f:393 (resmod): mp = 0.9382727 [GeV], proton resonance fit.
constexpr double Mp_GeV_f1f2in21_resmod = 0.9382727;
/// F1F2IN21_v1.0.f:692 (resmodn): mp = 0.939565 [GeV], neutron resonance fit.
constexpr double Mn_GeV_f1f2in21_resmodn = 0.939565;
/// F1F2IN21_v1.0.f:394 (resmod) and :693 (resmodn): mpi = 0.134977 [GeV].
constexpr double Mpi0_GeV_f1f2in21_resmod = 0.134977;
/// F1F2IN21_v1.0.f:2353 (SF): mp = 0.938272 [GeV].
constexpr double Mp_GeV_f1f2in21_sf = 0.938272;

}  // namespace fortran_literals
}  // namespace simc

#endif  // SIMC_CORE_FORTRANLITERALS_H
