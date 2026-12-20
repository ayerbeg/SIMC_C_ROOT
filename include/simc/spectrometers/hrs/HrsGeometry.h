/**
 * @file
 * @ingroup spectrometers
 * @brief HRS geometry: quadrupole apertures, collimator, per-side values, dipole aperture planes (task STYLE.R2).
 *
 * The single home of the HRS geometry PARAMETERs used by the kernel (McHrs.cpp) for both sides (hrsr/mc_hrsr.f and
 * hrsl/mc_hrsl.f differ only in the values marked R/L). Values are the Fortran ones, unchanged (real*8 under
 * -fdefault-real-8). Lengths in cm, angles in degrees.
 *
 * Not here: the hut PARAMETERs, src/spectrometers/hrs/HrsHutConstants.h; radiation lengths,
 * include/simc/material/DetectorMaterials.h; the z_entr / z_exit PARAMETER expressions and the transp lengths, which
 * the Fortran evaluates in REAL(16) (D-061 F1) and McHrs.cpp builds from the values below (sideParams(),
 * transpLengths()); the inline literals of the extra circular / rectangular apertures (mc_hrs*.f:159-506), kept at
 * their test in McHrs.cpp.
 */
#ifndef SIMC_SPECTROMETERS_HRS_HRSGEOMETRY_H
#define SIMC_SPECTROMETERS_HRS_HRSGEOMETRY_H

namespace simc {
namespace hrs {
/// HRS geometry constants (Fortran PARAMETERs and rotate_haxis arguments).
namespace geometry {

/// @addtogroup spectrometers
/// @{

// ---- apertures_hrs[lr].inc:6-8 (identical for both sides) ----
constexpr double r_Q1 = 15.0;    ///< Q1, 15.0 cm radius.
constexpr double r_Q2 = 30.22;   ///< Q2, 30.22 cm radius.
constexpr double r_Q3 = 30.22;   ///< Q3, 30.22 cm radius.

// ---- large collimator: mc_hrs[lr].f:56-63 ----
constexpr double h_entr = 3.145;   ///< horizontal half-gap at the entrance.
constexpr double v_entr = 6.090;   ///< vertical half-gap at the entrance.
constexpr double v_exit = 6.485;   ///< vertical half-gap at the exit.
constexpr double h_exit_R = 3.340;   ///< mc_hrsr.f:58, "0.1mm wider than 'electron arm'".
constexpr double h_exit_L = 3.335;   ///< mc_hrsl.f:58, "0.1mm narrower than 'hadron arm'".
constexpr double y_off = 0.0;      ///< y offset.
constexpr double x_off = 0.0;      ///< x offset.
constexpr double z_off = 0.0;      ///< z offset.
/// z_entr = 110.0d0 + z_off (mc_hrsr.f:67) / 110.9d0 + z_off (mc_hrsl.f:67), as tenths of a cm: McHrs.cpp evaluates
/// the REAL(16) expression from these exact integers. z_exit = z_entr + 8.0d0 (8.0 cm thick, l.68).
constexpr unsigned long long z_entr_tenths_R = 1100;
constexpr unsigned long long z_entr_tenths_L = 1109;   ///< see z_entr_tenths_R.
constexpr int z_exit_thick = 8;   ///< the 8.0d0 of z_exit = z_entr + 8.0d0 (an exact integer in REAL(16)).

// ---- VDC offset applied to y_fp (mc_hrsr.f:524, mc_hrsl.f:525) ----
constexpr double vdc_offset_R = 0.48;   ///< "VDC center is at +4.8mm".
constexpr double vdc_offset_L = 0.78;   ///< "VDC center is +7.8mm".

// ---- D1 aperture planes: rotate_haxis angles (mc_hrs[lr].f:369, 391) ----
constexpr double d1_in_ang = -30.0;   ///< D1 entrance.
constexpr double d1_out_ang = 30.0;   ///< D1 exit.

/// @}

}  // namespace geometry
}  // namespace hrs
}  // namespace simc

#endif  // SIMC_SPECTROMETERS_HRS_HRSGEOMETRY_H
