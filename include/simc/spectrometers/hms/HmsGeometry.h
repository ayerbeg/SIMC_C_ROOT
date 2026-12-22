/**
 * @file
 * @ingroup spectrometers
 * @brief HMS geometry: apertures, collimator, aperture z-positions, magnet transport lengths (task STYLE.R2).
 *
 * The single home of the HMS geometry numbers used by the kernel (McHms.cpp), the collimator stepping (McHmsColl.cpp),
 * the layer table (HmsLayers.cpp) and the aperture-free optics chain (src/optics/ForwardChains.cpp). Values and
 * expressions are the Fortran ones, unchanged (e.g. z_entr = 126.2e0 + z_off is the same constant-folded double as the
 * PARAMETER). real*8 under -fdefault-real-8. Lengths in cm, angles in degrees.
 *
 * Not here: the hut (detector stack) PARAMETERs, src/spectrometers/hms/HmsHutConstants.h; radiation lengths,
 * include/simc/material/DetectorMaterials.h; the inline aperture literals of the post-dipole vacuum pipes
 * (mc_hms.f:363-395), kept in their rows of kernel/HmsApertureSteps.h.
 */
#ifndef SIMC_SPECTROMETERS_HMS_HMSGEOMETRY_H
#define SIMC_SPECTROMETERS_HMS_HMSGEOMETRY_H

namespace simc {
namespace hms {
/// HMS geometry constants (Fortran PARAMETERs and transp/rotate_haxis arguments).
namespace geometry {

/// @addtogroup spectrometers
/// @{

constexpr int spectr = 1;   ///< mc_hms.f:41, HMS is spec #1.

// ---- apertures_hms.inc:68-95 ----
constexpr double r_Q1 = 20.50;   ///< Q1 radius.
constexpr double r_Q2 = 30.22;   ///< Q2 radius.
constexpr double r_Q3 = 30.22;   ///< Q3 radius.
constexpr double x_d1 = 34.29;    ///< dipole aperture (hit_dipole), corner 1, x.
constexpr double y_d1 = 12.07;    ///< corner 1, y.
constexpr double x_d2 = 27.94;    ///< corner 2, x.
constexpr double y_d2 = 18.42;    ///< corner 2, y.
constexpr double x_d3 = 13.97;    ///< corner 3, x.
constexpr double y_d3 = 18.95;    ///< corner 3, y.
constexpr double x_d4 = 1.956;    ///< corner 4, x.
constexpr double y_d4 = 20.32;    ///< corner 4, y.
constexpr double x_d5 = 27.94;    ///< rounded corner, centre x.
constexpr double y_d5 = 12.065;   ///< rounded corner, centre y.
constexpr double r_d5 = 6.35;     ///< rounded corner, radius.
constexpr double a_d6 = -0.114;   ///< slanted piece, slope.
constexpr double b_d6 = 20.54;    ///< slanted piece, intercept.

// ---- HMS-100 collimator (octagon): mc_hms.f:70-84, repeated verbatim in mc_hms_coll.f:22-29 ----
constexpr double h_entr = 4.575;    ///< horizontal half-gap at the entrance.
constexpr double v_entr = 11.646;   ///< vertical half-gap at the entrance.
constexpr double h_exit = 4.759;    ///< horizontal half-gap at the exit.
constexpr double v_exit = 12.114;   ///< vertical half-gap at the exit.
constexpr double x_off = +0.000;    ///< HMS-100 (zeroed before Fpi).
constexpr double y_off = +0.028;    ///< HMS-100 (number from gaskell).
constexpr double z_off = +40.17;    ///< HMS100 tune (dg 5/27/98).

// ---- z-positions of important apertures: mc_hms.f:88-94 ----
constexpr double z_entr = 126.2e0 + z_off;     ///< nominally 1.262 m.
constexpr double z_exit = z_entr + 6.3e0;      ///< 6.3 cm thick.
constexpr double z_dip1 = 64.77e0;             ///< end of 26.65 inch pipe.
constexpr double z_dip2 = z_dip1 + 297.18e0;   ///< ~117 inch pipe.
constexpr double z_dip3 = z_dip2 + 115.57e0;   ///< 45.5 inch pipe.
/// real*8 x_offset_pipes/2.8/, y_offset_pipes/0.0/ (mc_hms.f:36; SAVEd variables, never changed).
constexpr double x_offset_pipes = 2.8;
constexpr double y_offset_pipes = 0.0;   ///< see x_offset_pipes.

// ---- collimator stepping (mc_hms_coll.f:32, 53) ----
constexpr int coll_nstep = 20;   ///< nstep.
/// step_size = 6.30/nstep (mc_hms_coll.f:53, the literal 6.30, not coll_thick).
constexpr double coll_step_size = 6.30 / coll_nstep;

// ---- transp lengths of the magnet classes (mc_hms.f:268-351) ----
constexpr double zd_q1mid = 125.233e0;   ///< class 2, mc_hms.f:268.
constexpr double zd_q1out = 62.617e0;    ///< class 3, mc_hms.f:276.
constexpr double zd_q2mid = 143.90e0;    ///< class 5, mc_hms.f:294.
constexpr double zd_q2out = 71.95e0;     ///< class 6, mc_hms.f:302.
constexpr double zd_q3mid = 143.8e0;     ///< class 8, mc_hms.f:320.
constexpr double zd_q3out = 71.9e0;      ///< class 9, mc_hms.f:328.
constexpr double zd_d1 = 526.053e0;      ///< class 11, mc_hms.f:351.

// ---- dipole aperture planes: rotate_haxis angles (mc_hms.f:342, 354) ----
constexpr double d1_in_ang = -6.0e0;   ///< D1 entrance.
constexpr double d1_out_ang = 6.0e0;   ///< D1 exit.

/// @}

}  // namespace geometry
}  // namespace hms
}  // namespace simc

#endif  // SIMC_SPECTROMETERS_HMS_HMSGEOMETRY_H
