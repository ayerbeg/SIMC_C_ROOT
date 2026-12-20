/**
 * @file
 * @ingroup spectrometers
 * @brief SOS geometry: apertures, collimator, magnet transport lengths, rotated aperture planes (task STYLE.R2).
 *
 * The single home of the SOS geometry PARAMETERs and transp / rotate_haxis arguments used by the kernel (McSos.cpp).
 * Values are the Fortran ones, unchanged (real*8 under -fdefault-real-8). Lengths in cm, angles in degrees.
 *
 * Not here: the hut PARAMETERs, src/spectrometers/sos/SosHutConstants.h; radiation lengths,
 * include/simc/material/DetectorMaterials.h; the inline literals of the post-dipole apertures (mc_sos.f:326-347), kept
 * at their test in McSos.cpp.
 */
#ifndef SIMC_SPECTROMETERS_SOS_SOSGEOMETRY_H
#define SIMC_SPECTROMETERS_SOS_SOSGEOMETRY_H

namespace simc {
namespace sos {
/// SOS geometry constants (Fortran PARAMETERs and transp/rotate_haxis arguments).
namespace geometry {

/// @addtogroup spectrometers
/// @{

constexpr int spectr = 2;   ///< mc_sos.f:37, sos is spec #2.

// ---- sos/apertures_sos.inc:7-20 ----
constexpr double r2_quad = 163.84;      ///< 12.7 cm radius^2.
constexpr double w_bm01 = 8.0;          ///< BM01 half-gap in cm.
constexpr double w_bm02 = 8.0;          ///< BM02 half-gap in cm.
constexpr double t_bm01_in = 41.32;     ///< BM01-IN YP top limit.
constexpr double b_bm01_in = -30.52;    ///< BM01-IN YP bot limit.
constexpr double t_bm01_out = 53.05;    ///< BM01-OUT YP top limit.
constexpr double b_bm01_out = -65.07;   ///< BM01-OUT YP bot limit.
constexpr double t_bm02_in = 51.73;     ///< BM02-IN YP top limit.
constexpr double b_bm02_in = -66.38;    ///< BM02-IN YP bot limit.
constexpr double t_bm02_out = 51.52;    ///< BM02-OUT YP top limit.
constexpr double b_bm02_out = -55.85;   ///< BM02-OUT YP bot limit.
constexpr double w_exit = 8.57;         ///< Horiz 1/2-gap exit flange.
constexpr double t_exit = 51.52;        ///< exit flange top limit.
constexpr double b_exit = -55.85;       ///< exit flange bot limit.

// ---- 'large' collimator and z-positions of the fixed slit: mc_sos.f:59-67 ----
constexpr double h_entr = 7.201;            ///< horizontal half-gap at the entrance.
constexpr double v_entr = 4.696;            ///< vertical half-gap at the entrance.
constexpr double h_exit = 7.567;            ///< horizontal half-gap at the exit.
constexpr double v_exit = 4.935;            ///< vertical half-gap at the exit.
constexpr double z_entr = 126.3e0;          ///< nominally 1.263 m.
constexpr double z_exit = z_entr + 6.3e0;   ///< 6.3 cm thick.

// ---- transp lengths of the magnet classes (mc_sos.f:212-326) ----
constexpr double zd_quad_mid = 35.0e0;    ///< class 2, mc_sos.f:212.
constexpr double zd_quad_out = 35.0e0;    ///< class 3, mc_sos.f:220.
constexpr double zd_bm01_in = 80.0e0;     ///< class 4, mc_sos.f:228.
constexpr double zd_bm01_out = 169.52e0;  ///< class 5, mc_sos.f:243.
constexpr double zd_bm02_in = 80.80e0;    ///< class 6, mc_sos.f:256.
constexpr double zd_bm02_out = 77.06e0;   ///< class 7, mc_sos.f:269.
constexpr double zd_exit = 43.82e0;       ///< class 8 (old flange), mc_sos.f:307.
constexpr double zd_aperture = 44.34e0;   ///< class 9 (new aperture), mc_sos.f:326.

// ---- rotate_haxis angles of the aperture planes (mc_sos.f:233-311) ----
constexpr double bm01_in_ang = -45.0e0;   ///< mc_sos.f:233.
constexpr double bm01_out_ang = 45.0e0;   ///< mc_sos.f:246.
constexpr double bm02_in_ang = 49.0e0;    ///< mc_sos.f:259.
constexpr double bm02_out_ang = 57.0e0;   ///< mc_sos.f:272.
constexpr double exit_ang = 45.0e0;       ///< mc_sos.f:311 (a 57-degree call is commented out, l.310).

/// @}

}  // namespace geometry
}  // namespace sos
}  // namespace simc

#endif  // SIMC_SPECTROMETERS_SOS_SOSGEOMETRY_H
