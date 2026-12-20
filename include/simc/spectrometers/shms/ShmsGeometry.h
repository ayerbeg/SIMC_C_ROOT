/**
 * @file
 * @ingroup spectrometers
 * @brief SHMS geometry: apertures, collimator, drift lengths (2017 MEs), rotated aperture planes (task STYLE.R2).
 *
 * The single home of the SHMS geometry numbers used by the kernel (McShms.cpp), the collimator stepping
 * (McShmsColl.cpp), the layer table (ShmsLayers.cpp) and the aperture-free optics chain (src/optics/ForwardChains.cpp).
 * Values are the Fortran ones, unchanged (real*8 under -fdefault-real-8). Lengths in cm, angles in degrees.
 *
 * Not here: the hut PARAMETERs (shms/hut.inc), src/spectrometers/shms/ShmsHutConstants.h; radiation lengths,
 * include/simc/material/DetectorMaterials.h.
 */
#ifndef SIMC_SPECTROMETERS_SHMS_SHMSGEOMETRY_H
#define SIMC_SPECTROMETERS_SHMS_SHMSGEOMETRY_H

namespace simc {
namespace shms {
/// SHMS geometry constants (Fortran PARAMETERs and rotate_[hv]axis arguments).
namespace geometry {

/// @addtogroup spectrometers
/// @{

// ---- apertures_shms.inc:9-28 ----
constexpr double r_HBx = 11.2;                              ///< HB vertical radius.
constexpr double r_HBfym = -4.13;     ///< HB entrance -y.
constexpr double r_HBfyp = 11.75;     ///< HB entrance +y.
constexpr double r_HBmenym = -5.45;   ///< HB magnetic entrance -y.
constexpr double r_HBmenyp = 11.74;   ///< HB magnetic entrance +y.
constexpr double r_HBmexym = -10.25;  ///< HB magnetic exit -y.
constexpr double r_HBmexyp = 11.71;   ///< HB magnetic exit +y.
constexpr double r_HBbym = -11.71;    ///< HB exit -y.
constexpr double r_HBbyp = 11.70;     ///< HB exit +y.
constexpr double r_Q1 = 20.00;   ///< Q1 radius.
constexpr double r_Q2 = 30.00;   ///< Q2 radius.
constexpr double r_Q3 = 30.00;   ///< Q3 radius.
constexpr double r_D1 = 30.00;   ///< D1 radius.

// ---- collimator (octagon): mc_shms.f:89-94; mc_shms_coll.f:23-29 has the same values (8.50, 12.50, ...) ----
constexpr double h_entr = 8.5;     ///< horizontal half-gap at the entrance.
constexpr double v_entr = 12.5;    ///< vertical half-gap at the entrance.
constexpr double h_exit = 8.65;    ///< horizontal half-gap at the exit.
constexpr double v_exit = 12.85;   ///< vertical half-gap at the exit.
constexpr double x_off = +0.00;    ///< x offset.
constexpr double y_off = +0.00;    ///< y offset.

// ---- collimator stepping (mc_shms_coll.f:33, 54) ----
constexpr int coll_nstep = 20;   ///< nstep.
/// step_size = 6.35/nstep (mc_shms_coll.f:54, the literal 6.35).
constexpr double coll_step_size = 6.35 / coll_nstep;

// ---- distances for the 2017 MEs: mc_shms.f:176-210 ----
constexpr double zd_hbin = 118.39;    ///< to the HB mechanical entrance.
constexpr double zd_hbmen = 17.61;    ///< to the HB magnetic entrance.
constexpr double zd_hbmex = 80.0;     ///< HB, class 3.
constexpr double zd_hbout = 17.61;    ///< to the HB exit.
constexpr double z_entr = 25.189;     ///< collimator entrance, 82.789 cm from the centre of HB.
constexpr double z_thick = 6.35;      ///< collimator thickness.
constexpr double zd_q1in = 58.39;     ///< Q1.
constexpr double zd_q1men = 28.35;    ///< Q1.
constexpr double zd_q1mid = 93.65;    ///< Q1, class 7.
constexpr double zd_q1mex = 93.65;    ///< Q1, class 8.
constexpr double zd_q1out = 28.35;    ///< Q1.
constexpr double zd_q2in = 25.55;     ///< Q2.
constexpr double zd_q2men = 39.1;     ///< Q2.
constexpr double zd_q2mid = 79.35;    ///< Q2, class 12.
constexpr double zd_q2mex = 79.35;    ///< Q2, class 13.
constexpr double zd_q2out = 39.1;     ///< Q2.
constexpr double zd_q3in = 28.10;     ///< Q3.
constexpr double zd_q3men = 39.1;     ///< Q3.
constexpr double zd_q3mid = 79.35;    ///< Q3, class 17.
constexpr double zd_q3mex = 79.35;    ///< Q3, class 18.
constexpr double zd_q3out = 39.1;     ///< Q3.
constexpr double zd_q3d1trans = 18.00;   ///< Q3 -> D1 mechanical entrance.
constexpr double zd_d1flare = 30.10;     ///< D1 entrance flare.
constexpr double zd_d1men = 39.47;   ///< FORTRAN-DIFF-CANDIDATE(D-015 F5): COSY class 22 drift is 39.4715; use COSY?
constexpr double zd_d1mid = 36.406263;   ///< zd_d1mid1..7 (all equal), classes 23-29.
constexpr double zd_d1mex = 36.406263;   ///< class 30.
constexpr double zd_d1out = 60.68;   ///< COSY class 31: 60.68058.
constexpr double zd_fp = 307.95;     ///< COSY class 32: 307.9514.

/// A rotated (and offset) aperture plane: rotate_[hv]axis(ang, xt, yt), then the offset is added to yt (HB,
/// rotate_vaxis) or to xt (D1, rotate_haxis).
struct RotatedPlane {
    double ang;   ///< rotation angle [deg].
    double off;   ///< offset added after the rotation [cm].
};
// ---- HB: rotate_vaxis(ang), yt = yt + off (mc_shms.f:428-487) ----
constexpr RotatedPlane hb_in{1.5, 1.51};     ///< mc_shms.f:428-429.
constexpr RotatedPlane hb_men{1.5, 0.98};    ///< mc_shms.f:448-449.
constexpr RotatedPlane hb_mex{-1.5, 0.98};   ///< mc_shms.f:466-467.
constexpr RotatedPlane hb_out{-1.5, 1.51};   ///< mc_shms.f:486-487.
// ---- D1: rotate_haxis(ang), xt = xt + off (mc_shms.f:838-1024) ----
constexpr RotatedPlane d1_flr{9.200, -3.5};   ///< entrance flare, mc_shms.f:838-839 (xt = xt - 3.5).
constexpr RotatedPlane d1_men{9.200, 2.82};   ///< magnetic entrance, mc_shms.f:859-860.
/// interior apertures 1..7 after classes 23..29 (mc_shms.f:878-984).
constexpr RotatedPlane d1_mid[7] = {{6.9, 8.05},  {4.6, 11.75},  {2.3, 13.96}, {0.0, 14.70},
                                    {-2.3, 13.96}, {-4.6, 11.75}, {-6.9, 8.05}};
constexpr RotatedPlane d1_mex{-9.2, 2.82};     ///< magnetic exit, mc_shms.f:1003-1004.
constexpr RotatedPlane d1_out{-9.20, -6.88};   ///< mechanical exit, mc_shms.f:1023-1024 (xt = xt - 6.88).

/// @}

}  // namespace geometry
}  // namespace shms
}  // namespace simc

#endif  // SIMC_SPECTROMETERS_SHMS_SHMSGEOMETRY_H
