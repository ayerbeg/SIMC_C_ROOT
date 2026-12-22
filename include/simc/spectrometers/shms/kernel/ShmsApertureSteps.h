/**
 * @file
 * @ingroup spectrometers
 * @brief The SHMS aperture tables (task STYLE.R6): shms/mc_shms.f from the target to the detector hut as rows of
 *        optics::aperture::Step (move, aperture plane, aperture, stop counter, stop_id, trace slot).
 *
 * KERNEL header. Used by McShms::body (src/spectrometers/shms/McShms.cpp) and by the aperture-free forward chain
 * optics::shmsChain (src/optics/ForwardChains.cpp), which runs the same rows with the tests off. Geometry names:
 * include/simc/spectrometers/shms/ShmsGeometry.h. The stepper: include/simc/optics/ApertureChain.h.
 *
 * Order in McShms::body: kHorizontalBender (or one drift over its length if skip_hb); then the SHMS collimator
 * (mc_shms_coll, code), or kCollimator if use_coll, or nothing; then kQ1EntryAfterColl (use_coll) or kQ1Entry; then
 * kMagnets; then the drift to the hut and the hut (code). The `tag` of a row is the stop_id the Fortran sets (0: the
 * collimator stops leave stop_id unchanged); the `trace` is the ShmsTrace slot of the plane (COMMON /track/ x/y
 * of every aperture plane).
 */
#ifndef SIMC_SPECTROMETERS_SHMS_KERNEL_SHMSAPERTURESTEPS_H
#define SIMC_SPECTROMETERS_SHMS_KERNEL_SHMSAPERTURESTEPS_H

#include "simc/optics/ApertureChain.h"
#include "simc/spectrometers/shms/ShmsGeometry.h"
#include "simc/spectrometers/shms/kernel/McShms.h"

namespace simc {
namespace shms {
/// The SHMS aperture tables (task STYLE.R6).
namespace steps {

/// @addtogroup spectrometers
/// @{

/// One row of an SHMS table.
using Step = optics::aperture::Step<StopCode>;

/// Fortran: shms/mc_shms.f (l.432-433 and the three like it), the HB apertures in the rotated/offset vertical plane:
/// (x*x > a*a) || (y > b) || (y < c).
/// @param ap a = r_HBx, b = +y edge, c = -y edge.
/// @param x tested x [cm].
/// @param y tested y [cm].
/// @return true if outside.
inline bool outsideHorizontalBender(const optics::aperture::Aperture& ap, double x, double y) {
    return (x * x > ap.a * ap.a) || (y > ap.b) || (y < ap.c);
}

using namespace optics::aperture;   // the row builders (drift, transp, circle, ...)
using namespace geometry;           // ShmsGeometry.h

/// @param yp +y edge [cm].
/// @param ym -y edge [cm].
/// @return outsideHorizontalBender with r_HBx.
constexpr Aperture horizontalBender(double yp, double ym) { return {&outsideHorizontalBender, r_HBx, yp, ym, 0.}; }

/// The ShmsTrace slots (order of ShmsTrace::kNames).
enum TraceSlot : int {
    tHbIn,    ///< hb_in
    tHbMen,   ///< hb_men
    tHbMex,   ///< hb_mex
    tHbOut,   ///< hb_out
    tQ1In,    ///< q1_in
    tQ1Men,   ///< q1_men
    tQ1Mid,   ///< q1_mid
    tQ1Mex,   ///< q1_mex
    tQ1Out,   ///< q1_out
    tQ2In,    ///< q2_in
    tQ2Men,   ///< q2_men
    tQ2Mid,   ///< q2_mid
    tQ2Mex,   ///< q2_mex
    tQ2Out,   ///< q2_out
    tQ3In,    ///< q3_in
    tQ3Men,   ///< q3_men
    tQ3Mid,   ///< q3_mid
    tQ3Mex,   ///< q3_mex
    tQ3Out,   ///< q3_out
    tDIn,     ///< d_in
    tDFlr,    ///< d_flr
    tDMen,    ///< d_men
    tDM1,     ///< d_m1 (d_m2 .. d_m7 follow)
    tDMex = tDM1 + 7,   ///< d_mex
    tDOut,    ///< d_out
};

/// The horizontal bender (HB): four rotate_vaxis planes with a y offset (mc_shms.f:420-498, skip_hb off).
inline constexpr Step kHorizontalBender[] = {
    {"hb_in", drift(zd_hbin), rotV(hb_in.ang, hb_in.off), horizontalBender(r_HBfyp, r_HBfym), StopCode::HBIn, 1, tHbIn},                  // Fortran: shms/mc_shms.f (l.422-437)
    {"hb_men", drift(zd_hbmen), rotV(hb_men.ang, hb_men.off), horizontalBender(r_HBmenyp, r_HBmenym), StopCode::HBMen, 2, tHbMen},        // Fortran: shms/mc_shms.f (l.442-457)
    {"hb_mex", transp(3, zd_hbmex), rotV(hb_mex.ang, hb_mex.off), horizontalBender(r_HBmexyp, r_HBmexym), StopCode::HBMex, 3, tHbMex},    // Fortran: shms/mc_shms.f (l.462-475)
    {"hb_out", drift(zd_hbout), rotV(hb_out.ang, hb_out.off), horizontalBender(r_HBbyp, r_HBbym), StopCode::HBOut, 4, tHbOut},            // Fortran: shms/mc_shms.f (l.480-495)
};

/// The collimator octagon at its front and back (use_coll, not the mc_shms_coll stepping). FORTRAN-QUIRK: these stops
/// leave stop_id unchanged (tag 0).
inline constexpr Step kCollimator[] = {
    {"coll_ent", drift(z_entr), onTrack(), halfGapY(h_entr, y_off), StopCode::SlitHor},                    // Fortran: shms/mc_shms.f (l.526-535)
    {nullptr, samePlane(), onTrack(), halfGapX(v_entr, x_off), StopCode::SlitVert},                       // Fortran: shms/mc_shms.f (l.536-539)
    {nullptr, samePlane(), onTrack(), octagon(v_entr, h_entr, x_off, y_off), StopCode::SlitOct},           // Fortran: shms/mc_shms.f (l.540-543)
    {"coll_ext", drift(z_thick), onTrack(), halfGapY(h_exit, y_off), StopCode::SlitHor},                   // Fortran: shms/mc_shms.f (l.544-553)
    {nullptr, samePlane(), onTrack(), halfGapX(v_exit, x_off), StopCode::SlitVert},                       // Fortran: shms/mc_shms.f (l.554-557)
    {nullptr, samePlane(), onTrack(), octagon(v_exit, h_exit, x_off, y_off), StopCode::SlitOct},           // Fortran: shms/mc_shms.f (l.558-561)
};

/// Q1 entrance after the use_coll collimator (the drift starts at its back): zdrift = zd_q1in - z_entr - z_thick.
inline constexpr Step kQ1EntryAfterColl[] = {
    {"q1_in", drift(zd_q1in - z_entr - z_thick), onTrack(), circle(r_Q1), StopCode::Q1In, 5, tQ1In},   // Fortran: shms/mc_shms.f (l.573-587)
};

/// Q1 entrance without the use_coll collimator: zdrift = zd_q1in.
inline constexpr Step kQ1Entry[] = {
    {"q1_in", drift(zd_q1in), onTrack(), circle(r_Q1), StopCode::Q1In, 5, tQ1In},   // Fortran: shms/mc_shms.f (l.575-587)
};

/// Q1 (after its entrance), Q2, Q3 and the dipole D1 with its rotated/offset planes, to the D1 mechanical exit
/// (mc_shms.f:593-1031).
inline constexpr Step kMagnets[] = {
    {"q1_men", drift(zd_q1men), onTrack(), circle(r_Q1), StopCode::Q1Men, 6, tQ1Men},             // Fortran: shms/mc_shms.f (l.593-603)
    {"q1_mid", transp(7, zd_q1mid), onTrack(), circle(r_Q1), StopCode::Q1Mid, 7, tQ1Mid},         // Fortran: shms/mc_shms.f (l.606-614)
    {"q1_mex", transp(8, zd_q1mex), onTrack(), circle(r_Q1), StopCode::Q1Mex, 8, tQ1Mex},         // Fortran: shms/mc_shms.f (l.617-625)
    {"q1_out", drift(zd_q1out), onTrack(), circle(r_Q1), StopCode::Q1Out, 9, tQ1Out},             // Fortran: shms/mc_shms.f (l.628-638)
    {"q2_in", drift(zd_q2in), onTrack(), circle(r_Q2), StopCode::Q2In, 10, tQ2In},                // Fortran: shms/mc_shms.f (l.641-651)
    {"q2_men", drift(zd_q2men), onTrack(), circle(r_Q2), StopCode::Q2Men, 11, tQ2Men},            // Fortran: shms/mc_shms.f (l.656-666)
    {"q2_mid", transp(12, zd_q2mid), onTrack(), circle(r_Q2), StopCode::Q2Mid, 12, tQ2Mid},       // Fortran: shms/mc_shms.f (l.669-677)
    {"q2_mex", transp(13, zd_q2mex), onTrack(), circle(r_Q2), StopCode::Q2Mex, 13, tQ2Mex},       // Fortran: shms/mc_shms.f (l.680-688)
    {"q2_out", drift(zd_q2out), onTrack(), circle(r_Q2), StopCode::Q2Out, 14, tQ2Out},            // Fortran: shms/mc_shms.f (l.691-701)
    {"q3_in", drift(zd_q3in), onTrack(), circle(r_Q3), StopCode::Q3In, 15, tQ3In},                // Fortran: shms/mc_shms.f (l.704-714)
    {"q3_men", drift(zd_q3men), onTrack(), circle(r_Q3), StopCode::Q3Men, 16, tQ3Men},            // Fortran: shms/mc_shms.f (l.719-729)
    {"q3_mid", transp(17, zd_q3mid), onTrack(), circle(r_Q3), StopCode::Q3Mid, 17, tQ3Mid},       // Fortran: shms/mc_shms.f (l.732-740)
    {"q3_mex", transp(18, zd_q3mex), onTrack(), circle(r_Q3), StopCode::Q3Mex, 18, tQ3Mex},       // Fortran: shms/mc_shms.f (l.743-751)
    {"q3_out", drift(zd_q3out), onTrack(), circle(r_Q3), StopCode::Q3Out, 19, tQ3Out},            // Fortran: shms/mc_shms.f (l.754-764)
    {"d1_in", drift(zd_q3d1trans), onTrack(), circle(r_D1), StopCode::D1In, 20, tDIn},            // Fortran: shms/mc_shms.f (l.815-825)
    {"d1_flr", drift(zd_d1flare), rotH(d1_flr.ang, d1_flr.off), circle(r_D1), StopCode::D1Flr, 21, tDFlr},   // Fortran: shms/mc_shms.f (l.832-846)
    {"d1_men", drift(zd_d1men), rotH(d1_men.ang, d1_men.off), circle(r_D1), StopCode::D1Men, 22, tDMen},     // Fortran: shms/mc_shms.f (l.853-867)
    {"d1_m1", transp(23, zd_d1mid), rotH(d1_mid[0].ang, d1_mid[0].off), circle(r_D1), StopCode::D1Mid1, 23, tDM1},       // Fortran: shms/mc_shms.f (l.874-886)
    {"d1_m2", transp(24, zd_d1mid), rotH(d1_mid[1].ang, d1_mid[1].off), circle(r_D1), StopCode::D1Mid2, 24, tDM1 + 1},   // Fortran: shms/mc_shms.f (l.893-905)
    {"d1_m3", transp(25, zd_d1mid), rotH(d1_mid[2].ang, d1_mid[2].off), circle(r_D1), StopCode::D1Mid3, 25, tDM1 + 2},   // Fortran: shms/mc_shms.f (l.910-922)
    {"d1_m4", transp(26, zd_d1mid), rotH(d1_mid[3].ang, d1_mid[3].off), circle(r_D1), StopCode::D1Mid4, 26, tDM1 + 3},   // Fortran: shms/mc_shms.f (l.928-940)
    {"d1_m5", transp(27, zd_d1mid), rotH(d1_mid[4].ang, d1_mid[4].off), circle(r_D1), StopCode::D1Mid5, 27, tDM1 + 4},   // Fortran: shms/mc_shms.f (l.945-957)
    {"d1_m6", transp(28, zd_d1mid), rotH(d1_mid[5].ang, d1_mid[5].off), circle(r_D1), StopCode::D1Mid6, 28, tDM1 + 5},   // Fortran: shms/mc_shms.f (l.962-974)
    {"d1_m7", transp(29, zd_d1mid), rotH(d1_mid[6].ang, d1_mid[6].off), circle(r_D1), StopCode::D1Mid7, 29, tDM1 + 6},   // Fortran: shms/mc_shms.f (l.979-991)
    {"d1_mex", transp(30, zd_d1mex), rotH(d1_mex.ang, d1_mex.off), circle(r_D1), StopCode::D1Mex, 30, tDMex},            // Fortran: shms/mc_shms.f (l.999-1011)
    {"d1_out", drift(zd_d1out), rotH(d1_out.ang, d1_out.off), circle(r_D1), StopCode::D1Out, 31, tDOut},                 // Fortran: shms/mc_shms.f (l.1017-1031)
};

/// @}

}  // namespace steps
}  // namespace shms
}  // namespace simc

#endif  // SIMC_SPECTROMETERS_SHMS_KERNEL_SHMSAPERTURESTEPS_H
