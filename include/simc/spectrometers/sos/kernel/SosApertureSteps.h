/**
 * @file
 * @ingroup spectrometers
 * @brief The SOS aperture table (task STYLE.R6): sos/mc_sos.f from the target to the detector hut as rows of
 *        optics::aperture::Step (move, aperture plane, aperture, stop counter).
 *
 * KERNEL header. Used by McSos::body (src/spectrometers/sos/McSos.cpp). Geometry names:
 * include/simc/spectrometers/sos/SosGeometry.h. The stepper: include/simc/optics/ApertureChain.h.
 * Not a row: the mock sieve, the hut and the reconstruction.
 */
#ifndef SIMC_SPECTROMETERS_SOS_KERNEL_SOSAPERTURESTEPS_H
#define SIMC_SPECTROMETERS_SOS_KERNEL_SOSAPERTURESTEPS_H

#include <cmath>

#include "simc/optics/ApertureChain.h"
#include "simc/spectrometers/sos/SosGeometry.h"
#include "simc/spectrometers/sos/kernel/McSos.h"

namespace simc {
namespace sos {
/// The SOS aperture table (task STYLE.R6).
namespace steps {

/// @addtogroup spectrometers
/// @{

/// One row of the SOS table.
using Step = optics::aperture::Step<StopCode>;

/// Fortran: sos/mc_sos.f (l.234-235), the BM01 entrance in its rotated plane (the -y edge 0.05 inch narrower):
/// (y > a) || (-y > (a - 0.05 * 2.54)) || (-x > b) || (-x < c).
/// @param ap a = half gap w_bm01, b = top limit, c = bottom limit.
/// @param x tested x [cm].
/// @param y tested y [cm].
/// @return true if outside.
inline bool outsideBendEntrance(const optics::aperture::Aperture& ap, double x, double y) {
    return (y > ap.a) || (-y > (ap.a - 0.05 * 2.54)) || (-x > ap.b) || (-x < ap.c);
}
/// Fortran: sos/mc_sos.f (l.247-248 and the three like it), a bend or exit-flange plane: (|y| > a) || (-x > b) ||
/// (-x < c).
/// @param ap a = half gap, b = top limit, c = bottom limit.
/// @param x tested x [cm].
/// @param y tested y [cm].
/// @return true if outside.
inline bool outsideBend(const optics::aperture::Aperture& ap, double x, double y) {
    return (std::fabs(y) > ap.a) || (-x > ap.b) || (-x < ap.c);
}
/// Fortran: sos/mc_sos.f (l.327-333), the aperture at -10.84 cm: +/- 18.6944 cm wide at the top, +/- 10.998 cm at the
/// bottom, +/- 37.694 cm tall; tmpwidth = 10.998 + 0.10209 * (x + 37.694), (|x| > 37.694) || |y| > tmpwidth.
/// @param ap unused (the numbers are the Fortran literals).
/// @param x tested x [cm].
/// @param y tested y [cm].
/// @return true if outside.
inline bool outsideTrapezoid(const optics::aperture::Aperture& ap, double x, double y) {
    (void)ap;
    const double tmpwidth = 10.998 + 0.10209 * (x + 37.694);
    return (std::fabs(x) > 37.694) || std::fabs(y) > tmpwidth;
}

using namespace optics::aperture;   // the row builders (drift, transp, circle, ...)
using namespace geometry;           // SosGeometry.h

/// @param w half gap [cm].
/// @param top top limit [cm].
/// @param bot bottom limit [cm].
/// @return outsideBendEntrance.
constexpr Aperture bendEntrance(double w, double top, double bot) { return {&outsideBendEntrance, w, top, bot, 0.}; }
/// @param w half gap [cm].
/// @param top top limit [cm].
/// @param bot bottom limit [cm].
/// @return outsideBend.
constexpr Aperture bend(double w, double top, double bot) { return {&outsideBend, w, top, bot, 0.}; }
/// The trapezoid aperture of mc_sos.f:327-333.
inline constexpr Aperture trapezoid{&outsideTrapezoid, 0., 0., 0., 0.};

/// The SOS from the fixed slit to the window before the hut (mc_sos.f:167-347).
inline constexpr Step kAll[] = {
    {"slit_ent", drift(z_entr), onTrack(), halfGapY(h_entr, 0.), StopCode::SlitHor},                // Fortran: sos/mc_sos.f (l.167-172)
    {nullptr, samePlane(), onTrack(), halfGapX(v_entr, 0.), StopCode::SlitVert},                    // Fortran: sos/mc_sos.f (l.173-176)
    {nullptr, samePlane(), onTrack(), octagon(v_entr, h_entr, 0., 0.), StopCode::SlitOct},          // Fortran: sos/mc_sos.f (l.177-180)
    {"slit_ext", drift(z_exit - z_entr), onTrack(), halfGapY(h_exit, 0.), StopCode::SlitHor},       // Fortran: sos/mc_sos.f (l.184-189)
    {nullptr, samePlane(), onTrack(), halfGapX(v_exit, 0.), StopCode::SlitVert},                    // Fortran: sos/mc_sos.f (l.190-193)
    {nullptr, samePlane(), onTrack(), octagon(v_exit, h_exit, 0., 0.), StopCode::SlitOct},          // Fortran: sos/mc_sos.f (l.194-197)
    {"quad_in", driftToClass(1, z_exit), onTrack(), circleR2(r2_quad), StopCode::QuadIn},           // Fortran: sos/mc_sos.f (l.202-208)
    {"quad_mid", transp(2, zd_quad_mid), onTrack(), circleR2(r2_quad), StopCode::QuadMid},          // Fortran: sos/mc_sos.f (l.212-216)
    {"quad_out", transp(3, zd_quad_out), onTrack(), circleR2(r2_quad), StopCode::QuadOut},          // Fortran: sos/mc_sos.f (l.220-224)
    {"bm01_in", transp(4, zd_bm01_in), rotH(bm01_in_ang), bendEntrance(w_bm01, t_bm01_in, b_bm01_in), StopCode::Bm01In},   // Fortran: sos/mc_sos.f (l.228-238)
    {"bm01_out", transp(5, zd_bm01_out), rotH(bm01_out_ang), bend(w_bm01, t_bm01_out, b_bm01_out), StopCode::Bm01Out},     // Fortran: sos/mc_sos.f (l.243-251)
    {"bm02_in", transp(6, zd_bm02_in), rotH(bm02_in_ang), bend(w_bm02, t_bm02_in, b_bm02_in), StopCode::Bm02In},           // Fortran: sos/mc_sos.f (l.256-264)
    {"bm02_out", transp(7, zd_bm02_out), rotH(bm02_out_ang), bend(w_bm02, t_bm02_out, b_bm02_out), StopCode::Bm02Out},     // Fortran: sos/mc_sos.f (l.269-277)
    {"exit_flange", transp(8, zd_exit), rotH(exit_ang), bend(w_exit, t_exit, b_exit), StopCode::Exit},                     // Fortran: sos/mc_sos.f (l.307-316)
    {"aperture", transp(9, zd_aperture), onTrack(), trapezoid, StopCode::Exit},                     // Fortran: sos/mc_sos.f (l.326-333)
    // FORTRAN-DIFF-CANDIDATE(D-060, D-061 F2): a straight line WITHOUT project (the project call is commented out,
    // mc_sos.f:337): no pathlength, no decay check over these 7.62 cm, zs unchanged; the hut then starts at -3.206267
    // (mc_sos.f:349-360 "WE REALLY NEED TO FIX THIS UP"). Question: should pathlen include the 7.62 cm?
    // DC1 is +/-32cm (offset by ~8cm(at the moment), so this is almost non-cut.
    {"window", straight(7.62), onTrack(), rectangle(38.1, 12.7), StopCode::Exit},                   // Fortran: sos/mc_sos.f (l.339-347)
};

/// @}

}  // namespace steps
}  // namespace sos
}  // namespace simc

#endif  // SIMC_SPECTROMETERS_SOS_KERNEL_SOSAPERTURESTEPS_H
