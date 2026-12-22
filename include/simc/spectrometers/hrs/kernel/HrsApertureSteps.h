/**
 * @file
 * @ingroup spectrometers
 * @brief The HRS aperture table (task STYLE.R6): hrsr/mc_hrsr.f and hrsl/mc_hrsl.f from the target to the detector hut
 *        as rows of optics::aperture::Step (move, aperture plane, aperture, stop counter, stop_where).
 *
 * KERNEL header. Used by McHrs::body (src/spectrometers/hrs/McHrs.cpp). Geometry names:
 * include/simc/spectrometers/hrs/HrsGeometry.h; the beam-pipe and vacuum-box positions and sizes are the Fortran
 * literals of mc_hrs*.f, kept in the rows. The stepper: include/simc/optics/ApertureChain.h.
 *
 * The table depends on the side (z_entr, z_exit, h_exit of HrsSideParams) and on the transp lengths (D-061 F1:
 * the decimal literal or what the Fortran reads from the REAL(16) constant), so it is built by apertureSteps() rather
 * than written as a constant. The `tag` of a row is the stop_where the Fortran stores in COMMON /g_dump_all_r|l/ (the
 * x, y stored with it are the tested coordinates). Drifts that the Fortran forms from ztmp (the distance already
 * drifted since a magnet exit) use the same sums in the same order.
 */
#ifndef SIMC_SPECTROMETERS_HRS_KERNEL_HRSAPERTURESTEPS_H
#define SIMC_SPECTROMETERS_HRS_KERNEL_HRSAPERTURESTEPS_H

#include <array>
#include <cmath>
#include <stdexcept>

#include "simc/optics/ApertureChain.h"
#include "simc/spectrometers/hrs/HrsGeometry.h"
#include "simc/spectrometers/hrs/kernel/McHrs.h"

namespace simc {
namespace hrs {
/// The HRS aperture table (task STYLE.R6).
namespace steps {

/// @addtogroup spectrometers
/// @{

/// One row of the HRS table.
using Step = optics::aperture::Step<StopCode>;
/// The HRS table (30 rows).
using Table = std::array<Step, 30>;

/// Fortran: hrsr/mc_hrsr.f (l.377, 400), the slanted D1 edge in the rotated plane (tan(1.066 deg) ~ 0.01861):
/// (|y| + a * x) > b.
/// @param ap a = 0.01861, b = 12.5.
/// @param x tested x [cm].
/// @param y tested y [cm].
/// @return true if outside.
inline bool outsideDipoleSlant(const optics::aperture::Aperture& ap, double x, double y) {
    return (std::fabs(y) + ap.a * x) > ap.b;
}

using namespace optics::aperture;   // the row builders (drift, transp, circle, ...)
using namespace geometry;           // HrsGeometry.h

/// Distance drifted from the Q1 exit to the Q2 IN drift class (mc_hrs*.f:270-282, ztmp).
inline constexpr double kZtmpQ1Q2 = (300.464 - 253.16) + (314.464 - 300.464);
/// Distance drifted from the Q2 exit to the D1 IN drift class (mc_hrs*.f:329-352, ztmp).
inline constexpr double kZtmpQ2D1 = ((609.664 - 553.020) + (641.800 - 609.664)) + (819.489 - 641.800);
/// Distance drifted from the D1 exit to the Q3 IN drift class (mc_hrs*.f:411-430, ztmp).
inline constexpr double kZtmpD1Q3 = (1745.33546 - 1655.83446) + (1759.00946 - 1745.33546);
/// Distance drifted from the Q3 exit to the vacuum window, subtracted from the hut drift class (mc_hrs*.f:477-491).
inline constexpr double kZtmpQ3Hut = (2080.38746 - 1997.76446) + (2327.47246 - 2080.38746);

/// The HRS table of one side.
/// @param P the side constants (z_entr, z_exit, h_exit).
/// @param intendedLengths true: the decimal transp lengths (corrections.hrs_transp_lengths); false: what the
///        Fortran transp reads (D-061 F1).
/// @return the rows in the order of mc_hrs*.f:159-498.
inline Table apertureSteps(const HrsSideParams& P, bool intendedLengths) {
    const double z_entr = P.z_entr, z_exit = P.z_exit, h_exit = P.h_exit;
    auto zd = [intendedLengths](int cls) {
        for (const auto& t : transpLengths())
            if (t.cls == cls) return intendedLengths ? t.intended : t.fortran_read;
        throw std::out_of_range("hrs::steps::apertureSteps: class without a transp call");
    };
    constexpr Aperture slant{&outsideDipoleSlant, 0.01861, 12.5, 0., 0.};
    return {{
        // Circular apertures before the slit box (only important for no collimator)
        {"pipe_65", drift(65.686), onTrack(), radius(7.3787), StopCode::SlitHor, 20},                      // Fortran: hrsr/mc_hrsr.f (l.159-168)
        {"pipe_80", drift(80.436 - 65.686), onTrack(), radius(7.4092), StopCode::SlitHor, 21},             // Fortran: hrsr/mc_hrsr.f (l.170-179)
        // Fixed slit (front and back)
        {"slit_ent", drift(z_entr - 80.436), onTrack(), halfGapY(h_entr, y_off), StopCode::SlitHor, 1},    // Fortran: hrsr/mc_hrsr.f (l.184-192)
        {nullptr, samePlane(), onTrack(), halfGapX(v_entr, x_off), StopCode::SlitVert, 2},                 // Fortran: hrsr/mc_hrsr.f (l.193-199)
        {"slit_ext", drift(z_exit - z_entr), onTrack(), halfGapY(h_exit, y_off), StopCode::SlitHor, 3},    // Fortran: hrsr/mc_hrsr.f (l.203-211)
        {nullptr, samePlane(), onTrack(), halfGapX(v_exit, x_off), StopCode::SlitVert, 4},                 // Fortran: hrsr/mc_hrsr.f (l.212-218)
        // Q1
        {"q1_pre", drift(135.064 - z_exit), onTrack(), radius(12.5222), StopCode::Q1In, 22},               // Fortran: hrsr/mc_hrsr.f (l.222-231)
        {"q1_in", driftToClass(1, 135.064), onTrack(), circle(r_Q1), StopCode::Q1In, 5},                   // Fortran: hrsr/mc_hrsr.f (l.235-244)
        {"q1_mid", transp(2, zd(2)), onTrack(), circle(r_Q1), StopCode::Q1Mid, 6},                         // Fortran: hrsr/mc_hrsr.f (l.248-255)
        {"q1_out", transp(3, zd(3)), onTrack(), circle(r_Q1), StopCode::Q1Out, 7},                         // Fortran: hrsr/mc_hrsr.f (l.259-266)
        // Q1 -> Q2
        {"q1_q2_a", drift(300.464 - 253.16), onTrack(), radius(14.9225), StopCode::Q1Out, 23},             // Fortran: hrsr/mc_hrsr.f (l.270-279)
        {"q1_q2_b", drift(314.464 - 300.464), onTrack(), radius(20.9550), StopCode::Q2In, 24},             // Fortran: hrsr/mc_hrsr.f (l.281-290)
        // Q2
        {"q2_in", driftToClass(4, kZtmpQ1Q2), onTrack(), circle(r_Q2), StopCode::Q2In, 8},                 // Fortran: hrsr/mc_hrsr.f (l.294-303)
        {"q2_mid", transp(5, zd(5)), onTrack(), circle(r_Q2), StopCode::Q2Mid, 9},                         // Fortran: hrsr/mc_hrsr.f (l.307-314)
        {"q2_out", transp(6, zd(6)), onTrack(), circle(r_Q2), StopCode::Q2Out, 10},                        // Fortran: hrsr/mc_hrsr.f (l.318-325)
        // Q2 -> D1
        {"q2_d1_a", drift(609.664 - 553.020), onTrack(), radius(30.0073), StopCode::Q2Out, 25},            // Fortran: hrsr/mc_hrsr.f (l.329-338)
        {"q2_d1_b", drift(641.800 - 609.664), onTrack(), radius(30.0073), StopCode::Q2Out, 26},            // Fortran: hrsr/mc_hrsr.f (l.340-349)
        {"q2_d1_c", drift(819.489 - 641.800), onTrack(), rectangle(50.0, 15.0), StopCode::D1In, 27},       // Fortran: hrsr/mc_hrsr.f (l.351-360)
        // D1 (rotated planes): -50 < x < +55, then the slanted edge
        {"d1_in", driftToClass(7, kZtmpQ2D1), rotH(d1_in_ang), halfGapX(52.5, 2.500), StopCode::D1In, 11},  // Fortran: hrsr/mc_hrsr.f (l.364-376)
        {nullptr, samePlane(), keepPlane(), slant, StopCode::D1In, 12},                                    // Fortran: hrsr/mc_hrsr.f (l.377-383)
        {"d1_out", transp(8, zd(8)), rotH(d1_out_ang), halfGapX(52.5, 2.500), StopCode::D1Out, 13},        // Fortran: hrsr/mc_hrsr.f (l.388-399)
        {nullptr, samePlane(), keepPlane(), slant, StopCode::D1Out, 14},                                   // Fortran: hrsr/mc_hrsr.f (l.400-406)
        // D1 -> Q3
        {"d1_q3_a", drift(1745.33546 - 1655.83446), onTrack(), radius(30.3276), StopCode::D1Out, 28},      // Fortran: hrsr/mc_hrsr.f (l.411-420)
        {nullptr, samePlane(), onTrack(), rectangle(50.0, 15.0), StopCode::D1Out, 29},                     // Fortran: hrsr/mc_hrsr.f (l.421-427)
        {"d1_q3_b", drift(1759.00946 - 1745.33546), onTrack(), radius(30.3276), StopCode::Q3In, 30},       // Fortran: hrsr/mc_hrsr.f (l.429-438)
        // Q3
        {"q3_in", driftToClass(9, kZtmpD1Q3), onTrack(), circle(r_Q3), StopCode::Q3In, 15},                // Fortran: hrsr/mc_hrsr.f (l.442-451)
        {"q3_mid", transp(10, zd(10)), onTrack(), circle(r_Q3), StopCode::Q3Mid, 16},                      // Fortran: hrsr/mc_hrsr.f (l.455-462)
        {"q3_out", transp(11, zd(11)), onTrack(), circle(r_Q3), StopCode::Q3Out, 17},                      // Fortran: hrsr/mc_hrsr.f (l.466-473)
        // After Q3; the vacuum window is 15.522 cm before the focal plane (VDC1)
        {"q3_post", drift(2080.38746 - 1997.76446), onTrack(), rectangle(35.56, 17.145), StopCode::Q3Out, 31},   // Fortran: hrsr/mc_hrsr.f (l.477-486)
        {"window", drift(2327.47246 - 2080.38746), onTrack(), rectangle(99.76635, 17.145), StopCode::Q3Out, 32},  // Fortran: hrsr/mc_hrsr.f (l.490-499)
    }};
}

/// @}

}  // namespace steps
}  // namespace hrs
}  // namespace simc

#endif  // SIMC_SPECTROMETERS_HRS_KERNEL_HRSAPERTURESTEPS_H
