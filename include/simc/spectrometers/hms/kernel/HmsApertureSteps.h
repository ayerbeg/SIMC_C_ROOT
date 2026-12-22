/**
 * @file
 * @ingroup spectrometers
 * @brief The HMS aperture tables (task STYLE.R6): hms/mc_hms.f from the target to the detector hut as rows of
 *        optics::aperture::Step (move, aperture plane, aperture, stop counter).
 *
 * KERNEL header. Used by McHms::body (src/spectrometers/hms/McHms.cpp) and by the aperture-free forward chain
 * optics::hmsChain (src/optics/ForwardChains.cpp), which runs the same rows with the tests off. Geometry names:
 * include/simc/spectrometers/hms/HmsGeometry.h. The stepper: include/simc/optics/ApertureChain.h.
 *
 * Order in McHms::body: kEntrance; then either the HMS collimator (mc_hms_coll, code) or kFixedSlit; then kMagnets;
 * then the hut (code). What is not a row: the mock sieve, the collimator stepping, the hut drift (its length is
 * handed to mc_hms_hut), the hut itself and the reconstruction.
 */
#ifndef SIMC_SPECTROMETERS_HMS_KERNEL_HMSAPERTURESTEPS_H
#define SIMC_SPECTROMETERS_HMS_KERNEL_HMSAPERTURESTEPS_H

#include <cmath>

#include "simc/optics/ApertureChain.h"
#include "simc/spectrometers/hms/HmsGeometry.h"
#include "simc/spectrometers/hms/kernel/McHms.h"

namespace simc {
namespace hms {
/// The HMS aperture tables (task STYLE.R6).
namespace steps {

/// @addtogroup spectrometers
/// @{

/// One row of an HMS table.
using Step = optics::aperture::Step<StopCode>;

/// Fortran: hms/mc_hms.f:hit_dipole (l.445-492), the dipole aperture (first quadrant by symmetry, four rectangles, a
/// rounded corner and a slanted piece). hms::hitDipole is this function.
/// @param ap unused (the numbers are the apertures_hms.inc PARAMETERs).
/// @param x tested x [cm].
/// @param y tested y [cm].
/// @return true if (x, y) is OUTSIDE the dipole aperture.
inline bool outsideDipole(const optics::aperture::Aperture& ap, double x, double y) {
    (void)ap;
    using namespace geometry;
    const double x_local = std::fabs(x);   // symmetry: first quadrant only
    const double y_local = std::fabs(y);
    const bool check1 = (x_local <= x_d1) && (y_local <= y_d1);
    const bool check2 = (x_local <= x_d2) && (y_local <= y_d2);
    const bool check3 = (x_local <= x_d3) && (y_local <= y_d3);
    const bool check4 = (x_local <= x_d4) && (y_local <= y_d4);
    // the rounded corner ((x-x_d5)**2 + (y-y_d5)**2 .le. r_d5**2)
    const double dx5 = x_local - x_d5, dy5 = y_local - y_d5;
    const bool check5 = (dx5 * dx5 + dy5 * dy5) <= r_d5 * r_d5;
    // the slanted piece
    const bool check6 = (x_local >= x_d4) && (x_local <= x_d3) && ((y_local - a_d6 * x_local - b_d6) <= 0.0);
    const bool miss_dipole = check1 || check2 || check3 || check4 || check5 || check6;
    return !miss_dipole;
}

/// Fortran: hms/mc_hms.f (l.363-364), the piece interfacing the dipole exit with the vacuum pipes, tested in the
/// rotated D1-exit plane: dx = x - b, dy = y - c; (dx*dx + dy*dy) > a || |y - c| > d.
/// @param ap a = 30.48**2, b = x_offset_pipes, c = y_offset_pipes, d = 20.5232.
/// @param x tested x [cm].
/// @param y tested y [cm].
/// @return true if outside.
inline bool outsideDipoleExitPipe(const optics::aperture::Aperture& ap, double x, double y) {
    const double ddx = x - ap.b, ddy = y - ap.c;
    return ((ddx * ddx + ddy * ddy) > ap.a) || (std::fabs(y - ap.c) > ap.d);
}

using namespace optics::aperture;   // the row builders (drift, transp, circle, ...)
using namespace geometry;           // HmsGeometry.h

/// The dipole aperture (hit_dipole).
inline constexpr Aperture dipole{&outsideDipole, 0., 0., 0., 0.};

/// Front of the fixed slit / collimator (no test here: the collimator choice follows). mc_hms.f:201-202.
inline constexpr Step kEntrance[] = {
    {"coll_ent", drift(z_entr), onTrack(), noTest(), StopCode::Success},   // Fortran: hms/mc_hms.f (l.201-202)
};

/// The fixed-slit (HMS-100 octagon) tests at the front and back of the collimator (using_HMScoll off or not a pion /
/// muon). mc_hms.f:225-253.
inline constexpr Step kFixedSlit[] = {
    {nullptr, samePlane(), onTrack(), halfGapY(h_entr, y_off), StopCode::SlitHor},   // Fortran: hms/mc_hms.f (l.225-228)
    {nullptr, samePlane(), onTrack(), halfGapX(v_entr, x_off), StopCode::SlitVert},  // Fortran: hms/mc_hms.f (l.229-232)
    {nullptr, samePlane(), onTrack(), octagon(v_entr, h_entr, x_off, y_off), StopCode::SlitOct},   // Fortran: hms/mc_hms.f (l.233-236)
    {"coll_ext", drift(z_exit - z_entr), onTrack(), halfGapY(h_exit, y_off), StopCode::SlitHor},   // Fortran: hms/mc_hms.f (l.240-245)
    {nullptr, samePlane(), onTrack(), halfGapX(v_exit, x_off), StopCode::SlitVert},  // Fortran: hms/mc_hms.f (l.246-249)
    {nullptr, samePlane(), onTrack(), octagon(v_exit, h_exit, x_off, y_off), StopCode::SlitOct},   // Fortran: hms/mc_hms.f (l.250-253)
};

/// Q1, Q2, Q3, D1 and the vacuum pipes after the dipole, to z_dip3 (mc_hms.f:256-396).
inline constexpr Step kMagnets[] = {
    {"q1_in", driftToClass(1, z_exit), onTrack(), circle(r_Q1), StopCode::Q1In},   // Fortran: hms/mc_hms.f (l.258-264)
    {"q1_mid", transp(2, zd_q1mid), onTrack(), circle(r_Q1), StopCode::Q1Mid},     // Fortran: hms/mc_hms.f (l.268-272)
    {"q1_out", transp(3, zd_q1out), onTrack(), circle(r_Q1), StopCode::Q1Out},     // Fortran: hms/mc_hms.f (l.276-280)
    {"q2_in", driftToClass(4, 0.), onTrack(), circle(r_Q2), StopCode::Q2In},              // Fortran: hms/mc_hms.f (l.284-290)
    {"q2_mid", transp(5, zd_q2mid), onTrack(), circle(r_Q2), StopCode::Q2Mid},     // Fortran: hms/mc_hms.f (l.294-298)
    {"q2_out", transp(6, zd_q2out), onTrack(), circle(r_Q2), StopCode::Q2Out},     // Fortran: hms/mc_hms.f (l.302-306)
    {"q3_in", driftToClass(7, 0.), onTrack(), circle(r_Q3), StopCode::Q3In},              // Fortran: hms/mc_hms.f (l.310-316)
    {"q3_mid", transp(8, zd_q3mid), onTrack(), circle(r_Q3), StopCode::Q3Mid},     // Fortran: hms/mc_hms.f (l.320-324)
    {"q3_out", transp(9, zd_q3out), onTrack(), circle(r_Q3), StopCode::Q3Out},     // Fortran: hms/mc_hms.f (l.328-332)
    {"d1_in", driftToClass(10, 0.), rotH(d1_in_ang), dipole, StopCode::D1In},             // Fortran: hms/mc_hms.f (l.337-346)
    {"d1_out", transp(11, zd_d1), rotH(d1_out_ang), dipole, StopCode::D1Out},     // Fortran: hms/mc_hms.f (l.351-358)
    {nullptr, samePlane(), keepPlane(), {&outsideDipoleExitPipe, 30.48 * 30.48, x_offset_pipes, y_offset_pipes, 20.5232}, StopCode::D1Out},   // Fortran: hms/mc_hms.f (l.363-367)
    {"pipe1", drift(z_dip1), onTrack(), offsetCircleR2(1145.518, x_offset_pipes, y_offset_pipes), StopCode::D1Out},   // Fortran: hms/mc_hms.f (l.371-376)
    {"pipe2", drift(z_dip2 - z_dip1), onTrack(), offsetCircleR2(1512.2299, x_offset_pipes, y_offset_pipes), StopCode::D1Out},   // Fortran: hms/mc_hms.f (l.382-387)
    {"pipe3", drift(z_dip3 - z_dip2), onTrack(), offsetCircleR2(2162.9383, x_offset_pipes, y_offset_pipes), StopCode::D1Out},   // Fortran: hms/mc_hms.f (l.391-396)
};

/// @}

}  // namespace steps
}  // namespace hms
}  // namespace simc

#endif  // SIMC_SPECTROMETERS_HMS_KERNEL_HMSAPERTURESTEPS_H
