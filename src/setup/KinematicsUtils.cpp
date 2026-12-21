// src/setup/KinematicsUtils.cpp — see include/simc/setup/KinematicsUtils.h.
// Small kinematic helpers shared by the set-up, the reactions and the spectrometer stage: the conversion between the
// spectrometer slopes (xptar, yptar) and the physics angles (theta, phi) in both directions, and the Lorentz boost
// of loren.f.
//
// Bit-for-bit ports (the Fortran is compiled with -fdefault-real-8: every literal is a double;
// x**2 is x*x; expressions are evaluated left to right as written). No FMA contraction is
// assumed on either side (x86-64 baseline, no -march).
#include "simc/setup/KinematicsUtils.h"

#include <algorithm>
#include <cmath>
#include <iomanip>

#include "simc/core/SimcConstants.h"

namespace simc {

namespace {
using constants::pi;   // constants.inc pi
}

// Fortran: event.f:physics_angles (l.1572-1616)
void PhysicsAngles(double theta0, double phi0, double dx, double dy, double& theta, double& phi,
                   std::ostream* log) {
    const double costh = std::cos(theta0);
    const double sinth = std::sin(theta0);
    const double sinph = std::sin(phi0);
    const double cosph = std::cos(phi0);
    const double r = std::sqrt(1.0 + dx * dx + dy * dy);

    if (std::abs(cosph) > 0.0001) {   // phi not at +/- pi/2 (event.f:1596-1599)
        if (log) {
            *log << " theta,phi will be incorrect if phi0 <> pi/2 or 3*pi/2\n";
            *log << std::setprecision(17) << " phi0=   " << phi0 << "      =   " << phi0 * 180 / pi
                 << "      degrees\n";
        }
    }

    // the ray direction is (dx, dy, 1)/r in the spectrometer frame, rotated by theta0 about the arm's phi0 axis
    const double tmp = (costh - dy * sinth * sinph) / r;
    if (std::abs(tmp) > 1 && log) *log << " tmp=" << std::setprecision(17) << tmp << "\n";
    theta = std::acos((costh - dy * sinth * sinph) / r);
    if (dx != 0.0) {
        phi = std::atan((dy * costh + sinth * sinph) / dx);   // gives -90 to 90 deg.
        if (phi <= 0) phi = phi + pi;                        // make 0 to 180 deg.
        if (sinph < 0.) phi = phi + pi;                      // add pi to phi for HMS
    } else {
        phi = phi0;
    }
}

// Fortran: event.f:spectrometer_angles (l.1618-1647)
// FORTRAN-QUIRK(D-012 F1): dy = sqrt(1/c^2 - 1 - dx^2) is ~3e-9 instead of 0 when the true dy is 0 (kept).
void SpectrometerAngles(double theta0, double phi0, double& dx, double& dy, double theta, double phi,
                        const CompatPolicy& corr) {
    const double x = std::sin(theta) * std::cos(phi);
    const double y = std::sin(theta) * std::sin(phi);
    const double z = std::cos(theta);
    const double x0 = std::sin(theta0) * std::cos(phi0);
    const double y0 = std::sin(theta0) * std::sin(phi0);
    const double z0 = std::cos(theta0);

    // project the direction onto the spectrometer frame: dx, dy are the slopes relative to the central ray
    const double cos_dtheta = x * x0 + y * y0 + z * z0;
    dx = x / cos_dtheta;
    // FORTRAN-BUG(D-028 F2, D-012 F1): original Fortran event.f:1641: `dy = sqrt(1/cos_dtheta**2-1.-dx**2)`;
    // corrected because for a true dy ~ 0 the argument is rounding noise and can be slightly negative, which gives
    // dy = NaN: the event then carries NaN in every hadron-arm recon/focal-plane value, passes every aperture (NaN
    // comparisons are false) and is counted with a finite weight (one such event in reference/runs/eep_h_K2_norad_A).
    // The argument is clamped to >= 0 (dy = 0, the exact value). corr.spectrometer_angles_clamp = false keeps the NaN.
    const double dy2 = 1 / (cos_dtheta * cos_dtheta) - 1. - dx * dx;
    dy = std::sqrt(corr.spectrometer_angles_clamp ? std::max(dy2, 0.0) : dy2);

    const double y_event = y / cos_dtheta;   // projected to plane perp. to spectrometer.
    if (y_event < y0) dy = -dy;
}

// Fortran: loren.f:loren (l.1-26). Boost of the four-vector (e; x, y, z) by velocity (bx, by, bz) with gamma gam.
LorenResult Loren(double gam, double bx, double by, double bz, double e, double x, double y, double z) {
    LorenResult r;
    const double gam1 = gam * gam / (1. + gam);
    r.ef1 = gam * (e - bx * x - by * y - bz * z);
    r.pxf = (1 + gam1 * (bx * bx)) * x + gam1 * bx * (by * y + bz * z) - gam * bx * e;
    r.pyf = (1 + gam1 * (by * by)) * y + gam1 * by * (bx * x + bz * z) - gam * by * e;
    r.pzf = (1 + gam1 * (bz * bz)) * z + gam1 * bz * (by * y + bx * x) - gam * bz * e;
    r.pf1 = std::sqrt(r.pxf * r.pxf + r.pyf * r.pyf + r.pzf * r.pzf);
    return r;
}

}  // namespace simc
