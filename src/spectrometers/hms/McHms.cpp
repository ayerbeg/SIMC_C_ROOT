// src/spectrometers/hms/McHms.cpp — see include/simc/spectrometers/hms/kernel/McHms.h (kernel).
// mc_hms (mc_hms.f) and hit_dipole. The collimator is in McHmsColl.cpp, the detector hut in McHmsHut.cpp, the
// ISpectrometer plug-in in HmsSpectrometer.cpp.
#include "simc/spectrometers/hms/kernel/McHms.h"

#include "simc/core/DataPath.h"
#include "simc/core/SimcConstants.h"
#include "simc/spectrometers/hms/HmsGeometry.h"

#include <cmath>
#include <iostream>
#include <stdexcept>

#include "simc/stages/IRandom.h"


namespace simc {
namespace hms {

namespace {

// Geometry (apertures_hms.inc, mc_hms.f PARAMETERs, transp lengths): include/simc/spectrometers/hms/HmsGeometry.h
using namespace geometry;
using constants::pi;   // constants.inc

const char* const kNames[kNumCounters + 1] = {"",       "trials", "slit_hor", "slit_vert", "slit_oct", "Q1_in",
                                              "Q1_mid", "Q1_out", "Q2_in",    "Q2_mid",    "Q2_out",   "Q3_in",
                                              "Q3_mid", "Q3_out", "D1_in",    "D1_out",    "hut",      "dc1",
                                              "dc2",    "scin",   "cal",      "successes", "coll"};

}  // namespace

const char* counterName(int idx) {
    if (idx < 1 || idx > kNumCounters) throw std::out_of_range("hms::counterName: bad index");
    return kNames[idx];
}

// Fortran: mc_hms.f:hit_dipole (l.445-492). Returns .true. if the point is OUTSIDE the dipole aperture.
bool hitDipole(double x, double y) {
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

std::string McHms::defaultMatrixDir() { return simc::DataDir("matrices/simc_fortran"); }

McHms::McHms()
    : eng_(std::make_shared<optics::CosyEngine>()), mat_(std::make_unique<material::SimcMaterial>()), layers_(LayerTable()), matrixDir_(defaultMatrixDir()),
      log_(&std::cout) {}

void McHms::setMaterialModel(std::unique_ptr<IMaterialModel> m) {
    if (!m) throw std::invalid_argument("McHms::setMaterialModel: null model");
    mat_ = std::move(m);
    mat_->setLog(log_);
}

void McHms::setLog(std::ostream* os) {
    log_ = os;
    mat_->setLog(os);
    eng_->setLog(os);
}

// Fortran: mc_hms.f:185-190 (first_time_here: transp_init, n_classes must be 12)
void McHms::ensureForward() {
    if (eng_->hasForward(spectr)) return;
    const int n_classes = eng_->initForward(spectr, matrixDir_);
    if (n_classes != 12) throw simc::FortranStop("MC_HMS, wrong number of transport classes");
}

// Fortran: mc_hms_recon.f firsttime block
void McHms::ensureRecon() {
    if (!eng_->hasRecon(spectr)) eng_->initRecon(spectr, matrixDir_);
}

// Fortran: mc_hms.f:mc_hms (l.1-441)
McHmsResult McHms::mcHms(const McHmsInput& in, IRandom& rng) {
    McHmsResult r;
    // The in/out arguments start at the caller's values (Fortran arguments are passed by reference).
    r.dpp = in.dpp;
    r.y = in.y;
    r.dxdz = in.dxdz;
    r.dydz = in.dydz;
    r.pathlen = in.pathlen;
    // Initialize ok_spec to .false., reset decay flag (mc_hms.f:150-152)
    r.ok_spec = false;
    optics::DecayState d;
    d.decay_flag = in.decay_flag;
    d.dflag = false;   // particle has not decayed yet
    d.m2 = in.m2;
    d.ctau = in.ctau;
    d.decdist = in.decdist;
    d.Mh2_final = in.Mh2_final;
    d.rng = &rng;
    d.decay_drift_parent_slopes = corrections().decay_drift_parent_slopes;   // D-037 F7 (project.f)
    d.decay_pi_k_only = corrections().decay_pi_k_only;                       // D-037 F9 (project.f)
    d.trace = transportTrace_;
    if (transportTrace_) transportTrace_->reset();
    if (collTrace_) collTrace_->reset();
    cnt_.count(StopCode::Trials);
    r.stop = body(in, r, d, rng);
    // label 500: copy back the COMMON / argument variables the Fortran modifies in place
    r.m2 = d.m2;
    r.decdist = d.decdist;
    r.Mh2_final = d.Mh2_final;
    return r;
}

// Fortran: hms/mc_hms.f:mc_hms (l.150-437), the body up to label 500
StopCode McHms::body(const McHmsInput& in, McHmsResult& r, optics::DecayState& d, IRandom& rng) {
    optics::Track& t = track_;   // COMMON /track/
    double xt, yt;
    xt = in.th_spec;   // avoid 'unused variable' error for th_spec (mc_hms.f:153)

    // Force particles to go through the sieve slit holes, for mock sieve option (mc_hms.f:157-168).
    if (useSieve_) {
        xt = in.x + z_entr * r.dxdz;   // project to collimator
        yt = in.y + z_entr * r.dydz;
        xt = 2.540 * std::round(xt / 2.54);   // shift to nearest hole (nint: half away from zero)
        yt = 1.524 * std::round(yt / 1.524);
        const double rt = 0.254 * std::sqrt(rng.uniform());   // distance from center of hole (r=2.54mm)
        const double tht = 2 * pi * rng.uniform();              // angle of offset
        xt = xt + rt * std::cos(tht);
        yt = yt + rt * std::sin(tht);
        r.dxdz = (xt - in.x) / z_entr;   // force to correct angle
        r.dydz = (yt - in.y) / z_entr;
    }

    // Save spectrometer coordinates.
    t.xs = in.x;
    t.ys = in.y;
    t.zs = in.z;
    t.dxdzs = r.dxdz;
    t.dydzs = r.dydz;

    // particle momentum
    t.dpps = in.dpp;
    d.ph = in.p_spec * (1. + t.dpps / 100.);   // p

    // Read in transport coefficients.
    ensureForward();

    optics::CosyEngine& eng = *eng_;
    double& pathlen = r.pathlen;
    double zdrift;

    // Check front of fixed slit.
    zdrift = z_entr;
    optics::project(t, zdrift, pathlen, &d);   // project and decay

    // SECTION ADDED FOR HMS COLLIMATOR (mc_hms.f:206-254)
    if (in.using_HMScoll && (d.m2 > 100.0 * 100.0) && (d.m2 < 200.0 * 200.0)) {   // pions/muons
        const bool Hcollsuccess = mcHmsColl(d, in.p_spec, pathlen, rng);
        if (!Hcollsuccess) {
            saveCollSuccess_ = 1.5;   // COMMON /save_coll/, never read in SIMC (D-037 F10)
            return stop(StopCode::Coll);
        }
    } else {   // just apertures at front and back
        if (std::fabs(t.ys - y_off) > h_entr) return stop(StopCode::SlitHor);
        if (std::fabs(t.xs - x_off) > v_entr) return stop(StopCode::SlitVert);
        if (std::fabs(t.xs - x_off) > (-v_entr / h_entr * std::fabs(t.ys - y_off) + 3 * v_entr / 2))
            return stop(StopCode::SlitOct);

        // Check back of fixed slit.
        zdrift = z_exit - z_entr;
        optics::project(t, zdrift, pathlen, &d);
        if (std::fabs(t.ys - y_off) > h_exit) return stop(StopCode::SlitHor);
        if (std::fabs(t.xs - x_off) > v_exit) return stop(StopCode::SlitVert);
        if (std::fabs(t.xs - x_off) > (-v_exit / h_exit * std::fabs(t.ys - y_off) + 3 * v_exit / 2))
            return stop(StopCode::SlitOct);
    }

    // Go to Q1 IN mag bound. Drift rather than using COSY matrices
    if (!eng.adrift(spectr, 1) && log_) *log_ << " Transformation #1 is NOT a drift\n";
    zdrift = eng.driftdist(spectr, 1) - z_exit;
    optics::project(t, zdrift, pathlen, &d);
    if ((t.xs * t.xs + t.ys * t.ys) > r_Q1 * r_Q1) return stop(StopCode::Q1In);

    // Check aperture at 2/3 of Q1.
    eng.transp(spectr, 2, t, zd_q1mid, pathlen, &d);
    if ((t.xs * t.xs + t.ys * t.ys) > r_Q1 * r_Q1) return stop(StopCode::Q1Mid);

    // Go to Q1 OUT mag boundary.
    eng.transp(spectr, 3, t, zd_q1out, pathlen, &d);
    if ((t.xs * t.xs + t.ys * t.ys) > r_Q1 * r_Q1) return stop(StopCode::Q1Out);

    // Go to Q2 IN mag bound.
    if (!eng.adrift(spectr, 4) && log_) *log_ << " Transformation #4 is NOT a drift\n";
    zdrift = eng.driftdist(spectr, 4);
    optics::project(t, zdrift, pathlen, &d);
    if ((t.xs * t.xs + t.ys * t.ys) > r_Q2 * r_Q2) return stop(StopCode::Q2In);

    // Check aperture at 2/3 of Q2.
    eng.transp(spectr, 5, t, zd_q2mid, pathlen, &d);
    if ((t.xs * t.xs + t.ys * t.ys) > r_Q2 * r_Q2) return stop(StopCode::Q2Mid);

    // Go to Q2 OUT mag boundary.
    eng.transp(spectr, 6, t, zd_q2out, pathlen, &d);
    if ((t.xs * t.xs + t.ys * t.ys) > r_Q2 * r_Q2) return stop(StopCode::Q2Out);

    // Go to Q3 IN mag bound.
    if (!eng.adrift(spectr, 7) && log_) *log_ << " Transformation #7 is NOT a drift\n";
    zdrift = eng.driftdist(spectr, 7);
    optics::project(t, zdrift, pathlen, &d);
    if ((t.xs * t.xs + t.ys * t.ys) > r_Q3 * r_Q3) return stop(StopCode::Q3In);

    // Check aperture at 2/3 of Q3.
    eng.transp(spectr, 8, t, zd_q3mid, pathlen, &d);
    if ((t.xs * t.xs + t.ys * t.ys) > r_Q3 * r_Q3) return stop(StopCode::Q3Mid);

    // Go to Q3 OUT mag boundary.
    eng.transp(spectr, 9, t, zd_q3out, pathlen, &d);
    if ((t.xs * t.xs + t.ys * t.ys) > r_Q3 * r_Q3) return stop(StopCode::Q3Out);

    // Go to D1 IN magnetic boundary, find intersection with rotated aperture plane.
    if (!eng.adrift(spectr, 10) && log_) *log_ << " Transformation #10 is NOT a drift\n";
    zdrift = eng.driftdist(spectr, 10);
    optics::project(t, zdrift, pathlen, &d);
    xt = t.xs;
    yt = t.ys;
    optics::rotateHaxis(t, d1_in_ang, xt, yt, corrections());
    if (hitDipole(xt, yt)) return stop(StopCode::D1In);

    // Go to D1 OUT magnetic boundary.
    eng.transp(spectr, 11, t, zd_d1, pathlen, &d);
    xt = t.xs;
    yt = t.ys;
    optics::rotateHaxis(t, d1_out_ang, xt, yt, corrections());
    if (hitDipole(xt, yt)) return stop(StopCode::D1Out);

    // Vacuum pipes following the dipole. First the odd piece interfacing with the dipole itself (mc_hms.f:363)
    {
        const double ddx = xt - x_offset_pipes, ddy = yt - y_offset_pipes;
        if (((ddx * ddx + ddy * ddy) > 30.48 * 30.48) || (std::fabs(yt - y_offset_pipes) > 20.5232))
            return stop(StopCode::D1Out);
    }

    // Check the exit of the 26.65 inch pipe
    zdrift = z_dip1;
    optics::project(t, zdrift, pathlen, &d);
    {
        const double ddx = t.xs - x_offset_pipes, ddy = t.ys - y_offset_pipes;
        if ((ddx * ddx + ddy * ddy) > 1145.518) return stop(StopCode::D1Out);
    }

    // check exit of long (117 inch) pipe
    zdrift = z_dip2 - z_dip1;
    optics::project(t, zdrift, pathlen, &d);
    {
        const double ddx = t.xs - x_offset_pipes, ddy = t.ys - y_offset_pipes;
        if ((ddx * ddx + ddy * ddy) > 1512.2299) return stop(StopCode::D1Out);
    }

    // lastly check the exit of the last piece of pipe. 45.5 inches long, 30.62 dia.
    zdrift = z_dip3 - z_dip2;
    optics::project(t, zdrift, pathlen, &d);
    {
        const double ddx = t.xs - x_offset_pipes, ddy = t.ys - y_offset_pipes;
        if ((ddx * ddx + ddy * ddy) > 2162.9383) return stop(StopCode::D1Out);
    }

    // If we get this far, the particle is in the hut.
    cnt_.count(StopCode::Hut);
    r.reached_hut = true;

    // and track through the detector hut
    if (!eng.adrift(spectr, 12) && log_) *log_ << " Transformation #12 is NOT a drift\n";
    zdrift = eng.driftdist(spectr, 12) - z_dip3;   // distance left to go
    const StopCode hutCode = mcHmsHut(d, in, r, -zdrift, rng);
    if (hutCode != StopCode::Success) return hutCode;   // (.not.ok) goto 500

    // replace xs,ys,... with 'tracked' quantities.
    t.xs = r.x_fp;
    t.ys = r.y_fp;
    t.dxdzs = r.dx_fp;
    t.dydzs = r.dy_fp;

    // Reconstruct target quantities.
    ensureRecon();
    const ReconTarget rec = eng.recon(spectr, t, in.fry);

    // Fill output to return to main code
    r.dpp = rec.delta;
    r.dxdz = rec.dxdz;
    r.dydz = rec.dydz;
    r.y = rec.y;

    r.ok_spec = true;
    cnt_.count(StopCode::Successes);
    return StopCode::Success;
}

}  // namespace hms
}  // namespace simc

