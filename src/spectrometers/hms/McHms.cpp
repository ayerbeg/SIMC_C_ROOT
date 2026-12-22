// src/spectrometers/hms/McHms.cpp — see include/simc/spectrometers/hms/kernel/McHms.h (kernel).
// mc_hms (mc_hms.f) and hit_dipole. The collimator is in McHmsColl.cpp, the detector hut in McHmsHut.cpp, the
// ISpectrometer plug-in in HmsSpectrometer.cpp.
#include "simc/spectrometers/hms/kernel/McHms.h"

#include "simc/core/DataPath.h"
#include "simc/core/SimcConstants.h"
#include "simc/spectrometers/hms/HmsGeometry.h"
#include "simc/spectrometers/hms/kernel/HmsApertureSteps.h"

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

// Fortran: mc_hms.f:hit_dipole (l.445-492). Returns .true. if the point is OUTSIDE the dipole aperture. The expression
// is the aperture predicate of the step table (HmsApertureSteps.h).
bool hitDipole(double x, double y) { return steps::outsideDipole(steps::dipole, x, y); }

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
    // The aperture chain (ApertureChain.h) over the tables of HmsApertureSteps.h.
    optics::aperture::ChainState chain{eng, spectr, t, pathlen, &d, log_};

    // Check front of fixed slit (mc_hms.f:201-202).
    optics::aperture::run(steps::kEntrance, chain);

    // SECTION ADDED FOR HMS COLLIMATOR (mc_hms.f:206-254)
    if (in.using_HMScoll && (d.m2 > 100.0 * 100.0) && (d.m2 < 200.0 * 200.0)) {   // pions/muons
        const bool Hcollsuccess = mcHmsColl(d, in.p_spec, pathlen, rng);
        if (!Hcollsuccess) {
            saveCollSuccess_ = 1.5;   // COMMON /save_coll/, never read in SIMC (D-037 F10)
            return stop(StopCode::Coll);
        }
    } else if (const steps::Step* s = optics::aperture::run(steps::kFixedSlit, chain)) {   // apertures at front and back
        return stop(s->stop);
    }

    // Q1, Q2, Q3, D1 and the vacuum pipes after the dipole (mc_hms.f:256-396).
    if (const steps::Step* s = optics::aperture::run(steps::kMagnets, chain)) return stop(s->stop);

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

