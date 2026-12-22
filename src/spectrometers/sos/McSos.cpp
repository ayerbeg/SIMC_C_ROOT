// src/spectrometers/sos/McSos.cpp — see include/simc/spectrometers/sos/kernel/McSos.h (kernel).
// mc_sos (sos/mc_sos.f). The detector hut is in McSosHut.cpp, the ISpectrometer plug-in in SosSpectrometer.cpp.
#include "simc/spectrometers/sos/kernel/McSos.h"

#include "simc/core/DataPath.h"
#include "simc/core/SimcConstants.h"
#include "simc/spectrometers/sos/SosGeometry.h"
#include "simc/spectrometers/sos/kernel/SosApertureSteps.h"

#include <cmath>
#include <iostream>
#include <stdexcept>

#include "simc/stages/IRandom.h"


namespace simc {
namespace sos {

namespace {

// Geometry (apertures_sos.inc, mc_sos.f PARAMETERs, transp lengths, aperture-plane angles):
// include/simc/spectrometers/sos/SosGeometry.h
using namespace geometry;
using constants::pi;   // constants.inc (used by the mock sieve only)

const char* const kNames[kNumCounters + 1] = {"",        "trials",   "slit_hor", "slit_vert", "slit_oct",
                                              "quad_in", "quad_mid", "quad_out", "bm01_in",   "bm01_out",
                                              "bm02_in", "bm02_out", "exit",     "hut",       "dc1",
                                              "dc2",     "scin",     "cal",      "successes"};

}  // namespace

const char* counterName(int idx) {
    if (idx < 1 || idx > kNumCounters) throw std::out_of_range("sos::counterName: bad index");
    return kNames[idx];
}

std::string McSos::defaultMatrixDir() { return simc::DataDir("matrices/simc_fortran"); }

McSos::McSos()
    : eng_(std::make_shared<optics::CosyEngine>()), mat_(std::make_unique<material::SimcMaterial>()), layers_(LayerTable()), matrixDir_(defaultMatrixDir()),
      log_(&std::cout) {}

void McSos::setMaterialModel(std::unique_ptr<IMaterialModel> m) {
    if (!m) throw std::invalid_argument("McSos::setMaterialModel: null model");
    mat_ = std::move(m);
    mat_->setLog(log_);
}

void McSos::setLog(std::ostream* os) {
    log_ = os;
    mat_->setLog(os);
    eng_->setLog(os);
}

// Fortran: mc_sos.f:155-160 (first_time_here: transp_init, n_classes must be 10)
void McSos::ensureForward() {
    if (eng_->hasForward(spectr)) return;
    const int n_classes = eng_->initForward(spectr, matrixDir_);
    if (n_classes != 10) throw simc::FortranStop("MC_SOS, wrong number of transport classes");
}

// Fortran: mc_sos_recon.f:70-102 (firsttime block)
void McSos::ensureRecon() {
    if (!eng_->hasRecon(spectr)) eng_->initRecon(spectr, matrixDir_);
}

// Fortran: mc_sos.f:mc_sos (l.1-394)
McSosResult McSos::mcSos(const McSosInput& in, IRandom& rng) {
    McSosResult r;
    // The in/out arguments start at the caller's values (Fortran arguments are passed by reference).
    r.dpp = in.dpp;
    r.y = in.y;
    r.dxdz = in.dxdz;
    r.dydz = in.dydz;
    r.pathlen = in.pathlen;
    // Initialize ok_spec to .false., reset decay flag (mc_sos.f:115-117)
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
    cnt_.count(StopCode::Trials);
    r.stop = body(in, r, d, rng);
    // label 500: copy back the COMMON / argument variables the Fortran modifies in place
    r.m2 = d.m2;
    r.decdist = d.decdist;
    r.Mh2_final = d.Mh2_final;
    return r;
}

// Fortran: sos/mc_sos.f:mc_sos (l.115-390), the body up to label 500
StopCode McSos::body(const McSosInput& in, McSosResult& r, optics::DecayState& d, IRandom& rng) {
    optics::Track& t = track_;   // COMMON /track/
    double xt, yt;
    xt = in.th_spec;   // avoid 'unused variable' error for th_spec (mc_sos.f:118)

    // Force particles to go through the sieve slit holes, for mock sieve option (mc_sos.f:122-137).
    if (useSieve_) {
        xt = in.x + z_entr * r.dxdz;   // project to collimator
        yt = in.y + z_entr * r.dydz;
        xt = 1.524 * std::round(xt / 1.524);   // shift to nearest hole (nint: half away from zero)
        if (std::fabs(yt) < 1.524) {
            yt = 1.016 * std::round(yt / 1.016);   // middle 3 holes
        } else {
            yt = yt / std::fabs(yt) * (2.54 * std::round((std::fabs(yt) - 1.016) / 2.54) + 1.016);   // outer holes
        }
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

    // Fixed slit, quadrupole, BM01, BM02, exit flange, aperture and window (mc_sos.f:167-347): the aperture chain
    // (ApertureChain.h) over the table of SosApertureSteps.h.
    optics::aperture::ChainState chain{eng, spectr, t, pathlen, &d, log_};
    if (const steps::Step* s = optics::aperture::run(steps::kAll, chain)) return stop(s->stop);

    // If we get this far, the particle is in the hut.
    cnt_.count(StopCode::Hut);
    r.reached_hut = true;

    // and track through the detector hut (mc_sos.f:368-370)
    const StopCode hutCode = mcSosHut(d, in, r, -3.206267e0, rng);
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

}  // namespace sos
}  // namespace simc
