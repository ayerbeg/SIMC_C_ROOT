// src/spectrometers/sos/McSos.cpp — see include/simc/spectrometers/sos/kernel/McSos.h (kernel).
// mc_sos (sos/mc_sos.f). The detector hut is in McSosHut.cpp, the ISpectrometer plug-in in SosSpectrometer.cpp.
#include "simc/spectrometers/sos/kernel/McSos.h"

#include "simc/core/DataPath.h"
#include "simc/core/SimcConstants.h"
#include "simc/spectrometers/sos/SosGeometry.h"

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
    double zdrift;

    // Check front of fixed slit (mc_sos.f:167-180).
    zdrift = z_entr;
    optics::project(t, zdrift, pathlen, &d);
    if (std::fabs(t.ys) > h_entr) return stop(StopCode::SlitHor);
    if (std::fabs(t.xs) > v_entr) return stop(StopCode::SlitVert);
    if (std::fabs(t.xs) > (-v_entr / h_entr * std::fabs(t.ys) + 3 * v_entr / 2)) return stop(StopCode::SlitOct);

    // Check back of fixed slit, at about 1.325 meter (mc_sos.f:184-197)
    zdrift = z_exit - z_entr;
    optics::project(t, zdrift, pathlen, &d);
    if (std::fabs(t.ys) > h_exit) return stop(StopCode::SlitHor);
    if (std::fabs(t.xs) > v_exit) return stop(StopCode::SlitVert);
    if (std::fabs(t.xs) > (-v_exit / h_exit * std::fabs(t.ys) + 3 * v_exit / 2)) return stop(StopCode::SlitOct);

    // Go to quad IN mag bound. (150 cm from target) (mc_sos.f:202-208)
    if (!eng.adrift(spectr, 1) && log_) *log_ << " Transformation #1 is NOT a drift\n";
    zdrift = eng.driftdist(spectr, 1) - z_exit;
    optics::project(t, zdrift, pathlen, &d);   // project and decay
    if ((t.xs * t.xs + t.ys * t.ys) > r2_quad) return stop(StopCode::QuadIn);

    // Go to quad midplane.
    eng.transp(spectr, 2, t, zd_quad_mid, pathlen, &d);
    if ((t.xs * t.xs + t.ys * t.ys) > r2_quad) return stop(StopCode::QuadMid);

    // Go to quad OUT mag boundary.
    eng.transp(spectr, 3, t, zd_quad_out, pathlen, &d);
    if ((t.xs * t.xs + t.ys * t.ys) > r2_quad) return stop(StopCode::QuadOut);

    // Go to BM01 IN magnetic boundary. Find intersection with rotated aperture plane (mc_sos.f:228-238).
    eng.transp(spectr, 4, t, zd_bm01_in, pathlen, &d);
    xt = t.xs;
    yt = t.ys;
    optics::rotateHaxis(t, bm01_in_ang, xt, yt, corrections());
    if ((yt > w_bm01) || (-yt > (w_bm01 - 0.05 * 2.54)) || (-xt > t_bm01_in) || (-xt < b_bm01_in))
        return stop(StopCode::Bm01In);

    // Go to BM01 OUT magnetic boundary (mc_sos.f:243-251).
    eng.transp(spectr, 5, t, zd_bm01_out, pathlen, &d);
    xt = t.xs;
    yt = t.ys;
    optics::rotateHaxis(t, bm01_out_ang, xt, yt, corrections());
    if ((std::fabs(yt) > w_bm01) || (-xt > t_bm01_out) || (-xt < b_bm01_out)) return stop(StopCode::Bm01Out);

    // Go to BM02 IN magnetic boundary (mc_sos.f:256-264).
    eng.transp(spectr, 6, t, zd_bm02_in, pathlen, &d);
    xt = t.xs;
    yt = t.ys;
    optics::rotateHaxis(t, bm02_in_ang, xt, yt, corrections());
    if ((std::fabs(yt) > w_bm02) || (-xt > t_bm02_in) || (-xt < b_bm02_in)) return stop(StopCode::Bm02In);

    // Go to BM02 OUT magnetic boundary (mc_sos.f:269-277).
    eng.transp(spectr, 7, t, zd_bm02_out, pathlen, &d);
    xt = t.xs;
    yt = t.ys;
    optics::rotateHaxis(t, bm02_out_ang, xt, yt, corrections());
    if ((std::fabs(yt) > w_bm02) || (-xt > t_bm02_out) || (-xt < b_bm02_out)) return stop(StopCode::Bm02Out);

    // Current (may 99) SOS model: MEs to the old exit flange (mc_sos.f:307-316). The aperture plane is rotated by 45
    // degrees (a 57-degree call is commented out, l.310).
    eng.transp(spectr, 8, t, zd_exit, pathlen, &d);   // old flange
    xt = t.xs;
    yt = t.ys;
    optics::rotateHaxis(t, exit_ang, xt, yt, corrections());
    if ((std::fabs(yt) > w_exit) || (-xt > t_exit) || (-xt < b_exit)) return stop(StopCode::Exit);

    // Go to aperture at -10.84 cm (from -55.18 to -10.84 is 44.34 cm), mc_sos.f:326-333.
    // Aperture is +/- 18.6944cm wide at top, +/- 10.998 cm wide at bottom, and +/- 37.694 cm tall.
    eng.transp(spectr, 9, t, zd_aperture, pathlen, &d);   // new aperture
    const double tmpwidth = 10.998 + 0.10209 * (t.xs + 37.694);
    if ((std::fabs(t.xs) > 37.694) || std::fabs(t.ys) > tmpwidth) return stop(StopCode::Exit);

    // Go to window at -3.22 cm (from -10.84 to -3.22 is 7.62 cm), mc_sos.f:339-347.
    // FORTRAN-DIFF-CANDIDATE(D-060, D-061 F2): a straight line WITHOUT project (the project call is commented out, l.337):
    // no pathlength, no decay check over these 7.62 cm, zs unchanged; the hut then starts at -3.206267 (mc_sos.f:349-360
    // "WE REALLY NEED TO FIX THIS UP"). Question: should pathlen include the 7.62 cm (FP path / time of flight)?
    t.xs = t.xs + 7.62 * t.dxdzs;
    t.ys = t.ys + 7.62 * t.dydzs;
    // DC1 is +/-32cm (offset by ~8cm(at the moment), so this is almost non-cut.
    if ((std::fabs(t.xs) > 38.1) || std::fabs(t.ys) > 12.7) return stop(StopCode::Exit);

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
