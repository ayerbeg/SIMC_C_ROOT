// src/spectrometers/calo/McCalo.cpp — see include/simc/spectrometers/calo/kernel/McCalo.h (kernel).
// mc_calo (calo/mc_calo.f): straight-line drift of a photon or charged particle to the calorimeter face, the
// rectangular acceptance of the block array, optional smearing, and the trivial reconstruction (mc_calo_recon.f).
#include "simc/spectrometers/calo/kernel/McCalo.h"

#include <cmath>
#include <stdexcept>

#include "simc/stages/IRandom.h"

namespace simc {
namespace calo {

namespace {
// mc_calo.f:31-34
constexpr double h_entr = 30.75;   // calorimeter 1/2 width: (30 blocks * 2.05 cm)/2.0
constexpr double v_entr = 36.9;    // calorimeter 1/2 height: (36 blocks * 2.05 cm)/2.0
const char* const kNames[kNumCounters + 1] = {"", "trials", "slit_hor", "slit_vert", "successes"};
}  // namespace

const char* counterName(int idx) {
    if (idx < 1 || idx > kNumCounters) throw std::out_of_range("calo::counterName: bad index");
    return kNames[idx];
}

// Fortran: calo/mc_calo_recon.f (l.1-60)
ReconTarget mcCaloRecon(const optics::Track& t, double fry, double delta_y, double delta_z, double drift_to_cal) {
    ReconTarget r;
    r.delta = t.dpps;                                              // delta_p
    r.dxdz = (t.xs - fry) / (drift_to_cal - delta_z);              // delta_phi
    r.dydz = (t.ys - delta_y) / (drift_to_cal - delta_z);          // delta_t
    r.y = -100.;                                                   // y_tgt
    return r;
}

// Fortran: calo/mc_calo.f:mc_calo (l.1-191)
McCaloResult McCalo::mcCalo(const McCaloInput& in, IRandom& rng) {
    McCaloResult r;
    // The in/out arguments start at the caller's values; mc_calo never changes dpp, y, dxdz, dydz (mc_calo.f:167).
    r.dpp = in.dpp;
    r.y = in.y;
    r.dxdz = in.dxdz;
    r.dydz = in.dydz;
    r.pathlen = in.pathlen;
    optics::Track& t = track_;   // COMMON /track/
    // ctheta = cos(th_spec), stheta = sin(th_spec) (l.111-112): unused
    r.ok_spec = false;
    optics::DecayState d;
    d.decay_flag = in.decay_flag;
    d.dflag = false;   // particle has not decayed yet
    d.m2 = in.m2;
    d.ctau = in.ctau;
    d.decdist = in.decdist;
    d.Mh2_final = in.Mh2_final;
    d.rng = &rng;
    d.decay_drift_parent_slopes = corr_.decay_drift_parent_slopes;   // D-037 F7 (project.f)
    d.decay_pi_k_only = corr_.decay_pi_k_only;                       // D-037 F9 (project.f)
    cnt_.count(StopCode::Trials);

    t.xs = in.x;
    t.ys = in.y;
    t.zs = in.z;
    t.dxdzs = in.dxdz;
    t.dydzs = in.dydz;
    t.dpps = in.dpp;
    d.ph = in.p_spec * (1. + t.dpps / 100.);   // p

    const double zdrift = in.drift_to_cal;
    optics::project(t, zdrift, r.pathlen, &d);
    if (std::fabs(t.ys) > h_entr) {
        r.stop = cnt_.stop(StopCode::SlitHor);
    } else if (std::fabs(t.xs) > v_entr) {
        r.stop = cnt_.stop(StopCode::SlitVert);
    } else {
        r.x_fp = t.xs;
        r.y_fp = t.ys;
        r.dx_fp = t.dxdzs;
        r.dy_fp = t.dydzs;
        // (mc_calo.f:167: the call of mc_calo_recon is commented out; dpp, dxdz, dydz, y are returned unchanged)
        r.ok_spec = true;
        cnt_.count(StopCode::Successes);
    }
    // label 500
    r.m2 = d.m2;
    r.decdist = d.decdist;
    r.Mh2_final = d.Mh2_final;
    return r;
}

}  // namespace calo
}  // namespace simc
