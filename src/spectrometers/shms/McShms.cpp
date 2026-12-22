// src/spectrometers/shms/McShms.cpp — see include/simc/spectrometers/shms/kernel/McShms.h (kernel). The ISpectrometer
// plug-in is in ShmsSpectrometer.cpp.
// mc_shms (mc_shms.f), the ISpectrometer glue and the registration. Collimator: McShmsColl.cpp, hut: McShmsHut.cpp.
#include "simc/spectrometers/shms/kernel/McShms.h"

#include "simc/core/DataPath.h"
#include "simc/core/SimcConstants.h"
#include "simc/core/SpectrometerId.h"
#include "simc/spectrometers/shms/ShmsGeometry.h"
#include "simc/spectrometers/shms/kernel/ShmsApertureSteps.h"

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

#include "simc/stages/IRandom.h"
#include "ShmsHutConstants.h"


namespace simc {
namespace shms {

namespace {

// Geometry (apertures_shms.inc, mc_shms.f PARAMETERs, rotated aperture planes):
// include/simc/spectrometers/shms/ShmsGeometry.h
using namespace geometry;
using constants::pi;   // constants.inc

const char* const kNamesArr[kNumSlots + 1] = {
    "",        "trials",  "successes", "targ_hor", "targ_vert", "targ_oct", "slit_hor", "slit_vert", "slit_oct",
    "hb_in",   "hb_men",  "hb_mex",    "hb_out",   "q1_in",     "q1_men",   "q1_mid",   "q1_mex",    "q1_out",
    "q2_in",   "q2_men",  "q2_mid",    "q2_mex",   "q2_out",    "q3_in",    "q3_men",   "q3_mid",    "q3_mex",
    "q3_out",  "D1_in",   "D1_flr",    "D1_men",   "D1_mid1",   "D1_mid2",  "D1_mid3",  "D1_mid4",   "D1_mid5",
    "D1_mid6", "D1_mid7", "D1_mex",    "D1_out",   "BP_in",     "BP_out",   "hut",      "dc1",       "dc2",
    "cer1",    "cer2",    "s1",        "s2",       "s3",        "cal",      "stop_id",  "coll"};

}  // namespace

const char* const ShmsTrace::kNames[ShmsTrace::kN] = {
    "hb_in", "hb_men", "hb_mex", "hb_out", "q1_in", "q1_men", "q1_mid", "q1_mex", "q1_out", "q2_in", "q2_men",
    "q2_mid", "q2_mex", "q2_out", "q3_in", "q3_men", "q3_mid", "q3_mex", "q3_out", "d_in", "d_flr", "d_men",
    "d_m1", "d_m2", "d_m3", "d_m4", "d_m5", "d_m6", "d_m7", "d_mex", "d_out"};

const char* counterName(int idx) {
    if (idx < 1 || idx > kNumSlots) throw std::out_of_range("shms::counterName: bad index");
    return kNamesArr[idx];
}

std::string McShms::defaultMatrixDir() { return simc::DataDir("matrices/simc_fortran"); }

McShms::McShms()
    : eng_(std::make_shared<optics::CosyEngine>()), mat_(std::make_unique<material::SimcMaterial>()), layers_(LayerTable()), matrixDir_(defaultMatrixDir()),
      log_(&std::cout) {}

void McShms::setMaterialModel(std::unique_ptr<IMaterialModel> m) {
    if (!m) throw std::invalid_argument("McShms::setMaterialModel: null model");
    mat_ = std::move(m);
    mat_->setLog(log_);
}

void McShms::setLog(std::ostream* os) {
    log_ = os;
    mat_->setLog(os);
    eng_->setLog(os);
}

// Fortran: mc_shms.f:335-347 (first_time_here)
// FORTRAN-BUG(D-025/D-032): original Fortran mc_shms.f:335-340: `if (first_time_here) then; if (spectr.eq.5) then ...
// else; write(6,*) 'LSA tune no longer in use!'; stop` -- the check runs only on the first call; corrected because a
// later call with another spectr would run on maps that were never loaded. Checked on every call (both modes; the
// Fortran cannot run such a configuration at all, and the input already rejects the retired arm code).
void McShms::ensureForward(int spectr) {
    if (!Is(spectr, SpectrometerId::SHMS)) {
        if (log_) *log_ << " LSA tune no longer in use!\n";
        throw simc::FortranStop("mc_shms: spectr = " + std::to_string(spectr) + " (LSA tune no longer in use!)");
    }
    if (eng_->hasForward(spectr)) return;
    const int n_classes = eng_->initForward(spectr, matrixDir_);
    if (n_classes != 32) throw simc::FortranStop("Bender-SHMS, wrong number of transport classes");
}

// Fortran: mc_shms_recon.f firsttime block
void McShms::ensureRecon(int spectr) {
    if (!eng_->hasRecon(spectr)) eng_->initRecon(spectr, matrixDir_);
}

// Fortran: mc_shms.f:mc_shms (l.1-1108)
McShmsResult McShms::mcShms(const McShmsInput& in, IRandom& rng) {
    McShmsResult r;
    // The in/out arguments start at the caller's values (Fortran arguments are passed by reference).
    r.dpp = in.dpp;
    r.y = in.y;
    r.dxdz = in.dxdz;
    r.dydz = in.dydz;
    r.pathlen = in.pathlen;
    // mc_shms.f:257-258: cer_flag = .true., vac_flag = .false. (ShmsNgcMode::Ngc); task MSC.1c (iii) makes the slot a
    // detector-configuration key ("detectors": {"shms": {"ngc": {"mode"}}})
    cerFlag_ = (ngcMode_ == ShmsNgcMode::Ngc);
    vacFlag_ = (ngcMode_ == ShmsNgcMode::Vacuum);
    cnt_.set(StopCode::StopIdSlot, 0);   // stop_id = 0
    r.ok_spec = false;
    optics::DecayState d;
    d.decay_flag = in.decay_flag;
    d.dflag = false;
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
    r.stop_id = static_cast<int>(cnt_[StopCode::StopIdSlot]);
    r.m2 = d.m2;
    r.decdist = d.decdist;
    r.Mh2_final = d.Mh2_final;
    return r;
}

// Fortran: shms/mc_shms.f:mc_shms (l.257-1102), the body up to label 500
StopCode McShms::body(const McShmsInput& in, McShmsResult& r, optics::DecayState& d, IRandom& rng) {
    optics::Track& t = track_;
    ShmsTrace& tr = trace_;
    double xt, yt, zdrift;
    xt = in.th_spec;   // avoid 'unused variable' error for th_spec (mc_shms.f:265)
    // spec(1:58) = -100000. (spec_ntuple): the spec array is never output — not ported.

    // Sieve in front of HB (mc_shms.f:276-288)
    if (use2Sieve_) {
        const double z_slit = zd_hbin;
        xt = in.x + z_slit * r.dxdz;
        yt = in.y + z_slit * r.dydz;
        xt = 2.5 * std::round(xt / 2.5);   // nint: half away from zero
        yt = 1.64 * std::round(yt / 1.64);
        const double rt = 0.3 * std::sqrt(rng.uniform());
        const double tht = 2 * pi * rng.uniform();
        xt = xt + rt * std::cos(tht);
        yt = yt + rt * std::sin(tht);
        r.dxdz = (xt - in.x) / z_slit;
        r.dydz = (yt - in.y) / z_slit;
    }
    // Mock sieve slit at the collimator (mc_shms.f:293-315)
    if (useSieve_) {
        const double z_slit = zd_hbin + zd_hbmen + zd_hbmex + zd_hbout + z_entr;
        xt = in.x + z_slit * r.dxdz;
        yt = in.y + z_slit * r.dydz;
        xt = 2.5 * std::round(xt / 2.5);
        yt = 1.64 * std::round(yt / 1.64);
        const double rt = 0.3 * std::sqrt(rng.uniform());
        const double tht = 2 * pi * rng.uniform();
        xt = xt + rt * std::cos(tht);
        yt = yt + rt * std::sin(tht);
        r.dxdz = (xt - in.x) / z_slit;
        r.dydz = (yt - in.y) / z_slit;
    }

    // particle momentum
    t.dpps = in.dpp;
    d.ph = in.p_spec * (1. + t.dpps / 100.);

    t.xs = in.x;
    t.ys = in.y;
    t.zs = in.z;
    t.dxdzs = r.dxdz;
    t.dydzs = r.dydz;

    // Read in transport coefficients (first_time_here; spectr must be 5).
    const int spectr = in.spectr;
    ensureForward(spectr);
    optics::CosyEngine& eng = *eng_;
    double& pathlen = r.pathlen;
    auto project = [&](double z) { optics::project(t, z, pathlen, &d); };
    // The aperture chain (ApertureChain.h) over the tables of ShmsApertureSteps.h. Each row records its tested (xt, yt)
    // in the ShmsTrace slot of its plane before the test; a failed row stops with its counter and stop_id.
    optics::aperture::ChainState chain{eng, spectr, t, pathlen, &d, log_};
    auto traceRow = [&tr](const steps::Step& row, const optics::aperture::ChainState& s) {
        if (row.trace >= 0) {
            tr.x[row.trace] = s.xt;
            tr.y[row.trace] = s.yt;
        }
        return true;
    };
    auto runRows = [&](const auto& rows) { return optics::aperture::run(rows, chain, true, traceRow); };
    auto stopAt = [&](const steps::Step& row) { return row.tag ? stop(row.stop, row.tag) : stop(row.stop); };

    // HB (mc_shms.f:414-498)
    if (skipHb_) {
        zdrift = zd_hbin + zd_hbmen + zd_hbmex + zd_hbout;
        project(zdrift);
    } else if (const steps::Step* s = runRows(steps::kHorizontalBender)) {
        return stopAt(*s);
    }

    // GH collimator routine including pion/muon scattering (mc_shms.f:503-568)
    if (in.using_SHMScoll && (d.m2 > 100.0 * 100.0) && (d.m2 < 200.0 * 200.0)) {
        zdrift = z_entr;
        project(zdrift);
        const bool Scollsuccess = mcShmsColl(d, in.p_spec, pathlen, rng);
        if (!Scollsuccess) {
            saveCollSuccess_ = 1.5;   // COMMON /save_coll/, never read in SIMC (D-037 F10)
            return stop(StopCode::Coll);   // stop_id stays 0
        }
    } else if (useColl_) {
        // FORTRAN-QUIRK: the collimator stops leave stop_id = 0 (tag 0 in kCollimator)
        if (const steps::Step* s = runRows(steps::kCollimator)) return stopAt(*s);
    }

    // Q1 entrance (mc_shms.f:573-587; the drift starts at the back of the use_coll collimator), then Q1, Q2, Q3 and D1
    // (mc_shms.f:593-1031)
    if (const steps::Step* s = useColl_ ? runRows(steps::kQ1EntryAfterColl) : runRows(steps::kQ1Entry))
        return stopAt(*s);
    if (const steps::Step* s = runRows(steps::kMagnets)) return stopAt(*s);

    // Transport to the hut (not all the way to the focal plane), mc_shms.f:1037-1047
    if (cerFlag_) {
        zdrift = zd_fp + hut::hcer_1_zentrance;   // 307.95 cm to fp - 291.7 cm to Cer entrance
    } else {
        if (vacFlag_) {
            zdrift = zd_fp + hut::hcer_1_zexit;
        } else {
            zdrift = zd_fp + hut::hcer_1_zentrance;
        }
    }
    project(zdrift);

    // If we get this far, the particle is in the hut.
    cnt_.count(StopCode::Hut);
    r.reached_hut = true;
    tr.xs_fp = t.xs;
    tr.ys_fp = t.ys;
    tr.dxdzs_fp = t.dxdzs;
    tr.dydzs_fp = t.dydzs;

    // and track through the detector hut (zinit = 0.0, unused by mc_shms_hut)
    const StopCode hutCode = mcShmsHut(d, in, r, 0.0, rng);
    if (hutCode != StopCode::Success) return hutCode;

    t.xs = r.x_fp;
    t.ys = r.y_fp;
    t.dxdzs = r.dx_fp;
    t.dydzs = r.dy_fp;

    // Reconstruct target quantities.
    ensureRecon(spectr);
    const ReconTarget tgt = eng.recon(spectr, t, in.fry);

    r.dpp = tgt.delta;
    r.dxdz = tgt.dxdz;
    r.dydz = tgt.dydz;
    r.y = tgt.y;
    r.ok_spec = true;
    cnt_.count(StopCode::Successes);
    return StopCode::Success;
}

}  // namespace shms
}  // namespace simc

