// src/spectrometers/calo/CaloSpectrometer.cpp — see include/simc/spectrometers/calo/CaloSpectrometer.h.
// The ISpectrometer plug-in "calo" (arm codes 7/8: a bare calorimeter at drift_to_cal from the target, the NPS-type
// photon detector) around the kernel calo::McCalo: no magnets, a drift to the calorimeter face and its acceptance.
#include "simc/spectrometers/calo/CaloSpectrometer.h"

#include "simc/core/Registry.h"
#include "simc/core/RunSetup.h"
#include "simc/core/SimcParameters.h"
#include "simc/spectrometers/calo/kernel/McCalo.h"

namespace simc {
namespace calo {

CaloSpectrometer::CaloSpectrometer() : k_(std::make_unique<McCalo>()) {}
CaloSpectrometer::~CaloSpectrometer() = default;

void CaloSpectrometer::configure(const Json& config, const RunSetup& setup) {
    drift_ = setup.spectrometers.drift_to_cal;   // dbase.f:1104 (default 0.0)
    ctau_ = setup.reaction.ctau;
    side_ = setup.arms.p.code;      // spect_side: unused by mc_calo (D-062 G7)
    if (!config.is_object()) return;
    if (config.contains("drift_to_cal")) drift_ = config.at("drift_to_cal").get<double>();
    if (config.contains("ctau")) ctau_ = config.at("ctau").get<double>();
}

void CaloSpectrometer::init(const StageContext& ctx) { k_->setCorrections(ctx.setup.corrections); }

const std::map<std::string, long>& CaloSpectrometer::stopCounters() const {
    spectrometers::FillCounterMap(cntMap_, k_->counters(), [](int s) { return counterName(s); });
    return cntMap_;
}

// simc.f:1557-1563 (hadron arm, no pi0), 1519-1522/1536-1539 (each pi0 photon), 1761-1765 (electron arm)
SpecResult CaloSpectrometer::transport(const SpecInput& in, IRandom& rng) {
    McCaloInput a;
    a.p_spec = in.p_spec;
    a.th_spec = in.th_spec;
    a.dpp = in.delta;
    a.x = in.x;
    a.y = in.y;
    a.z = in.z;
    a.dxdz = in.dxdz;
    a.dydz = in.dydz;
    a.m2 = in.m2;
    a.ms_flag = in.ms_flag;
    a.wcs_flag = in.wcs_flag;
    a.decay_flag = in.decay_flag;
    a.frx = in.raster_frx;
    a.fry = in.raster_fry;
    a.pathlen = in.pathlen_start;
    a.spect_side = side_;
    a.drift_to_cal = drift_;
    a.ctau = ctau_;
    a.decdist = 0.0;
    a.Mh2_final = in.m2;
    const McCaloResult k = k_->mcCalo(a, rng);

    SpecResult r;
    r.ok = k.ok_spec;
    r.stop_reason = k.stop == StopCode::Success ? std::string() : std::string(counterName(k.stop));
    if (r.ok) {
        r.x_fp = k.x_fp;
        r.dx_fp = k.dx_fp;
        r.y_fp = k.y_fp;
        r.dy_fp = k.dy_fp;
    }
    // the arguments are returned unchanged (no reconstruction, mc_calo.f:167)
    r.delta_recon = k.dpp;
    r.dxdz_recon = k.dxdz;
    r.dydz_recon = k.dydz;
    r.y_recon = k.y;
    r.pathlen = k.pathlen;
    r.m2_final = k.m2;
    r.decay_distance = k.decdist;
    r.Mh2_final = k.Mh2_final;
    return r;   // resolution_factor: not written by mc_calo (D-062 G7)
}

}  // namespace calo
}  // namespace simc

SIMC_REGISTER(simc::ISpectrometer, "calo", simc::calo::CaloSpectrometer)
