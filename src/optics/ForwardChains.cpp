// src/optics/ForwardChains.cpp — see include/simc/optics/ForwardChains.h.
// Aperture-free forward transport target -> focal plane for the HMS and SHMS (the drift/map/rotation sequence of
// mc_hms.f and mc_shms.f with every aperture test removed), and pure COSY chains. Used by the L1 tests and the optics
// diagnostics to check the maps independently of the acceptance; a callback sees the track at every plane.
#include "simc/optics/ForwardChains.h"

#include "simc/core/SpectrometerId.h"
#include "simc/optics/ApertureChain.h"
#include "simc/spectrometers/hms/HmsGeometry.h"
#include "simc/spectrometers/hms/kernel/HmsApertureSteps.h"
#include "simc/spectrometers/shms/ShmsGeometry.h"
#include "simc/spectrometers/shms/kernel/ShmsApertureSteps.h"

namespace simc {
namespace optics {

namespace {

// Runs aperture-table rows with the tests off (task STYLE.R6) and reports every named plane to the callback, with the
// (xt, yt) the kernel's aperture test of that plane uses. Rows without a plane name (further tests in the same plane)
// are not reported. Returns false if the callback stopped the chain.
struct TableRunner {
    aperture::ChainState s;
    const ChainCallback& cb;
    bool stopped{false};
    template <class Rows>
    bool run(const Rows& rows) {
        if (stopped) return false;
        auto onRow = [this](const auto& row, const aperture::ChainState& st) {
            if (!row.plane || !cb) return true;
            return cb(ChainStep{row.plane, st.t, st.pathlen, st.xt, st.yt});
        };
        if (aperture::run(rows, s, false, onRow)) stopped = true;
        return !stopped;
    }
    // the last step (to the focal plane), outside the tables
    bool fp(double zdrift) {
        if (stopped) return false;
        project(s.t, zdrift, s.pathlen, s.decay);
        if (cb && !cb(ChainStep{"fp", s.t, s.pathlen, s.t.xs, s.t.ys})) stopped = true;
        return !stopped;
    }
};

}  // namespace

// Fortran: hms/mc_hms.f:201-413, apertures removed: the rows of HmsApertureSteps.h (fixed-slit branch) with the tests
// off, then the drift to the focal plane (mc_hms.f:413).
bool hmsChain(CosyEngine& eng, Track& t, double& pathlen, const ChainCallback& cb, DecayState* decay) {
    using namespace hms::geometry;
    TableRunner r{{eng, spectr, t, pathlen, decay}, cb};
    return r.run(hms::steps::kEntrance) && r.run(hms::steps::kFixedSlit) && r.run(hms::steps::kMagnets) &&
           r.fp(eng.driftdist(spectr, 12) - z_dip3);
}

// Fortran: shms/mc_shms.f:322-1047 (use_coll, no skip_hb), apertures removed: the rows of ShmsApertureSteps.h with the
// tests off, then the drift zd_fp to the focal plane.
bool shmsChain(CosyEngine& eng, Track& t, double& pathlen, const ChainCallback& cb, DecayState* decay) {
    using namespace shms::geometry;
    constexpr int spectr = 5;
    TableRunner r{{eng, spectr, t, pathlen, decay}, cb};
    return r.run(shms::steps::kHorizontalBender) && r.run(shms::steps::kCollimator) &&
           r.run(shms::steps::kQ1EntryAfterColl) && r.run(shms::steps::kMagnets) && r.fp(zd_fp);
}

// zd passed to transp by mc_hms.f / mc_shms.f for magnet classes (reference driver drv_chain.f:zdm); values from
// HmsGeometry.h / ShmsGeometry.h.
double mcMagnetZd(int spectr, int k) {
    if (Is(spectr, SpectrometerId::HMS)) {
        using namespace hms::geometry;
        switch (k) {
            case 2: return zd_q1mid;
            case 3: return zd_q1out;
            case 5: return zd_q2mid;
            case 6: return zd_q2out;
            case 8: return zd_q3mid;
            case 9: return zd_q3out;
            case 11: return zd_d1;
            default: return 0.;
        }
    }
    if (Is(spectr, SpectrometerId::SHMS)) {
        using namespace shms::geometry;
        if (k == 3) return zd_hbmex;
        if (k == 7) return zd_q1mid;
        if (k == 8) return zd_q1mex;
        if (k == 12) return zd_q2mid;
        if (k == 13) return zd_q2mex;
        if (k == 17) return zd_q3mid;
        if (k == 18) return zd_q3mex;
        if (k >= 23 && k <= 29) return zd_d1mid;
        if (k == 30) return zd_d1mex;
    }
    return 0.;
}

void cosyChain(CosyEngine& eng, int spectr, Track& t, double& pathlen) {
    const int n = eng.nClasses(spectr);
    for (int k = 1; k <= n; ++k) {
        const double zd = eng.adrift(spectr, k) ? eng.driftdist(spectr, k) : mcMagnetZd(spectr, k);
        eng.transp(spectr, k, t, zd, pathlen, nullptr);
    }
}

std::vector<ChainStep> collectHmsChain(CosyEngine& eng, Track t) {
    std::vector<ChainStep> v;
    double path = 0;
    hmsChain(eng, t, path, [&](const ChainStep& s) {
        v.push_back(s);
        return true;
    });
    return v;
}

std::vector<ChainStep> collectShmsChain(CosyEngine& eng, Track t) {
    std::vector<ChainStep> v;
    double path = 0;
    shmsChain(eng, t, path, [&](const ChainStep& s) {
        v.push_back(s);
        return true;
    });
    return v;
}

}  // namespace optics
}  // namespace simc
