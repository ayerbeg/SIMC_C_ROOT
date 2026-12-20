// src/optics/ForwardChains.cpp — see include/simc/optics/ForwardChains.h.
// Aperture-free forward transport target -> focal plane for the HMS and SHMS (the drift/map/rotation sequence of
// mc_hms.f and mc_shms.f with every aperture test removed), and pure COSY chains. Used by the L1 tests and the optics
// diagnostics to check the maps independently of the acceptance; a callback sees the track at every plane.
#include "simc/optics/ForwardChains.h"

#include "simc/core/SpectrometerId.h"
#include "simc/spectrometers/hms/HmsGeometry.h"
#include "simc/spectrometers/shms/ShmsGeometry.h"

namespace simc {
namespace optics {

namespace {

struct Stepper {
    Track& t;
    double& pathlen;
    const ChainCallback& cb;
    bool stopped{false};
    bool rec(const char* name, double xt, double yt) {
        if (stopped) return false;
        ChainStep s{name, t, pathlen, xt, yt};
        if (cb && !cb(s)) stopped = true;
        return !stopped;
    }
    bool rec(const char* name) { return rec(name, t.xs, t.ys); }
};

}  // namespace

// Fortran: hms/mc_hms.f:201-413, apertures removed. Geometry: HmsGeometry.h (the constants of the kernel McHms.cpp).
bool hmsChain(CosyEngine& eng, Track& t, double& pathlen, const ChainCallback& cb, DecayState* decay) {
    using namespace hms::geometry;
    Stepper s{t, pathlen, cb};
    double xt, yt;

    project(t, z_entr, pathlen, decay);                              // front of fixed slit
    if (!s.rec("coll_ent")) return false;
    project(t, z_exit - z_entr, pathlen, decay);                     // back of fixed slit
    if (!s.rec("coll_ext")) return false;
    project(t, eng.driftdist(spectr, 1) - z_exit, pathlen, decay);   // Q1 IN mag bound
    if (!s.rec("q1_in")) return false;
    eng.transp(spectr, 2, t, zd_q1mid, pathlen, decay);
    if (!s.rec("q1_mid")) return false;
    eng.transp(spectr, 3, t, zd_q1out, pathlen, decay);
    if (!s.rec("q1_out")) return false;
    project(t, eng.driftdist(spectr, 4), pathlen, decay);
    if (!s.rec("q2_in")) return false;
    eng.transp(spectr, 5, t, zd_q2mid, pathlen, decay);
    if (!s.rec("q2_mid")) return false;
    eng.transp(spectr, 6, t, zd_q2out, pathlen, decay);
    if (!s.rec("q2_out")) return false;
    project(t, eng.driftdist(spectr, 7), pathlen, decay);
    if (!s.rec("q3_in")) return false;
    eng.transp(spectr, 8, t, zd_q3mid, pathlen, decay);
    if (!s.rec("q3_mid")) return false;
    eng.transp(spectr, 9, t, zd_q3out, pathlen, decay);
    if (!s.rec("q3_out")) return false;
    project(t, eng.driftdist(spectr, 10), pathlen, decay);            // D1 IN
    xt = t.xs;
    yt = t.ys;
    rotateHaxis(t, d1_in_ang, xt, yt, eng.fortranCompat());
    if (!s.rec("d1_in", xt, yt)) return false;
    eng.transp(spectr, 11, t, zd_d1, pathlen, decay);                 // D1 OUT
    xt = t.xs;
    yt = t.ys;
    rotateHaxis(t, d1_out_ang, xt, yt, eng.fortranCompat());
    if (!s.rec("d1_out", xt, yt)) return false;
    project(t, z_dip1, pathlen, decay);
    if (!s.rec("pipe1")) return false;
    project(t, z_dip2 - z_dip1, pathlen, decay);
    if (!s.rec("pipe2")) return false;
    project(t, z_dip3 - z_dip2, pathlen, decay);
    if (!s.rec("pipe3")) return false;
    project(t, eng.driftdist(spectr, 12) - z_dip3, pathlen, decay);   // to the focal plane (mc_hms.f:413)
    return s.rec("fp");
}

// Fortran: shms/mc_shms.f:322-1047 (use_coll, no skip_hb), apertures removed. Geometry: ShmsGeometry.h (the constants
// of the kernel McShms.cpp).
bool shmsChain(CosyEngine& eng, Track& t, double& pathlen, const ChainCallback& cb, DecayState* decay) {
    using namespace shms::geometry;
    constexpr int spectr = 5;
    Stepper s{t, pathlen, cb};
    double xt, yt;
    auto vrot = [&](const RotatedPlane& pl) {
        xt = t.xs;
        yt = t.ys;
        rotateVaxis(t, pl.ang, xt, yt, eng.fortranCompat());
        yt = yt + pl.off;
    };
    auto hrot = [&](const RotatedPlane& pl) {
        xt = t.xs;
        yt = t.ys;
        rotateHaxis(t, pl.ang, xt, yt, eng.fortranCompat());
        xt = xt + pl.off;
    };
    // HB
    project(t, zd_hbin, pathlen, decay);
    vrot(hb_in);
    if (!s.rec("hb_in", xt, yt)) return false;
    project(t, zd_hbmen, pathlen, decay);
    vrot(hb_men);
    if (!s.rec("hb_men", xt, yt)) return false;
    eng.transp(spectr, 3, t, zd_hbmex, pathlen, decay);
    vrot(hb_mex);
    if (!s.rec("hb_mex", xt, yt)) return false;
    project(t, zd_hbout, pathlen, decay);
    vrot(hb_out);
    if (!s.rec("hb_out", xt, yt)) return false;
    // collimator (use_coll)
    project(t, z_entr, pathlen, decay);
    if (!s.rec("coll_ent")) return false;
    project(t, z_thick, pathlen, decay);
    if (!s.rec("coll_ext")) return false;
    // Q1
    project(t, zd_q1in - z_entr - z_thick, pathlen, decay);
    if (!s.rec("q1_in")) return false;
    project(t, zd_q1men, pathlen, decay);
    if (!s.rec("q1_men")) return false;
    eng.transp(spectr, 7, t, zd_q1mid, pathlen, decay);
    if (!s.rec("q1_mid")) return false;
    eng.transp(spectr, 8, t, zd_q1mex, pathlen, decay);
    if (!s.rec("q1_mex")) return false;
    project(t, zd_q1out, pathlen, decay);
    if (!s.rec("q1_out")) return false;
    // Q2
    project(t, zd_q2in, pathlen, decay);
    if (!s.rec("q2_in")) return false;
    project(t, zd_q2men, pathlen, decay);
    if (!s.rec("q2_men")) return false;
    eng.transp(spectr, 12, t, zd_q2mid, pathlen, decay);
    if (!s.rec("q2_mid")) return false;
    eng.transp(spectr, 13, t, zd_q2mex, pathlen, decay);
    if (!s.rec("q2_mex")) return false;
    project(t, zd_q2out, pathlen, decay);
    if (!s.rec("q2_out")) return false;
    // Q3
    project(t, zd_q3in, pathlen, decay);
    if (!s.rec("q3_in")) return false;
    project(t, zd_q3men, pathlen, decay);
    if (!s.rec("q3_men")) return false;
    eng.transp(spectr, 17, t, zd_q3mid, pathlen, decay);
    if (!s.rec("q3_mid")) return false;
    eng.transp(spectr, 18, t, zd_q3mex, pathlen, decay);
    if (!s.rec("q3_mex")) return false;
    project(t, zd_q3out, pathlen, decay);
    if (!s.rec("q3_out")) return false;
    // D1
    project(t, zd_q3d1trans, pathlen, decay);
    if (!s.rec("d1_in")) return false;
    project(t, zd_d1flare, pathlen, decay);
    hrot(d1_flr);
    if (!s.rec("d1_flr", xt, yt)) return false;
    project(t, zd_d1men, pathlen, decay);
    hrot(d1_men);
    if (!s.rec("d1_men", xt, yt)) return false;
    static const char* const midNames[7] = {"d1_m1", "d1_m2", "d1_m3", "d1_m4", "d1_m5", "d1_m6", "d1_m7"};
    for (int i = 0; i < 7; ++i) {   // classes 23..29
        eng.transp(spectr, 23 + i, t, zd_d1mid, pathlen, decay);
        hrot(d1_mid[i]);
        if (!s.rec(midNames[i], xt, yt)) return false;
    }
    eng.transp(spectr, 30, t, zd_d1mex, pathlen, decay);
    hrot(d1_mex);
    if (!s.rec("d1_mex", xt, yt)) return false;
    project(t, zd_d1out, pathlen, decay);
    hrot(d1_out);
    if (!s.rec("d1_out", xt, yt)) return false;
    project(t, zd_fp, pathlen, decay);
    return s.rec("fp");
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
