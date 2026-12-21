// src/spectrometers/shms/McShmsHut.cpp
// Fortran: shms/mc_shms_hut.f:mc_shms_hut (l.1-458) — the SHMS detector hut: heavy-gas Cherenkov (or vacuum pipe /
// helium bag, unreachable: mc_shms sets cer_flag = .true. on every call), two drift chambers (lfit), S1 (x,y),
// noble-gas Cherenkov, S2 (x,y), calorimeter; use_det_cut = .true. (every detector cut stops the ray).
// The final `close (unit=chan)` (l.455) has no counterpart. The real*4 `spec` array is not ported (never output).
#include <cmath>

#include "ShmsHutConstants.h"
#include "simc/spectrometers/shms/kernel/ShmsLayers.h"
#include "simc/optics/Lfit.h"
#include "simc/spectrometers/shms/kernel/McShms.h"
#include "simc/stages/IRandom.h"

namespace simc {
namespace shms {

using namespace hut;

namespace {
constexpr double nsig_max = 99.0e0;
constexpr bool use_det_cut = true;   // mc_shms_hut.f:66
}  // namespace

// Fortran: shms/mc_shms_hut.f:mc_shms_hut (l.1-458)
StopCode McShms::mcShmsHut(optics::DecayState& d, const McShmsInput& in, McShmsResult& r, double /*zinit (unused)*/,
                           IRandom& rng) {
    optics::Track& t = track_;
    double& pathlen = r.pathlen;
    // Task MSC.1: every call names its layer (ShmsLayers.h); radw = the layer's thickness/radlen (thin) or
    // drift/radlen (drift), the Fortran expressions unless the layer is overridden (JSON "detectors").
    const material::LayerStack& L = layers_;
    auto musc = [&](int layer) {   // musc(m2,p,radw,dydzs,dxdzs)
        if (!in.ms_flag) return;
        const MuscAngles s = mat_->muscLayer(L.spec(layer), d.m2, d.ph, L.radw(layer), {t.dydzs, t.dxdzs}, rng);
        t.dydzs = s.dth;
        t.dxdzs = s.dph;
    };
    auto muscExt = [&](int layer, double drift) {   // musc_ext(m2,p,radw,drift,dydzs,dxdzs,ys,xs)
        if (!in.ms_flag) return;
        const MuscExtRay s = mat_->muscExtLayer(L.spec(layer), d.m2, d.ph, L.radw(layer, drift), drift,
                                                {t.dydzs, t.dxdzs, t.ys, t.xs}, rng);
        t.dydzs = s.dph;
        t.dxdzs = s.dth;
        t.ys = s.y;
        t.xs = s.x;
    };
    auto project = [&](double drift) { optics::project(t, drift, pathlen, &d); };
    // stop with stop_id; with use_det_cut = .false. the Fortran would only count and continue
    auto hutStop = [&](StopCode code, int id) { return stop(code, id); };

    // Initialize (mc_shms_hut.f:74-88); hdc_del_plane is a local variable here (not a PARAMETER)
    const double hdc_del_plane = hdc_thick + hdc_wire_thick + hdc_cath_thick;
    const double resmult = 1.0;
    r.resmult = resmult;
    float xdc[12], ydc[12], zdc[12];
    for (int i = 0; i < 12; ++i) {
        xdc[i] = 0.f;
        ydc[i] = 0.f;
    }
    double drift;

    if (cerFlag_) {
        // (the drift to the Cherenkov entrance is done in mc_shms)
        musc(kLExitWindow);
        musc(kLNgcEntr);
        drift = hcer_1_zmirror - hcer_1_zentrance - hcer_mirglass_thick / 2;
        project(drift);
        muscExt(kLNgcGasEntrMirror, drift);

        musc(kLNgcMirror);

        drift = hcer_1_zexit - hcer_1_zmirror - hcer_mirglass_thick / 2;
        project(drift);
        muscExt(kLNgcGasMirrorExit, drift);
        musc(kLNgcExit);
    } else {
        if (vacFlag_) {   // vacuum pipe
            musc(kLVacExitWindow);
        } else {   // helium bag
            musc(kLHeExitWindow);
            musc(kLHeAlEntr);
            musc(kLHeMylarEntr);
            drift = hcer_1_zexit - hcer_1_zentrance;
            project(drift);
            muscExt(kLHeGas, drift);
            musc(kLHeAlExit);
            musc(kLHeMylarExit);
        }
    }

    // Go to first drift chamber set
    drift = (hdc_1_zpos - 0.5 * hdc_nr_plan * hdc_del_plane) - hcer_1_zexit;
    project(drift);
    muscExt(kLAirNgcDc1, drift);

    auto chamber = [&](int jchamber) {
        const int o = (jchamber == 1) ? 0 : (kLDc2Entr - kLDc1Entr);   // DC2 rows follow the DC1 rows
        musc(kLDc1Entr + o);
        const int npl_off = (jchamber - 1) * hdc_nr_plan;
        for (int iplane = 1; iplane <= hdc_nr_plan; ++iplane) {
            musc(kLDc1Cath + o);
            drift = 0.5 * hdc_thick;
            musc(kLDc1GasA + o);   // radw = (0.5*hdc_thick)/hdc_radlen
            drift = drift + hdc_cath_thick;
            project(drift);
            musc(kLDc1Wire + o);
            double tmpran1, tmpran2;
            if (in.wcs_flag) {
                tmpran1 = rng.gauss1(nsig_max);
                tmpran2 = rng.gauss1(nsig_max);
            } else {
                tmpran1 = 0.;
                tmpran2 = 0.;
            }
            const int k = npl_off + iplane - 1;
            xdc[k] = static_cast<float>(t.xs + hdc_sigma[k] * tmpran1 * resmult);
            ydc[k] = static_cast<float>(t.ys + hdc_sigma[k] * tmpran2 * resmult);
            if (iplane == 2 || iplane == 5) {
                xdc[k] = 0.f;   // y plane, no x information
            } else {
                ydc[k] = 0.f;   // x-like plane, no y info
            }
            drift = 0.5 * hdc_thick;
            musc(kLDc1GasB + o);
            drift = drift + hdc_wire_thick;
            project(drift);
        }
        musc(kLDc1Exit + o);
    };

    chamber(1);
    if (t.xs > (hdc_1_bot - hdc_1x_offset) || t.xs < (hdc_1_top - hdc_1x_offset) ||
        t.ys > (hdc_1_left - hdc_1y_offset) || t.ys < (hdc_1_right - hdc_1y_offset)) {
        if (use_det_cut) return hutStop(StopCode::Dc1, 18);
    }
    musc(kLDc1ExtraCath);

    // at last cathode foil of first drift chamber set, drift to next
    drift = hdc_2_zpos - hdc_1_zpos - hdc_nr_plan * hdc_del_plane;
    project(drift);
    muscExt(kLAirDc1Dc2, drift);

    chamber(2);
    if (t.xs > (hdc_2_bot - hdc_2x_offset) || t.xs < (hdc_2_top - hdc_2x_offset) ||
        t.ys > (hdc_2_left - hdc_2y_offset) || t.ys < (hdc_2_right - hdc_2y_offset)) {
        if (use_det_cut) return hutStop(StopCode::Dc2, 19);
    }
    musc(kLDc2ExtraCath);

    // drift to the 1st hodoscope
    drift = hscin_1x_zpos - hdc_2_zpos - 0.5 * hdc_nr_plan * hdc_del_plane;
    project(drift);
    muscExt(kLAirDc2S1x, drift);
    if (t.ys > (hscin_1x_left + hscin_1y_offset) || t.ys < (hscin_1x_right + hscin_1y_offset)) {
        if (use_det_cut) return hutStop(StopCode::S1, 20);
    }
    musc(kLS1x);
    drift = hscin_1y_zpos - hscin_1x_zpos;
    project(drift);
    muscExt(kLAirS1xS1y, drift);
    if (t.xs > (hscin_1y_bot + hscin_1x_offset) || t.xs < (hscin_1y_top + hscin_1x_offset)) {
        // FORTRAN-DIFF-CANDIDATE(D-015 F6): both S1 planes count in s1
        if (use_det_cut) return hutStop(StopCode::S1, 21);
    }
    musc(kLS1y);

    // drift to the second cherenkov
    drift = hcer_2_zentrance - hscin_1y_zpos;
    project(drift);
    muscExt(kLAirS1yHgc, drift);

    musc(kLHgcEntr);

    drift = hcer_2_zmirror - hcer_2_zentrance;
    project(drift);
    muscExt(kLHgcGasEntrMirror, drift);

    musc(kLHgcMirror);

    drift = hcer_2_zexit - hcer_2_zmirror;
    project(drift);
    muscExt(kLHgcGasMirrorExit, drift);

    musc(kLHgcExit);

    // drift to 2nd hodoscope
    drift = hscin_2x_zpos - hcer_2_zexit;
    project(drift);
    muscExt(kLAirHgcS2x, drift);
    if (t.ys > (hscin_2x_left + hscin_2y_offset) || t.ys < (hscin_2x_right + hscin_2y_offset)) {
        // FORTRAN-DIFF-CANDIDATE(D-015 F6): the 2x plane counts in s3
        if (use_det_cut) return hutStop(StopCode::S3, 22);
    }
    musc(kLS2x);
    drift = hscin_2y_zpos - hscin_2x_zpos;
    project(drift);
    muscExt(kLAirS2xS2y, drift);
    if (t.xs > (hscin_2y_bot + hscin_2x_offset) || t.xs < (hscin_2y_top + hscin_2x_offset)) {
        // FORTRAN-DIFF-CANDIDATE(D-015 F6): the 2y plane counts in s2
        if (use_det_cut) return hutStop(StopCode::S2, 23);
    }
    musc(kLS2y);

    // drift to the back of the calorimeter; true position cut
    drift = hcal_4ta_zpos - hscin_2y_zpos;
    project(drift);
    muscExt(kLAirS2yCal, drift);
    if (t.ys > hcal_left || t.ys < hcal_right || t.xs > hcal_bottom || t.xs < hcal_top) {
        if (use_det_cut) return hutStop(StopCode::Cal, 24);
    }

    // fit track to give new focal plane values, use LFIT from GENLIB
    for (int jchamber = 1; jchamber <= hdc_nr_cham; ++jchamber) {
        const int npl_off = (jchamber - 1) * hdc_nr_plan;
        for (int iplane = 1; iplane <= hdc_nr_plan; ++iplane) {
            if (jchamber == 1)
                zdc[npl_off + iplane - 1] =
                    static_cast<float>(hdc_1_zpos + (iplane - 0.5 - 0.5 * hdc_nr_plan) * hdc_del_plane);
            if (jchamber == 2)
                zdc[npl_off + iplane - 1] =
                    static_cast<float>(hdc_2_zpos + (iplane - 0.5 - 0.5 * hdc_nr_plan) * hdc_del_plane);
        }
    }
    float x0, y0, dx, dy, badf;
    cern::lfit(zdc, xdc, 12, 0, dx, x0, badf);
    cern::lfit(zdc, ydc, 12, 0, dy, y0, badf);
    r.x_fp = static_cast<double>(x0);
    r.y_fp = static_cast<double>(y0);
    r.dx_fp = static_cast<double>(dx);
    r.dy_fp = static_cast<double>(dy);
    r.fit_done = true;
    r.xfp4 = x0;
    r.dxfp4 = dx;
    r.yfp4 = y0;
    r.dyfp4 = dy;

    // FORTRAN-DIFF-CANDIDATE(D-015 F6): `cal` also counts the fiducial cut on the FITTED track 5 cm inside the
    // calorimeter (mc_shms_hut.f). Question: separate counter intended? (.geni diagnostics only)
    const double xcal = r.x_fp + r.dx_fp * hcal_4ta_zpos;
    const double ycal = r.y_fp + r.dy_fp * hcal_4ta_zpos;
    if (ycal > (hcal_left - 5.0) || ycal < (hcal_right + 5.0) || xcal > (hcal_bottom - 5.0) ||
        xcal < (hcal_top + 5.0)) {
        if (use_det_cut) return hutStop(StopCode::Cal, 25);
    }
    return StopCode::Success;   // ok_hut = .true.
}

}  // namespace shms
}  // namespace simc
