// src/spectrometers/hrs/McHrsHut.cpp
// Fortran: hrsl/mc_hrsl_hut.f (l.1-498) = hrsr/mc_hrsr_hut.f (names only differ) — the HRS detector hut: exit foil, two
// VDCs (6 planes each, wire-chamber smearing, CERNLIB lfit), S1, Cherenkov, S2, drift to the back of the calorimeter;
// multiple scattering in every layer if ms_flag. PARAMETERs copied verbatim (real*8 under -fdefault-real-8).
#include <cmath>

#include "HrsHutConstants.h"
#include "simc/optics/Lfit.h"
#include "simc/spectrometers/hrs/kernel/HrsLayers.h"
#include "simc/spectrometers/hrs/kernel/McHrs.h"
#include "simc/stages/IRandom.h"

namespace simc {
namespace hrs {

namespace {

using namespace hut;

}  // namespace

// Fortran: hrsl/mc_hrsl_hut.f:mc_hrsl_hut = hrsr/mc_hrsr_hut.f:mc_hrsr_hut (l.1-498)
StopCode McHrs::mcHrsHut(optics::DecayState& d, const McHrsInput& in, McHrsResult& r, double zinit, IRandom& rng) {
    optics::Track& t = track_;
    double& pathlen = r.pathlen;
    // Task MSC.1: every call names its layer (HrsLayers.h); radw = the layer's thickness/radlen (thin) or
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
    auto stopHere = [&](StopCode code, double where) { return stop(code, where, t.xs, t.ys); };
    // rotate_haxis(45.0d0,xt,yt) (l.291-293, 354-356). FORTRAN-BUG(D-061 F1e): 45.0d0 is REAL(16); the real*8 dummy rotang
    // reads its low 8 bytes, +0.0, so the Fortran applies NO rotation (rotate_haxis with 0 degrees returns xt, yt
    // unchanged). Corrected: 45 degrees as written. corrections().hrs_vdc_rotation = false: 0 degrees.
    const double vdcRot = corrections().hrs_vdc_rotation ? 45.0 : low8(static_cast<Quad>(45));

    // Initialize the xdc and ydc arrays to zero (real*4 for lfit)
    float xdc[12], ydc[12], zdc[12];
    for (int i = 0; i < 12; ++i) {
        xdc[i] = 0.f;
        ydc[i] = 0.f;
    }
    const double resmult = 1.0;   // l.243: the HRS has no resolution multiplier
    r.resmult = resmult;
    double drift, xt, yt;

    // Scatter in spectrometer exit foil, which is located at zinit (l.252-253).
    musc(kLExitWindow);

    // Go to first drift chamber set (l.259-262)
    drift = (hdc_1_zpos - 0.5 * hdc_nr_plan * hdc_del_plane) - zinit;
    project(drift);
    muscExt(kLAirExitDc1, drift);

    // One chamber: l.264-302 (jchamber=1) and 316-353 (jchamber=2), identical code.
    auto chamber = [&](int jchamber) {
        const int o = (jchamber == 1) ? 0 : (kLDc2Entr - kLDc1Entr);   // VDC2 rows follow the VDC1 rows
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
            if (iplane == 1 || iplane == 3 || iplane == 5) {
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
    xt = t.xs;
    yt = t.ys;
    optics::rotateHaxis(t, vdcRot, xt, yt, corrections());
    if (xt > (hdc_1_bot - hdc_1x_offset) || xt < (hdc_1_top - hdc_1x_offset) || yt > (hdc_1_left - hdc_1y_offset) ||
        yt < (hdc_1_right - hdc_1y_offset))
        return stopHere(StopCode::Dc1, 17.);
    musc(kLDc1CloseCath);

    // at last cathode foil of first drift chamber set, drift to next (l.310-314)
    drift = hdc_2_zpos - hdc_1_zpos - hdc_nr_plan * hdc_del_plane;
    project(drift);
    muscExt(kLAirDc1Dc2, drift);

    chamber(2);
    xt = t.xs;
    yt = t.ys;
    optics::rotateHaxis(t, vdcRot, xt, yt, corrections());
    if (xt > (hdc_2_bot - hdc_2x_offset) || xt < (hdc_2_top - hdc_2x_offset) || yt > (hdc_2_left - hdc_2y_offset) ||
        yt < (hdc_2_right - hdc_2y_offset))
        return stopHere(StopCode::Dc2, 19.);
    musc(kLDc2CloseCath);

    // fit track to give new focal plane values, use LFIT from GENLIB (l.372-389)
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
    float badf, xfp4, yfp4, dxfp4, dyfp4;
    cern::lfit(zdc, xdc, 12, 0, dxfp4, xfp4, badf);
    cern::lfit(zdc, ydc, 12, 0, dyfp4, yfp4, badf);
    r.x_fp = static_cast<double>(xfp4);
    r.y_fp = static_cast<double>(yfp4);
    r.dx_fp = static_cast<double>(dxfp4);
    r.dy_fp = static_cast<double>(dyfp4);
    r.fit_done = true;

    // drift to S1 (l.393-405)
    drift = hscin_1x_zpos - hdc_2_zpos - 0.5 * hdc_nr_plan * hdc_del_plane;
    project(drift);
    muscExt(kLAirDc2S1, drift);
    if (t.ys > hscin_1x_left || t.ys < hscin_1x_right) return stopHere(StopCode::S1, 20.);
    musc(kLS1);

    // finished first hodoscope, drift to cherenkov (l.409-430)
    drift = hcer_zentrance - hscin_1x_zpos;
    project(drift);
    muscExt(kLAirS1Cer, drift);
    musc(kLCerEntr);
    drift = hcer_zmirror - hcer_zentrance;
    project(drift);
    muscExt(kLCerGasEntrMirror, drift);
    musc(kLCerMirror);
    drift = hcer_zexit - hcer_zmirror;
    project(drift);
    muscExt(kLCerGasMirrorExit, drift);
    musc(kLCerExit);

    // drift to second hodoscope (l.434-448)
    drift = hscin_2x_zpos - hcer_zexit;
    project(drift);
    muscExt(kLAirCerS2, drift);
    if (t.ys > hscin_2x_left || t.ys < hscin_2x_right) return stopHere(StopCode::S2, 21.);
    musc(kLS2);

    // Drift to back of calorimeter (l.452-455)
    drift = hcal_4ta_zpos - hscin_2x_zpos;
    project(drift);
    muscExt(kLAirS2Cal, drift);

    // FORTRAN-QUIRK(D-061 F7): the calorimeter aperture and fiducial cuts are commented out (l.463-470, 480-487): the cal
    // counter is never incremented; xcal/ycal (l.477-478) are unused.
    return StopCode::Success;   // ok_hut = .true.
}

}  // namespace hrs
}  // namespace simc
