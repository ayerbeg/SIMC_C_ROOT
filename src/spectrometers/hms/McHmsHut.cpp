// src/spectrometers/hms/McHmsHut.cpp
// Fortran: hms/mc_hms_hut.f:mc_hms_hut (l.1-608) — the HMS detector hut: exit window, two drift chambers
// (6 planes each, wire-chamber smearing, CERNLIB lfit of the focal-plane track), aerogel, hodoscopes (3/4
// trigger), Cherenkov, calorimeter; multiple scattering in every layer if ms_flag.
// All PARAMETERs are copied verbatim; with -fdefault-real-8 they are real*8, and the parameter-only
// expressions are folded in double, like the constexpr ones here.
#include <cmath>

#include "HmsHutConstants.h"
#include "simc/spectrometers/hms/kernel/HmsLayers.h"
#include "simc/spectrometers/hms/kernel/McHms.h"
#include "simc/optics/Lfit.h"
#include "simc/stages/IRandom.h"

namespace simc {
namespace hms {

namespace {

using namespace hut;

bool inHodo1(const optics::Track& t) {
    return t.ys < (hscin_1x_left + hscin_1y_offset) && t.ys > (hscin_1x_right + hscin_1y_offset) &&
           t.xs < (hscin_1y_bot + hscin_1x_offset) && t.xs > (hscin_1y_top + hscin_1x_offset);
}

}  // namespace

// Fortran: hms/mc_hms_hut.f:mc_hms_hut (l.1-608)
StopCode McHms::mcHmsHut(optics::DecayState& d, const McHmsInput& in, McHmsResult& r, double zinit, IRandom& rng) {
    optics::Track& t = track_;
    double& pathlen = r.pathlen;
    // m2 = d.m2, p = d.ph (updated by project() on decay)
    // Task MSC.1: every call names its layer (HmsLayers.h); radw = the layer's thickness/radlen (thin) or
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

    // Resolution multiplier: 'more conservative values' (mc_hms_hut.f:292-298). Always drawn.
    const double tmpran = rng.uniform();
    const double tmplim = 0.15;   // fraction of events with >6 hits
    double resmult;
    if (tmpran < tmplim) {
        resmult = 2.0;
    } else {
        resmult = 1.0;
    }
    r.resmult = resmult;

    // Initialize the xdc and ydc arrays to zero (real*4 for lfit)
    float xdc[12], ydc[12], zdc[12];
    for (int i = 0; i < 12; ++i) {
        xdc[i] = 0.f;
        ydc[i] = 0.f;
    }
    int scincount = 0;
    double drift;

    // Go to spectrometer exit foil, 25cm before DC1 (Drift forwards from zinit).
    drift = (hdc_1_zpos - 25.000) - zinit;
    project(drift);
    musc(kLExitWindow);

    // Go to first drift chamber set (air mult. scattering before drifting... applied after project)
    drift = (hdc_1_zpos - 0.5 * hdc_nr_plan * hdc_del_plane) - (hdc_1_zpos - 25.000);
    project(drift);
    muscExt(kLAirExitDc1, drift);

    // One chamber: mc_hms_hut.f:337-370 (jchamber=1) and 391-425 (jchamber=2), identical code.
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
                tmpran1 = rng.gauss1(nsig_max);   // gaussian, truncated at 99 sigma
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
        return stop(StopCode::Dc1);
    }
    musc(kLDc1ExtraCath);

    // at last cathode foil of first drift chamber set, drift to next
    drift = (hdc_2_zpos - 0.5 * hdc_nr_plan * hdc_del_plane) - (hdc_1_zpos + 0.5 * hdc_nr_plan * hdc_del_plane);
    project(drift);
    muscExt(kLAirDc1Dc2, drift);

    chamber(2);
    if (t.xs > (hdc_2_bot - hdc_2x_offset) || t.xs < (hdc_2_top - hdc_2x_offset) ||
        t.ys > (hdc_2_left - hdc_2y_offset) || t.ys < (hdc_2_right - hdc_2y_offset)) {
        return stop(StopCode::Dc2);
    }
    musc(kLDc2ExtraCath);

    // fit track to give new focal plane values, use LFIT from GENLIB (mc_hms_hut.f:439-455)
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
    r.xfp4 = xfp4;
    r.dxfp4 = dxfp4;
    r.yfp4 = yfp4;
    r.dyfp4 = dyfp4;

    // at last cathode foil of second drift chamber set, drift to aerogel
    drift = haer_zentrance - hdc_2_zpos - 0.5 * hdc_nr_plan * hdc_del_plane;
    project(drift);
    muscExt(kLAirDc2Aer, drift);

    musc(kLAerEntr);

    drift = haer_thick;
    project(drift);
    muscExt(kLAerRadiator, drift);

    drift = haer_air_thick;
    project(drift);
    muscExt(kLAerAir, drift);

    musc(kLAerExit);

    // at aerogel exit, drift to hodoscopes
    drift = hscin_1x_zpos - haer_zexit;
    project(drift);
    muscExt(kLAirAerS1x, drift);
    if (inHodo1(t)) scincount = scincount + 1;
    musc(kLS1x);

    drift = hscin_1y_zpos - hscin_1x_zpos;
    project(drift);
    muscExt(kLAirS1xS1y, drift);
    if (inHodo1(t)) scincount = scincount + 1;
    musc(kLS1y);

    // finished first hodoscope, drift to cherenkov
    drift = hcer_zentrance - hscin_1y_zpos;
    project(drift);
    muscExt(kLAirS1yCer, drift);

    musc(kLCerEntr);

    drift = hcer_zmirror - hcer_zentrance;
    project(drift);
    muscExt(kLCerGasEntrMirror, drift);

    musc(kLCerMirror);

    // FORTRAN-BUG(D-015 F7, re-classified D-093): original Fortran mc_hms_hut.f:523-529: `drift = hcer_zexit -
    // hcer_zmirror; radw = hcer_exit_thick/hcer_exit_radlen; call musc(...); call project(...)`, then the exit foil
    // again: the 35 cm of Cherenkov gas between the mirror and the exit are not scattered (3.6e-3 X0) and the exit foil
    // (1.14e-2 X0) is scattered twice. Corrected (task MSC.1c ii, key corrections.hms_cherenkov_gas): the gap is
    // scattered as gas like entrance -> mirror (musc_ext, hcer_radlen), the exit foil once. After the drift chambers:
    // acceptance only (S2 hodoscope / calorimeter edges). corrections.hms_cherenkov_gas = false keeps the Fortran.
    drift = hcer_zexit - hcer_zmirror;
    if (cerGasCorr_) {
        project(drift);
        muscExt(kLCerGasMirrorExit, drift);
    } else {
        musc(kLCerExitAtMirror);
        project(drift);
    }

    musc(kLCerExit);

    // drift to second hodoscope
    drift = hscin_2x_zpos - hcer_zexit;
    project(drift);
    muscExt(kLAirCerS2x, drift);
    if (inHodo1(t)) scincount = scincount + 1;   // FORTRAN-DIFF-CANDIDATE(D-015 F7): hodoscope-1 limits (l.537-540)
    musc(kLS2x);

    drift = hscin_2y_zpos - hscin_2x_zpos;
    project(drift);
    muscExt(kLAirS2xS2y, drift);
    if (inHodo1(t)) scincount = scincount + 1;   // FORTRAN-DIFF-CANDIDATE(D-015 F7): hodoscope-1 limits (l.548-551)
    musc(kLS2y);

    // Test on scintillator trigger (DJG 8/18/98)
    if (scincount < scintrig) return stop(StopCode::Scin);

    // Drift to back of calorimeter (so that pathlen is calculated to the back of the spectrometer).
    drift = hcal_4ta_zpos - hscin_2y_zpos;
    project(drift);
    muscExt(kLAirS2yCal, drift);

    // FORTRAN-QUIRK (mc_hms_hut.f:582-588): the calorimeter aperture cut is commented out, so hSTOP_cal is
    // never incremented. xcal/ycal (l.596-597) are computed but unused (the fiducial cut is commented out too).
    return StopCode::Success;   // ok_hut = .true.
}

}  // namespace hms
}  // namespace simc
