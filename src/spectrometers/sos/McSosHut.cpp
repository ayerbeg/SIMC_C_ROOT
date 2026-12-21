// src/spectrometers/sos/McSosHut.cpp
// Fortran: sos/mc_sos_hut.f:mc_sos_hut (l.1-548) — the SOS detector hut: exit window, two drift chambers (6 planes
// each, wire-chamber smearing, CERNLIB lfit of the focal-plane track), hodoscopes (3/4 trigger), Cherenkov,
// calorimeter; multiple scattering in every layer if ms_flag.
// All PARAMETERs are copied verbatim; with -fdefault-real-8 they are real*8, and the parameter-only
// expressions are folded in double, like the constexpr ones here.
#include <cmath>

#include "SosHutConstants.h"
#include "simc/optics/Lfit.h"
#include "simc/spectrometers/sos/kernel/SosLayers.h"
#include "simc/spectrometers/sos/kernel/McSos.h"
#include "simc/stages/IRandom.h"

namespace simc {
namespace sos {

namespace {

using namespace hut;

bool inHodo1(const optics::Track& t) {   // mc_sos_hut.f:422-425, 433-436
    return t.ys < (sscin_1_left + sscin_1y_offset) && t.ys > (sscin_1_right + sscin_1y_offset) &&
           t.xs < (sscin_1_bot + sscin_1x_offset) && t.xs > (sscin_1_top + sscin_1x_offset);
}
bool inHodo2(const optics::Track& t) {   // mc_sos_hut.f:472-475, 483-486
    return t.ys < (sscin_2_left + sscin_2y_offset) && t.ys > (sscin_2_right + sscin_2y_offset) &&
           t.xs < (sscin_2_bot + sscin_2x_offset) && t.xs > (sscin_2_top + sscin_2x_offset);
}

}  // namespace

// Fortran: sos/mc_sos_hut.f:mc_sos_hut (l.1-548)
StopCode McSos::mcSosHut(optics::DecayState& d, const McSosInput& in, McSosResult& r, double zinit, IRandom& rng) {
    optics::Track& t = track_;
    double& pathlen = r.pathlen;
    // m2 = d.m2, p = d.ph (updated by project() on decay)
    // Task MSC.1: every call names its layer (SosLayers.h); radw = the layer's thickness/radlen (thin) or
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

    // Resolution multiplier: 'more conservative values' (mc_sos_hut.f:251-257). Always drawn.
    const double tmpran = rng.uniform();
    const double tmplim = 0.15;   // fraction of events with >6 hits
    double resmult;
    if (tmpran < tmplim) {
        resmult = 2.0;   // resolution is 3.0x worse (both DCs) [sic]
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

    // Go to spectrometer exit foil. (Drift forwards from zinit.) (mc_sos_hut.f:282-287)
    // Approximation is used in calculating xt = x at foil crossing.
    // FORTRAN-QUIRK(D-061 F2): zinit = -3.206267 lies after the foil at -3.22, so drift < 0 and is clamped to
    // 0.001 cm (l.284).
    const double xt = t.xs + t.dxdzs * sfoil_exit_zpos;
    drift = (sfoil_exit_zpos + xt * std::tan(sfoil_exit_ang)) - zinit;
    if (drift <= 0.001) drift = 0.001;   // avoid drift<=0
    project(drift);                      // drift and decay
    // radw = sfoil_exit_thick/sfoil_exit_radlen/cos(sfoil_exit_ang) (l.285): the table quotient, then /cos
    if (in.ms_flag) {
        const MuscAngles s = mat_->muscLayer(L.spec(kLExitWindow), d.m2, d.ph,
                                             L.radw(kLExitWindow) / std::cos(sfoil_exit_ang), {t.dydzs, t.dxdzs}, rng);
        t.dydzs = s.dth;
        t.dxdzs = s.dph;
    }

    // Go to first drift chamber set (air MS before the DCs instead of 1/2 way through), l.297-301
    drift = (sdc_1_zpos - 0.5 * sdc_nr_plan * sdc_del_plane) - (sfoil_exit_zpos + xt * std::tan(sfoil_exit_ang));
    project(drift);
    muscExt(kLAirExitDc1, drift);

    // One chamber: mc_sos_hut.f:303-334 (jchamber=1) and 352-384 (jchamber=2), identical code.
    auto chamber = [&](int jchamber) {
        const int o = (jchamber == 1) ? 0 : (kLDc2Cath - kLDc1Cath);   // DC2 rows follow the DC1 rows
        const int npl_off = (jchamber - 1) * sdc_nr_plan;
        for (int iplane = 1; iplane <= sdc_nr_plan; ++iplane) {
            musc(kLDc1Cath + o);
            drift = 0.5 * sdc_thick;
            musc(kLDc1GasA + o);   // radw = (0.5*sdc_thick)/sdc_radlen
            drift = drift + sdc_cath_thick;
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
            xdc[k] = static_cast<float>(t.xs + sdc_sigma[k] * tmpran1 * resmult);
            ydc[k] = static_cast<float>(t.ys + sdc_sigma[k] * tmpran2 * resmult);
            if (iplane == 1 || iplane == 3 || iplane == 5) {
                xdc[k] = 0.f;   // assume 3 planes are x, 3 are y
            } else {
                ydc[k] = 0.f;
            }
            drift = 0.5 * sdc_thick;
            musc(kLDc1GasB + o);
            drift = drift + sdc_wire_thick;
            project(drift);
        }
    };

    chamber(1);
    if (t.xs > (sdc_1_bot - sdc_1x_offset) || t.xs < (sdc_1_top - sdc_1x_offset) ||
        t.ys > (sdc_1_left - sdc_1y_offset) || t.ys < (sdc_1_right - sdc_1y_offset)) {
        return stop(StopCode::Dc1);
    }
    musc(kLDc1CloseCath);

    // at last cathode foil of first drift chamber set, drift to next (l.347-350)
    drift = sdc_2_zpos - sdc_1_zpos - sdc_nr_plan * sdc_del_plane;
    project(drift);
    muscExt(kLAirDc1Dc2, drift);

    chamber(2);
    if (t.xs > (sdc_2_bot - sdc_2x_offset) || t.xs < (sdc_2_top - sdc_2x_offset) ||
        t.ys > (sdc_2_left - sdc_2y_offset) || t.ys < (sdc_2_right - sdc_2y_offset)) {
        return stop(StopCode::Dc2);
    }
    musc(kLDc2CloseCath);

    // fit track to give focal plane values, use LFIT from GENLIB (mc_sos_hut.f:399-414)
    for (int jchamber = 1; jchamber <= sdc_nr_cham; ++jchamber) {
        const int npl_off = (jchamber - 1) * sdc_nr_plan;
        for (int iplane = 1; iplane <= sdc_nr_plan; ++iplane) {
            if (jchamber == 1)
                zdc[npl_off + iplane - 1] =
                    static_cast<float>(sdc_1_zpos + (iplane - 0.5 - 0.5 * sdc_nr_plan) * sdc_del_plane);
            if (jchamber == 2)
                zdc[npl_off + iplane - 1] =
                    static_cast<float>(sdc_2_zpos + (iplane - 0.5 - 0.5 * sdc_nr_plan) * sdc_del_plane);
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

    // at last cathode foil of second drift chamber set, drift to hodoscopes (l.418-427)
    drift = sscin_1y_zpos - sdc_2_zpos - 0.5 * sdc_nr_plan * sdc_del_plane;
    project(drift);
    muscExt(kLAirDc2S1y, drift);
    if (inHodo1(t)) scincount = scincount + 1;
    musc(kLS1y);

    drift = sscin_1x_zpos - sscin_1y_zpos;
    project(drift);
    muscExt(kLAirS1yS1x, drift);
    if (inHodo1(t)) scincount = scincount + 1;
    musc(kLS1x);

    // finished first hodoscope, drift to cherenkov (l.442-464)
    drift = scer_zentrance - sscin_1x_zpos;
    project(drift);
    muscExt(kLAirS1xCer, drift);

    musc(kLCerEntr);

    drift = scer_zmirror - scer_zentrance;
    project(drift);
    muscExt(kLCerGasEntrMirror, drift);

    musc(kLCerMirror);

    drift = scer_zexit - scer_zmirror;
    project(drift);
    muscExt(kLCerGasMirrorExit, drift);

    musc(kLCerExit);

    // drift to second hodoscope (l.468-488)
    drift = sscin_2y_zpos - scer_zexit;
    project(drift);
    muscExt(kLAirCerS2y, drift);
    if (inHodo2(t)) scincount = scincount + 1;
    musc(kLS2y);

    drift = sscin_2x_zpos - sscin_2y_zpos;
    project(drift);
    muscExt(kLAirS2yS2x, drift);
    if (inHodo2(t)) scincount = scincount + 1;
    musc(kLS2x);

    // Test on scintillator trigger (DJG 8/18/98)
    if (scincount < scintrig) return stop(StopCode::Scin);

    // Drift to back of calorimeter (so that pathlen is calculated to the back of the spectrometer), l.500-503.
    drift = scal_4ta_zpos - sscin_2x_zpos;
    project(drift);
    muscExt(kLAirS2xCal, drift);

    // FORTRAN-QUIRK(D-061 F7): the calorimeter aperture cut (l.519-525) and the fiducial cut on the fitted track
    // (l.535-539) are commented out, so sSTOP_cal is never incremented; xcal/ycal (l.533-534) are computed but unused.
    return StopCode::Success;   // ok_hut = .true.
}

}  // namespace sos
}  // namespace simc
