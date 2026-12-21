#pragma once
/**
 * @file CompatPolicy.h
 * @brief simc::CompatPolicy: the named corrections of the Fortran SIMC bugs (task STYLE.R3, decisions D-031, D-097).
 *
 * SIMC++ corrects the clear Fortran bugs listed in Category A of docs/translation/markdown/FORTRAN_DIFFERENCES.md
 * (default mode) and keeps every one of them with `--fortran-compat` (compat mode, the exact Fortran behaviour). Each
 * correction is one `bool` field of CompatPolicy: true = corrected, false = the Fortran. A branch of the code that
 * depends on the mode reads exactly one field, e.g. `if (corr.rotate_exact_raddeg) ...`, never the mode itself.
 *
 * Built once by simc::BuildRunSetup (RunSetup::corrections): every field true in the default mode, every field false
 * with `--fortran-compat`; in the default mode the JSON section "corrections": {"<field>": false, ...} switches single
 * corrections off (ignored in compat mode). Kernels that are used without a RunSetup (L1 tests) take a CompatPolicy
 * through setCorrections() or an argument; a default-constructed CompatPolicy is the default mode.
 *
 * Deleting the compat mode later = deleting this struct: the compiler then lists every branch that reads a field.
 * Adding a correction: add the field here (default true) AND its row to Fields() (the unit test compat_policy checks
 * that the struct has exactly as many bools as Fields() rows, and that every id is a row of FORTRAN_DIFFERENCES.md).
 * See the developer manual, "How compat mode works".
 *
 * Header-only (used by kernel libraries that do not link the core library).
 */

#include <cstddef>
#include <string>
#include <vector>

namespace simc {

/// @addtogroup core
/// @{

/// The corrections of the Fortran bugs, one named switch each (see the file description). true = corrected.
struct CompatPolicy {
    // ---- the three switches that existed before STYLE.R3 (MSC.1c, RT2.C1)
    bool ytar_truth_sign_from_arm{true};   ///< D-092: true y_tar sign from the side of the arm that fills the column
    bool hms_cherenkov_gas{true};          ///< D-015 F7 (D-093): HMS Cherenkov mirror -> exit gas scattered, exit foil once
    bool pass_cuts_hadron_delta{true};     ///< D-006: pass_cuts tests the hadron delta against SPedge%p%delta%max

    // ---- transport, apertures, decay
    bool rotate_exact_raddeg{true};         ///< D-015 F9: rotate_haxis/vaxis use pi/180, not 0.017453292
    bool coll_slit_count_once{true};        ///< D-021, D-037 F1: HMS/SHMS collimator slit stops counted once per ray
    bool coll_ranged_out_stops{true};       ///< D-037 F4: a particle that ranges out in a collimator stops
    bool decay_drift_parent_slopes{true};   ///< D-037 F7: project.f drift remainder with the parent slopes
    bool decay_pi_k_only{true};             ///< D-037 F9: only pions and kaons decay; other hadrons refused at start-up
    bool hrs_transp_lengths{true};          ///< D-061 F1: HRS transp gets the written lengths, not REAL(16) garbage
    bool hrs_vdc_rotation{true};            ///< D-061 F1e: HRS VDC acceptance rotated by 45 degrees
    bool pizero_photons_massless{true};     ///< D-062 G1: the pi0 photons go to mc_calo massless and stable
    bool calo_electron_no_decay{true};      ///< D-062 G2: the calorimeter electron arm never decays
    bool pizero_pathlen_per_photon{true};   ///< D-062 G3: every pi0 photon starts at path length 0
    bool field_opposite_side_abs{true};     ///< D-067 T1: target-field "opposite side" test with the outer abs
    bool field_p_arm_sign{true};            ///< D-067 T2: target-field p-arm angle with the e-arm formula

    // ---- target, kinematics, event completion
    bool extreme_trip_hadron_angle{true};   ///< D-017: extreme_trip_thru_target hadron section uses thp%min
    bool spectrometer_angles_clamp{true};   ///< D-028 F2: spectrometer_angles clamps the dy argument to >= 0 (no NaN)
    bool pmper_current_pm{true};            ///< D-033 F5, D-051 F9: PmPer from this event's Pm
    bool heavy_mrec_guard{true};            ///< D-033 F7: A(e,e'p) with Emiss^2 < Pmiss^2 fails (no NaN Mrec)
    bool benhar_sf_bin_density{true};       ///< D-033 F3: sf_lookup_diff divides by the bin volume of the table
    bool sf_lookup_last_interval{true};     ///< D-033 F6: sf_lookup has no SAVEd state (last node = last interval)
    bool deforest_cos_phi_warning{true};    ///< D-014: the deForest cos_phi warning tests the value before the clamp

    // ---- pion, kaon, Delta, SIDIS, rho
    bool pion_sigcm2_reset{true};           ///< D-038 F10: ntup%sigcm2 = 0 for W >= 2 GeV
    bool central_sigcc_kinematics{true};    ///< D-038 F5, D-043 F13, D-048 F9: CENTRAL.sigcc at the central kinematics
    bool pizero_neutron_on_hydrogen_refused{true};   ///< D-038 F2: pi0 from the neutron on hydrogen is refused
    bool kaon_fint_value{true};             ///< D-043 F1: the Saghai tables are interpolated with the fint value
    bool kaon_sigma0_records{true};         ///< D-043 F2: saghai_sigma0.dat records read in step with the file
    bool kaon_proton_s_grid{true};          ///< D-043 F3: Saghai proton s nodes 9/10 = 5.1/5.4 GeV^2
    bool kaon_survival_p{true};             ///< D-043 F5: kaon survival probability with the kaon momentum
    bool kaon_survival_zaero{true};         ///< D-043 F6: kaon survival path: zaero = 0 for the SHMS, square root kept
    bool delta_da_flags{true};              ///< D-048 F1: D/A Delta runs test doing_deutdelta/hedelta (no STOP, data read)
    bool delta_tail1_limits{true};          ///< D-048 F2: Delta incident-electron tail limits as for the pion
    bool delta_sigblok_double_args{true};   ///< D-048 F3: sig_blok gets the double arguments (no binary128 low bytes)
    bool delta_warning_text{true};          ///< D-048 F6: the Delta warning without the quote debris
    bool sidis_sum_sq_guard{true};          ///< D-051 F1: SIDIS dsigdz = 0 when every PDF is 0 (no 0/0)
    bool sidis_negative_xbj_zero{true};     ///< D-051 F2: SIDIS weight 0 for x_Bj <= 0 (no Ctq5Pdf STOP)
    bool sidis_pizero_ff{true};             ///< D-051 F4: SIDIS pi0 fragmentation functions as the pi+/pi- average
    bool sidis_survival_p{true};            ///< D-051 F6: SIDIS survival probability with the hadron momentum
    bool sidis_survival_zaero{true};        ///< D-051 F6: SIDIS survival path: zaero = 0 for the SHMS, square root kept
    bool rho_stale_angle{true};             ///< D-057 F1: rho tries do not reuse the previous try's hadron angle
    bool rho_decay_on_success{true};        ///< D-057 F2: rho_decay only after a successful generate_rad
    bool rho_mh2_final{true};               ///< D-057 F3: generate_rho Mh2_final = Mh2
    bool rho_efer_from_common{true};        ///< D-057 F6: peerho does not overwrite the COMMON efer
    bool rho_yptar_sign{true};              ///< D-057 F9: rho_decay yptar sign for a beam-left arm
    bool rho_p_arm_report_from_orig{true};  ///< D-057 F18: rho P-arm histograms/resolutions/limits from the decay pion
    bool rho_nan_guard{true};               ///< D-057 F20: peerho NaN cross section -> 0
    bool rho_acos_clamp{true};              ///< D-057 F21: rho_decay acos argument clamped to [-1, 1]

    // ---- start-up messages and report files (.geni, .hist)
    bool spect_mode_warning{true};          ///< D-065 S2: warning for a spect_mode other than 0, 1, -1, -2
    bool geni_coll_stops_line{true};        ///< D-037 F2: .geni line "Collimator stops (pi/mu)" (HMS, SHMS)
    bool geni_sos_slit_order{true};         ///< D-011, D-061 F8: .geni SOS slit_hor before slit_vert
    bool geni_hrs_blocks{true};             ///< D-061 F8: .geni HRS slit order, "Successes" line, blank line
    bool geni_shms_q3_mid{true};            ///< D-011: .geni SHMS Q3 mid column prints q3_mid
    bool geni_shms_dc_label{true};          ///< D-011: .geni SHMS label "DC1, DC2"
    bool hist_offsets_mrad{true};           ///< D-018: .hist xptar/yptar offsets printed in mrad
    bool hist_integer_flags{true};          ///< D-018: .hist deForest_flag, use_first_cer, use_expon as integers
    bool hist_delta_title{true};            ///< D-018: the Delta reaction title goes to the .hist
    bool hist_which_pion_11{true};          ///< D-038 F15: .hist final-state line also for which_pion = 11
    bool hist_sidis_pizero_title{true};     ///< D-051 F12: .hist title (e,e'pi0)X for pi0 SIDIS
    bool hist_sidis_kaon_a3{true};          ///< D-051 F14: .hist title for kaon SIDIS on A >= 3 (no STOP)
    bool hist_rho_title{true};              ///< D-057 F15: .hist title for D and A rho runs

    /// One row of the field table: the JSON key (= the field name), the field, and the FORTRAN_DIFFERENCES.md row ids.
    struct Field {
        const char* key;              ///< field name = key of the JSON section "corrections"
        bool CompatPolicy::*member;   ///< the field
        std::vector<std::string> ids; ///< id cells (their start) of the FORTRAN_DIFFERENCES.md rows it corrects
    };

    /// @return every field, in declaration order (the unit test compat_policy checks that none is missing).
    static const std::vector<Field>& Fields() {
        using P = CompatPolicy;
        static const std::vector<Field> f = {
            {"ytar_truth_sign_from_arm", &P::ytar_truth_sign_from_arm, {"D-092 y_tar truth sign"}},
            {"hms_cherenkov_gas", &P::hms_cherenkov_gas, {"D-015 F7 HMS Cherenkov"}},
            {"pass_cuts_hadron_delta", &P::pass_cuts_hadron_delta, {"D-006 pass_cuts"}},
            {"rotate_exact_raddeg", &P::rotate_exact_raddeg, {"D-015 F9 raddeg"}},
            {"coll_slit_count_once", &P::coll_slit_count_once, {"D-021 coll slits", "D-037 F1 SHMS coll slits"}},
            {"coll_ranged_out_stops", &P::coll_ranged_out_stops, {"D-037 F4 ranged out"}},
            {"decay_drift_parent_slopes", &P::decay_drift_parent_slopes, {"D-037 F7 decay drift"}},
            {"decay_pi_k_only", &P::decay_pi_k_only, {"D-037 F9 decay non-"}},
            {"hrs_transp_lengths", &P::hrs_transp_lengths, {"D-061 F1 HRS transp lengths"}},
            {"hrs_vdc_rotation", &P::hrs_vdc_rotation, {"D-061 F1e HRS VDC rotation"}},
            {"pizero_photons_massless", &P::pizero_photons_massless, {"D-062 G1"}},
            {"calo_electron_no_decay", &P::calo_electron_no_decay, {"D-062 G2 calo electron decay"}},
            {"pizero_pathlen_per_photon", &P::pizero_pathlen_per_photon, {"D-062 G3"}},
            {"field_opposite_side_abs", &P::field_opposite_side_abs, {"D-067 T1 field opposite side"}},
            {"field_p_arm_sign", &P::field_p_arm_sign, {"D-067 T2 field p-arm sign"}},
            {"extreme_trip_hadron_angle", &P::extreme_trip_hadron_angle, {"D-017 extreme trip"}},
            {"spectrometer_angles_clamp", &P::spectrometer_angles_clamp, {"D-028 F2 NaN"}},
            {"pmper_current_pm", &P::pmper_current_pm, {"D-033 F5 PmPer", "D-051 F9 PmPer"}},
            {"heavy_mrec_guard", &P::heavy_mrec_guard, {"D-033 F7 heavy Mrec"}},
            {"benhar_sf_bin_density", &P::benhar_sf_bin_density, {"D-033 F3 Benhar SF"}},
            {"sf_lookup_last_interval", &P::sf_lookup_last_interval, {"D-033 F6 sf_lookup state"}},
            {"deforest_cos_phi_warning", &P::deforest_cos_phi_warning, {"D-014 deForest"}},
            {"pion_sigcm2_reset", &P::pion_sigcm2_reset, {"D-038 F10 sigcm2"}},
            {"central_sigcc_kinematics", &P::central_sigcc_kinematics,
             {"D-038 F5 CENTRAL.sigcc", "D-043 F13 CENTRAL.sigcc", "D-048 F9 CENTRAL.sigcc"}},
            {"pizero_neutron_on_hydrogen_refused", &P::pizero_neutron_on_hydrogen_refused, {"D-038 F2"}},
            {"kaon_fint_value", &P::kaon_fint_value, {"D-043 F1 fint ABI"}},
            {"kaon_sigma0_records", &P::kaon_sigma0_records, {"D-043 F2 sigma0 file"}},
            {"kaon_proton_s_grid", &P::kaon_proton_s_grid, {"D-043 F3 s grid"}},
            {"kaon_survival_p", &P::kaon_survival_p, {"D-043 F5 survival p"}},
            {"kaon_survival_zaero", &P::kaon_survival_zaero, {"D-043 F6 zaero"}},
            {"delta_da_flags", &P::delta_da_flags, {"D-048 F1 Delta D/A STOP", "D-048 F1 Delta D/A data"}},
            {"delta_tail1_limits", &P::delta_tail1_limits, {"D-048 F2 Delta tail 1"}},
            {"delta_sigblok_double_args", &P::delta_sigblok_double_args, {"D-048 F3 sig_blok args"}},
            {"delta_warning_text", &P::delta_warning_text, {"D-048 F6 Delta warning"}},
            {"sidis_sum_sq_guard", &P::sidis_sum_sq_guard, {"D-051 F1 sum_sq = 0"}},
            {"sidis_negative_xbj_zero", &P::sidis_negative_xbj_zero, {"D-051 F2 negative Fermi x_Bj"}},
            {"sidis_pizero_ff", &P::sidis_pizero_ff, {"D-051 F4"}},
            {"sidis_survival_p", &P::sidis_survival_p, {"D-051 F6 survival p"}},
            {"sidis_survival_zaero", &P::sidis_survival_zaero, {"D-051 F6 zaero"}},
            {"rho_stale_angle", &P::rho_stale_angle, {"D-057 F1 rho stale hadron angle"}},
            {"rho_decay_on_success", &P::rho_decay_on_success, {"D-057 F2 rho_decay after failure"}},
            {"rho_mh2_final", &P::rho_mh2_final, {"D-057 F3 rho Mh2_final"}},
            {"rho_efer_from_common", &P::rho_efer_from_common, {"D-057 F6 rho efer"}},
            {"rho_yptar_sign", &P::rho_yptar_sign, {"D-057 F9 rho yptar sign"}},
            {"rho_p_arm_report_from_orig", &P::rho_p_arm_report_from_orig, {"D-057 F18 rho P-arm report"}},
            {"rho_nan_guard", &P::rho_nan_guard, {"D-057 F20 rho NaN"}},
            {"rho_acos_clamp", &P::rho_acos_clamp, {"D-057 F21 rho NaN pion"}},
            {"spect_mode_warning", &P::spect_mode_warning, {"D-065 S2 spect_mode values"}},
            {"geni_coll_stops_line", &P::geni_coll_stops_line, {"D-037 F2 coll stops"}},
            {"geni_sos_slit_order", &P::geni_sos_slit_order, {"D-011/D-060/D-061 F8 .geni SOS slit"}},
            {"geni_hrs_blocks", &P::geni_hrs_blocks, {"D-061 F8 .geni HRS"}},
            {"geni_shms_q3_mid", &P::geni_shms_q3_mid, {"D-011 .geni Q3"}},
            {"geni_shms_dc_label", &P::geni_shms_dc_label, {"D-011 .geni DC"}},
            {"hist_offsets_mrad", &P::hist_offsets_mrad, {"D-018 offsets"}},
            {"hist_integer_flags", &P::hist_integer_flags, {"D-018 L format"}},
            {"hist_delta_title", &P::hist_delta_title, {"D-018 delta title"}},
            {"hist_which_pion_11", &P::hist_which_pion_11, {"D-038 F15 .hist which_pion 11"}},
            {"hist_sidis_pizero_title", &P::hist_sidis_pizero_title, {"D-051 F12"}},
            {"hist_sidis_kaon_a3", &P::hist_sidis_kaon_a3, {"D-051 F14"}},
            {"hist_rho_title", &P::hist_rho_title, {"D-057 F15 rho .hist title"}},
        };
        return f;
    }

    /// @return the default mode: every correction on.
    static CompatPolicy Corrected() { return CompatPolicy{}; }
    /// @return the compat mode (`--fortran-compat`): every correction off, the exact Fortran behaviour.
    static CompatPolicy Fortran() {
        CompatPolicy p;
        for (const Field& f : Fields()) p.*(f.member) = false;
        return p;
    }
    /// @param fortran_compat the run mode (RunSetup::fortran_compat).
    /// @return Fortran() for the compat mode, Corrected() otherwise.
    static CompatPolicy ForMode(bool fortran_compat) { return fortran_compat ? Fortran() : Corrected(); }

    /// @param key a field name.
    /// @return the field table row, or nullptr for an unknown key.
    static const Field* Find(const std::string& key) {
        for (const Field& f : Fields())
            if (key == f.key) return &f;
        return nullptr;
    }
    /// Set one correction by its key.
    /// @param key a field name.
    /// @param value true = corrected.
    /// @return false for an unknown key (nothing changed).
    bool set(const std::string& key, bool value) {
        const Field* f = Find(key);
        if (!f) return false;
        this->*(f->member) = value;
        return true;
    }
    /// @return the keys of the corrections that are off, in Fields() order.
    std::vector<std::string> offKeys() const {
        std::vector<std::string> k;
        for (const Field& f : Fields())
            if (!(this->*(f.member))) k.emplace_back(f.key);
        return k;
    }
};

/// @}

}  // namespace simc
