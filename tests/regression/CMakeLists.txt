# tests/regression — before/after output identity of complete runs (task P7.4).
# A refactor must not change a single number: the outputs of `simc++ <inp> --seed 4242` must equal the files that
# the reference commit produced (SIMC_BASELINE_DIR/<commit>_<tag>_s4242/, see the README.txt there).
# P7.5 (D-031): regression_identity_<tag> runs with --fortran-compat against the f9cea51 baselines (exact Fortran
# behaviour, the outputs before the corrections existed).
# Label "regression"; the tests are skipped (77) when the baseline is absent.
# P10.4 (D-044): the baselines are bitwise valid for one toolchain only. All five families were regenerated with
# glibc 2.43 / gcc 16.2.1 by commit 4408493 (validation/scripts/regen_baselines.sh) into NEW folders
# <commit>_glibc243_<tag>; the *_COMMIT variables below therefore hold "4408493_glibc243". The original folders
# (f9cea51_*, 08812e6_corrected_*, 508633a_*, 3b27d5c_*, 1275770_*) are kept; their README.txt explain the history.
# P15.1 (D-054): every family was regenerated ONCE by commit 55cf7a0 (run.fortran_compat and run.rng added to the summary
# JSON/text); validation/scripts/compare_baseline_sets.sh with p151_baseline_map.txt proves that the 27 new folders
# 55cf7a0_glibc243_* differ from the previous ones (4408493, 51e86c2, 31b4232, e6feaf0, 17310b4) only by those keys.
# The *_COMMIT variables below hold "55cf7a0_glibc243"; the earlier folders are kept.
# U.1: every family regenerated ONCE by commit 1aad1f0 (upstream SIMC changes: the .hist line doing_nuc_elast= F, the summary
# flag doing_nuc_elast, rho zi/pt2i now computed, pfermi 0 instead of NaN in compat); compare_baseline_sets.sh with
# u1_baseline_map.txt (ALLOWED_KEYS='fortran_compat|rng|doing_nuc_elast' ALLOWED_LEAVES='pfermi|zi|pt2i') proves that the 27
# folders 1aad1f0_glibc243_* differ from 55cf7a0_glibc243_* only there (rho: zi, pt2i, compat pfermi; compat SIDIS: pfermi).
# STYLE.RET (D-097): every family (both modes, and K2K4) regenerated ONCE by commit 5f6bb73, the last commit with the
# options --tree-layout legacy / --compat-target 294f662, run WITHOUT them (validation/scripts/regen_baselines.sh
# --commit 5f6bb73): the one tree layout (upstream 59ccdf6) and, in compat mode, the one compat target (59ccdf6). The code
# of STYLE.RET reproduces these folders bitwise, which proves that removing the retired options changed no output of the
# default and compat modes. The 1aad1f0 / 1afa38c folders (legacy layout, compat target 294f662) are kept on disk.
# On a failure, output_identity.sh prints the baseline toolchain (README.txt "toolchain:") next to this machine's.
# P10.5: the baselines were made with ROOT 6.30.06; under ROOT 6.40.04 (C++20) every regression test passes unchanged
# (contents identical; only ROOT metadata in the .root bytes differ, which simc_root_identity ignores), so they stay.
add_executable(simc_root_identity root_identity.cpp)
target_link_libraries(simc_root_identity PRIVATE ROOT::Core ROOT::RIO ROOT::Tree ROOT::Hist)
set_target_properties(simc_root_identity PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)

set(SIMC_BASELINE_DIR "$ENV{SIMC_BASELINES}" CACHE PATH
    "Reference outputs of earlier commits for the output-identity tests")
simc_strict_require_dirs(SIMC_BASELINE_DIR)   # STYLE.R0: tools/check_all.sh: missing baselines = configuration error
if(NOT SIMC_BASELINE_DIR)   # empty: a non-existent placeholder, the identity tests skip (77)
    set(SIMC_BASELINE_DIR "${CMAKE_BINARY_DIR}/not_configured_SIMC_BASELINE_DIR")
endif()
set(SIMC_BASELINE_COMMIT "5f6bb73_glibc243" CACHE STRING "Commit whose outputs are the identity baseline")

foreach(_p "rad;eep_h_elastic_rad_A" "norad;eep_h_elastic_norad_A" "phsp;acc_phsp_hms_shms_A")
    list(GET _p 0 _tag)
    list(GET _p 1 _inp)
    add_test(NAME regression_identity_${_tag}
             COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/output_identity.sh $<TARGET_FILE:simcpp> $<TARGET_FILE:simc_root_identity>
                     ${SIMC_FORTRAN_DIR}/infiles/${_inp}.inp 4242 dir_${_tag}_s4242
                     ${SIMC_BASELINE_DIR}/${SIMC_BASELINE_COMMIT}_${_tag}_s4242
                     ${CMAKE_CURRENT_BINARY_DIR}/identity_${_tag} --fortran-compat)
    set_tests_properties(regression_identity_${_tag} PROPERTIES SKIP_RETURN_CODE 77 TIMEOUT 1200
                         LABELS regression)
endforeach()

# P7.5 (D-031): the DEFAULT (corrected) mode against its own baselines, produced by commit 08812e6
# (SIMC_BASELINE_DIR/<commit>_corrected_<tag>_s4242/, README.txt there lists the differences to the f9cea51 ones).
# MSC.1c (D-093): the default-mode HMS Cherenkov correction changes every default-mode run with mc_smear and an HMS arm;
# all corrected_* baselines (every family) were regenerated ONCE by commit 1afa38c (regen_baselines.sh --only corrected).
# Proof that they differ from 1aad1f0_glibc243_corrected_* only by that correction: the 13 regression_corrected_*
# commands with --settings {"corrections": {"hms_cherenkov_gas": false}} reproduce the 1aad1f0 folders bitwise
# (simc_runs/20261201_040225_MSC.1c_baseline_proof). The compat (identity) baselines are unchanged.
set(SIMC_CORRECTED_BASELINE_COMMIT "5f6bb73_glibc243" CACHE STRING "Commit whose corrected-mode outputs are the identity baseline")
foreach(_p "rad;eep_h_elastic_rad_A" "norad;eep_h_elastic_norad_A" "phsp;acc_phsp_hms_shms_A")
    list(GET _p 0 _tag)
    list(GET _p 1 _inp)
    add_test(NAME regression_corrected_${_tag}
             COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/output_identity.sh $<TARGET_FILE:simcpp> $<TARGET_FILE:simc_root_identity>
                     ${SIMC_FORTRAN_DIR}/infiles/${_inp}.inp 4242 dir_${_tag}_s4242
                     ${SIMC_BASELINE_DIR}/${SIMC_CORRECTED_BASELINE_COMMIT}_corrected_${_tag}_s4242
                     ${CMAKE_CURRENT_BINARY_DIR}/corrected_${_tag})
    set_tests_properties(regression_corrected_${_tag} PROPERTIES SKIP_RETURN_CODE 77 TIMEOUT 1200
                         LABELS regression)
endforeach()

# P8.2: D(e,e'p) and Fe-56(e,e'p) (rad, seed 4242, 20000 events) against the baselines of commit 508633a, in both modes
# (SIMC_BASELINE_DIR/508633a_[corrected_]eep_<tag>_n20k_s4242/). Inputs: the P8.F1 L2 inputs in reference/runs.
set(SIMC_EEP_BASELINE_COMMIT "5f6bb73_glibc243" CACHE STRING "Commit whose D/A(e,e'p) outputs are the identity baseline")
foreach(_tag d_rad fe56_rad)
    set(_inp ${SIMC_REFERENCE_DIR}/runs/eep_${_tag}_A/eep_${_tag}_A.inp)
    add_test(NAME regression_identity_eep_${_tag}
             COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/output_identity.sh $<TARGET_FILE:simcpp> $<TARGET_FILE:simc_root_identity>
                     ${_inp} 4242 dir_eep_${_tag}_s4242
                     ${SIMC_BASELINE_DIR}/${SIMC_EEP_BASELINE_COMMIT}_eep_${_tag}_n20k_s4242
                     ${CMAKE_CURRENT_BINARY_DIR}/identity_eep_${_tag} --fortran-compat --ngen 20000)
    add_test(NAME regression_corrected_eep_${_tag}
             COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/output_identity.sh $<TARGET_FILE:simcpp> $<TARGET_FILE:simc_root_identity>
                     ${_inp} 4242 dir_eep_${_tag}_s4242
                     ${SIMC_BASELINE_DIR}/${SIMC_CORRECTED_BASELINE_COMMIT}_corrected_eep_${_tag}_n20k_s4242
                     ${CMAKE_CURRENT_BINARY_DIR}/corrected_eep_${_tag} --ngen 20000)
    set_tests_properties(regression_identity_eep_${_tag} regression_corrected_eep_${_tag} PROPERTIES
                         SKIP_RETURN_CODE 77 TIMEOUT 1200 LABELS regression)
endforeach()

# P9.2: exclusive pion production (pi+ H with decay in flight, pi- D; K1, rad, seed 4242, 20000 events) against the
# baselines of commit 3b27d5c, in both modes (SIMC_BASELINE_DIR/3b27d5c_[corrected_]pion_<tag>_n20k_s4242/). Inputs: the
# P9.F1 L2 inputs in reference/runs.
set(SIMC_PION_BASELINE_COMMIT "5f6bb73_glibc243" CACHE STRING "Commit whose pion outputs are the identity baseline")
foreach(_tag h_k1_rad_dec1 d_k1_pim_rad_dec1)
    set(_inp ${SIMC_REFERENCE_DIR}/runs/pion_${_tag}_A/pion_${_tag}_A.inp)
    add_test(NAME regression_identity_pion_${_tag}
             COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/output_identity.sh $<TARGET_FILE:simcpp> $<TARGET_FILE:simc_root_identity>
                     ${_inp} 4242 dir_pion_${_tag}_s4242
                     ${SIMC_BASELINE_DIR}/${SIMC_PION_BASELINE_COMMIT}_pion_${_tag}_n20k_s4242
                     ${CMAKE_CURRENT_BINARY_DIR}/identity_pion_${_tag} --fortran-compat --ngen 20000)
    add_test(NAME regression_corrected_pion_${_tag}
             COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/output_identity.sh $<TARGET_FILE:simcpp> $<TARGET_FILE:simc_root_identity>
                     ${_inp} 4242 dir_pion_${_tag}_s4242
                     ${SIMC_BASELINE_DIR}/${SIMC_CORRECTED_BASELINE_COMMIT}_corrected_pion_${_tag}_n20k_s4242
                     ${CMAKE_CURRENT_BINARY_DIR}/corrected_pion_${_tag} --ngen 20000)
    set_tests_properties(regression_identity_pion_${_tag} regression_corrected_pion_${_tag} PROPERTIES
                         SKIP_RETURN_CODE 77 TIMEOUT 1200 LABELS regression)
endforeach()

# P10.2: kaon production (K+ Lambda H with decay in flight, K+ Sigma- D; K1, rad, seed 4242, 20000 events) against the
# baselines of commit 1275770, in both modes (SIMC_BASELINE_DIR/1275770_[corrected_]kaon_<tag>_n20k_s4242/). Inputs: the
# P10.F1 L2 inputs in reference/runs.
set(SIMC_KAON_BASELINE_COMMIT "5f6bb73_glibc243" CACHE STRING "Commit whose kaon outputs are the identity baseline")
foreach(_tag h_k1_rad_dec1 d_k1_sigm_rad_dec1)
    set(_inp ${SIMC_REFERENCE_DIR}/runs/kaon_${_tag}_A/kaon_${_tag}_A.inp)
    add_test(NAME regression_identity_kaon_${_tag}
             COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/output_identity.sh $<TARGET_FILE:simcpp> $<TARGET_FILE:simc_root_identity>
                     ${_inp} 4242 dir_kaon_${_tag}_s4242
                     ${SIMC_BASELINE_DIR}/${SIMC_KAON_BASELINE_COMMIT}_kaon_${_tag}_n20k_s4242
                     ${CMAKE_CURRENT_BINARY_DIR}/identity_kaon_${_tag} --fortran-compat --ngen 20000)
    add_test(NAME regression_corrected_kaon_${_tag}
             COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/output_identity.sh $<TARGET_FILE:simcpp> $<TARGET_FILE:simc_root_identity>
                     ${_inp} 4242 dir_kaon_${_tag}_s4242
                     ${SIMC_BASELINE_DIR}/${SIMC_CORRECTED_BASELINE_COMMIT}_corrected_kaon_${_tag}_n20k_s4242
                     ${CMAKE_CURRENT_BINARY_DIR}/corrected_kaon_${_tag} --ngen 20000)
    set_tests_properties(regression_identity_kaon_${_tag} regression_corrected_kaon_${_tag} PROPERTIES
                         SKIP_RETURN_CODE 77 TIMEOUT 1200 LABELS regression)
endforeach()

# P11.1: Delta region H(e,e'p)pi (D1: SHMS e-, HMS p; rad, seed 4242, 20000 events) against the baselines of commit 074cced
# (glibc 2.43 / gcc 16.2.1 / ROOT 6.40.04), in both modes (SIMC_BASELINE_DIR/51e86c2_glibc243_[corrected_]delta_h_d1_rad_n20k_s4242/ since P14.2: the 074cced compat
# baseline differs only in the sign of 9 sigcm NaNs, now the Fortran sign (sig_blok operand order, commit 51e86c2);
# validation/scripts/regen_baselines.sh --only delta). Input: the P11.F1 L2 input in reference/runs.
set(SIMC_DELTA_BASELINE_COMMIT "5f6bb73_glibc243" CACHE STRING "Commit whose Delta outputs are the identity baseline")
foreach(_tag h_d1_rad)
    set(_inp ${SIMC_REFERENCE_DIR}/runs/delta_${_tag}_A/delta_${_tag}_A.inp)
    add_test(NAME regression_identity_delta_${_tag}
             COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/output_identity.sh $<TARGET_FILE:simcpp> $<TARGET_FILE:simc_root_identity>
                     ${_inp} 4242 dir_delta_${_tag}_s4242
                     ${SIMC_BASELINE_DIR}/${SIMC_DELTA_BASELINE_COMMIT}_delta_${_tag}_n20k_s4242
                     ${CMAKE_CURRENT_BINARY_DIR}/identity_delta_${_tag} --fortran-compat --ngen 20000)
    add_test(NAME regression_corrected_delta_${_tag}
             COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/output_identity.sh $<TARGET_FILE:simcpp> $<TARGET_FILE:simc_root_identity>
                     ${_inp} 4242 dir_delta_${_tag}_s4242
                     ${SIMC_BASELINE_DIR}/${SIMC_CORRECTED_BASELINE_COMMIT}_corrected_delta_${_tag}_n20k_s4242
                     ${CMAKE_CURRENT_BINARY_DIR}/corrected_delta_${_tag} --ngen 20000)
    set_tests_properties(regression_identity_delta_${_tag} regression_corrected_delta_${_tag} PROPERTIES
                         SKIP_RETURN_CODE 77 TIMEOUT 1200 LABELS regression)
endforeach()

# P12.2: SIDIS H(e,e'pi+)X (K1: HMS e-, SHMS pi+; rad, seed 4242, 20000 events) against the baselines of commit 31b4232
# (glibc 2.43 / gcc 16.2.1 / ROOT 6.40.04), in both modes (SIMC_BASELINE_DIR/31b4232_glibc243_[corrected_]sidis_h_k1_pip_rad_n20k_s4242/,
# validation/scripts/regen_baselines.sh --only sidis). Input: the P12.F1 L2 input in reference/runs.
set(SIMC_SIDIS_BASELINE_COMMIT "5f6bb73_glibc243" CACHE STRING "Commit whose SIDIS outputs are the identity baseline")
foreach(_tag h_k1_pip_rad)
    set(_inp ${SIMC_REFERENCE_DIR}/runs/sidis_${_tag}_A/sidis_${_tag}_A.inp)
    add_test(NAME regression_identity_sidis_${_tag}
             COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/output_identity.sh $<TARGET_FILE:simcpp> $<TARGET_FILE:simc_root_identity>
                     ${_inp} 4242 dir_sidis_${_tag}_s4242
                     ${SIMC_BASELINE_DIR}/${SIMC_SIDIS_BASELINE_COMMIT}_sidis_${_tag}_n20k_s4242
                     ${CMAKE_CURRENT_BINARY_DIR}/identity_sidis_${_tag} --fortran-compat --ngen 20000)
    add_test(NAME regression_corrected_sidis_${_tag}
             COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/output_identity.sh $<TARGET_FILE:simcpp> $<TARGET_FILE:simc_root_identity>
                     ${_inp} 4242 dir_sidis_${_tag}_s4242
                     ${SIMC_BASELINE_DIR}/${SIMC_CORRECTED_BASELINE_COMMIT}_corrected_sidis_${_tag}_n20k_s4242
                     ${CMAKE_CURRENT_BINARY_DIR}/corrected_sidis_${_tag} --ngen 20000)
    set_tests_properties(regression_identity_sidis_${_tag} regression_corrected_sidis_${_tag} PROPERTIES
                         SKIP_RETURN_CODE 77 TIMEOUT 1200 LABELS regression)
endforeach()

# P13.2: exclusive rho H(e,e'pi+)[rho] (K1: HMS e-, SHMS pi; rad, seed 4242, 1000 events: ~2.9e6 tries) against the
# baselines of commit e6feaf0 (glibc 2.43 / gcc 16.2.1 / ROOT 6.40.04), in both modes
# (SIMC_BASELINE_DIR/e6feaf0_glibc243_[corrected_]rho_h_k1_rad_n1k_s4242/, validation/scripts/regen_baselines.sh --only rho).
set(SIMC_RHO_BASELINE_COMMIT "5f6bb73_glibc243" CACHE STRING "Commit whose rho outputs are the identity baseline")
foreach(_tag h_k1_rad)
    set(_inp ${SIMC_REFERENCE_DIR}/runs/rho_${_tag}_A/rho_${_tag}_A.inp)
    add_test(NAME regression_identity_rho_${_tag}
             COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/output_identity.sh $<TARGET_FILE:simcpp> $<TARGET_FILE:simc_root_identity>
                     ${_inp} 4242 dir_rho_${_tag}_s4242
                     ${SIMC_BASELINE_DIR}/${SIMC_RHO_BASELINE_COMMIT}_rho_${_tag}_n1k_s4242
                     ${CMAKE_CURRENT_BINARY_DIR}/identity_rho_${_tag} --fortran-compat --ngen 1000)
    add_test(NAME regression_corrected_rho_${_tag}
             COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/output_identity.sh $<TARGET_FILE:simcpp> $<TARGET_FILE:simc_root_identity>
                     ${_inp} 4242 dir_rho_${_tag}_s4242
                     ${SIMC_BASELINE_DIR}/${SIMC_CORRECTED_BASELINE_COMMIT}_corrected_rho_${_tag}_n1k_s4242
                     ${CMAKE_CURRENT_BINARY_DIR}/corrected_rho_${_tag} --ngen 1000)
    set_tests_properties(regression_identity_rho_${_tag} regression_corrected_rho_${_tag} PROPERTIES
                         SKIP_RETURN_CODE 77 TIMEOUT 1200 LABELS regression)
endforeach()

# P14.3: exclusive H(e,e'pi0)p with the calorimeter (HMS e-, NPS-like arm 8, pizero_ngamma 2; seed 4242, 2000 events) against
# the baselines of commit 17310b4 (glibc 2.43 / gcc 16.2.1 / ROOT 6.40.04), in both modes
# (SIMC_BASELINE_DIR/17310b4_glibc243_[corrected_]calo_excl_h_ng2_n2k_s4242/, validation/scripts/regen_baselines.sh --only calo).
set(SIMC_CALO_BASELINE_COMMIT "5f6bb73_glibc243" CACHE STRING "Commit whose calorimeter outputs are the identity baseline")
foreach(_tag excl_h_ng2)
    set(_inp ${SIMC_REFERENCE_DIR}/runs/p14f2_${_tag}_A/p14f2_${_tag}_A.inp)
    add_test(NAME regression_identity_calo_${_tag}
             COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/output_identity.sh $<TARGET_FILE:simcpp> $<TARGET_FILE:simc_root_identity>
                     ${_inp} 4242 dir_calo_${_tag}_s4242
                     ${SIMC_BASELINE_DIR}/${SIMC_CALO_BASELINE_COMMIT}_calo_${_tag}_n2k_s4242
                     ${CMAKE_CURRENT_BINARY_DIR}/identity_calo_${_tag} --fortran-compat --ngen 2000)
    add_test(NAME regression_corrected_calo_${_tag}
             COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/output_identity.sh $<TARGET_FILE:simcpp> $<TARGET_FILE:simc_root_identity>
                     ${_inp} 4242 dir_calo_${_tag}_s4242
                     ${SIMC_BASELINE_DIR}/${SIMC_CORRECTED_BASELINE_COMMIT}_corrected_calo_${_tag}_n2k_s4242
                     ${CMAKE_CURRENT_BINARY_DIR}/corrected_calo_${_tag} --ngen 2000)
    set_tests_properties(regression_identity_calo_${_tag} regression_corrected_calo_${_tag} PROPERTIES
                         SKIP_RETURN_CODE 77 TIMEOUT 1200 LABELS regression)
endforeach()

# U.3: label "regression_upstream" — full-run identity against the upstream SIMC 59ccdf6 reference set reference/runs/u59_*
# (U.F2: the inputs of the earlier reference runs re-run with simc_gfortran 59ccdf6): simc++ RANLUX + --fortran-compat,
# one u59 folder per test through validation/scripts/u3_upstream_identity.sh (which decides from the reference what is
# compared: FULL .hist/.geni/.gen/tree, NONTU, A5 tree vs .bin, STOP_A2, STOP, SWEEP). The sweep over all 132 folders is
# the script itself, its result is on disk (simc_runs/*_U.3_upstream_identity/summary.tsv). The rho runs take ~2 h each,
# so rho is checked as a prefix: --ngen 2000 and the first 2000 entries of the 100000-entry reference tree (NGEN_PREFIX).
# STYLE.RET (D-097): the P15.2 label "regression_shipped" compared the same inputs with the SIMC (January 2026) runs
# (compat target 294f662, legacy tree layout); those tests are re-pointed here to the u59 run of the same input (second
# group below). Not re-pointed (no u59 run): the 1000-event captures p15f1_pi0_shms_cap and p15f2_poltar_cap, whose
# inputs are covered by u59_p15f1_pi0_shms_A and u59_shipped_poltar_exclusivepion_example.
# Labels "regression_upstream;slow"; skipped (77) without reference.
set(SIMC_U59_FOLDERS
    u59_p14f1_eep_sos_A                    # SOS (eep)
    u59_p14f1_hrs_LeRp_rad_A               # HRS-L electron, HRS-R proton
    u59_p14f2_eep_caloe_A                  # calorimeter electron arm
    u59_p15f2_poltar_bphi0                 # polarized-target field
    u59_p15f2_poltar_pi0                   # A5: pi0 + field, 84 columns, tree vs .bin columns 1-80
    u59_p15f1_eep_sm1_A u59_p15f1_pion_sm1_A   # spect_mode
    u59_p15f1_pi0_hms_A u59_p15f1_pi0_shms_A   # pi0 -> 2 gamma, HMS / SHMS hadron arm
    u59_kaon_d_k1_sigm_rad_dec1_A_nontu    # kaon decay ON (1fae2d7 transp.f:158), Nntu = 0
    u59_shipped_test_kaon_d_pct            # kaon Nntu = 1: upstream STOP (A2), simc++ U-A2 runs, vs the _nontu copy
    u59_shipped_fpi12_deltapp              # H which_pion=3 (20d46fc dbase.f:832), runs since 59ccdf6
    u59_eep_h_test_pctnames                # toolchain-only class (glibc 2.43 Weight)
    u59_shipped_mc_neg_h_z37_ptbin         # SIDIS (pfermi refill)
    u59_shipped_test_pion_d_pct            # pion D
    u59_shipped_test_delta_h2_pct          # Delta
    u59_sidis_d_k1_pip_fermi_rad_A         # STOP as before (Ctq5Pdf), partial tree of 182 events
    u59_delta_d_d1_rad_A                   # STOP as before (dbase)
    u59_shipped_sweep                      # 18 legacy inputs: same STOP and not-registered list; temp
    # STYLE.RET: the former regression_shipped_<x> (P15.2), now against u59_<x> (the duplicates of the list above are
    # not repeated: p15f1_eep_sm1_A, p15f1_pion_sm1_A, p15f1_pi0_{shms,hms}_A, shipped_mc_neg_h_z37_ptbin,
    # shipped_test_delta_h2_pct, shipped_test_kaon_d_pct, shipped_test_pion_d_pct, eep_h_test_pctnames,
    # p15f2_poltar_pi0, p15f2_poltar_bphi0)
    u59_p15f1_eep_smm1_A u59_p15f1_eep_smm2_A u59_p15f1_phsp_sm1_A
    u59_shipped_eep_hydrogen_q8 u59_shipped_fpi12_test u59_shipped_test_eep_fe u59_shipped_test_eep_fe_bh
    u59_shipped_poltar_exclusivepion_example u59_shipped_inputfile_protoype_pct u59_shipped_mc_neg_d_z85_zbin_pct
    u59_shipped_test_delta_pct u59_shipped_test_delta2_pct u59_shipped_test_eep_d_pct u59_shipped_test_eep_fe_pct
    u59_shipped_test_eep_fe_bh_pct u59_shipped_test_kaon_c12_pct u59_shipped_test_kaon_he3_pct
    u59_shipped_test_kaon_he4_pct u59_shipped_test_pion_he_pct
    u59_nps_excl_pi0_test u59_nps_excl_pi0_ld2_proton_test u59_nps_excl_pi0_ld2_neutron_test u59_nps_delta_pi0_test
    u59_nps_sidis_pi0_test u59_hms_shms_validation
    u59_p15f2_poltar_pol0 u59_p15f2_poltar_bphi90 u59_p15f2_poltar_bangle5
    u59_kaon_h_k1_norad_dec0_A             # STYLE.RET: was l1_simcrun_ranlux_kaon_h_k1_norad_dec0_A (P15.1, D-058)
    )
foreach(_f ${SIMC_U59_FOLDERS})
    add_test(NAME regression_upstream_${_f}
             COMMAND ${CMAKE_SOURCE_DIR}/validation/scripts/u3_upstream_identity.sh $<TARGET_FILE:simcpp>
                     $<TARGET_FILE:simc_root_identity> ${CMAKE_CURRENT_BINARY_DIR}/upstream_${_f} ${_f})
    set_tests_properties(regression_upstream_${_f} PROPERTIES SKIP_RETURN_CODE 77 TIMEOUT 1800
                         ENVIRONMENT "REF=${SIMC_REFERENCE_DIR}/runs;JOBS=1" LABELS "regression_upstream;slow")
endforeach()
add_test(NAME regression_upstream_u59_rho_h_k1_norad_A_prefix2000
         COMMAND ${CMAKE_SOURCE_DIR}/validation/scripts/u3_upstream_identity.sh $<TARGET_FILE:simcpp>
                 $<TARGET_FILE:simc_root_identity> ${CMAKE_CURRENT_BINARY_DIR}/upstream_rho_prefix u59_rho_h_k1_norad_A)
set_tests_properties(regression_upstream_u59_rho_h_k1_norad_A_prefix2000 PROPERTIES SKIP_RETURN_CODE 77 TIMEOUT 1800
                     ENVIRONMENT "REF=${SIMC_REFERENCE_DIR}/runs;JOBS=1;NGEN_PREFIX=2000" LABELS "regression_upstream;slow")
# simc_root_identity --first / --bin (U.3) on a small known case: the A5 run above exercises --bin; --first on itself
add_test(NAME simc_root_identity_modes
         COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/root_identity_modes.sh $<TARGET_FILE:simc_root_identity>
                 ${SIMC_REFERENCE_DIR}/runs ${CMAKE_CURRENT_BINARY_DIR}/root_identity_modes)
set_tests_properties(simc_root_identity_modes PROPERTIES SKIP_RETURN_CODE 77 TIMEOUT 120 LABELS "regression")

# P15.4: the parallel event loop (--threads N; docs/manual/markdown/reference/PERFORMANCE.md). Reproducibility: two runs with the same (seed, N) are
# identical (H(e,e'p) rad: HMS+SHMS; the polarized-target pion example: target field + pion + SHMS); --threads 1 is the
# sequential loop bit for bit; --threads > 1 is refused with --fortran-compat and with the rng "ranlux".
add_test(NAME threads_reproducibility_eep
         COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/threads_test.sh repro $<TARGET_FILE:simcpp> $<TARGET_FILE:simc_root_identity>
                 ${SIMC_FORTRAN_DIR}/infiles/eep_h_elastic_rad_A.inp ${CMAKE_CURRENT_BINARY_DIR}/threads_repro_eep 3 3001)
add_test(NAME threads_reproducibility_poltar
         COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/threads_test.sh repro $<TARGET_FILE:simcpp> $<TARGET_FILE:simc_root_identity>
                 ${SIMC_REFERENCE_DIR}/runs/shipped_poltar_exclusivepion_example/poltar_exclusivepion_example.inp
                 ${CMAKE_CURRENT_BINARY_DIR}/threads_repro_poltar 4 200)
add_test(NAME threads_one_is_sequential
         COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/threads_test.sh one $<TARGET_FILE:simcpp> $<TARGET_FILE:simc_root_identity>
                 ${SIMC_FORTRAN_DIR}/infiles/eep_h_elastic_rad_A.inp ${CMAKE_CURRENT_BINARY_DIR}/threads_one 2000)
add_test(NAME threads_refusal
         COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/threads_test.sh refuse $<TARGET_FILE:simcpp>
                 ${SIMC_FORTRAN_DIR}/infiles/eep_h_elastic_rad_A.inp ${CMAKE_CURRENT_BINARY_DIR}/threads_refusal)
set_tests_properties(threads_reproducibility_eep threads_reproducibility_poltar threads_one_is_sequential threads_refusal
                     PROPERTIES SKIP_RETURN_CODE 77 TIMEOUT 900 LABELS "regression;threads")
# STYLE.R4 (R3 follow-up): the same two rules in the default mode with Fortran-behaviour corrections switched off
# (CompatPolicy keys false through --settings): sf_lookup_last_interval (SAVEd interpolation state; Benhar C12 SF),
# kaon_survival_zaero / sidis_survival_zaero (decay-OFF survival path: SAVEd zaero for the SHMS hadron arm),
# rotate_exact_raddeg (COSY rotations at the HMS dipole apertures). --threads 2; a key that does not apply to an
# input is harmless.
set(_thr_corr_keys sf_lookup_last_interval kaon_survival_zaero sidis_survival_zaero rotate_exact_raddeg)
foreach(_c "eep_c12;eep_c12_rad_A;2000" "kaon;kaon_h_k1_rad_dec0_A;1000" "sidis;sidis_h_k1_kp_rad_A;1000")
    list(GET _c 0 _t)
    list(GET _c 1 _i)
    list(GET _c 2 _n)
    add_test(NAME threads_corrections_off_${_t}
             COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/threads_test.sh corr $<TARGET_FILE:simcpp>
                     $<TARGET_FILE:simc_root_identity> ${SIMC_FORTRAN_DIR}/infiles/${_i}.inp
                     ${CMAKE_CURRENT_BINARY_DIR}/threads_corr_${_t} 2 ${_n} ${_thr_corr_keys})
    set_tests_properties(threads_corrections_off_${_t} PROPERTIES SKIP_RETURN_CODE 77 TIMEOUT 900
                         LABELS "regression;threads")
endforeach()

# RT2.C1: the four external HEEP benchmark inputs (SIMC++_Project/RealTests; the archived RT2 inputs of seed 1001 in
# SIMC_REFERENCE_DIR/runs/rt2_<input>_s1001_n200000/), 20000 events, seed 4242, in both modes, against baselines of
# commit 77ccd25 (validation/scripts/regen_baselines.sh --commit 77ccd25 --only rt2_): compat with the RANLUX generator
# (regression_identity_rt2_*) and the default mode (regression_corrected_rt2_*). Every later change must reproduce them
# byte for byte (as the other regression tests). regression_rt2_alloff_equals_compat_*: the default mode with every
# "corrections" switch off reproduces the compat physics with the same generator (tree, .gen; .hist/.geni apart from
# report-text fixes) - the completeness check of the RT2.C1 ablation.
set(SIMC_RT2_BASELINE_COMMIT "77ccd25_glibc243" CACHE STRING "Commit whose outputs are the RT2 HEEP baselines")
foreach(_t heep_5750_q19_hms_sos_rad heep_5750_q19_hms_sos_norad heep_10600_q4_hms_shms_rad heep_10600_q4_hms_shms_norad)
    set(_inp ${SIMC_REFERENCE_DIR}/runs/rt2_${_t}_s1001_n200000/rt2_${_t}_s1001_n200000.inp)
    simc_strict_require_files(${_inp} ${SIMC_BASELINE_DIR}/${SIMC_RT2_BASELINE_COMMIT}_rt2_${_t}_n20k_s4242
                              ${SIMC_BASELINE_DIR}/${SIMC_RT2_BASELINE_COMMIT}_corrected_rt2_${_t}_n20k_s4242)
    add_test(NAME regression_identity_rt2_${_t}
             COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/output_identity.sh $<TARGET_FILE:simcpp> $<TARGET_FILE:simc_root_identity>
                     ${_inp} 4242 dir_rt2_${_t}_s4242 ${SIMC_BASELINE_DIR}/${SIMC_RT2_BASELINE_COMMIT}_rt2_${_t}_n20k_s4242
                     ${CMAKE_CURRENT_BINARY_DIR}/identity_rt2_${_t}
                     --fortran-compat --pipeline ${CMAKE_SOURCE_DIR}/validation/scripts/rt2/ranlux.json --ngen 20000)
    add_test(NAME regression_corrected_rt2_${_t}
             COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/output_identity.sh $<TARGET_FILE:simcpp> $<TARGET_FILE:simc_root_identity>
                     ${_inp} 4242 dir_rt2_${_t}_s4242
                     ${SIMC_BASELINE_DIR}/${SIMC_RT2_BASELINE_COMMIT}_corrected_rt2_${_t}_n20k_s4242
                     ${CMAKE_CURRENT_BINARY_DIR}/corrected_rt2_${_t} --ngen 20000)
    add_test(NAME regression_rt2_alloff_equals_compat_${_t}
             COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/alloff_vs_compat.sh $<TARGET_FILE:simcpp> $<TARGET_FILE:simc_root_identity>
                     ${_inp} 4242 20000 ${CMAKE_CURRENT_BINARY_DIR}/alloff_rt2_${_t})
    set_tests_properties(regression_identity_rt2_${_t} regression_corrected_rt2_${_t}
                         regression_rt2_alloff_equals_compat_${_t} PROPERTIES SKIP_RETURN_CODE 77 TIMEOUT 600 LABELS regression)
endforeach()

# STYLE.R3: the default mode with EVERY correction of simc::CompatPolicy switched off (--settings file written by
# test_compat_policy alloff-json, fixture compat_policy_alloff_json) reproduces the --fortran-compat run with the same
# generator (mt64) and seed: the h10 tree and every histogram of the .root, the .gen, and the .hist / .geni apart from
# the time stamps. This proves, for every reaction family of the regression baselines and the RT2 HEEP inputs, that every
# compat-mode branch reads the policy (no branch reads the mode itself).
set(_alloff_json ${CMAKE_CURRENT_BINARY_DIR}/compat_policy_alloff.json)
add_test(NAME compat_policy_alloff_json COMMAND $<TARGET_FILE:test_compat_policy> alloff-json ${_alloff_json})
set_tests_properties(compat_policy_alloff_json PROPERTIES FIXTURES_SETUP compat_alloff LABELS "unit;regression")
set(_alloff_inputs
    "eep_h_elastic_rad;${SIMC_FORTRAN_DIR}/infiles/eep_h_elastic_rad_A.inp"
    "acc_phsp_hms_shms;${SIMC_FORTRAN_DIR}/infiles/acc_phsp_hms_shms_A.inp")
foreach(_r eep_d_rad_A eep_fe56_rad_A pion_h_k1_rad_dec1_A pion_d_k1_pim_rad_dec1_A kaon_h_k1_rad_dec1_A
           kaon_d_k1_sigm_rad_dec1_A delta_h_d1_rad_A sidis_h_k1_pip_rad_A rho_h_k1_rad_A p14f2_excl_h_ng2_A)
    list(APPEND _alloff_inputs "${_r};${SIMC_REFERENCE_DIR}/runs/${_r}/${_r}.inp")
endforeach()
foreach(_t heep_5750_q19_hms_sos_rad heep_10600_q4_hms_shms_rad)
    list(APPEND _alloff_inputs "rt2_${_t};${SIMC_REFERENCE_DIR}/runs/rt2_${_t}_s1001_n200000/rt2_${_t}_s1001_n200000.inp")
endforeach()
set(_n 0)   # _alloff_inputs = tag, input, tag, input, ...
list(LENGTH _alloff_inputs _len)
while(_n LESS _len)
    list(GET _alloff_inputs ${_n} _tag)
    math(EXPR _m "${_n} + 1")
    list(GET _alloff_inputs ${_m} _inp)
    simc_strict_require_files(${_inp})
    add_test(NAME regression_alloff_all_equals_compat_${_tag}
             COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/alloff_vs_compat.sh $<TARGET_FILE:simcpp> $<TARGET_FILE:simc_root_identity>
                     ${_inp} 4242 2000 ${CMAKE_CURRENT_BINARY_DIR}/alloff_all_${_tag} ${_alloff_json})
    set_tests_properties(regression_alloff_all_equals_compat_${_tag} PROPERTIES SKIP_RETURN_CODE 77 TIMEOUT 600
                         FIXTURES_REQUIRED compat_alloff LABELS regression)
    math(EXPR _n "${_n} + 2")
endwhile()
