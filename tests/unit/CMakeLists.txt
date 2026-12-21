# tests/unit — framework unit tests (CTest). Reference data outside the repo is passed as
# arguments; a test returns 77 (SKIP) when that data is missing.

function(simc_unit_test name)
    add_executable(${name} ${name}.cpp)
    target_link_libraries(${name} PRIVATE simcfw)
endfunction()

simc_unit_test(test_parameters)
simc_unit_test(test_inp_reader)
simc_unit_test(test_inp_reference)
simc_unit_test(test_stage_headers)

set(_csv ${SIMC_REFERENCE_DIR}/functions/_inputs/inp_variables.csv)
set(_runs ${SIMC_REFERENCE_DIR}/runs)

add_test(NAME params_completeness COMMAND test_parameters completeness ${_csv})
add_test(NAME params_json_roundtrip COMMAND test_parameters json)
add_test(NAME inp_reader_ctp_semantics COMMAND test_inp_reader)
add_test(NAME inp_convert_all_infiles COMMAND test_inp_reference all_infiles ${SIMC_FORTRAN_DIR}/infiles)
add_test(NAME inp_vs_hist_eep_h_test_pctnames COMMAND test_inp_reference hist
         ${_runs}/eep_h_test_pctnames/eep_h_test_pctnames.inp ${_runs}/eep_h_test_pctnames/eep_h_test_pctnames.hist)
add_test(NAME inp_vs_hist_hms_shms_validation COMMAND test_inp_reference hist
         ${_runs}/hms_shms_validation/test_hms_shms_validation.inp ${_runs}/hms_shms_validation/test_hms_shms_validation.hist)
add_test(NAME inp_not_registered_eep_h_test COMMAND test_inp_reference notreg
         ${_runs}/eep_h_test/test_eep_h.inp ${_runs}/eep_h_test/test_eep_h.out 46)
add_test(NAME inp_not_registered_hms_shms_validation COMMAND test_inp_reference notreg
         ${_runs}/hms_shms_validation/test_hms_shms_validation.inp ${_runs}/hms_shms_validation/test_hms_shms_validation.out 20)
add_test(NAME inp_not_registered_eep_h_test_pctnames COMMAND test_inp_reference notreg
         ${_runs}/eep_h_test_pctnames/eep_h_test_pctnames.inp ${_runs}/eep_h_test_pctnames/eep_h_test_pctnames.out 0)
add_test(NAME stage_headers_and_registry COMMAND test_stage_headers)
# (skipped, exit 77, when the reference input is absent: tests/skip_if_missing.sh)
add_test(NAME inp2json_cli COMMAND ${CMAKE_SOURCE_DIR}/tests/skip_if_missing.sh ${_runs}/eep_h_test_pctnames/eep_h_test_pctnames.inp --
         $<TARGET_FILE:inp2json> -q -o ${CMAKE_BINARY_DIR}/inp2json_eep_h_test_pctnames.json
         --table=${CMAKE_BINARY_DIR}/inp2json_eep_h_test_pctnames.table.txt
         ${_runs}/eep_h_test_pctnames/eep_h_test_pctnames.inp)
set_tests_properties(inp2json_cli PROPERTIES SKIP_RETURN_CODE 77)

set_tests_properties(params_completeness inp_convert_all_infiles
    inp_vs_hist_eep_h_test_pctnames inp_vs_hist_hms_shms_validation
    inp_not_registered_eep_h_test inp_not_registered_hms_shms_validation
    inp_not_registered_eep_h_test_pctnames
    PROPERTIES SKIP_RETURN_CODE 77)

# ---- P1.4 output sinks
add_executable(test_output_sinks test_output_sinks.cpp)
target_link_libraries(test_output_sinks PRIVATE simcfw_root)
add_executable(test_hist2json test_hist2json.cpp)
target_link_libraries(test_hist2json PRIVATE simcfw)

add_test(NAME output_sinks COMMAND test_output_sinks
         ${_runs}/up_eep_h_elastic_rad_A/eep_h_elastic_rad_A.root ${CMAKE_SOURCE_DIR}/docs/manual/markdown/reference/summary.schema.json)
set(_hist_runs eep_h_elastic_norad_A eep_h_elastic_norad_B eep_h_elastic_rad_A eep_h_elastic_rad_B
               acc_phsp_hms_shms_A acc_phsp_hms_shms_B)
foreach(r ${_hist_runs})
    add_test(NAME hist2json_${r} COMMAND test_hist2json ${_runs}/${r}/${r}.hist ${CMAKE_SOURCE_DIR}/docs/manual/markdown/reference/summary.schema.json)
endforeach()
add_test(NAME hist2json_eep_h_test_pctnames COMMAND test_hist2json
         ${_runs}/eep_h_test_pctnames/eep_h_test_pctnames.hist ${CMAKE_SOURCE_DIR}/docs/manual/markdown/reference/summary.schema.json)
add_test(NAME hist2json_hms_shms_validation COMMAND test_hist2json
         ${_runs}/hms_shms_validation/test_hms_shms_validation.hist ${CMAKE_SOURCE_DIR}/docs/manual/markdown/reference/summary.schema.json)
set_tests_properties(output_sinks hist2json_eep_h_test_pctnames hist2json_hms_shms_validation PROPERTIES SKIP_RETURN_CODE 77)
foreach(r ${_hist_runs})
    set_tests_properties(hist2json_${r} PROPERTIES SKIP_RETURN_CODE 77)
endforeach()
include(${CMAKE_CURRENT_SOURCE_DIR}/setup.cmake OPTIONAL)   # P2.1 setup vs .hist
# P10.4 (D-044): squares are x*x as in gfortran, never std::pow(x, 2) (gcc 16 calls libm pow for it)
add_test(NAME lint_no_pow_square COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/lint_no_pow_square.sh ${CMAKE_SOURCE_DIR})
# STYLE.R0: one source per constant (SimcConstants.h / FortranLiterals.h; exceptions in lint_constants_allow.txt) and no
# value-changing floating-point flags (-march, -ffast-math, -Ofast, -ffp-contract=fast) in the CMake files
add_test(NAME lint_constants COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/lint_constants.sh ${CMAKE_SOURCE_DIR})
add_test(NAME lint_build_flags COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/lint_build_flags.sh ${CMAKE_SOURCE_DIR})
# STYLE.R2: spectrometer geometry in include/simc/spectrometers/<arm>/<Arm>Geometry.h, radiation lengths in
# include/simc/material/DetectorMaterials.h; nothing re-typed elsewhere
add_test(NAME lint_geometry COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/lint_geometry.sh ${CMAKE_SOURCE_DIR})

# STYLE.RET (D-097): the retired options (--compat-target, JSON run.compat_target, --tree-layout legacy, JSON
# output.layout legacy) are refused with exit 2 and a message naming the releases that have them; label "cli"
add_test(NAME cli_retired_options
         COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/cli_retired_options.sh $<TARGET_FILE:simcpp> $<TARGET_FILE:simc_root_identity>
                 $<TARGET_FILE:inp2json> ${SIMC_FORTRAN_DIR}/infiles/eep_h_elastic_rad_A.inp ${CMAKE_CURRENT_BINARY_DIR}/cli_retired_options)
set_tests_properties(cli_retired_options PROPERTIES SKIP_RETURN_CODE 77 TIMEOUT 300)

# OUT.1: the hcana/Podd names of the hs*/ss* columns (--tree-names, aliases/branches) and the metadata simc_info, for
# every arm combination with a reference input: HMS e + SOS p, HMS e + SHMS p (pion: phad cross-check), SHMS e + HMS p
# (+ compat identity and the CLI/JSON option), SOS e + HMS p (Delta: phad), HRS-L e + HRS-R p, HRS-R e + HRS-L p,
# calorimeter e + HMS p (no names for the calorimeter side). Label "cli".
add_executable(simc_tree_names_check tree_names_check.cpp)
target_link_libraries(simc_tree_names_check PRIVATE ROOT::Core ROOT::RIO ROOT::Tree ROOT::TreePlayer nlohmann_json::nlohmann_json)
foreach(_tag hms_sos hms_shms shms_hms sos_hms hrsl_hrsr hrsr_hrsl calo_hms)
    if(_tag STREQUAL "hms_sos")
        set(_a 1 2 ${_runs}/rt_heep_5750_q19_hms_sos_norad_59ccdf6/heep_5750_q19_hms_sos_norad.inp)
    elseif(_tag STREQUAL "hms_shms")
        set(_a 1 5 ${SIMC_FORTRAN_DIR}/infiles/pion_h_k1_rad_dec0_A.inp --phad)
    elseif(_tag STREQUAL "shms_hms")
        set(_a 5 1 ${SIMC_FORTRAN_DIR}/infiles/eep_h_elastic_rad_A.inp --full)
    elseif(_tag STREQUAL "sos_hms")
        set(_a 2 1 ${_runs}/u59_p14f1_delta_sos_A/p14f1_delta_sos_A.inp --phad)
    elseif(_tag STREQUAL "hrsl_hrsr")
        set(_a 4 3 ${_runs}/u59_p14f1_hrs_LeRp_norad_A/p14f1_hrs_LeRp_norad_A.inp)
    elseif(_tag STREQUAL "hrsr_hrsl")
        set(_a 3 4 ${_runs}/u59_p14f1_hrs_ReLp_rad_A/p14f1_hrs_ReLp_rad_A.inp)
    else()
        set(_a 8 1 ${_runs}/u59_p14f2_eep_caloe_A/p14f2_eep_caloe_A.inp)
    endif()
    list(GET _a 0 _e)
    list(GET _a 1 _h)
    list(GET _a 2 _inp)
    set(_opt "")
    list(LENGTH _a _n)
    if(_n GREATER 3)
        list(GET _a 3 _opt)
    endif()
    add_test(NAME cli_tree_names_${_tag}
             COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/cli_tree_names.sh $<TARGET_FILE:simcpp> $<TARGET_FILE:simc_tree_names_check>
                     $<TARGET_FILE:simc_root_identity> $<TARGET_FILE:inp2json> ${_inp} ${_e} ${_h}
                     ${CMAKE_CURRENT_BINARY_DIR}/cli_tree_names_${_tag} ${_opt})
    set_tests_properties(cli_tree_names_${_tag} PROPERTIES SKIP_RETURN_CODE 77 TIMEOUT 600 LABELS cli)
endforeach()

# CTest labels (P7.4): every test of this directory is "unit"; the inp2json command line also "cli".
get_property(_unit_tests DIRECTORY PROPERTY TESTS)
set_property(TEST ${_unit_tests} APPEND PROPERTY LABELS unit)
set_property(TEST inp2json_cli APPEND PROPERTY LABELS cli)
set_property(TEST cli_retired_options APPEND PROPERTY LABELS cli)

# ---- MSC.1d: the scattering-layer tables (material/Layer.h, <Arm>Layers.cpp) against the MSC.0 catalogue: X/X0 per row,
# per-arm totals to the last wire and to the last detector, LayerStack overrides
add_executable(test_layer_tables test_layer_tables.cpp)
target_link_libraries(test_layer_tables PRIVATE simcfw_hms simcfw_shms simcfw_sos simcfw_hrs simcfw_optics simcfw_material simcfw)
add_test(NAME layer_tables COMMAND test_layer_tables)
set_tests_properties(layer_tables PROPERTIES LABELS "unit")

# ---- STYLE.R3: the compat policy object (include/simc/core/CompatPolicy.h): compat = every correction off, default =
# every correction on, each "corrections" key toggles exactly its field, and every field is documented (a row of
# FORTRAN_DIFFERENCES.md, the developer-manual table of section 3.7, the user-manual list in 04_inputs.md)
add_executable(test_compat_policy test_compat_policy.cpp)
target_link_libraries(test_compat_policy PRIVATE simcfw_driver simcfw_hms simcfw_shms simcfw_sos simcfw_hrs simcfw_optics
                      simcfw_material simcfw)
add_test(NAME compat_policy_struct COMMAND test_compat_policy struct)
add_test(NAME compat_policy_setup COMMAND test_compat_policy setup)
add_test(NAME compat_policy_docs COMMAND test_compat_policy docs
         ${CMAKE_SOURCE_DIR}/docs/translation/markdown/FORTRAN_DIFFERENCES.md
         ${CMAKE_SOURCE_DIR}/docs/manual/markdown/developer/03_architecture.md
         ${CMAKE_SOURCE_DIR}/docs/manual/markdown/user/04_inputs.md)
set_tests_properties(compat_policy_struct compat_policy_setup compat_policy_docs PROPERTIES LABELS "unit" SKIP_RETURN_CODE 77)
