cmake_minimum_required(VERSION 3.15)
project(SIMC_CPP VERSION 2.0 LANGUAGES CXX)

# SIMC++ (translation branch): docs/manual/markdown/reference/ARCHITECTURE.md, docs/manual/markdown/reference/DRIVER.md.
# The pre-translation ("legacy") code and its SIMC_BUILD_LEGACY option were removed in P7.2; they are in git history.

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wall -Wextra -pedantic")
# STYLE.R0: no FMA contraction, ever (the bitwise identity tests of both modes assume every a*b+c is rounded twice, as
# gfortran without -march does). Never add -march, -ffast-math, -Ofast or -ffp-contract=fast
# (tests/unit/lint_build_flags.sh).
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -ffp-contract=off")
set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} -g -O0")
set(CMAKE_CXX_FLAGS_RELEASE "${CMAKE_CXX_FLAGS_RELEASE} -O3 -DNDEBUG")

enable_testing()

find_package(ROOT 6.40 REQUIRED COMPONENTS Core Tree Hist RIO TreePlayer)   # TreePlayer: OUT.1 test (TTreeFormula)

# ============================================================================
# Find nlohmann/json
# ============================================================================

find_package(nlohmann_json 3.9.0 QUIET)
if(NOT nlohmann_json_FOUND)
    include(FetchContent)
    FetchContent_Declare(
        json
        GIT_REPOSITORY https://github.com/nlohmann/json.git
        GIT_TAG v3.11.2
    )
    FetchContent_MakeAvailable(json)
endif()

# ============================================================================
# New framework (translation branch, docs/manual/markdown/reference/ARCHITECTURE.md). ROOT-free core.
# ============================================================================

# Validation data (optional; D-073: no machine-specific defaults). Empty = not available: the tests that need them are
# skipped (exit 77). Defaults from the environment variables SIMC_REFERENCE / SIMC_FORTRAN (tools/check_all.sh sets them).
set(SIMC_REFERENCE_DIR "$ENV{SIMC_REFERENCE}" CACHE PATH
    "Fortran reference data (runs/, functions/); empty = absent, the tests that need it are skipped")
set(SIMC_FORTRAN_DIR "$ENV{SIMC_FORTRAN}" CACHE PATH
    "Fortran SIMC source tree (read-only; its infiles/ are test inputs); empty = absent, those tests are skipped")
# STYLE.R0: with -DSIMC_STRICT_TEST_DATA=ON (tools/check_all.sh) missing data is a configuration error and no test may
# skip (cmake/SimcStrictTestData.cmake).
include(${CMAKE_SOURCE_DIR}/cmake/SimcStrictTestData.cmake)
simc_strict_require_dirs(SIMC_REFERENCE_DIR SIMC_FORTRAN_DIR)
# Empty = a non-existent placeholder for the test arguments (an empty CMake argument would vanish from the command line
# and shift the other arguments): the tests see a missing file and skip (77). Normal variables shadow the cache entries.
foreach(_v SIMC_REFERENCE_DIR SIMC_FORTRAN_DIR)
    if(NOT ${_v})
        set(${_v} "${CMAKE_BINARY_DIR}/not_configured_${_v}")
    endif()
endforeach()

add_library(simcfw STATIC
    src/core/SimcParameters.cpp
    src/core/RunSetup.cpp
    src/core/SpectrometerId.cpp
    src/core/DataPath.cpp          # default data directory (P15.4, D-069)
    src/input/InpReader.cpp
    src/input/EffectiveValues.cpp
    src/output/NtupleLayout.cpp
    src/output/HcanaNames.cpp      # OUT.1: hcana/Podd names of the hs*/ss* columns, output metadata
    src/output/SummaryJson.cpp
    src/core/Version.cpp           # OUT.1: git describe + UPSTREAM_SIMC commit (generated header)
)
target_include_directories(simcfw PUBLIC $<BUILD_INTERFACE:${CMAKE_SOURCE_DIR}/include> $<INSTALL_INTERFACE:include>)
# OUT.1: the version header, regenerated at every build (rewritten only when git describe / UPSTREAM_SIMC change)
set(SIMC_VERSION_HEADER ${CMAKE_BINARY_DIR}/generated/simc_git_version.h)
execute_process(COMMAND ${CMAKE_COMMAND} -DSRC_DIR=${CMAKE_SOURCE_DIR} -DOUT_FILE=${SIMC_VERSION_HEADER}
                        -DFALLBACK=${PROJECT_VERSION} -P ${CMAKE_SOURCE_DIR}/cmake/SimcGitVersion.cmake)
add_custom_target(simc_version_header
    COMMAND ${CMAKE_COMMAND} -DSRC_DIR=${CMAKE_SOURCE_DIR} -DOUT_FILE=${SIMC_VERSION_HEADER}
            -DFALLBACK=${PROJECT_VERSION} -P ${CMAKE_SOURCE_DIR}/cmake/SimcGitVersion.cmake
    BYPRODUCTS ${SIMC_VERSION_HEADER}
    COMMENT "SIMC++ version header (git describe)")
add_dependencies(simcfw simc_version_header)
target_include_directories(simcfw PRIVATE ${CMAKE_BINARY_DIR}/generated)
target_link_libraries(simcfw PUBLIC nlohmann_json::nlohmann_json)
target_compile_options(simcfw PRIVATE -Wall -Wextra -pedantic)
# DataPath.cpp: the data directory of an in-tree build (step 4 of include/simc/core/DataPath.h)
set_source_files_properties(src/core/DataPath.cpp PROPERTIES
    COMPILE_DEFINITIONS "SIMC_SOURCE_DATA_ROOT=\"${CMAKE_SOURCE_DIR}/data\"")

add_executable(inp2json tools/inp2json.cpp)
target_link_libraries(inp2json PRIVATE simcfw)
set_target_properties(inp2json PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)

add_executable(hist2json tools/hist2json.cpp)
target_link_libraries(hist2json PRIVATE simcfw)
set_target_properties(hist2json PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)

# ROOT-based output sinks. OBJECT library so that the SIMC_REGISTER static
# registrations are always linked in (see core/Registry.h).
add_library(simcfw_root OBJECT
    src/output/RootTreeSink.cpp
    src/output/RunSummarySink.cpp
    src/output/GenHistSink.cpp
)
target_link_libraries(simcfw_root PUBLIC simcfw ROOT::Core ROOT::RIO ROOT::Tree ROOT::Hist)
target_compile_options(simcfw_root PRIVATE -Wall -Wextra -pedantic)

# Physics-model plug-ins (ROOT-free). OBJECT library so the SIMC_REGISTER registrations are linked. Consumers must also
# link simcfw_material and simcfw_random (OBJECT/STATIC dependencies of the nuclear spectral functions, P8.1).
add_library(simcfw_physics OBJECT
    src/physics/proton/ProtonCrossSections.cpp
    src/physics/proton/ProtonModels.cpp
    src/physics/nuclear/SpectralFunctionTables.cpp   # sf_lookup.f, complete_main SF weight (P8.1)
    src/physics/nuclear/SpectralFunctions.cpp        # ISpectralFunction "theory", "benhar" (P8.1)
    src/physics/nuclear/NuclearElastic.cpp           # nuclear_elastic.f (upstream 4df7351), "nuc_elastic" model (U.1)
)
target_link_libraries(simcfw_physics PUBLIC simcfw simcfw_material)
target_compile_options(simcfw_physics PRIVATE -Wall -Wextra -pedantic)

# IRandom implementations and gauss1 (src/core/random; P3.1, own target since P2.2). STATIC: Mt64Random.cpp has a
# SIMC_REGISTER(IRandom, "mt64") that is only linked when its object file is pulled in (SimcRun references
# Mt64Random directly for this reason, P7.2).
add_library(simcfw_random STATIC
    src/core/random/Gauss1.cpp
    src/core/random/Mt64Random.cpp
    src/core/random/RanluxRandom.cpp                 # IRandom "ranlux": the Fortran RANLUX/grnd stream (P13.2)
    src/core/random/ScriptedRandom.cpp
)
target_link_libraries(simcfw_random PUBLIC simcfw)
target_compile_options(simcfw_random PRIVATE -Wall -Wextra -pedantic)

# Phase 2/3 modules: each has its own CMakeLists so parallel tasks don't edit this file (director, P2).
#   src/setup    : RunSetup from init.f / calculate_central (target simcfw_setup)
#   src/optics   : shared COSY transport engine (target simcfw_optics)
#   src/material : enerloss_new, musc, musc_ext, target_musc, gauss1, trip_thru_target (target simcfw_material)
add_subdirectory(src/material)
add_subdirectory(src/setup)
add_subdirectory(src/optics)      # shared COSY engine: transp, project, rotate_*axis, locforunt (P6.1)
add_subdirectory(src/spectrometers/hms)   # ISpectrometer "hms" (P6.2)
add_subdirectory(src/spectrometers/shms)  # ISpectrometer "shms" (P6.3)
add_subdirectory(src/spectrometers/sos)   # ISpectrometer "sos" (P14.1)
add_subdirectory(src/spectrometers/hrs)   # ISpectrometer "hrsr", "hrsl" (P14.2)
add_subdirectory(src/spectrometers/calo)  # ISpectrometer "calo" + pi0 two-photon component (P14.3)
add_subdirectory(src/physics/pion)        # pion cross-section models, transform_to_cm, pizero_decay (P9.1)
add_subdirectory(src/physics/kaon)        # kaon cross sections (peeK, Saghai/factorized, fint), "kaon" model (P10.1)
add_subdirectory(src/physics/delta)       # doing_delta: peedelta, "delta" model (P11.1)
add_subdirectory(src/physics/sidis)       # doing_semi: peepiX, CTEQ5, fDSS, F1F2IN21, "sidis" model (P12.1)
add_subdirectory(src/physics/rho)         # doing_rho: peerho ("rho" model), generate_rho, rho_decay (P13.1)
add_subdirectory(src/radiation)           # IRadiator "simc_rad": radc.f, brem.f, radc_init_ev (P5.1)
add_subdirectory(src/reactions)           # IBeam "standard", IReaction "hydrogen_elastic"/"phase_space": event.f (P4.1)
add_subdirectory(src/driver)              # simc.f: montecarlo (P7.1), main loop + normalisation (P7.2)

# Example plug-ins (docs/manual/markdown/reference/EXTENDING.md): built as OBJECT libraries and linked into simc++ so that they can be selected
# from the JSON pipeline. Each example adds its target to SIMC_EXAMPLE_PLUGINS.
option(SIMC_BUILD_EXAMPLES "Build the example plug-ins (examples/) into simc++" ON)
set(SIMC_EXAMPLE_PLUGINS "")
if(SIMC_BUILD_EXAMPLES)
    add_subdirectory(examples)
endif()

# The command line `simc++` (tools/simc_main.cpp): the full framework + the example plug-ins.
add_executable(simcpp ${CMAKE_SOURCE_DIR}/tools/simc_main.cpp)
target_link_libraries(simcpp PRIVATE ${SIMC_DRIVER_LIBS} ${SIMC_EXAMPLE_PLUGINS})
set_target_properties(simcpp PROPERTIES OUTPUT_NAME "simc++" RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)

add_subdirectory(tests/unit)
# P10.4 (D-044): the L1 and fortran_diff tests compare bitwise against Fortran references made on one toolchain
# (reference/TOOLCHAIN.txt). Their executables run through tests/toolchain_guard.sh, which on a failure prints the
# reference toolchain next to this machine's (TEST_LAUNCHER, CMake >= 3.29; older CMake: no hint).
set(CMAKE_TEST_LAUNCHER ${CMAKE_SOURCE_DIR}/tests/toolchain_guard.sh --fortran-ref ${SIMC_REFERENCE_DIR}/TOOLCHAIN.txt --)
add_subdirectory(tests/l1)
add_subdirectory(tests/fortran_diff)   # P7.5: documented differences with the Fortran (D-031/D-032)
unset(CMAKE_TEST_LAUNCHER)
add_subdirectory(tests/regression)     # C++ baselines: output_identity.sh prints the baseline toolchain itself
add_subdirectory(tests/user_manual)    # P15.D2: user-manual checks (parameter reference complete, Markdown links), label "docs"
add_subdirectory(tests/developer_manual)   # P15.D1: developer-manual checks (header coverage, verbatim snippets, links), label "docs"
add_subdirectory(docs/doxygen)             # P15.D3: Doxygen API reference: target `doc`, tests docs_doc_coverage / docs_doxygen (label "docs")
add_subdirectory(docs/common/latex)        # P15.D5/D6: PDF manuals from the committed LaTeX editions: target `pdf`, test docs_pdf_build (label "docs")
add_subdirectory(docs/physics)             # PHYS.1: physics notes per reaction: target `physics_pdf`, tests docs_physics_pdf_build/_copies (label "docs")

# ============================================================================
# Installation
# ============================================================================
# Programs, the public headers (core, stages, driver, io, plug-in classes; NOT the kernel/ headers, which are private
# to their modules), the data files (COSY maps, tables, example configurations), the documentation and the examples.
# The default data directory (include/simc/core/DataPath.h; P15.4, D-069): env SIMC_DATA_DIR, else for a program built
# with find_package(SIMC) the package's share/simc/data (cmake/SimcInstalledDataRoot.cpp, an interface source added by
# SIMCConfig.cmake), else for an installed program <exe>/../share/simc/data, else the source tree (in-tree builds).
# --data-dir and the "matrix_dir"/"data_dir" JSON keys of the stages still override it (docs/manual/markdown/reference/EXTENDING.md).
install(TARGETS simcpp inp2json hist2json simc_root_identity RUNTIME DESTINATION bin)

# P15.3: the CMake package SIMC (find_package(SIMC)). SIMC::simc is an INTERFACE target that links every library of a
# complete run (${SIMC_DRIVER_LIBS}); the OBJECT libraries are installed as object files (lib/simc/objects), so a
# consumer gets every SIMC_REGISTER registration (built-in reactions, spectrometers, sinks) without whole-archive flags.
# Its own plug-ins are linked into its own executable, which can call simc::driver::CommandLineMain (the simc++ command
# line, include/simc/driver/CommandLine.h); see examples/out_of_tree_plugin and docs/manual/markdown/reference/EXTENDING.md.
add_library(simc INTERFACE)
target_link_libraries(simc INTERFACE ${SIMC_DRIVER_LIBS})
# The objects of an OBJECT library are linked only into targets that link it DIRECTLY; through the INTERFACE target
# they are passed explicitly (INTERFACE_SOURCES), so the consumer's executable gets every registration.
foreach(_l ${SIMC_DRIVER_LIBS})
    get_target_property(_type ${_l} TYPE)
    if(_type STREQUAL "OBJECT_LIBRARY")
        target_sources(simc INTERFACE $<BUILD_INTERFACE:$<TARGET_OBJECTS:${_l}>>
                                      $<INSTALL_INTERFACE:$<TARGET_OBJECTS:SIMC::${_l}>>)
    endif()
endforeach()
add_library(SIMC::simc ALIAS simc)
install(TARGETS simc ${SIMC_DRIVER_LIBS} EXPORT SIMCTargets
        ARCHIVE DESTINATION lib/simc
        OBJECTS DESTINATION lib/simc/objects)
install(EXPORT SIMCTargets NAMESPACE SIMC:: DESTINATION lib/cmake/SIMC)
include(CMakePackageConfigHelpers)
configure_package_config_file(${CMAKE_SOURCE_DIR}/cmake/SIMCConfig.cmake.in ${CMAKE_BINARY_DIR}/SIMCConfig.cmake
                              INSTALL_DESTINATION lib/cmake/SIMC)
write_basic_package_version_file(${CMAKE_BINARY_DIR}/SIMCConfigVersion.cmake VERSION ${PROJECT_VERSION}
                                 COMPATIBILITY SameMajorVersion)
install(FILES ${CMAKE_BINARY_DIR}/SIMCConfig.cmake ${CMAKE_BINARY_DIR}/SIMCConfigVersion.cmake
        DESTINATION lib/cmake/SIMC)
install(DIRECTORY include/simc DESTINATION include
        FILES_MATCHING PATTERN "*.h"
        PATTERN "kernel" EXCLUDE)
install(DIRECTORY data/ DESTINATION share/simc/data)
install(FILES cmake/SimcInstalledDataRoot.cpp DESTINATION share/simc/cmake)
install(DIRECTORY docs/ DESTINATION share/simc/docs)
install(FILES README.md DESTINATION share/simc)
install(DIRECTORY examples/ DESTINATION share/simc/examples)

# STYLE.R0: in strict mode (tools/check_all.sh) exit 77 is a failure for every test registered above.
set(SIMC_STRICT_CLEARED_SKIPS 0 CACHE INTERNAL "")
simc_strict_no_skips(${CMAKE_SOURCE_DIR})
if(SIMC_STRICT_TEST_DATA)
    message(STATUS "SIMC_STRICT_TEST_DATA=ON: ${SIMC_STRICT_CLEARED_SKIPS} tests may no longer skip (exit 77 = failure)")
endif()
