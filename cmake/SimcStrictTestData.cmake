# SimcStrictTestData.cmake — STYLE.R0: "missing test data is an error" mode (option SIMC_STRICT_TEST_DATA).
#
# Ordinary builds (option OFF, the default): a test whose input, Fortran reference or C++ baseline is missing exits 77
# and CTest reports it as SKIPPED; every such test prints the reason ("SKIP: ... not found") in its output.
#
# Project check (tools/check_all.sh configures with -DSIMC_STRICT_TEST_DATA=ON): a skip would let a refactor "pass"
# with the compat/default identity tests not run (STYLE.0 audit 8.3). In this mode
#   1. simc_strict_require_dirs(<VAR>...) stops the configuration if one of the data directories is missing;
#   2. simc_strict_no_skips(<dir>) removes the SKIP_RETURN_CODE of every test registered in <dir> and its
#      subdirectories (property unset), so exit 77 becomes an ordinary failure (the SKIP reason is shown by
#      ctest --output-on-failure).
# tools/check_all.sh additionally fails the run if ctest reports any skipped or not-run test.

option(SIMC_STRICT_TEST_DATA
       "Missing test data (reference, Fortran inputs, baselines) is an error, not a skip (tools/check_all.sh)" OFF)

# simc_strict_require_dirs(VAR1 [VAR2 ...]): in strict mode, every ${VARi} must name an existing path.
function(simc_strict_require_dirs)
    if(NOT SIMC_STRICT_TEST_DATA)
        return()
    endif()
    foreach(_v ${ARGN})
        if(NOT ${_v} OR NOT EXISTS "${${_v}}")
            message(FATAL_ERROR "SIMC_STRICT_TEST_DATA=ON: ${_v} = '${${_v}}' does not exist "
                                "(set SIMC_REFERENCE / SIMC_FORTRAN / SIMC_BASELINES, e.g. in check_all.env)")
        endif()
    endforeach()
endfunction()

# simc_strict_require_files(FILE1 [FILE2 ...]): in strict mode, every FILEi must exist (used where a test is
# registered only when its input exists, e.g. validation/CMakeLists.txt).
function(simc_strict_require_files)
    if(NOT SIMC_STRICT_TEST_DATA)
        return()
    endif()
    foreach(_f ${ARGN})
        if(NOT EXISTS "${_f}")
            message(FATAL_ERROR "SIMC_STRICT_TEST_DATA=ON: test input ${_f} does not exist")
        endif()
    endforeach()
endfunction()

# simc_strict_no_skips(DIR): in strict mode, clear SKIP_RETURN_CODE on all tests of DIR and its subdirectories.
# Call it once, at the end of the top-level CMakeLists.txt (after every add_subdirectory). Needs CMake >= 3.28
# (get_test_property ... DIRECTORY).
function(simc_strict_no_skips dir)
    if(NOT SIMC_STRICT_TEST_DATA)
        return()
    endif()
    if(CMAKE_VERSION VERSION_LESS 3.28)
        message(FATAL_ERROR "SIMC_STRICT_TEST_DATA=ON needs CMake >= 3.28 (have ${CMAKE_VERSION})")
    endif()
    get_directory_property(_tests DIRECTORY ${dir} TESTS)
    foreach(_t ${_tests})
        get_test_property(${_t} SKIP_RETURN_CODE DIRECTORY ${dir} _code)
        if(_code)
            # unset, not "": an empty SKIP_RETURN_CODE is read by ctest as 0, so every PASSING test would be "Skipped"
            set_property(TEST ${_t} DIRECTORY ${dir} PROPERTY SKIP_RETURN_CODE)
            math(EXPR _n "${SIMC_STRICT_CLEARED_SKIPS} + 1")
            set(SIMC_STRICT_CLEARED_SKIPS ${_n} CACHE INTERNAL "")
        endif()
    endforeach()
    get_directory_property(_subs DIRECTORY ${dir} SUBDIRECTORIES)
    foreach(_s ${_subs})
        simc_strict_no_skips(${_s})
    endforeach()
endfunction()
