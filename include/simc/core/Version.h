/**
 * @file
 * @ingroup core
 * @brief The SIMC++ version and the upstream Fortran SIMC commit it reproduces (task OUT.1, output metadata).
 *
 * Both strings are generated at build time by cmake/SimcGitVersion.cmake: the version is `git describe --tags --always
 * --dirty` of the source tree (e.g. "v2.1-fortran59ccdf6-3-gabc1234"; "v<project version>-nogit" outside git), the
 * Fortran commit the first seven characters of the "commit" line of UPSTREAM_SIMC.
 */
#ifndef SIMC_CORE_VERSION_H
#define SIMC_CORE_VERSION_H

namespace simc {

/** @addtogroup core
 *  @{ */

/// @return the SIMC++ version string (git describe of the source tree at build time).
const char* SimcVersion();

/// @return the upstream Fortran SIMC commit (JeffersonLab/simc_gfortran, 7 characters) that SIMC++ reproduces
///         (UPSTREAM_SIMC); "unknown" if that file was absent at build time.
const char* UpstreamFortranCommit();

/** @} */

}  // namespace simc

#endif  // SIMC_CORE_VERSION_H
