// src/core/Version.cpp — see include/simc/core/Version.h. The strings come from the header generated at build time by
// cmake/SimcGitVersion.cmake (target simc_version_header), task OUT.1.
#include "simc/core/Version.h"

#include "simc_git_version.h"

namespace simc {

const char* SimcVersion() { return SIMC_GIT_DESCRIBE; }
const char* UpstreamFortranCommit() { return SIMC_UPSTREAM_FORTRAN_COMMIT; }

}  // namespace simc
