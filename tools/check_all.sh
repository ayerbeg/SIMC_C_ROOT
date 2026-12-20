#!/usr/bin/env bash
# check_all.sh - Clean build of everything in SIMC++_Claude plus the full test suite, logged.
#
# Usage: tools/check_all.sh [--label NAME] [--commit REV]
#   --commit REV  build a clean detached worktree of REV instead of the working tree
#                 (use this while other agents have uncommitted work in the repo)
#
# Builds from scratch (fresh build dirs):
#   1. the main CMake project (library, tools, unit + L1 tests)  -> ctest
#   2. the comparison tool in validation/ (own CMake project)     -> ctest
# Writes simc_runs/<timestamp>_check[_label]/ {summary.md, git.txt, build.log, tests.log,
# val_build.log, val_tests.log} and appends one line to simc_runs/index.tsv
# (columns: run_id overall build run tests seconds config; run = n/a, config = check_all@<commit>).
# summary.md and git.txt also record the toolchain (glibc + libm md5, gcc, gfortran, the compiler that built simc++;
# tools/toolchain_fingerprint.sh), because the bitwise references are tied to it (D-044).
# Exit code: 0 only if both builds and both test suites pass.
# Paths (D-073: nothing machine-specific in the repository): ROOT from $ROOTSYS (required); the optional validation data from
# the environment variables SIMC_REFERENCE (Fortran reference data), SIMC_FORTRAN (Fortran SIMC tree, infiles/) and
# SIMC_BASELINES (C++ regression baselines). Variables not set in the environment are read from the untracked file
# <SIMC++_Project>/check_all.env (shell syntax, e.g. SIMC_REFERENCE=/data/simc_reference), if it exists.
# STYLE.R0: missing data is an ERROR here, never a skip. Both projects are configured with -DSIMC_STRICT_TEST_DATA=ON
# (cmake/SimcStrictTestData.cmake): a missing SIMC_REFERENCE / SIMC_FORTRAN / SIMC_BASELINES stops the configuration,
# exit 77 of any test counts as a failure, and the run is FAIL if ctest still reports a skipped / not-run test (the
# summary gives the count). Ordinary ctest runs outside this script keep skipping, with the reason in the test output.

set -uo pipefail
PROJECT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
SRC_DIR="$PROJECT_DIR/SIMC++_Claude"
RUNS_DIR="$PROJECT_DIR/simc_runs"
ENVFILE="$PROJECT_DIR/check_all.env"
if [[ -f $ENVFILE ]]; then
  _r=${SIMC_REFERENCE-} _f=${SIMC_FORTRAN-} _b=${SIMC_BASELINES-} _rs=${ROOTSYS-}
  # shellcheck disable=SC1090
  source "$ENVFILE"
  SIMC_REFERENCE=${_r:-${SIMC_REFERENCE-}}; SIMC_FORTRAN=${_f:-${SIMC_FORTRAN-}}
  SIMC_BASELINES=${_b:-${SIMC_BASELINES-}}; ROOTSYS=${_rs:-${ROOTSYS-}}
fi
ROOT_DIR="${ROOTSYS:-$(root-config --prefix 2>/dev/null)}"
[[ -n $ROOT_DIR ]] || { echo "check_all.sh: set ROOTSYS (ROOT 6.40 install)"; exit 2; }
export ROOTSYS="$ROOT_DIR"
export LD_LIBRARY_PATH="$ROOT_DIR/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
LABEL=""; REV=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    --label) LABEL="$2"; shift ;;
    --commit) REV="$2"; shift ;;
    -h|--help) sed -n '2,25p' "$0"; exit 0 ;;
  esac; shift
done

mkdir -p "$RUNS_DIR"
exec 9>"$RUNS_DIR/.lock"; flock 9          # same lock as run_simc.sh

WT=""
if [[ -n "$REV" ]]; then
  WT="$(mktemp -d "${TMPDIR:-/tmp}/simc_check_wt.XXXXXX")"
  git -C "$SRC_DIR" worktree add -q --detach "$WT" "$REV" || { echo "bad --commit $REV"; exit 2; }
  SRC_DIR="$WT"
fi
COMMIT="$(git -C "$SRC_DIR" rev-parse --short HEAD)"
DIRTY="$(git -C "$SRC_DIR" status --porcelain | wc -l)"
RUN_ID="$(date +%Y%m%d_%H%M%S)_check${LABEL:+_$LABEL}"
OUT="$RUNS_DIR/$RUN_ID"; mkdir -p "$OUT"
BUILD="$OUT/build"; VBUILD="$OUT/val_build"
T0=$(date +%s)
FPRINT="$(dirname "${BASH_SOURCE[0]}")/toolchain_fingerprint.sh"
TOOLCHAIN="$("$FPRINT")"
REFTC="$(grep -m1 -E '^glibc/libm:' "${SIMC_REFERENCE:-/nonexistent}/TOOLCHAIN.txt" 2>/dev/null | sed -E 's/^glibc\/libm: *//;s/ +\(.*$//')"
{ echo "commit $COMMIT (branch $(git -C "$SRC_DIR" branch --show-current)), uncommitted files: $DIRTY";
  echo "toolchain: $TOOLCHAIN";
  echo "validation data: SIMC_REFERENCE=${SIMC_REFERENCE:-<none>} SIMC_FORTRAN=${SIMC_FORTRAN:-<none>} SIMC_BASELINES=${SIMC_BASELINES:-<none>}";
  git -C "$SRC_DIR" status --short; } > "$OUT/git.txt"

jobs=$(nproc)
REFS=(-DSIMC_REFERENCE_DIR="${SIMC_REFERENCE-}" -DSIMC_FORTRAN_DIR="${SIMC_FORTRAN-}" -DSIMC_BASELINE_DIR="${SIMC_BASELINES-}")
REFS+=(-DSIMC_STRICT_TEST_DATA=ON)
( cmake -S "$SRC_DIR" -B "$BUILD" -DCMAKE_PREFIX_PATH="$ROOT_DIR" -DCMAKE_BUILD_TYPE=Release "${REFS[@]}" &&
  cmake --build "$BUILD" -j"$jobs" ) > "$OUT/build.log" 2>&1; B=$?
T=skipped; if [[ $B -eq 0 ]]; then (cd "$BUILD" && ctest --output-on-failure) > "$OUT/tests.log" 2>&1; T=$?; fi
( cmake -S "$SRC_DIR/validation" -B "$VBUILD" -DCMAKE_PREFIX_PATH="$ROOT_DIR" -DCMAKE_BUILD_TYPE=Release "${REFS[@]}" &&
  cmake --build "$VBUILD" -j"$jobs" ) > "$OUT/val_build.log" 2>&1; VB=$?
VT=skipped; if [[ $VB -eq 0 ]]; then (cd "$VBUILD" && ctest --output-on-failure) > "$OUT/val_tests.log" 2>&1; VT=$?; fi
SECS=$(( $(date +%s) - T0 ))
BUILT_BY="$("$FPRINT" --binary "$BUILD/bin/simc++" --field built_by)"

ok() { [[ "$1" == 0 ]]; }
# tests listed by ctest under "The following tests did not run:" (Skipped / Not Run / Disabled)
nskip() {
  [[ -f "$1" ]] || { echo 0; return; }
  awk '/^The following tests did not run:/{f=1;next} f&&/^\t/{n++;next} {f=0} END{print n+0}' "$1"
}
SK=$(nskip "$OUT/tests.log"); VSK=$(nskip "$OUT/val_tests.log")
if ok $B && ok $T && ok $VB && ok $VT && [[ $SK -eq 0 && $VSK -eq 0 ]]; then OVERALL=OK; else OVERALL=FAIL; fi
tline() { [[ -f "$1" ]] && grep -E "tests passed" "$1" | tail -1 || echo "not run"; }
WARN=$(grep -c "warning:" "$OUT/build.log" 2>/dev/null)
cat > "$OUT/summary.md" <<EOF
# check_all $RUN_ID : $OVERALL
- commit: $COMMIT (uncommitted files: $DIRTY)
- toolchain: $TOOLCHAIN; simc++ built by GCC ${BUILT_BY:-?} (Fortran references: ${REFTC:-no reference/TOOLCHAIN.txt})
- main build: exit $B, compiler warnings: $WARN
- main tests: $(tline "$OUT/tests.log"); skipped/not run: $SK
- validation build: exit $VB
- validation tests: $(tline "$OUT/val_tests.log"); skipped/not run: $VSK
- time: ${SECS}s
EOF
# keep the logs, drop the build trees (they are large)
rm -rf "$BUILD" "$VBUILD"
if [[ -n "$WT" ]]; then git -C "$PROJECT_DIR/SIMC++_Claude" worktree remove --force "$WT"; git -C "$PROJECT_DIR/SIMC++_Claude" worktree prune; fi
[[ -f "$RUNS_DIR/index.tsv" ]] || printf "run_id\toverall\tbuild\trun\ttests\tseconds\tconfig\n" > "$RUNS_DIR/index.tsv"
printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$RUN_ID" "$OVERALL" "$B/$VB" "n/a" "$T/$VT" "$SECS" "check_all@$COMMIT" >> "$RUNS_DIR/index.tsv"
ln -sfn "$RUN_ID" "$RUNS_DIR/latest"
cat "$OUT/summary.md"
[[ $OVERALL == OK ]]
