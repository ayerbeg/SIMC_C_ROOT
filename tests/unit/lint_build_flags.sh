#!/usr/bin/env bash
# tests/unit/lint_build_flags.sh - no value-changing floating-point flags in the build (STYLE.R0, audit STYLE0 7.3).
# The bitwise identity tests (Fortran compat and default mode) assume IEEE double arithmetic exactly as written:
# no FMA contraction, no fast-math reassociation, no -march (which would enable FMA/AVX code paths). This lint fails
# if a CMake file of the project contains -march, -mtune=native, -ffast-math, -Ofast, -funsafe-math-optimizations,
# -ffp-contract=fast or -ffp-contract=on, and requires the explicit -ffp-contract=off in the top-level CMakeLists.txt.
# Usage: lint_build_flags.sh SOURCE_DIR
set -uo pipefail
cd "$1" || exit 2
RE='-march|-mtune=native|-ffast-math|-Ofast|-funsafe-math-optimizations|-ffp-contract=(fast|on)|-mfma'
files=$(find . -path ./build -prune -o -path './build-*' -prune -o -path ./out -prune -o \
             \( -name CMakeLists.txt -o -name '*.cmake' -o -name '*.cmake.in' \) -print | sort)
bad=0
for f in $files; do
  [[ $f == ./tests/unit/lint_build_flags.sh ]] && continue
  while IFS= read -r l; do
    code="${l#*:}"; code="${code%%#*}"
    if [[ $code =~ $RE ]]; then echo "$f:$l"; bad=$((bad + 1)); fi
  done < <(grep -nE -- "$RE" "$f")
done
if ! grep -qE '^[^#]*-ffp-contract=off' CMakeLists.txt; then
  echo "CMakeLists.txt: the explicit -ffp-contract=off is missing"; bad=$((bad + 1))
fi
if [[ $bad -gt 0 ]]; then echo "value-changing floating-point build flags found (see the header of this script)"; exit 1; fi
echo "build flags: no -march/-ffast-math/-Ofast/-ffp-contract=fast; -ffp-contract=off set"
