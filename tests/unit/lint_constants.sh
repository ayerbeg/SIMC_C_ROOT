#!/usr/bin/env bash
# tests/unit/lint_constants.sh - one source per constant (STYLE.R0/R1, audit STYLE0 sections 2.1/2.2).
#
# The constants of constants.inc live in include/simc/core/SimcConstants.h (simc::constants); the Fortran literals
# that DIFFER from them (3.14159, 3.1415928, the GeV masses of brem.f, ...) live, named and with their Fortran
# file:line, in include/simc/core/FortranLiterals.h (simc::fortran_literals). Elsewhere in src/ include/ tools/
# (C++ code, // comments ignored) this lint rejects
#   A. a local const/constexpr variable named like a SimcConstants constant (pi, twopi, degrad, Mp, Me, Mn, Mpi, Mk,
#      hbarc, alpha, euler, ..., optionally with a k prefix, any case) whose initialiser starts with a number,
#      e.g. "constexpr double kPi = 3.14159...", "const double twopi = 2. * pi";
#   B. a numeric literal of pi (3.14159...), 180/pi (57.29...), a constants.inc mass / hbarc / alpha / euler in MeV
#      or GeV (938.27, .93827, 939.56, 139.57, 134.97, 493.67, 1875.61, 931.49, 197.32, 137.03, .51099, .00051099,
#      0.5772156...).
# Exceptions: the two homes above, and the lines listed in tests/unit/lint_constants_allow.txt
# ("<path>: <fixed substring of the code line>", one per line, # comments), which must say why.
# Usage: lint_constants.sh SOURCE_DIR
set -uo pipefail
cd "$1" || exit 2
ALLOW=tests/unit/lint_constants_allow.txt
HOMES='^(include/simc/core/SimcConstants\.h|include/simc/core/FortranLiterals\.h):'
NAMES='(k_?)?(pi|twopi|two_pi|degrad|raddeg|me|mp|mn|mpi|mpi0|mmu|mk|mrho|md|mlambda|msigma0|msigma_minus|mdelta|amu|hbarc|alpha|alpi|euler|eul|delta_width)'
RE_A="\\b(constexpr|const)\\b[^=;(]*\\b${NAMES}[[:space:]]*=[[:space:]]*[-+(]*[0-9.]"
RE_B='(^|[^0-9.])(3\.14159|57\.29|938\.27|0?\.93827|939\.56|0?\.93956|139\.57|0?\.13957|134\.97|0?\.13497|493\.67|0?\.49367|1875\.61|931\.49|197\.32|137\.03|0?\.51099|0?\.00051099|0?\.5772156)'
allowed() {   # $1 = path, $2 = code
  [[ -f $ALLOW ]] || return 1
  local p s
  while IFS= read -r a; do
    [[ -z $a || $a == \#* ]] && continue
    p="${a%%: *}"; s="${a#*: }"
    [[ $1 == "$p" && $2 == *"$s"* ]] && return 0
  done < "$ALLOW"
  return 1
}
bad=0
while IFS= read -r l; do
  [[ $l =~ $HOMES ]] && continue
  path="${l%%:*}"; rest="${l#*:}"; code="${rest#*:}"; code="${code%%//*}"
  # Doxygen/comment continuation lines (" * ...", "/// ...")
  [[ $code =~ ^[[:space:]]*(\*|/\*) ]] && continue
  hit=""
  shopt -s nocasematch
  [[ $code =~ $RE_A ]] && hit="A (local copy of a SimcConstants constant)"
  shopt -u nocasematch
  [[ -z $hit && $code =~ $RE_B ]] && hit="B (literal of a SimcConstants/Fortran constant)"
  [[ -z $hit ]] && continue
  allowed "$path" "$code" && continue
  echo "$l"; echo "    -> rule $hit"; bad=$((bad + 1))
done < <(grep -rnE --include='*.cpp' --include='*.h' --include='*.hpp' -i \
           "(constexpr|const)|3\.14159|57\.29|938\.27|\.93827|939\.56|\.93956|139\.57|\.13957|134\.97|\.13497|493\.67|\.49367|1875\.61|931\.49|197\.32|137\.03|\.51099|\.00051099|\.5772156" \
           src include tools 2>/dev/null)
# stale allow-list entries (the line is gone or changed) are errors too: the list must stay minimal
if [[ -f $ALLOW ]]; then
  while IFS= read -r a; do
    [[ -z $a || $a == \#* ]] && continue
    p="${a%%: *}"; s="${a#*: }"
    if ! grep -qF -- "$s" "$p" 2>/dev/null; then echo "$ALLOW: stale entry: $a"; bad=$((bad + 1)); fi
  done < "$ALLOW"
fi
if [[ $bad -gt 0 ]]; then
  echo "$bad problem(s): use simc::constants (SimcConstants.h) or a named simc::fortran_literals entry (FortranLiterals.h),"
  echo "or list the line in $ALLOW with the reason."
  exit 1
fi
n=$(grep -cvE '^[[:space:]]*(#|$)' "$ALLOW" 2>/dev/null || true)
echo "no local constant copies in src/ include/ tools/ (allow-list entries: ${n:-0})"
