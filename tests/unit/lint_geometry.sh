#!/usr/bin/env bash
# tests/unit/lint_geometry.sh - one source for the spectrometer geometry and the detector radiation lengths (STYLE.R2,
# audit STYLE0 sections 2.3/2.4).
#
# Homes: include/simc/spectrometers/<arm>/<Arm>Geometry.h (apertures, collimators, drift / transp lengths, aperture-plane
# rotations) and include/simc/material/DetectorMaterials.h (hut and collimator radiation lengths, collimator alloy).
# Elsewhere in src/ include/ tools/ (C++ code; // comments and string literals ignored) this lint rejects
#   A. a const/constexpr variable whose name contains "radlen" or "radl" initialised with a number
#      (e.g. "constexpr double hair_radlen = 30420.;"): use the material::x0 entry;
#   B. a re-typed distinctive geometry / material number of those headers (z_off 40.17, z_entr 25.189, the transp
#      lengths 125.233 ... 526.053, 36.406263, the collimator octagons, X0 30420 / 16700 / 0.41753 / 0.42084, ...).
# No allow-list: a new legitimate use belongs in one of the homes.
# Usage: lint_geometry.sh SOURCE_DIR
set -uo pipefail
cd "$1" || exit 2
HOMES='^(include/simc/spectrometers/(hms/HmsGeometry|shms/ShmsGeometry|sos/SosGeometry|hrs/HrsGeometry)\.h|include/simc/material/DetectorMaterials\.h):'
RE_A='\b(constexpr|const)\b[^=;(]*\b[A-Za-z0-9_]*radle?n?[A-Za-z0-9_]*[[:space:]]*=[[:space:]]*[-+(]*[0-9.]'
# HMS: 40.17 126.2 125.233 62.617 143.90 71.95 526.053 64.77 297.18 115.57 4.575 11.646 4.759 12.114 34.29 12.07 27.94
# SHMS: 25.189 118.39 17.61 58.39 28.35 93.65 79.35 36.406263 30.10 39.47 60.68 307.95 11.75 11.74 10.25 11.71 8.65 12.85
# SOS: 126.3 169.52 80.80 77.06 43.82 44.34 7.201 4.696 7.567 4.935 163.84 41.32 30.52 53.05 65.07 51.73 66.38 51.52 55.85
# HRS: 3.145 6.090 6.485 3.340 3.335; materials: 30420 16700 0.41753 0.42084 171.56797 69.45 754560 28.53 1202.5 11700
NUM='(40\.17|126\.2|125\.233|62\.617|143\.90?|71\.95|526\.053|64\.77|297\.18|115\.57|4\.575|11\.646|4\.759|12\.114|34\.29|25\.189|118\.39|17\.61|58\.39|28\.35|93\.65|79\.35|36\.406263|39\.47|60\.68|307\.95|11\.74|10\.25|12\.85|126\.3|169\.52|80\.80?|77\.06|43\.82|44\.34|7\.201|4\.696|7\.567|4\.935|163\.84|41\.32|30\.52|53\.05|65\.07|51\.73|66\.38|51\.52|55\.85|3\.145|6\.090|6\.485|3\.340|3\.335|30420|16700|0?\.41753|0?\.42084|171\.56797|69\.45|754560|28\.53|1202\.5|11700)'
RE_B="(^|[^0-9.A-Za-z_])${NUM}(e0|d0|\.0*)?([^0-9]|$)"
bad=0
while IFS= read -r l; do
  [[ $l =~ $HOMES ]] && continue
  path="${l%%:*}"; rest="${l#*:}"; code="${rest#*:}"; code="${code%%//*}"
  [[ $code =~ ^[[:space:]]*(\*|/\*) ]] && continue
  code="$(sed -E 's/"([^"\\]|\\.)*"//g' <<< "$code")"   # string literals (layer descriptions, origins)
  hit=""
  [[ $code =~ $RE_A ]] && hit="A (radiation length typed outside DetectorMaterials.h)"
  [[ -z $hit && $code =~ $RE_B ]] && hit="B (geometry/material number typed outside its home: ${BASH_REMATCH[2]})"
  [[ -z $hit ]] && continue
  echo "$l"; echo "    -> rule $hit"; bad=$((bad + 1))
done < <(grep -rnE --include='*.cpp' --include='*.h' --include='*.hpp' "radl|${NUM}" src include tools 2>/dev/null)
if [[ $bad -gt 0 ]]; then
  echo "$bad problem(s): use the <Arm>Geometry.h / material::x0 (DetectorMaterials.h) names"
  exit 1
fi
echo "no re-typed spectrometer geometry or radiation length in src/ include/ tools/"
