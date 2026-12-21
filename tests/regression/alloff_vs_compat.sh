#!/usr/bin/env bash
# tests/regression/alloff_vs_compat.sh - task RT2.C1: the default mode with every "corrections" switch off reproduces
# the --fortran-compat physics with the same generator (mt64) and seed.
#
# Usage: alloff_vs_compat.sh SIMCPP ROOT_IDENTITY INPUT SEED NGEN WORK_DIR [SETTINGS]
# Runs   SIMCPP INPUT --seed SEED --ngen NGEN --quiet  (a) --settings <all corrections false>  (b) --fortran-compat
# and requires: the h10 tree and every histogram of the .root identical (ROOT_IDENTITY), .gen identical, and the .hist /
# .geni identical except the time stamps and the lines of the default-mode REPORT-TEXT fixes, which no switch covers:
#   .hist: deForest_flag / use_first_cer / use_expon printed as integers (D-018 L format)
#   .geni: SOS/HRS slit line order (D-060, D-061 F8), SHMS "DC1, DC2" label and Q3 counter (D-011), the collimator-stops
#          line (D-037 F2), the HRS Successes line (D-061 F8)
# This is the completeness check of the ablation of RT2.C1 for the HEEP inputs: no other default-mode correction
# changes an event or a number of these runs.
# STYLE.R3: with SETTINGS (a --settings file with EVERY key of CompatPolicy false, written by test_compat_policy
# alloff-json) the report-text fixes are switched off too, and the .hist / .geni must be identical apart from the time
# stamps: the default mode with every correction off is the compat mode (every compat branch reads the policy).
# Exit 0 pass, 1 fail, 2 simc++ failed, 77 input missing.
set -uo pipefail
if [[ $# -lt 6 ]]; then sed -n '2,15p' "$0"; exit 2; fi
SIMCPP=$1; ROOTID=$2; INPUT=$3; SEED=$4; NGEN=$5; WORK=$6; SETTINGS=${7-}
[[ -f $INPUT ]] || { echo "SKIP: input $INPUT missing"; exit 77; }
rm -rf "$WORK"; mkdir -p "$WORK/alloff" "$WORK/compat"
S="$WORK/alloff.json"
if [[ -n $SETTINGS ]]; then
  [[ -f $SETTINGS ]] || { echo "settings file $SETTINGS missing"; exit 2; }
  cp "$SETTINGS" "$S"
else
  echo '{"corrections": {"hms_cherenkov_gas": false, "pass_cuts_hadron_delta": false, "ytar_truth_sign_from_arm": false}}' > "$S"
fi
common=(--seed "$SEED" --ngen "$NGEN" --run-name r --quiet)
"$SIMCPP" "$INPUT" "${common[@]}" -o "$WORK/alloff" --settings "$S" > "$WORK/alloff.log" 2>&1 || { tail "$WORK/alloff.log"; exit 2; }
"$SIMCPP" "$INPUT" "${common[@]}" -o "$WORK/compat" --fortran-compat > "$WORK/compat.log" 2>&1 || { tail "$WORK/compat.log"; exit 2; }
st=0
if "$ROOTID" "$WORK/alloff/r.root" "$WORK/compat/r.root" > "$WORK/root.txt" 2>&1; then echo "identical  r.root"; else
  echo "DIFFERENT  r.root"; tail -5 "$WORK/root.txt"; st=1; fi
if diff "$WORK/alloff/r.gen" "$WORK/compat/r.gen" > /dev/null; then echo "identical  r.gen"; else echo "DIFFERENT  r.gen"; st=1; fi
textfix() {   # diff lines that are not report-text fixes (or time stamps)
  if [[ -n $SETTINGS ]]; then diff "$1" "$2" | grep -E '^[<>]' | grep -v -E '(BEGIN|END) Time:'; return; fi
  diff "$1" "$2" | grep -E '^[<>]' | grep -v -E '(BEGIN|END) Time:|deForest_flag|use_first_cer|use_expon|Slit hor/vert|DC1, DC2|Q3 .*(mid|in|out)|Collimator|Successes'
}
for f in hist geni; do
  extra=$(textfix "$WORK/alloff/r.$f" "$WORK/compat/r.$f")
  if [[ -z $extra ]]; then echo "identical  r.$f (apart from time stamps and report-text fixes: $(diff "$WORK/alloff/r.$f" "$WORK/compat/r.$f" | grep -c '^<') lines)"
  else echo "DIFFERENT  r.$f:"; echo "$extra" | head -20; st=1; fi
done
echo "ALLOFF == COMPAT: $([[ $st -eq 0 ]] && echo PASS || echo FAIL)"
exit $st
