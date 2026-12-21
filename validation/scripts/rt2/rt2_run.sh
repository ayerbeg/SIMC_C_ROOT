#!/usr/bin/env bash
# rt2_run.sh - task RT2.C1: run SIMC++ on the 24 archived RT2 Fortran inputs (4 HEEP inputs x seeds 1001-1005 with
# ngen 2e5, and seed 0 with ngen 1e6) in one or several modes, all runs in one parallel pool.
#
# Usage: rt2_run.sh MODES OUTROOT SIMCPP [JOBS] [TAG_REGEX]
#   MODES    comma-separated list of:
#            compat      --fortran-compat + RANLUX (must reproduce the Fortran runs exactly)
#            compat_mt64 --fortran-compat with the default generator mt64 (all corrections off, default RNG)
#            default     the default mode (every correction on)
#            alloff      default mode, every "corrections" key false
#            only_<key>  default mode, only corrections.<key> true (hms_cherenkov_gas, pass_cuts_hadron_delta,
#                        ytar_truth_sign_from_arm)
#   OUTROOT  output root; the runs go to OUTROOT/<mode>/<tag>/ (tag = the reference folder rt2_<input>_s<seed>_n<ngen>)
#   SIMCPP   the simc++ binary;  JOBS parallel runs (default 6)
# Inputs: $SIMC_REFERENCE/runs/rt2_*/<tag>.inp, used as they are (random_seed line included).
# Each run folder gets cmd.txt, run.log, time.txt (/usr/bin/time -v) and exit.txt; OUTROOT/<mode>.log one line per run.
set -uo pipefail
MODES=$1; OUTROOT=$2; SIMCPP=$3; JOBS=${4:-6}; RE=${5:-.}
REF=${SIMC_REFERENCE:?set SIMC_REFERENCE}/runs
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
KEYS=(hms_cherenkov_gas pass_cuts_hadron_delta ytar_truth_sign_from_arm)
LIST="$OUTROOT/runlist_$$.txt"; : > "$LIST"
for MODE in ${MODES//,/ }; do
  mkdir -p "$OUTROOT/$MODE"
  case "$MODE" in
    compat|compat_mt64|default) ;;
    alloff|only_*)
      on=""; [[ $MODE == only_* ]] && on=${MODE#only_}
      if [[ -n $on && ! " ${KEYS[*]} " =~ " $on " ]]; then echo "unknown correction $on"; exit 2; fi
      { printf '{"corrections": {'; sep=""
        for k in "${KEYS[@]}"; do v=false; [[ $k == "$on" ]] && v=true; printf '%s"%s": %s' "$sep" "$k" "$v"; sep=", "; done
        printf '}}\n'; } > "$OUTROOT/$MODE/corrections.json" ;;
    *) echo "unknown MODE $MODE"; exit 2 ;;
  esac
  # largest runs first (1e6, then the 5750 HMS+SOS inputs)
  ls -d "$REF"/rt2_* | grep -E "$RE" | awk -v m="$MODE" '{n=($0~/n1000000/)?0:1; r=($0~/5750/)?0:1; print n r, m, $0}' >> "$LIST"
done
sort -k1,1 -s "$LIST" | cut -d' ' -f2- > "$LIST.sorted"
run_one() {
  local mode=$1 d=$2 tag; tag=$(basename "$d")
  local extra=()
  case "$mode" in
    compat) extra=(--fortran-compat --pipeline "$HERE/ranlux.json") ;;
    compat_mt64) extra=(--fortran-compat) ;;
    alloff|only_*) extra=(--settings "$OUTROOT/$mode/corrections.json") ;;
  esac
  local o="$OUTROOT/$mode/$tag"; mkdir -p "$o"
  echo "$SIMCPP $d/$tag.inp -o $o --quiet ${extra[*]}" > "$o/cmd.txt"
  /usr/bin/time -v -o "$o/time.txt" "$SIMCPP" "$d/$tag.inp" -o "$o" --quiet "${extra[@]}" > "$o/run.log" 2>&1
  echo $? > "$o/exit.txt"
  echo "$mode $tag exit $(cat "$o/exit.txt")" >> "$OUTROOT/$mode.log"
}
export -f run_one; export OUTROOT SIMCPP HERE
xargs -P "$JOBS" -L1 bash -c 'run_one "$@"' _ < "$LIST.sorted"
rm -f "$LIST" "$LIST.sorted"
