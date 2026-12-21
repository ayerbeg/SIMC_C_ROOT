#!/usr/bin/env bash
# rt2_run.sh - task RT2.C1: run SIMC++ on the 24 archived RT2 Fortran inputs (4 HEEP inputs x seeds 1001-1005 with
# ngen 2e5, and seed 0 with ngen 1e6) in one mode, several runs in parallel.
#
# Usage: rt2_run.sh MODE OUTROOT SIMCPP [JOBS] [TAG_REGEX]
#   MODE     compat      --fortran-compat + RANLUX (must reproduce the Fortran runs exactly)
#            compat_mt64 --fortran-compat with the default generator mt64 (all corrections off, default RNG)
#            default     the default mode (every correction on)
#            alloff      default mode, every "corrections" key off (corrections.json: all false)
#            only_<key>  default mode, only corrections.<key> on (hms_cherenkov_gas, pass_cuts_hadron_delta,
#                        ytar_truth_sign_from_arm)
#   OUTROOT  output root; the runs go to OUTROOT/MODE/<tag>/ (tag = the reference folder name rt2_<input>_s<seed>_n<ngen>)
#   SIMCPP   the simc++ binary
#   JOBS     parallel runs (default 6)
# Inputs: $SIMC_REFERENCE/runs/rt2_*/<tag>.inp, used as they are (random_seed line included).
# Each run folder gets cmd.txt, run.log, time.txt (/usr/bin/time -v) and exit.txt.
set -uo pipefail
MODE=$1; OUTROOT=$2; SIMCPP=$3; JOBS=${4:-6}; RE=${5:-.}
REF=${SIMC_REFERENCE:?set SIMC_REFERENCE}/runs
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
KEYS=(hms_cherenkov_gas pass_cuts_hadron_delta ytar_truth_sign_from_arm)
mkdir -p "$OUTROOT/$MODE"
EXTRA=()
case "$MODE" in
  compat)      EXTRA=(--fortran-compat --pipeline "$HERE/ranlux.json") ;;
  compat_mt64) EXTRA=(--fortran-compat) ;;
  default)     EXTRA=() ;;
  alloff|only_*)
    on=""; [[ $MODE == only_* ]] && on=${MODE#only_}
    S="$OUTROOT/$MODE/corrections.json"
    { printf '{"corrections": {'; sep=""
      for k in "${KEYS[@]}"; do v=false; [[ $k == "$on" ]] && v=true; printf '%s"%s": %s' "$sep" "$k" "$v"; sep=", "; done
      printf '}}\n'; } > "$S"
    if [[ -n $on && ! " ${KEYS[*]} " =~ " $on " ]]; then echo "unknown correction $on"; exit 2; fi
    EXTRA=(--settings "$S") ;;
  *) echo "unknown MODE $MODE"; exit 2 ;;
esac
run_one() {
  local d=$1 tag; tag=$(basename "$d")
  local o="$OUTROOT/$MODE/$tag"; mkdir -p "$o"
  echo "$SIMCPP $d/$tag.inp -o $o --quiet ${EXTRA[*]}" > "$o/cmd.txt"
  /usr/bin/time -v -o "$o/time.txt" "$SIMCPP" "$d/$tag.inp" -o "$o" --quiet "${EXTRA[@]}" > "$o/run.log" 2>&1
  echo $? > "$o/exit.txt"
  echo "$MODE $tag exit $(cat "$o/exit.txt")"
}
export -f run_one; export MODE OUTROOT SIMCPP
export EXTRA_STR="${EXTRA[*]}"
# largest runs first (1e6, then the 5750 HMS+SOS rad inputs)
ls -d "$REF"/rt2_* | grep -E "$RE" | awk '{n=($0~/n1000000/)?0:1; r=($0~/5750/)?0:1; print n r, $0}' | sort | cut -d' ' -f2 |
  while read -r d; do printf '%s\n' "$d"; done > "$OUTROOT/$MODE/list.txt"
# bash arrays cannot be exported: re-create EXTRA inside the worker
xargs -P "$JOBS" -I{} bash -c 'EXTRA=($EXTRA_STR); run_one "$@"' _ {} < "$OUTROOT/$MODE/list.txt"
