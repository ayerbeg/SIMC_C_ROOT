#!/usr/bin/env bash
# rt2_identity.sh - task RT2.C1 (C): SIMC++ --fortran-compat + RANLUX against the 24 Fortran RT2 runs, no tolerance.
#
# Usage: rt2_identity.sh OUTROOT ROOT_IDENTITY
#   OUTROOT/compat/<tag>/ = the SIMC++ runs (rt2_run.sh compat); reference: $SIMC_REFERENCE/runs/<tag>/.
# Per run: .hist without its two time lines (BEGIN/END Time), .gen and .geni byte for byte (diff), the h10 tree value by
# value (ROOT_IDENTITY A.root B.root: every leaf, every entry), and the SIMC++ tree against the Fortran .bin
# (ROOT_IDENTITY --bin, columns 1-53). Writes OUTROOT/identity/<tag>.txt and OUTROOT/identity/RESULTS.tsv
# (tag, hist, gen, geni, tree, tree_vs_bin, verdict, first difference). Exit 0 if every run is IDENTICAL.
set -uo pipefail
OUT=$1; RID=$2; REF=${SIMC_REFERENCE:?set SIMC_REFERENCE}/runs
mkdir -p "$OUT/identity"
R="$OUT/identity/RESULTS.tsv"
printf 'tag\thist\tgen\tgeni\ttree\ttree_vs_bin\tverdict\tfirst_difference\n' > "$R"
nbad=0
notime() { grep -v -E '^ (BEGIN|END) Time:' "$1"; }
for d in "$OUT"/compat/rt2_*/; do
  tag=$(basename "$d"); F="$REF/$tag/$tag"; C="$d/$tag"; L="$OUT/identity/$tag.txt"
  : > "$L"; first=""
  chk() {   # name, command...
    local name=$1; shift
    if "$@" >> "$L.tmp" 2>&1; then echo "IDENTICAL"; else
      [[ -z $first ]] && first="$name: $(grep -m1 -E '^[<>]|differ|DIFFERENT|Binary' "$L.tmp" | cut -c1-160)"
      echo "DIFFERENT"; fi
    { echo "== $name"; cat "$L.tmp"; } >> "$L"; rm -f "$L.tmp"
  }
  h=$(chk hist diff <(notime "$F.hist") <(notime "$C.hist"))
  g=$(chk gen diff "$F.gen" "$C.gen")
  gi=$(chk geni diff "$F.geni" "$C.geni")
  t=$(chk tree "$RID" "$F.root" "$C.root")
  ncol=$("$RID" "$C.root" "$C.root" 2>/dev/null | grep -o -m1 'x [0-9]* leaves' | grep -o '[0-9]*')
  b=$(chk tree_vs_bin "$RID" --bin "$C.root" "$F.bin" 1 "${ncol:-53}")
  v=IDENTICAL; for x in $h $g $gi $t $b; do [[ $x == IDENTICAL ]] || v=DIFFERENT; done
  [[ $v == IDENTICAL ]] || nbad=$((nbad+1))
  # the first difference: rebuilt from the per-file log
  fd=$(awk '/^== /{n=$2} /^[<>]|DIFFERENT|differs/{print n": "$0; exit}' "$L" | cut -c1-200)
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$tag" "$h" "$g" "$gi" "$t" "$b" "$v" "${fd:--}" >> "$R"
  echo "$tag $v"
done
echo "runs not identical: $nbad"
exit $((nbad > 0))
