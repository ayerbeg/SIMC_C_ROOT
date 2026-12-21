#!/usr/bin/env bash
# rt2_tree_identity.sh - task RT2.C1 (ablation): which SIMC++ run sets have bitwise identical event trees.
# Usage: rt2_tree_identity.sh OUTROOT ROOT_IDENTITY
# For every one of the 24 RT2 tags, the h10 trees (every leaf, every entry) of the pairs
#   alloff / compat_mt64                         (completeness: no other default-mode change of the events)
#   alloff / only_pass_cuts_hadron_delta          (the pass_cuts window does not change events)
#   alloff / only_ytar_truth_sign_from_arm        (the y_tar sign rule: both arms on opposite sides)
#   default / only_hms_cherenkov_gas              (default = Cherenkov + pass_cuts + y_tar)
# and the .gen files of the same pairs. Writes OUTROOT/identity/tree_pairs.tsv. Exit 0 always (the table is the result).
set -uo pipefail
OUT=$1; RID=$2
T="$OUT/identity/tree_pairs.tsv"; mkdir -p "$OUT/identity"
printf 'tag\tpair\ttree\tgen\n' > "$T"
for d in "$OUT"/alloff/rt2_*/; do
  tag=$(basename "$d")
  for p in alloff:compat_mt64 alloff:only_pass_cuts_hadron_delta alloff:only_ytar_truth_sign_from_arm default:only_hms_cherenkov_gas; do
    a=${p%%:*}; b=${p##*:}
    A="$OUT/$a/$tag/$tag"; B="$OUT/$b/$tag/$tag"
    if "$RID" "$A.root" "$B.root" > /dev/null 2>&1; then tr=IDENTICAL; else tr=DIFFERENT; fi
    if cmp -s "$A.gen" "$B.gen"; then g=IDENTICAL; else g=DIFFERENT; fi
    printf '%s\t%s\t%s\t%s\n' "$tag" "$a vs $b" "$tr" "$g" >> "$T"
  done
done
cut -f2- "$T" | tail -n +2 | sort | uniq -c
