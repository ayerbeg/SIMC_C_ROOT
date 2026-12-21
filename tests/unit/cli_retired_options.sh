#!/usr/bin/env bash
# tests/unit/cli_retired_options.sh — task STYLE.RET (D-097): the compat target SIMC (January 2026), 294f662, and its
# tree layout were retired. simc++ has one tree layout (upstream SIMC 59ccdf6) and --fortran-compat reproduces 59ccdf6.
#   --compat-target 294f662 | 59ccdf6, JSON "run": {"compat_target"}       -> exit 2, message names the releases
#   --tree-layout legacy, JSON "output": {"layout": "legacy"}              -> exit 2, message names the releases
#   --tree-layout upstream, JSON "output": {"layout": "upstream"}          -> accepted, same outputs as without
#   --tree-layout bogus -> exit 1; JSON "output": {"layout": "bogus"} -> exit 2
#   default run: the upstream layout, H(e,e'p): 53 h10 leaves
# usage: cli_retired_options.sh <simc++> <simc_root_identity> <inp2json> <input.inp> <workdir>
set -u
SIMC=$1; IDENT=$2; INP2JSON=$3; INP=$4; W=$5
[[ -f $INP ]] || { echo "input $INP missing: SKIP"; exit 77; }
rm -rf "$W"; mkdir -p "$W"; fail=0
leaves() { "$IDENT" "$1" "$1" | grep -o 'x [0-9]* leaves' | head -1 | tr -dc 0-9; }
run() { local d=$1; shift; "$SIMC" "$@" -o "$W/$d" --run-name r --ngen 200 --seed 4242 --quiet > "$W/$d.log" 2>&1; }
expect() { if [[ "$2" == "$3" ]]; then echo "ok   $1 ($2)"; else echo "FAIL $1: got '$2', expected '$3'"; fail=1; fi; }
# the refusal names every release that still has the retired option
releases() {
  local m=ok r
  for r in v2.0-fortran59ccdf6 v2.1-fortran59ccdf6 v1.0-fortran294f662; do grep -q "$r" "$1" || m="missing $r"; done
  echo "$m"
}
run def "$INP"; expect "default layout: leaves" "$(leaves "$W/def/r.root")" 53
run up "$INP" --tree-layout upstream; expect "--tree-layout upstream: exit" "$?" 0
expect "--tree-layout upstream: tree = default tree" "$("$IDENT" "$W/def/r.root" "$W/up/r.root" > /dev/null && echo same)" same
for x in hist geni gen; do
  expect "--tree-layout upstream .$x = default .$x" "$(diff <(sed 2,3d "$W/def/r.$x") <(sed 2,3d "$W/up/r.$x") > /dev/null && echo same)" same
done
for t in 294f662 59ccdf6; do
  run ct$t "$INP" --fortran-compat --compat-target $t; expect "--compat-target $t: exit" "$?" 2
  expect "--compat-target $t: message" "$(grep -c 'compat-target was removed' "$W/ct$t.log")" 1
  expect "--compat-target $t: releases named" "$(releases "$W/ct$t.log")" ok
  [[ -e "$W/ct$t/r.root" ]] && { echo "FAIL --compat-target $t wrote outputs"; fail=1; }
done
run leg "$INP" --tree-layout legacy; expect "--tree-layout legacy: exit" "$?" 2
expect "--tree-layout legacy: message" "$(grep -c 'tree-layout legacy was removed' "$W/leg.log")" 1
expect "--tree-layout legacy: releases named" "$(releases "$W/leg.log")" ok
run bad1 "$INP" --tree-layout bogus; expect "--tree-layout bogus: exit" "$?" 1
"$INP2JSON" "$INP" > "$W/p.json" 2> /dev/null || { echo "inp2json failed"; exit 1; }
mk() {   # mk <out.json> <python statement on j>
  python3 -I -c 'import json,sys; j=json.load(open(sys.argv[1])); j=j if "parameters" in j else {"parameters": j}; exec(sys.argv[3]); json.dump(j, open(sys.argv[2], "w"))' "$W/p.json" "$1" "$2"
}
mk "$W/leg.json" 'j["output"]={"layout": "legacy"}'
mk "$W/up.json" 'j["output"]={"layout": "upstream"}'
mk "$W/bad.json" 'j["output"]={"layout": "bogus"}'
mk "$W/ct.json" 'j["run"]={"fortran_compat": True, "compat_target": "294f662"}'
run jleg "$W/leg.json"; expect "JSON output.layout legacy: exit" "$?" 2
expect "JSON output.layout legacy: releases named" "$(releases "$W/jleg.log")" ok
run jup "$W/up.json"; expect "JSON output.layout upstream: leaves" "$(leaves "$W/jup/r.root")" 53
run bad2 "$W/bad.json"; expect "JSON layout bogus: exit" "$?" 2
run jct "$W/ct.json"; expect "JSON run.compat_target: exit" "$?" 2
expect "JSON run.compat_target: releases named" "$(releases "$W/jct.log")" ok
echo "--- refusal messages"; cat "$W/ct294f662.log" "$W/leg.log"
exit $fail
