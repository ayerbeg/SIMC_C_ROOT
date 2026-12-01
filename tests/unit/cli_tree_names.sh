#!/usr/bin/env bash
# tests/unit/cli_tree_names.sh — task OUT.1: the hcana/Podd names of the hs*/ss* columns (--tree-names) and the metadata.
#   For one input (electron arm EARM, hadron arm HARM), seed 4242, 300 events, in the three modes:
#     default (alias), --tree-names branches, --tree-names simc
#   * simc_tree_names_check on each file (metadata, aliases / branches, values against the conventions written in the
#     checker, independently of src/output/HcanaNames.cpp; --phad: hadron momentum name vs the column phad);
#   * the SIMC columns are identical in the three files (simc_root_identity: alias vs simc full identity — the aliases
#     and simc_info are not compared; alias vs branches on the common leaves);
#   * the .hist/.geni/.gen are identical in the three modes (time stamps removed).
#   --full adds: the Fortran-compat run (default names = alias) is identical to the compat run with --tree-names simc
#   (simc_root_identity, .hist), simc_info says mode "compat"; --tree-names bogus -> exit 1; JSON "output":
#   {"tree_names": "branches"} -> branches, and the CLI wins over it; JSON "tree_names": "bogus" -> exit 2.
# usage: cli_tree_names.sh SIMC++ CHECKER ROOT_IDENTITY INP2JSON INPUT EARM HARM WORKDIR [--phad] [--full]
set -u
SIMC=$1; CHECK=$2; IDENT=$3; INP2JSON=$4; INP=$5; EARM=$6; HARM=$7; W=$8; shift 8
PHAD=""; FULL=0
for a in "$@"; do case "$a" in --phad) PHAD=--phad ;; --full) FULL=1 ;; esac; done
[[ -f $INP ]] || { echo "input $INP missing: SKIP"; exit 77; }
rm -rf "$W"; mkdir -p "$W"; fail=0
pval() { grep -E "^[[:space:]]*spec%$1%P[[:space:]]*=" "$INP" | head -1 | sed -E 's/^[^=]*=[[:space:]]*([-+0-9.eEdD]+).*/\1/'; }
PE=$(pval e); PP=$(pval p)
[[ -n "$PE" && -n "$PP" ]] || { echo "cannot read spec%e%P / spec%p%P from $INP"; exit 1; }
run() { local d=$1; shift; "$SIMC" "$@" -o "$W/$d" --run-name r --ngen 300 --seed 4242 --quiet > "$W/$d.log" 2>&1; }
expect() { if [[ "$2" == "$3" ]]; then echo "ok   $1 ($2)"; else echo "FAIL $1: got '$2', expected '$3'"; fail=1; fi; }
same_text() { diff <(grep -v -E '^ (BEGIN|END) Time:' "$1") <(grep -v -E '^ (BEGIN|END) Time:' "$2") > /dev/null && echo same || echo different; }

run alias "$INP" || { echo "simc++ failed:"; tail "$W/alias.log"; exit 1; }
run branches "$INP" --tree-names branches || { echo "simc++ --tree-names branches failed"; exit 1; }
run simc "$INP" --tree-names simc || { echo "simc++ --tree-names simc failed"; exit 1; }
for m in alias branches simc; do
  "$CHECK" "$W/$m/r.root" $m "$EARM" "$HARM" "$PE" "$PP" $PHAD > "$W/check_$m.txt" 2>&1; rc=$?
  sed 's/^/    /' "$W/check_$m.txt"
  expect "checker, mode $m" "$rc" 0
done
"$IDENT" "$W/alias/r.root" "$W/simc/r.root" > "$W/ident_alias_simc.txt" 2>&1
expect "SIMC columns: alias file = simc file (full identity, aliases/simc_info ignored)" "$?" 0
"$IDENT" --common-leaves "$W/alias/r.root" "$W/branches/r.root" > "$W/ident_alias_branches.txt" 2>&1
expect "SIMC columns: alias file = branches file (common leaves)" "$?" 0
for x in hist geni gen; do
  for m in branches simc; do expect ".$x alias = $m" "$(same_text "$W/alias/r.$x" "$W/$m/r.$x")" same; done
done

if [[ $FULL -eq 1 ]]; then
  run compat "$INP" --fortran-compat || { echo "simc++ --fortran-compat failed"; exit 1; }
  run compat_simc "$INP" --fortran-compat --tree-names simc || { echo "simc++ --fortran-compat --tree-names simc failed"; exit 1; }
  "$IDENT" "$W/compat/r.root" "$W/compat_simc/r.root" > "$W/ident_compat.txt" 2>&1
  expect "compat: alias file = simc file (full identity)" "$?" 0
  for x in hist geni gen; do expect "compat .$x alias = simc" "$(same_text "$W/compat/r.$x" "$W/compat_simc/r.$x")" same; done
  "$CHECK" "$W/compat/r.root" alias "$EARM" "$HARM" "$PE" "$PP" $PHAD > "$W/check_compat.txt" 2>&1
  expect "checker, compat run" "$?" 0
  expect "summary.json output_info.mode (compat)" \
    "$(python3 -I -c 'import json,sys; print(json.load(open(sys.argv[1]))["output_info"]["mode"])' "$W/compat/r.summary.json")" compat
  run bad "$INP" --tree-names bogus; expect "--tree-names bogus: exit" "$?" 1
  "$INP2JSON" "$INP" > "$W/p.json" 2> /dev/null || { echo "inp2json failed"; exit 1; }
  mk() { python3 -I -c 'import json,sys; j=json.load(open(sys.argv[1])); j=j if "parameters" in j else {"parameters": j}; j["output"]={"tree_names": sys.argv[3]}; json.dump(j, open(sys.argv[2], "w"))' "$W/p.json" "$W/$1.json" "$1"; }
  mk branches; mk bogus
  run jbr "$W/branches.json"
  "$CHECK" "$W/jbr/r.root" branches "$EARM" "$HARM" "$PE" "$PP" > /dev/null 2>&1; expect "JSON output.tree_names branches" "$?" 0
  run jcli "$W/branches.json" --tree-names alias
  "$CHECK" "$W/jcli/r.root" alias "$EARM" "$HARM" "$PE" "$PP" > /dev/null 2>&1; expect "CLI alias over JSON branches" "$?" 0
  run jbad "$W/bogus.json"; expect "JSON tree_names bogus: exit" "$?" 2
fi
exit $fail
