#!/usr/bin/env python3
"""rt2_compare.py - task RT2.C1 (D and ablation): statistical comparisons of the RT2 runs with simc_compare.

usage: rt2_compare.py OUTROOT SIMC_COMPARE CONFIG [--jobs N] [--only REGEX]

Run sets (rt2_run.sh): OUTROOT/<mode>/<tag>/<tag>.summary.json; Fortran: $SIMC_REFERENCE/runs/<tag>/<tag>.hist.
Comparisons (simc_compare, A first), written to OUTROOT/compare/<name>/:
  F_vs_<mode>_<input>_s<seed>   one Fortran seed against the same seed of a SIMC++ mode (seeds 1001-1005 and 0)
  F_vs_<mode>_<input>_pool5     Fortran seeds 1001-1005 pooled against the same five of the mode (1e6 vs 1e6)
  F_vs_F_<input>_s<a>_s<b>      calibration: two Fortran seeds (10 pairs of 2e5 runs)
  F_vs_F_<input>_pool5_s0       calibration: Fortran pool of 1001-1005 against the Fortran 1e6 run (1e6 vs 1e6)
  alloff_vs_<mode>_<input>_all  ablation effect: all six runs pooled (2e6 events) of a mode against the same of alloff
modes: default (D), alloff, compat_mt64, only_hms_cherenkov_gas, only_pass_cuts_hadron_delta, only_ytar_truth_sign_from_arm.
A PDF (overlays and ratios) is made for the pool5 and s0 comparisons of default and alloff; the others use --no-pdf.
Writes OUTROOT/compare/results.json: per comparison the simc_compare verdict (PASS/FAIL; the report words it with rt2_tables.py assess()), counts and every test.
"""
import argparse
import json
import os
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

INPUTS = ["heep_5750_q19_hms_sos_rad", "heep_5750_q19_hms_sos_norad",
          "heep_10600_q4_hms_shms_rad", "heep_10600_q4_hms_shms_norad"]
SEEDS = [1001, 1002, 1003, 1004, 1005]
MODES = ["default", "alloff", "compat_mt64", "only_hms_cherenkov_gas", "only_pass_cuts_hadron_delta",
         "only_ytar_truth_sign_from_arm"]


def tag(inp, seed):
    return f"rt2_{inp}_s{seed}_n{1000000 if seed == 0 else 200000}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("cmp")
    ap.add_argument("cfg")
    ap.add_argument("--jobs", type=int, default=3)
    ap.add_argument("--only", default=".")
    a = ap.parse_args()
    ref = os.path.join(os.environ["SIMC_REFERENCE"], "runs")

    def F(inp, s):
        t = tag(inp, s)
        return os.path.join(ref, t, t + ".hist")

    def X(mode, inp, s):
        t = tag(inp, s)
        return os.path.join(a.out, mode, t, t + ".summary.json")

    def pool(side, specs):
        args = ["--" + side, specs[0]]
        for s in specs[1:]:
            args += ["--pool-" + side, s]
        return args

    jobs = []   # (name, args, pdf, size)
    for inp in INPUTS:
        for m in MODES:
            pdf = m in ("default", "alloff")
            for s in SEEDS + [0]:
                jobs.append((f"F_vs_{m}_{inp}_s{s}", ["--a", F(inp, s), "--b", X(m, inp, s),
                             "--label-a", f"F_s{s}", "--label-b", f"{m}_s{s}"], pdf and s == 0, 2 if s == 0 else 1))
            jobs.append((f"F_vs_{m}_{inp}_pool5", pool("a", [F(inp, s) for s in SEEDS]) +
                         pool("b", [X(m, inp, s) for s in SEEDS]) + ["--label-a", "F_pool5", "--label-b", f"{m}_pool5"],
                         pdf, 2))
            if m != "alloff":
                allx = [X(m, inp, s) for s in SEEDS + [0]]
                all0 = [X("alloff", inp, s) for s in SEEDS + [0]]
                jobs.append((f"alloff_vs_{m}_{inp}_all", pool("a", all0) + pool("b", allx) +
                             ["--label-a", "alloff_all", "--label-b", f"{m}_all"], False, 4))
        for i, s1 in enumerate(SEEDS):
            for s2 in SEEDS[i + 1:]:
                jobs.append((f"F_vs_F_{inp}_s{s1}_s{s2}", ["--a", F(inp, s1), "--b", F(inp, s2),
                             "--label-a", f"F_s{s1}", "--label-b", f"F_s{s2}"], False, 1))
        jobs.append((f"F_vs_F_{inp}_pool5_s0", pool("a", [F(inp, s) for s in SEEDS]) +
                     ["--b", F(inp, 0), "--label-a", "F_pool5", "--label-b", "F_s0"], True, 2))
    jobs = [j for j in jobs if re.search(a.only, j[0])]
    os.makedirs(os.path.join(a.out, "compare"), exist_ok=True)

    def run(j):
        name, args, pdf, _ = j
        d = os.path.join(a.out, "compare", name)
        cmd = [a.cmp] + args + ["--out", d, "--config", a.cfg] + ([] if pdf else ["--no-pdf"])
        os.makedirs(d, exist_ok=True)
        with open(os.path.join(d, "cmd.txt"), "w") as f:
            f.write(" ".join(cmd) + "\n")
        r = subprocess.run(cmd, capture_output=True, text=True)
        with open(os.path.join(d, "console.txt"), "w") as f:
            f.write(r.stdout + r.stderr)
        print(f"{name}: exit {r.returncode}", flush=True)
        return name, r.returncode

    # the big pools first, at most two of them at once (memory: 2e6 entries x 53 columns per side)
    big = [j for j in jobs if j[3] == 4]
    rest = [j for j in jobs if j[3] < 4]
    with ThreadPoolExecutor(max_workers=min(2, a.jobs)) as ex:
        codes = list(ex.map(run, big))
    with ThreadPoolExecutor(max_workers=a.jobs) as ex:
        codes += list(ex.map(run, rest))
    res = {}
    rpath = os.path.join(a.out, "compare", "results.json")
    if os.path.exists(rpath):
        res = json.load(open(rpath))
    for name, code in codes:
        sj = os.path.join(a.out, "compare", name, "summary.json")
        if code == 2 or not os.path.exists(sj):
            res[name] = {"exit": code, "error": True}
            continue
        j = json.load(open(sj))
        res[name] = {"exit": code, "verdict": j["verdict"], "counts": j["counts"], "tests": j["tests"],
                     "warnings": j["warnings"], "tree_entries": j["tree_entries"]}
    json.dump(res, open(rpath, "w"))
    bad = [n for n, c in codes if c == 2]
    print(f"{len(codes)} comparisons, {len(bad)} errors: {bad}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
