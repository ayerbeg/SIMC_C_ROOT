#!/usr/bin/env python3
"""rt2_tables.py - task RT2.C1: tables of the RT2 benchmark from rt2_identity.sh, rt2_compare.py and rt2_plots.py.

usage: rt2_tables.py OUTROOT TABDIR [PCAL_FIGURE.pdf]
Reads OUTROOT/identity/RESULTS.tsv, OUTROOT/compare/results.json, OUTROOT/compare/d006_exact.json.
Writes TABDIR/*.tex (LaTeX table bodies) and TABDIR/*.md (the same tables in Markdown) and TABDIR/digest.json.
"""
import json
import math
import os
import sys

INPUTS = ["heep_5750_q19_hms_sos_rad", "heep_5750_q19_hms_sos_norad",
          "heep_10600_q4_hms_shms_rad", "heep_10600_q4_hms_shms_norad"]
SHORT = {"heep_5750_q19_hms_sos_rad": "5750 HMS+SOS rad", "heep_5750_q19_hms_sos_norad": "5750 HMS+SOS norad",
         "heep_10600_q4_hms_shms_rad": "10600 SHMS+HMS rad", "heep_10600_q4_hms_shms_norad": "10600 SHMS+HMS norad"}
SEEDS = [1001, 1002, 1003, 1004, 1005]
MODES = ["default", "alloff", "compat_mt64", "only_hms_cherenkov_gas", "only_pass_cuts_hadron_delta",
         "only_ytar_truth_sign_from_arm"]
MODE_NAME = {"default": "default (all corrections)", "alloff": "all corrections off", "compat_mt64": "compat, mt64",
             "only_hms_cherenkov_gas": "HMS Cherenkov gas only", "only_pass_cuts_hadron_delta": "pass_cuts window only",
             "only_ytar_truth_sign_from_arm": "y_tar sign only"}
ALPHA = 0.01
NORM = [("acceptance Ncontribute/Ntried", "acceptance"), ("yield sum(Weight) [Weight/Ntried]", "yield"),
        ("wtcontr", "wtcontr"), ("AVERAGE.sigcc", "AVERAGE.sigcc"), ("normfac", "normfac")]
DET = ["sigcc_central", "luminosity_ub", "luminosity_GeV2", "genvol", "charge_mC", "targetfac", "Ngen (request)"]


def tex(s):
    return str(s).replace("_", r"\_").replace("%", r"\%").replace("#", r"\#")


class Out:
    def __init__(self, d, name, cols, align=None):
        self.d, self.name, self.cols, self.rows = d, name, cols, []
        self.align = align or "l" * len(cols)

    def row(self, *c):
        self.rows.append([str(x) for x in c])

    def rule(self):
        self.rows.append(None)

    def write(self):
        with open(os.path.join(self.d, self.name + ".tex"), "w") as f:
            f.write("\\begin{tabular}{%s}\n\\toprule\n" % self.align)
            f.write(" & ".join("\\textbf{%s}" % tex(c) for c in self.cols) + " \\\\\n\\midrule\n")
            for r in self.rows:
                f.write("\\midrule\n" if r is None else " & ".join(tex(c) for c in r) + " \\\\\n")
            f.write("\\bottomrule\n\\end{tabular}\n")
        with open(os.path.join(self.d, self.name + ".md"), "w") as f:
            f.write("| " + " | ".join(self.cols) + " |\n|" + "---|" * len(self.cols) + "\n")
            for r in self.rows:
                if r is not None:
                    f.write("| " + " | ".join(r) + " |\n")


def test(res, name, tname, method=None):
    for t in res[name]["tests"]:
        if t["name"] == tname and (method is None or t["method"] == method):
            return t
    return None


def tree_fail(res, name):
    """failed tree tests (p < alpha) and failed variables (any of the four tests)"""
    n = f = 0
    vars_ = {}
    for t in res[name]["tests"]:
        if t["category"] != "tree" or not t["counted"]:
            continue
        n += 1
        if t["p"] is not None and t["p"] < ALPHA:
            f += 1
            vars_.setdefault(t["name"], []).append(t["method"])
    return f, n, vars_


def fmtp(x, d=2):
    return "-" if x is None or (isinstance(x, float) and math.isnan(x)) else f"{x:+.{d}f}"


def main():
    out, td = sys.argv[1], sys.argv[2]
    os.makedirs(td, exist_ok=True)
    res = json.load(open(os.path.join(out, "compare", "results.json")))
    d006 = json.load(open(os.path.join(out, "compare", "d006_exact.json")))
    digest = {}

    # ---- C: identity
    T = Out(td, "tab_compat", ["input", "seed", "events", ".hist", ".gen", ".geni", "tree", "tree vs .bin", "verdict"])
    lines = open(os.path.join(out, "identity", "RESULTS.tsv")).read().splitlines()[1:]
    nid = 0
    for inp in INPUTS:
        for s in SEEDS + [0]:
            t = f"rt2_{inp}_s{s}_n{1000000 if s == 0 else 200000}"
            L = [l.split("\t") for l in lines if l.split("\t")[0] == t][0]
            v = L[6] if L[6] != "IDENTICAL" else "IDENTICAL"
            nid += v == "IDENTICAL"
            T.row(SHORT[inp], s if s else "0 (default)", "1e6" if s == 0 else "2e5", *L[1:6],
                  v if v == "IDENTICAL" else v + ": " + L[7])
        T.rule()
    T.rows.pop()
    T.write()
    digest["compat_identical"] = nid

    # ---- D: normalisation pulls (A = Fortran, B = SIMC++ default; pull = (A-B)/sigma)
    T = Out(td, "tab_norm", ["input", "sample", "Ntried F", "Ntried D", "accept. pull", "yield pull", "wtcontr pull",
                             "wtcontr D/F", "AVERAGE.sigcc pull", "normfac pull", "deterministic"])
    digest["norm"] = {}
    for inp in INPUTS:
        for smp in [f"s{s}" for s in SEEDS] + ["pool5", "s0"]:
            name = f"F_vs_default_{inp}_{smp}"
            r = res[name]
            acc = test(res, name, "acceptance Ncontribute/Ntried")
            y = test(res, name, "yield sum(Weight) [Weight/Ntried]")
            w = test(res, name, "wtcontr")
            sc = test(res, name, "AVERAGE.sigcc")
            nf = test(res, name, "normfac")
            det_ok = all(test(res, name, k) is None or test(res, name, k)["pass"] for k in DET)
            na = [t for t in r["tests"] if t["name"] == "hms.trials/Ntried"]
            T.row(SHORT[inp], {"pool5": "pool 1001-1005", "s0": "seed 0 (1e6)"}.get(smp, smp),
                  "", "", fmtp(acc["pull"]), fmtp(y["pull"]), fmtp(w["pull"]), f"{w['b'] / w['a']:.4f}",
                  fmtp(sc["pull"]), fmtp(nf["pull"]), "equal" if det_ok else "DIFFERENT")
            digest["norm"][name] = {"acc": acc["pull"], "yield": y["pull"], "wtcontr": w["pull"],
                                    "wtcontr_ratio": w["b"] / w["a"], "sigcc": sc["pull"], "normfac": nf["pull"],
                                    "det_equal": det_ok}
        T.rule()
    T.rows.pop()
    # Ntried columns from the run summaries written by simc_compare
    k = 0
    for inp in INPUTS:
        for smp in [f"s{s}" for s in SEEDS] + ["pool5", "s0"]:
            d = os.path.join(out, "compare", f"F_vs_default_{inp}_{smp}")
            a = json.load(open(os.path.join(d, "runA.summary.json")))["counters"]["ntried"]
            b = json.load(open(os.path.join(d, "runB.summary.json")))["counters"]["ntried"]
            while T.rows[k] is None:
                k += 1
            T.rows[k][2], T.rows[k][3] = str(a), str(b)
            k += 1
    T.write()

    # ---- failure counts: D vs F next to F vs F
    T = Out(td, "tab_failcount", ["input", "comparison", "pairs", "failed tests per pair (of N)", "mean",
                                  "failed variables per pair", "verdicts"])
    digest["failcount"] = {}
    for inp in INPUTS:
        groups = [("D vs F, 2e5, same seed", [f"F_vs_default_{inp}_s{s}" for s in SEEDS]),
                  ("F vs F, 2e5, two seeds", [f"F_vs_F_{inp}_s{a}_s{b}" for i, a in enumerate(SEEDS) for b in SEEDS[i + 1:]]),
                  ("D vs F, 1e6 (pool 1001-1005)", [f"F_vs_default_{inp}_pool5"]),
                  ("D vs F, 1e6 (seed 0)", [f"F_vs_default_{inp}_s0"]),
                  ("F vs F, 1e6 (pool vs seed 0)", [f"F_vs_F_{inp}_pool5_s0"])]
        for g, names in groups:
            fs, nv, verd = [], [], []
            N = 0
            for n in names:
                f, N, v = tree_fail(res, n)
                fs.append(f)
                nv.append(len(v))
                verd.append(res[n]["verdict"])
            T.row(SHORT[inp], g, len(names), " ".join(map(str, fs)) + f" (N={N})", f"{sum(fs) / len(fs):.1f}",
                  " ".join(map(str, nv)), f"{verd.count('PASS')} PASS" + (f", {len(verd) - verd.count('PASS')} FAIL" if verd.count('PASS') < len(verd) else ""))
            digest["failcount"][f"{inp}|{g}"] = {"fails": fs, "N": N, "nvars": nv, "verdicts": verd}
        T.rule()
    T.rows.pop()
    T.write()

    # ---- per-variable repeated failures: in how many comparisons each variable fails
    T = Out(td, "tab_repeat", ["input", "variable", "D vs F (5 seeds)", "D vs F (1e6 pool, seed 0)", "F vs F (10 pairs)",
                               "F vs F (1e6)", "failing tests (D vs F)"])
    digest["repeat"] = {}
    for inp in INPUTS:
        cnt = {}
        def add(key, names):
            for n in names:
                _, _, v = tree_fail(res, n)
                for var, meth in v.items():
                    cnt.setdefault(var, {}).setdefault(key, []).append(meth)
        add("D5", [f"F_vs_default_{inp}_s{s}" for s in SEEDS])
        add("D1e6", [f"F_vs_default_{inp}_pool5", f"F_vs_default_{inp}_s0"])
        add("F10", [f"F_vs_F_{inp}_s{a}_s{b}" for i, a in enumerate(SEEDS) for b in SEEDS[i + 1:]])
        add("F1e6", [f"F_vs_F_{inp}_pool5_s0"])
        for var in sorted(cnt, key=lambda v: (-len(cnt[v].get("D5", [])) - len(cnt[v].get("D1e6", [])), v)):
            c = cnt[var]
            meth = sorted({m for L in c.get("D5", []) + c.get("D1e6", []) for m in L})
            T.row(SHORT[inp], var, len(c.get("D5", [])), len(c.get("D1e6", [])), len(c.get("F10", [])),
                  len(c.get("F1e6", [])), ", ".join(meth) or "-")
            digest["repeat"][f"{inp}|{var}"] = {k: len(v) for k, v in c.items()}
        T.rule()
    if T.rows and T.rows[-1] is None:
        T.rows.pop()
    T.write()

    # ---- ablation: each mode against the Fortran (pool5 and seed 0)
    T = Out(td, "tab_ablation_vsF", ["input", "SIMC++ mode", "sample", "accept. pull", "wtcontr pull", "wtcontr ratio to F",
                                     "failed tree tests", "failed variables", "verdict"])
    digest["ablation_vsF"] = {}
    for inp in INPUTS:
        for m in MODES:
            for smp in ["pool5", "s0"]:
                name = f"F_vs_{m}_{inp}_{smp}"
                acc = test(res, name, "acceptance Ncontribute/Ntried")
                w = test(res, name, "wtcontr")
                f, N, v = tree_fail(res, name)
                T.row(SHORT[inp], MODE_NAME[m], "pool 1001-1005" if smp == "pool5" else "seed 0", fmtp(acc["pull"]),
                      fmtp(w["pull"]), f"{w['b'] / w['a']:.4f}", f"{f}/{N}", ", ".join(sorted(v)) or "-",
                      res[name]["verdict"])
                digest["ablation_vsF"][name] = {"acc": acc["pull"], "wtcontr": w["pull"], "ratio": w["b"] / w["a"],
                                                "fails": f, "N": N, "vars": sorted(v), "verdict": res[name]["verdict"]}
        T.rule()
    T.rows.pop()
    T.write()

    # ---- effect of each correction: mode against alloff, 2e6 events each (six runs pooled)
    T = Out(td, "tab_effect", ["input", "correction on", "acceptance change [%]", "wtcontr change [%]",
                               "failed tree tests", "variables changed (p<0.01)", "tree vs all-off"])
    digest["effect"] = {}
    tp = [l.split("\t") for l in open(os.path.join(out, "identity", "tree_pairs.tsv")).read().splitlines()[1:]]
    digest["tree_pairs"] = tp
    for inp in INPUTS:
        for m in ["only_hms_cherenkov_gas", "only_pass_cuts_hadron_delta", "only_ytar_truth_sign_from_arm", "default"]:
            name = f"alloff_vs_{m}_{inp}_all"
            acc = test(res, name, "acceptance Ncontribute/Ntried")
            w = test(res, name, "wtcontr")
            f, N, v = tree_fail(res, name)
            pair = {"only_pass_cuts_hadron_delta": "alloff vs only_pass_cuts_hadron_delta",
                    "only_ytar_truth_sign_from_arm": "alloff vs only_ytar_truth_sign_from_arm"}.get(m)
            if pair:
                k = [l for l in tp if l[0].startswith(f"rt2_{inp}_s") and l[1] == pair]
                nid = sum(l[2] == "IDENTICAL" for l in k)
                ident = f"identical in {nid} of {len(k)} runs"
            else:
                ident = "different events (other random sequence)"
            rel = lambda t: (t["b"] / t["a"] - 1) * 100
            relerr = lambda t: 100 * math.hypot(t["err_a"] / t["a"], t["err_b"] / t["b"])
            if m == "only_pass_cuts_hadron_delta":   # same events: the exact effect (rt2_plots.py d006_exact)
                e = d006[inp]
                rows = e["runs"]
                dw = sum(r["delta"] * r["n_tree"] for r in rows) / sum(r["n_tree"] for r in rows)
                base = sum(r["wtcontr_alloff_hist"] * r["n_tree"] for r in rows) / sum(r["n_tree"] for r in rows)
                de = math.sqrt(sum((r["delta_err"] * r["n_tree"]) ** 2 for r in rows)) / sum(r["n_tree"] for r in rows)
                wt = f"{100 * dw / base:+.3f} +- {100 * de / base:.3f} (same events)"
                ac = "0 (same events)"
            else:
                wt = f"{rel(w):+.3f} +- {relerr(w):.3f}"
                ac = f"{rel(acc):+.3f} +- {relerr(acc):.3f}"
            T.row(SHORT[inp], MODE_NAME[m], ac, wt, f"{f}/{N}", ", ".join(sorted(v)) or "-",
                  ident)
            digest["effect"][name] = {"acc": ac, "wtcontr": wt, "fails": f, "N": N, "vars": sorted(v), "identical": ident}
        T.rule()
    T.rows.pop()
    T.write()
    # ---- p-value calibration figure: every counted tree test, D vs F (same seed) against F vs F (two seeds)
    if len(sys.argv) > 3:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import numpy as np
        fig, axs = plt.subplots(1, len(INPUTS), figsize=(13, 3.4))
        digest["pcal"] = {}
        for ax, inp in zip(axs, INPUTS):
            sets = {"D vs F (5 seeds, 2e5)": [f"F_vs_default_{inp}_s{s}" for s in SEEDS],
                    "F vs F (10 pairs, 2e5)": [f"F_vs_F_{inp}_s{a}_s{b}" for i, a in enumerate(SEEDS) for b in SEEDS[i + 1:]],
                    "all corrections off vs F (5 seeds)": [f"F_vs_alloff_{inp}_s{s}" for s in SEEDS]}
            for lab, names in sets.items():
                ps = np.sort([t["p"] for n in names for t in res[n]["tests"]
                              if t["category"] == "tree" and t["counted"] and t["p"] is not None])
                ax.step(ps, np.arange(1, len(ps) + 1) / len(ps), where="post", label=lab, lw=1)
                digest["pcal"][f"{inp}|{lab}"] = {"n": len(ps), "frac_below_0.01": float(np.mean(ps < 0.01)),
                                                  "frac_below_0.05": float(np.mean(ps < 0.05)), "mean": float(ps.mean())}
            ax.plot([0, 1], [0, 1], "k:", lw=0.8)
            ax.set_title(SHORT[inp], fontsize=9)
            ax.set_xlabel("p-value", fontsize=8)
            ax.tick_params(labelsize=7)
        axs[0].set_ylabel("fraction of tests with smaller p", fontsize=8)
        axs[0].legend(fontsize=6, loc="lower right")
        fig.tight_layout()
        fig.savefig(sys.argv[3])
    json.dump(digest, open(os.path.join(td, "digest.json"), "w"), indent=1)
    print("tables written to", td)


if __name__ == "__main__":
    main()
