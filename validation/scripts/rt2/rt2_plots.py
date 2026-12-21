#!/usr/bin/env python3
"""rt2_plots.py - task RT2.C1: overlay and ratio figures, and the exact D-006 (pass_cuts) effect, for the RT2 runs.

usage: rt2_plots.py OUTROOT FIGDIR [--d006-only]   (PyROOT, numpy, matplotlib; $SIMC_REFERENCE)

For each input, all six runs of a sample are pooled (seeds 1001-1005 with 2e5 events, seed 0 with 1e6: 2e6 events):
  F = the Fortran references, D = SIMC++ default, alloff = SIMC++ default with every corrections switch off.
Figures FIGDIR/<input>_overlay.pdf: weighted distributions per tried event (Weight * lumi*genvol/sum Ntried, i.e. the
.hist wtcontr units per bin; all successes, no pass_cuts) with the ratio to F; error bars from sum W^2.
Also writes OUTROOT/compare/d006_exact.json: the pass_cuts (D-006) effect on wtcontr measured on the SAME events
(only_pass_cuts_hadron_delta against alloff: identical trees, two windows), with the statistical error of the events
between the two hadron-delta upper cuts.
"""
import json
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import ROOT

ROOT.gErrorIgnoreLevel = ROOT.kError
INPUTS = ["heep_5750_q19_hms_sos_rad", "heep_5750_q19_hms_sos_norad",
          "heep_10600_q4_hms_shms_rad", "heep_10600_q4_hms_shms_norad"]
SEEDS = [1001, 1002, 1003, 1004, 1005, 0]
VARS = ["Em", "Pm", "W", "Q2", "nu", "hsdelta", "hsxptar", "hsyptar", "hsytar", "ssdelta", "ssxptar", "ssyptar",
        "ssytar", "hsxfp", "ssxfp", "Weight"]
LABEL = {"Em": "Em [GeV]", "Pm": "Pm [GeV/c]", "W": "W [GeV]", "Q2": "Q$^2$ [GeV$^2$]", "nu": r"$\nu$ [GeV]",
         "hsdelta": r"hsdelta: HMS $\delta$ [%]", "hsxptar": "hsxptar: HMS xptar [rad]", "hsyptar": "hsyptar: HMS yptar [rad]",
         "hsytar": "hsytar: HMS ytar [cm]", "ssdelta": r"ssdelta: SOS/SHMS $\delta$ [%]", "ssxptar": "ssxptar: SOS/SHMS xptar [rad]",
         "ssyptar": "ssyptar: SOS/SHMS yptar [rad]", "ssytar": "ssytar: SOS/SHMS ytar [cm]", "hsxfp": "hsxfp: HMS x_fp [cm]",
         "ssxfp": "ssxfp: SOS/SHMS x_fp [cm]", "Weight": "event weight"}


def tag(inp, s):
    return f"rt2_{inp}_s{s}_n{1000000 if s == 0 else 200000}"


def hist_numbers(path):
    v = {}
    for line in open(path):
        p = line.split("=")
        if len(p) != 2:
            continue
        k = p[0].strip()
        if k == "Ntried":
            v["ntried"] = int(p[1])
        elif k == "genvol":
            v["genvol"] = float(p[1])
        elif k == "luminosity" and "ub" in p[1]:
            v["lumi"] = float(p[1].split()[0])
    return v


def load(out, ref, mode, inp, cols):
    """pooled columns of the six runs of one sample, and the scale lumi*genvol/sum(Ntried)"""
    arrs = {c: [] for c in cols}
    nt = 0
    lumigen = None
    for s in SEEDS:
        t = tag(inp, s)
        if mode == "F":
            base = os.path.join(ref, t, t)
            h = hist_numbers(base + ".hist")
            nt += h["ntried"]
            lumigen = h["lumi"] * h["genvol"]
        else:
            base = os.path.join(out, mode, t, t)
            j = json.load(open(base + ".summary.json"))
            nt += j["counters"]["ntried"]
            lumigen = j["normalization"]["luminosity_ub"] * j["normalization"]["genvol"]
        d = ROOT.RDataFrame("h10", base + ".root").AsNumpy(cols)
        for c in cols:
            arrs[c].append(np.asarray(d[c], dtype=float))
    return {c: np.concatenate(v) for c, v in arrs.items()}, lumigen / nt, nt


def overlay(figpath, title, samples, ref_name):
    fig, axs = plt.subplots(8, 4, figsize=(11, 17), gridspec_kw={"height_ratios": [3, 1] * 4})
    for k, v in enumerate(VARS):
        ax = axs[2 * (k // 4), k % 4]
        rx = axs[2 * (k // 4) + 1, k % 4]
        ref = samples[ref_name][0]
        x = ref[v]
        lo, hi = np.quantile(x, [0.002, 0.998])
        if v == "Em":   # GeV; the radiative tail up to 120 MeV
            lo, hi = (-0.01, 0.01) if "norad" in title else (-0.01, 0.12)
        bins = np.linspace(lo, hi, 51)
        hs = {}
        for name, (d, scale, _) in samples.items():
            w = d["Weight"] * scale if v != "Weight" else np.full_like(d["Weight"], scale)
            h, _ = np.histogram(d[v], bins, weights=w)
            e2, _ = np.histogram(d[v], bins, weights=w * w)
            hs[name] = (h, np.sqrt(e2))
        c = 0.5 * (bins[1:] + bins[:-1])
        for name, (h, e) in hs.items():
            ax.errorbar(c, h, e, fmt="." if name != ref_name else "-", ms=2, lw=0.8, label=name,
                        drawstyle="steps-mid" if name == ref_name else "default")
        ax.set_title(LABEL[v], fontsize=8)
        ax.tick_params(labelsize=6)
        if v in ("Em", "Pm", "Weight"):
            ax.set_yscale("log")
        h0, e0 = hs[ref_name]
        for name, (h, e) in hs.items():
            if name == ref_name:
                continue
            with np.errstate(divide="ignore", invalid="ignore"):
                r = h / h0
                er = r * np.sqrt((e / h) ** 2 + (e0 / h0) ** 2)
            rx.errorbar(c, r, er, fmt=".", ms=2, lw=0.6)
        rx.axhline(1, color="k", lw=0.5)
        rx.set_ylim(0.8, 1.2)
        rx.tick_params(labelsize=6)
        rx.set_ylabel("ratio to " + ref_name, fontsize=6)
        if k == 0:
            ax.legend(fontsize=6)
    fig.suptitle(title, fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.98))
    fig.savefig(figpath)
    plt.close(fig)


def passcuts(d, j, window):
    """simc.f:229-241 on the tree; window 'fortran' uses SPedge%e%delta%max for the hadron delta upper cut (D-006).
    The hs* columns are the arm on the HMS side of the beam (results_write.f:65-106): the electron when electron_arm is
    a beam-right arm (1, 3, 7), else the hadron; ss* the other arm."""
    sp, sl = j["spedge"], {e["label"]: e["used"] for e in j["slop"]["MC"]}
    e_right = j["settings"]["electron_arm"] in (1, 3, 7)
    ce, cp = ("hs", "ss") if e_right else ("ss", "hs")
    d = {k.replace(ce, "E_", 1) if k.startswith(ce) else k.replace(cp, "P_", 1) if k.startswith(cp) else k: v
         for k, v in d.items()}
    def cut(x, arm, var, used):
        lo, hi = sp[arm][var]
        if arm == "p" and var == "delta" and window == "fortran":
            hi = sp["e"]["delta"][1]
        return (x > lo + used) & (x < hi - used)
    m = cut(d["E_delta"], "e", "delta", sl["E arm delta"]) & cut(d["E_yptar"], "e", "yptar", sl["E arm yptar"] / 1000) \
        & cut(d["E_xptar"], "e", "xptar", sl["E arm xptar"] / 1000) & cut(d["P_delta"], "p", "delta", sl["P arm delta"]) \
        & cut(d["P_yptar"], "p", "yptar", sl["P arm yptar"] / 1000) & cut(d["P_xptar"], "p", "xptar", sl["P arm xptar"] / 1000)
    return m


def d006_exact(out, ref):
    res = {}
    cols = ["hsdelta", "hsyptar", "hsxptar", "ssdelta", "ssyptar", "ssxptar", "Weight"]
    for inp in INPUTS:
        rows = []
        for s in SEEDS:
            t = tag(inp, s)
            ja = json.load(open(os.path.join(out, "alloff", t, t + ".summary.json")))
            jd = json.load(open(os.path.join(out, "only_pass_cuts_hadron_delta", t, t + ".summary.json")))
            d = ROOT.RDataFrame("h10", os.path.join(out, "alloff", t, t + ".root")).AsNumpy(cols)
            d = {c: np.asarray(d[c], dtype=float) for c in cols}
            k = ja["normalization"]["luminosity_ub"] * ja["normalization"]["genvol"] / ja["counters"]["ntried"]
            mf, mc = passcuts(d, ja, "fortran"), passcuts(d, ja, "corrected")
            w = d["Weight"]
            wf, wc = k * w[mf].sum(), k * w[mc].sum()
            only_c, only_f = mc & ~mf, mf & ~mc
            dw = k * (w[only_c].sum() - w[only_f].sum())
            err = k * np.sqrt((w[only_c] ** 2).sum() + (w[only_f] ** 2).sum())
            rows.append({"seed": s, "wtcontr_alloff_hist": ja["normalization"]["wtcontr"],
                         "wtcontr_d006_hist": jd["normalization"]["wtcontr"],
                         "wtcontr_fortran_window_tree": wf, "wtcontr_corrected_window_tree": wc,
                         "delta": dw, "delta_err": err, "n_only_corrected": int(only_c.sum()),
                         "n_only_fortran": int(only_f.sum()), "n_tree": int(len(w))})
        dsum = sum(r["delta"] * r["n_tree"] for r in rows) / sum(r["n_tree"] for r in rows)
        base = sum(r["wtcontr_alloff_hist"] * r["n_tree"] for r in rows) / sum(r["n_tree"] for r in rows)
        res[inp] = {"runs": rows, "pooled_rel_effect": dsum / base}
    return res


def main():
    out, figdir = sys.argv[1], sys.argv[2]
    ref = os.path.join(os.environ["SIMC_REFERENCE"], "runs")
    os.makedirs(figdir, exist_ok=True)
    json.dump(d006_exact(out, ref), open(os.path.join(out, "compare", "d006_exact.json"), "w"), indent=1)
    if len(sys.argv) > 3 and sys.argv[3] == "--d006-only":
        return
    for inp in INPUTS:
        S = {name: load(out, ref, m, inp, VARS) for name, m in
             (("Fortran", "F"), ("SIMC++ default", "default"), ("SIMC++ all corrections off", "alloff"))}
        overlay(os.path.join(figdir, f"{inp}_overlay.pdf"), f"{inp}: 2e6 events per sample (6 runs pooled)", S, "Fortran")
        print("figure", inp, {k: v[2] for k, v in S.items()}, flush=True)


if __name__ == "__main__":
    main()
