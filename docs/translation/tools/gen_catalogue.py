#!/usr/bin/env python3
"""Generate docs/translation/markdown/06_catalogue.md: the catalogue of every Fortran bug, quirk and deliberate deviation, in one
uniform table, from the per-Category tables of docs/translation/markdown/FORTRAN_DIFFERENCES.md (sections 2-6, the single source that the code
comments and the tests cite), plus a cross-check against the finding ids of project_control/DECISIONS.md.

Usage: gen_catalogue.py [--differences FILE] [--decisions FILE] [--out FILE]
Defaults: docs/translation/markdown/FORTRAN_DIFFERENCES.md, $SIMC_DECISIONS or <source>/../../project_control/DECISIONS.md (the project
layout), docs/translation/markdown/06_catalogue.md.
Do not edit 06_catalogue.md by hand: edit FORTRAN_DIFFERENCES.md and re-run this script.
"""
import argparse
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.normpath(os.path.join(HERE, "..", "..", ".."))

# section heading prefix -> Category (see "How to update an entry" at the top of FORTRAN_DIFFERENCES.md). Roles: id, loc, beh, def, eff, extra
SECTIONS = [
    ("## 2.", "A"), ("### Category A-NP", "A-NP"), ("## 3.", "C"), ("## 4.", "B"), ("## 5.", "D"), ("## 6.", "DEV"),
]
CLASS_TEXT = {
    "A": "clear Fortran bug: corrected by default, Fortran kept with --fortran-compat",
    "A-NP": "clear bug in a path that was not ported (fix when porting)",
    "B": "ambiguous, maybe intended: Fortran kept in both modes (expert list)",
    "C": "open question with the user (acceptance mode): Fortran kept in both modes",
    "D": "faithful Fortran behaviour, not a bug: kept in both modes",
    "DEV": "deliberate design deviation of SIMC++ (not a Fortran bug): SIMC++ behaviour in both modes",
}


def split_row(line):
    """Split a Markdown table row on '|' outside code spans."""
    cells, cur, tick = [], "", False
    s = line.strip()
    if s.startswith("|"):
        s = s[1:]
    if s.endswith("|"):
        s = s[:-1]
    i = 0
    while i < len(s):
        c = s[i]
        if c == "`":
            tick = not tick
        if c == "\\" and i + 1 < len(s) and s[i + 1] == "|":
            cur += "\\|"
            i += 2
            continue
        if c == "|" and tick:
            cur += "\\|"   # GitHub tables need the escape even inside a code span (P15.D5)
            i += 1
            continue
        if c == "|" and not tick:
            cells.append(cur.strip())
            cur = ""
        else:
            cur += c
        i += 1
    cells.append(cur.strip())
    return cells


# The id cell of FORTRAN_DIFFERENCES.md is "<project ids> <short name>[, annotations]". The catalogue shows the short
# name first and the project ids in the last column (docs/common/STYLE_GUIDE.md R2: identifiers only in the id column).
ID_TOK = r"(?:D-\d{3}|U-[A-Z]+\d*|P\d+\.[0-9A-Z]+[a-z]?|MSC\.\d+[a-z]?|PHYS\.\w+|[FGTSQRWP]\d+[a-z]?(?:-[FGTSQRWP]?\d+)?)"
ID_LEAD = re.compile(r"^(%s(?:\s*(?:/|,|\s)\s*%s)*)\s*" % (ID_TOK, ID_TOK))


def split_id(cell):
    """Return (short name, project ids, upstream fix commit or None, retired flag) of an id cell."""
    s = cell.replace("**", "").strip()
    notes, upstream, retired = [], None, False
    m = re.search(r",? fixed upstream in ([0-9a-f]{7}) \(([^)]*)\)", s)
    if m:
        upstream = m.group(1)
        notes.append(m.group(2).split(";")[0].strip())
        s = s[:m.start()] + s[m.end():]
    m = re.search(r" \(retired, (D-\d{3})\)", s)
    if m:
        retired = True
        notes.append(m.group(1))
        s = s[:m.start()] + s[m.end():]
    m = re.search(r", re-classified (D-\d{3}) \(was Category B\)", s)
    if m:
        notes.append("re-classified " + m.group(1))
        s = s[:m.start()] + s[m.end():]
    m = re.search(r" \((MSC\.\w+)\)", s)
    if m:
        notes.append(m.group(1))
        s = s[:m.start()] + s[m.end():]
    m = re.search(r" \(([0-9a-f]{7})\)", s)          # an upstream commit named in the id: shown in chapter 7 instead
    if m:
        s = s[:m.start()] + s[m.end():]
    ids = ""
    m = ID_LEAD.match(s)
    if m and m.group(1).strip():
        ids = m.group(1).strip()
        s = s[m.end():]
    # code-like words (with '.', '_' or '%') as code spans, so that the narrow name column can break inside them
    name = " ".join("`%s`" % w if re.search(r"[._%]", w) and "`" not in w else w for w in s.split())
    return name, ", ".join([x for x in [ids] + notes if x]), upstream, retired


def parse(diff_path):
    text = open(diff_path, encoding="utf-8").read().split("\n")
    rows, cls, header = [], None, None
    for line in text:
        if line.startswith("#"):
            cls = None
            for pre, c in SECTIONS:
                if line.startswith(pre):
                    cls = c
            header = None
            continue
        if cls is None or not line.startswith("|"):
            continue
        cells = split_row(line)
        if header is None:
            header = [h.lower() for h in cells]
            continue
        if set(line.replace("|", "").strip()) <= set("-: "):
            continue
        d = dict(zip(header, cells))
        rows.append((cls, header, d))
    return rows


def norm(cls, header, d):
    """One catalogue item: (name, ids, location, Fortran behaviour, default mode, compat mode, effect, last column,
    upstream fix commit)."""
    g = lambda *keys: next((d[k] for k in d if any(k.startswith(x) for x in keys)), "")
    name, ids, upstream, retired = split_id(g("id"))
    loc = g("fortran")
    if cls == "A":
        compat = "Fortran (original behaviour)"
        if upstream:   # the followed SIMC (October 2026) has the upstream fix: compat mode reproduces it
            compat = "fixed in SIMC (October 2026): same as the default mode"
        if retired:    # the row applied only to the removed SIMC (January 2026) tree layout
            compat = "retired with the SIMC (January 2026) tree layout"
        return name, ids, loc, g("original", "bug"), g("c++ default", "c++ now"), compat, g("effect", "to do"), \
            g("test"), upstream
    if cls == "A-NP":
        return name, ids, loc, g("bug"), g("c++ now"), "-", g("to do"), "", upstream
    if cls == "C":
        return name, ids, loc, g("behaviour"), "Fortran kept", "Fortran kept", g("effect"), g("marker"), upstream
    if cls == "B":
        return name, ids, loc, g("behaviour"), "Fortran kept", "Fortran kept", g("effect"), "Question: " + g("question"), \
            upstream
    if cls == "D":
        return name, ids, loc, g("behaviour"), "kept", "kept", "", g("why"), upstream
    return name, ids, loc, "", g("simc++"), g("simc++"), "", "", upstream


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--differences", default=os.path.join(SRC, "docs", "translation", "markdown", "FORTRAN_DIFFERENCES.md"))
    ap.add_argument("--decisions", default=os.environ.get(
        "SIMC_DECISIONS", os.path.join(SRC, "..", "..", "project_control", "DECISIONS.md")))
    ap.add_argument("--out", default=os.path.join(SRC, "docs", "translation", "markdown", "06_catalogue.md"))
    a = ap.parse_args()
    rows = parse(a.differences)
    items = [(cls,) + norm(cls, h, d) for cls, h, d in rows]
    # item = (cls, name, ids, loc, behaviour, default, compat, effect, last, upstream)
    counts = {}
    for it in items:
        counts[it[0]] = counts.get(it[0], 0) + 1

    o = []
    o.append("# 6. Catalogue of Fortran bugs, quirks and deviations (generated)\n")
    o.append("This chapter lists every place where SIMC++ behaves differently from the Fortran SIMC, and every place where "
             "it keeps a Fortran behaviour that looks odd. A **finding** is one such place. Each finding is in one "
             "**Category**, which says whether it is a clear bug, an open question, or a faithful oddity. The **default "
             "mode** is a normal SIMC++ run: it corrects the clear Fortran bugs. The **compat mode** (option "
             "`--fortran-compat`) switches every correction off and reproduces the Fortran exactly.\n")
    o.append("The tables are generated by `docs/translation/tools/gen_catalogue.py` from the Category tables of "
             "[FORTRAN_DIFFERENCES.md](FORTRAN_DIFFERENCES.md) (its §2-§6), which is the single source that the code "
             "comments and the `fortran_diff` tests cite. Do not edit this chapter by hand. The measured effect of the "
             "corrections on complete runs, per reaction, is in FORTRAN_DIFFERENCES.md §7-§17.\n")
    o.append("A file:line is a line of SIMC (October 2026), the Fortran version that SIMC++ follows, unless another "
             "version is written after the file name.\n")
    o.append("## 6.1 Categories\n")
    o.append("| Category | meaning | entries |\n|---|---|---|")
    for c in ("A", "A-NP", "B", "C", "D", "DEV"):
        o.append("| %s | %s | %d |" % (c, CLASS_TEXT[c], counts.get(c, 0)))
    o.append("\nColumns of the tables: a short name of the finding; the Fortran location (file:line); what the Fortran "
             "does; what SIMC++ does in the default mode and in the compat mode; the effect on the outputs; the test "
             "that shows both behaviours (Category A), the question for an expert (Category B), the code marker "
             "(Category C) or the reason the behaviour is kept (Category D); and last the project identifier. The "
             "identifier is the key of the finding in FORTRAN_DIFFERENCES.md and in the code comments (`D-xxx` is the "
             "project decision, `Fn`, `Gn`, `Tn` ... the finding within it).\n")
    o.append("## 6.2 The catalogue\n")
    titles = {"A": "Category A: clear Fortran bugs (corrected by default)", "A-NP": "Category A-NP: clear bugs in paths not ported",
              "B": "Category B: ambiguous, kept (the expert list)", "C": "Category C: acceptance mode (open)",
              "D": "Category D: faithful quirks (kept)", "DEV": "Category DEV: deliberate design deviations"}
    n = 0
    for c in ("A", "A-NP", "B", "C", "D", "DEV"):
        sel = [it for it in items if it[0] == c]
        if not sel:
            continue
        o.append("### %s\n" % titles[c])
        if c == "DEV":
            o.append("| # | finding | Fortran | SIMC++ (both modes) | id |\n|---|---|---|---|---|")
            for it in sel:
                n += 1
                o.append("| %d | %s | %s | %s | %s |" % (n, it[1], it[3], it[5], it[2]))
        elif c == "D":
            o.append("| # | finding | Fortran location | Fortran behaviour (kept in both modes) | why kept | id |\n"
                     "|---|---|---|---|---|---|")
            for it in sel:
                n += 1
                o.append("| %d | %s | %s | %s | %s | %s |" % (n, it[1], it[3], it[4], it[8], it[2]))
        else:
            o.append("| # | finding | Fortran location | Fortran behaviour | default mode | compat mode | "
                     "effect | %s | id |\n|---|---|---|---|---|---|---|---|---|" % ("test" if c == "A" else "question / marker"))
            for it in sel:
                n += 1
                o.append("| %d | %s | %s | %s | %s | %s | %s | %s | %s |" % (n, it[1], it[3], it[4], it[5], it[6], it[7],
                                                                         it[8], it[2]))
        o.append("")

    # the expert list
    o.append("## 6.3 The expert list\n")
    o.append("The Category B findings are the open physics questions for the user and an expert. Each keeps the Fortran "
             "behaviour in both modes. Two more questions belong to the same list: the acceptance mode (Category C), "
             "and the weight of the Delta-region reaction, which contains no cross section. Together they are the "
             "questions the translation could not answer.\n")
    o.append("| finding | Fortran location | question | id |\n|---|---|---|---|")
    for it in items:
        if it[0] == "B":
            o.append("| %s | %s | %s | %s |" % (it[1], it[3], it[8].replace("Question: ", ""), it[2]))
    o.append("")

    # cross-check with DECISIONS.md
    o.append("## 6.4 Cross-check with the decisions\n")
    cat = "\n".join(" ".join(str(x) for x in it[1:] if x) for it in items) + "\n" + open(a.differences, encoding="utf-8").read()
    if os.path.exists(a.decisions):
        dec = open(a.decisions, encoding="utf-8").read()
        blocks = re.split(r"^## (D-\d{3})", dec, flags=re.M)
        missing, checked = [], 0
        for k in range(1, len(blocks), 2):
            did, body = blocks[k], blocks[k + 1]
            if "finding" not in body.lower() and "class a" not in body.lower() and "category a" not in body.lower() and "quirk" not in body.lower():
                continue
            ids = sorted(set(re.findall(r"\b([FGTRS]\d{1,2}[a-z]?)\b", body)), key=lambda x: (x[0], int(re.sub(r"\D", "", x))))
            for fid in ids:
                checked += 1
                pat = re.compile(re.escape(did) + r"[^|\n]{0,40}\b" + re.escape(fid) + r"\b")
                alt = re.compile(r"\b" + re.escape(fid) + r"\b")
                if not pat.search(cat):
                    # the id may be listed under a range (F10-F12) or a combined id (F3/F9)
                    near = [l for l in cat.split("\n") if did in l and alt.search(l)]
                    if not near:
                        missing.append((did, fid))
        o.append("The project recorded every finding in a numbered decision of its decision log (`D-xxx`). Each finding "
                 "number (`F`, `G`, `T`, `R` or `S` followed by a number) that a decision about findings names was "
                 "searched in FORTRAN_DIFFERENCES.md together with the decision number: %d finding numbers checked, %d "
                 "without an entry of their own.\n" % (checked, len(missing)))
        if missing:
            o.append("Finding numbers without an entry of their own. Most are findings that only needed documentation "
                     "(Category D) and are described in the decision itself. The others belong to a provisional numbering "
                     "that a later decision replaced (the R numbers of the rho findings became F numbers).\n")
            o.append("| decision | finding ids |\n|---|---|")
            byd = {}
            for d_, f_ in missing:
                byd.setdefault(d_, []).append(f_)
            for d_ in sorted(byd):
                o.append("| %s | %s |" % (d_, ", ".join(byd[d_])))
            o.append("")
    else:
        o.append("(DECISIONS.md not found: cross-check skipped.)\n")
    # the findings fixed by upstream SIMC between SIMC (January 2026) and SIMC (October 2026)
    fixed = [it for it in items if it[9]]
    o.append("## 6.5 Findings fixed upstream\n")
    o.append("Upstream SIMC fixed some findings itself between SIMC (January 2026) and SIMC (October 2026). They keep "
             "their Category. The compat mode reproduces SIMC (October 2026), so it has the upstream fix too (chapter 7). "
             "The last-but-one column names the upstream commit of the fix.\n")
    o.append("| finding | Category | Fortran location | upstream commit of the fix | id |\n|---|---|---|---|---|")
    for it in fixed:
        o.append("| %s | %s | %s | %s | %s |" % (it[1], it[0], it[3], it[9], it[2]))
    o.append("")

    with open(a.out, "w", encoding="utf-8") as f:
        f.write("\n".join(o) + "\n")
    print("wrote %s: %d entries (%s)" % (a.out, len(items), ", ".join("%s %d" % kv for kv in sorted(counts.items()))))


if __name__ == "__main__":
    sys.exit(main())
