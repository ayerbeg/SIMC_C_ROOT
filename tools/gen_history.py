#!/usr/bin/env python3
"""Generate the tables of the user-manual appendix "Changes relative to Fortran SIMC" (task HIST.1).

Source: docs/common/history.csv (one row per behaviour change; the column rules are in its header comment).
Targets (only the text between the GENERATED markers is rewritten; the prose around them is hand-edited):
  docs/manual/markdown/user/CHANGES_FROM_FORTRAN.md   <!-- BEGIN GENERATED: name --> ... <!-- END GENERATED: name -->
  docs/manual/latex/user/CHANGES_FROM_FORTRAN.tex     % BEGIN GENERATED: name ... % END GENERATED: name
  blocks: counts, changes, kept.

Usage:
  python3 -I tools/gen_history.py [--source-root DIR]           rewrite the generated blocks
  python3 -I tools/gen_history.py [--source-root DIR] --check   exit 1 if a block is out of date or a row is invalid;
                                                                 inside a git work tree also check that every commit
                                                                 exists, that its date is the row's date, that the
                                                                 row's release is the first release tag containing it
                                                                 ("dev" when none does), and the chronological order.
Standard library only; the LaTeX escaping is the one of tools/md2latex.py.
"""
import argparse
import csv
import os
import re
import subprocess
import sys

TYPES = {  # type -> label shown in the tables
    'fix': 'fix', 'default': 'default', 'input': 'input', 'output': 'output', 'feature': 'feature',
    'compat': 'compat', 'kept': 'kept', 'release': 'release'}
MODES = {'default', 'compat', 'both', 'new'}
TYPE_ORDER = ['fix', 'default', 'input', 'output', 'feature', 'compat', 'kept']
TYPE_TITLE = {'fix': 'physics/numerics and report corrections', 'default': 'default-mode choices',
              'input': 'refused or validated inputs', 'output': 'output additions and changes',
              'feature': 'SIMC++-native features', 'compat': 'changes of --fortran-compat',
              'kept': 'Fortran behaviours kept on purpose'}
MD = 'docs/manual/markdown/user/CHANGES_FROM_FORTRAN.md'
TEX = 'docs/manual/latex/user/CHANGES_FROM_FORTRAN.tex'
CSV = 'docs/common/history.csv'


def load(root):
    with open(os.path.join(root, CSV), encoding='utf-8') as f:
        lines = [l for l in f if not l.startswith('#')]
    rows = list(csv.DictReader(lines))
    errors = []
    releases = [r for r in rows if r['type'] == 'release']
    names = [r['release'] for r in releases]
    for i, r in enumerate(rows, 1):
        where = 'row %d (%s)' % (i, r.get('id'))
        if None in r or any(v is None for v in r.values()):
            errors.append('%s: wrong number of columns' % where)
            continue
        if r['type'] not in TYPES:
            errors.append('%s: unknown type %r' % (where, r['type']))
        if r['release'] not in names:
            errors.append('%s: release %r has no row of type release' % (where, r['release']))
        if r['type'] != 'release':
            if r['modes'] not in MODES:
                errors.append('%s: modes %r not in %s' % (where, r['modes'], sorted(MODES)))
            if not r['change'] or not r['effect'] or not r['task']:
                errors.append('%s: change, effect and task are required' % where)
            if not re.fullmatch(r'\d{4}-\d\d-\d\d', r['date']):
                errors.append('%s: date %r is not YYYY-MM-DD' % (where, r['date']))
            if r['commit'] != 'n/a' and not re.fullmatch(r'[0-9a-f]{7,40}', r['commit']):
                errors.append('%s: commit %r is not a short hash or n/a' % (where, r['commit']))
    return rows, releases, errors


# ---------------------------------------------------------------------------------------------------- git checks
def git(root, *args):
    return subprocess.run(['git', '-C', root] + list(args), capture_output=True, text=True)


def git_checks(root, rows, releases):
    if git(root, 'rev-parse', '--is-inside-work-tree').returncode != 0:
        return [], 'not a git work tree: commit/date/release checks skipped'
    errors = []
    order = {h: i for i, h in enumerate(git(root, 'rev-list', '--reverse', 'HEAD').stdout.split())}
    tags = [r['release'] for r in releases if r['release'] != 'dev']
    tag_commit = {}
    for t in tags:
        p = git(root, 'rev-parse', t + '^{commit}')
        if p.returncode != 0:
            return [], 'release tag %s not in this clone (fetch the tags): git checks skipped' % t
        else:
            tag_commit[t] = p.stdout.strip()
    for r in releases:
        if r['release'] in tag_commit and r['commit'] and not tag_commit[r['release']].startswith(r['commit']):
            errors.append('release %s: tag is on %s, row says %s' % (r['release'], tag_commit[r['release']][:7],
                                                                    r['commit']))
    last = {}
    for r in rows:
        if r['type'] == 'release' or r['commit'] == 'n/a':
            continue
        where = '%s (%s)' % (r['id'], r['commit'])
        p = git(root, 'rev-parse', '--verify', '-q', r['commit'] + '^{commit}')
        if p.returncode != 0:
            errors.append('%s: commit not found' % where)
            continue
        full = p.stdout.strip()
        date = git(root, 'log', '-1', '--format=%ad', '--date=short', full).stdout.strip()
        if date != r['date']:
            errors.append('%s: date %s, git says %s' % (where, r['date'], date))
        first = 'dev'
        for t in tags:   # tags are listed oldest first
            if t in tag_commit and git(root, 'merge-base', '--is-ancestor', full, tag_commit[t]).returncode == 0:
                first = t
                break
        if first != r['release']:
            errors.append('%s: release %s, but it first shipped in %s' % (where, r['release'], first))
        key = (r['type'] == 'kept', r['release'])
        if full in order:
            if order[full] < last.get(key, -1):
                errors.append('%s: not in chronological (git) order inside %s' % (where, r['release']))
            last[key] = order[full]
    return errors, None


# ---------------------------------------------------------------------------------------------------- rendering
def md_cell(s):
    return s.replace('|', '\\|')


def tex_inline(s):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from md2latex import esc_text, esc_code  # noqa: E402  (same escaping as the converted chapters)
    out = []
    for i, part in enumerate(re.split(r'`([^`]*)`', s)):
        if i % 2:
            out.append(r'\code{%s}' % esc_code(part))
        else:
            segs = re.split(r'\*\*(.*?)\*\*', part)
            out.append(''.join(r'\textbf{%s}' % esc_text(x) if j % 2 else esc_text(x) for j, x in enumerate(segs)))
    return ''.join(out)


def origin(r, tex=False):
    parts = [r['task'], r['date'], r['commit']]
    if tex:
        return r'%s\newline %s\newline \code{%s}' % tuple(tex_inline(p) if k < 2 else p for k, p in enumerate(parts))
    return '%s, %s, `%s`' % tuple(parts)


def release_title(rel):
    if rel['release'] == 'dev':
        return 'Unreleased (branch dev)', rel['change']
    return '%s (tag on %s, %s)' % (rel['release'], rel['commit'], rel['date']), rel['change']


def counts_block(rows, releases, tex):
    rel_names = [r['release'] for r in releases]
    head = ['type'] + [n.split('-')[0] for n in rel_names] + ['total']
    body = []
    for t in TYPE_ORDER:
        c = [sum(1 for r in rows if r['type'] == t and r['release'] == n) for n in rel_names]
        body.append(['%s (%s)' % (t, TYPE_TITLE[t])] + [str(x) for x in c] + [str(sum(c))])
    tot = [sum(1 for r in rows if r['type'] != 'release' and r['release'] == n) for n in rel_names]
    body.append(['all rows'] + [str(x) for x in tot] + [str(sum(tot))])
    if not tex:
        out = ['| ' + ' | '.join(head) + ' |', '|' + '---|' * len(head)]
        out += ['| ' + ' | '.join(b) + ' |' for b in body]
        return '\n'.join(out)
    n = len(head)
    spec = r'>{\raggedright\arraybackslash}p{\dimexpr 0.46\linewidth-2\tabcolsep\relax}' + \
        r'>{\raggedleft\arraybackslash}p{\dimexpr %.3f\linewidth-2\tabcolsep\relax}' % (0.52 / (n - 1)) * (n - 1)
    th = ' & '.join(r'\simcth{%s}' % tex_inline(h) for h in head)
    out = [r'\begin{simctable}{small}{%d}{%s}' % (n, spec), r'\caption{Rows of the history tables per type and release}\\%',
           r'\toprule\rowcolor{simchead}%s \\\midrule\endfirsthead' % th,
           r'\multicolumn{%d}{@{}l}{\simccontinued}\\\toprule\rowcolor{simchead}%s \\\midrule\endhead' % (n, th),
           r'\midrule\multicolumn{%d}{r@{}}{\simccontinues}\\\endfoot' % n, r'\bottomrule\endlastfoot']
    for b in body:
        out.append(' & '.join(tex_inline(x) for x in b) + r' \\')
    out.append(r'\end{simctable}')
    return '\n'.join(out)


def changes_block(rows, releases, tex):
    cols_md = ['id', 'type', 'what changed', 'modes', 'user-visible effect', 'origin (task, date, commit)']
    if not tex:
        out = ['| ' + ' | '.join(cols_md) + ' |', '|' + '---|' * len(cols_md)]
        for rel in releases:
            title, desc = release_title(rel)
            sel = [r for r in rows if r['release'] == rel['release'] and r['type'] not in ('release', 'kept')]
            out.append('| **%s** | | %s | | | |' % (md_cell(title), md_cell(desc)))
            if not sel:
                out.append('| | | (no change) | | | |')
            for r in sel:
                out.append('| %s | %s | %s | %s | %s | %s |' % (md_cell(r['id']), TYPES[r['type']], md_cell(r['change']),
                                                             r['modes'], md_cell(r['effect']), md_cell(origin(r))))
        return '\n'.join(out)
    w = [0.10, 0.085, 0.29, 0.085, 0.25, 0.13]
    spec = ''.join(r'>{\raggedright\arraybackslash}p{\dimexpr %.3f\linewidth-2\tabcolsep\relax}' % x for x in w)
    th = ' & '.join(r'\simcth{%s}' % c for c in cols_md[:5] + ['origin'])
    n = len(w)
    out = [r'\begin{simctable}{footnotesize}{%d}{%s}' % (n, spec),
           r'\caption{Changes relative to Fortran SIMC, by release (chronological)}\label{tab:history-changes}\\%',
           r'\toprule\rowcolor{simchead}%s \\\midrule\endfirsthead' % th,
           r'\multicolumn{%d}{@{}l}{\simccontinued}\\\toprule\rowcolor{simchead}%s \\\midrule\endhead' % (n, th),
           r'\midrule\multicolumn{%d}{r@{}}{\simccontinues}\\\endfoot' % n, r'\bottomrule\endlastfoot']
    for rel in releases:
        title, desc = release_title(rel)
        sel = [r for r in rows if r['release'] == rel['release'] and r['type'] not in ('release', 'kept')]
        out.append(r'\rowcolor{simcblue!18}\multicolumn{%d}{@{}p{\dimexpr\linewidth\relax}@{}}{\textbf{%s}: %s} \\' %
                   (n, tex_inline(title), tex_inline(desc)))
        if not sel:
            out.append(r'\multicolumn{%d}{@{}l@{}}{(no change)} \\' % n)
        for r in sel:
            out.append(' & '.join([tex_inline(r['id']), TYPES[r['type']], tex_inline(r['change']), r['modes'],
                                   tex_inline(r['effect']), origin(r, True)]) + r' \\')
    out.append(r'\end{simctable}')
    return '\n'.join(out)


def kept_block(rows, releases, tex):
    sel = [r for r in rows if r['type'] == 'kept']
    cols = ['id', 'Fortran behaviour kept (both modes)', 'who is affected', 'documented (task, date, commit, release)']
    if not tex:
        out = ['| ' + ' | '.join(cols) + ' |', '|' + '---|' * len(cols)]
        for r in sel:
            out.append('| %s | %s | %s | %s, %s |' % (md_cell(r['id']), md_cell(r['change']), md_cell(r['effect']),
                                                    md_cell(origin(r)), r['release']))
        return '\n'.join(out)
    w = [0.11, 0.42, 0.29, 0.15]
    spec = ''.join(r'>{\raggedright\arraybackslash}p{\dimexpr %.3f\linewidth-2\tabcolsep\relax}' % x for x in w)
    th = ' & '.join(r'\simcth{%s}' % c for c in ['id', 'Fortran behaviour kept (both modes)', 'who is affected',
                                                  'documented'])
    n = len(w)
    out = [r'\begin{simctable}{footnotesize}{%d}{%s}' % (n, spec),
           r'\caption{Known Fortran behaviours kept on purpose}\label{tab:history-kept}\\%',
           r'\toprule\rowcolor{simchead}%s \\\midrule\endfirsthead' % th,
           r'\multicolumn{%d}{@{}l}{\simccontinued}\\\toprule\rowcolor{simchead}%s \\\midrule\endhead' % (n, th),
           r'\midrule\multicolumn{%d}{r@{}}{\simccontinues}\\\endfoot' % n, r'\bottomrule\endlastfoot']
    for r in sel:
        out.append(' & '.join([tex_inline(r['id']), tex_inline(r['change']), tex_inline(r['effect']),
                               origin(r, True) + r'\newline ' + tex_inline(r['release'].split('-')[0])]) + r' \\')
    out.append(r'\end{simctable}')
    return '\n'.join(out)


BLOCKS = {'counts': counts_block, 'changes': changes_block, 'kept': kept_block}


def fill(text, tex, rows, releases, path):
    for name, fn in BLOCKS.items():
        if tex:
            b, e = '%% BEGIN GENERATED: %s' % name, '%% END GENERATED: %s' % name
        else:
            b, e = '<!-- BEGIN GENERATED: %s -->' % name, '<!-- END GENERATED: %s -->' % name
        pat = re.compile(re.escape(b) + r'.*?' + re.escape(e), re.S)
        if not pat.search(text):
            raise SystemExit('%s: markers of block %r not found' % (path, name))
        body = fn(rows, releases, tex)
        note = ('% generated by tools/gen_history.py from docs/common/history.csv: do not edit by hand' if tex else
                '<!-- generated by tools/gen_history.py from docs/common/history.csv: do not edit by hand -->')
        text = pat.sub(lambda m: '%s\n%s\n%s\n%s' % (b, note, body, e), text)
    return text


def main(argv):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--source-root', default=os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    ap.add_argument('--check', action='store_true')
    a = ap.parse_args(argv)
    rows, releases, errors = load(a.source_root)
    if a.check:
        gerr, note = git_checks(a.source_root, rows, releases)
        errors += gerr
        if note:
            print('gen_history: ' + note)
    if errors:
        print('\n'.join('gen_history: ' + e for e in errors))
        return 1
    stale = []
    for rel, tex in ((MD, False), (TEX, True)):
        path = os.path.join(a.source_root, rel)
        with open(path, encoding='utf-8') as f:
            old = f.read()
        new = fill(old, tex, rows, releases, rel)
        if new != old:
            if a.check:
                stale.append(rel)
            else:
                with open(path, 'w', encoding='utf-8') as f:
                    f.write(new)
                print('gen_history: wrote ' + rel)
    if stale:
        print('gen_history: out of date (run python3 -I tools/gen_history.py): ' + ', '.join(stale))
        return 1
    n = sum(1 for r in rows if r['type'] != 'release')
    print('gen_history: %d rows OK' % n)
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
