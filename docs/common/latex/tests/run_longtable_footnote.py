#!/usr/bin/env python3
"""run_longtable_footnote.py - CTest docs_latex_longtable_footnote (DOCFIX.1): a longtable that breaks across a page
carrying a footnote must compile, with both document classes (simcpp.cls of the books, simcnote.cls of the physics
notes).

usage: run_longtable_footnote.py --source-root DIR --build-dir DIR [--timeout S] [--control-timeout S] [--no-control]

For each class: xelatex on docs/common/latex/tests/longtable_footnote.tex with a time limit (default 120 s); it must
finish without error, give at least 2 pages, with the footnote and the first rows of the table on page 1 and more
rows on page 2 (so the table really breaks on the footnote page). Control run (simcpp only, unless --no-control): the
same document with the former \\footnoterule must still hang (killed after --control-timeout, default 15 s); if it
does not, the reproducer no longer exercises the bug (e.g. a changed longtable.sty) and a WARNING is printed (not a
failure). Exit 0 pass, 1 fail, 77 xelatex not installed (CTest SKIP).
"""
import argparse
import os
import re
import shutil
import subprocess
import sys
import time

SKIP = 77


def xelatex(exe, tex, outdir, jobname, preamble, env, timeout):
    """Run xelatex once; returns (status, seconds, output). status: 'ok', 'error', 'timeout'."""
    for ext in ('.aux', '.toc', '.out', '.log', '.pdf'):
        p = os.path.join(outdir, jobname + ext)
        if os.path.exists(p):
            os.remove(p)
    cmd = [exe, '-interaction=nonstopmode', '-halt-on-error', '-jobname', jobname, '-output-directory', outdir,
           preamble + r'\input{' + tex + '}']
    t0 = time.monotonic()
    try:
        r = subprocess.run(cmd, cwd=outdir, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                           errors='replace', timeout=timeout)
    except subprocess.TimeoutExpired as e:
        out = e.stdout if isinstance(e.stdout, str) else (e.stdout or b'').decode('utf-8', 'replace')
        return 'timeout', time.monotonic() - t0, out
    return ('ok' if r.returncode == 0 else 'error'), time.monotonic() - t0, r.stdout


def page_texts(pdf):
    tool = shutil.which('pdftotext')
    if not tool:
        return None
    r = subprocess.run([tool, '-layout', pdf, '-'], stdout=subprocess.PIPE, text=True, errors='replace')
    return r.stdout.split('\f')


def main(argv):
    ap = argparse.ArgumentParser()
    ap.add_argument('--source-root', required=True)
    ap.add_argument('--build-dir', required=True)
    ap.add_argument('--timeout', type=float, default=120.0)
    ap.add_argument('--control-timeout', type=float, default=15.0)
    ap.add_argument('--no-control', action='store_true')
    a = ap.parse_args(argv[1:])
    exe = shutil.which('xelatex')
    if not exe:
        print('run_longtable_footnote: xelatex not found (SKIP)')
        return SKIP
    root = os.path.abspath(a.source_root)
    bdir = os.path.abspath(a.build_dir)
    os.makedirs(bdir, exist_ok=True)
    tex = os.path.join(root, 'docs', 'common', 'latex', 'tests', 'longtable_footnote.tex')
    env = dict(os.environ)
    env['TEXINPUTS'] = os.pathsep.join([os.path.join(root, 'docs', 'physics', 'latex'),
                                        os.path.join(root, 'docs', 'common', 'latex') + '//',
                                        os.path.join(root, 'docs', 'common', 'figures'), bdir, ''])
    env['max_print_line'] = '1000'
    failures = []
    for cls in ('simcpp', 'simcnote'):
        job = 'longtable_footnote_' + cls
        st, sec, out = xelatex(exe, tex, bdir, job, r'\def\simcreproclass{%s}' % cls, env, a.timeout)
        if st != 'ok':
            tail = '\n'.join(out.splitlines()[-15:])
            failures.append(f'{cls}: xelatex {"did not finish within %.0f s (hang)" % a.timeout if st == "timeout" else "failed"}'
                            f'\n{tail}')
            continue
        pages = page_texts(os.path.join(bdir, job + '.pdf'))
        msg = f'{cls}: compiled in {sec:.1f} s'
        if pages is not None:
            pages = [p for p in pages if p.strip()]
            ok = (len(pages) >= 2 and 'FOOTNOTE-MARKER' in pages[0] and 'row-001' in pages[0]
                  and re.search(r'row-0\d\d', pages[1]) is not None)
            if not ok:
                failures.append(f'{cls}: the reproducer does not break the table on the footnote page '
                                f'({len(pages)} pages)')
                continue
            msg += f', {len(pages)} pages, footnote and table start on page 1, table continues on page 2'
        print('run_longtable_footnote: ' + msg)
    if not a.no_control:
        st, sec, _ = xelatex(exe, tex, bdir, 'longtable_footnote_control', r'\def\simcreproclass{simcpp}\def\simcreproold{}',
                             env, a.control_timeout)
        if st == 'timeout':
            print(f'run_longtable_footnote: control (former \\footnoterule) hangs as expected '
                  f'(killed after {a.control_timeout:.0f} s)')
        else:
            print(f'run_longtable_footnote: WARNING: control (former \\footnoterule) did not hang ({st}, {sec:.1f} s): '
                  'the reproducer may no longer exercise the longtable/footnote loop')
    for f in failures:
        print('run_longtable_footnote: FAIL: ' + f)
    return 1 if failures else 0


if __name__ == '__main__':
    sys.exit(main(sys.argv))
