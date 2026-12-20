#!/usr/bin/env python3
"""md2latex.py - optional helper: convert the Markdown edition of the SIMC++ books into LaTeX (tasks P15.D5, P15.D6).

usage: md2latex.py --source-root DIR --book NAME [--book NAME ...]
                   (--write-sources [--chapter FILE.md ...] [--skeleton] | --generated OUTDIR | --check)

Each book has two editable editions: Markdown (docs/manual/markdown/{user,developer}, docs/translation/markdown) and
LaTeX (docs/manual/latex, docs/translation/latex; committed). This script was used once to create the LaTeX chapters
and can re-synchronise a chapter after a large change of its Markdown text:
  --write-sources  rewrites <latex_dir>/<chapter_dir>/<name>.tex for every chapter of the book (or only the --chapter
                   files), from the Markdown. THIS OVERWRITES HAND EDITS of those .tex files: compare with git diff and
                   re-apply them. --skeleton also rewrites the book's main file <latex_dir>/<NAME>.tex.
  --generated DIR  writes the build-time inputs (used by tools/build_docs_pdf.py): simcpp_version.tex (git describe,
                   commit date) and, for the translation report, <NAME>_dashboard.tex (numbers read from the catalogue,
                   the routine map and the validation chapter).
  --check          converts in memory and reports the errors only.
The book manifest is docs/common/latex/books.json (Markdown dir, LaTeX dir, parts, chapters, appendices, front matter).

Supported Markdown (GitHub flavour, the subset used by the manuals):
  ATX headings (# .. ####), paragraphs, **strong**, *emphasis*, _emphasis_, `code spans`, backslash escapes,
  fenced code blocks (``` or ~~~, optional language: bash/sh/console -> command box, cpp/c++/cmake/json -> coloured
  listing, none -> plain listing), bullet and numbered lists (nested), pipe tables (alignment row; `\\|` escapes;
  <br> inside cells), block quotes, callouts (`> **Note:**`, `> **Tip:**`, `> **Warning:**`, `> **Legacy SIMC:**`),
  links (same chapter / other chapter of the book -> \\hyperref; other files -> text + footnote with the path;
  http(s) -> \\href), images (`![caption](../figures/x.png)` alone in a paragraph -> numbered figure; a figure whose
  TikZ source docs/{manual,translation}/figures/x.tex exists is included as the PDF built from it), autolinks <http://...>,
  inline <br>, HTML comments (`<!-- from: path -->` -> "source" caption of the next listing,
  `<!-- abstract: text -->` -> chapter abstract; other comments are invisible on GitHub and are skipped),
  horizontal rules.
  Chapter abstract: the `<!-- abstract: -->` comment if present, else the first paragraph after the chapter title.
  The parameter reference (tables with the header Name | Units | Default | Meaning | Used by) is typeset as reference
  entries with index entries; parameters, command-line options (`--x`) and the classes of include/simc are indexed.
Anything else (setext headings, raw HTML blocks or tags, reference-style links, footnotes, a table row with the wrong
number of cells, a link to a missing file or heading, ...) is an error: every error is printed as file:line: message
and the exit status is 1.  Nothing is dropped silently.
"""
import argparse
import json
import os
import re
import subprocess
import sys

# ----------------------------------------------------------------------------------------------------------------------
# helpers shared with tools/check_md_links.py (GitHub heading slugs)

FENCE_RE = re.compile(r'^(\s*)(`{3,}|~{3,})\s*([\w+#.-]*)\s*$')
HEADING_RE = re.compile(r'^\s{0,3}(#{1,6})\s+(.*?)\s*#*\s*$')
LIST_RE = re.compile(r'^(\s*)([*+-]|\d{1,9}[.)])(\s+|$)(.*)$')
TABLE_SEP_RE = re.compile(r'^\s*\|?\s*:?-{1,}:?\s*(\|\s*:?-{1,}:?\s*)*\|?\s*$')
HR_RE = re.compile(r'^\s{0,3}([-*_])(\s*\1){2,}\s*$')
CALLOUTS = {'Note': 'simcnote', 'Tip': 'simctip', 'Warning': 'simcwarning', 'Legacy SIMC': 'simclegacy'}
PARAM_HEADER = ['Name', 'Units', 'Default', 'Meaning', 'Used by']
SUPERSCRIPTS = {'⁰': '0', '¹': '1', '⁴': '4', '⁵': '5', '⁶': '6', '⁷': '7', '⁸': '8', '⁹': '9', '⁺': '+',
                '⁻': '−', 'ⁿ': 'n'}
SUBSCRIPTS = {'₀': '0', '₁': '1', '₂': '2', '₃': '3'}


def slugify(text):
    text = re.sub(r'<[^>]+>', '', text)
    text = re.sub(r'\[([^\]]*)\]\([^)]*\)', r'\1', text)
    text = text.replace('`', '').strip().lower()
    text = re.sub(r'[^\w\- ]', '', text, flags=re.UNICODE)
    return text.replace(' ', '-')


def label_safe(s):
    return ''.join(c if (c.isascii() and (c.isalnum() or c in '-.')) else 'u%x' % ord(c) for c in s)


class ConvError(Exception):
    pass


# ----------------------------------------------------------------------------------------------------------------------
# LaTeX escaping

TEXT_ESC = {'\\': r'\textbackslash{}', '{': r'\{', '}': r'\}', '$': r'\$', '&': r'\&', '#': r'\#', '%': r'\%',
            '_': r'\_', '~': r'\textasciitilde{}', '^': r'\textasciicircum{}'}


def esc_text(s):
    out = []
    for c in s:
        if c in TEXT_ESC:
            out.append(TEXT_ESC[c])
        elif c in SUPERSCRIPTS:
            out.append(r'\textsuperscript{%s}' % SUPERSCRIPTS[c])
        elif c in SUBSCRIPTS:
            out.append(r'\textsubscript{%s}' % SUBSCRIPTS[c])
        else:
            out.append(c)
    r = ''.join(out)
    # long tokens (12+ characters: paths, routine lists, file names) may break after / _ . : (no hyphen is added)
    r = re.sub(r'\S{12,}', lambda m: re.sub(r'(/|\\_|\\%|,|(?<=[a-z])\.(?=[A-Za-z])|:(?=\w))', r'\1\\allowbreak{}',
                                            m.group(0)), r)
    r = r.replace('--', '-{}-').replace('--', '-{}-')      # no en/em-dash ligatures from ASCII hyphens
    r = r.replace('``', '`{}`').replace("''", "'{}'")
    return r


def esc_code(s, breaks=True):
    """Inline code: escape and allow line breaks after punctuation (identifiers and paths can be long)."""
    out = []
    for i, c in enumerate(s):
        if c in TEXT_ESC:
            out.append(TEXT_ESC[c])
        elif c == ' ':
            out.append(r'\ ')
        elif c == '-':
            out.append(r'-{}')
        else:
            out.append(c)
        if breaks and c in '/._:,(=|>%' and i + 1 < len(s) and s[i + 1] not in ' :':
            out.append(r'\allowbreak{}')
        elif breaks and len(s) >= 18 and c.islower() and i + 1 < len(s) and s[i + 1].isupper():
            out.append(r'\allowbreak{}')     # camelCase identifiers
    return ''.join(out)


def esc_index(s):
    """makeindex: quote the special characters ! @ | " with "."""
    return re.sub(r'([!@|"])', r'"\1', s)


def idx_key(s):
    """Sort key of an index entry: no LaTeX specials (they would be written raw into the .idx file)."""
    return esc_index(re.sub(r'[%#$&{}\\~^]', '.', s))


def plain(s):
    """Visible text of an inline Markdown string (for widths, bookmarks, captions of other books)."""
    s = re.sub(r'!?\[([^\]]*)\]\([^)]*\)', r'\1', s)
    s = s.replace('`', '').replace('**', '').replace('\\|', '|')
    s = re.sub(r'<br>', ' ', s)
    return s


# ----------------------------------------------------------------------------------------------------------------------
# blocks

class Block:
    def __init__(self, kind, line, **kw):
        self.kind, self.line = kind, line
        self.__dict__.update(kw)


def is_table_start(lines, i):
    return (lines[i].lstrip().startswith('|') and i + 1 < len(lines) and TABLE_SEP_RE.match(lines[i + 1])
            and '|' in lines[i + 1])


def split_row(line):
    s = line.strip()
    if s.startswith('|'):
        s = s[1:]
    if s.endswith('|') and not s.endswith('\\|'):
        s = s[:-1]
    cells, cur, i = [], '', 0
    while i < len(s):
        if s[i] == '\\' and i + 1 < len(s) and s[i + 1] == '|':
            cur += '\\|'
            i += 2
            continue
        if s[i] == '|':
            cells.append(cur.strip())
            cur = ''
        else:
            cur += s[i]
        i += 1
    cells.append(cur.strip())
    return cells


def parse_blocks(lines, first_line, path, errors):
    """lines: list of str (no newline). first_line: source line number of lines[0]."""
    blocks, i, n = [], 0, len(lines)
    pending_from = None
    while i < n:
        line = lines[i]
        ln = first_line + i
        if not line.strip():
            i += 1
            continue
        m = FENCE_RE.match(line)
        if m:
            indent, fence, lang = len(m.group(1)), m.group(2), m.group(3).lower()
            body, j = [], i + 1
            while j < n:
                mm = re.match(r'^\s*(`{3,}|~{3,})\s*$', lines[j])
                if mm and mm.group(1)[0] == fence[0] and len(mm.group(1)) >= len(fence):
                    break
                l2 = lines[j]
                body.append(l2[indent:] if l2[:indent].strip() == '' else l2.lstrip())
                j += 1
            if j >= n:
                errors.append(f'{path}:{ln}: unterminated fenced code block')
            blocks.append(Block('code', ln, lang=lang, text=body, source=pending_from))
            pending_from = None
            i = j + 1
            continue
        if line.lstrip().startswith('<!--'):
            text, j = line, i
            while '-->' not in text and j + 1 < n:
                j += 1
                text += '\n' + lines[j]
            if '-->' not in text:
                errors.append(f'{path}:{ln}: unterminated HTML comment')
            inner = text.strip()[4:].rsplit('-->', 1)[0].strip()
            rest = text.split('-->', 1)[1].strip() if '-->' in text else ''
            if rest:
                errors.append(f'{path}:{ln}: text after an HTML comment on the same line')
            mf = re.match(r'^from:\s*(\S+)$', inner)
            ma = re.match(r'^abstract:\s*(.*)$', inner, re.S)
            if mf:
                pending_from = mf.group(1)
            elif ma:
                blocks.append(Block('abstract', ln, text=' '.join(ma.group(1).split())))
            i = j + 1
            continue
        mh = HEADING_RE.match(line)
        if mh and not line.startswith('    '):
            blocks.append(Block('heading', ln, level=len(mh.group(1)), text=mh.group(2)))
            i += 1
            continue
        if HR_RE.match(line):
            blocks.append(Block('hr', ln))
            i += 1
            continue
        if is_table_start(lines, i):
            header = split_row(line)
            seps = split_row(lines[i + 1])
            if len(seps) != len(header):
                errors.append(f'{path}:{ln + 1}: table alignment row has {len(seps)} cells, header has {len(header)}')
            aligns = []
            for s in seps:
                s = s.strip()
                aligns.append('r' if s.endswith(':') and not s.startswith(':') else
                              'c' if s.startswith(':') and s.endswith(':') else 'l')
            rows, j = [], i + 2
            while j < n and lines[j].strip().startswith('|'):
                cells = split_row(lines[j])
                if len(cells) != len(header):
                    errors.append(f'{path}:{first_line + j}: table row has {len(cells)} cells, header has '
                                  f'{len(header)} (unescaped "|"?)')
                rows.append((first_line + j, cells))
                j += 1
            blocks.append(Block('table', ln, header=header, aligns=aligns, rows=rows))
            i = j
            continue
        if line.lstrip().startswith('>'):
            body, j = [], i
            while j < n and lines[j].strip() and lines[j].lstrip().startswith('>'):
                body.append(re.sub(r'^\s*>\s?', '', lines[j]))
                j += 1
            blocks.append(Block('quote', ln, blocks=parse_blocks(body, ln, path, errors), raw=body))
            i = j
            continue
        ml = LIST_RE.match(line)
        if ml and (ml.group(4).strip() or True):
            i = parse_list(lines, i, first_line, path, errors, blocks)
            continue
        if re.match(r'^\s*<(?!br>)[A-Za-z/]', line):
            errors.append(f'{path}:{ln}: raw HTML block is not supported: {line.strip()[:60]}')
        # paragraph
        para, j = [], i
        while j < n and lines[j].strip():
            l2 = lines[j]
            if j > i and (FENCE_RE.match(l2) or HEADING_RE.match(l2) or is_table_start(lines, j)
                          or l2.lstrip().startswith('>') or LIST_RE.match(l2) or l2.lstrip().startswith('<!--')):
                break
            if j > i and (re.match(r'^\s*=+\s*$', l2) or re.match(r'^\s*-{2,}\s*$', l2)):
                errors.append(f'{path}:{first_line + j}: setext heading is not supported')
            para.append(l2.strip())
            j += 1
        blocks.append(Block('para', ln, text='\n'.join(para)))
        i = j
    if pending_from:
        errors.append(f'{path}: "<!-- from: {pending_from} -->" is not followed by a code block')
    return blocks


def parse_list(lines, i, first_line, path, errors, blocks):
    n = len(lines)
    m = LIST_RE.match(lines[i])
    base_indent = len(m.group(1))
    ordered = m.group(2)[0].isdigit()
    start = int(m.group(2)[:-1]) if ordered else 1
    items = []
    while i < n:
        m = LIST_RE.match(lines[i])
        if not m or len(m.group(1)) != base_indent or m.group(2)[0].isdigit() != ordered:
            break
        content_indent = len(m.group(1)) + len(m.group(2)) + len(m.group(3) or ' ')
        item_lines = [m.group(4)]
        item_first = first_line + i
        j = i + 1
        while j < n:
            l2 = lines[j]
            if not l2.strip():
                # blank: the item continues only if the next non-blank line is indented into the item
                k = j
                while k < n and not lines[k].strip():
                    k += 1
                if k < n and len(lines[k]) - len(lines[k].lstrip()) >= content_indent:
                    item_lines.extend([''] * (k - j))
                    j = k
                    continue
                break
            ind = len(l2) - len(l2.lstrip())
            if ind >= content_indent:
                item_lines.append(l2[content_indent:])
            elif LIST_RE.match(l2) and ind <= base_indent + 1:
                break
            elif LIST_RE.match(l2):
                item_lines.append(l2.lstrip())     # nested list written with a smaller indent
            elif FENCE_RE.match(l2) or HEADING_RE.match(l2) or l2.lstrip().startswith('|'):
                break
            else:
                item_lines.append(l2.strip())      # lazy continuation of the paragraph
            j += 1
        items.append(parse_blocks(item_lines, item_first, path, errors))
        i = j
        while i < n and not lines[i].strip():
            k = i
            while k < n and not lines[k].strip():
                k += 1
            if k < n and LIST_RE.match(lines[k]) and len(LIST_RE.match(lines[k]).group(1)) == base_indent:
                i = k
            break
    blocks.append(Block('list', first_line + i, ordered=ordered, start=start, items=items))
    return i


# ----------------------------------------------------------------------------------------------------------------------
# the converter

class Book:
    def __init__(self, name, spec, root, outdir, figdir, all_books, errors):
        self.name, self.spec, self.root, self.outdir, self.figdir = name, spec, root, outdir, figdir
        self.all_books = all_books
        self.errors = errors
        self.dir = os.path.join(root, spec['dir'])
        self.files = []             # (abs path, role) role: index | chapter | appendix
        self.fileid = {}
        self.anchors = {}           # abs path -> {slug: label}
        self.titles = {}            # abs path -> {slug: heading text}
        self.params = {}            # parameter name -> label (only the book with the reference)
        self.cur = None
        self.fig_count = 0
        self.table_notes = []

    # -- set-up ------------------------------------------------------------------------------------------------------
    def collect(self):
        idx = os.path.join(self.dir, 'index.md')
        order = []
        for line in open(idx, encoding='utf-8'):
            for t in re.findall(r'\]\(([^)#\s]+\.md)(?:#[^)]*)?\)', line):
                p = os.path.normpath(os.path.join(self.dir, t))
                if os.path.dirname(p) == self.dir and p not in order and p != idx and \
                        os.path.basename(p) not in self.spec.get('not_in_book', []):
                    order.append(p)
        chapters = [os.path.join(self.dir, c) for part in self.spec['parts'] for c in part['chapters']]
        appendices = [os.path.join(self.dir, c) for c in self.spec.get('appendices', [])]
        if set(order) != set(chapters + appendices):
            miss = sorted(set(order) - set(chapters + appendices))
            extra = sorted(set(chapters + appendices) - set(order))
            self.errors.append(f'{idx}: the book manifest does not match the chapters linked from index.md '
                               f'(not in the manifest: {miss}; not linked from index.md: {extra})')
        if [c for c in order if c in chapters] != chapters:
            self.errors.append(f'{idx}: the chapter order of the book manifest differs from index.md')
        self.files = [(idx, 'index')] + [(c, 'chapter') for c in chapters] + [(a, 'appendix') for a in appendices]
        for k, (p, _) in enumerate(self.files):
            self.fileid[p] = '%s-%s' % (self.name, label_safe(os.path.splitext(os.path.basename(p))[0]))
            self.anchors[p], self.titles[p] = heading_anchors(p)

    def label_for(self, path, slug=None):
        if slug is None:
            return self.fileid[path]
        return self.fileid[path] + ':' + label_safe(slug)

    # -- inline ------------------------------------------------------------------------------------------------------
    def inline(self, s, ln, ctx='text'):
        """ctx: text | table | heading | caption."""
        out, buf, i, n = [], [], 0, len(s)

        def flush():
            if buf:
                out.append(esc_text(''.join(buf)))
                buf.clear()

        while i < n:
            c = s[i]
            if c == '\\' and i + 1 < n and s[i + 1] in '\\`*_{}[]()#+-.!|<>~"\'':
                buf.append(s[i + 1])
                i += 2
                continue
            if c == '`':
                k = i
                while k < n and s[k] == '`':
                    k += 1
                ticks = s[i:k]
                j = s.find(ticks, k)
                while j != -1 and j + len(ticks) < n and s[j + len(ticks)] == '`':
                    j = s.find(ticks, j + len(ticks) + 1)
                if j == -1:
                    buf.append(ticks)
                    i = k
                    continue
                code = s[k:j].replace('\n', ' ')
                if ctx in ('table', 'thead'):
                    code = code.replace('\\|', '|')
                if len(code) > 1 and code[0] == ' ' and code[-1] == ' ' and code.strip():
                    code = code[1:-1]
                flush()
                out.append(self.code_span(code, ctx))
                i = j + len(ticks)
                continue
            if c == '!' and i + 1 < n and s[i + 1] == '[':
                lk = parse_link(s, i + 1)
                if lk:
                    text, target, end = lk
                    flush()
                    out.append(self.image(text, target, ln, inline=True))
                    i = end
                    continue
            if c == '[':
                lk = parse_link(s, i)
                if lk:
                    text, target, end = lk
                    flush()
                    out.append(self.link(text, target, ln, ctx))
                    i = end
                    continue
                if re.match(r'\[[^\]]+\]\[[^\]]*\]', s[i:]) or re.match(r'\[\^', s[i:]):
                    self.errors.append(f'{self.cur}:{ln}: reference-style links and footnotes are not supported')
            if c == '<':
                m = re.match(r'<(https?://[^>\s]+)>', s[i:])
                if m:
                    flush()
                    out.append(r'\url{%s}' % m.group(1).replace('%', r'\%').replace('#', r'\#'))
                    i += m.end()
                    continue
                m = re.match(r'<br\s*/?>', s[i:])
                if m:
                    flush()
                    out.append(r'\newline{}' if ctx in ('table', 'thead') else r'\\' if ctx == 'text' else ' ')
                    i += m.end()
                    continue
                m = re.match(r'</?[A-Za-z][A-Za-z0-9-]*(\s[^>]*)?/?>', s[i:])
                if m:
                    self.errors.append(f'{self.cur}:{ln}: inline HTML tag is not supported: {m.group(0)}')
            if c in '*_':
                k = i
                while k < n and s[k] == c:
                    k += 1
                run = k - i
                prev = s[i - 1] if i > 0 else ' '
                nxt = s[k] if k < n else ' '
                can_open = not nxt.isspace() and (c == '*' or not prev.isalnum())
                if can_open and run in (1, 2, 3):
                    close = find_closing(s, k, c, run)
                    if close != -1:
                        flush()
                        inner = self.inline(s[k:close], ln, ctx)
                        if run == 1:
                            out.append(r'\emph{%s}' % inner)
                        elif run == 2:
                            out.append(r'\textbf{%s}' % inner)
                        else:
                            out.append(r'\textbf{\emph{%s}}' % inner)
                        i = close + run
                        continue
                buf.append(s[i:k])
                i = k
                continue
            if c == '\n':
                buf.append(' ' if ctx != 'text' else '\n')
                i += 1
                continue
            buf.append(c)
            i += 1
        flush()
        return ''.join(out)

    def code_span(self, code, ctx):
        """Inline code; parameters, command-line options and classes get index entries (and parameters a link)."""
        tex = r'\code{%s}' % esc_code(code)
        if ctx in ('heading', 'caption', 'bookmark', 'thead'):
            return tex
        idx = ''
        key = code.strip()
        if key in self.params:
            idx = r'\simcidx{Parameters!%s@\code{%s}}' % (idx_key(key), esc_index(esc_code(key, False)))
            if self.params[key]:
                tex = r'\hyperref[%s]{%s}' % (self.params[key], tex)
        else:
            mo = re.match(r'^(--[a-z][a-z0-9-]*)(?:[ =].*)?$', key)
            if mo and mo.group(1) in OPTIONS:
                o = mo.group(1)
                idx = r'\simcidx{Command-line options!%s@\code{%s}}' % (esc_index(o[2:]), esc_index(esc_code(o, False)))
            else:
                mc = re.match(r'^(?:simc::)?(?:[a-z]+::)?([A-Z][A-Za-z0-9]+)(?:::\w+(?:\(\))?|\(\))?$', key)
                if mc and mc.group(1) in CLASSES:
                    k = mc.group(1)
                    idx = r'\simcidx{Classes and interfaces!%s@\code{%s}}' % (k, k)
                else:
                    mr = re.match(r'^SIMC_REGISTER$', key)
                    if mr:
                        idx = r'\simcidx{SIMC_REGISTER@\code{SIMC\_REGISTER}}'
        return tex + idx

    def link(self, text, target, ln, ctx):
        inner = self.inline(text, ln, 'caption' if ctx == 'heading' else ctx)
        if ctx == 'heading':
            return inner
        if re.match(r'^(https?|ftp)://|^mailto:', target):
            if plain(text).strip() == target:
                return r'\url{%s}' % target.replace('%', r'\%').replace('#', r'\#')
            return r'\href{%s}{%s}' % (target.replace('%', r'\%').replace('#', r'\#'), inner)
        file_part, _, anchor = target.partition('#')
        base = os.path.dirname(self.cur)
        path = os.path.normpath(os.path.join(base, file_part)) if file_part else self.cur
        if not os.path.exists(path):
            self.errors.append(f'{self.cur}:{ln}: link target not found: {target}')
            return inner
        if path in self.fileid:
            if anchor:
                if anchor not in self.anchors[path]:
                    self.errors.append(f'{self.cur}:{ln}: no heading #{anchor} in {target}')
                    return inner
                return r'\hyperref[%s]{%s}' % (self.label_for(path, anchor), inner)
            return r'\hyperref[%s]{%s}' % (self.label_for(path), inner)
        # outside this book
        if anchor and path.endswith('.md') and anchor not in heading_anchors(path)[0]:
            self.errors.append(f'{self.cur}:{ln}: no heading #{anchor} in {target}')
        rel = os.path.relpath(path, self.root)
        if os.path.isdir(path):
            rel += '/'
        where = None
        for bname, b in self.all_books.items():
            if b is self:
                continue
            bdir = os.path.join(self.root, b['dir'])
            if os.path.dirname(path) == bdir and path.endswith('.md'):
                where = b['title']
                break
        note = r'\code{%s}' % esc_code(rel)
        if where:
            heading = heading_anchors(path)[1].get(anchor) if anchor else first_heading(path)
            note = "%s, ``%s'' (%s)" % (esc_text(where), self.inline(heading or '', ln, 'caption'), note)
        if ctx in ('caption',):
            return inner
        if ctx in ('table', 'thead'):
            # \footnote inside a longtable cell can loop forever with \rowcolors: mark here, text after the table
            self.table_notes.append(note)
            return r'%s\footnotemark{}' % inner
        return r'%s\footnote{%s}' % (inner, note)

    def image(self, alt, target, ln, inline=False):
        path = os.path.normpath(os.path.join(os.path.dirname(self.cur), target))
        if not os.path.exists(path):
            self.errors.append(f'{self.cur}:{ln}: image not found: {target}')
            return ''
        stem = os.path.splitext(os.path.basename(path))[0]
        if find_tikz(self.root, stem):
            gfx = stem          # the PDF built from docs/<edition>/figures/<stem>.tex, found through TEXINPUTS
        else:
            gfx = os.path.relpath(path, self.root).replace('\\', '/')
        if inline:
            return r'\includegraphics[height=1.2em]{%s}' % gfx
        cap = self.inline(alt, ln, 'caption')
        short = esc_text(plain(alt).split('. ')[0].split(': ')[0])
        return ('\\begin{figure}[htbp]\n\\simcfigure{%s}\n\\caption[%s]{%s}\\label{fig:%s}\n\\end{figure}\n'
                % (gfx, short, cap, label_safe(stem)))

    # -- blocks ------------------------------------------------------------------------------------------------------
    def render_blocks(self, blocks, out, depth=0):
        k = 0
        while k < len(blocks):
            b = blocks[k]
            getattr(self, 'r_' + b.kind)(b, out)
            k += 1

    def r_abstract(self, b, out):
        out.append(r'\simcabstract{%s}' % self.inline(b.text, b.line) + '\n')

    def r_heading(self, b, out):
        self.heading(b, out)

    def r_hr(self, b, out):
        out.append('\\simcrule\n')

    def r_para(self, b, out):
        t = b.text.strip()
        m = re.match(r'^!\[((?:[^\[\]]|\[[^\]]*\])*)\]\(([^)\s]+)\)$', t)
        if m:
            out.append(self.image(m.group(1), m.group(2), b.line))
            return
        out.append(self.inline(t, b.line) + '\n\n')

    def r_code(self, b, out):
        lang = b.lang
        text = '\n'.join(b.text).rstrip('\n')
        if '\\end{lstlisting}' in text:
            self.errors.append(f'{self.cur}:{b.line}: code block contains \\end{{lstlisting}}')
        width = max([len(l) for l in b.text] or [0])
        size = 'normal' if width <= 92 else 'small' if width <= 106 else 'tiny'
        env = {'bash': 'simcshell', 'sh': 'simcshell', 'console': 'simcshell', 'shell': 'simcshell',
               'cpp': 'simccode', 'c++': 'simccode', 'cmake': 'simccode', 'json': 'simccode'}.get(lang)
        if lang and env is None:
            self.errors.append(f'{self.cur}:{b.line}: unknown code block language "{lang}"')
            env = 'simcplain'
        if env is None:
            # an untyped block that starts with a "$ " prompt is a terminal session (commands and their output)
            first = next((l for l in b.text if l.strip()), '')
            env = 'simcshell' if first.startswith('$ ') else 'simcplain'
        style = {'cpp': 'simccpp', 'c++': 'simccpp', 'cmake': 'simccmake', 'json': 'simcjson'}.get(lang, '')
        opts = ['basicstyle=\\ttfamily\\%s' % {'normal': 'footnotesize', 'small': 'scriptsize', 'tiny': 'tiny'}[size]]
        if style:
            opts.append('style=%s' % style)
        if b.source:
            src = os.path.join(self.root, b.source)
            if not os.path.exists(src):
                self.errors.append(f'{self.cur}:{b.line}: "<!-- from: {b.source} -->": file not found')
            out.append(r'\simcsource{%s}' % esc_code(b.source) + '\n')
        out.append('\\begin{%s}[%s]\n%s\n\\end{%s}\n' % (env, ','.join(opts), text, env))

    def r_quote(self, b, out):
        inner = b.blocks
        if inner and inner[0].kind == 'para':
            m = re.match(r'^\*\*(Note|Tip|Warning|Legacy SIMC):\*\*\s*(.*)$', inner[0].text, re.S)
            if m:
                env = CALLOUTS[m.group(1)]
                first = Block('para', inner[0].line, text=m.group(2))
                sub = []
                self.render_blocks(([first] if m.group(2).strip() else []) + inner[1:], sub)
                out.append('\\begin{%s}\n%s\\end{%s}\n' % (env, ''.join(sub).rstrip() + '\n', env))
                return
        sub = []
        self.render_blocks(inner, sub)
        out.append('\\begin{quote}\n%s\\end{quote}\n' % ''.join(sub))

    def r_list(self, b, out):
        env = 'enumerate' if b.ordered else 'itemize'
        opt = '[start=%d]' % b.start if b.ordered and b.start != 1 else ''
        out.append('\\begin{%s}%s\n' % (env, opt))
        for item in b.items:
            sub = []
            self.render_blocks(item, sub)
            out.append('\\item ' + ''.join(sub).strip() + '\n')
        out.append('\\end{%s}\n' % env)

    def r_table(self, b, out):
        if [plain(h) for h in b.header] == PARAM_HEADER:
            return self.param_table(b, out)
        ncol = len(b.header)
        rows = [cells + [''] * (ncol - len(cells)) for _, cells in b.rows]
        lengths = [[len(plain(c)) for c in [b.header[j]] + [r[j] for r in rows]] for j in range(ncol)]
        natural = [max(max(len(p) for p in re.split(r'<br>', c) or ['']) if c else 0
                       for c in [plain(b.header[j])] + [r[j] for r in rows]) for j in range(ncol)]
        natural = [max(6, int(x * 1.1) + 2) for x in natural]
        words = [max(int(max([unbreakable(c) for c in [r[j] for r in rows]] or [3]) * 1.15),
                     int(max([len(w) for w in plain(b.header[j]).split()] or [3]) * 1.4) + 1) + 1
                 for j in range(ncol)]
        total = [sum(l) for l in lengths]
        avg = sum(sum(l) / len(l) for l in lengths)
        # layout: the first that fits the unbreakable pieces of every column
        layouts = [('small', False, 95), ('footnotesize', False, 106), ('footnotesize', True, 160),
                   ('scriptsize', True, 185)]
        if ncol >= 5 or avg > 120:
            layouts = layouts[1:]
        if ncol >= 7 or avg > 260:
            layouts = layouts[2:]
        for size, landscape, avail in layouts:
            avail -= 2 * ncol      # column separation
            if sum(min(natural[j], words[j]) for j in range(ncol)) <= avail:
                break
        widths = allocate(natural, total, words, avail)
        scale = 1.0 if landscape else 1.0
        fracs = [w / (avail + 2 * ncol) * scale * 0.995 for w in widths]
        # columns of short cells (numbers, flags) keep their natural width: l / r / c columns
        short = [max([len(plain(c)) for c in [r[j] for r in rows]] or [0]) <= 4 and len(plain(b.header[j])) <= 6
                 for j in range(ncol)]
        colspec = ''.join(({'r': 'r', 'c': 'c'}.get(b.aligns[j] if j < len(b.aligns) else 'l', 'l') if short[j] else
                           r'>{\%s\arraybackslash}p{\dimexpr %.3f\linewidth-2\tabcolsep\relax}'
                           % ({'r': 'raggedleft', 'c': 'centering'}.get(b.aligns[j] if j < len(b.aligns) else 'l',
                                                                      'raggedright'), fracs[j]))
                          for j in range(ncol))
        self.table_notes = []
        head = ' & '.join(r'\simcth{%s}' % self.inline(h, b.line, 'thead') for h in b.header) + r' \\'
        notes_in_head = len(self.table_notes)
        caption = ''
        if len(rows) >= 8 and self.last_heading:
            caption = r'\caption{%s}' % self.last_heading + r'\\'
        body = []
        for (ln, _), r in zip(b.rows, rows):
            body.append(' & '.join(self.inline(c, ln, 'table') for c in r) + r' \\')
        t = []
        t.append(r'\begin{simctable}{%s}{%s}{%s}' % (size, ncol, colspec))
        t.append(caption + '%')
        t.append(r'\toprule\rowcolor{simchead}' + head + r'\midrule\endfirsthead')
        t.append(r'\multicolumn{%d}{@{}l}{\simccontinued}\\\toprule\rowcolor{simchead}' % ncol + head
                 + r'\midrule\endhead')
        t.append(r'\midrule\multicolumn{%d}{r@{}}{\simccontinues}\\\endfoot' % ncol)
        t.append(r'\bottomrule\endlastfoot')
        t.extend(body)
        t.append(r'\end{simctable}')
        if notes_in_head:
            self.errors.append(f'{self.cur}:{b.line}: links to other documents in a table header are not supported')
        if self.table_notes:
            t.append(r'\addtocounter{footnote}{-%d}' % len(self.table_notes))
            for note in self.table_notes:
                t.append(r'\stepcounter{footnote}\footnotetext{%s}' % note)
        s = '\n'.join(t) + '\n'
        if landscape:
            s = '\\begin{landscape}\n' + s + '\\end{landscape}\n'
        out.append(s)

    def param_table(self, b, out):
        out.append('\\begin{simcparams}\n')
        for ln, cells in b.rows:
            self.table_notes = []
            name = plain(cells[0]).strip()
            label = self.params.get(name) or 'param:' + label_safe(name)
            out.append(r'\simcparam{%s}{%s}{%s}{%s}{%s}{%s}{%s}' % (
                esc_code(name), label, self.inline(cells[1], ln, 'table'), self.inline(cells[2], ln, 'table'),
                self.inline(cells[4], ln, 'table'), self.inline(cells[3], ln, 'table'),
                idx_key(name) + '@' + r'\code{' + esc_index(esc_code(name, False)) + '}') + '\n')
            if self.table_notes:
                out.append(r'\addtocounter{footnote}{-%d}' % len(self.table_notes))
                out.extend(r'\stepcounter{footnote}\footnotetext{%s}' % n + '\n' for n in self.table_notes)
        out.append('\\end{simcparams}\n')

    # -- headings ----------------------------------------------------------------------------------------------------
    def heading(self, b, out):
        level, text = b.level, b.text
        slug = self.slugs.pop(0) if self.slugs else slugify(text)
        label = self.label_for(self.cur, slug)
        self.last_heading = self.inline(strip_number(text)[1], b.line, 'heading')
        if level == 1:
            self.errors.append(f'{self.cur}:{b.line}: more than one level-1 heading')
            return
        num, rest = strip_number(text)
        cmd = {2: 'section', 3: 'subsection', 4: 'subsubsection'}.get(level)
        if cmd is None:
            self.errors.append(f'{self.cur}:{b.line}: heading level {level} is not supported')
            return
        self.counters[level] = self.counters.get(level, 0) + 1
        for deeper in range(level + 1, 7):
            self.counters[deeper] = 0
        expected = '.'.join(str(self.counters.get(lv, 0)) for lv in range(2, level + 1))
        expected = (str(self.chapter_no) + '.' + expected) if self.chapter_no else None
        numbered = (num is not None and expected is not None and num.rstrip('.') == expected and self.numbered)
        if not numbered:
            self.counters[level] -= 1
            rest = text
        tex = self.inline(rest, b.line, 'heading')
        bm = esc_text(plain(rest))
        if numbered:
            out.append('\\%s{\\texorpdfstring{%s}{%s}}\\label{%s}\n' % (cmd, tex, bm, label))
        else:
            toc = '\\addcontentsline{toc}{%s}{\\texorpdfstring{%s}{%s}}' % (cmd, tex, bm) if level == 2 else ''
            out.append('\\%s*{\\texorpdfstring{%s}{%s}}%s\\label{%s}\n' % (cmd, tex, bm, toc, label))

    # -- files -------------------------------------------------------------------------------------------------------
    def render_file(self, path, role, chapter_no):
        self.cur = path
        self.counters = {}
        self.chapter_no = chapter_no
        self.numbered = role == 'chapter'
        self.last_heading = ''
        with open(path, encoding='utf-8') as f:
            lines = f.read().split('\n')
        blocks = parse_blocks(lines, 1, path, self.errors)
        self.slugs = heading_slug_list(path)
        out = []
        if not blocks or blocks[0].kind != 'heading' or blocks[0].level != 1:
            self.errors.append(f'{path}:1: a chapter file must start with a level-1 heading')
            return ''
        h1 = blocks.pop(0)
        self.slugs.pop(0)
        num, title = strip_number(h1.text)
        if role == 'chapter' and (num is None or num.rstrip('.') != str(chapter_no)):
            self.errors.append(f'{path}:{h1.line}: chapter heading number "{num}" differs from its position '
                               f'{chapter_no} in the book')
        if role == 'index':
            title = self.spec.get('index_title', 'About this book')
        tex = self.inline(title, h1.line, 'heading')
        bm = esc_text(plain(title))
        self.last_heading = tex
        if role == 'index':
            out.append('\\chapter*{%s}\\addcontentsline{toc}{chapter}{%s}\\markboth{%s}{%s}\\label{%s}\n'
                       % (tex, bm, bm, bm, self.label_for(path)))
        else:
            out.append('\\chapter{\\texorpdfstring{%s}{%s}}\\label{%s}\n' % (tex, bm, self.label_for(path)))
        # abstract: explicit comment, else the first paragraph (typeset as the abstract, not repeated)
        abstract = [k for k, bl in enumerate(blocks[:3]) if bl.kind == 'abstract']
        if not abstract and role != 'index' and blocks and blocks[0].kind == 'para' and \
                not blocks[0].text.startswith('!['):
            blocks[0] = Block('abstract', blocks[0].line, text=blocks[0].text)
        self.render_blocks(blocks, out)
        return ''.join(out)

    def tex_name(self, path):
        """Name of the committed LaTeX file of a Markdown file, relative to the book's LaTeX directory."""
        return self.spec['chapter_dir'] + '/' + os.path.splitext(os.path.basename(path))[0]

    def front_file(self, f):
        """A PDF-only front-matter file: relative to the book's LaTeX directory, or a shared one of docs/common/latex."""
        for d in (os.path.join(self.root, self.spec['latex_dir']), os.path.join(self.root, 'docs', 'common', 'latex')):
            if os.path.exists(os.path.join(d, f)):
                return os.path.splitext(f)[0]
        self.errors.append(f'{BOOKS_JSON}: front-matter file not found: {f}')
        return os.path.splitext(f)[0]

    def convert(self):
        """Returns (book skeleton text, {relative .tex name: chapter text}) for the committed LaTeX edition."""
        files = {}
        sk = ['\\begin{document}\n\\simcfrontmatter\n']
        idx = self.files[0][0]
        files[self.tex_name(idx)] = self.render_file(idx, 'index', None)
        sk.append('\\input{%s}\n' % self.tex_name(idx))
        for f in self.spec.get('front', []):
            sk.append('\\input{%s}\n' % self.front_file(f))
        if self.spec.get('dashboard'):
            sk.append('%% the dashboard page is data (catalogue and routine-map totals): written at build time by\n'
                      '%% tools/md2latex.py --generated (tools/build_docs_pdf.py does it), never edited by hand\n'
                      '\\InputIfFileExists{%s_dashboard.tex}{}{\\simcnodashboard}\n' % self.name)
        sk.append('\\simcmainmatter\n')
        chapter_no = 0
        for part in self.spec['parts']:
            sk.append('\n\\simcpart{%s}\n  {%s}\n' % (esc_text(part['title']), self.inline(part.get('intro', ''), 0)))
            for c in part['chapters']:
                chapter_no += 1
                path = os.path.join(self.dir, c)
                files[self.tex_name(path)] = self.render_file(path, 'chapter', chapter_no)
                sk.append('\\input{%s}\n' % self.tex_name(path))
        if self.spec.get('appendices'):
            sk.append('\n\\simcappendix\n')
            for a in self.spec['appendices']:
                path = os.path.join(self.dir, a)
                files[self.tex_name(path)] = self.render_file(path, 'appendix', None)
                sk.append('\\input{%s}\n' % self.tex_name(path))
        sk.append('\\simcbackmatter\n\\end{document}\n')
        head = ('\\documentclass{simcpp}\n\\simcsetmeta{%s}\n  {%s}\n  {\\simcbuildversion}{\\simcbuilddate}{%s}\n'
                % (esc_text(self.spec['title']), esc_text(self.spec['subtitle']), esc_text(self.spec.get('kicker', 'SIMC++'))))
        return head + ''.join(sk), files


def parse_link(s, i):
    """s[i] == '['. Returns (text, target, end) or None."""
    depth, j = 0, i
    while j < len(s):
        if s[j] == '\\':
            j += 2
            continue
        if s[j] == '`':
            k = s.find('`', j + 1)
            if k == -1:
                return None
            j = k + 1
            continue
        if s[j] == '[':
            depth += 1
        elif s[j] == ']':
            depth -= 1
            if depth == 0:
                break
        j += 1
    if j >= len(s) or j + 1 >= len(s) or s[j + 1] != '(':
        return None
    m = re.match(r'\(\s*<?([^)\s>]+)>?(?:\s+"[^"]*")?\s*\)', s[j + 1:])
    if not m:
        return None
    return s[i + 1:j], m.group(1), j + 1 + m.end()


def find_closing(s, k, c, run):
    j, n = k, len(s)
    while j < n:
        if s[j] == '\\':
            j += 2
            continue
        if s[j] == '`':
            m = re.match(r'`+', s[j:])
            e = s.find(m.group(0), j + len(m.group(0)))
            j = (e + len(m.group(0))) if e != -1 else j + len(m.group(0))
            continue
        if s[j] == '[':
            lk = parse_link(s, j)
            if lk:
                j = lk[2]
                continue
        if s[j] == c:
            e = j
            while e < n and s[e] == c:
                e += 1
            if e - j == run or (e - j > run and run == 1 and False):
                prev = s[j - 1]
                nxt = s[e] if e < n else ' '
                if not prev.isspace() and (c == '*' or not nxt.isalnum()):
                    return j
            j = e
            continue
        j += 1
    return -1


def strip_number(text):
    m = re.match(r'^(\d+(?:\.\d+)*\.?)\s+(.*)$', text)
    if m:
        return m.group(1), m.group(2)
    return None, text


_heading_cache = {}


def heading_slug_list(path):
    slugs, seen, in_fence = [], {}, False
    for line in open(path, encoding='utf-8'):
        if FENCE_RE.match(line.rstrip('\n')):
            in_fence = not in_fence
            continue
        if in_fence:
            continue
        m = HEADING_RE.match(line)
        if m and not line.startswith('    '):
            s = slugify(m.group(2))
            cnt = seen.get(s, 0)
            seen[s] = cnt + 1
            slugs.append(s if cnt == 0 else f'{s}-{cnt}')
    return slugs


def heading_anchors(path):
    if path in _heading_cache:
        return _heading_cache[path]
    slugs = heading_slug_list(path)
    texts, in_fence, k = {}, False, 0
    for line in open(path, encoding='utf-8'):
        if FENCE_RE.match(line.rstrip('\n')):
            in_fence = not in_fence
            continue
        if in_fence:
            continue
        m = HEADING_RE.match(line)
        if m and not line.startswith('    '):
            texts[slugs[k]] = m.group(2)
            k += 1
    _heading_cache[path] = (set(slugs), texts)
    return _heading_cache[path]


def first_heading(path):
    for line in open(path, encoding='utf-8'):
        m = HEADING_RE.match(line)
        if m:
            return m.group(2)
    return ''


def wlen(tok):
    """Width of a token in average characters: capitals and digits are wider."""
    return len(tok) + 0.35 * sum(1 for c in tok if c.isupper() or c.isdigit())


def unbreakable(cell):
    """Length of the longest piece of a cell that cannot be broken (esc_text breaks tokens of 12+ characters)."""
    best = 0
    for tok in re.split(r'\s+|<br>', plain(cell)):
        if len(tok) >= 12:
            tok = re.sub(r'([a-z])(?=[A-Z])', r'\1 ', tok)          # camelCase breaks (esc_code)
            best = max([best] + [wlen(p) for p in re.split(r'[/_.:%,(=| ]', tok)])
        else:
            best = max(best, wlen(tok))
    return min(int(best + 0.999), 24)


def allocate(natural, total, words, avail):
    """Column widths (characters): the natural widths if they fit; otherwise every column gets at least its longest
    unbreakable piece, and the rest of the width is shared in proportion to the amount of text, capped at the natural
    width (water filling)."""
    n = len(natural)
    if sum(natural) <= avail:
        return list(natural)
    mins = [min(natural[j], words[j]) for j in range(n)]
    if sum(mins) >= avail:
        # too narrow: keep the small columns (numbers, short codes) and shrink the others
        small = [j for j in range(n) if mins[j] <= 8]
        rest = avail - sum(mins[j] for j in small)
        big = sum(mins[j] for j in range(n) if j not in small) or 1
        return [mins[j] if j in small else mins[j] * rest / big for j in range(n)]
    widths = list(mins)
    extra = avail - sum(mins)
    active = [j for j in range(n) if natural[j] > widths[j]]
    while extra > 1e-6 and active:
        weight = sum(total[j] for j in active) or 1
        capped = []
        for j in active:
            add = extra * total[j] / weight
            if widths[j] + add >= natural[j]:
                capped.append(j)
        if not capped:
            for j in active:
                widths[j] += extra * total[j] / weight
            extra = 0
            break
        for j in capped:
            extra -= natural[j] - widths[j]
            widths[j] = natural[j]
            active.remove(j)
    return widths


# ----------------------------------------------------------------------------------------------------------------------
# global vocabularies for the index

CLASSES, OPTIONS = set(), set()


def load_vocabulary(root):
    for d, _, names in os.walk(os.path.join(root, 'include', 'simc')):
        for nm in names:
            if nm.endswith('.h'):
                for line in open(os.path.join(d, nm), encoding='utf-8'):
                    m = re.match(r'^\s*(?:class|struct)\s+([A-Z][A-Za-z0-9]+)\b(?!;)', line)
                    if m and not line.rstrip().endswith(';'):
                        CLASSES.add(m.group(1))
    drv = os.path.join(root, 'docs', 'manual', 'markdown', 'reference', 'DRIVER.md')
    usage = os.path.join(root, 'docs', 'manual', 'markdown', 'user', 'VERIFIED_EXAMPLES.md')
    for p in (drv, usage):
        if os.path.exists(p):
            OPTIONS.update(re.findall(r'(--[a-z][a-z0-9-]+)', open(p, encoding='utf-8').read()))


def parameter_names(root):
    names, in_ref = [], False
    for line in open(os.path.join(root, 'docs', 'manual', 'markdown', 'user', '04_inputs.md'), encoding='utf-8'):
        if line.startswith('|') and [plain(c) for c in split_row(line)] == PARAM_HEADER:
            in_ref = True
            continue
        if not line.startswith('|'):
            in_ref = False
            continue
        m = re.match(r'^\|\s*`([^`]+)`\s*\|', line)
        if m and in_ref:
            names.append(m.group(1))
    return names


def git_meta(root):
    def run(*args):
        try:
            return subprocess.run(['git', '-C', root] + list(args), capture_output=True, text=True,
                                  check=True).stdout.strip()
        except (OSError, subprocess.CalledProcessError):
            return ''
    return (run('describe', '--always', '--dirty', '--tags') or 'unknown'), (run('log', '-1', '--format=%cs') or '')


_MONTHS = ('January', 'February', 'March', 'April', 'May', 'June', 'July', 'August', 'September', 'October',
           'November', 'December')


def short_label(describe, date):
    """Short version label of the page footers (DOCREV.1b), from the git describe string and the commit date.
    On an exact release tag (v2.1-fortran59ccdf6): "SIMC++ v2.1". After the tag or with local changes
    (v2.1-fortran59ccdf6-18-g05803cb, ...-dirty): "SIMC++ v2.1 (development), December 2026". Anything else
    (no tag, "unknown"): "SIMC++ <describe>"."""
    m = re.match(r'(v\d+(?:\.\d+)*)(?:-fortran[0-9a-f]+)?(-\d+-g[0-9a-f]+)?(-dirty)?$', describe)
    if not m:
        return 'SIMC++ ' + describe
    if not m.group(2) and not m.group(3):
        return 'SIMC++ ' + m.group(1)
    d = re.match(r'(\d{4})-(\d{2})', date or '')
    when = (', %s %s' % (_MONTHS[int(d.group(2)) - 1], d.group(1))) if d and 1 <= int(d.group(2)) <= 12 else ''
    return 'SIMC++ %s (development)%s' % (m.group(1), when)


# ----------------------------------------------------------------------------------------------------------------------
# translation report: the dashboard page, from the Markdown data

def dashboard(root, errors):
    cat = os.path.join(root, 'docs', 'translation', 'markdown', '06_catalogue.md')
    rmap = os.path.join(root, 'docs', 'translation', 'markdown', 'fortran_routine_map.md')
    val = os.path.join(root, 'docs', 'translation', 'markdown', '02_validation.md')
    classes = []
    for line in open(cat, encoding='utf-8'):
        m = re.match(r'^\|\s*(A|A-NP|B|C|D|DEV)\s*\|\s*(.*?)\s*\|\s*(\d+)\s*\|\s*$', line)
        if m:
            classes.append((m.group(1), m.group(2), int(m.group(3))))
    m = re.search(r'Totals:\s*(\d+) routines,\s*(\d+) cited by C\+\+ code,\s*(\d+) without',
                  open(rmap, encoding='utf-8').read())
    levels = []
    in_tab = False
    for line in open(val, encoding='utf-8'):
        if line.startswith('| level |'):
            in_tab = True
            continue
        if in_tab:
            if not line.startswith('|'):
                break
            cells = split_row(line)
            if cells and not set(cells[0]) <= set('-: '):
                levels.append(cells)
    if not classes or not m or not levels:
        errors.append(f'{cat}: cannot read the data of the dashboard page (Category table, routine totals, '
                      f'validation levels)')
        return ''
    total = sum(c[2] for c in classes)
    mx = max(c[2] for c in classes) or 1
    bars = []
    for k, (c, meaning, cnt) in enumerate(classes):
        short = meaning.split(':')[0]
        colour = {'A': 'simcred', 'DEV': 'simcgreen'}.get(c, 'simcblue')
        bars.append(r'\simcdashbar{%d}{%s}{%s}{%d}{%.4f}{%s}' % (k, esc_text(c), esc_text(short), cnt, cnt / mx,
                                                                 colour))
    lv = [r'\simcdashlevel{%s}{%s}' % (esc_text(plain(cells[0])), esc_text(plain(cells[1]))) for cells in levels]
    return ('\\chapter*{The translation at a glance}\\addcontentsline{toc}{chapter}{The translation at a glance}'
            '\\markboth{The translation at a glance}{}\\label{dashboard}\n'
            '\\simcabstract{The numbers of this page are read from the report itself when the book is built: the Category '
            'table of the catalogue (chapter~\\ref{translation_report-06u5fcatalogue}), the totals of the generated routine '
            'map (appendix~\\ref{translation_report-fortranu5froutineu5fmap}) and the levels of the validation framework '
            '(chapter~\\ref{translation_report-02u5fvalidation}).}\n'
            '\\simcdashtiles{%d}{%s}{%s}{%s}{%d}\n'
            '\\section*{Findings by Category}\n\\begin{simcdashbars}\n%s\n\\end{simcdashbars}\n'
            '\\section*{The validation ladder}\n\\begin{center}\\includegraphics[width=0.8\\linewidth]{%s}\\end{center}\n'
            '\\begin{simcdashlevels}\n%s\n\\end{simcdashlevels}\n\\clearpage\n'
            % (total, m.group(1), m.group(2), m.group(3), len(levels), '\n'.join(bars), 'validation_ladder', '\n'.join(lv)))


# ----------------------------------------------------------------------------------------------------------------------

BOOKS_JSON = 'docs/common/latex/books.json'


def find_tikz(root, stem):
    """The TikZ source docs/<edition>/figures/<stem>.tex of a figure (manual, translation or common), or None."""
    for ed in ('manual', 'translation', 'common'):
        p = os.path.join(root, 'docs', ed, 'figures', stem + '.tex')
        if os.path.exists(p):
            return p
    return None


def tex_header(kind, rel, book, md=None):
    """The header comment of a written .tex file (rel: its path in the repository)."""
    src = f'%   Converted once from {md} by tools/md2latex.py; from then on THIS FILE is the source of the\n' \
          f'%   LaTeX edition and may be edited by hand. Re-running tools/md2latex.py --write-sources for this\n' \
          f'%   chapter OVERWRITES the hand edits (see docs/README.md).\n' if md else ''
    return (f'% {rel} - {kind} of the LaTeX edition of the book "{book}" (SIMC++ documentation).\n' + src +
            '%   Compile: cmake --build <build> --target pdf, or tools/build_docs_pdf.py (figures, xelatex passes,\n'
            '%   makeindex with docs/common/latex/simcpp.ist); by hand, see docs/README.md. XeLaTeX, class\n'
            '%   docs/common/latex/simcpp.cls (packages: fontspec, tikz, xcolor, hyperref, listings, longtable, booktabs,\n'
            '%   titlesec, titletoc, fancyhdr, makeidx, preview, ...); fonts TeX Gyre Pagella, TeX Gyre Heros, DejaVu Sans\n'
            '%   Mono. The figures are built first from docs/{manual,translation}/figures/*.tex (preview.sty) into PDFs.\n')


def main(argv):
    ap = argparse.ArgumentParser(description='Markdown manuals -> LaTeX edition of the books (SIMC++)')
    ap.add_argument('--book', action='append', required=True)
    ap.add_argument('--source-root', required=True)
    mode = ap.add_mutually_exclusive_group(required=True)
    mode.add_argument('--write-sources', action='store_true',
                      help='(re)write the committed chapter .tex files of the book from the Markdown (OVERWRITES hand '
                           'edits); with --chapter only those chapters')
    mode.add_argument('--generated', metavar='OUTDIR',
                      help='write the build-time files into OUTDIR: simcpp_version.tex (git describe, commit date, short footer label) and '
                           'the dashboard page of the translation report')
    mode.add_argument('--check', action='store_true', help='convert in memory and report the errors only')
    ap.add_argument('--chapter', action='append', default=[], help='Markdown file name (e.g. 04_inputs.md)')
    ap.add_argument('--skeleton', action='store_true', help='with --write-sources: also rewrite the book .tex')
    a = ap.parse_args(argv[1:])
    root = os.path.abspath(a.source_root)
    with open(os.path.join(root, BOOKS_JSON), encoding='utf-8') as f:
        books = json.load(f)
    errors = []
    if a.generated:
        os.makedirs(a.generated, exist_ok=True)
        version, date = git_meta(root)
        with open(os.path.join(a.generated, 'simcpp_version.tex'), 'w', encoding='utf-8') as f:
            f.write('%% written by tools/md2latex.py --generated\n\\renewcommand\\simcbuildversion{%s}'
                    '\\renewcommand\\simcbuilddate{%s}\n\\renewcommand\\simcbuildshortversion{%s}\n'
                    % (esc_text(version), esc_text(date), esc_text(short_label(version, date))))
        for name in a.book:
            if books.get(name, {}).get('dashboard'):
                with open(os.path.join(a.generated, name + '_dashboard.tex'), 'w', encoding='utf-8') as f:
                    f.write('% written by tools/md2latex.py --generated from the translation report data: do not edit\n'
                            + dashboard(root, errors))
        for e in errors:
            print(e)
        return 1 if errors else 0
    load_vocabulary(root)
    params = parameter_names(root)
    written = 0
    for name in a.book:
        if name not in books:
            print(f'md2latex: unknown book {name} (known: {", ".join(books)})', file=sys.stderr)
            return 2
        spec = books[name]
        bk = Book(name, spec, root, None, None, books, errors)
        bk.collect()
        has_ref = any('04_inputs.md' in c for p in spec['parts'] for c in p['chapters'])
        bk.params = {p: ('param:' + label_safe(p)) if has_ref else None for p in params}
        skeleton, files = bk.convert()
        if not a.write_sources:
            continue
        ldir = os.path.join(root, spec['latex_dir'])
        for rel, text in files.items():
            stem = os.path.basename(rel)
            if a.chapter and stem + '.md' not in a.chapter:
                continue
            path = os.path.join(ldir, rel + '.tex')
            os.makedirs(os.path.dirname(path), exist_ok=True)
            md = os.path.relpath(os.path.join(bk.dir, stem + '.md'), root)
            with open(path, 'w', encoding='utf-8') as f:
                f.write(tex_header('chapter', os.path.relpath(path, root), name, md) + text)
            written += 1
        if a.skeleton:
            path = os.path.join(ldir, name + '.tex')
            with open(path, 'w', encoding='utf-8') as f:
                f.write(tex_header('main file', os.path.relpath(path, root), name) +
                        '%   Structure (parts, chapter order) is edited HERE; docs/common/latex/books.json only drives\n'
                        '%   tools/md2latex.py when chapters are re-converted from the Markdown.\n' + skeleton)
            written += 1
    for e in errors:
        print(e)
    print(f'md2latex: {len(a.book)} book(s), {written} file(s) written, {len(errors)} error(s)')
    return 1 if errors else 0


if __name__ == '__main__':
    sys.exit(main(sys.argv))
