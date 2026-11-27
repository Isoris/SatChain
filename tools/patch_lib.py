"""patch_lib.py: exact, counted text replacements for the v5.0 edits of copied scripts. Every edit is appended to tools/EDITS.tsv
(file, what, why), which CHANGES.md is generated from. A replacement whose old text is not found exactly `count` times stops."""
import datetime, os
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.join(os.path.dirname(HERE), 'code'); LOG = os.path.join(HERE, 'EDITS.tsv')


class Patch:
    def __init__(self, name):
        self.name = name; self.p = os.path.join(CODE, name); self.raw = open(self.p, 'rb').read()
        self.nl = '\r\n' if b'\r\n' in self.raw else '\n'; self.s = self.raw.decode('utf-8').replace('\r\n', '\n'); self.notes = []

    def rep(self, old, new, why, count=1):
        n = self.s.count(old)
        if n == 0 and (not new or new in self.s): return self   # already applied (the patch scripts can be run again)
        if n != count: raise SystemExit(f'!! {self.name}: expected {count} occurrence(s), found {n}: {old[:90]!r}')
        # guard (2026-11-26): a replacement that ends in a comment must end its line; inserted before more code it turns that code into comment text
        if '#' in new.rsplit('\n', 1)[-1] and not new.endswith('\n'):
            i = self.s.find(old)
            while i != -1:
                rest = self.s[i + len(old):].split('\n', 1)[0]
                if rest.strip() and not rest.lstrip().startswith('#'):
                    tail = new.rsplit('\n', 1)[-1]; q = None; cut = None
                    for j, ch in enumerate(tail):          # is the '#' outside a string literal?
                        if q: q = None if ch == q else q
                        elif ch in '\'"': q = ch
                        elif ch == '#': cut = j; break
                    if cut is not None: raise SystemExit(f'!! {self.name}: the replacement ends in a comment but the line goes on with code ({rest.strip()[:60]!r}): it would comment that code out')
                i = self.s.find(old, i + 1)
        self.s = self.s.replace(old, new); self.notes.append(why); return self

    def header(self, text):
        """a v5.0 note after the module docstring's first line is not attempted: the note goes to the top as comments"""
        lines = self.s.split('\n'); i = 1 if lines and lines[0].startswith('#!') else 0
        self.s = '\n'.join(lines[:i] + ['# v5.0 (2026-11-25): ' + t for t in text] + lines[i:]); return self

    def save(self):
        if not self.notes: return
        open(self.p, 'wb').write(self.s.replace('\n', self.nl).encode('utf-8'))
        new = not os.path.exists(LOG)
        with open(LOG, 'a', encoding='utf-8', newline='\n') as fh:
            if new: fh.write('date\tfile\tchange\n')
            for w in self.notes: fh.write(f'{datetime.date.today()}\t{self.name}\t{w}\n')
        print(f'patched {self.name}: {len(self.notes)} edit(s)')


def use_sc5(self):
    """make `sc5` importable: one line before the first top-level import"""
    lines = self.s.split('\n')
    for i, l in enumerate(lines):
        if l.startswith('import '):
            lines.insert(i, "import os as _os5, sys as _sys5; _sys5.path.insert(0, _os5.path.dirname(_os5.path.abspath(__file__))); import sc5   # v5.0: genomes and paths from config")
            self.s = '\n'.join(lines); return self
    raise SystemExit(f'!! {self.name}: no top-level import line')
Patch.use_sc5 = use_sc5
