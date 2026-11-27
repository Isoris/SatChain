"""scan_literals.py: hard-coded species names and absolute paths in code/ (py and sh). The definition of done says: none in stage code.
usage: python -B -P -X utf8 tools/scan_literals.py [files...] [--lines]   -> tools/LITERALS.tsv (per file counts) and, with --lines, the lines"""
import os, re, sys
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.join(os.path.dirname(HERE), 'code')
SP = re.compile(r"""(?<![A-Za-z0-9_])(Gar|Mac)(?![A-Za-z0-9_])|fClaHyb|C_gar|C_mac|gariepinus|macrocephalus""")
AP = re.compile(r"""[A-Za-z]:[/\\](?:data|satchain|TE_|Users)|/mnt/[a-z]/""")
args = [a for a in sys.argv[1:] if not a.startswith('--')]; show = '--lines' in sys.argv
files = []
for dp, dn, fn in os.walk(CODE):
    dn[:] = [d for d in dn if d != '__pycache__']
    for f in fn:
        if f.endswith(('.py', '.sh')) and (not args or f in args): files.append(os.path.join(dp, f))
rows = []
for p in sorted(files):
    sp = ap = 0; code_sp = code_ap = 0; indoc = False
    for i, line in enumerate(open(p, encoding='utf-8', errors='replace'), 1):
        s = line.strip()
        if s.count('"""') % 2 == 1: indoc = not indoc; comment = True
        else: comment = indoc or s.startswith('#')
        a = bool(SP.search(line)); b = bool(AP.search(line))
        sp += a; ap += b
        if not comment: code_sp += a; code_ap += b
        if show and not comment and (a or b): print(f'{os.path.relpath(p, CODE)}:{i}: {s[:230]}')
    rows.append((os.path.relpath(p, CODE).replace(os.sep, '/'), code_sp, code_ap, sp, ap))
with open(os.path.join(HERE, 'LITERALS.tsv'), 'w', encoding='utf-8', newline='\n') as fh:
    fh.write('file\tspecies_literal_code_lines\tabsolute_path_code_lines\tspecies_lines_incl_comments\tpath_lines_incl_comments\n')
    for r in rows: fh.write('\t'.join(map(str, r)) + '\n')
print(f'{len(rows)} files; code lines with species literal: {sum(r[1] for r in rows)} in {sum(1 for r in rows if r[1])} files; with absolute path: {sum(r[2] for r in rows)} in {sum(1 for r in rows if r[2])} files')
