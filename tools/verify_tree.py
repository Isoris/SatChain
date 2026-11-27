"""verify_tree.py: review by risk. Splits the files of code/ into three piles and writes what each pile needs:
  UNCHANGED  md5 of the file == md5 of its source file ON DISK NOW (not the md5 recorded at assembly): nothing to read
             -> review/VERIFY_unchanged_md5.tsv  (file, source, md5, result ok / SOURCE MOVED / DIFFERS)
  EDITED     one unified diff per file against its source -> review/DIFFS_edited_scripts.patch (read this, not the files)
             and review/DIFFS_summary.tsv (file, lines added, lines removed)
  NEW        no source: these never ran before v5.0 and deserve a full read -> listed in review/NEW_code_to_read.tsv with line counts
Also checks the frozen step-03 list. usage: python -B -P -X utf8 tools/verify_tree.py"""
import csv, difflib, hashlib, os, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); CODE = os.path.join(ROOT, 'code'); REV = os.path.join(ROOT, 'review')
def md5(p): return hashlib.md5(open(p, 'rb').read()).hexdigest()
def rd(p): return list(csv.DictReader(open(p, encoding='utf-8'), delimiter='\t')) if os.path.exists(p) else []
src = {}
for t in ('SOURCES.tsv', 'SOURCES_lanes.tsv'):
    for r in rd(os.path.join(HERE, t)):
        if r['v5_path'].startswith('code/'): src[r['v5_path'][5:]] = r['source_path']
EXTRA = {'palette_v47.py': r'F:\data\SatChain_classify\figures\ideogram\palette_v47.py', 'palette_v46.py': r'F:\data\SatChain_classify\figures\ideogram\palette_v46.py',
         'satellite_style.py': r'F:\data\SatChain\figures\paper_figures\code\satellite_style.py', 'e_compound_scan.py': os.path.join(CODE, 'compound_scan_v4.py')}
src.update(EXTRA)
files = []
for dp, dn, fn in os.walk(CODE):
    dn[:] = [d for d in dn if d != '__pycache__']
    files += [os.path.relpath(os.path.join(dp, f), CODE).replace(os.sep, '/') for f in fn if f.endswith(('.py', '.sh', '.R'))]
un, ed, new, patch = [], [], [], []
for f in sorted(files):
    p = os.path.join(CODE, f); s = src.get(f)
    if not s: new.append((f, sum(1 for _ in open(p, encoding='utf-8', errors='replace')))); continue
    if not os.path.exists(s): un.append((f, s, md5(p), 'SOURCE MOVED: cannot verify')); continue
    if md5(p) == md5(s): un.append((f, s, md5(p), 'ok')); continue
    a = open(s, encoding='utf-8', errors='replace').read().replace('\r\n', '\n').split('\n'); b = open(p, encoding='utf-8', errors='replace').read().replace('\r\n', '\n').split('\n')
    if a == b: un.append((f, s, md5(p), 'ok (line endings only)')); continue
    d = list(difflib.unified_diff(a, b, fromfile=s, tofile='v5.0/code/' + f, lineterm='', n=2))
    ed.append((f, s, sum(1 for l in d if l.startswith('+') and not l.startswith('+++')), sum(1 for l in d if l.startswith('-') and not l.startswith('---')))); patch += d + ['']
def wr(name, head, rows):
    with open(os.path.join(REV, name), 'w', encoding='utf-8', newline='\n') as fh:
        fh.write('\t'.join(head) + '\n'); [fh.write('\t'.join(map(str, r)) + '\n') for r in rows]
wr('VERIFY_unchanged_md5.tsv', ['file', 'source_path', 'md5', 'result'], un)
wr('DIFFS_summary.tsv', ['file', 'source_path', 'lines_added', 'lines_removed'], ed)
wr('NEW_code_to_read.tsv', ['file', 'lines'], new)
open(os.path.join(REV, 'DIFFS_edited_scripts.patch'), 'w', encoding='utf-8', newline='\n').write('\n'.join(patch))
bad = [u for u in un if not u[3].startswith('ok')]
fz = os.path.join(CODE, 'step03_freeze', 'FROZEN_MD5_v50.txt'); fbad = []
for l in open(fz):
    m, n = l.split(); n = n.lstrip('*')
    if md5(os.path.join(CODE, n)) != m: fbad.append(n)
print(f'unchanged {len(un)} ({len(bad)} not verified: {[b[0] for b in bad][:6]}); edited {len(ed)} (+{sum(e[2] for e in ed)} / -{sum(e[3] for e in ed)} lines); new {len(new)} ({sum(n[1] for n in new)} lines)')
print('frozen step-03 files:', 'all match' if not fbad else f'MISMATCH {fbad}')
print('largest diffs:', ', '.join(f'{e[0]} +{e[2]}/-{e[3]}' for e in sorted(ed, key=lambda e: -(e[2] + e[3]))[:8]))
sys.exit(1 if bad or fbad else 0)
