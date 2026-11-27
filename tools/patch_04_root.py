"""patch_04_root.py: 61 scripts took the DATA root as 'the parent of the folder holding this script' (R = ... or V = ...). In v5.0 the
code tree and the run tree are different folders, so that root would be the code tree. Each such line now reads SATCHAIN_ROOT first (the
run root the driver exports) and keeps the old value as the fallback, so a copy of code/ inside a run tree still works as before."""
import os, re, sys, datetime
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from patch_lib import CODE, LOG
OLD = "os.path.dirname(os.path.dirname(os.path.abspath(__file__)))"; NEW = "(os.environ.get('SATCHAIN_ROOT') or " + OLD + ")"
n = 0
with open(LOG, 'a', encoding='utf-8', newline='\n') as log:
    for f in sorted(os.listdir(CODE)):
        if not f.endswith('.py') or f in ('satchain_v5.py', 'sc5.py'): continue
        p = os.path.join(CODE, f); raw = open(p, 'rb').read(); nl = '\r\n' if b'\r\n' in raw else '\n'; s = raw.decode('utf-8').replace('\r\n', '\n'); out = []; hit = 0
        for line in s.split('\n'):
            if re.match(r'^(R|V) = ' + re.escape(OLD), line) and NEW not in line: line = line.replace(OLD, NEW, 1); hit += 1
            out.append(line)
        if hit:
            open(p, 'wb').write('\n'.join(out).replace('\n', nl).encode('utf-8')); n += 1
            log.write(f'{datetime.date.today()}\t{f}\tROOT: the data root is SATCHAIN_ROOT (the run root) when set; before: always the parent of the code folder\n')
print(n, 'files patched')
