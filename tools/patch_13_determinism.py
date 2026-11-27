"""patch_13_determinism.py (2026-11-26), found by tests/equiv_definitions.sh:
family_gap_cut.py ordered the classes of a family by consensus length only, taking them from a SET: classes of equal length came in
the order of Python's string hash, which changes from one process to the next (the drivers ran python with -E, so PYTHONHASHSEED
could not even be set). The order changes the float32 sums of the average-linkage tree in the last digits, so the gap cut of a
family moved by up to 0.07 identity points between two runs on identical input (v4.9b code, test tree: 3 of 94 Gar and 3 of 92 Mac
families; the pieces were the same in the test, but a cut next to a join can change which classes split).
Fix: ties are broken by the class name, so the order is fixed. The driver now also runs every stage with PYTHONHASHSEED=0."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from patch_lib import Patch
p = Patch('family_gap_cut.py')
p.rep("for f in fams for r in mem[f]}, key=lambda k: len(seq[k])); ix = {k: i for i, k in enumerate(names)}",
      "for f in fams for r in mem[f]}, key=lambda k: (len(seq[k]), k)); ix = {k: i for i, k in enumerate(names)}   # v5.0: ties by name (was the hash order of a set)",
      'DETERMINISM (equivalence test): classes of equal length were ordered by the string hash of the process, so the gap cut of a family moved by up to 0.07 points between runs on identical input; ties are now broken by class name')
p.save()
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
q = os.path.join(R, 'code', 'satchain_v5.py'); s = open(q, encoding='utf-8').read()
a = "        e = dict(os.environ, PYTHONIOENCODING='utf-8', PYTHONDONTWRITEBYTECODE='1', SATCHAIN_ROOT=ctx.run,"
assert s.count(a) == 1
s = s.replace(a, "        e = dict({k: v for k, v in os.environ.items() if k not in ('PYTHONPATH', 'PYTHONHOME', 'PYTHONSTARTUP', 'PYTHONUSERBASE')},   # what -E kept out\n                 PYTHONHASHSEED='0', PYTHONIOENCODING='utf-8', PYTHONDONTWRITEBYTECODE='1', SATCHAIN_ROOT=ctx.run,   # one hash seed for every stage: set / dict order cannot differ between runs")
open(q, 'w', encoding='utf-8', newline='\n').write(s)
q = os.path.join(R, 'config', 'settings.toml'); s = open(q, encoding='utf-8').read()
a = 'cmd = "python -B -E -P -X utf8"     # -B: no __pycache__ (F: has 1 MB clusters); -E -P: no user-site surprises'
assert a in s
s = s.replace(a, 'cmd = "python -B -P -X utf8"        # -B: no __pycache__ (F: has 1 MB clusters); -P: script folder not forced on the path. No -E: the driver\n                                    # removes PYTHONPATH / PYTHONHOME / PYTHONSTARTUP itself and sets PYTHONHASHSEED=0 (with -E the hash seed could not be fixed)')
open(q, 'w', encoding='utf-8', newline='\n').write(s)
print('driver: PYTHONHASHSEED=0 for every stage; settings: python without -E')
