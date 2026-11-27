"""patch_17 (2026-11-26): wording of the fork stages in dag/stages.toml for the non-exclusive fork (no wiring change here)."""
import io, os, sys
p = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'dag', 'stages.toml'); s = io.open(p, encoding='utf-8', newline='').read()
P = [
 ('title = "FORK: route every stretch of copies to satDNA / small repeats / unrouted (with reason)"',
  'title = "FORK, size bins: unit size of every stretch of copies under both rule sets (report columns; no copy is moved)"'),
 ('  "route | sizerule.py | satDNA (unit >= 100 bp and the tandem floor), small_repeat (micro, mini), or unrouted with a reason; both rule sets computed",',
  '  "size bin | sizerule.py | micro / mini / >= 100 bp under both rule sets, and the tandem floor; a REPORT column: the label of a repeat comes from stage fork_evidence, not from length",'),
 ('title = "GATE gfork: no copy and no array lost by the routing; every unrouted segment has a reason"',
  'title = "GATE gfork: no copy and no array lost in the size-bin table; every segment below the floor has a reason"'),
 ('title = "SPLIT: the step-03 tables of each lane (satDNA lane = out/, new03_<G>/; small-repeat lane; unrouted sink)"',
  'title = "PATH TABLES: every copy stays on the satDNA path (out/, new03_<G>/); small-unit view for the E path; sink table"'),
 ('  "lane of a copy | fork_split.py + sizerule.py | size class of its unit (primitive period of the class consensus): satellite -> satDNA lane, micro and mini -> small-repeat lane",',
  '  "non-exclusive | fork_split.py --mode layers | every step-03 copy is written to the satDNA path, byte-identical to step 03; a copy with a micro or mini unit is ALSO in the small-unit view",'),
 ('  "satDNA lane tables | fork_split.py | out/ and new03_<G>/: the copy and consensus tables the definitions and the catalogue read (mode split: units >= 100 bp only; mode annotate: all copies, as v4.9b)",',
  '  "satDNA path tables | fork_split.py | out/ and new03_<G>/: the copy and consensus tables the definitions and the catalogue read: ALL copies (mode split, units >= 100 bp only, is not the design and is kept only to reproduce the first build)",'),
 ('  "small-repeat lane tables | fork_split.py | fork/<G>/small_lane/<set>/: the same tables for the small-repeat path",',
  '  "small-unit view | fork_split.py | fork/<G>/small_lane/<set>/: the same tables restricted to micro and mini units, read by the small-repeat / E path",'),
 ('title = "GATE gsplit: every copy is in exactly one lane; the lanes add up to step 03"',
  'title = "GATE gsplit: no copy leaves the satDNA path (path tables = step 03); the size bins add up"'),
]
for old, new in P:
    if new in s: continue
    if s.count(old) != 1: sys.exit(f'!! {s.count(old)} x {old[:60]!r}')
    s = s.replace(old, new)
io.open(p, 'w', encoding='utf-8', newline='').write(s); print('ok')
