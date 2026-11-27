import io, os, sys
p = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'tests', 'run_claims.py'); s = io.open(p, encoding='utf-8', newline='').read()
P = [
 ("DS, RS = split('split'); DA, RA = split('annotate')", "DS, RS = split('split'); DA, RA = split('layers')"),
 ("@claim('C06', 'Split: each copy is in exactly one lane; mode split puts only units >= 100 bp in the satDNA lane; the unrouted sink table is written'",
  "@claim('C06', 'Legacy mode split (NOT the design, kept to reproduce the first build): one lane per copy, units >= 100 bp only on the satDNA path; sink table written'"),
 ("@claim('C07', 'Split, mode annotate: the satDNA-lane table is byte-identical to the step-03 table (v4.9b behaviour kept for comparison)', 'unit: synthetic; tree: cmp against s03_pristine when fork_mode = annotate')",
  "@claim('C07', 'NON-EXCLUSIVE FORK (default mode layers): every copy stays on the satDNA path: its table is byte-identical to step 03, and the small-unit view holds the micro / mini copies as well', 'unit: synthetic; fork_split.py --mode layers')"),
 ("    return a == b, 'identical' if a == b else 'differs'",
  "    sm = rd(os.path.join(DA, 'small', 'existing', '03_monomer_copies.tsv')); ok = a == b and RA.returncode == 0 and {r['observed_length_bp'] for r in sm} == {'30', '42'}\n"
  "    return ok, ('satDNA path identical to step 03' if a == b else 'satDNA path differs') + f'; small-unit view {len(sm)} copies (also on the satDNA path)'"),
]
for old, new in P:
    if new in s: continue
    if s.count(old) != 1: sys.exit(f'!! {s.count(old)} x {old[:60]!r}')
    s = s.replace(old, new)
io.open(p, 'w', encoding='utf-8', newline='').write(s); print('ok')
