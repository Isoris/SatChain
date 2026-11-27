"""lengthfirst_ktol_check.py (2026-11-18): subfamilies of named families of a length-first build under stricter choices of the number
of groups (KTOL = how far below the best silhouette the finest partition may be; 0.02 = the rule in use, 0 = best score only).
Same inputs as lengthfirst_sweep.py; prints one line per family x KTOL (number of subfamilies, status, silhouette, scores by k).
usage (SATCHAIN_LENGTHFIRST=1 or 2, SATCHAIN_SUBDEPTH=1): lengthfirst_ktol_check.py <G> <build dir of G> <family> [family ...]"""
import sys, os, csv, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import denovo_final as df
csv.field_size_limit(1 << 30)
G, D = sys.argv[1:3]; FAMS = sys.argv[3:]
rd = lambda p: csv.DictReader(open(p), delimiter='\t')
seq = {(r['array_id'], r['monomer_class']): r['sequence'] for r in rd(f'{D}/support.tsv')}
fams = {r['family']: r for r in rd(f'{D}/families.tsv')}
mem = collections.defaultdict(list)
for r in rd(f'{D}/classes_families.tsv'):
    if r['family'] in FAMS: mem[r['family']].append((r['array_id'], r['monomer_class']))
cop = collections.defaultdict(list)
for r in rd(f'{D}/sampled_copies.tsv'):
    if r['family'] in FAMS: cop[r['family']].append(((r['array_id'], r['monomer_class']), r['sequence']))
for f in FAMS:
    a, b = fams[f]['representative'].split('|'); pick = cop[f]
    for kt in (0.02, 0.01, 0.005, 0.0):
        df.KTOL = kt
        F, info, cl, lab, keep = df.subfam((f, seq[(a, b)], [p[1] for p in pick], [p[0] for p in pick], {k: seq[k] for k in mem[f]}, [None] * len(pick), [None] * len(pick)))
        print(f"{G}\t{f}\tKTOL={kt}\tsubfamilies={len(set(cl.values()))}\tstatus={info['status']}\tsilhouette={info['silhouette']}\tlinked={info['diagnostic']}\tscores_by_k={info.get('k_scores')}", flush=True)
