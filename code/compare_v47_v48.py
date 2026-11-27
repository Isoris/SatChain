#!/usr/bin/env python3
"""v4.8 vs v4.7 headline numbers (2026-11-10). Rows: every key of the regenerate_numbers tables (both computed by code/regenerate_numbers_v48.py:
v4.7 = logs/NUMBERS_v47_recomputed.tsv on the v4.7 final folder, v4.8 = final/NUMBERS_v48.tsv), plus satellite % of genome, families by
class and tier (59 catalogues), candidate centromeres per chromosome (runs_of_record/<G>/centromere_check.tsv) and the largest satellite
run cluster per chromosome (cen_candidate_ror). Reason column from code/reasons_v48.tsv (key prefix -> reason, written after inspection).
usage: compare_v47_v48.py <v47 final> <v48 final> <v47 numbers tsv> <v48 numbers tsv> <reasons tsv> <out tsv>
v4.9 copy (2026-11-18): SATCHAIN_COMPARE_LABELS=<old>,<new> (default v47,v48) names the two value columns of the output (e.g. v48,v49);
with the default the output is unchanged."""
import os as _os5, sys as _sys5; _sys5.path.insert(0, _os5.path.dirname(_os5.path.abspath(__file__))); import sc5   # v5.0: genomes and paths from config
import sys, csv, collections, os
F47, F48, N47, N48, RS, OUT = sys.argv[1:7]
L0, L1 = (os.environ.get('SATCHAIN_COMPARE_LABELS', 'v47,v48').split(',') + ['v47', 'v48'])[:2]
FA = sc5.path('func_root')   # v5.0: from settings.toml
def rows(p): return list(csv.DictReader(open(p), delimiter='\t')) if os.path.exists(p) else []
reasons = [(r['key_prefix'], r['reason']) for r in rows(RS)]
def why(k, a, b):
    if a == b: return 'unchanged'
    key, hap = k.rsplit('|', 1)
    for p, t in reasons:
        pk, ph = (p.rsplit('|', 1) + [''])[:2] if '|' in p else (p, '')
        if key.startswith(pk) and ph in ('', hap): return t
    return 'UNEXPLAINED'
out = []
def add(k, G, a, b, src):
    try: d = f'{float(b) - float(a):+.4g}'
    except Exception: d = 'same' if a == b else 'changed'
    out.append(dict(key=k, haplotype=G, **{L0: a, L1: b}, change=d, reason=why(f'{k}|{G}', str(a), str(b)), source=src))
n47 = {r['key']: r for r in rows(N47)}; n48 = {r['key']: r for r in rows(N48)}
for k in list(n48) + [k for k in n47 if k not in n48]:
    for G in (*sc5.genomes(), 'pooled'):
        a = n47.get(k, {}).get(G, ''); b = n48.get(k, {}).get(G, '')
        if a == '' and b == '': continue
        add(k, G, a, b, (n48.get(k) or n47.get(k))['source'])
for G in sc5.genomes():
    gl = sum(int(l.split()[1]) for l in open(sc5.fasta(G) + '.fai'))
    C = {v: rows(f'{F}/cat59/59_catalogue_{G}.tsv') for v, F in (('v47', F47), ('v48', F48))}
    def cls(r): return r['element_class'].split(':')[0]
    for c in ('satellite', 'gene_array', 'unresolved'):
        a, b = (sum(int(r['bp']) for r in C[v] if cls(r) == c) for v in ('v47', 'v48'))
        add(f'{c} % of LG genome ({gl} bp)', G, f'{100 * a / gl:.4f}', f'{100 * b / gl:.4f}', '59_catalogue / .fai')
        a, b = (len({r['family_v46'] for r in C[v] if cls(r) == c}) for v in ('v47', 'v48'))
        add(f'families: {c} (family_v46)', G, a, b, '59_catalogue')
    for t in ('core', 'major', 'minor', 'rare'):
        a, b = (len({r['family_v46'] for r in C[v] if cls(r) == 'satellite' and r['tier'] == t}) for v in ('v47', 'v48'))
        add(f'satellite families in tier {t}', G, a, b, '59_catalogue tier')
        a, b = (f"{sum(int(r['bp']) for r in C[v] if cls(r) == 'satellite' and r['tier'] == t) / 1e6:.3f}" for v in ('v47', 'v48'))
        add(f'satellite Mb in tier {t}', G, a, b, '59_catalogue tier')
    a, b = (sum(1 for r in C[v] if cls(r) != 'satellite' and r['cen_candidate_ror'] == 'yes') for v in ('v47', 'v48'))
    add('non-satellite runs flagged cen_candidate_ror=yes (must be 0 in v4.8)', G, a, b, '59_catalogue')
    a, b = (sum(1 for r in C[v] if cls(r) != 'satellite' and r['putative_centromeric_array_L1'] == 'yes') for v in ('v47', 'v48'))
    add('non-satellite runs flagged putative_centromeric_array_L1=yes', G, a, b, '59_catalogue')
    K = {v: {r['chrom']: r for r in rows(f'{F}/runs_of_record/{G}/centromere_check.tsv')} for v, F in (('v47', F47), ('v48', F48))}
    for ch in sorted(set(K['v47']) | set(K['v48'])):
        a, b = K['v47'].get(ch, {}), K['v48'].get(ch, {})
        f = lambda r: f"{r.get('verdict', 'NA')};{r.get('dominant_family', 'NA')};support={r.get('support', 'NA')}" if r else 'NA'
        add(f'candidate centromere {ch}', G, f(a), f(b), 'runs_of_record centromere_check (L1 candidate interval, verdict;dominant family;satellite share)')
    for v in ('v47', 'v48'): pass
    R = {}
    for v in ('v47', 'v48'):
        d = collections.defaultdict(collections.Counter)
        for r in C[v]:
            if cls(r) == 'satellite' and r['cen_candidate_ror'] == 'yes': d[r['chrom']][r['family_v46']] += int(r['bp'])
        R[v] = d
    for ch in sorted(set(R['v47']) | set(R['v48'])):
        f = lambda c: (lambda t: f"{t[0][0]};{sum(c.values()) / 1e3:.1f}kb" if t else 'none')(c.most_common(1))
        add(f'largest satellite cluster {ch} (dominant family; kb)', G, f(R['v47'].get(ch, collections.Counter())), f(R['v48'].get(ch, collections.Counter())), '59_catalogue cen_candidate_ror')
with open(OUT, 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=['key', 'haplotype', L0, L1, 'change', 'reason', 'source'], delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(out)
c = collections.Counter(r['reason'] == 'unchanged' for r in out); print('rows', len(out), 'unchanged', c[True], 'changed', c[False], 'UNEXPLAINED', sum(r['reason'] == 'UNEXPLAINED' for r in out))
