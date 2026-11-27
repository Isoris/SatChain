"""p9_collect.py (2026-11-17, pattern 9 'three regimes of variation'; reads the chain tables and the definitions, changes nothing).
One streaming pass over the step-03 copy tables of a genome (array by array, never the whole table in memory). For every complex family
of the candidate definitions (denovo_final_2026-11-17b) with >= MINFAM good copies: every copy of its classes is listed in genome order
(meta table); the eligible ones (complete, step-03 identity >= MINID) are projected onto the family representative with the copy-end
repair of denovo_final.project_anchored (one column per position of the representative; 4 = gap / missing) and stored as one int8
matrix per family. At most CAPSTORE eligible copies per (family, array) are stored (the first ones in genome order, so order tests keep
consecutive copies). Runs = maximal stretches of copies that touch in the genome inside one array; run position and run length are kept
for the interior / run-end test; cen = copy midpoint inside the candidate centromere interval of its chromosome
(run/runs_of_record/<G>/centromere_check.tsv).
Outputs patterns_2026-11-17/P9_variation_regimes/collect/<G>/<family>.npy, <family>.meta.tsv, families_collected.tsv
usage: p9_collect.py <G>"""
import sys, os, csv, collections, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import denovo_final as df
csv.field_size_limit(1 << 30)
G = sys.argv[1]; MINFAM = 100; MINID = 85.0; CAPSTORE = 20000
R = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); DB = f'{R}/denovo_final_2026-11-17b/{G}'; DA = f'{R}/denovo_final_2026-11-17/{G}'
OUT = f'{R}/patterns_2026-11-17/P9_variation_regimes/collect/{G}'; os.makedirs(OUT, exist_ok=True); t0 = time.time()
cm = {}; good = collections.Counter()
for r in csv.DictReader(open(f'{DB}/classes_families.tsv'), delimiter='\t'):
    if r['sequence_type'] == 'complex' and r['family'] != 'unsupported': cm[(r['array_id'], r['monomer_class'])] = [r['family'], r['subfamily'], r['letter'], 'NA']; good[r['family']] += int(r['good_copies'])
for r in csv.DictReader(open(f'{DA}/classes_families.tsv'), delimiter='\t'):
    k = (r['array_id'], r['monomer_class'])
    if k in cm: cm[k][3] = r['subfamily']
fams = {f for f, v in good.items() if v >= MINFAM}; cm = {k: v for k, v in cm.items() if v[0] in fams}; arrs = {k[0] for k in cm}
sup = {r['array_id'] + '|' + r['monomer_class']: r['sequence'] for r in csv.DictReader(open(f'{DB}/support.tsv'), delimiter='\t')}
ref = {r['family']: sup[r['representative']].upper() for r in csv.DictReader(open(f'{DB}/families.tsv'), delimiter='\t') if r['family'] in fams}; del sup
cen = {r['chrom']: (int(r['cen_start0']), int(r['cen_end'])) for r in csv.DictReader(open(f'{R}/run/runs_of_record/{G}/centromere_check.tsv'), delimiter='\t') if r['cen_start0'] not in ('', 'NA')}
ROWS = collections.defaultdict(list); META = {}; nst = collections.Counter(); stats = collections.Counter(); seen_arr = set()
HEAD = 'family\tarray\tclass\tsubfamily\tsubfamily_applied\tletter\tchrom\tstart0\tend\tstrand\tidentity\tcomplete\teligible\trow\tanchored\trun\trun_len\trun_pos\tarray_copies\tarray_idx\tcen\n'
def meta(f):
    if f not in META: META[f] = open(f'{OUT}/{f}.meta.tsv', 'w', newline='\n'); META[f].write(HEAD)
    return META[f]
def do_array(a, rs):
    if a in seen_arr: stats['array_seen_twice'] += 1
    seen_arr.add(a)
    rs.sort(key=lambda x: x[0]); n = len(rs); run = [0] * n; rp = [0] * n; k = 0
    for i in range(1, n):
        if rs[i][0] != rs[i - 1][1]: k += 1
        run[i] = k
    rl = collections.Counter(run); first = {}
    for i in range(n): first.setdefault(run[i], i); rp[i] = i - first[run[i]]
    for i, (st, en, sd, cl, idn, comp, sq, ch) in enumerate(rs):
        v = cm.get((a, cl))
        if v is None: continue
        f = v[0]; stats['copies'] += 1
        try: idf = float(idn)
        except ValueError: idf = float('nan')
        el = comp == 'complete' and idf >= MINID; row = -1; anc = 0
        if el and nst[(f, a)] < CAPSTORE:
            gp = rs[i - 1] if i and rs[i - 1][1] == st and rs[i - 1][2] == sd else None; gn = rs[i + 1] if i + 1 < n and rs[i + 1][0] == en and rs[i + 1][2] == sd else None
            nxt, prv = (gn, gp) if sd == '+' else (gp, gn)
            x = df.project_anchored(ref[f], sq, nxt[6] if nxt else None, prv[6] if prv else None)
            row = len(ROWS[f]); ROWS[f].append(x[0]); anc = x[3]; nst[(f, a)] += 1; stats['stored'] += 1; stats['anchored'] += anc
        elif el: stats['eligible_over_cap'] += 1
        c = cen.get(ch); inc = int(bool(c) and c[0] <= (st + en) // 2 < c[1])
        meta(f).write(f'{f}\t{a}\t{cl}\t{v[1]}\t{v[3]}\t{v[2]}\t{ch}\t{st}\t{en}\t{sd}\t{idn}\t{int(comp == "complete")}\t{int(el)}\t{row}\t{anc}\t{run[i]}\t{rl[run[i]]}\t{rp[i]}\t{n}\t{i}\t{inc}\n')
for d in (f'{R}/out/fClaHyb_{G}_satellites', f'{R}/new03_{G}'):
    with open(d + '/03_monomer_copies.tsv', newline='') as fh:
        rd = csv.reader(fh, delimiter='\t'); h = next(rd); ia, ic, ii, ico, isq, ich, ist, ien, isd = (h.index(x) for x in ('array_id', 'monomer_class', 'best_alignment_identity', 'complete_or_truncated', 'sequence', 'chrom', 'genomic_start_0based', 'genomic_end', 'strand'))
        cur = None; buf = []
        for r in rd:
            if r[ia] != cur:
                if buf: do_array(cur, buf)
                cur = r[ia]; buf = []
            if cur in arrs: buf.append((int(r[ist]), int(r[ien]), r[isd], r[ic], r[ii], r[ico], r[isq].upper(), r[ich]))
        if buf: do_array(cur, buf)
    print(d, dict(stats), f'{(time.time() - t0) / 60:.1f} min', flush=True)
for f in META: META[f].close()
with open(f'{OUT}/families_collected.tsv', 'w', newline='\n') as fh:
    fh.write('family\tunit_bp\tcopies_stored\tarrays\trepresentative_sequence\n')
    for f in sorted(ROWS, key=lambda f: -len(ROWS[f])):
        M = np.array(ROWS[f], np.int8); np.save(f'{OUT}/{f}.npy', M); fh.write(f'{f}\t{len(ref[f])}\t{len(M)}\t{sum(1 for k in nst if k[0] == f)}\t{ref[f]}\n')
print('done', dict(stats), f'MINID {MINID} CAPSTORE {CAPSTORE}; {(time.time() - t0) / 60:.1f} min')
