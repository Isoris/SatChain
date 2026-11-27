"""cen_arm_variant_test.py (2026-11-17, ANNOTATION / exploratory; reads the de novo definitions and the positional pilot, changes nothing).
Question (author): inside one subfamily (positional variant group), do the arrays in candidate centromeres carry variants of their own,
or do centromeric and arm arrays share the same diagnostic variants (then position = context only)?
1. Arrays of the pilot (positional_pilot_2026-11-17/<family>_copies.tsv); each array gets its majority variant group, and is 'cen' when
   most of its sampled copies lie in a candidate centromere interval (run/runs_of_record/<G>/centromere_check.tsv), else 'arm'.
2. Groups tested: >= 2 cen arrays and >= 2 arm arrays. All confident complete copies of those arrays (step-03 identity >= 85, complete),
   up to CAP per array, projected onto the family representative (as positional_pilot.py: one column per representative position).
3. Per array and column: frequency of each base (gaps ignored; >= 10 copies with a base). A column SEPARATES the two sides when for some
   base every cen array is >= HI and every arm array is <= LO, or the reverse ('consistent split', array level, so one big array cannot
   drive it). Also: mean absolute difference of the side means of the per-array base frequencies.
4. Null: the cen / arm labels permuted across the group's arrays (all combinations when <= 5000, else 5000 random), same statistics;
   p = share of label sets with as many separating columns (>=).
Outputs exploratory_context_2026-11-17/cen_arm_variant_test.tsv (per group), cen_arm_columns.tsv (separating columns), summary in stdout.
usage: cen_arm_variant_test.py [CAP=400]"""
import sys, os, csv, collections, itertools, random
import numpy as np, edlib
csv.field_size_limit(1 << 30)
R = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); P = f'{R}/positional_pilot_2026-11-17'; OUT = f'{R}/exploratory_context_2026-11-17'
CAP = int(sys.argv[1]) if len(sys.argv) > 1 else 400; HI, LO = 0.6, 0.4; MINB = 10
COMP = str.maketrans('ACGTN', 'TGCAN'); rc = lambda s: s.translate(COMP)[::-1]; B = {c: i for i, c in enumerate('ACGT')}
def project(ref, s):
    best = None
    for q in (s, rc(s)):
        a = edlib.align(ref[:min(len(ref), len(q))], q + q, mode='HW', task='locations')
        if a['editDistance'] >= 0 and (best is None or a['editDistance'] < best[0]): best = (a['editDistance'], q, a['locations'][0][0] % len(q))
    _, q, k = best; q = q[k:] + q[:k]
    cig = edlib.align(q, ref, mode='NW', task='path')['cigar']; row = np.full(len(ref), 4, np.int8); i = j = 0; num = ''
    for ch in cig:
        if ch.isdigit(): num += ch; continue
        n = int(num); num = ''
        if ch in '=X':
            for _ in range(n): row[j] = B.get(q[i], 4); i += 1; j += 1
        elif ch == 'I': i += n
        elif ch == 'D': j += n
    return row
def freqs(M):                                   # per column: base frequencies (4,), NaN when < MINB bases
    out = np.full((M.shape[1], 4), np.nan)
    for c in range(M.shape[1]):
        col = M[:, c]; col = col[col < 4]
        if len(col) >= MINB: out[c] = np.bincount(col, minlength=4) / len(col)
    return out
def stats(Fa, lab):                             # Fa: arrays x columns x 4; lab: bool array (True = cen)
    a, b = Fa[lab], Fa[~lab]
    with np.errstate(invalid='ignore'):
        sep = (np.all(a >= HI, axis=0) & np.all(b <= LO, axis=0)) | (np.all(a <= LO, axis=0) & np.all(b >= HI, axis=0))
        sep = sep & ~np.isnan(a).any(0) & ~np.isnan(b).any(0)
        col = sep.any(1); md = np.nanmean(np.abs(np.nanmean(a, 0) - np.nanmean(b, 0)).max(1))
    return int(col.sum()), float(md), col
rows = []; colrows = []
for G, F in (('Gar', 'GarSat03'), ('Mac', 'MacSat03'), ('Mac', 'MacSat06')):
    cen = {r['chrom']: (int(r['cen_start0']), int(r['cen_end'])) for r in csv.DictReader(open(f'{R}/run/runs_of_record/{G}/centromere_check.tsv'), delimiter='\t')}
    ref = next(r for r in csv.DictReader(open(f'{R}/denovo_v3_2026-11-16/{G}/families.tsv'), delimiter='\t') if r['family'] == F)['representative']
    refseq = next(r['sequence'] for r in csv.DictReader(open(f'{R}/denovo_v3_2026-11-16/{G}/support.tsv'), delimiter='\t') if r['array_id'] + '|' + r['monomer_class'] == ref)
    gv = collections.defaultdict(collections.Counter); inc = collections.defaultdict(lambda: [0, 0]); chrom = {}
    for r in csv.DictReader(open(f'{P}/{F}_copies.tsv'), delimiter='\t'):
        a = r['array_id']; gv[a][r['variant_group']] += 1; ce = cen.get(r['chrom']); s = int(r['start0'])
        inc[a][0] += int(bool(ce) and ce[0] <= s < ce[1]); inc[a][1] += 1; chrom[a] = r['chrom'].split('_')[-1]
    side = {a: inc[a][0] > inc[a][1] / 2 for a in inc}; grp = {a: c.most_common(1)[0][0] for a, c in gv.items()}
    groups = collections.defaultdict(list)
    for a, g in grp.items(): groups[g].append(a)
    test = {g: arr for g, arr in groups.items() if sum(side[a] for a in arr) >= 2 and sum(not side[a] for a in arr) >= 2}
    if not test: continue
    need = {a for arr in test.values() for a in arr}; seqs = collections.defaultdict(list)
    for d in (f'{R}/out/fClaHyb_{G}_satellites', f'{R}/new03_{G}'):
        with open(d + '/03_monomer_copies.tsv', newline='') as fh:
            rd = csv.reader(fh, delimiter='\t'); h = next(rd); ia, ifm, ii, ic, isq = (h.index(x) for x in ('array_id', 'family_id', 'best_alignment_identity', 'complete_or_truncated', 'sequence'))
            for r in rd:
                if r[ia] in need and r[ifm] == F and r[ic] == 'complete':
                    try:
                        if float(r[ii]) >= 85: seqs[r[ia]].append(r[isq].upper())
                    except ValueError: pass
    rng = random.Random(3)
    for g, arr in sorted(test.items()):
        Fa = []; nc = []
        for a in arr:
            s = seqs[a]; rng.shuffle(s); s = s[:CAP]; nc.append(len(s))
            Fa.append(freqs(np.array([project(refseq, x) for x in s])))
        Fa = np.array(Fa); lab = np.array([side[a] for a in arr]); obs, md, col = stats(Fa, lab)
        k = int(lab.sum()); n = len(arr); combos = list(itertools.combinations(range(n), k))
        if len(combos) > 5000: combos = [tuple(rng.sample(range(n), k)) for _ in range(5000)]
        nul = []; nmd = []
        for cmb in combos:
            l = np.zeros(n, bool); l[list(cmb)] = True; x, y, _ = stats(Fa, l); nul.append(x); nmd.append(y)
        nul = np.array(nul); nmd = np.array(nmd); p = float((nul >= obs).mean()); pm = float((nmd >= md).mean())
        rows.append(dict(family=F, variant_group=g, cen_arrays=k, arm_arrays=n - k, copies_per_array=';'.join(map(str, nc)),
                         cen_chromosomes=';'.join(chrom[a] for a in arr if side[a]), arm_chromosomes=';'.join(chrom[a] for a in arr if not side[a]),
                         separating_columns=obs, null_median=float(np.median(nul)), null_max=int(nul.max()), p_separating=round(p, 4),
                         mean_side_difference=round(md, 4), null_md_median=round(float(np.median(nmd)), 4), p_difference=round(pm, 4), label_sets=len(combos)))
        for c in np.where(col)[0]:
            ca = np.nanmean(Fa[lab][:, c], 0); ar = np.nanmean(Fa[~lab][:, c], 0)
            colrows.append(dict(family=F, variant_group=g, rep_position_1based=c + 1, cen_bases=' '.join(f'{b}:{v:.2f}' for b, v in zip('ACGT', ca)), arm_bases=' '.join(f'{b}:{v:.2f}' for b, v in zip('ACGT', ar))))
        print(f'{F} {g}: {k} cen vs {n - k} arm arrays | separating positions {obs} (label-permutation median {np.median(nul):.0f}, max {nul.max()}; p {p:.3f}) | '
              f'mean side difference {md:.3f} (null median {np.median(nmd):.3f}; p {pm:.3f}) | {len(combos)} label sets', flush=True)
with open(f'{OUT}/cen_arm_variant_test.tsv', 'w', newline='\n') as fh:
    fh.write('\t'.join(rows[0]) + '\n'); [fh.write('\t'.join(str(v) for v in r.values()) + '\n') for r in rows]
with open(f'{OUT}/cen_arm_columns.tsv', 'w', newline='\n') as fh:
    fh.write('family\tvariant_group\trep_position_1based\tcen_bases\tarm_bases\n'); [fh.write('\t'.join(str(v) for v in r.values()) + '\n') for r in colrows]
print('written', len(rows), 'groups,', len(colrows), 'separating positions')
