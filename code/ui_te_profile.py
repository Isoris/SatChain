#!/usr/bin/env python3
"""ui_te_profile.py (2026-11-21): profile the EDTA TE families that label the unannotated|TE_x graph nodes (genome-wide copies):
copy count, length, 1-6 bp primitive tandem share, dinucleotide entropy, AC/GT dinucleotide share (<= 100 random copies, seed 1), and
share of all copies within 1 kb of a catalogue Micro_AC / LowC_AC run vs the same share for random positions of matched number
(NEG-random, uniform over chromosomes). Output: work/ui_te_profile_2026-11-21.tsv. usage: python -E -P ui_te_profile.py"""
import sys, os, gzip, random, collections, statistics as st, csv
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ui_measure import Fa, IV, prim, dient, FUNC, V49
FAMS = collections.defaultdict(set)   # every TE family that labels a FOCUS interruption (graph TE id) or tops its EDTA cover
for r in csv.DictReader(open('F:/data/satellite_FISH/satchain_v4.9_2026-11-18/extras/unknown_interruptions_2026-11-21/work/ui_seqs_2026-11-21.tsv'), delimiter='	'):
    if r['set'] == 'FOCUS':
        for t in (r['te_id'], r['EDTA_top_family']):
            if t.startswith('TE_'): FAMS[r['genome']].add(t)
rng = random.Random(1); out = []
for G, fams in sorted(FAMS.items()):
    fa = Fa(f'{FUNC}/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa'); cop = collections.defaultdict(list)
    for l in gzip.open(f'{FUNC}/fClaHyb_{G}/fClaHyb_{G}_repeats_EDTA/fClaHyb_{G}.TEanno.sorted.gff3.gz', 'rt'):
        if l[0] == '#': continue
        f = l.split('\t')
        if len(f) < 9 or f[2] in ('repeat_region', 'target_site_duplication', 'long_terminal_repeat'): continue
        i = f[8].find('Name=')
        nm = '_'.join(f[8][i + 5:].split(';')[0].split('_')[:2]) if i >= 0 else ''
        if nm in fams: cop[nm].append((f[0], int(f[3]) - 1, int(f[4]), f[8].split('classification=')[1].split(';')[0] if 'classification=' in f[8] else ''))
    iv = IV()
    for r in csv.DictReader(open(f'{V49}/run/cat59/59_catalogue_{G}.tsv'), delimiter='\t'):
        F = r.get('family_v46') or r['family']
        if 'Micro_AC' in F or 'LowC_AC' in F: iv.add(r['chrom'], int(r['start0']) - 1000, int(r['end']) + 1000)
    iv.build(); chroms = [(c, v[0]) for c, v in fa.idx.items()]; tot = sum(v for c, v in chroms)
    def near(c, a, b): return bool(iv.q(c, a, b))
    rnd = []
    for _ in range(20000):
        x = rng.randrange(tot)
        for c, L in chroms:
            if x < L: rnd.append((c, x)); break
            x -= L
    neg = sum(near(c, x, x + 150) for c, x in rnd) / len(rnd)
    for nm in fams:
        v = cop[nm]
        if not v: continue
        smp = rng.sample(v, min(100, len(v))); seqs = [fa.get(c, a, b) for c, a, b, _ in smp]
        acgt = [sum(s[i:i + 2] in ('AC', 'CA', 'GT', 'TG') for i in range(len(s) - 1)) / max(1, len(s) - 1) for s in seqs]
        out.append(dict(genome=G, te_family=nm, edta_class=collections.Counter(x[3] for x in v).most_common(1)[0][0], copies=len(v),
                        len_median=st.median(b - a for c, a, b, _ in v), prim1_6_share_median=round(float(st.median(prim(s)[0] for s in seqs if s)), 3),
                        top_primitive_motif=collections.Counter(prim(s)[2] for s in seqs if s).most_common(1)[0][0],
                        dient_median=round(st.median(dient(s)[0] for s in seqs if s), 3), AC_GT_dinuc_share_median=round(st.median(acgt), 3),
                        share_within_1kb_of_Micro_or_LowC_AC=round(sum(near(c, a, b) for c, a, b, _ in v) / len(v), 4),
                        NEG_random_share_within_1kb=round(neg, 4), example_seq=seqs[0][:150]))
with open('F:/data/satellite_FISH/satchain_v4.9_2026-11-18/extras/unknown_interruptions_2026-11-21/work/ui_te_profile_2026-11-21.tsv', 'w') as fh:
    fh.write('\t'.join(out[0]) + '\n')
    for r in out: fh.write('\t'.join(str(v) for v in r.values()) + '\n')
print(len(out), 'families'); [print(r['genome'], r['te_family'], r['copies'], r['prim1_6_share_median'], r['AC_GT_dinuc_share_median'], r['share_within_1kb_of_Micro_or_LowC_AC']) for r in out if r['te_family'] in ('TE_00002102', 'TE_00001588', 'TE_00004723', 'TE_00003814', 'TE_00000235')]
