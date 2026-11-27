#!/usr/bin/env python3
"""tei_lg08_lg25.py (2026-11-22): do the two Mac loci with the shared compounds_v4 word AC:E9 E3 E31 E3 E31 (C_mac_LG08:30996942-30997606,
C_mac_LG25:39558323-39558676; both inside EDTA 'LTR/unknown' TE_00002102_LTR) share informative non-(motif)n sequence?
Method  windows = locus span (core) and core +/- 500 bp and +/- 2000 bp. (motif)n mask = 20-bp windows where some period 1..6 has a
        position-match share > 0.8 (tei_common.win_mask). Masked bases never score (N in locus 1, X in locus 2). Local alignment parasail SW
        (match 2, mismatch -3, gap open 5, extend 2), both strands, best score; also the unmasked (raw) alignment for comparison.
NEG-    300 random pairs of (AC)n-rich loci: Mac catalogue runs of MacSatLowC_AC / MacSatMicro_AC on different chromosomes (seed 7),
        windows of the same lengths centred on the run midpoint, same masking and alignment. Empirical P = (1 + #NEG >= obs) / (N + 1).
POS-    the LG08 window vs a synthetic copy of itself with 10 / 20 / 30 % substitutions + 2 % indels on unmasked positions (known shared
        segment at that divergence), same masking.
Output  work/tei_lg08_lg25_2026-11-22.tsv (obs / NEG- / POS- rows), work/tei_lg08_lg25_seqs_2026-11-22.fa (windows, masked lowercase)
usage   python -E -P tei_lg08_lg25.py
"""
import sys, os, random, csv
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tei_common import *
import parasail

MAT = parasail.matrix_create('ACGTNX', 2, -3)
for i in range(6):
    MAT.set_value(4, i, -3); MAT.set_value(i, 4, -3); MAT.set_value(5, i, -3); MAT.set_value(i, 5, -3)
L1 = ('C_mac_LG08', 30996942, 30997606); L2 = ('C_mac_LG25', 39558323, 39558676)
SCALES = [('core', 0), ('pm500', 500), ('pm2000', 2000)]


def masked(s, ch):
    m = win_mask(s); return ''.join(ch if m[i] else s[i] for i in range(len(s))), sum(m) / max(1, len(s))


def best_sw(a, b):
    best = None
    for strand, t in (('+', b), ('-', rc(b))):
        r = parasail.sw_trace_striped_16(a, t, 5, 2, MAT)
        if r.score <= 0:   # nothing alignable (e.g. window fully masked): score 0, no alignment
            d = dict(score=0, strand=strand, aln_len=0, matches=0, ident=0.0, qb=0, qe=0, aq='', ar='')
            if best is None: best = d
            continue
        tb = r.traceback; ql, rl = tb.query, tb.ref
        m = sum(1 for x, y in zip(ql, rl) if x == y and x in 'ACGT'); L = len(ql)
        d = dict(score=r.score, strand=strand, aln_len=L, matches=m, ident=round(m / L, 3) if L else 0.0,
                 qb=r.cigar.beg_query + 1, qe=r.end_query + 1, aq=ql, ar=rl)
        if best is None or d['score'] > best['score']: best = d
    return best


def mutate(s, rate, rng):
    out = []
    for ch in s:
        if ch in 'NX': out.append(ch); continue
        x = rng.random()
        if x < 0.01: continue
        if x < 0.02: out.append(ch + rng.choice('ACGT')); continue
        if rng.random() < rate: out.append(rng.choice([b for b in 'ACGT' if b != ch])); continue
        out.append(ch)
    return ''.join(out)


def main():
    rng = random.Random(7)
    fa = Fa(f'{FUNC}/fClaHyb_Mac/fClaHyb_Mac_genome/fClaHyb_Mac_LG.fa')
    runs = []
    for r in csv.DictReader(open(f'{V49}/run/cat59/59_catalogue_Mac.tsv'), delimiter='\t'):
        F = r.get('family_v46') or r['family']
        if 'LowC_AC' in F or 'Micro_AC' in F: runs.append((r['chrom'], int(r['start0']), int(r['end']), F))
    rows = []; fasta = []
    for sc, fl in SCALES:
        w1 = (L1[0], L1[1] - fl, L1[2] + fl); w2 = (L2[0], L2[1] - fl, L2[2] + fl)
        s1 = fa.get(*w1); s2 = fa.get(*w2)
        m1, f1 = masked(s1, 'N'); m2, f2 = masked(s2, 'X')
        raw = best_sw(s1, s2); obs = best_sw(m1, m2)
        fasta.append(f'>LG08_{sc} {w1[0]}:{w1[1] + 1}-{w1[2]} masked_lower\n' + ''.join(c.lower() if m == 'N' else c for c, m in zip(s1, m1)))
        fasta.append(f'>LG25_{sc} {w2[0]}:{w2[1] + 1}-{w2[2]} masked_lower\n' + ''.join(c.lower() if m == 'X' else c for c, m in zip(s2, m2)))
        # NEG-
        neg = []; tries = 0
        while len(neg) < 300 and tries < 5000:
            tries += 1
            a, b = rng.sample(runs, 2)
            if a[0] == b[0]: continue
            ca = (a[1] + a[2]) // 2; cb = (b[1] + b[2]) // 2
            n1 = len(s1); n2 = len(s2)
            x1 = fa.get(a[0], ca - n1 // 2, ca - n1 // 2 + n1); x2 = fa.get(b[0], cb - n2 // 2, cb - n2 // 2 + n2)
            if len(x1) < n1 or len(x2) < n2: continue
            y1, g1 = masked(x1, 'N'); y2, g2 = masked(x2, 'X')
            r = best_sw(y1, y2); rr = best_sw(x1, x2)
            neg.append(r)
            rows.append(dict(scale=sc, set='NEG-_random_ACrich_pair', pair=f'{a[0]}:{a[1]}-{a[2]}|{b[0]}:{b[1]}-{b[2]}', len1=n1, len2=n2,
                             masked_share1=round(g1, 3), masked_share2=round(g2, 3), raw_score=rr['score'], raw_aln_len=rr['aln_len'], raw_ident=rr['ident'],
                             masked_score=r['score'], masked_aln_len=r['aln_len'], masked_matches=r['matches'], masked_ident=r['ident'], strand=r['strand'],
                             P_vs_NEG='', aln_query='', aln_ref=''))
        P = (1 + sum(1 for r in neg if r['score'] >= obs['score'])) / (len(neg) + 1)
        Praw = (1 + sum(1 for r in rows if r['scale'] == sc and r['set'].startswith('NEG') and r['raw_score'] >= raw['score'])) / (len(neg) + 1)
        negs = sorted(r['score'] for r in neg)
        rows.append(dict(scale=sc, set='OBS_LG08_vs_LG25', pair=f'{w1[0]}:{w1[1] + 1}-{w1[2]}|{w2[0]}:{w2[1] + 1}-{w2[2]}', len1=len(s1), len2=len(s2),
                         masked_share1=round(f1, 3), masked_share2=round(f2, 3), raw_score=raw['score'], raw_aln_len=raw['aln_len'], raw_ident=raw['ident'],
                         masked_score=obs['score'], masked_aln_len=obs['aln_len'], masked_matches=obs['matches'], masked_ident=obs['ident'], strand=obs['strand'],
                         P_vs_NEG=f'masked P={P:.3f} (NEG- median {negs[len(negs) // 2]}, p95 {negs[int(0.95 * (len(negs) - 1))]}, max {negs[-1]}); raw P={Praw:.3f}',
                         aln_query=obs['aq'][:300], aln_ref=obs['ar'][:300]))
        # POS-
        for rate in (0.1, 0.2, 0.3):
            for rep in range(5):
                mm = mutate(m1, rate, rng).replace('N', 'X')
                r = best_sw(m1, mm)
                rows.append(dict(scale=sc, set=f'POS-_selfcopy_{int(rate * 100)}pct', pair=f'LG08 window vs mutated copy rep{rep}', len1=len(s1), len2=len(mm),
                                 masked_share1=round(f1, 3), masked_share2='', raw_score='', raw_aln_len='', raw_ident='', masked_score=r['score'],
                                 masked_aln_len=r['aln_len'], masked_matches=r['matches'], masked_ident=r['ident'], strand=r['strand'], P_vs_NEG='',
                                 aln_query='', aln_ref=''))
        print(sc, 'obs', obs['score'], obs['aln_len'], obs['ident'], 'raw', raw['score'], raw['aln_len'], raw['ident'], 'P', P, 'NEGmed', negs[len(negs) // 2], flush=True)
    keys = list(rows[0].keys())
    with open(f'{OUT}/work/tei_lg08_lg25_2026-11-22.tsv', 'w') as fh:
        fh.write('\t'.join(keys) + '\n')
        for r in rows: fh.write('\t'.join(str(r[k]) for k in keys) + '\n')
    open(f'{OUT}/work/tei_lg08_lg25_seqs_2026-11-22.fa', 'w').write('\n'.join(fasta) + '\n')


if __name__ == '__main__':
    main()
