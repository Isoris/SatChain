#!/usr/bin/env python3
"""
46_te_insertion_age_domains.py  (v4.5.1; SAT-024/025: what the TEs inside satellite arrays are)

For every EDTA feature that 45 calls a real insertion (insertion /
insertion_in_gap) and for a matched control set (same EDTA feature types, same
proportions, >= 20 kb from any array):

  age        alignment to the feature's own EDTA library consensus (Name= ->
             TElib header Name#Class; blastn dc-megablast, best HSP on that
             consensus, else best hit): p-distance, K2P distance
             d = -1/2 ln(1 - 2P - Q) - 1/4 ln(1 - 2Q) (P transitions, Q
             transversions per aligned site, not CpG-corrected), consensus
             coverage; EDTA identity= and method= are carried along
  coding     TEsorter (REXdb metazoa: class I RT/RH/INT/GAG/AP/EN, class II
             transposase / Helitron) on sequences >= --min-dom-bp: order,
             superfamily, clade, complete flag, domain list
  structure  EDTA intact element (reciprocal overlap >= 0.8: TSD, TIR,
             ltr_identity); own heuristics: TSD (exact flank repeat >= 5 bp,
             +/- 3 bp boundary slack), TIR (15 bp terminal inverted repeat >= 80 %),
             LTR pair (first 300 bp found in the last 600 bp, edlib HW >= 80 %,
             identity reported), poly-A / poly-T tail (>= 70 % over 25 bp).
             Each heuristic is also scored at shifted coordinates (null rate).

TE class: from the EDTA feature type (Class I = LTR / LINE / SINE / DIRS /
Penelope retrotransposons; Class II = TIR transposons / helitron / polinton /
MITE; repeat_fragment = unknown).

Outputs (<out>/)
  46_te_insertions_annotated.tsv   one row per insertion / control feature
  46_te_age_summary.tsv            per set x class x type: n, K2P median/IQR,
                                   domain, complete, intact, TSD, LTR-pair fractions;
                                   Mann-Whitney U insertion vs control K2P
"""
import argparse, collections, csv, gzip, math, os, random, re, subprocess, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from v4_array_utils import IndexedFASTA

CLASS_I = ('LTR_retrotransposon', 'Gypsy_LTR_retrotransposon', 'Copia_LTR_retrotransposon', 'LINE_element', 'L1_LINE_retrotransposon',
           'L2_LINE_retrotransposon', 'Rex_LINE_retrotransposon', 'RTE_LINE_retrotransposon', 'Jockey_LINE_retrotransposon', 'R2_LINE_retrotransposon',
           'SINE_element', 'DIRS_YR_retrotransposon', 'Penelope_retrotransposon', 'Bel_Pao_LTR_retrotransposon', 'retrotransposon')
COMP = str.maketrans('ACGTN', 'TGCAN')


def te_class(ty):
    if ty in CLASS_I or 'retrotransposon' in ty or 'LINE' in ty or 'SINE' in ty: return 'ClassI'
    if 'TIR' in ty or ty in ('helitron', 'polinton', 'MITE') or 'transposon' in ty: return 'ClassII'
    return 'unknown'


def k2p(q, s):
    P = Q = n = 0
    pur = set('AG')
    for a, b in zip(q.upper(), s.upper()):
        if a not in 'ACGT' or b not in 'ACGT': continue
        n += 1
        if a != b:
            if (a in pur) == (b in pur): P += 1
            else: Q += 1
    if n < 50: return None, None, n
    p, qq = P / n, Q / n
    try: d = -0.5 * math.log(1 - 2 * p - qq) - 0.25 * math.log(1 - 2 * qq)
    except ValueError: d = float('nan')
    return round((P + Q) / n, 4), round(d, 4), n


def tsd(fa, c, s, e, clen):
    """longest exact repeat (5-15 bp) ending at s+d1 and starting at e+d2, d1,d2 in -3..3"""
    if s - 18 < 0 or e + 18 > clen or e - s < 30: return 0
    Lw = fa.fetch(c, s - 18, s + 3).upper(); Rw = fa.fetch(c, e - 3, e + 18).upper()   # Lw[i] = g[s-18+i], Rw[j] = g[e-3+j]
    best = 0
    for d1 in range(-3, 4):
        L = Lw[:18 + d1]
        for d2 in range(-3, 4):
            R = Rw[3 + d2:]
            for k in range(15, 4, -1):
                if k <= best: break
                if L[-k:] == R[:k] and 'N' not in R[:k]: best = k; break
    return best


def tir(seq):
    if len(seq) < 60: return False
    a = seq[:15]; b = seq[-15:].translate(COMP)[::-1]
    return max(sum(x == y for x, y in zip(a, b[i:] + 'N' * i)) for i in range(0, 4)) >= 12


def ltr_pair(seq, edlib):
    if len(seq) < 1500 or edlib is None: return None
    a = seq[:300]; b = seq[-600:]
    r = edlib.align(a, b, mode='HW', task='distance')
    idn = 1 - r['editDistance'] / 300
    return round(idn, 4) if idn >= 0.8 else None


def polya(seq):
    t = seq[-25:]; h = seq[:25]
    return (t.count('A') / max(1, len(t)) >= 0.7) or (h.count('T') / max(1, len(h)) >= 0.7)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', required=True); ap.add_argument('--tag', required=True); ap.add_argument('--te', required=True)
    ap.add_argument('--te-intact', default=None); ap.add_argument('--te-lib', required=True); ap.add_argument('--genome', required=True)
    ap.add_argument('--tesorter', default=None, help='TEsorter executable (skipped when absent)')
    ap.add_argument('--tesorter-db', default='rexdb-metazoa'); ap.add_argument('--threads', type=int, default=1)
    ap.add_argument('--n-control', type=int, default=4000); ap.add_argument('--min-dom-bp', type=int, default=300)
    a = ap.parse_args(); P = lambda f: os.path.join(a.out, f)
    W = P('46_work'); os.makedirs(W, exist_ok=True)
    rng = random.Random(46)
    try: import edlib
    except ImportError: edlib = None
    fa = IndexedFASTA(a.genome); clen = {c: v[0] for c, v in fa.idx.items()}
    arrays = {r['array_id']: r for r in csv.DictReader(open(P('02_satellite_arrays.tsv')), delimiter='\t')}
    by_chr = collections.defaultdict(list)
    for aid, r in arrays.items(): by_chr[r['chrom']].append((int(r['start_0based']), int(r['end'])))
    for c in by_chr: by_chr[c].sort()
    starts = {c: [x[0] for x in v] for c, v in by_chr.items()}
    cen = [(r['chrom'], int(r['cen_start_0based']), int(r['cen_end'])) for r in csv.DictReader(open(P('31_centromere_summary.tsv')), delimiter='\t')] \
        if os.path.exists(P('31_centromere_summary.tsv')) else []
    cen_arr = {aid for aid, A in arrays.items() if any(A['chrom'] == c and int(A['start_0based']) < e and int(A['end']) > s for c, s, e in cen)}
    runs = collections.defaultdict(list)
    for line in open(P('36_characterized_intervals.bed')):
        c, s, e, name = line.split('\t')[:4]; runs[name.split('|')[0]].append((int(s), int(e)))
    second = {r['array_id']: r['call'] for r in csv.DictReader(open(P('45_te_second_order.tsv')), delimiter='\t')} if os.path.exists(P('45_te_second_order.tsv')) else {}
    ins = {}
    for r in csv.DictReader(open(P('45_te_features_in_arrays.tsv')), delimiter='\t'):
        if r['call'] in ('insertion', 'insertion_in_gap'):
            rr = runs.get(r['array_id'], []); s, e = int(r['te_start0']), int(r['te_end'])
            pos = ('inside_run' if any(x <= s and y >= e for x, y in rr) else 'run_edge' if any(x < e and y > s for x, y in rr) else 'outside_runs')
            st_ = 'array_insertion_centromeric' if r['array_id'] in cen_arr else 'array_insertion'
            ins[r['te_id']] = dict(set=st_, array_id=r['array_id'], chrom=r['chrom'], s=s, e=e, type=r['gff_type'], pos=pos,
                                   second=second.get(r['array_id'], 'NA'))
    want = collections.Counter(v['type'] for v in ins.values()); tot = sum(want.values()) or 1
    quota = {t: max(5, int(round(a.n_control * n / tot))) for t, n in want.items()}
    # parse the GFF: Name / identity / method for insertions; reservoir controls per type
    meta = {}; res = collections.defaultdict(list); seen = collections.Counter()
    op = gzip.open if a.te.endswith('.gz') else open
    with op(a.te, 'rt') as fh:
        for line in fh:
            if line.startswith('#'): continue
            f = line.rstrip('\n').split('\t')
            if len(f) < 9: continue
            at = dict(x.split('=', 1) for x in f[8].split(';') if '=' in x)
            tid = at.get('ID', '.')
            if tid in ins: meta[tid] = at; continue
            ty = f[2]
            if ty not in quota or f[0] not in clen: continue
            s, e = int(f[3]) - 1, int(f[4])
            if e - s < 50: continue
            v = by_chr.get(f[0], []); k = __import__('bisect').bisect_left(starts.get(f[0], []), e + 20000)
            if any(v[j][1] > s - 20000 for j in range(max(0, k - 3), k)): continue
            seen[ty] += 1; q = quota[ty]; item = (tid, f[0], s, e, ty, at)
            if len(res[ty]) < q: res[ty].append(item)
            elif rng.random() < q / seen[ty]: res[ty][rng.randrange(q)] = item
    feats = {}
    for tid, d in ins.items():
        at = meta.get(tid, {}); feats[tid] = dict(d, name=at.get('Name', 'NA'), edta_identity=at.get('identity', 'NA'), method=at.get('method', 'NA'),
                                                  classification=at.get('classification', 'NA'))
    for ty, v in res.items():
        for tid, c, s, e, ty_, at in v:
            feats[tid] = dict(set='control_outside_arrays', array_id='NA', chrom=c, s=s, e=e, type=ty_, pos='NA', second='NA', name=at.get('Name', 'NA'),
                              edta_identity=at.get('identity', 'NA'), method=at.get('method', 'NA'), classification=at.get('classification', 'NA'))
    print(f'    {a.tag}: {len(ins):,} array insertions, {len(feats) - len(ins):,} controls')
    # sequences
    qfa = os.path.join(W, 'query.fa')
    with open(qfa, 'w') as fh:
        for tid, d in feats.items():
            d['seq'] = fa.fetch(d['chrom'], d['s'], d['e']).upper(); fh.write(f'>{tid}\n{d["seq"]}\n')
    # ---- age: blastn against the library, keep the HSP on the feature's own consensus
    db = os.path.join(W, 'TElib')
    if not os.path.exists(db + '.nsq') and not os.path.exists(db + '.00.nsq'):
        subprocess.run(['makeblastdb', '-in', a.te_lib, '-dbtype', 'nucl', '-out', db], check=True, stdout=subprocess.DEVNULL)
    bout = os.path.join(W, 'blast.tsv')
    subprocess.run(['blastn', '-task', 'dc-megablast', '-query', qfa, '-db', db, '-evalue', '1e-5', '-max_target_seqs', '20', '-num_threads', str(a.threads),
                    '-outfmt', '6 qseqid sseqid bitscore sstart send slen qseq sseq', '-out', bout], check=True)
    best = {}
    for line in open(bout):
        q, s, bs, ss, se, sl, qs, sq = line.rstrip('\n').split('\t')
        own = s.split('#')[0] == feats[q]['name']
        key = (own, float(bs))
        if q not in best or key > best[q][0]: best[q] = (key, s, int(ss), int(se), int(sl), qs, sq)
    for q, (key, s, ss, se, sl, qs, sq) in best.items():
        pd, d, n = k2p(qs, sq)
        feats[q].update(cons=s, own_consensus=key[0], cons_cov=round((abs(se - ss) + 1) / sl, 3), p_dist=pd, K2P=d, aln_sites=n)
    # ---- coding: TEsorter
    dom = {}
    if a.tesorter:
        dfa = os.path.join(W, 'dom_query.fa')
        with open(dfa, 'w') as fh:
            for tid, d in feats.items():
                if len(d['seq']) >= a.min_dom_bp: fh.write(f'>{tid}\n{d["seq"]}\n')
        pre = os.path.join(W, 'tesorter')
        if not os.path.exists(pre + '.cls.tsv'):
            subprocess.run([a.tesorter, dfa, '-db', a.tesorter_db, '-p', str(a.threads), '-pre', pre, '-tmp', os.path.join(W, 'tmp')],
                           check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, cwd=W)
        for line in open(pre + '.cls.tsv'):
            if line.startswith('#'): continue
            f = line.rstrip('\n').split('\t')
            dom[f[0]] = dict(order=f[1], superfamily=f[2], clade=f[3], complete=f[4], domains=f[6] if len(f) > 6 else '')
    # ---- structure
    intact = collections.defaultdict(list)
    if a.te_intact:
        op = gzip.open if a.te_intact.endswith('.gz') else open
        with op(a.te_intact, 'rt') as fh:
            for line in fh:
                if line.startswith('#'): continue
                f = line.rstrip('\n').split('\t')
                if len(f) < 9 or f[2] in ('target_site_duplication', 'long_terminal_repeat'): continue
                at = dict(x.split('=', 1) for x in f[8].split(';') if '=' in x)
                intact[f[0]].append((int(f[3]) - 1, int(f[4]), at.get('TSD', at.get('tsd', '')), at.get('TIR', ''), at.get('ltr_identity', '')))
    for c in intact: intact[c].sort()
    rows = []
    for tid, d in feats.items():
        c, s, e, seq = d['chrom'], d['s'], d['e'], d['seq']
        it = [x for x in intact.get(c, []) if x[0] < e and x[1] > s and (min(e, x[1]) - max(s, x[0])) >= 0.8 * max(e - s, x[1] - x[0])]
        sh = rng.choice((-1, 1)) * rng.randint(40, 120)
        tsd_l, tsd_null = tsd(fa, c, s, e, clen[c]), tsd(fa, c, s + sh, e - sh, clen[c]) if e - s > 300 else 0
        lp = ltr_pair(seq, edlib) if 'LTR' in d['type'] else None
        D = dom.get(tid, {})
        rows.append([tid, d['set'], d['array_id'], d['pos'], d['second'], c, s, e, e - s, d['type'], te_class(d['type']), d['classification'], d['name'],
                     d['method'], d['edta_identity'], d.get('cons', 'NA'), d.get('own_consensus', 'NA'), d.get('cons_cov', 'NA'), d.get('p_dist', 'NA'),
                     d.get('K2P', 'NA'), d.get('aln_sites', 'NA'), D.get('order', 'NA' if len(seq) >= a.min_dom_bp else 'too_short'), D.get('superfamily', 'NA'),
                     D.get('clade', 'NA'), D.get('complete', 'NA'), D.get('domains', ''), 'yes' if it else 'no', it[0][2] if it else '', it[0][3] if it else '',
                     it[0][4] if it else '', tsd_l, tsd_null, 'yes' if tir(seq) else 'no', lp if lp is not None else 'NA', 'yes' if polya(seq) else 'no'])
    hdr = ['te_id', 'set', 'array_id', 'position_vs_runs', 'array_second_order', 'chrom', 'start0', 'end', 'te_bp', 'gff_type', 'te_class', 'edta_classification',
           'edta_name', 'edta_method', 'edta_identity', 'consensus_hit', 'hit_is_own_consensus', 'consensus_coverage', 'p_distance', 'K2P', 'aligned_sites',
           'tesorter_order', 'tesorter_superfamily', 'tesorter_clade', 'tesorter_complete', 'tesorter_domains', 'edta_intact', 'edta_TSD', 'edta_TIR',
           'edta_ltr_identity', 'tsd_bp', 'tsd_bp_null_shift', 'tir_15bp', 'ltr_pair_identity', 'polyA_tail']
    with open(P('46_te_insertions_annotated.tsv'), 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(hdr); w.writerows(rows)
    # ---- summary
    try: from scipy.stats import mannwhitneyu
    except ImportError: mannwhitneyu = None
    H = {h: i for i, h in enumerate(hdr)}
    grp = collections.defaultdict(list)
    for r in rows:
        for key in ((r[1], r[10], 'ALL'), (r[1], r[10], r[9]), (r[1], 'ALL', 'ALL')): grp[key].append(r)
    fl = lambda x: x not in ('NA', None, '') and x == x
    out = []
    for (st_, cl, ty), rr in sorted(grp.items()):
        kk = [float(r[H['K2P']]) for r in rr if fl(r[H['K2P']]) and not math.isnan(float(r[H['K2P']]))]
        ctrl = grp.get(('control_outside_arrays', cl, ty), [])
        kc = [float(r[H['K2P']]) for r in ctrl if fl(r[H['K2P']]) and not math.isnan(float(r[H['K2P']]))]
        pval = 'NA'
        if mannwhitneyu and st_ != 'control_outside_arrays' and len(kk) >= 10 and len(kc) >= 10:
            pval = f'{mannwhitneyu(kk, kc).pvalue:.3g}'
        tested = [r for r in rr if r[H['tesorter_order']] != 'too_short']
        q = lambda v, f: round(float(np.quantile(v, f)), 4) if v else 'NA'
        out.append([st_, cl, ty, len(rr), len(kk), q(kk, .5), q(kk, .25), q(kk, .75), q(kc, .5) if st_ != 'control_outside_arrays' else 'NA', pval,
                    round(sum(1 for r in tested if r[H['tesorter_order']] not in ('NA', 'Unknown')) / len(tested), 3) if tested else 'NA',
                    round(sum(1 for r in tested if r[H['tesorter_complete']] == 'yes') / len(tested), 3) if tested else 'NA',
                    round(sum(1 for r in rr if r[H['edta_intact']] == 'yes') / len(rr), 3),
                    round(sum(1 for r in rr if r[H['tsd_bp']] >= 5) / len(rr), 3), round(sum(1 for r in rr if r[H['tsd_bp_null_shift']] >= 5) / len(rr), 3),
                    round(sum(1 for r in rr if r[H['ltr_pair_identity']] != 'NA') / len(rr), 3)])
    with open(P('46_te_age_summary.tsv'), 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(['set', 'te_class', 'gff_type', 'n', 'n_with_K2P', 'K2P_median', 'K2P_q25', 'K2P_q75', 'control_K2P_median', 'MWU_p_vs_control',
                    'fraction_with_protein_domains', 'fraction_tesorter_complete', 'fraction_edta_intact', 'fraction_TSD_ge5', 'fraction_TSD_ge5_null',
                    'fraction_LTR_pair'])
        w.writerows(out)
    for r in out:
        if r[2] == 'ALL': print('   ', '\t'.join(map(str, r)))


if __name__ == '__main__':
    main()
