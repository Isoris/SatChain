"""loss_test_period.py (2026-11-17, M095): is a lost item REAL tandem signal? Evidence independent of the rules that dropped it:
the genome sequence itself, ungapped self-identity at the item's own unit length.
  score(seq, L) = id(L) - max(id(0.73 L), id(1.37 L)),  id(d) = share of positions equal to the base d bp downstream (N ignored), best over
  d +/- tol (tol 0 for L < 25, 1 for 25-75, 2 % above). A tandem repeat of unit L (or L / n) gives a large score, ordinary sequence ~0.
  Items with L < 7 are not scored (the chain itself ignores lags 2-6), nor items shorter than 2 L.
Scored items: unsupported classes (footprint = the longest contiguous stretches of their tiles >= 65 % identical, <= 20 kb; L = consensus length), supported classes
(POSITIVE CONTROL, same footprint rule), random windows outside every candidate interval and every 58 p99 region (NEGATIVE CONTROL, L and
length drawn from the unsupported classes), orphan stretches (>= 2 tiles), val56 / 59 dropped runs, residual tandem regions (L = 57 lag),
gene clusters outside the catalogue (L = median gene spacing).
THRESHOLD (named PERIODIC_EXCESS): swept 0.05-0.40; discriminators = recall on supported classes, false-positive rate on random windows.
The value used = the smallest with a false-positive rate <= 1 % (written to period_threshold_<G>.tsv).
Unsupported classes are also compared with the letter book of the definitions (circular identity, famtest.pair_id, family threshold of the
length stratum = the definitions' own chance-adjusted cut): 'joins:<family>' when >= threshold.
out (AUD): period_scores_<G>.tsv (every item), period_threshold_<G>.tsv, unsupported_classes_<G>.tsv, residual_tandem_scored_<G>.tsv
usage: loss_test_period.py <G>"""
import sys, os, pickle, random, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from loss_common import *
import famtest as ft
G = sys.argv[1]; SQ = Seq(G); F = fai(G); rng = random.Random(95); t0 = time.time()
CAP = 20000


def idl(a, ok, d):
    if d <= 0 or d >= len(a): return float('nan')
    m = ok[:-d] & ok[d:]; n = m.sum()
    return float(((a[:-d] == a[d:]) & m).sum() / n) if n > 50 else float('nan')


def score(c, s, e, L):
    """(score, id at L) of genome c:s-e at unit L"""
    L = int(round(L))
    if L < 7 or e - s < 2 * L or e - s - 1.4 * L < 60: return float('nan'), float('nan')
    if e - s > CAP: m = (s + e) // 2; s, e = m - CAP // 2, m + CAP // 2
    a = np.frombuffer(SQ.get(c, s, e), dtype=np.uint8); ok = a != 78
    tol = 0 if L < 25 else 1 if L <= 75 else int(round(0.02 * L))
    f = lambda d: np.nanmax([idl(a, ok, x) for x in range(d - tol, d + tol + 1)] + [float('nan')]) if d - tol > 0 else float('nan')
    with np.errstate(all='ignore'):
        x = f(L); n = np.nanmax([f(int(round(0.73 * L))), f(int(round(1.37 * L)))])
    return (float(x - n), float(x)) if x == x and n == n else (float('nan'), float('nan'))


def score_multi(c, iv, L):
    """length-weighted score over several stretches of one chromosome"""
    tot = 0; acc = 0.0; acci = 0.0
    for s, e in iv:
        sc, i_ = score(c, s, e, L)
        if sc == sc: w = min(e - s, CAP); tot += w; acc += sc * w; acci += i_ * w
    return (acc / tot, acci / tot, tot) if tot else (float('nan'), float('nan'), 0)


Lr = pickle.load(open(f'{WORK}/layers_{G}.pkl', 'rb')); CV = {k: Cover(v) for k, v in Lr.items()}
A = a02(G); T = load_tiles(G); N = len(T['arr']); names = T['cls_names']
cf = {r['array_id'] + '|' + r['monomer_class']: r for r in rd(f'{V}/denovo_final_2026-11-17/{G}/classes_families.tsv')}
sup = {r['array_id'] + '|' + r['monomer_class']: r for r in rd(f'{V}/denovo_final_2026-11-17/{G}/support.tsv')}
S = T['start']; E = T['end']; arr_chrom = np.array([A[a][0] for a in T['arr_ids']])
oc = np.lexsort((S, T['cls'])); cb = np.flatnonzero(np.diff(T['cls'][oc])) + 1
incat = np.zeros(N, np.int64)
for c in np.unique(arr_chrom):
    m = np.where(arr_chrom[T['arr']] == c)[0]; incat[m] = CV['cat'].covvec(c, S[m], E[m])
rows = []; cls_rows = {}; STR = {}
for a_, b_ in zip(np.concatenate(([0], cb)), np.concatenate((cb, [N]))):
    ix = oc[a_:b_]; k = str(names[T['cls'][ix[0]]]); r = cf.get(k)
    if r is None: continue
    L = int(r['length_bp']); c = arr_chrom[T['arr'][ix[0]]]; st = []; ixa = ix; g65 = ix[T['ident'][ix] >= 65]
    if len(g65) >= 2: ix = g65                     # footprint = stretches of the tiles >= 65 % (W or C); all tiles when fewer than 2
    cs, ce = int(S[ix[0]]), int(E[ix[0]])
    for s, e in zip(S[ix[1:]].tolist(), E[ix[1:]].tolist()):
        if s <= ce + 1: ce = max(ce, e)
        else: st.append((cs, ce)); cs, ce = s, e
    st.append((cs, ce)); st.sort(key=lambda x: x[0] - x[1]); use = []; tot = 0
    for s, e in st:
        if e - s < 2 * L or tot >= CAP: break
        use.append((s, e)); tot += e - s
    sc, i_, w = score_multi(c, use, L)
    ix = ixa; bp = int((E[ix] - S[ix]).sum()); d = dict(item='class', id=k, chrom=c, start0=use[0][0] if use else st[0][0], end=use[0][1] if use else st[0][1], L=L, score=sc, id_at_L=i_, scored_bp=w,
                                              group='supported' if r['family'] != 'unsupported' else 'unsupported', longest_stretch_units=round((st[0][1] - st[0][0]) / max(1, L), 1),
                                              tiles=len(ix), bp=bp, in_catalogue_share=round(float(incat[ix].sum()) / max(1, bp), 3))
    rows.append(d); cls_rows[k] = d
    if r['family'] == 'unsupported': STR[k] = [x for x in st if x[1] - x[0] >= 2 * L]
print(G, 'classes scored', len(rows), round(time.time() - t0), 's', flush=True)
# negative control: random windows outside candidates
un = [r for r in rows if r['group'] == 'unsupported' and r['score'] == r['score']]
bad = Cover({c: Lr['i02e'].get(c, []) + Lr['i02n'].get(c, []) + Lr['tand99'].get(c, []) for c in F})
chroms = list(F); wts = [F[c][0] for c in chroms]; nneg = 0
while nneg < 3000 and un:
    t = rng.choice(un); c = rng.choices(chroms, wts)[0]; ln = min(CAP, max(int(3 * t['L']), t['scored_bp'])); s = rng.randrange(0, max(1, F[c][0] - ln))
    if bad.cov(c, s, s + ln) > 0: continue
    sc, i_ = score(c, s, s + ln, t['L'])
    if sc != sc: continue
    rows.append(dict(item='random_window', id=f'rand{nneg}', chrom=c, start0=s, end=s + ln, L=t['L'], score=sc, id_at_L=i_, scored_bp=ln, group='negative_control')); nneg += 1
# other items
for r in rd(f'{AUD}/orphan_stretches_{G}.tsv'):
    if int(r['n_tiles']) < 2: continue
    sc, i_ = score(r['chrom'], int(r['start0']), int(r['end']), int(r['unit_bp']))
    rows.append(dict(item='orphan_stretch', id=f"{r['array_id']}:{r['family']}", chrom=r['chrom'], start0=int(r['start0']), end=int(r['end']), L=int(r['unit_bp']), score=sc, id_at_L=i_, scored_bp=int(r['bp']),
                     group=r['sequence_type'] + '|' + r['loss_reason'], tiles=int(r['n_tiles']), bp=int(r['tile_bp'])))
for r in rd(f'{AUD}/dropped_runs_{G}.tsv'):
    if int(r['unit_bp']) == 0: continue
    sc, i_ = score(r['chrom'], int(r['start0']), int(r['end']), int(r['unit_bp']))
    rows.append(dict(item='dropped_run', id=f"{r['array_id']}:{r['dominant_family']}", chrom=r['chrom'], start0=int(r['start0']), end=int(r['end']), L=int(r['unit_bp']), score=sc, id_at_L=i_, scored_bp=int(r['bp']),
                     group=r['source'] + '|' + r['supported'], tiles=int(r['n_confident']), bp=int(r['bp'])))
def local_scan(c, s, e, L):
    w = int(max(500, 5 * L)); out = []
    for ws in range(s, max(s + 1, e - w + 1), w // 2):
        sc, i_ = score(c, ws, ws + w, L)
        if sc == sc: out.append((ws, ws + w, sc))
    return out


res = list(rd(f'{AUD}/residual_tandem_{G}.tsv'))
# local windows (PERIODIC_EXCESS_LOCAL): null = the same window statistic on random windows outside every candidate, L drawn from the residual lags
lags = [int(r['lag_bp']) for r in res]; negl = []
while len(negl) < 6000 and lags:
    L_ = rng.choice(lags); c = rng.choices(chroms, wts)[0]; w_ = int(max(500, 5 * L_)); s = rng.randrange(0, max(1, F[c][0] - w_))
    if bad.cov(c, s, s + w_) > 0: continue
    sc, _ = score(c, s, s + w_, L_)
    if sc == sc: negl.append(sc)
negl = np.array(negl); LOC = {q: float(np.quantile(negl, q)) for q in (0.99, 0.995, 0.999)}; thr_loc = LOC[0.999]; loc_rows = []; sweep_loc = {q: [0, 0, 0] for q in LOC}
for r in res:
    ws = local_scan(r['chrom'], int(r['start0']), int(r['end']), int(r['lag_bp']))
    for q, t_ in LOC.items():
        ok_ = [x[2] >= t_ for x in ws]; sweep_loc[q][0] += sum(ok_); sweep_loc[q][1] += len(ws)
        sweep_loc[q][2] += sum(1 for i_, o_ in enumerate(ok_) if o_ and ((i_ > 0 and ok_[i_ - 1]) or (i_ + 1 < len(ok_) and ok_[i_ + 1])))
    m = union([(a_, b_) for a_, b_, sc in ws if sc >= thr_loc]); r['local_periodic_bp'] = ubp(m); r['local_best_score'] = max([x[2] for x in ws] + [float('nan')])
    for a_, b_ in m: loc_rows.append((r['chrom'], a_, b_, int(r['lag_bp']), r['max_excess'], max(x[2] for x in ws if x[0] >= a_ and x[1] <= b_), r['in_02_share'], r['C_tile_share']))
with open(f'{AUD}/residual_tandem_local_{G}.tsv', 'w', newline='\n') as fh:
    fh.write('chrom\tstart0\tend\tlag_bp\tmax_excess_57\tlag_identity_score\tin_02_share\tC_tile_share\n')
    for x in loc_rows: fh.write('\t'.join(f'{v:.3f}' if isinstance(v, float) else str(v) for v in x) + '\n')
with open(f'{AUD}/residual_tandem_local_sweep_{G}.tsv', 'w', newline='\n') as fh:
    fh.write('null_quantile\tPERIODIC_EXCESS_LOCAL\twindows_passing\twindows_tested\tshare_passing\tshare_of_passing_windows_with_a_passing_neighbour\tchosen\n')
    for q, t_ in LOC.items(): a_ = sweep_loc[q]; fh.write(f"{q}\t{t_:.3f}\t{a_[0]}\t{a_[1]}\t{a_[0] / max(1, a_[1]):.3f}\t{a_[2] / max(1, a_[0]):.3f}\t{'yes' if q == 0.999 else ''}\n")
print(G, 'local windows: threshold', round(thr_loc, 3), 'sub-intervals', len(loc_rows), 'bp', sum(x[2] - x[1] for x in loc_rows), sweep_loc, flush=True)
for r in res:
    sc, i_ = score(r['chrom'], int(r['start0']), int(r['end']), int(r['lag_bp']))
    r['lag_identity_score'] = sc; r['id_at_lag'] = i_
    rows.append(dict(item='residual_tandem', id=f"{r['chrom']}:{r['start0']}", chrom=r['chrom'], start0=int(r['start0']), end=int(r['end']), L=int(r['lag_bp']), score=sc, id_at_L=i_, scored_bp=int(r['bp']),
                     group='inside_02' if float(r['in_02_share']) >= 0.5 else 'outside_02', bp=int(r['bp'])))
for r in rd(f'{AUD}/gene_clusters_{G}.tsv'):
    if float(r['cat_share']) >= 0.5: continue
    sc, i_ = score(r['chrom'], int(r['start0']), int(r['end']), int(r['spacing_median']))
    rows.append(dict(item='gene_cluster', id=f"{r['gene_class']}:{r['chrom']}:{r['start0']}", chrom=r['chrom'], start0=int(r['start0']), end=int(r['end']), L=int(r['spacing_median']), score=sc, id_at_L=i_, scored_bp=int(r['bp']),
                     group=r['gene_class'], tiles=int(r['n_genes']), bp=int(r['bp'])))
# threshold sweep
pos = np.array([r['score'] for r in rows if r['item'] == 'class' and r['group'] == 'supported' and r['score'] == r['score']]); neg = np.array([r['score'] for r in rows if r['item'] == 'random_window'])
thr = None
with open(f'{AUD}/period_threshold_{G}.tsv', 'w', newline='\n') as fh:
    fh.write('PERIODIC_EXCESS\trecall_supported_classes_(positive_control)\tfalse_positive_rate_random_windows_(negative_control)\tn_positive\tn_negative\tunsupported_classes_passing\tchosen\n')
    cuts = (0.05, 0.08, 0.10, 0.12, 0.15, 0.20, 0.25, 0.30, 0.40)
    for x in cuts:
        if thr is None and (neg >= x).mean() <= 0.01: thr = x
    for x in cuts:
        fh.write(f"{x}\t{(pos >= x).mean():.3f}\t{(neg >= x).mean():.4f}\t{len(pos)}\t{len(neg)}\t{sum(1 for r in un if r['score'] >= x)}\t{'yes' if x == thr else ''}\n")
print(G, 'PERIODIC_EXCESS', thr, 'recall', round(float((pos >= thr).mean()), 3), 'fpr', round(float((neg >= thr).mean()), 4), flush=True)
for r in rows: r['periodic'] = 'not_scored' if r['score'] != r['score'] else 'yes' if r['score'] >= thr else 'no'
cols = ['item', 'group', 'id', 'chrom', 'start0', 'end', 'L', 'score', 'id_at_L', 'scored_bp', 'periodic', 'tiles', 'bp', 'longest_stretch_units', 'in_catalogue_share']
with open(f'{AUD}/period_scores_{G}.tsv', 'w', newline='\n') as fh:
    fh.write('\t'.join(cols) + '\n')
    for r in rows: fh.write('\t'.join((f'{r[k]:.4f}' if isinstance(r.get(k), float) else str(r.get(k, ''))) for k in cols) + '\n')
with open(f'{AUD}/residual_tandem_scored_{G}.tsv', 'w', newline='\n') as fh:
    cols = list(res[0]); fh.write('\t'.join(cols) + '\tperiodic\n')
    for r in res: fh.write('\t'.join(f'{r[k]:.4f}' if isinstance(r[k], float) else str(r[k]) for k in cols) + f"\t{'not_scored' if r['lag_identity_score'] != r['lag_identity_score'] else 'yes' if r['lag_identity_score'] >= thr else 'no'}\n")
agg = collections.defaultdict(lambda: [0, 0, 0, 0, 0, 0])
for r in rows:
    a = agg[(r['item'], r['group'])]; a[0] += 1; a[3] += r.get('bp', 0) or 0
    if r['periodic'] == 'yes': a[1] += 1; a[4] += r.get('bp', 0) or 0
    elif r['periodic'] == 'not_scored': a[2] += 1; a[5] += r.get('bp', 0) or 0
for k, a in sorted(agg.items()): print(G, k, 'n', a[0], 'periodic', a[1], 'not_scored', a[2], '| bp', a[3], 'periodic bp', a[4], 'not scored bp', a[5], flush=True)
# ---------- unsupported classes: join a family of the definitions?
Tthr = {r['length_stratum']: float(r['family_threshold']) for r in rd(f'{V}/denovo_final_2026-11-17/{G}/thresholds.tsv')}
book = sorted(ft.read_fa(f'{V}/denovo_final_2026-11-17/{G}/letters_book.fa'), key=lambda x: len(x[1])); bl = [len(s) for _, s in book]
let_fam = {r['letter']: (r['family'], r['subfamily']) for r in rd(f'{V}/denovo_final_2026-11-17/{G}/letters.tsv')}
stype = {r['family']: r['sequence_type'] for r in rd(f'{V}/denovo_final_2026-11-17/{G}/families.tsv')}
out = []; t1 = time.time()
for k, r in cf.items():
    if r['family'] != 'unsupported': continue
    s = sup[k]['sequence']; L = len(s); d = cls_rows.get(k, {}); best = (-1.0, 'none')
    testable = L >= 8 and float(sup[k]['N_share']) <= 0.10 and (int(r['good_copies']) >= 2 or d.get('periodic') == 'yes')
    if testable:
        T_ = Tthr.get(ft.stratum(L), 75.0); lo = bisect.bisect_left(bl, ft.BAND * L); hi = bisect.bisect_right(bl, L / ft.BAND)
        for j in range(lo, hi):
            if stype.get(let_fam[book[j][0]][0]) != 'complex': continue
            v = ft.pair_id(s, book[j][1], max(T_, best[0]))
            if v > best[0]: best = (v, book[j][0])
    why = 'length < 8' if L < 8 else 'N share > 10 %' if float(sup[k]['N_share']) > 0.10 else f"good copies {r['good_copies']} < 8"
    out.append(dict(array_id=r['array_id'], monomer_class=r['monomer_class'], set=r['set'], kind=r['kind'], length_bp=L, copies=int(r['copies']), good_copies=int(r['good_copies']), good_bp=int(r['good_bp']),
                    unsupported_because=why, chrom=d.get('chrom', ''), footprint_start0=d.get('start0', ''), footprint_end=d.get('end', ''), tile_bp=d.get('bp', 0), periodicity_score=d.get('score', float('nan')),
                    id_at_L=d.get('id_at_L', float('nan')), periodic=d.get('periodic', 'no_tiles'), longest_stretch_units=d.get('longest_stretch_units', ''), in_catalogue_share=d.get('in_catalogue_share', ''),
                    best_letter=best[1], best_family=let_fam[best[1]][0] if best[1] != 'none' else 'none', identity_to_best_letter=round(best[0], 1) if best[0] >= 0 else 'below_threshold_or_not_tested',
                    joins_family='yes' if best[0] >= 0 else 'not_tested' if not testable else 'no'))
for r in out:
    p = r['periodic'] == 'yes'; j = r['joins_family'] == 'yes'
    r['verdict'] = ('real: periodic unit that joins ' + r['best_family'] if p and j else 'real: periodic unit, no family (new unit)' if p else
                    'probable: joins ' + r['best_family'] + ', periodicity not scored' if j and r['periodic'] == 'not_scored' else 'weak: joins a family but not periodic at its length' if j else
                    'noise-like: no two adjacent tiles >= 65 % identical (not testable)' if r['periodic'] in ('not_scored', 'no_tiles') else 'noise: not periodic at its length')
    r['proposed_label'] = (r['best_family'] if j and (p or r['periodic'] == 'not_scored') else f"new_unit_{r['length_bp']}bp:{r['array_id']}|{r['monomer_class']}" if p else 'none')
with open(f'{AUD}/unsupported_classes_{G}.tsv', 'w', newline='\n') as fh:
    cols = list(out[0]); fh.write('\t'.join(cols) + '\n')
    for r in sorted(out, key=lambda r: -r['tile_bp']): fh.write('\t'.join(f'{r[k]:.4f}' if isinstance(r[k], float) else str(r[k]) for k in cols) + '\n')
with open(f'{AUD}/unsupported_periodic_stretches_{G}.tsv', 'w', newline='\n') as fh:
    fh.write('chrom\tstart0\tend\tbp\tclass\tunit_bp\tperiodicity_score\tproposed_label\n'); nb = 0
    for r in out:
        if r['periodic'] != 'yes': continue
        k = r['array_id'] + '|' + r['monomer_class']
        for s_, e_ in STR.get(k, []):
            sc, _ = score(r['chrom'], s_, e_, r['length_bp'])
            if sc == sc and sc >= thr: fh.write(f"{r['chrom']}\t{s_}\t{e_}\t{e_ - s_}\t{k}\t{r['length_bp']}\t{sc:.3f}\t{r['proposed_label']}\n"); nb += e_ - s_
print(G, 'periodic stretches of unsupported classes: bp', nb)
v = collections.Counter(); vb = collections.Counter()
for r in out: key = r['verdict'].split(' joins ')[0] + (' joins a family' if ' joins ' in r['verdict'] and not r['verdict'].startswith('weak') else ''); v[key] += 1; vb[key] += r['tile_bp']
for k in v: print(G, 'unsupported classes:', k, v[k], 'classes', vb[k], 'tile bp')
print(G, 'done', round(time.time() - t0), 's (family join', round(time.time() - t1), 's)')
