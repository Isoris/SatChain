"""loss_test_tiles.py (2026-11-17, M095): what the tile level holds that the run / catalogue level does not (no genome sequence needed here;
the periodicity check of every item is loss_test_period.py).
1 ORPHAN STRETCHES  tiles >= 80 % identical to their class that are not in a catalogue run (< 50 % covered), chained inside their array:
    neighbours <= GAPU (1) unit apart, whatever their family (family = the dominant one by bp; n_families says how many). Loss reason per stretch from the layers:
    failed_val56 | dropped_by_59 (contained / trimmed) | posterior_0.5_to_0.95 | fewer_than_4_confident_copies (56 --min-c) |
    HMM_background (>= 4 confident copies, posterior < 0.5) | run_edge_trim (touches a catalogue run of its array)
2 MINORITY FAMILIES inside catalogue runs (a run carries ONE family = majority of its confident copies, 59 stats()): confident copies of
    another family, per run; blocks of >= 3 consecutive minority copies -> sub-run blocks.
3 DROPPED RUNS  every val56-failed run (q0.9) and every 59-dropped run with its confident copies and families.
4 RESIDUAL TANDEM WINDOWS  step-57 windows (small scale) that touch no catalogue run, max_excess above the 58 tier, lag >= 7, merged when
    neighbours agree on the lag (10 %): the label-free signal the catalogue does not hold; tier swept (p95 / p99 / p99.9) with the lag
    reproducibility of overlapping neighbour windows as discriminator (null = windows below the null median).
5 CLASS CONSENSUS LENGTH vs its copies (03 consensus_of keeps the reference copy length), 6 RUN UNIT (02 period) vs dominant class length,
7 TRUNCATED but identical copies (>= 80 %, length off by > 15 %: W symbol, never 'confident').
out (AUD): orphan_stretches_<G>.tsv, minority_family_runs_<G>.tsv, minority_blocks_<G>.tsv, dropped_runs_<G>.tsv, residual_tandem_<G>.tsv,
residual_tandem_sweep_<G>.tsv, class_length_<G>.tsv, run_unit_mismatch_<G>.tsv, tiles_summary_<G>.tsv. usage: loss_test_tiles.py <G>"""
import sys, os, pickle
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from loss_common import *
G = sys.argv[1]; GAPU = 1.0; Lr = pickle.load(open(f'{WORK}/layers_{G}.pkl', 'rb')); CV = {k: Cover(v) for k, v in Lr.items()}
A = a02(G); T = load_tiles(G); N = len(T['arr'])
cf = {r['array_id'] + '|' + r['monomer_class']: r for r in rd(f'{V}/denovo_final_2026-11-17/{G}/classes_families.tsv')}
names = T['cls_names']; stype = {'unsupported': 1, 'micro': 2, 'lowcomplexity': 3, 'complex': 4}
cls_sup = np.array([stype[cf[k]['sequence_type']] if k in cf else 1 for k in names], np.uint8)
cls_fam = np.array([cf[k]['family'] if k in cf and cf[k]['family'] != 'unsupported' else 'unsupported:' + k for k in names])
cls_f75 = np.array([cf[k]['family_75'] if k in cf and cf[k]['family'] != 'unsupported' else 'new:' + k.split('|')[0] for k in names])
cls_len = np.array([int(cf[k]['length_bp']) if k in cf else 0 for k in names])
arr_chrom = np.array([A[a][0] for a in T['arr_ids']]); tchrom = arr_chrom[T['arr']]; S = T['start']; E = T['end']; idt = T['ident']
good = idt >= 80; conf = good & T['complete']; summ = []
incat = np.zeros(N, bool); cov = {}
for k in ('cat', 'h50', 'h95', 'drop_val', 'drop59'):
    cov[k] = np.zeros(N, np.int64)
    for c in np.unique(tchrom):
        m = np.where(tchrom == c)[0]; cov[k][m] = CV[k].covvec(c, S[m], E[m])
incat = cov['cat'] >= 0.5 * (E - S)
# ---------- 1 orphan stretches
o = np.where(good & ~incat)[0]; o = o[np.lexsort((S[o], T['arr'][o]))]; rows = []
catruns = collections.defaultdict(list)
for r in catalogue(G): catruns[r['array_id_v46']].append((int(r['start0']), int(r['end']), r['run_id'], r['family']))
i = 0
while i < len(o):
    j = i; t0 = o[i]; fam = cls_fam[T['cls'][t0]]
    while j + 1 < len(o):
        a, b = o[j], o[j + 1]
        if T['arr'][a] != T['arr'][b] or S[b] - E[a] > GAPU * max(E[a] - S[a], E[b] - S[b]): break
        j += 1
    ix = o[i:j + 1]; c = tchrom[t0]; s = int(S[ix[0]]); e = int(E[ix[-1]]); nC = int(conf[ix].sum()); bp = int((E[ix] - S[ix]).sum())
    fb = collections.Counter()
    for k_, l_ in zip(cls_fam[T['cls'][ix]].tolist(), (E[ix] - S[ix]).tolist()): fb[k_] += l_
    fam = fb.most_common(1)[0][0]; t0 = ix[[k_ == fam for k_ in cls_fam[T['cls'][ix]].tolist()].index(True)]
    f = lambda k: cov[k][ix].sum() / bp
    aid = T['arr_ids'][T['arr'][t0]]; touch = any(rs - 2 * (e - s) / len(ix) <= e and s <= re_ + 2 * (e - s) / len(ix) for rs, re_, _, _ in catruns.get(aid, []))
    reason = ('failed_val56' if f('drop_val') >= 0.5 else 'dropped_by_59' if f('drop59') >= 0.5 else 'posterior_0.5_to_0.95' if f('h50') >= 0.5 and f('h95') < 0.5 else
              'run_edge_trim' if touch else 'fewer_than_4_confident_copies' if nC < 4 else 'HMM_background')
    rows.append(dict(chrom=c, start0=s, end=e, bp=e - s, tile_bp=bp, array_id=aid, family=fam, sequence_type={1: 'unsupported', 2: 'micro', 3: 'lowcomplexity', 4: 'complex'}[int(cls_sup[T['cls'][t0]])],
                     n_tiles=len(ix), n_confident=nC, n_families=len(fb), dominant_family_share=round(fb[fam] / bp, 3), unit_bp=int(np.median(E[ix] - S[ix])), class_len=int(cls_len[T['cls'][t0]]), mean_identity=round(float(idt[ix].mean()), 2), loss_reason=reason,
                     tand999_share=round(CV['tand999'].cov(c, s, e) / (e - s), 3), in_cen31=int(CV['cen31'].cov(c, s, e) > 0)))
    i = j + 1
cols = list(rows[0])
with open(f'{AUD}/orphan_stretches_{G}.tsv', 'w', newline='\n') as fh:
    fh.write('\t'.join(cols) + '\n')
    for r in sorted(rows, key=lambda r: -r['tile_bp']): fh.write('\t'.join(str(r[k]) for k in cols) + '\n')
for st in ('complex', 'micro', 'lowcomplexity', 'unsupported'):
    for kmin in (1, 2, 3, 4, 8):
        x = [r for r in rows if r['sequence_type'] == st and r['n_tiles'] >= kmin]
        summ.append(('orphan_stretches', st, f'n_tiles>={kmin}', len(x), sum(r['tile_bp'] for r in x), 'share bp in 58 p99.9 tandem regions', round(sum(r['tile_bp'] * r['tand999_share'] for r in x) / max(1, sum(r['tile_bp'] for r in x)), 3)))
    for rs, n in collections.Counter(r['loss_reason'] for r in rows if r['sequence_type'] == st and r['n_tiles'] >= 3).most_common():
        summ.append(('orphan_stretches_reason(n_tiles>=3)', st, rs, n, sum(r['tile_bp'] for r in rows if r['sequence_type'] == st and r['n_tiles'] >= 3 and r['loss_reason'] == rs), '', ''))
# ---------- 2 minority families inside runs
byarr = collections.defaultdict(list)
order = np.lexsort((S, T['arr']))
bounds = np.flatnonzero(np.diff(T['arr'][order])) + 1; starts = np.concatenate(([0], bounds)); ends = np.concatenate((bounds, [N]))
aslice = {T['arr_ids'][T['arr'][order[a]]]: order[a:b] for a, b in zip(starts, ends)}
mr = []; blocks = []; agree = 0; nrun = 0
for r in catalogue(G):
    ix = aslice.get(r['array_id_v46'])
    if ix is None: continue
    s, e = int(r['start0']), int(r['end']); ix = ix[(S[ix] >= s) & (E[ix] <= e)]; cx = ix[conf[ix]]
    if not len(cx): continue
    nrun += 1; fam = cls_f75[T['cls'][cx]]; L = E[cx] - S[cx]; bpf = collections.Counter()
    for f_, l_ in zip(fam, L): bpf[f_] += int(l_)
    dom = bpf.most_common(1)[0][0]; cnt_dom = collections.Counter(fam).most_common(1)[0][0]; agree += cnt_dom == r['family']
    minor = int(sum(v for k, v in bpf.items() if k != cnt_dom)); let = len(set(T['sub'][cx].tolist()))
    wj = ix[~conf[ix]]
    mr.append(dict(run_id=r['run_id'], chrom=r['chrom'], start0=s, end=e, bp=e - s, family_catalogue=r['family'], element_class=r['element_class'], n_conf=len(cx), n_families=len(bpf), n_letters=let,
                   minority_bp=minor, minority_share=round(minor / max(1, int(L.sum())), 3), families='; '.join(f'{k}:{v}' for k, v in bpf.most_common(4)),
                   nonconfident_tile_bp=int((E[wj] - S[wj]).sum()), uncovered_bp=int(e - s - (E[ix] - S[ix]).sum())))
    k = 0
    while k < len(cx):
        m = k
        while m + 1 < len(cx) and fam[m + 1] == fam[k]: m += 1
        if fam[k] != cnt_dom and m - k + 1 >= 3:
            blocks.append((r['chrom'], int(S[cx[k]]), int(E[cx[m]]), fam[k], m - k + 1, r['run_id'], r['family'], round(float(idt[cx[k:m + 1]].mean()), 2)))
        k = m + 1
with open(f'{AUD}/minority_family_runs_{G}.tsv', 'w', newline='\n') as fh:
    cols = list(mr[0]); fh.write('\t'.join(cols) + '\n')
    for r in sorted(mr, key=lambda r: -r['minority_bp']): fh.write('\t'.join(str(r[k]) for k in cols) + '\n')
with open(f'{AUD}/minority_blocks_{G}.tsv', 'w', newline='\n') as fh:
    fh.write('chrom\tstart0\tend\tfamily_75\tn_confident_copies\trun_id\trun_family\tmean_identity\n')
    for b in sorted(blocks, key=lambda b: -(b[2] - b[1])): fh.write('\t'.join(map(str, b)) + '\n')
summ += [('run_family', 'runs with confident copies', 'all', nrun, sum(r['bp'] for r in mr), 'catalogue family = most frequent family_75 of the confident copies', round(agree / nrun, 4)),
         ('run_family', 'runs with >= 2 families', 'any minority', sum(r['n_families'] > 1 for r in mr), sum(r['minority_bp'] for r in mr), '', ''),
         ('run_family', 'runs with minority share >= 10 %', '', sum(r['minority_share'] >= 0.1 for r in mr), sum(r['minority_bp'] for r in mr if r['minority_share'] >= 0.1), '', ''),
         ('run_family', 'minority blocks >= 3 copies', '', len(blocks), sum(b[2] - b[1] for b in blocks), '', ''),
         ('run_letters', 'runs with >= 2 letters (subfamily_id of the copies; never read by the chain)', '', sum(r['n_letters'] > 1 for r in mr), sum(r['bp'] for r in mr if r['n_letters'] > 1), '', ''),
         ('run_content', 'non-confident tile bp inside runs (W / J)', '', len(mr), sum(r['nonconfident_tile_bp'] for r in mr), '', ''),
         ('run_content', 'bp inside runs under no tile wholly inside the run', '', len(mr), sum(r['uncovered_bp'] for r in mr), '', '')]
# ---------- 3 dropped runs
dr = []
for src, it in (('val56_q0.9', [(r['chrom'], int(r['start0']), int(r['end']), r['run_id'].split('|')[0], f"score {r['score']} modal_lag {r['modal_lag']}") for r in rd(f'{RUN}/hmm56_{G}/val56_runs_{G}.tsv') if r['kept_q0.9'] == 'no']),
                ('59_dropped', [(r['chrom'], int(r['start0']), int(r['end']), r['array_id'], r['reason']) for r in rd(f'{RUN}/cat59/59_dropped_runs_{G}.tsv')])):
    for c, s, e, aid, note in it:
        ix = aslice.get(aid, np.array([], int)); ix = ix[(S[ix] >= s) & (E[ix] <= e)]; cx = ix[conf[ix]]; fam = collections.Counter(cls_fam[T['cls'][cx]].tolist())
        dom = fam.most_common(1)[0] if fam else ('none', 0); st = int(cls_sup[T['cls'][cx]].max()) if len(cx) else 0
        dr.append(dict(source=src, chrom=c, start0=s, end=e, bp=e - s, array_id=aid, note=note, n_confident=len(cx), dominant_family=dom[0], dominant_family_copies=dom[1],
                       supported={0: 'no_copy', 1: 'unsupported', 2: 'micro', 3: 'lowcomplexity', 4: 'complex'}[st], unit_bp=int(np.median(E[cx] - S[cx])) if len(cx) else 0,
                       mean_identity=round(float(idt[cx].mean()), 2) if len(cx) else 'NA', still_in_catalogue_share=round(CV['cat'].cov(c, s, e) / (e - s), 3)))
with open(f'{AUD}/dropped_runs_{G}.tsv', 'w', newline='\n') as fh:
    cols = list(dr[0]); fh.write('\t'.join(cols) + '\n')
    for r in sorted(dr, key=lambda r: -r['bp']): fh.write('\t'.join(str(r[k]) for k in cols) + '\n')
for src in ('val56_q0.9', '59_dropped'):
    for st in ('complex', 'micro', 'lowcomplexity', 'unsupported', 'no_copy'):
        x = [r for r in dr if r['source'] == src and r['supported'] == st]
        if x: summ.append(('dropped_runs', src, st, len(x), sum(r['bp'] for r in x), 'bp still covered by another catalogue run', round(sum(r['bp'] * r['still_in_catalogue_share'] for r in x))))
# ---------- 4 residual tandem windows (57 small scale)
q = {r['scale']: r for r in rd(f'{V}/cal58_{G}/58_null_quantiles.tsv')}; tiers = {k: float(q['small'][k]) for k in ('p95', 'p99', 'p99.9')}
W = collections.defaultdict(list)
with open(f'{V}/scan57/scan57_{G}_job0.tsv') as fh:
    h = fh.readline().rstrip('\n').split('\t')
    for l in fh:
        f = l.rstrip('\n').split('\t')
        if f[1] != 'small' or f[5] == 'NA' or f[6] == 'NA': continue
        W[f[0]].append((int(f[2]), int(f[3]), float(f[5]), float(f[6])))
i02 = Cover({c: Lr['i02e'].get(c, []) + Lr['i02n'].get(c, []) for c in set(Lr['i02e']) | set(Lr['i02n'])})
tile_any = Cover({c: Lr['tC'].get(c, []) + Lr['tW'].get(c, []) + Lr['tJ'].get(c, []) for c in set(Lr['tC']) | set(Lr['tW']) | set(Lr['tJ'])})
sweep = []; regions = []
compat = lambda a, b: abs(a - b) <= 0.1 * max(a, b) or any(abs(a - k * b) <= 0.1 * max(a, k * b) or abs(b - k * a) <= 0.1 * max(b, k * a) for k in (2, 3))
allw = [(c, i) for c, v in W.items() for i in range(len(v))]
med = float(np.median([W[c][i][2] for c, i in allw]))
def lagrep(sel):
    n = 0; k = 0
    for c, i in sel:
        v = W[c]
        if i + 1 < len(v) and v[i + 1][0] < v[i][1] and v[i][3] >= 7:
            n += 1; k += v[i + 1][3] >= 7 and compat(v[i][3], v[i + 1][3])
    return k / max(1, n), n
nullrep = lagrep([(c, i) for c, i in allw if W[c][i][2] <= med])
for tn, thr in tiers.items():
    sel = [(c, i) for c, i in allw if W[c][i][2] > thr and W[c][i][3] >= 7]
    res = [(c, i) for c, i in sel if CV['cat'].cov(c, W[c][i][0], W[c][i][1]) == 0]
    ins = [(c, i) for c, i in res if i02.cov(c, W[c][i][0], W[c][i][1]) >= 0.5 * (W[c][i][1] - W[c][i][0])]
    u = lambda sel_: sum(ubp(union([(W[c][i][0], W[c][i][1]) for c2, i in sel_ if c2 == c])) for c in {c for c, _ in sel_})
    sweep.append((tn, thr, len(sel), u(sel), len(res), u(res), len(ins), u(ins), round(lagrep(res)[0], 3), round(lagrep(ins)[0], 3), round(lagrep(sel)[0], 3), round(nullrep[0], 3)))
    if tn == 'p99.9':
        cur = None
        for c, i in sorted(res):
            s, e, x, lag = W[c][i]
            if cur and cur[0] == c and s <= cur[2] and compat(lag, cur[5][-1]): cur[2] = e; cur[3].append(x); cur[5].append(lag)
            else:
                if cur: regions.append(cur)
                cur = [c, s, e, [x], None, [lag]]
        if cur: regions.append(cur)
with open(f'{AUD}/residual_tandem_sweep_{G}.tsv', 'w', newline='\n') as fh:
    fh.write('tier\tmax_excess_threshold\tn_windows_above\tbp_above\tn_windows_touching_no_catalogue_run\tbp_no_run\tn_no_run_inside_02\tbp_no_run_inside_02\tlag_reproducibility_no_run\tlag_reproducibility_no_run_inside_02\tlag_reproducibility_all_above\tlag_reproducibility_null_windows_below_median\n')
    for r in sweep: fh.write('\t'.join(map(str, r)) + '\n'); print(G, 'residual', *r)
with open(f'{AUD}/residual_tandem_{G}.tsv', 'w', newline='\n') as fh:
    fh.write('chrom\tstart0\tend\tbp\tn_windows\tmax_excess\tlag_bp\tlag_min\tlag_max\tin_02_share\ttile_share\tC_tile_share\tsupported_good_share\th50_share\tdrop_val_share\n')
    for c, s, e, xs, _, lags in sorted(regions, key=lambda r: -max(r[3]) * (r[2] - r[1])):
        L = e - s; lag = lags[int(np.argmax(xs))]
        fh.write(f"{c}\t{s}\t{e}\t{L}\t{len(xs)}\t{max(xs):.4f}\t{lag:.0f}\t{min(lags):.0f}\t{max(lags):.0f}\t{i02.cov(c, s, e) / L:.3f}\t{tile_any.cov(c, s, e) / L:.3f}\t{CV['tC'].cov(c, s, e) / L:.3f}\t"
                 f"{(CV['sup_complex'].cov(c, s, e) + CV['sup_simple'].cov(c, s, e)) / L:.3f}\t{CV['h50'].cov(c, s, e) / L:.3f}\t{CV['drop_val'].cov(c, s, e) / L:.3f}\n")
summ.append(('residual_tandem', 'p99.9 regions touching no catalogue run', 'all', len(regions), sum(r[2] - r[1] for r in regions), '', ''))
# ---------- 5 class consensus length vs copies
cl = []; oc = np.argsort(T['cls'], kind='stable'); cb = np.flatnonzero(np.diff(T['cls'][oc])) + 1
for a, b in zip(np.concatenate(([0], cb)), np.concatenate((cb, [N]))):
    ix = oc[a:b]; k = names[T['cls'][ix[0]]]; L0 = cls_len[T['cls'][ix[0]]]; g = ix[good[ix]]
    if len(g) < 8 or L0 == 0: continue
    L = E[g] - S[g]; d = float(np.median(L)) - L0
    cl.append((k, L0, len(g), float(np.median(L)), d, round(100 * d / L0, 2), int(np.median(T['ins'][g])), int(np.median(T['dele'][g])),
               round(float(np.mean(np.abs(L - L0) > 0.15 * L0)), 3)))
with open(f'{AUD}/class_length_{G}.tsv', 'w', newline='\n') as fh:
    fh.write('class\tconsensus_length_bp\tgood_copies\tmedian_copy_length\tdiff_bp\tdiff_percent\tmedian_insertions\tmedian_deletions\tshare_copies_off_by_15pct\n')
    for r in sorted(cl, key=lambda r: -abs(r[5])): fh.write('\t'.join(map(str, r)) + '\n')
d = np.array([r[5] for r in cl])
summ += [('class_consensus_length', 'classes with >= 8 good copies', 'all', len(cl), '', 'median |diff| %', round(float(np.median(np.abs(d))), 2)),
         ('class_consensus_length', 'copies shorter than consensus by >= 2 %', '', int((d <= -2).sum()), '', 'share', round(float((d <= -2).mean()), 3)),
         ('class_consensus_length', 'copies longer than consensus by >= 2 %', '', int((d >= 2).sum()), '', 'share', round(float((d >= 2).mean()), 3))]
# ---------- 6 run unit (02 period) vs dominant class
con = {}
for d_ in (f'{V}/out/fClaHyb_{G}_satellites', f'{V}/new03_{G}'):
    for r in rd(d_ + '/03_array_consensus.tsv'): con[(r['array_id'], r['monomer_class'])] = int(r['consensus_length_bp'])
um = []
for r in catalogue(G):
    L = con.get((r['array_id_v46'], r['dominant_class'])); u = int(r['unit_bp'])
    if not L: continue
    ratio = L / max(1, u); cls_now = 'micro' if L <= 6 else 'mini' if L < 100 else 'satellite'
    if abs(ratio - 1) > 0.15: um.append((r['run_id'], r['chrom'], r['start0'], r['end'], r['bp'], r['family'], r['element_class'], u, r['unit_class'], r['dominant_class'], L, cls_now, round(ratio, 2), r['putative_centromeric_array_L1'], r['cen_candidate_ror']))
with open(f'{AUD}/run_unit_mismatch_{G}.tsv', 'w', newline='\n') as fh:
    fh.write('run_id\tchrom\tstart0\tend\tbp\tfamily\telement_class\tunit_bp_catalogue_(02_period)\tunit_class_catalogue\tdominant_class\tdominant_class_consensus_bp\tunit_class_by_class_length\tratio\tcentromeric_L1\tcen_candidate_ror\n')
    for r in sorted(um, key=lambda r: -int(r[4])): fh.write('\t'.join(map(str, r)) + '\n')
sw = [r for r in um if r[8] != r[11]]
summ += [('run_unit', 'runs whose dominant class length differs > 15 % from unit_bp (02 period)', '', len(um), sum(int(r[4]) for r in um), '', ''),
         ('run_unit', 'of these: unit_class would change (100-bp rule)', 'mini -> satellite', sum(1 for r in sw if r[8] == 'mini' and r[11] == 'satellite'), sum(int(r[4]) for r in sw if r[8] == 'mini' and r[11] == 'satellite'), '', ''),
         ('run_unit', 'of these: unit_class would change (100-bp rule)', 'satellite -> mini', sum(1 for r in sw if r[8] == 'satellite' and r[11] != 'satellite'), sum(int(r[4]) for r in sw if r[8] == 'satellite' and r[11] != 'satellite'), '', '')]
# ---------- 7 truncated but identical tiles; qc flags; kinds
tr = good & ~T['complete']
summ += [('tiles', 'truncated (length off > 15 %) but >= 80 % identical', 'all', int(tr.sum()), int((E - S)[tr].sum()), 'in catalogue', int((E - S)[tr & incat].sum())),
         ('tiles', 'qc WARN_SD_unreliable', '', int(((T['qc'] & 2) > 0).sum()), int((E - S)[(T['qc'] & 2) > 0].sum()), 'of these complete and >= 80', int((conf & ((T['qc'] & 2) > 0)).sum())),
         ('tiles', 'qc WARN_overlap_trimmed', '', int(((T['qc'] & 4) > 0).sum()), int((E - S)[(T['qc'] & 4) > 0].sum()), '', ''),
         ('tiles', 'strand_status ambiguous / palindromic', '', int((T['amb'] == 1).sum()), int((T['amb'] == 2).sum()), '', ''),
         ('tiles', 'phase_offset != 0 (copy not in phase with its class consensus)', 'confident copies', int((conf & (T['phase'] > 0)).sum()), int(conf.sum()), 'share', round(float((conf & (T['phase'] > 0)).sum() / conf.sum()), 3))]
kind = np.array([k.split('|')[1][0] for k in names])[T['cls']]
for kd in 'CPK':
    m = kind == kd
    summ.append(('tiles_by_class_kind', kd, 'tiles / bp', int(m.sum()), int((E - S)[m].sum()), 'confident tiles / in catalogue', f'{int((m & conf).sum())} / {int((m & conf & incat).sum())}'))
with open(f'{AUD}/tiles_summary_{G}.tsv', 'w', newline='\n') as fh:
    fh.write('test\tcategory\tsubcategory\tn\tbp\tnote\tvalue\n')
    for r in summ: fh.write('\t'.join(map(str, r)) + '\n'); print(G, *r)
