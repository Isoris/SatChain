"""loss_test_hor.py (2026-11-17, M095): two structures that the monomer level cannot hold.
A  HIDDEN HIGHER-ORDER UNITS: a 'monomer' whose consensus is n copies of a shorter unit (positive control MacSat168: 641 bp = 3 x ~214 bp).
   For every letter representative of a complex family (letters_book.fa; the family representatives are among them) and n = 2, 3, 4
   (sub-unit >= 30 bp): self identity = identity of the unit with itself rotated by L / n (edlib global alignment, best rotation within
   +/- 5 % of L / n). Null = the same statistic on NDEC (20) first-order Markov copies of the unit. Call (named HOR_MIN_ID, swept 55-85):
   self identity >= HOR_MIN_ID and > null maximum + 5 points. Discriminators: the decoy pass rate per cut, the controls (MacSat168 n = 3
   positive; GarSat62 / GarSat154 / GarSat41 negative, checked by dot plot on 2026-11-16), and the genome itself: the representative's
   own array is periodic at L / n (loss_test_period score at L / n >= PERIODIC_EXCESS of that genome).
B  LONG-PERIOD REPEATS: stretches of confident copies of several families (orphan stretches with >= 3 tiles and >= 3 families) that recur
   along one array: step 03 cut one long element into several 'monomer' classes, each class is supported (>= 8 good copies) but no copy is
   tandem at its own length, so val56 (lags <= 1 kb in 2-kb windows) drops the runs. Per array with >= 3 such stretches: spacing of the
   stretches, sequence identity of neighbouring stretches (edlib infix), null = the stretch against the sequence just downstream of it.
   Call (named LONGPERIOD_MIN_ID 80, swept 70 / 80 / 90): median neighbour identity >= cut and null < 65.
out (AUD): hidden_hor_<G>.tsv, hidden_hor_sweep_<G>.tsv, long_period_repeats_<G>.tsv, long_period_sweep_<G>.tsv. usage: loss_test_hor.py <G>"""
import sys, os, random, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from loss_common import *
import famtest as ft, edlib
G = sys.argv[1]; rng = random.Random(95); NDEC = 20; D = f'{V}/denovo_final_2026-11-17/{G}'; t0 = time.time()
SQ = Seq(G)


def markov(s, rng):
    t = s + s[0]; nx = collections.defaultdict(list)
    for a, b in zip(t, t[1:]): nx[a].append(b)
    out = [rng.choice(s)]
    while len(out) < len(s): out.append(rng.choice(nx[out[-1]]))
    return ''.join(out)


def selfid(s, n):
    L = len(s); k0 = L / n; lo = int(round(k0 * 0.95)); hi = int(round(k0 * 1.05)); best = (0.0, 0); step = max(1, (hi - lo) // 40)
    for k in range(lo, hi + 1, step):
        d = edlib.align(s, s[k:] + s[:k], mode='NW', k=int(0.5 * L))['editDistance']
        if d >= 0 and 100 * (1 - d / L) > best[0]: best = (100 * (1 - d / L), k)
    return best


def idl(a, ok, d):
    if d <= 0 or d >= len(a): return float('nan')
    m = ok[:-d] & ok[d:]; n = m.sum()
    return float(((a[:-d] == a[d:]) & m).sum() / n) if n > 50 else float('nan')


def gscore(c, s, e, L):
    L = int(round(L))
    if e - s < 2 * L or e - s - 1.4 * L < 60: return float('nan')
    if e - s > 20000: m = (s + e) // 2; s, e = m - 10000, m + 10000
    a = np.frombuffer(SQ.get(c, s, e), dtype=np.uint8); ok = a != 78; tol = 0 if L < 25 else 1 if L <= 75 else int(round(0.02 * L))
    f = lambda d: np.nanmax([idl(a, ok, x) for x in range(d - tol, d + tol + 1)] + [-1.0])
    return float(f(L) - max(f(int(round(0.73 * L))), f(int(round(1.37 * L)))))


PE = [float(r['PERIODIC_EXCESS']) for r in rd(f'{AUD}/period_threshold_{G}.tsv') if r['chosen'] == 'yes'][0]
A = a02(G); let = {r['letter']: r for r in rd(D + '/letters.tsv')}; stype = {r['family']: r['sequence_type'] for r in rd(D + '/families.tsv')}
famrep = {r['representative']: r['family'] for r in rd(D + '/families.tsv')}
runs = collections.defaultdict(list)
for r in catalogue(G): runs[r['array_id_v46']].append((int(r['end']) - int(r['start0']), r['chrom'], int(r['start0']), int(r['end'])))
rows = []; dec = collections.defaultdict(list)
for nm, s in ft.read_fa(D + '/letters_book.fa'):
    r = let[nm]
    if stype.get(r['family']) != 'complex' or 'N' in s: continue
    L = len(s); aid = r['representative'].split('|')[0]
    for n in (2, 3, 4):
        if L / n < 30: continue
        v, k = selfid(s, n); nul = [selfid(markov(s, rng), n)[0] for _ in range(NDEC)]; dec[n] += nul
        g = float('nan')
        if v >= 55 and runs.get(aid):
            _, c, a_, b_ = max(runs[aid]); g = gscore(c, a_, b_, k)
        elif v >= 55: c, a_, b_ = A[aid][0], A[aid][1], A[aid][2]; g = gscore(c, a_, b_, k)
        rows.append(dict(letter=nm, family=r['family'], is_family_representative=int(r['representative'] in famrep), representative=r['representative'], confident_bp=int(r['confident_bp']), unit_bp=L, n=n, subunit_bp=k,
                         self_identity=round(v, 1), null_max=round(max(nul), 1), null_median=round(float(np.median(nul)), 1), genome_score_at_subunit=g))
print(G, 'tested', len(rows), round(time.time() - t0), 's', flush=True)
with open(f'{AUD}/hidden_hor_sweep_{G}.tsv', 'w', newline='\n') as fh:
    fh.write('HOR_MIN_ID\tn_calls\tfamilies_called\tconfident_bp_called\tdecoy_pass_rate\tshare_of_calls_confirmed_by_genome_periodicity_at_subunit\tMacSat168_n3_called\tGarSat62_GarSat154_GarSat41_called\n')
    alld = np.array(sum(dec.values(), []))
    for cut in (55, 60, 65, 70, 75, 80, 85):
        x = [r for r in rows if r['self_identity'] >= cut and r['self_identity'] > r['null_max'] + 5]
        conf_ = [r for r in x if r['genome_score_at_subunit'] == r['genome_score_at_subunit']]
        fh.write(f"{cut}\t{len(x)}\t{len({r['family'] for r in x})}\t{sum(r['confident_bp'] for r in {r['letter']: r for r in x}.values())}\t{(alld >= cut).mean():.4f}\t"
                 f"{np.mean([r['genome_score_at_subunit'] >= PE for r in conf_]) if conf_ else float('nan'):.3f}\t{int(any(r['family'] == 'MacSat168' and r['n'] == 3 for r in x))}\t"
                 f"{','.join(sorted({r['family'] for r in x if r['family'] in ('GarSat62', 'GarSat154', 'GarSat41')})) or 'none'}\n")
HOR_MIN_ID = 70
for r in rows:
    r['call'] = ('hidden_higher_order_unit' if r['self_identity'] >= HOR_MIN_ID and r['self_identity'] > r['null_max'] + 5 and r['genome_score_at_subunit'] == r['genome_score_at_subunit'] and r['genome_score_at_subunit'] >= PE else
                 'internal_repeat_not_confirmed_in_genome' if r['self_identity'] >= HOR_MIN_ID and r['self_identity'] > r['null_max'] + 5 else 'no')
with open(f'{AUD}/hidden_hor_{G}.tsv', 'w', newline='\n') as fh:
    cols = list(rows[0]); fh.write('\t'.join(cols) + '\n')
    for r in sorted(rows, key=lambda r: (r['call'] == 'no', -r['confident_bp'])): fh.write('\t'.join(f'{r[k]:.3f}' if isinstance(r[k], float) else str(r[k]) for k in cols) + '\n')
c = collections.Counter(r['call'] for r in rows); print(G, 'HOR calls', dict(c), 'families', len({r['family'] for r in rows if r['call'] == 'hidden_higher_order_unit'}), flush=True)
for r in sorted([r for r in rows if r['call'] == 'hidden_higher_order_unit'], key=lambda r: -r['confident_bp'])[:12]: print('  ', r['letter'], r['unit_bp'], 'n', r['n'], r['subunit_bp'], r['self_identity'], r['null_max'], round(r['genome_score_at_subunit'], 3), r['confident_bp'])
# ---------- B long-period repeats
st = [r for r in rd(f'{AUD}/orphan_stretches_{G}.tsv') if int(r['n_tiles']) >= 3 and int(r['n_families']) >= 3]
by = collections.defaultdict(list)
for r in st: by[r['array_id']].append(r)
out = []
for aid, v in by.items():
    if len(v) < 3: continue
    v.sort(key=lambda r: int(r['start0'])); c = v[0]['chrom']; ids = []; nul = []
    for p, q in zip(v, v[1:]):
        a = SQ.get(c, int(p['start0']), min(int(p['end']), int(p['start0']) + 4000)).decode(); pad = int(0.2 * len(a)) + 50
        b = SQ.get(c, int(q['start0']) - pad, int(q['start0']) + len(a) + pad).decode(); f_ = SQ.get(c, int(p['end']) + 200, int(p['end']) + 200 + len(a) + 2 * pad).decode()
        if len(a) < 200 or 'N' in a: continue
        d = edlib.align(a, b, mode='HW')['editDistance']; ids.append(100 * (1 - d / len(a)))
        if len(f_) >= len(a): d = edlib.align(a, f_, mode='HW')['editDistance']; nul.append(100 * (1 - d / len(a)))
    if not ids: continue
    sp = np.diff([int(r['start0']) for r in v]); fams = collections.Counter(r['family'] for r in v)
    out.append(dict(array_id=aid, chrom=c, start0=int(v[0]['start0']), end=int(v[-1]['end']), span_bp=int(v[-1]['end']) - int(v[0]['start0']), n_stretches=len(v), stretch_bp_median=int(np.median([int(r['bp']) for r in v])),
                    stretch_bp_total=sum(int(r['bp']) for r in v), spacing_median=int(np.median(sp)), spacing_min=int(sp.min()), spacing_max=int(sp.max()), spacing_cv=round(float(sp.std() / sp.mean()), 3),
                    neighbour_identity_median=round(float(np.median(ids)), 1), neighbour_identity_min=round(float(np.min(ids)), 1), null_identity_median=round(float(np.median(nul)), 1) if nul else 'NA',
                    loss_reasons='; '.join(f'{k}:{n}' for k, n in collections.Counter(r['loss_reason'] for r in v).most_common()), top_families='; '.join(f'{k}:{n}' for k, n in fams.most_common(3)),
                    families_per_stretch_median=int(np.median([int(r['n_families']) for r in v])), unit_bp_of_tiles=int(np.median([int(r['unit_bp']) for r in v]))))
with open(f'{AUD}/long_period_sweep_{G}.tsv', 'w', newline='\n') as fh:
    fh.write('LONGPERIOD_MIN_ID\tarrays_called\tstretches\tstretch_bp\tspan_bp\tmedian_null_identity_of_called\tarrays_called_with_null_ge_65\n')
    for cut in (70, 80, 90):
        x = [r for r in out if r['neighbour_identity_median'] >= cut]; nn = [r['null_identity_median'] for r in x if r['null_identity_median'] != 'NA']
        fh.write(f"{cut}\t{len(x)}\t{sum(r['n_stretches'] for r in x)}\t{sum(r['stretch_bp_total'] for r in x)}\t{sum(r['span_bp'] for r in x)}\t{np.median(nn) if nn else 'NA'}\t{sum(1 for v_ in nn if v_ >= 65)}\n")
for r in out: r['call'] = 'long_period_repeat' if r['neighbour_identity_median'] >= 80 and (r['null_identity_median'] == 'NA' or r['null_identity_median'] < 65) else 'no'
with open(f'{AUD}/long_period_repeats_{G}.tsv', 'w', newline='\n') as fh:
    cols = list(out[0]) if out else ['array_id']; fh.write('\t'.join(cols) + '\n')
    for r in sorted(out, key=lambda r: (r['call'] == 'no', -r['stretch_bp_total'])): fh.write('\t'.join(str(r[k]) for k in cols) + '\n')
x = [r for r in out if r['call'] == 'long_period_repeat']
print(G, 'long-period arrays tested', len(out), 'called', len(x), 'stretch bp', sum(r['stretch_bp_total'] for r in x), 'span bp', sum(r['span_bp'] for r in x), round(time.time() - t0), 's')
for r in x[:0] + sorted(x, key=lambda r: -r['stretch_bp_total'])[:8]: print('  ', r['array_id'], r['chrom'], r['start0'], r['end'], 'n', r['n_stretches'], 'unit', r['stretch_bp_median'], 'period', r['spacing_median'], 'cv', r['spacing_cv'], 'id', r['neighbour_identity_median'], 'null', r['null_identity_median'], r['loss_reasons'])
