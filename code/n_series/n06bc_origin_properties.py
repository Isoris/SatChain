"""n06bc_origin_properties.py (stage n06bc; 2026-12-18, lane WL139): N06b-A (opportunity model, descriptive) and N06c-A (entry properties against
copy abundance, neutral background). Contracts and assumptions: n04_n06_contract.py.
  n06b             E = (tract bp / p) x phases x (e/3)^d x (1-e)^(L-d) per entry; observed loci and chromosomes of the same exact reading; calibration
  n06c-calibrate   synthetic abundances on the real properties (no real abundance is used) -> N06c_calibration.tsv, N06C_GATE.json
  n06c             the tests, only for the properties that passed the gate
usage: python -B -P -X utf8 code/n_series/n06bc_origin_properties.py <command> --nseries <{nout}/n_series> --out-dir <dir>"""
import argparse, collections, json, math, os, sys, time
import numpy as np
from scipy import stats
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from n_series import copy_groups as CG, n04_n06_contract as K
from n_series.common import CHECK_COLUMNS, check_row, log_to, read_tsv, write_tsv
from n_series.n04_order import rng_of
from n_series.n06a_specificity import length_class, linguistic_complexity, motif_distance
VERSION = 'N06BC_v1 (2026-12-18)'
BINS = (5, 9, 13, 21, 41)      # length bins of the scan (e_compound_scan LBINS; equality is tested)
CLASSES = ['no edit to the host motif', 'reached on the rate grid', 'reached only above the grid', 'not reached at any rate']


# ------------------------------------------------------------------ N06b
def nearest(s, m):
    """(fewest edits to the pure tract, number of phases at that distance)"""
    e = [motif_distance(s, m, k)['edit'] for k in range(len(m))]; return min(e), e.count(min(e))


def expected(N, d, L, e): return N * (e / 3) ** d * (1 - e) ** (L - d)


def log10_adjusted(lam, n, d, L):
    """log10 of the expected number of sequences of that length and distance with >= n origins"""
    ls = float(stats.poisson.logsf(n - 1, lam)) if n > 0 else 0.0
    if not np.isfinite(ls): ls = n * math.log(lam) - lam - math.lgamma(n + 1) if lam > 0 else -math.inf        # leading term of the tail
    return (math.log(math.comb(L, d)) + d * math.log(3) + ls) / math.log(10)


def classify(N, d, L, n):
    """(class, smallest grid rate at which the search-adjusted number reaches the cut, log10 A at the most favourable rate)"""
    if d == 0: return CLASSES[0], '', ''
    f = lambda e: log10_adjusted(expected(N, d, L, e), n, d, L); cut = math.log10(K.N06B_CUT); best = d / L; amax = f(best)
    if amax < cut: return CLASSES[3], '', amax
    g = [e for e in K.EPS_GRID if f(min(e, best)) >= cut]
    return (CLASSES[1], g[0], amax) if g else (CLASSES[2], '', amax)


def chrom_expected(n, share): return float(sum(1 - (1 - h) ** n for h in share))


def simulate_origins(m, L, e, windows, r):
    """windows of a pure tract (one phase), point substitutions only -> Counter of the changed sequences"""
    base = np.array(['ACGT'.index(m[i % len(m)]) for i in range(L)]); k = r.random((windows, L)) < e
    X = (base + np.where(k, r.integers(1, 4, (windows, L)), 0)) % 4; X = X[k.any(1)].astype(np.uint8)
    return collections.Counter(np.frombuffer(b'ACGT', np.uint8)[x].tobytes().decode() for x in X)


def calibrate_n06b():
    """independent origin only: closed form, and the share of discovered sequences (>= 3 origins) that the model would call not reached"""
    CAL = []
    for m in ('AC', 'AAAT'):
        for L in (8, 12, 16, 24):
            for e in (0.003, 0.01, 0.03, 0.1):
                W = 200000; c = simulate_origins(m, L, e, W, rng_of('n06b', m, L, e)); byd = collections.Counter(); base = (m * L)[:L]
                for s, n in c.items(): byd[sum(x != y for x, y in zip(s, base))] += n
                one = byd[1] + byd[2]; ex = sum(W * math.comb(L, d) * 3 ** d * (e / 3) ** d * (1 - e) ** (L - d) for d in (1, 2)); disc = [(s, n) for s, n in c.items() if n >= 3]; nr = 0
                for s, n in disc: d, ph = nearest(s, m); nr += classify(W * ph, d, L, n)[0] == CLASSES[3]
                CAL.append(dict(host_motif=m, reading_bp=L, rate=e, windows=W, origins_1_2_edits_simulated=one, origins_1_2_edits_closed_form=round(ex, 1), z=round((one - ex) / math.sqrt(ex), 2), sequences_with_3_origins=len(disc), called_not_reached=nr, false_share=round(nr / len(disc), 4) if disc else ''))
    return CAL


def n06b(a, log):
    o = a.out_dir; hc = collections.defaultdict(collections.Counter)
    for r in read_tsv(f'{a.nseries}/n00_inventory/eligible_opportunities_by_block.tsv.gz'): hc[(r['haplotype'], r['host_motif'])][r['chrom']] += int(float(r['host_tract_bp_est'] or 0))
    host = {k: sum(c.values()) for k, c in hc.items()}
    R = []; lab = CG.label_of(a)
    for e in CG.group_table(CG.load_copies(f'{a.nseries}/n00_inventory', a.copy_groups)):
        m = e['host_motif']; q = e['modal']; L = len(q); key = (e['haplotype'], m); H = host[key]
        row = dict(annotation=lab, entry_id=e['token'], haplotype=e['haplotype'], host_motif=m, entry_state=e['state'], copies=e['copies'], copies_length_ok=e['copies_length_ok'], reading=q, reading_bp=L, host_tract_bp=H)
        if e['copies'] < 3: row['model_class'] = 'not eligible: fewer than 3 copies'; R.append(row); continue
        d, ph = nearest(q, m); N = H / len(m) * ph; n = e['modal_loci']; cl, g, A = classify(N, d, L, n)
        row.update(edits_to_host=d, phases=ph, opportunity_windows=round(N, 1), copies_of_reading=e['modal_copies'], loci_observed=n, chromosomes_observed=e['modal_chromosomes'], loci_entry=e['loci'], chromosomes_entry=e['chromosomes'],
                   expected_max=f'{expected(N, d, L, d / L):.4g}', log10_adjusted_max=round(A, 2) if A != '' else '', smallest_grid_rate=g, model_class=cl, chromosomes_expected_by_opportunity=round(chrom_expected(n, [v / H for v in hc[key].values()]), 2),
                   **{f'expected_e{x}': f'{expected(N, d, L, x):.4g}' for x in K.EPS_GRID}); R.append(row)
    cols = (['annotation', 'entry_id', 'haplotype', 'host_motif', 'entry_state', 'copies', 'copies_length_ok', 'reading', 'reading_bp', 'edits_to_host', 'phases', 'host_tract_bp', 'opportunity_windows'] + [f'expected_e{x}' for x in K.EPS_GRID]
            + ['expected_max', 'log10_adjusted_max', 'smallest_grid_rate', 'model_class', 'copies_of_reading', 'loci_observed', 'chromosomes_observed', 'chromosomes_expected_by_opportunity', 'loci_entry', 'chromosomes_entry'])
    write_tsv(f'{o}/N06b_emergence.tsv', R, cols); SM = []; dc = lambda d: '0' if d == 0 else '1-2' if d <= 2 else '3-5' if d <= 5 else '6-9' if d <= 9 else '>=10'
    for G in sorted({r['haplotype'] for r in R}) + ['all']:
        for st in ('all entries', 'element'):
            v = [r for r in R if 'loci_observed' in r and G in ('all', r['haplotype']) and st in ('all entries', r['entry_state'])]
            for D in ('all', '0', '1-2', '3-5', '6-9', '>=10'):
                w = [r for r in v if D in ('all', dc(r['edits_to_host']))]; c = collections.Counter(r['model_class'] for r in w); s = [r for r in w if r['loci_observed'] >= 3]
                SM.append(dict(annotation=lab, haplotype=G, entries_used=st, edits_to_host=D, entries=len(w), **{x: c[x] for x in CLASSES}, median_loci=float(np.median([r['loci_observed'] for r in w])) if w else '', entries_one_locus=sum(r['loci_observed'] == 1 for r in w),
                               entries_with_3_loci=len(s), fewer_chromosomes_than_expected=sum(r['chromosomes_observed'] < r['chromosomes_expected_by_opportunity'] - 0.5 for r in s)))
    write_tsv(f'{o}/N06b_summary.tsv', SM, list(SM[0])); CAL = calibrate_n06b(); write_tsv(f'{o}/N06b_calibration.tsv', CAL, list(CAL[0]))
    CK = [check_row('entries_all_present_once', 'all', len(R), len(R) - len({r['entry_id'] for r in R}), ''), check_row('observed_reading_found', 'all', len(R), sum(r.get('copies_of_reading') == 0 for r in R), 'every eligible reading has a copy'),
          check_row('loci_not_above_entry', 'all', len(R), sum(r['loci_observed'] > r['loci_entry'] for r in R if 'loci_observed' in r), ''), check_row('closed_form_within_5_sd', 'synthetic', len(CAL), sum(abs(r['z']) > 5 for r in CAL), 'simulated tracts'),
          check_row('files_reopened_row_counts', 'all', 3, sum(len(read_tsv(f'{o}/{f}')) != n for f, n in (('N06b_emergence.tsv', len(R)), ('N06b_summary.tsv', len(SM)), ('N06b_calibration.tsv', len(CAL)))), '')]
    write_tsv(f'{o}/CHECKS_n06b.tsv', CK, CHECK_COLUMNS)
    for c in CK: print(c['check'], c['n_tested'], c['n_fail'], c['result'])
    log('n06b done; origin-only sequences called not reached:', sum(r['called_not_reached'] for r in CAL), 'of', sum(r['sequences_with_3_origins'] for r in CAL)); return int(any(c['result'] == 'FAIL' for c in CK))


# ------------------------------------------------------------------ N06c
def dyad(s, loop=10):
    """longest perfect inverted repeat: 2 x arm / length, loop 0-10 bp"""
    L = len(s); best = 0; pr = {('A', 'T'), ('T', 'A'), ('C', 'G'), ('G', 'C')}
    for i in range(L):
        for j in range(i + 1, min(L, i + loop + 2)):
            k = 0
            while i - k >= 0 and j + k < L and (s[i - k], s[j + k]) in pr: k += 1
            best = max(best, k)
    return 2 * best / L


def entry_table(a):
    T = []
    for e in CG.group_table(CG.load_copies(f'{a.nseries}/n00_inventory', a.copy_groups)):
        if e['state'] != 'element': continue
        s = e['ref']; m = e['host_motif']; b = length_class(len(s), BINS)
        T.append(dict(id=e['token'], hap=e['haplotype'], stratum=f'{m}|{b}', p=len(m), bin=b, length=len(s), gc=round(sum(c in 'GC' for c in s) / len(s), 9), dyad=round(dyad(s), 9), complexity=round(linguistic_complexity(s), 9),
                      host_register=int(len(s) % len(m) == 0), copies=e['copies'], loci=e['loci'], copies_length_ok=e['copies_length_ok']))
    return sorted(T, key=lambda t: t['id'])


class Design:
    """strata, property residuals and the permutation of one haplotype x property"""
    def __init__(s, T, hap, prop):
        v = [t for t in T if t['hap'] == hap and (prop != 'host_register' or t['p'] >= 2)]; by = collections.defaultdict(list)
        for t in v: by[t['stratum']].append(t)
        s.total = len(v); s.small = sum(len(x) for x in by.values() if len(x) < K.N06C_MIN_STRATUM); by = {k: x for k, x in by.items() if len(x) >= K.N06C_MIN_STRATUM}
        s.flat = sum(len(x) for x in by.values() if len({t[prop] for t in x}) < 2); by = {k: x for k, x in by.items() if len({t[prop] for t in x}) > 1}
        s.rows = [t for k in sorted(by) for t in by[k]]; s.n = len(s.rows); s.strata = len(by); s.st = np.repeat(np.arange(len(by)), [len(by[k]) for k in sorted(by)])
        s.groups = [np.flatnonzero(s.st == k) for k in range(s.strata)]; s.L = np.array([t['length'] for t in s.rows], float); s.x = np.array([t[prop] for t in s.rows], float)
        s.lr = s.ranks(s.L); s.rx = s.resid(s.ranks(s.x), s.lr)

    def ranks(s, v):
        out = np.zeros(len(v))
        for g in s.groups: r = stats.rankdata(v[g]); out[g] = (r - r.mean()) / len(g)
        return out

    def resid(s, r, l): d = float(l @ l); return r - l * (float(r @ l) / d) if d > 0 else r

    def stat(s, y):
        ry = s.resid(s.ranks(y), s.lr); return float(s.rx @ ry / math.sqrt((s.rx @ s.rx) * (ry @ ry))), ry

    def order(s, B, r): return np.argsort(r.random((B, s.n)) + s.st, 1)        # random keys + stratum number: a permutation inside every stratum

    def perm(s, ry, B, r):
        return np.concatenate([ry[s.order(min(1000, B - k), r)] @ s.rx for k in range(0, B, 1000)]) / math.sqrt((s.rx @ s.rx) * (ry @ ry))

    def p(s, y, B, r):
        o, ry = s.stat(y); nl = s.perm(ry, B, r); return o, (1 + int(np.sum(np.abs(nl) >= abs(o) - 1e-12))) / (B + 1)

    def boot(s, y, B, r):
        out = []
        for _ in range(B):
            i = np.concatenate([g[r.integers(len(g), size=len(g))] for g in s.groups]); l = s.ranks(s.L[i]); rx = s.resid(s.ranks(s.x[i]), l); ry = s.resid(s.ranks(y[i]), l); d = math.sqrt((rx @ rx) * (ry @ ry)); out.append(float(rx @ ry) / d if d > 0 else 0.0)
        return np.percentile(out, [2.5, 97.5])


NC = ('independent', 'truncated at a threshold per length bin', 'grows with length')


def abundance(D, cell, r):
    """synthetic copy numbers: heavy tailed (rounded log-normal), independent of the property unless the cell says otherwise"""
    z = r.standard_normal(D.n)
    if cell == 'grows with length' and D.lr.std() > 0: z = 0.5 * D.lr / D.lr.std() + math.sqrt(0.75) * z
    if cell.startswith('effect'): e = float(cell.split()[1]); z = e * D.rx / D.rx.std() + math.sqrt(1 - e * e) * z
    y = np.ceil(np.exp(2 + 1.3 * z))
    if cell == NC[1]:
        thr = np.array([{'05-08': 40, '09-12': 15, '13-20': 6}.get(t['bin'], 3) for t in D.rows]); low = y < thr
        while low.any(): y[low] = np.ceil(np.exp(2 + 1.3 * r.standard_normal(int(low.sum())))); low = y < thr
    return y


def n06c_calibrate(a, log):
    T = entry_table(a); R = []; gate = {}
    for hap in sorted({t['hap'] for t in T}):
        for prop in K.N06C_PROPS:
            D = Design(T, hap, prop); bad = []
            for cell in NC + ('effect 0.1', 'effect 0.2', 'effect 0.3'):
                r = rng_of('n06c', hap, prop, cell); n = K.SIM_REPS; k = sum(D.p(abundance(D, cell, r), K.SIM_B, r)[1] <= K.ALPHA for _ in range(n)); lo = float(stats.beta.ppf(1 - K.SIM_LEVEL, k, n - k + 1)) if k else 0.0; isn = cell in NC; fl = isn and lo > K.ALPHA
                if fl: bad.append(cell)
                R.append(dict(haplotype=hap, property=prop, kind='null' if isn else 'power', cell=cell, entries=D.n, strata=D.strata, simulations=n, calls=k, rate=k / n, lower_bound_rule=round(lo, 4) if isn else '', clearly_above_alpha=int(fl) if isn else '', power_label='' if isn else 'power >= 0.8' if k / n >= 0.8 else 'insufficient power'))
            gate[f'{hap}|{prop}'] = dict(state='NOT_ELIGIBLE' if bad else 'ELIGIBLE', failing_null_cells=bad); log(hap, prop, D.n, 'entries', gate[f'{hap}|{prop}']['state'], [x['rate'] for x in R[-6:]])
    write_tsv(f'{a.out_dir}/N06c_calibration.tsv', R, list(R[0]))
    with open(f'{a.out_dir}/N06C_GATE.json', 'w', encoding='utf-8', newline='\n') as fh: json.dump(dict(contract=K.VERSION, **CG.provenance(a), gate=gate), fh, indent=1)
    return 0


def bh(p):
    p = np.asarray(p, float); o = np.argsort(p); q = np.minimum.accumulate((p[o] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]; out = np.empty(len(p)); out[o] = np.minimum(q, 1); return out


def n06c(a, log):
    T = entry_table(a); gate = json.load(open(f'{a.out_dir}/N06C_GATE.json', encoding='utf-8'))['gate']; R = []; lab = CG.label_of(a)
    pw = {(r['haplotype'], r['property']): r for r in read_tsv(f'{a.out_dir}/N06c_calibration.tsv') if r['cell'] == f'effect {K.N06C_EFFECT}'}
    for hap in sorted({t['hap'] for t in T}):
        for prop in K.N06C_PROPS:
            D = Design(T, hap, prop); g = gate[f'{hap}|{prop}']; y = np.array([t['copies'] for t in D.rows], float); r = rng_of('n06c-real', hap, prop)
            d = dict(annotation=lab, haplotype=hap, property=prop, state=g['state'], entries_above_chance=D.total, entries_small_strata=D.small, entries_no_variation=D.flat, entries_tested=D.n, strata=D.strata, power_at_effect=pw[(hap, prop)]['rate'], effect_for_power=K.N06C_EFFECT, power_label=pw[(hap, prop)]['power_label'])
            if g['state'] == 'ELIGIBLE':
                e, p = D.p(y, K.N06C_B, r); lo, hi = D.boot(y, K.N06C_BOOT, r); d.update(effect=round(e, 4), ci95_low=round(lo, 4), ci95_high=round(hi, 4), P=p, effect_loci_sensitivity=round(D.stat(np.array([t['loci'] for t in D.rows], float))[0], 4), effect_length_ok_sensitivity=round(D.stat(np.array([t['copies_length_ok'] for t in D.rows], float))[0], 4))
            R.append(d); log(hap, prop, d.get('effect'), d.get('P'))
    el = [d for d in R if 'P' in d]
    for d, q in zip(el, bh([d['P'] for d in el]) if el else []):
        d['q'] = round(float(q), 5); d['reading'] = 'association' if q <= K.ALPHA else 'no association detected' if d['power_label'] == 'power >= 0.8' else 'insufficient power'
    write_tsv(f'{a.out_dir}/N06c_properties.tsv', R, ['annotation', 'haplotype', 'property', 'state', 'entries_above_chance', 'entries_small_strata', 'entries_no_variation', 'entries_tested', 'strata', 'effect', 'ci95_low', 'ci95_high', 'P', 'q', 'reading', 'effect_loci_sensitivity', 'effect_length_ok_sensitivity', 'effect_for_power', 'power_at_effect', 'power_label']); LN = []
    for hap in sorted({t['hap'] for t in T}):
        for b in sorted({t['bin'] for t in T}):
            z = [t for t in T if t['hap'] == hap and t['bin'] == b]; v = [t['copies'] for t in z]
            if v: LN.append(dict(annotation=lab, haplotype=hap, length_class=b, entries=len(v), copies=sum(v), copies_length_ok=sum(t['copies_length_ok'] for t in z), fewest_copies=min(v), median_copies=float(np.median(v)), most_copies=max(v), state='CONFOUNDED: description only'))
    write_tsv(f'{a.out_dir}/N06c_length_confounded.tsv', LN, list(LN[0])); ok = len(read_tsv(f'{a.out_dir}/N06c_properties.tsv')) == len(R) and len(read_tsv(f'{a.out_dir}/N06c_length_confounded.tsv')) == len(LN)
    CK = [check_row('entries_close', 'all', len(R), sum(d['entries_above_chance'] != d['entries_small_strata'] + d['entries_no_variation'] + d['entries_tested'] for d in R), 'above chance = small strata + no variation + tested'), check_row('files_reopened_row_counts', 'all', 2, int(not ok), '')]
    write_tsv(f'{a.out_dir}/CHECKS_n06c.tsv', CK, CHECK_COLUMNS)
    for c in CK: print(c['check'], c['n_tested'], c['n_fail'], c['result'])
    return int(any(c['result'] == 'FAIL' for c in CK))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); ap.add_argument('cmd', choices=['n06b', 'n06c-calibrate', 'n06c']); ap.add_argument('--nseries', required=True); ap.add_argument('--out-dir', required=True)
    CG.add_args(ap); a = ap.parse_args(argv); CG.label_of(a); os.makedirs(a.out_dir, exist_ok=True); return {'n06b': n06b, 'n06c-calibrate': n06c_calibrate, 'n06c': n06c}[a.cmd](a, log_to(time.time()))


if __name__ == '__main__':
    sys.exit(main())
