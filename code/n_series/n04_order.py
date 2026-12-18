"""n04_order.py (stage n04; 2026-12-18, lane WL139): N04-A block permutation and N04-max. Contracts: n04_n06_contract.py (fixed before any
real score). Two commands, in this order:
  calibrate   synthetic chains only. From the real data it reads block SHAPES, and for the cell cross_fitted the first-order neighbour counts
              inside the 50-bp blocks. Writes N04_calibration.tsv, N04_power.tsv and N04_GATE.json (ELIGIBLE / NOT_ELIGIBLE per test)
  run         eligibility of every chain (and locus), smallest attainable P; observed coverage; P values ONLY for a test that passed the gate
Saved per cell and per unit (jsonl under --work), so a restart continues.
usage: python -B -P -X utf8 code/n_series/n04_order.py calibrate|run --inventory <n00_inventory> --out-dir <dir> --work <dir> [--copy-groups TSV --annotation-label TEXT]"""
import argparse, collections, hashlib, json, os, sys, time
import numpy as np
from scipy import stats
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from n_series import block_order as BO, copy_groups as CG, n04_n06_contract as K
from n_series.common import CHECK_COLUMNS, check_row, git_commit, log_to, read_tsv, write_tsv

VERSION = 'N04_v1 (2026-12-18)'
BATCH = 60
rng_of = lambda *key: np.random.default_rng(int(hashlib.md5('|'.join(map(str, (K.SEED,) + key)).encode()).hexdigest()[:8], 16))


def load_chains(a): return CG.chains(CG.load_copies(a.inventory, a.copy_groups))


def unit_blocks(tok, gaps, cut):
    code = {}; enc = [code.setdefault(t, len(code)) for t in tok]; return BO.blocks_of(enc, gaps, cut)


def structural(blocks):
    """reason a unit has no test, from the block multiset alone ('' = passes)"""
    n = sum(map(len, blocks))
    if n < K.MIN_COPIES: return f'fewer than {K.MIN_COPIES} copies'
    if n > K.MAX_TOKENS: return f'more than {K.MAX_TOKENS} copies'
    if len(blocks) < 2: return 'one block'
    if len(set(blocks)) < 2: return 'all blocks identical'
    return '' if BO.arrangements(blocks) >= K.MIN_ARRANGEMENTS - 1e-6 else f'fewer than {K.MIN_ARRANGEMENTS} distinct block orders'


def attainable(cov, B, arr):
    """smallest attainable P: share of the (separate) permutations at their maximum, not below the resolution of B or of the support"""
    return max((1 + B * float(np.mean(cov >= cov.max() - 1e-12))) / (B + 1) if np.ptp(cov) > 1e-12 else 1.0, 1 / arr)


def p_upper(obs, null): return (1 + int(np.sum(null >= obs - 1e-12))) / (len(null) + 1)


FB = tuple((lo, hi, True) for lo, hi in K.BANDS)
def standard(S, cal, n): return ((S - cal.mean(0)) / np.maximum(cal.std(0), 1 / n)).max(1)


def test_units(items, B, want_max=True):
    """items = [(blocks, key)] -> one dict per unit: N04-A and N04-max statistics. The calibration permutations use another seed than the null
    permutations. Eligibility (smallest attainable P) is decided on the calibration permutations, before the observed order is scored"""
    Xc = [BO.permute(b, K.B_CAL, rng_of('cal', k)) for b, k in items]; R = [dict(n=X.shape[1], min_p=attainable(c[:, 0], B, BO.arrangements(b))) for X, c, (b, _) in zip(Xc, BO.coverage_many(Xc), items)]
    e = [i for i, r in enumerate(R) if r['min_p'] <= K.ALPHA]
    if not e: return R
    flat = {i: np.array([[t for b in items[i][0] for t in b]]) for i in e}; Xn = {i: BO.permute(items[i][0], B, rng_of('null', items[i][1])) for i in e}
    for i, c in zip(e, BO.coverage_many([np.vstack([flat[i], Xn[i]]) for i in e])): R[i].update(obs=float(c[0, 0]), cov_null=c[1:, 0], p=p_upper(float(c[0, 0]), c[1:, 0]))
    if want_max:
        for i, S in zip(e, BO.coverage_many([np.vstack([flat[i], Xc[i], Xn[i]]) for i in e], FB)):
            n = R[i]['n']; cal = S[1:1 + K.B_CAL]; nl = standard(S[1 + K.B_CAL:], cal, n); o = float(standard(S[:1], cal, n)[0]); R[i].update(max_null=nl, max_obs=o, p_search=p_upper(o, nl), band=int(np.argmax((S[0] - cal.mean(0)) / np.maximum(cal.std(0), 1 / n))))
    return R


def test_unit(blocks, key, B, want_max=True): return test_units([(blocks, key)], B, want_max=want_max)[0]


# ------------------------------------------------------------------ synthetic chains
def walk(n, r, mode, strength, k, succ, state):
    """n tokens of an order-1 chain over k labels; state = last token or None"""
    out = []
    for _ in range(n):
        if state is not None and r.random() < strength: state = state if mode == 'persist' else int(succ[state])
        else: state = int(r.integers(k))
        out.append(state)
    return out


def fitted_chain(sizes, r, model, labels):
    out = []; st = None
    for n in sizes:
        b = []
        for _ in range(n):
            w = np.array([model['freq'].get(x, 0) for x in labels], float); w /= w.sum()
            if st is not None:
                t = np.array([model['tr'].get((st, x), 0) for x in labels], float); w = (t + w) / (t.sum() + 1)        # one pseudocount spread by frequency
            st = labels[r.choice(len(labels), p=w)]; b.append(st)
        out.append(b)
    return out


def synth(cell, sizes, r, fitted=None):
    """one synthetic chain (list of blocks, integer labels) of a calibration cell"""
    k = int(r.choice([3, 5, 8])); succ = np.roll(np.arange(k), -1)
    if cell == 'iid': b = [list(map(int, r.integers(k, size=n))) for n in sizes]
    elif cell == 'block_pool':
        pool = [list(map(int, r.integers(k, size=int(r.choice(sizes))))) for _ in range(int(r.integers(2, 5)))]; b = [pool[int(r.integers(len(pool)))] for _ in sizes]
    elif cell.startswith('local_block_amplification'):
        c = float(cell.rsplit('_', 1)[1]); b = []
        for n in sizes: b.append(list(b[-1]) if b and r.random() < c else list(map(int, r.integers(k, size=n))))
    elif cell == 'cross_fitted':
        m, labels = fitted; b = fitted_chain(sizes, r, m, labels); code = {}; b = [[code.setdefault(t, len(code)) for t in x] for x in b]
    else:
        scope, mode, q = cell.split('_'); b = []; st = None
        for n in sizes: w = walk(n, r, mode, float(q), k, succ, st if scope == 'cross' else None); st = w[-1]; b.append(w)
    return [tuple(x) for x in b]


def planted(m, copies, loss, r):
    """a module of m distinct blocks (1-3 tokens of 6 labels) repeated in order, blocks lost at random"""
    mod = []
    while len(mod) < m:
        x = tuple(map(int, r.integers(6, size=int(r.integers(1, 4)))))
        if x not in mod: mod.append(x)
    return [b for _ in range(copies) for b in mod if r.random() >= loss]


def fit_models(chains):
    """first-order neighbour counts inside the 50-bp blocks, per haplotype x host motif"""
    M = collections.defaultdict(lambda: dict(freq=collections.Counter(), tr=collections.Counter()))
    for c in chains:
        m = M[c['run'].split(':')[0]]; m['freq'].update(c['tok'])
        for a, b, g in zip(c['tok'], c['tok'][1:], c['gaps']): m['tr'][(a, b)] += g <= K.GAP_BP
    return M


def rate_row(kind, cell, ps, pm, tried):
    lo = lambda k, n, a: float(stats.beta.ppf(a, k, n - k + 1)) if k else 0.0; hi = lambda k, n, a: float(stats.beta.ppf(1 - a, k + 1, n - k)) if k < n else 1.0; out = []
    for t, p in (('N04A_BLOCK_PERMUTATION', ps), ('N04MAX_SEARCH_REPLAY', pm)):
        n = len(p); k = sum(x <= K.ALPHA for x in p); L = lo(k, n, 1 - K.SIM_LEVEL)
        out.append(dict(analysis_id=t, kind=kind, cell=cell, chains_simulated=tried, chains_eligible=n, calls=k, rate=round(k / n, 4) if n else '', ci95_low=round(lo(k, n, .025), 4) if n else '', ci95_high=round(hi(k, n, .025), 4) if n else '', lower_bound_rule=round(L, 4), clearly_above_alpha=int(L > K.ALPHA)))
    return out
CALC = ['analysis_id', 'kind', 'cell', 'chains_simulated', 'chains_eligible', 'calls', 'rate', 'ci95_low', 'ci95_high', 'lower_bound_rule', 'clearly_above_alpha']


def jsonl(path):
    return {r['key']: r for r in (json.loads(l) for l in open(path, encoding='utf-8') if l.strip())} if os.path.exists(path) else {}
def add(path, r):
    with open(path, 'a', encoding='utf-8', newline='\n') as fh: fh.write(json.dumps(r) + '\n')


def gate_of(R):
    g = {}
    for t in ('N04A_BLOCK_PERMUTATION', 'N04MAX_SEARCH_REPLAY'):
        bad = [r['cell'] for r in R if r['analysis_id'] == t and r['kind'] == 'null' and r['clearly_above_alpha']]; g[t] = dict(state='NOT_ELIGIBLE' if bad else 'ELIGIBLE', failing_null_cells=bad)
    return g


def calibrate(a, log):
    ch = load_chains(a); models = fit_models(ch); shapes = []
    for c in ch:
        b = unit_blocks(c['tok'], c['gaps'], K.GAP_BP)
        if not structural(b): shapes.append(([len(x) for x in b], c['run'].split(':')[0], sorted(set(c['tok']))))
    log(len(shapes), 'real block shapes'); ck = f'{a.work}/n04_calibration.jsonl'; done = jsonl(ck); R = []; PW = []
    cells = [('null', c) for c in K.NULL_CELLS] + [('report', c) for c in K.REPORT_CELLS] + [('power', f'{m} blocks, {n} copies, loss {l}') for m in (2, 3, 4) for n in (3, 4, 6) for l in (0, 0.1, 0.25)]
    skipped = []
    for kind, cell in cells:
        if cell not in done and kind != 'null' and all(v['failing_null_cells'] for v in gate_of(R).values()): skipped.append(cell); continue      # both tests are NOT ELIGIBLE already: power has no use
        if cell not in done:
            ps = []; pm = []; tried = 0; want = a.reps if kind != 'power' else max(20, a.reps // 4); r = rng_of('sim', cell); cap = (20 if kind != 'power' else 4) * want
            while len(ps) < want and tried < cap:                            # batches give the numbers of a one-by-one loop: each chain has its own seed, and the batch is read in order until `want`
                batch = []; t0 = tried
                while len(batch) < BATCH and t0 < cap:
                    t0 += 1
                    if kind == 'power': m, _, n, _, _, l = cell.replace(',', '').split(); b = planted(int(m), int(n), float(l), r)
                    else: sz, mk, lab = shapes[int(r.integers(len(shapes)))]; b = synth(cell, sz, r, (models[mk], lab))
                    if b and not structural(b): batch.append((b, f'{cell}|{t0}', t0))
                last = t0
                for (_, _, at), t in zip(batch, test_units([x[:2] for x in batch], K.SIM_B)):
                    if t['min_p'] <= K.ALPHA:
                        ps.append(t['p']); pm.append(t['p_search'])
                        if len(ps) == want: last = at; break
                tried = last
            done[cell] = dict(key=cell, ps=ps, pm=pm, tried=tried); add(ck, done[cell]); log(kind, cell, len(ps), 'eligible of', tried, 'calls', sum(x <= K.ALPHA for x in ps), sum(x <= K.ALPHA for x in pm))
        d = done[cell]; (PW if kind == 'power' else R).extend(rate_row(kind, cell, d['ps'], d['pm'], d['tried']))
    for r in PW: r['power_label'] = '' if r['rate'] == '' else 'power >= 0.8' if r['rate'] >= 0.8 else 'insufficient power'; r.pop('clearly_above_alpha'); r.pop('lower_bound_rule')
    write_tsv(f'{a.out_dir}/N04_calibration.tsv', R, CALC); write_tsv(f'{a.out_dir}/N04_power.tsv', PW, [c for c in CALC if c not in ('clearly_above_alpha', 'lower_bound_rule')] + ['power_label'])
    gate = gate_of(R)
    with open(f'{a.out_dir}/N04_GATE.json', 'w', encoding='utf-8', newline='\n') as fh: json.dump(dict(contract=K.VERSION, commit=git_commit(), reps=a.reps, **CG.provenance(a), cells_not_computed=skipped, reason_not_computed='both tests had failed a null cell, so the gate was decided' if skipped else '', gate=gate), fh, indent=1)
    log(len(skipped), 'report and power cells not computed'); log(json.dumps(gate)); return 0


def bh(p):
    p = np.asarray(p, float); o = np.argsort(p); q = np.minimum.accumulate((p[o] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]; out = np.empty(len(p)); out[o] = np.minimum(q, 1); return out


def units_of(ch, level):
    """chain units, or locus units = the chains of a scan region in genome order, a chain end being always a block end (gap = None)"""
    if level == 'chain': return [dict(id=c['id'], hap=c['hap'], chrom=c['chrom'], start=c['start'], end=c['end'], tok=c['tok'], gaps=c['gaps'], locus=c['locus']) for c in ch]
    by = collections.defaultdict(list)
    for c in ch: by[c['locus']].append(c)
    out = []
    for l, v in by.items():
        v.sort(key=lambda c: (c['start'], c['id'])); tok = []; gaps = []
        for c in v: gaps += ([10 ** 9] if tok else []) + c['gaps']; tok += c['tok']
        out.append(dict(id=l, hap=v[0]['hap'], chrom=v[0]['chrom'], start=v[0]['start'], end=max(c['end'] for c in v), tok=tok, gaps=gaps, locus=l))
    return out


DESIGNS = [('chain', K.GAP_BP, 'primary')] + [('chain', g, 'sensitivity') for g in K.GAP_SENS] + [('locus', K.GAP_BP, 'sensitivity')]
UC = ['annotation', 'unit_level', 'gap_bp', 'role', 'unit_id', 'haplotype', 'locus_id', 'chrom', 'start0', 'end', 'copies', 'blocks', 'distinct_blocks', 'distinct_orders', 'eligibility', 'smallest_attainable_P', 'coverage_observed', 'coverage_null_mean', 'P', 'q', 'max_band_tokens', 'max_statistic', 'P_search_unit', 'P_family_wise']


def run(a, log):
    gate = {k: v['state'] == 'ELIGIBLE' for k, v in json.load(open(f'{a.out_dir}/N04_GATE.json', encoding='utf-8'))['gate'].items()}; gA, gM = gate['N04A_BLOCK_PERMUTATION'], gate['N04MAX_SEARCH_REPLAY']; log('gate', gate)
    ch = load_chains(a); R = []; SM = []; lab = CG.label_of(a)
    for level, cut, role in DESIGNS:
        ck = f'{a.work}/n04_run_{level}_{cut}_{int(gA)}{int(gM)}.jsonl'; done = jsonl(ck); U = units_of(ch, level); NM = collections.defaultdict(list); rows = []
        todo = []
        for u in U:
            u['blocks'] = unit_blocks(u['tok'], u['gaps'], cut); u['why'] = structural(u['blocks']); u['key'] = f'{level}|{cut}|{u["id"]}'
            if not u['why'] and u['key'] not in done: todo.append((u['blocks'], u['key']))
        for k in range(0, len(todo), BATCH):
            part = todo[k:k + BATCH]
            if gA or gM: T = test_units(part, K.B, want_max=gM)
            else:
                C = BO.coverage_many([BO.permute(b, K.B_CAL, rng_of('cal', q)) for b, q in part]); T = [dict(min_p=attainable(c[:, 0], K.B, BO.arrangements(b))) for c, (b, _) in zip(C, part)]; e = [i for i, t in enumerate(T) if t['min_p'] <= K.ALPHA]
                for i, c in zip(e, BO.coverage_many([np.array([[t for z in part[i][0] for t in z]]) for i in e])): T[i]['obs'] = float(c[0, 0])
            for (_, key), t in zip(part, T):
                x = dict(key=key, min_p=t['min_p'])
                if 'obs' in t: x['obs'] = t['obs']
                if gA and 'p' in t: x.update(p=t['p'], null_mean=float(t['cov_null'].mean()))
                if gM and 'p_search' in t: x.update(max_obs=t['max_obs'], band=t['band'], p_search=t['p_search'], max_null=[round(float(v), 6) for v in t['max_null']])
                done[key] = x; add(ck, x)
        for u in U:
            b, why, key = u['blocks'], u['why'], u['key']
            d = dict(annotation=lab, unit_level=level, gap_bp=cut, role=role, unit_id=u['id'], haplotype=u['hap'], locus_id=u['locus'], chrom=u['chrom'], start0=u['start'], end=u['end'], copies=len(u['tok']), blocks=len(b), distinct_blocks=len(set(b)), distinct_orders=f'{BO.arrangements(b):.4g}', eligibility=why)
            if not why:
                x = done[key]; d.update(smallest_attainable_P=round(x['min_p'], 5), eligibility='ELIGIBLE' if x['min_p'] <= K.ALPHA else f'smallest attainable P above {K.ALPHA}')
                if 'obs' in x: d['coverage_observed'] = round(x['obs'], 4)
                if 'p' in x: d.update(P=x['p'], coverage_null_mean=round(x['null_mean'], 4))
                if 'p_search' in x: d.update(max_statistic=round(x['max_obs'], 4), P_search_unit=x['p_search'], max_band_tokens='-'.join(map(str, K.BANDS[x['band']]))); NM[u['hap']].append((d, x))
            rows.append(d)
        t = [d for d in rows if 'P' in d]
        for d, q in zip(t, bh([d['P'] for d in t]) if t else []): d['q'] = round(float(q), 5)
        for hap, v in NM.items():
            M = np.max([x['max_null'] for _, x in v], 0)
            for d, x in v: d['P_family_wise'] = p_upper(round(x['max_obs'], 6), M)
        for hap in sorted({u['hap'] for u in U}) + ['all']:
            v = [d for d in rows if hap in ('all', d['haplotype'])]; e = [d for d in v if d['eligibility'] == 'ELIGIBLE']; c = [d['coverage_observed'] for d in e]; why = collections.Counter(d['eligibility'] for d in v if d['eligibility'] != 'ELIGIBLE')
            SM.append(dict(annotation=lab, unit_level=level, gap_bp=cut, role=role, haplotype=hap, units=len(v), loci=len({d['locus_id'] for d in v}), eligible_units=len(e), eligible_loci=len({d['locus_id'] for d in e}), copies_in_eligible_units=sum(d['copies'] for d in e), smallest_attainable_P=min([d['smallest_attainable_P'] for d in e], default=''), median_attainable_P=round(float(np.median([d['smallest_attainable_P'] for d in e])), 5) if e else '',
                           coverage_median=round(float(np.median(c)), 4) if c else '', coverage_q25=round(float(np.quantile(c, .25)), 4) if c else '', coverage_q75=round(float(np.quantile(c, .75)), 4) if c else '', units_tested=sum('P' in d for d in e), units_q_0_05=sum(d.get('q', 1) <= K.ALPHA for d in e) if gA else '', units_family_wise_0_05=sum(d.get('P_family_wise', 1) <= K.ALPHA for d in e) if gM else '', smallest_family_wise_P=min([d['P_family_wise'] for d in e if 'P_family_wise' in d], default=''), not_eligible='; '.join(f'{k}: {n}' for k, n in why.most_common())))
        R += rows; log(level, cut, role, 'eligible', sum(d['eligibility'] == 'ELIGIBLE' for d in rows), 'of', len(rows))
    write_tsv(f'{a.out_dir}/N04_units.tsv.gz', R, UC, gz=True); write_tsv(f'{a.out_dir}/N04_eligibility_summary.tsv', SM, list(SM[0])); n_ch = len(ch)
    CK = [check_row('every_chain_once_per_chain_design', 'all', 3 * n_ch, sum(abs(sum(d['unit_level'] == 'chain' and d['gap_bp'] == g for d in R) - n_ch) for g in (K.GAP_BP,) + K.GAP_SENS), ''), check_row('copies_close', 'all', len(DESIGNS), sum(sum(d['copies'] for d in R if (d['unit_level'], d['gap_bp']) == (l, g)) != sum(len(c['tok']) for c in ch) for l, g, _ in DESIGNS), 'copies of all units = inventory copies'),
          check_row('no_P_without_gate', 'all', len(R), sum(('P' in d and not gA) or ('P_search_unit' in d and not gM) for d in R), 'a test that failed calibration has no P value'), check_row('P_not_below_attainable_floor', 'all', len(R), sum(d.get('P', 1) < 1 / (K.B + 1) - 1e-12 for d in R), ''),
          check_row('files_reopened_row_counts', 'all', 2, int(len(read_tsv(f'{a.out_dir}/N04_units.tsv.gz')) != len(R)) + int(len(read_tsv(f'{a.out_dir}/N04_eligibility_summary.tsv')) != len(SM)), '')]
    write_tsv(f'{a.out_dir}/CHECKS.tsv', CK, CHECK_COLUMNS)
    for c in CK: print(c['check'], c['n_tested'], c['n_fail'], c['result'])
    return int(any(c['result'] == 'FAIL' for c in CK))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); ap.add_argument('cmd', choices=['calibrate', 'run']); ap.add_argument('--inventory', required=True); ap.add_argument('--out-dir', required=True); ap.add_argument('--work', required=True)
    ap.add_argument('--reps', type=int, default=K.SIM_REPS); CG.add_args(ap); a = ap.parse_args(argv); CG.label_of(a)
    for k in ('inventory', 'out_dir', 'work'): setattr(a, k, getattr(a, k).replace('\\', '/').rstrip('/'))
    os.makedirs(a.out_dir, exist_ok=True); os.makedirs(a.work, exist_ok=True); log = log_to(time.time())
    return calibrate(a, log) if a.cmd == 'calibrate' else run(a, log)


if __name__ == '__main__':
    sys.exit(main())
