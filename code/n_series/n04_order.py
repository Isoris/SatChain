"""n04_order.py (stage n04; 2026-12-18, lane WL139): N04-A block permutation and N04-max. Contracts: n04_n06_contract.py (fixed before any
real score). Two commands, in this order:
  calibrate   synthetic chains only. From the real data it reads block SHAPES, and for the cell cross_fitted the first-order neighbour counts
              inside the 50-bp blocks. Writes N04_calibration.tsv, N04_power.tsv and N04_GATE.json (ELIGIBLE / NOT_ELIGIBLE per test)
  run         eligibility of every chain (and locus), smallest attainable P; observed coverage; P values ONLY for a test that passed the gate
Saved per cell / per unit batch (code/checkpoint-like jsonl under --work), so a restart continues.
usage: python -B -P -X utf8 code/n_series/n04_order.py calibrate|run --inventory <n00_inventory> --out-dir <dir> --work <dir>"""
import argparse, collections, hashlib, json, os, sys, time
import numpy as np
from scipy import stats
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from n_series import block_order as BO, contract as CT, n04_n06_contract as K
from n_series.common import CHECK_COLUMNS, check_row, git_commit, input_manifest, log_to, read_tsv, write_tsv

VERSION = 'N04_v1 (2026-12-18)'
rng_of = lambda *key: np.random.default_rng(int(hashlib.md5('|'.join(map(str, (K.SEED,) + key)).encode()).hexdigest()[:8], 16))


def load_chains(inv):
    """chains in genome order with tokens = entry number + strand"""
    cid = collections.defaultdict(list)
    for r in read_tsv(f'{inv}/E_copies.tsv.gz'): cid[r['chain_id']].append((int(r['chain_pos']), r['strand'], r['entry_id']))
    out = []
    for c in read_tsv(f'{inv}/E_chains.tsv'):
        m = sorted(cid[c['chain_id']]); assert [x[2].rsplit('_', 1)[1] for x in m] == c['tokens_genome_order'].split(), c['chain_id']
        out.append(dict(id=c['chain_id'], hap=c['haplotype'], run=c['run_id'], chrom=c['chrom'], start=int(c['start0']), end=int(c['end']), tok=[x[2].rsplit('_', 1)[1] + x[1] for x in m], gaps=[int(x) for x in c['gaps_bp'].split(',') if x]))
    return out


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


def band_scores(X): return np.stack([BO.coverage(X, lo, hi, True) for lo, hi in K.BANDS], 1)
def standard(S, cal, n): return ((S - cal.mean(0)) / np.maximum(cal.std(0), 1 / n)).max(1)


def test_unit(blocks, key, B, want_max=True):
    """N04-A and N04-max statistics of one unit. The calibration permutations use another seed than the null permutations"""
    flat = np.array([[t for b in blocks for t in b]]); n = flat.shape[1]; Xc = BO.permute(blocks, K.B_CAL, rng_of('cal', key)); Xn = BO.permute(blocks, B, rng_of('null', key))
    r = dict(n=n, min_p=attainable(BO.coverage(Xc), B, BO.arrangements(blocks)))
    if r['min_p'] > K.ALPHA: return r                                   # not eligible: decided on the separate permutations, before the observed order is scored
    cov_n = BO.coverage(Xn); obs = float(BO.coverage(flat)[0]); r.update(obs=obs, cov_null=cov_n, p=p_upper(obs, cov_n))
    if want_max:
        cal = band_scores(Xc); r['max_null'] = standard(band_scores(Xn), cal, n); s = band_scores(flat); r['max_obs'] = float(standard(s, cal, n)[0]); r['p_search'] = p_upper(r['max_obs'], r['max_null'])
        r['band'] = int(np.argmax((s[0] - cal.mean(0)) / np.maximum(cal.std(0), 1 / n)))
    return r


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


def calibrate(a, log):
    ch = load_chains(a.inventory); models = fit_models(ch); shapes = []
    for c in ch:
        b = unit_blocks(c['tok'], c['gaps'], K.GAP_BP)
        if not structural(b): shapes.append(([len(x) for x in b], c['run'].split(':')[0], sorted(set(c['tok']))))
    log(len(shapes), 'real block shapes'); ck = f'{a.work}/n04_calibration.jsonl'; done = jsonl(ck); R = []; PW = []
    cells = [('null', c) for c in K.NULL_CELLS] + [('report', c) for c in K.REPORT_CELLS] + [('power', f'{m} blocks, {n} copies, loss {l}') for m in (2, 3, 4) for n in (3, 4, 6) for l in (0, 0.1, 0.25)]
    for kind, cell in cells:
        if cell not in done:
            ps = []; pm = []; tried = 0; want = a.reps if kind != 'power' else max(20, a.reps // 4); r = rng_of('sim', cell)
            while len(ps) < want and tried < (20 if kind != 'power' else 4) * want:
                tried += 1
                if kind == 'power': m, _, n, _, _, l = cell.replace(',', '').split(); b = planted(int(m), int(n), float(l), r)
                else: s, mk, lab = shapes[int(r.integers(len(shapes)))]; b = synth(cell, s, r, (models[mk], lab))
                if not b or structural(b): continue
                t = test_unit(b, f'{cell}|{tried}', K.SIM_B)
                if t['min_p'] <= K.ALPHA: ps.append(t['p']); pm.append(t['p_search'])
            done[cell] = dict(key=cell, ps=ps, pm=pm, tried=tried); add(ck, done[cell]); log(kind, cell, len(ps), 'eligible of', tried, 'calls', sum(x <= K.ALPHA for x in ps), sum(x <= K.ALPHA for x in pm))
        d = done[cell]; (PW if kind == 'power' else R).extend(rate_row(kind, cell, d['ps'], d['pm'], d['tried']))
    for r in PW: r['power_label'] = '' if r['rate'] == '' else 'power >= 0.8' if r['rate'] >= 0.8 else 'insufficient power'; r.pop('clearly_above_alpha'); r.pop('lower_bound_rule')
    write_tsv(f'{a.out_dir}/N04_calibration.tsv', R, CALC); write_tsv(f'{a.out_dir}/N04_power.tsv', PW, [c for c in CALC if c not in ('clearly_above_alpha', 'lower_bound_rule')] + ['power_label'])
    gate = {}
    for t in ('N04A_BLOCK_PERMUTATION', 'N04MAX_SEARCH_REPLAY'):
        bad = [r['cell'] for r in R if r['analysis_id'] == t and r['kind'] == 'null' and r['clearly_above_alpha']]; gate[t] = dict(state='NOT_ELIGIBLE' if bad else 'ELIGIBLE', failing_null_cells=bad)
    with open(f'{a.out_dir}/N04_GATE.json', 'w', encoding='utf-8', newline='\n') as fh: json.dump(dict(contract=K.VERSION, commit=git_commit(), reps=a.reps, gate=gate), fh, indent=1)
    log(json.dumps(gate)); return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); ap.add_argument('cmd', choices=['calibrate', 'run']); ap.add_argument('--inventory', required=True); ap.add_argument('--out-dir', required=True); ap.add_argument('--work', required=True)
    ap.add_argument('--reps', type=int, default=K.SIM_REPS); a = ap.parse_args(argv)
    for k in ('inventory', 'out_dir', 'work'): setattr(a, k, getattr(a, k).replace('\\', '/').rstrip('/'))
    os.makedirs(a.out_dir, exist_ok=True); os.makedirs(a.work, exist_ok=True); log = log_to(time.time())
    return calibrate(a, log) if a.cmd == 'calibrate' else run(a, log)


if __name__ == '__main__':
    sys.exit(main())
