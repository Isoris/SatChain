"""c4_calibrate.py (2026-11-21, compounds_v4 step 4): calibration of the joint order test and the joint variant-position test on
COMPLETE negative-control runs, and power on POS- synthetic modules.
NEG- run (per genome, per motif with >= 3 interruptions, NREP replicates): every short interruption of the v4 run keeps its block,
position, flank strand and module (junction) index; its bases are shuffled in place (composition kept). The whole v4 pipeline then runs
unchanged on it: clustering with 2-copy clusters (v4 reference rule, nested merge), candidate rule (clusters with >= 2 copies in the
block), anchor selection on every shuffle, sequential Monte-Carlo P (h 20, max 10,000), joint variant-position test on the most common
candidate (fingerprint window = 15 bp of real flank + the shuffled interruption + 15 bp of real flank, in the motif reading; modules =
junction modules or the anchor cut), BH over each replicate's tests.
Calibration (per genome and test): false-positive rate FPR(a) = share of NEG- tests with P < a, a in {0.02, 0.05, 0.10};
inflation c = max(1, max_a FPR(a) / a); calibrated P = min(1, c x P); calibrated q = BH of the calibrated P over the real v4 tests of
the genome. Reported: FPR at nominal P < 0.05, at the real-data BH cut (largest raw P with q < 0.05), and at the calibrated cut, for
order, variant and the combined rule (order AND variant).
POS- synthetic modules (sequence level, same pipeline, (AC)n): a module of 8 elements (random 12-24 bp, one of them used 3 times),
each slot mutated 8 % once (slot-specific variants), copied 3 / 4 / 6 times with 25 % element losses, 30 % copy-number changes,
tract length changes (50 % of tracts +- 1-5 units) and 2 % new substitutions per copy; NPOS replicates per scenario; power = share
passing order / variant / both at the calibrated cut.
Outputs extras/compounds_v4/calibration/{neg_tests,calibration,pos_tests,power,real_calibrated}.tsv.
usage: c4_calibrate.py [Gar|Mac|both|pos] [--fresh]   (default both; 'pos' = POS- only; NREP from env C4_NREP, default 4; parallel replicate runs:
env C4_SEED (base seed) and C4_TAG (suffix of neg_tests_<G><TAG>.tsv); c4_calib_summary.py pools neg_tests_<G>*.tsv)

v5.0 checkpoint (2026-11-27, author rule "long steps save progressively and resume"; code/checkpoint.py):
 UNIT = genome x motif x replicate (NEG-) and module copies x replicate (POS-). Every finished unit is written at once to
 calibration/_checkpoint/neg_<G><TAG>.jsonl (pos.jsonl); a restart skips the saved units; the final table is assembled in the order
 of the work (motifs by decreasing interruptions, replicate 0..NREP-1), so a resumed run writes the same bytes as an uninterrupted one.
 Params of the checkpoint = md5 of this script, c4_common.py, checkpoint.py and the scanner (e_compound_scan.py), md5 of the input tables
 (interruptions, module boundaries), size/date of the FASTA, NREP, C4_SEED, PYTHONHASHSEED (set ties of the candidate sets follow the hash
 seed; the driver sets 0). Other params: the checkpoint is moved aside and the work starts again. --fresh (or SATCHAIN_FRESH=1) = start again.
 RANDOM DRAWS (THIS CHANGED NUMBERS against the 2026-11-21 code): the generator is reseeded for every unit from its own key,
 seed = checkpoint.seed_of('<G>|<motif>|<rep>', C4_SEED) (POS-: 'pos|<copies>|<rep>'); before, one stream ran through all motifs and
 replicates of a genome, so replicate r of a motif drew what the motifs before it had left. The NEG- shuffles and the Monte-Carlo draws
 are therefore other draws from the same distributions: the expected NEG- rates and calibrated cuts are unchanged, single values move by
 sampling noise. Needed for a resume that does not depend on the order of work (and for C4_WORKERS = 2).
 C4_WORKERS (1 or 2, default 1): units run in that many processes; only the parent writes; results do not depend on it.

v5.0 closure (2026-11-29, decision EW6: deterministic per-unit draws ACCEPTED; provenance and tests added):
 - every row of neg_tests_<G><TAG>.tsv and pos_tests.tsv carries seed_key, seed_value and seed_algo (SEED_ALGO): the semantic key of its
   unit ('<G>|<motif>|<replicate>', 'pos|<copies>|<replicate>'), the 32-bit seed derived from it and the versioned rule that derives it;
 - a provenance file beside each table (<table>.provenance.json): base seed, generator, replicates, PYTHONHASHSEED, md5 of the code and of
   the input tables, the draw schedule of the scanner (DRAWS_MODE). c4_calib_summary.py pools a neg_tests file only when its provenance
   matches the current inputs and code and its base seed differs from the files already pooled (the same key is never counted twice);
 - C4_STOP_AFTER=N (test hook): the process stops hard after N saved units, as a killed run; tests/test_e_calibration.py compares 1 worker
   against 2 workers and an interrupted-then-resumed run against an uninterrupted one, byte for byte."""
import os as _os5, sys as _sys5; _sys5.path.insert(0, _os5.path.dirname(_os5.path.abspath(__file__))); import sc5   # v5.0: genomes and paths from config
import sys, os, collections, random, time, math
import numpy as np, edlib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import c4_common as C
import checkpoint as CK
ARGS = [a for a in sys.argv[1:] if not a.startswith('--')]; FRESH = '--fresh' in sys.argv or None
MODE = ARGS[0] if ARGS else 'both'
S = C.scanner(); rng = S['rng']; t0 = time.time(); TAG = os.environ.get('C4_TAG', '')   # parallel replicates: own seed + file tag
BASE = int(os.environ.get('C4_SEED', 20261121))                                       # v5.0 checkpoint: base of the per-unit seeds
OUT = f'{C.C4}/calibration'; os.makedirs(OUT, exist_ok=True)
NREP = int(os.environ.get('C4_NREP', 4)); NPOS = 20; ALPHAS = (0.02, 0.05, 0.10)
WORKERS = max(1, min(2, int(os.environ.get('C4_WORKERS', 1) or 1)))                   # machine rule: at most 2 worker processes
HERE = os.path.dirname(os.path.abspath(__file__))
SEED_ALGO = 'md5(f"{base}|{key}")[:8] as int (checkpoint.seed_of) v1; generator random.Random (MT19937), reseeded per unit'      # EW6: the key rule, versioned
_STOP = [0, int(os.environ.get('C4_STOP_AFTER', '0') or 0)]


def _saved():
    """test hook (C4_STOP_AFTER): a hard stop after N saved units, as a killed process"""
    _STOP[0] += 1
    if _STOP[1] and _STOP[0] >= _STOP[1]: print(f'!! c4_calibrate: stopped after {_STOP[0]} saved units (C4_STOP_AFTER)', flush=True); os._exit(9)


def write_provenance(path, G, rows, cp):
    """EW6: what a reader (and c4_calib_summary.py) needs to trust a calibration table: seeds, generator, schedule, code and inputs"""
    import json
    d = dict(table=os.path.basename(path), genome=G or 'all (POS- planted modules)', rows=len(rows), base_seed=BASE, seed_algo=SEED_ALGO, replicates=NREP if G else NPOS, tag=TAG if G else '',
             units=len(cp), hashseed=os.environ.get('PYTHONHASHSEED', ''), draws_mode=S.get('DRAWS_MODE', ''), n_cap=S.get('N_CAP', ''), workers_of_this_call=WORKERS, **{k: v for k, v in _params(G).items() if k in ('code', 'inputs', 'fasta')})
    with open(path + '.provenance.json', 'w', encoding='utf-8', newline='\n') as fh: fh.write(json.dumps(d, sort_keys=True, indent=1) + '\n')


def fingerprints(idx, ref, ints, motif, win):
    R = (motif * 6)[:6] + ref + (motif * 6)[:6]; fp = {}
    for i in idx:
        w = win(i); cols = S['columns'](R, w); fp[i] = tuple((c, cols[c]) for c in range(min(len(R), len(cols))) if cols[c] != R[c])
    return fp


def pipeline(ints, motif, win, jpos_of):
    """v4 candidate rule + joint order test + joint variant-position test on interruptions 'ints' (dicts bid, start0, seq, mod).
    win(i) = fingerprint window of interruption i. Returns list of dicts per tested block."""
    fams = S['cluster']([r['seq'] for r in ints], 2); lab = {i: f'S{k}' for k, f in enumerate(fams) for i in f[1]}; ref = {f'S{k}': f[0] for k, f in enumerate(fams)}
    per = collections.defaultdict(list)
    for i, r in enumerate(ints):
        if i in lab: per[r['bid']].append(i)
    out = []
    for bid, v in per.items():
        jt = S['joint_test'](sorted(v, key=lambda i: ints[i]['start0']), lab)
        if not jt: continue
        jtop = collections.Counter({c: jt['cands'][c] for c in jt['cset']}).most_common(1)[0][0]
        mem = [i for i in jt['mem'] if lab[i] == jtop]; fp = fingerprints(mem, ref[jtop], ints, motif, win)
        nv, obs, vmed, Pv, srcv = S['variant_order'](jt['mem'], lab, jtop, jt['tok'], jt['aidx'], jpos_of(bid), ints, fp)
        pi_ = S['P_INFO'] if obs else {}      # round F1d: how the variant P was read and its empirical P (variant_order leaves P_INFO empty when there is no test)
        out.append(dict(Pe=jt.get('P_emp', ''), Ph=jt.get('P_how', ''), Pve=pi_.get('emp', ''), Pvh=pi_.get('how', ''), bid=bid, P=jt['P'], Pv=Pv if obs else float('nan'), tokens=len(jt['x']), cands=len(jt['cset']), modules=jt['modules'], src=srcv))
    return out


# ---- NEG- unit: one motif x one replicate (runs in the parent or in a worker) ----
_FA = {}; _FLANK = {}


def _flank(G, r):
    """real flank window (interruption +- 15 bp, motif reading); cached per process; depends only on the coordinates"""
    k = (G, r['chrom'], r['start0'], r['end'], r['strand'])
    if k not in _FLANK:
        if G not in _FA: _FA[G] = C.io.Fasta(C.FASTA.format(G=G))
        w = _FA[G].get(r['chrom'], r['start0'] - 15, r['end'] + 15).upper(); _FLANK[k] = C.sq.rc(w) if r['strand'] == '-' else w
    return _FLANK[k]


def neg_unit(task):
    G, motif, rep, ints, jbm = task; key = f'{G}|{motif}|{rep}'; t1 = time.time()
    rng.seed(CK.seed_of(key, BASE))                                                   # v5.0 checkpoint: the unit's own stream
    sh = [dict(r, seq=''.join(rng.sample(r['seq'], len(r['seq'])))) for r in ints]
    def win(i):
        w = _flank(G, sh[i]); return w[:15] + sh[i]['seq'] + w[len(w) - 15:]
    res = pipeline(sh, motif, win, lambda bid: jbm.get(bid, []))
    qo = S['bh']([x['P'] for x in res]); qv = S['bh']([x['Pv'] for x in res]); rows = []
    for x, a, b in zip(res, qo, qv): rows.append((G, motif, rep, x['bid'], x['tokens'], x['cands'], x['modules'], x['src'], round(x['P'], 5), round(x['Pv'], 5) if x['Pv'] == x['Pv'] else '', round(a, 4), round(b, 4) if b == b else '',
                                                  key, CK.seed_of(key, BASE), SEED_ALGO, x['Pe'], x['Ph'], x['Pve'], x['Pvh']))
    return key, rows, f'{G} {motif} rep {rep} {len(res)} NEG- tests {sum(1 for x in res if x["P"] < 0.05)} P<0.05 (unit {time.time() - t1:.0f}s)'


def _params(G=None):
    p = dict(step='c4_calibrate', nrep=NREP, npos=NPOS, seed=BASE, hashseed=os.environ.get('PYTHONHASHSEED', ''), draws=S.get('DRAWS_MODE', ''), seed_algo=SEED_ALGO,
             code={f: CK.md5_of(os.path.join(HERE, f)) for f in ('c4_calibrate.py', 'c4_common.py', 'checkpoint.py', 'e_compound_scan.py', 'mc_tail.py')})
    if G:
        p['genome'] = G; p['fasta'] = CK.stat_of(C.FASTA.format(G=G))
        p['inputs'] = {n: CK.md5_of(f'{C.src(G)}/{G}_{n}.tsv') if os.path.exists(f'{C.src(G)}/{G}_{n}.tsv') else 'absent' for n in ('interruptions', 'module_boundaries')}
    return p


def _run_units(cp, tasks, fn):
    """run the pending units (in WORKERS processes) and save each one as it finishes; only this (parent) process writes"""
    tasks = [t for t in tasks if not cp.done(t[0])]
    if not tasks: return
    if WORKERS > 1 and len(tasks) > 1:
        import multiprocessing as mp
        with mp.get_context('spawn').Pool(WORKERS) as pool:
            for key, rows, msg in pool.imap_unordered(fn, [t[1] for t in tasks]):
                cp.save(key, rows); print(msg, f'{time.time() - t0:.0f}s', flush=True); _saved()
    else:
        for _, t in tasks:
            key, rows, msg = fn(t); cp.save(key, rows); print(msg, f'{time.time() - t0:.0f}s', flush=True); _saved()


def neg_runs(G):
    T = C.load(G); jb = collections.defaultdict(list)
    for r in T['module_boundaries']: jb[(r['motif'], r['block'])].append(int(r['start0']))
    bym = collections.defaultdict(list)
    for r in T['interruptions']: bym[r['motif']].append(dict(bid=r['block'], chrom=r['chrom'], start0=int(r['start0']), end=int(r['end']), strand=r['flank_strand'], seq=r['sequence_motif_reading'], mod=int(r['module_in_block'])))
    del T
    order = [(m, v) for m, v in sorted(bym.items(), key=lambda kv: -len(kv[1])) if len(v) >= 3]
    cp = CK.Checkpoint(OUT, f'neg_{G}{TAG}', _params(G), fresh=FRESH)
    jbm = lambda m: {b: v for (mm, b), v in jb.items() if mm == m}
    tasks = [(f'{G}|{m}|{rep}', (G, m, rep, v, jbm(m))) for m, v in order for rep in range(NREP)]
    _run_units(cp, tasks, neg_unit)
    rows = [tuple(r) for m, v in order for rep in range(NREP) for r in cp.get(f'{G}|{m}|{rep}')]   # the order of the work, not of the keys
    return rows, cp


# ---- POS- synthetic modules ----
def rand_seq(n): return ''.join(rng.choice('ACGT') for _ in range(n))


def pos_array(ncopy, motif='AC'):
    els = [rand_seq(rng.randint(12, 24)) for _ in range(7)]; slots = [0, 1, 2, 0, 3, 4, 0, 5, 6]          # element 0 used 3 times
    anc = [S['mutate'](els[e], 0.08) for e in slots]; tr = [rng.randint(8, 25) for _ in slots]
    s = rand_seq(500) + motif * 20
    for c in range(ncopy):
        for k, e in enumerate(slots):
            if rng.random() < 0.25: continue
            n = 2 if rng.random() < 0.30 else 1
            for _ in range(n):
                t = tr[k] + (rng.choice([-5, -4, -3, -2, -1, 1, 2, 3, 4, 5]) if rng.random() < 0.5 else 0)
                s += S['mutate'](anc[k], 0.02) + motif * max(7, t)
    return s + rand_seq(500)


def pos_unit(task):
    ncopy, rep = task; key = f'pos|{ncopy}|{rep}'
    rng.seed(CK.seed_of(key, BASE))                                                   # v5.0 checkpoint: the unit's own stream
    p, rots, rrots, mt = C.motif_sets('AC'); POINT = max(4, p + 1)
    s = pos_array(ncopy); tr, cand, jx, bl = S['run_breaks'](s, p, rots, rrots, mt)
    ints = []
    for b, (blk, bnd) in enumerate(bl):
        for x, y in zip(blk, blk[1:]):
            g0, g1 = x[1], y[0]; n = g1 - g0
            if n <= POINT or n > S['LONG']: continue
            strand = '+' if x[2] + y[2] > 0 else '-' if x[2] + y[2] < 0 else 'mixed'; q = s[g0:g1]
            ints.append(dict(bid=b, start0=g0, end=g1, strand=strand, seq=C.sq.rc(q) if strand == '-' else q, mod=0))
    def win(i):
        r = ints[i]; w = s[r['start0'] - 15:r['end'] + 15]; return C.sq.rc(w) if r['strand'] == '-' else w
    res = pipeline(ints, 'AC', win, lambda bid: []) if len(ints) >= 3 else []
    best = min(res, key=lambda x: x['P']) if res else None
    row = (ncopy, rep, len(ints), len(res), round(best['P'], 5) if best else '', round(best['Pv'], 5) if best and best['Pv'] == best['Pv'] else '', best['tokens'] if best else '', best['modules'] if best else '',
           key, CK.seed_of(key, BASE), SEED_ALGO, best['Pe'] if best else '', best['Ph'] if best else '', best['Pve'] if best else '', best['Pvh'] if best else '')
    return key, [row], f'POS- {ncopy} copies rep {rep}'


def pos_runs():
    cp = CK.Checkpoint(OUT, 'pos', _params(), fresh=FRESH)
    _run_units(cp, [(f'pos|{n}|{r}', (n, r)) for n in (3, 4, 6) for r in range(NPOS)], pos_unit)
    return [tuple(x) for n in (3, 4, 6) for r in range(NPOS) for x in cp.get(f'pos|{n}|{r}')], cp


if __name__ == '__main__':
    if WORKERS > 1 and not os.environ.get('PYTHONHASHSEED'):
        sys.exit('C4_WORKERS > 1 needs PYTHONHASHSEED set (the driver sets 0): set ties would differ between processes')
    if MODE != 'pos':
        for G in (sc5.genomes() if MODE == 'both' else [MODE]):
            rows, cp = neg_runs(G)
            C.io.write_table(f'{OUT}/neg_tests_{G}{TAG}.tsv', rows, C.TAB.join(['genome', 'motif', 'replicate', 'block', 'tokens', 'candidates', 'module_copies', 'variant_module_source', 'P_joint_order', 'P_joint_variant', 'q_order_within_replicate', 'q_variant_within_replicate', 'seed_key', 'seed_value', 'seed_algo', 'P_joint_order_empirical', 'P_joint_order_how', 'P_joint_variant_empirical', 'P_joint_variant_how']))      # the last two: round F1d
            write_provenance(f'{OUT}/neg_tests_{G}{TAG}.tsv', G, rows, cp)
            cp.finish(); print(f'{G}: {len(cp)} units ({cp.new} computed in this call, {len(cp) - cp.new} from the checkpoint); {len(rows)} NEG- tests', flush=True)
    if MODE in ('pos', 'both'):
        rows, cp = pos_runs()
        C.io.write_table(f'{OUT}/pos_tests.tsv', rows, C.TAB.join(['module_copies', 'replicate', 'interruptions', 'joint_tests', 'P_joint_order', 'P_joint_variant', 'tokens', 'anchor_module_copies', 'seed_key', 'seed_value', 'seed_algo', 'P_joint_order_empirical', 'P_joint_order_how', 'P_joint_variant_empirical', 'P_joint_variant_how']))      # the last two: round F1d
        write_provenance(f'{OUT}/pos_tests.tsv', None, rows, cp)
        cp.finish(); print(f'POS-: {len(cp)} units ({cp.new} computed in this call)', flush=True)
    print('done', f'{time.time() - t0:.0f}s')
