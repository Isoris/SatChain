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
usage: c4_calibrate.py [Gar|Mac|both|pos]   (default both; 'pos' = POS- only; NREP from env C4_NREP, default 4; parallel replicate runs:
env C4_SEED (rng seed) and C4_TAG (suffix of neg_tests_<G><TAG>.tsv); c4_calib_summary.py pools neg_tests_<G>*.tsv)"""
import sys, os, collections, random, time, math
import numpy as np, edlib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import c4_common as C
MODE = sys.argv[1] if len(sys.argv) > 1 else 'both'
S = C.scanner(); rng = S['rng']; rng.seed(int(os.environ.get('C4_SEED', 20261121))); t0 = time.time(); TAG = os.environ.get('C4_TAG', '')   # parallel replicates: own seed + file tag
OUT = f'{C.C4}/calibration'; os.makedirs(OUT, exist_ok=True)
NREP = int(os.environ.get('C4_NREP', 4)); NPOS = 20; ALPHAS = (0.02, 0.05, 0.10)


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
        out.append(dict(bid=bid, P=jt['P'], Pv=Pv if obs else float('nan'), tokens=len(jt['x']), cands=len(jt['cset']), modules=jt['modules'], src=srcv))
    return out


def neg_runs(G):
    T = C.load(G); fa = C.io.Fasta(C.FASTA.format(G=G)); rows = []
    jb = collections.defaultdict(list)
    for r in T['module_boundaries']: jb[(r['motif'], r['block'])].append(int(r['start0']))
    bym = collections.defaultdict(list)
    for r in T['interruptions']: bym[r['motif']].append(dict(bid=r['block'], chrom=r['chrom'], start0=int(r['start0']), end=int(r['end']), strand=r['flank_strand'], seq=r['sequence_motif_reading'], mod=int(r['module_in_block'])))
    for motif, ints in sorted(bym.items(), key=lambda kv: -len(kv[1])):
        if len(ints) < 3: continue
        flank = {}
        def win(i, ints=ints):
            r = ints[i]
            if i not in flank:
                w = fa.get(r['chrom'], r['start0'] - 15, r['end'] + 15).upper(); flank[i] = C.sq.rc(w) if r['strand'] == '-' else w
            w = flank[i]; return w[:15] + r['seq'] + w[len(w) - 15:]
        for rep in range(NREP):
            sh = [dict(r, seq=''.join(rng.sample(r['seq'], len(r['seq'])))) for r in ints]
            res = pipeline(sh, motif, lambda i: win(i, sh), lambda bid: jb.get((motif, bid), []))
            qo = S['bh']([x['P'] for x in res]); qv = S['bh']([x['Pv'] for x in res])
            for x, a, b in zip(res, qo, qv): rows.append((G, motif, rep, x['bid'], x['tokens'], x['cands'], x['modules'], x['src'], round(x['P'], 5), round(x['Pv'], 5) if x['Pv'] == x['Pv'] else '', round(a, 4), round(b, 4) if b == b else ''))
            print(G, motif, 'rep', rep, len(res), 'NEG- tests', sum(1 for x in res if x['P'] < 0.05), 'P<0.05', f'{time.time() - t0:.0f}s', flush=True)
    return rows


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


def pos_runs():
    rows = []; p, rots, rrots, mt = C.motif_sets('AC'); POINT = max(4, p + 1)
    for ncopy in (3, 4, 6):
        for rep in range(NPOS):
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
            rows.append((ncopy, rep, len(ints), len(res), round(best['P'], 5) if best else '', round(best['Pv'], 5) if best and best['Pv'] == best['Pv'] else '', best['tokens'] if best else '', best['modules'] if best else ''))
        print('POS-', ncopy, 'copies done', f'{time.time() - t0:.0f}s', flush=True)
    return rows


if MODE in ('Gar', 'Mac', 'both'):
    for G in (['Gar', 'Mac'] if MODE == 'both' else [MODE]):
        C.io.write_table(f'{OUT}/neg_tests_{G}{TAG}.tsv', neg_runs(G), C.TAB.join(['genome', 'motif', 'replicate', 'block', 'tokens', 'candidates', 'module_copies', 'variant_module_source', 'P_joint_order', 'P_joint_variant', 'q_order_within_replicate', 'q_variant_within_replicate']))
if MODE in ('pos', 'both'):
    C.io.write_table(f'{OUT}/pos_tests.tsv', pos_runs(), C.TAB.join(['module_copies', 'replicate', 'interruptions', 'joint_tests', 'P_joint_order', 'P_joint_variant', 'tokens', 'anchor_module_copies']))
print('done', f'{time.time() - t0:.0f}s')
