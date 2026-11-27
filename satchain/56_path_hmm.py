#!/usr/bin/env python3
"""
56_path_hmm.py  (v4.6 prototype; arrays and runs from the copy chain, replacing the fixed run rules of step 36)

Every step-03 tile of a candidate interval is one observation along the chromosome, in order:
  C = confident copy (complete, identity >= --conf), W = weak copy (identity --weak..conf, or truncated with identity >= --conf),
  J = junk tile (identity < --weak), G = uncovered stretch longer than --gap-units x period (one G per stretch)
Two hidden states: A (array) and B (background). Transitions and emissions are learned by Baum-Welch on a seeded sample of --train-n
candidate ARRAYS (all segments of a sampled array; the sample is drawn from the sorted array ids, so adding --gaps or another table does
not reshuffle it: audit HB06) of ONE haplotype, over the union of every --out table given (existing step-02 arrays and new 58b
candidates together: one model per haplotype, audit HB05; start from A: C .70 W .20 J .08 G .02 ; B: C .05 W .15 J .50 G .30 ; stay .98).
The posterior P(A) of each tile is computed by forward-backward; an array run = a maximal stretch of tiles with P(A) >= --post (swept),
trimmed to its first and last C tile, kept if it holds >= --min-c confident copies. Short interruptions (TE, degraded copies) stay inside
a run when the chain continues on both sides. E[.,G] is learned from a handful of G observations (47 / 54 per haplotype) and is noise;
G acts as a soft stop only (audit CA46; a hard stop is the assembly gap, --gaps).
Outputs (<dest>/): 56_hmm_params.tsv, 56_runs_post<p>.bed (BED6, name = array|run|n_conf|n_tiles|mean_post over the trimmed run|g<segment>|
table index), 56_summary.tsv (bp overlap with the step-36 runs of the first table: shared, HMM-only, 36-only).
usage: 56_path_hmm.py --out <pipeline out> [<new03 dir> ...] --dest <dir> [--post 0.5,0.8,0.95] [--gaps <detgaps bed>]
"""
import sys, argparse, collections, csv, math, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import unit_reduction   # v4.9 (2026-11-19); empty without 03_unit_reduction.tsv = v4.8 path
csv.field_size_limit(1 << 30)
SYM = {'C': 0, 'W': 1, 'J': 2, 'G': 3}
# 2026-11-20 (author): --continuity evidence separates run continuity from unit length. Base tolerance = gap-units x the longer of the two
# tiles next to the gap (local unit, not one array-wide period: in a reduced array the array-wide sub-unit period also cut the parts tiled by
# unreduced classes). A longer gap (<= --bridge-max) between two CONFIDENT tiles is bridged only with positive evidence: a point change
# (<= POINT_BP), the same primitive 1-6 bp motif as both flanks (the substrate the tiles failed on), or a sequence that recurs within
# +- RECUR_WIN bp at >= 90 % (a local recurring element). Ordinary sequence is never bridged because it is short or inside one array.
POINT_BP, RECUR_WIN, PRIM_MIN = 8, 3000, 0.85
# 2026-11-21 pilot finding: step 03 tiles arrays back to back, so uncovered stretches (G) do not occur there; runs break on WEAK / JUNK
# tiles (e.g. Mac_SAT01513: 2,890 W and 3,853 J against 1,392 C tiles), which state B explains. With --continuity evidence a stretch of
# W/J tiles between two C tiles, spanning <= RELABEL_MAX bp, is relabelled C when supported_gap() finds evidence for its sequence
# (same primitive motif as both flanks, or a sequence recurring within +- RECUR_WIN); counted in BRIDGE as 'tiles <reason>'.
RELABEL_MAX = 100
BRIDGE = collections.Counter()


class Fai:
    """minimal indexed FASTA reader (.fai next to the FASTA)"""
    def __init__(self, fa):
        self.fh = open(fa, 'rb'); self.idx = {}
        for l in open(fa + '.fai'):
            f = l.split('\t'); self.idx[f[0]] = (int(f[1]), int(f[2]), int(f[3]), int(f[4]))
    def get(self, c, s, e):
        if c not in self.idx: return ''
        L, off, lb, lw = self.idx[c]; s = max(0, s); e = min(L, e)
        if e <= s: return ''
        a = off + (s // lb) * lw + s % lb; b = off + ((e - 1) // lb) * lw + (e - 1) % lb + 1
        self.fh.seek(a); return self.fh.read(b - a).decode().replace('\n', '').replace('\r', '').upper()


def _prim(q):
    best = (0.0, '')
    for p in range(1, 7):
        if len(q) <= p: continue
        sh = sum(1 for i in range(len(q) - p) if q[i] == q[i + p]) / (len(q) - p)
        if sh > best[0]: best = (sh, min(q[i:i + p] for i in range(p)))
    return best


def _canon(m):
    if not m: return m
    rc = m[::-1].translate(str.maketrans('ACGT', 'TGCA')); r = [m[i:] + m[:i] for i in range(len(m))] + [rc[i:] + rc[:i] for i in range(len(rc))]
    return min(r)


def supported_gap(fa, chrom, a, b):
    """evidence that the gap [a, b) belongs to the same local repeat architecture -> reason or ''"""
    n = b - a
    if n <= POINT_BP: return 'point'
    q = fa.get(chrom, a, b); fl = fa.get(chrom, a - 30, a); fr = fa.get(chrom, b, b + 30)
    if not q: return ''
    sq_, mq = _prim(q); sl, ml = _prim(fl); sr, mr = _prim(fr)
    if sq_ >= PRIM_MIN and sl >= PRIM_MIN and sr >= PRIM_MIN and len({_canon(mq), _canon(ml), _canon(mr)}) == 1: return 'primitive'
    import edlib
    k = max(1, int(0.1 * n))
    for w in (fa.get(chrom, a - RECUR_WIN, a - 1), fa.get(chrom, b + 1, b + RECUR_WIN)):
        if w and edlib.align(q, w, mode='HW', k=k)['editDistance'] != -1: return 'recurring'
    return ''


def relabel(chrom, o, pos, fa):
    """evidence-based relabelling of W/J stretches between confident tiles (see RELABEL_MAX); returns the new observation array"""
    o = np.array(o); n = len(o); i = 0
    while i < n:
        if o[i] != 0: i += 1; continue
        j = i + 1
        while j < n and o[j] in (1, 2): j += 1
        if j < n and o[j] == 0 and j > i + 1:
            a, b = pos[i][1], pos[j][0]
            if 0 < b - a <= RELABEL_MAX:
                why = supported_gap(fa, chrom, a, b)
                if why:
                    BRIDGE['tiles ' + why] += j - i - 1; o[i + 1:j] = 0
                else: BRIDGE['tiles kept'] += j - i - 1
        i = j
    return o


def paths(outs, conf, weak, gapu, gaps=None, cont='unit', fa=None, bridge_max=60):
    """outs: one or more pipeline folders (02_satellite_arrays.tsv + 03_monomer_copies.tsv each). Returns P[(array, segment)] =
    (chrom, observations, positions, table index) and the merged 02 table. 2026-11-01: several tables (HB05); exact duplicate tiles
    (same start, end: StringDecomposer batch-overlap duplicates, audit CB01) are dropped here as well, so an un-deduplicated 03 table
    gives the same paths as a 03b-deduplicated one."""
    arr = {}; cop = collections.defaultdict(list); ndup = 0
    for ti, out in enumerate(outs):
        for r in csv.DictReader(open(os.path.join(out, '02_satellite_arrays.tsv')), delimiter='\t'): arr[r['array_id']] = r
        with open(os.path.join(out, '03_monomer_copies.tsv'), newline='') as fh:
            rd = csv.reader(fh, delimiter='\t'); h = next(rd); ix = {k: i for i, k in enumerate(h)}
            for row in rd:
                try: idt = float(row[ix['best_alignment_identity']])
                except ValueError: idt = 0.0
                cop[(ti, row[ix['array_id']])].append((int(row[ix['genomic_start_0based']]), int(row[ix['genomic_end']]), idt, row[ix['complete_or_truncated']] == 'complete',
                                                       row[ix['chrom']] if 'chrom' in ix else ''))
    # v4.7: a path (and so a run) never crosses an assembly gap: the copies after a gap start a new segment (key (array, segment));
    # copies overlapping a gap are dropped. v4.6 bug fixed: chrom of arrays missing from 02 was taken from a coordinate.
    P = {}; dropped = 0
    # v4.9 (2026-11-19): in an array whose classes step 03 reduced to sub-units (03_unit_reduction.tsv), the copies are sub-units, so the
    # gap rule uses the length of the array's main sub-unit class instead of the 02 period (the parent unit). No table: unchanged.
    RED = unit_reduction.load(outs)
    if RED: print(f'hidden multiples: {len(RED.arrays)} reduced arrays use their sub-unit length as period', flush=True)
    for (ti, aid), cs in cop.items():
        cs.sort(key=lambda x: (x[0], x[1], -x[2]))   # 2026-11-10 (R2): an exact duplicate keeps the HIGHER identity (CB01 rule of 03 / 03b; was: lower)
        per = float(arr[aid]['period_mode_bp'] or 0) if aid in arr else 0
        if RED and RED.array_period(aid): per = float(RED.array_period(aid))
        chrom = arr[aid]['chrom'] if aid in arr else cs[0][4]
        seg = 1; obs, pos = [], []; last = None; prev = None; last_len = 0; last_conf = False
        for s, e, idt, comp, _c in cs:
            if prev is not None and (s, e) == prev: ndup += 1; continue                      # CB01: duplicate tile
            prev = (s, e)
            if gaps is not None and gaps.between(chrom, s, e): dropped += 1; continue
            if gaps is not None and last is not None and gaps.between(chrom, last, s, closed=True):   # HB07: a join on the tile boundary stops the chain
                if obs: P[(aid, seg)] = (chrom, np.array(obs), pos, ti)
                seg += 1; obs, pos = [], []; last = None
            if cont == 'evidence' and last is not None:                                       # 2026-11-20: local tolerance + evidence bridging
                g = s - last; tol = gapu * max(1, last_len, e - s)
                if g > tol:
                    why = supported_gap(fa, chrom, last, s) if (fa is not None and g <= bridge_max and last_conf and comp and idt >= conf) else ''
                    if why: BRIDGE[why] += 1
                    else: BRIDGE['gap kept'] += 1; obs.append(3); pos.append((last, s))
            elif last is not None and s - last > gapu * max(1, per): obs.append(3); pos.append((last, s))
            o = 0 if (comp and idt >= conf) else 1 if idt >= weak and (comp or idt >= conf) else 1 if idt >= weak else 2
            obs.append(o); pos.append((s, e)); last = e if last is None else max(last, e); last_len = e - s; last_conf = comp and idt >= conf
        if obs: P[(aid, seg)] = (chrom, np.array(obs), pos, ti)
    if cont == 'evidence' and fa is not None:
        for k in list(P):
            ch_, o_, pos_, ti_ = P[k]; P[k] = (ch_, relabel(ch_, o_, pos_, fa), pos_, ti_)
    print(f'{len(outs)} table(s): {len(cop)} arrays, {len(P)} paths; {ndup} duplicate tiles skipped', flush=True)
    if gaps is not None: print(f'gap stop: {sum(1 for k in P if k[1] > 1)} extra segments, {dropped} copies overlapping a gap dropped', flush=True)
    return P, arr


def _merge(v):
    """sorted union of half-open intervals (2026-11-10, R2)"""
    m = []
    for s, e in sorted(v):
        if m and s <= m[-1][1]: m[-1][1] = max(m[-1][1], e)
        else: m.append([s, e])
    return m


def fb(obs, T, E, pi):
    n = len(obs); a = np.zeros((n, 2)); c = np.zeros(n)
    a[0] = pi * E[:, obs[0]]; c[0] = a[0].sum(); a[0] /= c[0]
    for t in range(1, n):
        a[t] = (a[t - 1] @ T) * E[:, obs[t]]; c[t] = a[t].sum(); a[t] /= c[t]
    b = np.ones((n, 2))
    for t in range(n - 2, -1, -1): b[t] = (T @ (E[:, obs[t + 1]] * b[t + 1])) / c[t + 1]
    g = a * b; g /= g.sum(1, keepdims=True)
    return a, b, c, g


def baum_welch(seqs, iters=30):
    T = np.array([[0.98, 0.02], [0.02, 0.98]]); E = np.array([[0.70, 0.20, 0.08, 0.02], [0.05, 0.15, 0.50, 0.30]]); pi = np.array([0.5, 0.5]); ll0 = None
    for it in range(iters):
        Tn = np.zeros((2, 2)); En = np.zeros((2, 4)); pin = np.zeros(2); ll = 0
        for o in seqs:
            if len(o) < 2: continue
            a, b, c, g = fb(o, T, E, pi); ll += np.log(c).sum(); pin += g[0]
            for k in range(4): En[:, k] += g[o == k].sum(0)
            xi = a[:-1, :, None] * T[None] * (E[:, o[1:]].T * b[1:])[:, None, :] / c[1:, None, None]
            Tn += xi.sum(0)
        T = Tn / Tn.sum(1, keepdims=True); E = (En + 1e-6) / (En + 1e-6).sum(1, keepdims=True); pi = pin / pin.sum()
        if E[0, 0] < E[1, 0]: T, E, pi = T[::-1, ::-1], E[::-1], pi[::-1]       # keep state 0 = array (more C)
        if ll0 is not None and abs(ll - ll0) < 1e-4 * abs(ll0): break
        ll0 = ll
    return T, E, pi, ll, it + 1


def load_params(p):
    """56_hmm_params.tsv -> T, E, pi, loglik, iterations (start probabilities are not stored: uniform; emissions floored at 1e-6)"""
    d = {}
    for l in open(p):
        f = l.rstrip('\n').split('\t'); d[f[0]] = f[1:]
    T = np.array([[float(d['P(A->A)'][0]), 1 - float(d['P(A->A)'][0])], [1 - float(d['P(B->B)'][0]), float(d['P(B->B)'][0])]])
    E = np.array([[max(1e-6, float(x.split(':')[1])) for x in d[f'emission_{st}']] for st in 'AB']); E /= E.sum(1, keepdims=True)
    return T, E, np.array([0.5, 0.5]), float(d['loglik'][0]), 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', required=True, nargs='+', help='pipeline folder(s); the first one supplies the step-36 comparison'); ap.add_argument('--dest', required=True)
    ap.add_argument('--conf', type=float, default=80); ap.add_argument('--weak', type=float, default=65); ap.add_argument('--gap-units', type=float, default=0.5)
    ap.add_argument('--post', default='0.5,0.8,0.95'); ap.add_argument('--min-c', type=int, default=4)
    ap.add_argument('--train-n', type=int, default=400, help='arrays used to learn the parameters (seeded sample)')
    ap.add_argument('--gaps', default='', help='assembly-gap BED (v4.7: runs stop at gaps)'); ap.add_argument('--genome', default='', help='with --scan-n: FASTA to find N runs')
    ap.add_argument('--scan-n', action='store_true')
    ap.add_argument('--continuity', choices=['unit', 'evidence'], default='unit', help='2026-11-20: evidence = local tolerance + evidence-based bridging (needs --genome)')
    ap.add_argument('--bridge-max', type=int, default=60)
    ap.add_argument('--params', default='', help='2026-11-20: 56_hmm_params.tsv of a run of record; no training')
    a = ap.parse_args(); os.makedirs(a.dest, exist_ok=True)
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from gaps import Gaps
    gaps = Gaps(a.gaps or None, a.genome if a.scan_n else None) if (a.gaps or a.scan_n) else None
    fa = Fai(a.genome) if (a.continuity == 'evidence' and a.genome) else None
    if a.continuity == 'evidence' and fa is None: sys.exit('--continuity evidence needs --genome')
    P, arr = paths(a.out, a.conf, a.weak, a.gap_units, gaps, a.continuity, fa, a.bridge_max)
    if a.continuity == 'evidence': print('continuity evidence: ' + ', '.join(f'{k} {v}' for k, v in sorted(BRIDGE.items())), flush=True)
    # training sample = --train-n arrays drawn from the sorted array ids (2026-11-01, HB06: independent of gap segmentation and of the
    # table set, so a --gaps rerun refits on the same arrays); every segment of a sampled array is used
    aids = sorted({k[0] for k in P}); rs = np.random.default_rng(56); tr = {aids[i] for i in rs.choice(len(aids), min(a.train_n, len(aids)), replace=False)}
    seqs = [v[1] for k, v in sorted(P.items()) if k[0] in tr]
    if a.params:                                   # 2026-11-20: score with a stored model (pilots / regression: same HMM for every version)
        T, E, pi, ll, nit = load_params(a.params); print('HMM parameters read from', a.params, flush=True)
    else: T, E, pi, ll, nit = baum_welch(seqs)
    with open(os.path.join(a.dest, '56_hmm_params.tsv'), 'w', newline='') as fh:
        fh.write(f'iterations\t{nit}\nloglik\t{ll:.1f}\nP(A->A)\t{T[0,0]:.5f}\nP(B->B)\t{T[1,1]:.5f}\ntrain_arrays\t{len(tr)}\ttrain_paths\t{len(seqs)}\ttables\t{len(a.out)}\n')
        for i, st in enumerate('AB'):
            fh.write(f'emission_{st}\t' + '\t'.join(f'{k}:{E[i, j]:.4f}' for k, j in SYM.items()) + '\n')
    # step-36 runs for comparison
    r36 = collections.defaultdict(list)
    p36 = os.path.join(a.out[0], '36_characterized_intervals.bed')
    for l in (open(p36) if os.path.exists(p36) else []):
        if l.startswith(('#', 'track')): continue
        f = l.split('\t'); r36[f[0]].append((int(f[1]), int(f[2])))
    summ = []
    for post in [float(x) for x in a.post.split(',')]:
        runs = collections.defaultdict(list); bed = open(os.path.join(a.dest, f'56_runs_post{post}.bed'), 'w', newline=''); n = 0   # LF on Windows too (R2)
        for aid, (chrom, o, pos, ti) in sorted(P.items()):
            if len(o) < 2: continue
            _, _, _, g = fb(o, T, E, pi); inA = g[:, 0] >= post; i = 0
            while i < len(o):
                if not inA[i]: i += 1; continue
                j = i
                while j + 1 < len(o) and inA[j + 1]: j += 1
                cidx = [k for k in range(i, j + 1) if o[k] == 0]
                if len(cidx) >= a.min_c:
                    s, e = pos[cidx[0]][0], pos[cidx[-1]][1]; n += 1
                    runs[chrom].append((s, e))                                            # mean_post over the trimmed run (HB13)
                    bed.write(f'{chrom}\t{s}\t{e}\t{aid[0]}|hmm{n}|{len(cidx)}|{cidx[-1] - cidx[0] + 1}|{g[cidx[0]:cidx[-1] + 1, 0].mean():.3f}|g{aid[1]}|t{ti}\t0\t.\n')
                i = j + 1
        bed.close()
        def bp(iv):
            tot = 0
            for c, v in iv.items():
                v = sorted(v); cs_, ce = None, None
                for s, e in v:
                    if cs_ is None or s > ce:
                        if cs_ is not None: tot += ce - cs_
                        cs_, ce = s, e
                    else: ce = max(ce, e)
                if cs_ is not None: tot += ce - cs_
            return tot
        def inter(x, y):
            # 2026-11-10 (R2): both sets are MERGED first. Runs of overlapping arrays (new candidates overlap each other and the 02
            # arrays) overlap, and the unmerged sweep counted their shared bp twice: v4.7 56_summary had shared_Mb > step36_Mb
            # (step36_only_Mb -0.04 Gar / -0.21 Mac at post 0.95).
            tot = 0
            for c in x:
                X = _merge(x[c]); Y = _merge(y.get(c, [])); j = 0
                for s, e in X:
                    while j < len(Y) and Y[j][1] <= s: j += 1
                    k = j
                    while k < len(Y) and Y[k][0] < e: tot += max(0, min(e, Y[k][1]) - max(s, Y[k][0])); k += 1
            return tot
        bh, b36 = bp(runs), bp(r36); sh = inter(runs, r36)
        summ.append([post, n, round(bh / 1e6, 2), round(b36 / 1e6, 2), round(sh / 1e6, 2), round((bh - sh) / 1e6, 2), round((b36 - sh) / 1e6, 2)])
    with open(os.path.join(a.dest, '56_summary.tsv'), 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(['posterior_cut', 'n_hmm_runs', 'hmm_Mb', 'step36_Mb', 'shared_Mb', 'hmm_only_Mb', 'step36_only_Mb']); w.writerows(summ)
    print(open(os.path.join(a.dest, '56_hmm_params.tsv')).read()); [print(s) for s in summ]


if __name__ == '__main__':
    main()
