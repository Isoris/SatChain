#!/usr/bin/env python3
"""array_profiles.py (2026-11-17, round 2): label-free composition PROFILE of every locus, deviation FEATURES per profile row, de novo
sequence TYPES for the unannotated stretches and a kind PREDICTOR trained on what is annotated.

ANNOTATION LAYER; reads <dir>/loci.tsv + features.tsv (array_architecture.py) and the genome FASTA by offset; writes into <dir>.
Everything this script names is either MEASURED (profile rows, deviation features, de novo types) or PREDICTED (kind predictor);
nothing here is an annotation. Reuses the design of node_profiles_pilot_2026-11-10/code/slide_profile.py (300-bp windows; GC, CpG o/e,
skews, entropy, local period by autocorrelation, canonical 4-mer profile); new: the 4-mer components are fitted once on windows pooled
over all loci of both genomes (not per locus), k-means types are built on SEGMENTS (not windows) and their length is reported (the
pilot's window-level k-means type was a resolution artefact), validation is by held-out LOCUS and held-out CHROMOSOME only.

PROFILE (windows of WIN bp every STEP bp over the locus span +- FLANK): GC, CpG observed/expected, GC skew, AT skew, 3-mer entropy
(normalised), simple-repeat share (homopolymer >= 6 or dinucleotide >= 8 bp), local period (lag 20-500 with the highest base-identity
autocorrelation in the 1-kb neighbourhood) and its strength (that autocorrelation minus the median over lags), canonical 4-mer profile
(136, Hellinger) reduced to NPC principal components. A window is given the context of the level-1 / level-2 item that covers >= 90 %
of it; otherwise it is flagged 'boundary'.
DEVIATION FEATURES (every row can make a feature): robust z of a window against the background of its own context inside the locus
(windows inside tandem runs against the run windows; windows between runs against the between-run windows; median and 1.4826 MAD, with
a floor per row). >= MIN_DEV_WIN consecutive windows with |z| >= Z_MIN give a segment named by row and direction (CpG-high, GC-low,
entropy-low, simple-repeat-high, period-lost, period-gained, period-changed (the new period is given with it), GCskew-switch, kmerPC2-high ...). Overlapping
segments of different rows are merged into one feature that lists its rows. A feature is 'explained' when an annotated part (TE, RTE,
insert, ncRNA gene, other-array run) covers >= 50 % of it; 'in run' when a tandem run does; else 'unannotated'.
DE NOVO TYPES: every unannotated stretch >= MIN_SEG bp between runs is cut at composition change points (binary segmentation on the
standardised rows, pieces >= MIN_SEG) and the pieces of both genomes are clustered (k-means on the standardised mean rows; skews taken
relative to the satellite strand; k by silhouette in K_RANGE; fixed seeds). Types are named U01, U02 ... by bp. A type whose median
piece is shorter than 2 x WIN is reported as below resolution and not used.
PREDICTOR (prediction, not annotation): extra-trees on window features (rows + 4-mer profile), classes = annotated kinds with enough
windows (satellite, gene array 5S / tRNA / other, TE by class, RTE LINE, ~6-kb insert, flank). Validation: 10 folds grouped by locus
(a locus is never split) and leave-one-chromosome-out; confusion matrices written. Unannotated pieces, deviation features and tiled
segments get the mean class probability of their windows; a kind is CALLED only when it is >= CONF_MIN, else the neutral name stays.
usage: python -E -P array_profiles.py <dir> [--genomes Gar Mac] [--func F:/data/fClaHyb_func_annotation_v1.0] [--loci id,id]
"""
import os as _os5, sys as _sys5; _sys5.path.insert(0, _os5.path.dirname(_os5.path.abspath(__file__))); import sc5   # v5.0: genomes and paths from config
import sys, os, csv, argparse, collections, math, random, datetime, gzip
import numpy as np
csv.field_size_limit(1 << 30)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import array_levels as AL
TH = dict(WIN=300, STEP=100, FLANK=5000, NPC=4, Z_MIN=4.0, MIN_DEV_WIN=4, MIN_SEG=600, CP_GAIN=0.30, CONF_MIN=0.80, K_MIN=4, K_MAX=10, MAX_PER_CLASS=3000, MIN_CLASS_WIN=200, MIN_CLASS_LOCI=4, TREES=100, TREES_LOCO=40)
ROWS = ['GC', 'CpG_oe', 'GC_skew', 'AT_skew', 'entropy3', 'simple_share', 'period_strength', 'local_period']
FLOOR = dict(GC=0.012, CpG_oe=0.08, GC_skew=0.03, AT_skew=0.03, entropy3=0.012, simple_share=0.02, period_strength=0.03)
LABEL = dict(GC='GC', CpG_oe='CpG', GC_skew='GCskew', AT_skew='ATskew', entropy3='entropy', simple_share='simple-repeat', period_strength='period')
LUT = np.full(256, 255, dtype=np.uint8)
for _i, _ch in enumerate(b'ACGT'): LUT[_ch] = _i; LUT[_ch + 32] = _i
def _canon4():
    m = np.zeros(256, dtype=np.int64); idx = {}
    for c in range(256):
        b = [(c >> 6) & 3, (c >> 4) & 3, (c >> 2) & 3, c & 3]; r = [3 - x for x in reversed(b)]; rc = (r[0] << 6) | (r[1] << 4) | (r[2] << 2) | r[3]; k = min(c, rc)
        if k not in idx: idx[k] = len(idx)
        m[c] = idx[k]
    return m, len(idx)
C4, N4 = _canon4()
def rd(p): return list(csv.DictReader(open(p, newline=''), delimiter='\t'))
def wr(path, rows, cols=None):
    if cols is None:                                                    # union of the keys, in order of first appearance (rows may differ)
        cols = []
        for r in rows:
            for k in r:
                if k not in cols: cols.append(k)
        cols = cols or ['empty']
    with open(path, 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(cols)
        for r in rows: w.writerow([r.get(c, '') for c in cols])
def log(*a): print(datetime.datetime.now().strftime('%H:%M:%S'), *a, flush=True)


class Fasta:
    def __init__(self, p):
        self.fh = open(p, 'rb'); self.idx = {l.split()[0]: tuple(map(int, l.split()[1:5])) for l in open(p + '.fai')}
    def get(self, c, a, b):
        L, off, lb, lby = self.idx[c]; a = max(0, a); b = min(L, b); self.fh.seek(off + (a // lb) * lby + a % lb)
        return self.fh.read((b - a) + ((b - a) // lb + 2) * (lby - lb)).replace(b'\n', b'').replace(b'\r', b'')[:b - a], a, b


def profile(seq, W, S):
    """rows per window (start = i * S); returns dict of float32 arrays and the Hellinger 4-mer matrix"""
    s = LUT[np.frombuffer(seq, dtype=np.uint8)]; L = len(s); n = (L - W) // S + 1
    if n <= 0: return None
    st = np.arange(n) * S; en = st + W
    def csum(mask): c = np.zeros(L + 1, dtype=np.int32); np.cumsum(mask, out=c[1:]); return c
    def wsum(c, a=st, b=en): return (c[b] - c[a]).astype(np.float32)
    cA, cC, cG, cT = (csum(s == i) for i in range(4)); A, C, G, T = wsum(cA), wsum(cC), wsum(cG), wsum(cT); val = np.maximum(A + C + G + T, 1)
    cpg = np.zeros(L, dtype=bool); cpg[:-1] = (s[:-1] == 1) & (s[1:] == 2); CG = wsum(csum(cpg))
    e1 = np.zeros(L, dtype=np.int32); e1[1:] = (s[1:] == s[:-1]) & (s[1:] != 255); e2 = np.zeros(L, dtype=np.int32); e2[2:] = (s[2:] == s[:-2]) & (s[2:] != 255)
    m1 = np.convolve(np.convolve(e1, np.ones(5, dtype=np.int32), 'same') >= 5, np.ones(5, dtype=np.int32), 'same') > 0
    m2 = np.convolve(np.convolve(e2, np.ones(6, dtype=np.int32), 'same') >= 6, np.ones(6, dtype=np.int32), 'same') > 0
    R = dict(GC=(G + C) / val, CpG_oe=np.where((C > 0) & (G > 0), CG * val / np.maximum(C * G, 1), 0.0), GC_skew=(G - C) / np.maximum(G + C, 1), AT_skew=(A - T) / np.maximum(A + T, 1), simple_share=wsum(csum(m1 | m2)) / W)
    s64 = np.where(s == 255, 0, s).astype(np.int64); bad = (s == 255)
    k3 = (s64[:-2] << 4) | (s64[1:-1] << 2) | s64[2:]; b3 = bad[:-2] | bad[1:-1] | bad[2:]; k3[b3] = -1
    k4 = C4[(s64[:-3] << 6) | (s64[1:-2] << 4) | (s64[2:-1] << 2) | s64[3:]]; b4 = bad[:-3] | bad[1:-2] | bad[2:-1] | bad[3:]; k4[b4] = -1
    ent = np.zeros(n, dtype=np.float32); K = np.zeros((n, N4), dtype=np.float32); per = np.zeros(n, dtype=np.float32); stg = np.zeros(n, dtype=np.float32)
    ind = np.stack([(s == i).astype(np.float32) for i in range(4)]); H = 512
    for i in range(n):
        a = st[i]; x = k3[a:a + W - 2]; x = x[x >= 0]
        if len(x): c = np.bincount(x, minlength=64).astype(np.float64); p = c[c > 0] / c.sum(); ent[i] = float(-(p * np.log(p)).sum() / math.log(64))
        y = k4[a:a + W - 3]; y = y[y >= 0]
        if len(y): K[i] = np.sqrt(np.bincount(y, minlength=N4) / len(y))
        c0 = a + W // 2; lo = max(0, c0 - H); hi = min(L, c0 + H); seg = ind[:, lo:hi]
        if seg.shape[1] >= 600:
            f = np.fft.rfft(seg, n=2048, axis=1); ac = np.fft.irfft((f * np.conj(f)).sum(axis=0), n=2048)[:501]; m = seg.shape[1]
            ac = ac / np.maximum(m - np.arange(501), 1); base = float((seg.mean(axis=1) ** 2).sum()); v = ac[20:501]; j = int(np.argmax(v)); per[i] = 20 + j; stg[i] = float(v[j] - np.median(v))
    R['entropy3'] = ent; R['period_strength'] = stg; R['local_period'] = per; R['N_share'] = 1.0 - (A + C + G + T) / W
    return {k: np.asarray(v, dtype=np.float32) for k, v in R.items()}, K


def items_chrom(m, feats):
    """level-1 / level-2 items in chromosome coordinates (array_levels rules) + the units in reading coordinates"""
    rng = random.Random(1); r = AL.analyse(m, feats, AL.TH, rng, 0, full=False); return r


def context(r, m, starts, W, lo_ext):
    """per window: (context kind, name, class) of the item covering >= 90 % of it; 'boundary' / 'flank' otherwise"""
    lo, hi = int(m['start0']), int(m['end']); its = sorted(r['items'], key=lambda x: x['a']); out = []; j = 0; n = len(its)
    for a in starts:
        ga = lo_ext + int(a); gb = ga + W
        if gb <= lo or ga >= hi: out.append(('flank', 'flank', 'flank')); continue
        while j < n and its[j]['b'] <= ga: j += 1
        best = None; k = j
        while k < n and its[k]['a'] < gb:
            ov = min(gb, its[k]['b']) - max(ga, its[k]['a'])
            if ov >= 0.9 * W: best = its[k]
            k += 1
        if best is None: out.append(('boundary', 'boundary', 'boundary'))
        else: out.append((best['kind'], best['name'], best['cls']))
    return out


def kind_class(ctx):
    k, name, cls = ctx
    if k == 'RUN': return 'satellite'
    if k == 'GENE': return 'gene_array:5S' if '5S' in name else ('gene_array:tRNA' if 'tRNA' in name else 'gene_array:other')
    if k == 'TE':
        c = cls.split('/')[0]; return {'LTR': 'TE:LTR', 'DNA': 'TE:DNA', 'MITE': 'TE:DNA', 'LINE': 'TE:LINE', 'Unknown': 'TE:unclassified'}.get(c, 'TE:other')
    if k == 'RTE': return 'RTE_LINE'
    if k == 'INS': return 'insert_6kb'
    if k == 'flank': return 'flank'
    return None


def segments(mask):
    """runs of True -> [(i0, i1)] inclusive"""
    out = []; i = 0; n = len(mask)
    while i < n:
        if mask[i]:
            j = i
            while j + 1 < n and mask[j + 1]: j += 1
            out.append((i, j)); i = j + 1
        else: i += 1
    return out


def deviations(R, PC, ctx, T, zmin=None):
    """deviation segments per row against the background of the window's context group (run / between runs)"""
    zmin = zmin or T['Z_MIN']; n = len(ctx); grp = np.array([0 if c[0] in ('RUN', 'GENE') else (2 if c[0] == 'flank' else (3 if c[0] == 'boundary' else 1)) for c in ctx])
    rows = {k: R[k] for k in ROWS if k != 'local_period'}
    for i in range(PC.shape[1]): rows[f'kmerPC{i + 1}'] = PC[:, i]
    out = []; Z = {}
    for name, v in rows.items():
        z = np.zeros(n, dtype=np.float32)
        for g in (0, 1):
            sel = grp == g
            if sel.sum() < 10: continue
            med = float(np.median(v[sel])); mad = 1.4826 * float(np.median(np.abs(v[sel] - med))); sc = max(mad, FLOOR.get(name, 0.02 if name.startswith('kmer') else 0.02)); z[sel] = (v[sel] - med) / sc
            if name == 'GC_skew': Z['skew_med%d' % g] = med
        b = grp == 3                                                    # boundary windows take the z of the nearer group value: leave 0 (not called)
        Z[name] = z
        for sign, lab in ((1, 'high'), (-1, 'low')):
            for i0, i1 in segments((sign * z >= zmin) & (grp <= 1)):
                if i1 - i0 + 1 < T['MIN_DEV_WIN']: continue
                base = LABEL.get(name, name); nm = f'{base}-{lab}'
                if name == 'period_strength': nm = 'period-lost' if sign < 0 else 'period-gained'
                if name == 'GC_skew' and grp[i0] in (0, 1) and abs(float(np.mean(v[i0:i1 + 1]))) > 0.1 and np.sign(np.mean(v[i0:i1 + 1])) != np.sign(Z.get('skew_med%d' % grp[i0], 0.0)) and abs(Z.get('skew_med%d' % grp[i0], 0.0)) > 0.03: nm = 'GCskew-switch'
                out.append(dict(i0=i0, i1=i1, row=name, name=nm, z=float(np.mean(z[i0:i1 + 1])), value=float(np.mean(v[i0:i1 + 1])), group='run' if grp[i0] == 0 else 'between runs'))
    # period changed: inside runs, local period differs from the modal period of the run windows by > 10 % and is not a multiple of it
    sel = (grp == 0) & (R['period_strength'] > 0.05)
    if sel.sum() >= 10:
        mode = float(np.median(R['local_period'][sel])); ratio = R['local_period'] / max(mode, 1.0); near = np.abs(ratio - np.round(ratio)) < 0.1
        ch = (grp == 0) & (R['period_strength'] > 0.05) & ~near
        for i0, i1 in segments(ch):
            if i1 - i0 + 1 >= T['MIN_DEV_WIN']: out.append(dict(i0=i0, i1=i1, row='local_period', name='period-changed', detail='period-changed-to-%d-bp' % int(np.median(R['local_period'][i0:i1 + 1])), z=float(T['Z_MIN']), value=float(np.median(R['local_period'][i0:i1 + 1])), group='run'))
    return out


def merge_dev(devs, T):
    """overlapping segments of different rows -> one feature listing its rows (name = the strongest row)"""
    devs = sorted(devs, key=lambda d: (d['i0'], d['i1'])); out = []
    for d in devs:
        if out and d['i0'] <= out[-1]['i1'] and (min(d['i1'], out[-1]['i1']) - d['i0'] + 1) >= 0.5 * min(d['i1'] - d['i0'] + 1, out[-1]['i1'] - out[-1]['i0'] + 1):
            o = out[-1]; o['i1'] = max(o['i1'], d['i1']); o['rows'].append(d)
        else: out.append(dict(i0=d['i0'], i1=d['i1'], rows=[d]))
    for o in out:
        o['rows'].sort(key=lambda d: -abs(d['z'])); o['name'] = o['rows'][0]['name']; o['z'] = o['rows'][0]['z']
        seen = []
        for d in o['rows']:
            nm_ = d.get('detail', d['name'])
            if nm_ not in seen: seen.append(nm_)
        o['support'] = seen
    return out


def changepoints(X, minw):
    """binary segmentation on rows of X (windows x features, standardised): returns cut indices"""
    def rec(a, b):
        n = b - a
        if n < 2 * minw: return []
        seg = X[a:b]; tot = float(((seg - seg.mean(axis=0)) ** 2).sum())
        if tot <= 0: return []
        cs = np.cumsum(seg, axis=0); best = (0.0, None)
        for k in range(minw, n - minw + 1):
            l = cs[k - 1] / k; rgt = (cs[-1] - cs[k - 1]) / (n - k); gain = float(k * (n - k) / n * ((l - rgt) ** 2).sum())
            if gain > best[0]: best = (gain, k)
        if best[1] is None or best[0] / tot < TH['CP_GAIN']: return []
        k = a + best[1]; return rec(a, k) + [k] + rec(k, b)
    return rec(0, len(X))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); ap.add_argument('dir'); ap.add_argument('--genomes', nargs='+', default=sc5.genomes()); ap.add_argument('--func', default=sc5.path('func_root', ''))
    ap.add_argument('--loci', default=''); a = ap.parse_args(); D = a.dir; only = set(x for x in a.loci.split(',') if x); W, S, FL = TH['WIN'], TH['STEP'], TH['FLANK']
    P = os.path.join(D, 'profiles'); os.makedirs(P, exist_ok=True)
    LOC = [m for m in rd(os.path.join(D, 'loci.tsv')) if m['genome'] in a.genomes and (not only or m['locus_id'] in only)]
    FE = collections.defaultdict(list)
    for f in rd(os.path.join(D, 'features.tsv')): FE[(f['genome'], f['locus_id'])].append(f)
    for v in FE.values(): v.sort(key=lambda f: int(f['order']))
    # pass 1: profiles per locus -> npz; sample of 4-mer rows for the pooled PCA
    samp = []; fas = {}; META = {}
    for n_, m in enumerate(LOC):
        G = m['genome']; k = (G, m['locus_id'])
        if G not in fas: fas[G] = Fasta(__import__('satpaths').genome_fasta(a.func, G))
        seq, ea, eb = fas[G].get(m['chrom'], int(m['start0']) - FL, int(m['end']) + FL); pr = profile(seq, W, S)
        if pr is None: continue
        R, K = pr; np.savez(os.path.join(P, f"{G}_{m['locus_id']}.npz"), K=K.astype(np.float16), lo_ext=ea, **R); samp.append(K[::7].copy()); META[k] = (ea, len(R['GC']))
        if n_ % 60 == 0: log('profiles', n_, 'of', len(LOC))
    Ks = np.concatenate(samp); mu = Ks.mean(axis=0); U, sv, Vt = np.linalg.svd(Ks - mu, full_matrices=False); comp = Vt[:TH['NPC']]; evr = (sv ** 2 / (sv ** 2).sum())[:TH['NPC']]
    for i in range(TH['NPC']):                                         # fixed sign: the largest loading is positive
        if comp[i, np.argmax(np.abs(comp[i]))] < 0: comp[i] = -comp[i]
    np.savez(os.path.join(P, 'kmer4_pca_pooled.npz'), mean=mu, components=comp, explained=evr); log('pooled 4-mer PCA on', len(Ks), 'windows; explained variance', [round(float(x), 3) for x in evr]); del Ks, samp
    # pass 2: context, deviations, unannotated pieces; training windows
    DEV, SEGS, PARTS, NSEG = [], [], [], []; XT, YT, GT, CT = [], [], [], []; SEGX = []; rowstat = []; PREDQ = []
    WFH = gzip.open(os.path.join(D, 'profile_windows.tsv.gz'), 'wt', newline=''); ww = csv.writer(WFH, delimiter='\t', lineterminator='\n')
    ww.writerow(['genome', 'locus_id', 'chrom', 'window_start0', 'context_kind', 'context_name', 'straddles_boundary'] + ROWS + [f'kmerPC{i + 1}' for i in range(TH['NPC'])])
    for n_, m in enumerate(LOC):
        G = m['genome']; k = (G, m['locus_id'])
        if k not in META: continue
        z = np.load(os.path.join(P, f"{G}_{m['locus_id']}.npz")); R = {r: z[r] for r in ROWS}; NS = z['N_share']; K = z['K'].astype(np.float32); ea = int(z['lo_ext']); PC = (K - mu) @ comp.T; n = len(R['GC']); starts = np.arange(n) * S
        r = items_chrom(m, FE[k]); ctx = context(r, m, starts, W, ea); sign = -1.0 if m['strand_major'] == '-' else 1.0
        np.savez(os.path.join(P, f"{G}_{m['locus_id']}.npz"), K=z['K'], lo_ext=ea, PC=PC.astype(np.float32), ctx=np.array([c[0] for c in ctx]), N_share=NS, **R)
        for i in range(n): ww.writerow([G, m['locus_id'], m['chrom'], ea + int(starts[i]), ctx[i][0], ctx[i][1], int(ctx[i][0] == 'boundary')] + [round(float(R[q][i]), 4) for q in ROWS] + [round(float(x), 4) for x in PC[i]])
        F = np.column_stack([R[q] for q in ROWS if q != 'local_period'] + [PC, K])   # window features of the predictor (skews unsigned: strand-free)
        F[:, 2] = np.abs(F[:, 2]); F[:, 3] = np.abs(F[:, 3])
        for i in range(0, n):
            kc = kind_class(ctx[i])
            if kc and NS[i] < 0.1: XT.append(F[i]); YT.append(kc); GT.append(k); CT.append(m['chrom'])
        its = sorted(r['items'], key=lambda x: x['a'])
        def cover(ga, gb):
            best = (0.0, None)
            for x in its:
                if x['b'] <= ga: continue
                if x['a'] >= gb: break
                ov = (min(gb, x['b']) - max(ga, x['a'])) / max(1, gb - ga)
                if x['kind'] != 'UNANN' and ov > best[0]: best = (ov, x)
            return best
        feats_ = merge_dev(deviations(R, PC, ctx, TH), TH); us = r['good']; lo_, hi_ = int(m['start0']), int(m['end']); x0s = np.array(sorted(u['x0'] for u in us)) if us else np.zeros(0)
        medu = float(np.median([u['bp'] for u in us])) if us else 0.0; ph = collections.defaultdict(list)
        for o in feats_:
            g_ = ea + (o['i0'] + o['i1']) // 2 * S + W // 2; xr = (hi_ - g_) if m['strand_major'] == '-' else (g_ - lo_); j_ = int(np.searchsorted(x0s, xr, 'right')) - 1 if len(x0s) else -1
            o['unit'] = j_ if (0 <= j_ < len(x0s) and xr - x0s[j_] <= 2.5 * medu) else None; o['phase'] = (xr - x0s[j_]) if o['unit'] is not None else None
            if o['unit'] is not None: ph[o['name']].append(o['phase'])
        for o in feats_:
            v = np.array(ph.get(o['name'], [])); o['n_same_phase'] = int(np.sum(np.abs(v - o['phase']) <= 3 * S)) if o['phase'] is not None else 0
            o['recurrent'] = int(len(us) >= AL.TH['MIN_UNITS'] and o['n_same_phase'] >= 0.5 * len(us))
        for o in feats_:
            ga = ea + int(starts[o['i0']]) + W // 2 - S // 2; gb = ea + int(starts[o['i1']]) + W // 2 + S // 2; ov, x = cover(ga, gb)
            where = 'unannotated' if (x is None or ov < 0.5) else ('in tandem run' if x['kind'] in ('RUN', 'GENE') else 'explained by annotated part')
            d = dict(genome=G, locus_id=m['locus_id'], chrom=m['chrom'], arch_class=m['arch_class'], start0=ga, end=gb, bp=gb - ga, feature=o['name'], strength_z=round(o['z'], 2), supporting_rows=';'.join(o['support']), n_rows=len(o['support']),
                     background=o['rows'][0]['group'], where=where, phase_in_unit_bp=('' if o['phase'] is None else int(o['phase'])), units_with_same_feature_at_same_phase=o['n_same_phase'], n_units=len(us), recurrent_in_units=o['recurrent'], overlapping_item=(x['tok'] if x is not None and ov >= 0.5 else ''), overlap_share=round(ov, 2), _w=(o['i0'], o['i1']), _F=F[o['i0']:o['i1'] + 1].mean(axis=0))
            DEV.append(d); PREDQ.append(d)
        # unannotated stretches -> pieces at change points
        Zs = np.column_stack([R[q] for q in ('GC', 'CpG_oe', 'entropy3', 'simple_share', 'period_strength')] + [PC]); Zs = (Zs - Zs.mean(axis=0)) / (Zs.std(axis=0) + 1e-6)
        for x in its:
            if x['kind'] != 'UNANN' or x['bp'] < TH['MIN_SEG']: continue
            i0 = max(0, int(math.ceil((x['a'] - ea) / S))); i1 = min(n - 1, int((x['b'] - ea - W) // S))
            if i1 < i0: i0 = i1 = max(0, min(n - 1, int(((x['a'] + x['b']) // 2 - ea - W // 2) // S)))
            idx = np.arange(i0, i1 + 1, 3) if i1 - i0 >= 3 else np.array([(i0 + i1) // 2]); cuts = [0] + changepoints(Zs[idx], max(2, TH['MIN_SEG'] // (3 * S))) + [len(idx)]
            for ca, cb in zip(cuts, cuts[1:]):
                wa, wb = int(idx[ca]), int(idx[cb - 1]); ga = x['a'] if ca == 0 else ea + int(starts[wa]); gb = x['b'] if cb == len(idx) else ea + int(starts[wb]) + W
                mean = {q: float(np.mean(R[q][wa:wb + 1])) for q in ROWS}; pcm = PC[wa:wb + 1].mean(axis=0); nsh = float(np.mean(NS[wa:wb + 1]))
                d = dict(genome=G, locus_id=m['locus_id'], chrom=m['chrom'], arch_class=m['arch_class'], start0=ga, end=gb, bp=gb - ga, N_share=round(nsh, 3), **{q: round(v, 4) for q, v in mean.items()}, **{f'kmerPC{i + 1}': round(float(pcm[i]), 4) for i in range(TH['NPC'])},
                         _F=F[wa:wb + 1].mean(axis=0), _v=[mean['GC'], mean['CpG_oe'], sign * mean['GC_skew'], sign * mean['AT_skew'], mean['entropy3'], mean['simple_share'], mean['period_strength']] + [float(v) for v in pcm])
                (NSEG if nsh > 0.5 else SEGS).append(d)
                if nsh <= 0.5: PREDQ.append(d)
        for x in its:                                                   # tiled segments: predicted kind too
            if x['kind'] == 'SEG':
                i0 = max(0, int((x['a'] - ea) // S)); i1 = max(i0, min(n - 1, int((x['b'] - ea - W) // S)))
                PREDQ.append(dict(genome=G, locus_id=m['locus_id'], start0=x['a'], end=x['b'], _F=F[i0:i1 + 1].mean(axis=0), _seg=x['tok']))
        if n_ % 60 == 0: log('context / deviations', n_, 'of', len(LOC))
    WFH.close()
    # de novo types on the pieces
    from sklearn.cluster import KMeans
    from sklearn.metrics import silhouette_score, adjusted_rand_score, confusion_matrix
    TYPES = []; SWK = []
    if len(SEGS) >= 50:
        V = np.array([d['_v'] for d in SEGS], dtype=np.float64); V = (V - V.mean(axis=0)) / (V.std(axis=0) + 1e-9); rs = np.random.RandomState(1); sub = rs.choice(len(V), min(len(V), 4000), replace=False); best = None
        for kk in range(TH['K_MIN'], TH['K_MAX'] + 1):
            km = KMeans(n_clusters=kk, n_init=10, random_state=1).fit(V); sil = float(silhouette_score(V[sub], km.labels_[sub])); aris = []
            for sd in range(2, 8):
                idx = np.random.RandomState(sd).choice(len(V), int(0.8 * len(V)), replace=False); k2 = KMeans(n_clusters=kk, n_init=5, random_state=sd).fit(V[idx]); aris.append(adjusted_rand_score(km.labels_[idx], k2.labels_))
            SWK.append(dict(k=kk, silhouette=round(sil, 4), stability_ARI_mean=round(float(np.mean(aris)), 3), stability_ARI_min=round(float(np.min(aris)), 3)))
            if best is None or sil > best[0]: best = (sil, kk, km)
        sil, kk, km = best; lab = km.labels_; bpc = collections.Counter()
        for d, l in zip(SEGS, lab): bpc[l] += d['bp']
        nm = {l: 'U%02d' % (i + 1) for i, (l, _) in enumerate(bpc.most_common())}
        for d, l in zip(SEGS, lab): d['denovo_type'] = nm[l]
        for l, name in sorted(nm.items(), key=lambda z: z[1]):
            v = [d for d in SEGS if d['denovo_type'] == name]; ln = [d['bp'] for d in v]
            TYPES.append(dict(denovo_type=name, n_pieces=len(v), bp=sum(ln), piece_bp_median=int(np.median(ln)), piece_bp_IQR='%d-%d' % (np.percentile(ln, 25), np.percentile(ln, 75)), below_resolution=int(np.median(ln) < 2 * W),
                              n_loci=len({(d['genome'], d['locus_id']) for d in v}), n_chromosomes=len({(d['genome'], d['chrom']) for d in v}), Gar_pieces=sum(d['genome'] == 'Gar' for d in v), Mac_pieces=sum(d['genome'] == 'Mac' for d in v),
                              **{q: round(float(np.mean([d[q] for d in v])), 3) for q in ROWS}, **{f'kmerPC{i + 1}': round(float(np.mean([d[f'kmerPC{i + 1}'] for d in v])), 3) for i in range(TH['NPC'])}, k_chosen=kk, silhouette=round(sil, 3)))
        wr(os.path.join(D, 'denovo_type_k_sweep.tsv'), SWK)
    else:
        for d in SEGS: d['denovo_type'] = 'U00'
    okt = {t['denovo_type'] for t in TYPES if not t['below_resolution']}
    # predictor: grouped validation
    from sklearn.ensemble import ExtraTreesClassifier
    from sklearn.model_selection import GroupKFold
    X = np.array(XT, dtype=np.float32); Y = np.array(YT); GR = np.array(['%s|%s' % g for g in GT]); CH = np.array(CT); del XT
    cnt = collections.Counter(Y); nl = {c: len(set(GR[Y == c])) for c in cnt}; classes = sorted(c for c in cnt if cnt[c] >= TH['MIN_CLASS_WIN'] and nl[c] >= TH['MIN_CLASS_LOCI'])
    keep = np.zeros(len(Y), dtype=bool)
    for c in classes:
        idx = np.nonzero(Y == c)[0]; keep[idx[::max(1, len(idx) // TH['MAX_PER_CLASS'])][:TH['MAX_PER_CLASS']]] = True
    X, Y, GR, CH = X[keep], Y[keep], GR[keep], CH[keep]; log('predictor: classes', {c: int((Y == c).sum()) for c in classes})
    REP = []
    def cv(groups, name, nfold):
        pred = np.empty(len(Y), dtype=object); ug = np.unique(groups)
        folds = GroupKFold(n_splits=min(nfold, len(ug))).split(X, Y, groups) if nfold else ((np.nonzero(groups != g)[0], np.nonzero(groups == g)[0]) for g in ug)
        for tr, te in folds:
            if len(set(Y[tr])) < 2: pred[te] = Y[tr][0]; continue
            pred[te] = ExtraTreesClassifier(n_estimators=TH['TREES'] if nfold else TH['TREES_LOCO'], min_samples_leaf=2, random_state=1, n_jobs=1).fit(X[tr], Y[tr]).predict(X[te])
        cm = confusion_matrix(Y, pred, labels=classes); rows = []
        for i, c in enumerate(classes): rows.append(dict(validation=name, true_kind=c, n_windows=int(cm[i].sum()), **{f'pred_{p}': int(cm[i, j]) for j, p in enumerate(classes)}))
        wr(os.path.join(D, f'predictor_confusion_{name}.tsv'), rows)
        for i, c in enumerate(classes): REP.append(dict(validation=name, kind=c, n_windows=int(cm[i].sum()), n_loci=nl[c], recall=round(cm[i, i] / max(1, cm[i].sum()), 3), precision=round(cm[i, i] / max(1, cm[:, i].sum()), 3)))
        REP.append(dict(validation=name, kind='ALL (accuracy; balanced accuracy in recall column)', n_windows=int(cm.sum()), n_loci=len(set(GR)), recall=round(float(np.mean([cm[i, i] / max(1, cm[i].sum()) for i in range(len(classes))])), 3), precision=round(float(np.trace(cm) / cm.sum()), 3)))
        log('validation', name, REP[-1])
    cv(GR, 'held_out_locus_10fold', 10); cv(CH, 'leave_one_chromosome_out', 0)
    # shuffled-label control (negative control of the validation)
    rs = np.random.RandomState(1); Ysh = Y.copy(); rs.shuffle(Ysh); tr, te = next(GroupKFold(n_splits=5).split(X, Ysh, GR)); acc = float((ExtraTreesClassifier(n_estimators=50, random_state=1).fit(X[tr], Ysh[tr]).predict(X[te]) == Ysh[te]).mean())
    REP.append(dict(validation='shuffled labels (negative control)', kind='ALL', n_windows=len(te), n_loci='', recall='', precision=round(acc, 3))); wr(os.path.join(D, 'predictor_report.tsv'), REP)
    model = ExtraTreesClassifier(n_estimators=TH['TREES'], min_samples_leaf=2, random_state=1, n_jobs=1).fit(X, Y); cls_ = list(model.classes_)
    Fq = np.array([d['_F'] for d in PREDQ], dtype=np.float32); Fq[:, 2] = np.abs(Fq[:, 2]); Fq[:, 3] = np.abs(Fq[:, 3]); PR = model.predict_proba(Fq) if len(Fq) else np.zeros((0, len(cls_)))
    SEGP = []
    for d, p in zip(PREDQ, PR):
        j = int(np.argmax(p)); d['predicted_kind'] = cls_[j]; d['predicted_probability'] = round(float(p[j]), 3); d['kind_called'] = cls_[j] if p[j] >= TH['CONF_MIN'] else ''
        if '_seg' in d: SEGP.append(dict(genome=d['genome'], locus_id=d['locus_id'], start0=d['start0'], end=d['end'], tiled_segment=d['_seg'], predicted_kind=d['predicted_kind'], predicted_probability=d['predicted_probability'], kind_called=d['kind_called']))
    # outputs + the parts handed to array_levels.py
    for d in SEGS:
        t = d['denovo_type']; use = t in okt or not TYPES
        PARTS.append(dict(genome=d['genome'], locus_id=d['locus_id'], start0=d['start0'], end=d['end'], kind='UTYPE', name=t if use else 'unannot', replaces_unannotated=1,
                          feature_class=f"de novo type {t} (measured)" + (f"; predicted {d['kind_called']} {d['predicted_probability']} (prediction)" if d['kind_called'] else '; kind not called') + ('' if use else '; type below resolution, not used')))
    for d in NSEG:
        d['denovo_type'] = 'N-stretch'; PARTS.append(dict(genome=d['genome'], locus_id=d['locus_id'], start0=d['start0'], end=d['end'], kind='UTYPE', name='N-stretch', replaces_unannotated=1, feature_class='stretch of N (unsequenced; not in the gap bed) (measured)'))
    for d in DEV:
        PARTS.append(dict(genome=d['genome'], locus_id=d['locus_id'], start0=d['start0'], end=d['end'], kind='DEV', name='dev:' + d['feature'], replaces_unannotated=0, in_grammar=int(d['where'] == 'unannotated' or d['recurrent_in_units'] == 1),
                          feature_class=f"deviation feature (measured): {d['supporting_rows']}; z {d['strength_z']}; {d['where']}" + (f"; predicted {d['kind_called']} {d['predicted_probability']} (prediction)" if d['kind_called'] else '')))
    drop = lambda rows: [{k: v for k, v in r.items() if not k.startswith('_')} for r in rows]
    wr(os.path.join(D, 'deviation_features.tsv'), drop(DEV)); wr(os.path.join(D, 'denovo_pieces.tsv'), drop(SEGS + NSEG)); wr(os.path.join(D, 'denovo_types.tsv'), TYPES); wr(os.path.join(D, 'tiled_segment_predictions.tsv'), SEGP)
    wr(os.path.join(D, 'profile_parts.tsv'), PARTS, ['genome', 'locus_id', 'start0', 'end', 'kind', 'name', 'replaces_unannotated', 'in_grammar', 'feature_class'])
    # sweep of the deviation threshold: discriminator = recurrence at the same phase of successive units, against a shuffled-phase null
    SW = []; rng = random.Random(1)
    sel = [m for m in LOC if m['arch_class'] in ('P', 'I')]
    for zmin in (3.0, 4.0, 5.0, 6.0):
        for mw in (3, 4, 6):
            T = dict(TH); T['Z_MIN'] = zmin; T['MIN_DEV_WIN'] = mw; nf = 0; rec = 0; recn = 0; tot = 0
            for m in sel:
                k = (m['genome'], m['locus_id'])
                if k not in META: continue
                z = np.load(os.path.join(P, f"{k[0]}_{k[1]}.npz")); R = {q: z[q] for q in ROWS}; ctx = [(c, c, c) for c in z['ctx']]; r = items_chrom(m, FE[k]); us = [u for u in r['good']]
                if len(us) < 4: continue
                lo, hi = int(m['start0']), int(m['end']); ea = int(z['lo_ext']); med = float(np.median([u['bp'] for u in us])); x0 = np.array(sorted(u['x0'] for u in us))
                fs = merge_dev(deviations(R, z['PC'], ctx, T), T); ph = collections.defaultdict(list)
                for o in fs:
                    g = ea + (o['i0'] + o['i1']) // 2 * S + W // 2; x = (hi - g) if m['strand_major'] == '-' else (g - lo); j = int(np.searchsorted(x0, x, 'right')) - 1
                    if 0 <= j < len(x0) and x - x0[j] <= 2.5 * med: ph[o['name']].append((j, x - x0[j]))
                nf += len(fs)
                for name, v in ph.items():
                    offs = np.array([o for _, o in v]); tot += len(v)
                    for j, o in v: rec += int(np.sum(np.abs(offs - o) <= 3 * S) - 1 >= 0.5 * (len(us) - 1))
                    sh = np.array([rng.uniform(0, med) for _ in v])
                    for o in sh: recn += int(np.sum(np.abs(sh - o) <= 3 * S) - 1 >= 0.5 * (len(us) - 1))
            SW.append(dict(Z_MIN=zmin, MIN_DEV_WIN=mw, min_feature_bp=mw * S, is_default=int(zmin == TH['Z_MIN'] and mw == TH['MIN_DEV_WIN']), P_I_loci=len(sel), deviation_features=nf, features_in_units=tot,
                           share_recurring_at_same_phase=round(rec / max(1, tot), 3), share_recurring_shuffled_phase_null=round(recn / max(1, tot), 3)))
    wr(os.path.join(D, 'profile_sweep.tsv'), SW)
    wr(os.path.join(D, 'profile_thresholds.tsv'), [dict(threshold=k, value=v) for k, v in TH.items()] + [dict(threshold='FLOOR_' + k, value=v) for k, v in FLOOR.items()] + [dict(threshold='kmer4_PCA_explained', value=';'.join(str(round(float(x), 3)) for x in evr))])
    log('deviation features', len(DEV), collections.Counter(d['where'] for d in DEV)); log('unannotated pieces', len(SEGS), 'types', len(TYPES), 'called kinds', collections.Counter(d['kind_called'] for d in SEGS)); log('done ->', D)


if __name__ == '__main__':
    main()
