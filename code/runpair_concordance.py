#!/usr/bin/env python3
"""runpair_concordance.py (2026-11-23): are two runs of the same family in one locus one interrupted array or two arrays?

Signatures, computed the same way for every compared piece (oriented to the family strand of the run):
  S1 monomer variant profile = mean of [JS divergence of letter composition of confident copies (identity >= 80; unsupported
     classes kept as array-local keys), KS D of copy identity, KS D of copy length]
  S2 higher-order organisation = mean of [(1 - r)/2 of the lag identity spectra (excess base identity at lag 20 .. 20 x monomer,
     FFT autocorrelation of the one-hot sequence), JS divergence of ordered family-key words k = 2-4 of confident copies]
  S3 small-scale content = JS divergence of 6-mer profiles (GC, simple share, period strength reported alongside)
  S4 ordered blocks = -log10(longest shared collinear block, bp) from 24-mer anchor chains on one diagonal (gap <= 48 bp)
  S5 label-free profile = mean KS D of the 8 measured window tracks of architecture_v49/profile_windows.tsv.gz (GC, CpG o/e, GC skew
     (sign flipped on '-' runs), entropy, simple share, period strength, 4-mer PC1, PC2), windows fully inside the piece
Controls: POS- = halves (1 pair) and thirds (3 pairs) of run 1 and of run 2 (8 values); NEG- = run 1 and run 2 vs every same-family
run in OTHER loci (family NEG-; up to NEG_K per run); when a family has < 3 such values, NEG- = genome pool of same-family cross-locus
run pairs (pooled NEG-, flagged).
CALL RULE (fixed before looking at any run-1 vs run-2 value):
  pos_hi = max(POS-); neg_lo = min(NEG-) (5th percentile when n >= 20)
  within-array-like      if d <= pos_hi and d < neg_lo
  independent-array-like if d >= neg_lo and d > pos_hi
  UNRESOLVED otherwise (d between the two, POS-/NEG- overlap around d, or < 2 POS- / < 3 NEG- values)
  combined = a call when >= 3 signatures give it and none gives the other call; MIXED when both calls occur; else UNRESOLVED
Runs < MIN_RUN_BP: NOT_TESTED (halves/thirds too short). No mechanism is inferred.
usage: python -E runpair_concordance.py <out dir> --all [--arch <architecture folder>] [--defs <definitions folder>] [--genomes ...]   (or --locus <id>)
"""
import argparse, bisect, collections, csv, gzip, json, math, os, random, sys, time
import numpy as np
from scipy.stats import ks_2samp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sc5, satpaths
# CHANGED 2026-11-29 (decision AR8): no fixed tree. The architecture folder, the definitions and the copies are those of the RUN
# (--arch, --defs; copies from sc5.out_dir / sc5.new_dir; FASTA from the genome config). The v4.9 lane paths are gone.
PATHS = dict(arch='', defs='')
TH = dict(COPY_MIN_ID=80.0, MIN_RUN_BP=1500, K6=6, KB=24, KB_CAP=64, KB_GAP=48, MAX_HITS=4_000_000, SEQ_CAP=300_000, S4_CAP_ALL=20_000,
          S4_CAP_LOCUS=150_000, NEG_K=8, POOL_PER_FAM=30, SPIKE_Z=3.0, WIN=300, STEP=100, MAXLAG_MULT=20, MAXLAG_CAP=4000, SEED=1)
TRACKS = ['GC', 'CpG_oe', 'GC_skew', 'entropy3', 'simple_share', 'period_strength', 'kmerPC1', 'kmerPC2']
SIGS = ['S1', 'S2', 'S3', 'S4', 'S5']
SIGNAME = dict(S1='S1 monomer variant profile', S2='S2 higher-order organisation', S3='S3 small-scale content (6-mers)', S4='S4 ordered blocks',
               S5='S5 label-free profile')
LUT = np.full(256, 255, dtype=np.uint8)
for i, ch in enumerate(b'ACGT'): LUT[ch] = i; LUT[ch + 32] = i
COMP = bytes.maketrans(b'ACGTNacgtn', b'TGCANtgcan')


def _rc6():
    k = TH['K6']; idx = np.arange(4 ** k); out = np.zeros_like(idx)
    for j in range(k): out = (out << 2) | (3 - ((idx >> (2 * j)) & 3))
    return out
RC6 = _rc6()


def log(*a): print(time.strftime('%H:%M:%S'), *a, flush=True)
def rd(p): return list(csv.DictReader(open(p, newline=''), delimiter='\t'))


class Fasta:
    def __init__(self, p):
        self.fh = open(p, 'rb'); self.idx = {l.split()[0]: tuple(map(int, l.split()[1:5])) for l in open(p + '.fai')}
    def get(self, c, a, b):
        L, off, lb, lby = self.idx[c]; a = max(0, a); b = min(L, b); self.fh.seek(off + (a // lb) * lby + a % lb)
        return self.fh.read((b - a) + ((b - a) // lb + 2) * (lby - lb)).replace(b'\n', b'').replace(b'\r', b'')[:b - a].upper()


def rc(s): return s.translate(COMP)[::-1]


# ---------------------------------------------------------------- distances
def jsd(p, q):
    keys = set(p) | set(q)
    if not keys: return float('nan')
    a = np.array([p.get(k, 0) for k in keys], float); b = np.array([q.get(k, 0) for k in keys], float)
    if a.sum() == 0 or b.sum() == 0: return float('nan')
    return jsd_arr(a, b)


def jsd_arr(a, b):
    a = a / a.sum(); b = b / b.sum(); m = (a + b) / 2
    def kl(x):
        z = x > 0; return float((x[z] * np.log2(x[z] / m[z])).sum())
    return 0.5 * kl(a) + 0.5 * kl(b)


def ks(a, b):
    if len(a) < 3 or len(b) < 3: return float('nan')
    return float(ks_2samp(a, b).statistic)


def nanmean(v):
    v = [x for x in v if x == x]
    return float(np.mean(v)) if v else float('nan')


# ---------------------------------------------------------------- sequence signatures
def kmer_codes(seq, k):
    s = LUT[np.frombuffer(seq, dtype=np.uint8)]; n = len(s) - k + 1
    if n <= 0: return np.zeros(0, np.int64), np.zeros(0, np.int64)
    bad = (s == 255).astype(np.int32); cb = np.concatenate([[0], np.cumsum(bad)]); ok = (cb[k:] - cb[:-k]) == 0
    v = np.where(s == 255, 0, s).astype(np.int64); code = np.zeros(n, np.int64)
    for j in range(k): code = (code << 2) | v[j:j + n]
    pos = np.nonzero(ok)[0]; return code[pos], pos


def k6_counts(seq):
    c, _ = kmer_codes(seq, TH['K6']); return np.bincount(c, minlength=4 ** TH['K6']).astype(np.float32)


def lag_spectrum(seq, maxlag):
    s = LUT[np.frombuffer(seq, dtype=np.uint8)]; n = len(s)
    if n < 3 * 20: return np.zeros(0, np.float32)
    maxlag = int(min(maxlag, n // 3)); N = 1 << int(math.ceil(math.log2(2 * n))); ac = np.zeros(maxlag + 1)
    p2 = 0.0
    for b in range(4):
        x = (s == b).astype(np.float32); p2 += (x.mean()) ** 2
        f = np.fft.rfft(x, n=N); ac += np.fft.irfft(f * np.conj(f), n=N)[:maxlag + 1]
    ac = ac / (n - np.arange(maxlag + 1)); return (ac - p2).astype(np.float32)


def spec_dist(a, b, lo=20):
    m = min(len(a), len(b))
    if m <= lo + 20: return float('nan')
    x, y = a[lo:m], b[lo:m]
    if x.std() == 0 or y.std() == 0: return float('nan')
    return float((1 - np.corrcoef(x, y)[0, 1]) / 2)


def longest_block(A, B, want_hits=False):
    """longest collinear block of shared KB-mers on one diagonal (posA - posB), consecutive hits <= KB_GAP apart"""
    k = TH['KB']; ca, pa = kmer_codes(A, k); cb, pb = kmer_codes(B, k)
    if not len(ca) or not len(cb): return dict(L=0, ident=float('nan'), cap=0, hits=None)
    o = np.argsort(ca, kind='stable'); ca = ca[o]; pa = pa[o]
    lo = np.searchsorted(ca, cb, 'left'); hi = np.searchsorted(ca, cb, 'right'); c = hi - lo
    cap = TH['KB_CAP']
    while cap > 1 and int(c[(c > 0) & (c <= cap)].sum()) > TH['MAX_HITS']: cap //= 2
    sel = (c > 0) & (c <= cap); lo, c, pbs = lo[sel], c[sel], pb[sel]
    if not len(c): return dict(L=0, ident=float('nan'), cap=cap, hits=None)
    tot = int(c.sum()); rep_b = np.repeat(pbs, c); start = np.repeat(lo - np.concatenate([[0], np.cumsum(c)[:-1]]), c)
    idxa = start + np.arange(tot); posa = pa[idxa]; del start, idxa
    d = posa - rep_b; o = np.lexsort((rep_b, d)); d = d[o]; rb = rep_b[o]; ra = posa[o]
    brk = np.ones(len(d), bool); brk[1:] = (d[1:] != d[:-1]) | ((rb[1:] - rb[:-1]) > TH['KB_GAP'])
    bid = np.cumsum(brk) - 1; first = np.nonzero(brk)[0]; last = np.concatenate([first[1:] - 1, [len(d) - 1]])
    L = rb[last] - rb[first] + k; j = int(np.argmax(L)); n_in = last[j] - first[j] + 1
    ident = min(1.0, (n_in + k - 1) / L[j])                       # share of block positions carried by anchors (identity proxy)
    out = dict(L=int(L[j]), ident=float(ident), cap=cap, hits=None)
    if want_hits:
        if len(ra) > 300000: s_ = np.random.default_rng(1).choice(len(ra), 300000, replace=False); out['hits'] = (ra[s_], rb[s_])
        else: out['hits'] = (ra, rb)
        blocks = sorted(zip((rb[last] - rb[first] + k).tolist(), ra[first].tolist(), rb[first].tolist()), reverse=True)[:5]
        out['top_blocks'] = blocks
    return out


# ---------------------------------------------------------------- inputs
def load_runs():
    R = [r for r in rd(os.path.join(PATHS['arch'], 'level1_runs.tsv'))]
    for r in R:
        r['start0'] = int(r['start0']); r['end'] = int(r['end']); r['bp'] = int(r['bp'])
    return R


def stream_copies(G, runs):
    """copies whose midpoint lies inside a selected run of the same array; per run: list of (start, end, fkey, letter, identity, length)"""
    ori = {}
    for r in rd(os.path.join(PATHS['defs'], G, 'classes_families.tsv')):
        f = r['family']; let = r.get('letter', '')
        bad = ('', 'NA', 'none', 'unsupported', 'unassigned')
        ori[(r['array_id'], r['monomer_class'])] = (f if (f not in bad and not f.startswith('new:')) else None, let if let not in bad else None)
    byc = collections.defaultdict(list)
    for r in runs: byc[r['chrom']].append(r)
    idx = {}
    for c, v in byc.items(): v.sort(key=lambda r: r['start0']); idx[c] = ([r['start0'] for r in v], v)
    acc = collections.defaultdict(list)
    for p in (os.path.join(sc5.out_dir(G), '03_monomer_copies.tsv'), os.path.join(sc5.new_dir(G), '03_monomer_copies.tsv')):
        with open(p, newline='') as fh:
            h = fh.readline().rstrip('\n').split('\t'); ix = {k: i for i, k in enumerate(h)}
            cols = [ix[k] for k in ('array_id', 'chrom', 'genomic_start_0based', 'genomic_end', 'monomer_class', 'best_alignment_identity', 'observed_length_bp')]
            mx = max(cols) + 1
            for l in fh:
                f = l.split('\t', mx); c = f[cols[1]]
                if c not in idx: continue
                s, e = int(f[cols[2]]), int(f[cols[3]]); mid = (s + e) // 2; st, v = idx[c]; i = bisect.bisect_right(st, mid) - 1
                if i < 0: continue
                # nested runs: scan back a few in case an earlier longer run covers the midpoint
                for j in range(i, max(-1, i - 4), -1):
                    r = v[j]
                    if r['start0'] <= mid < r['end'] and r['locus_id'] == f[cols[0]]: break
                else: continue
                try: idt = float(f[cols[5]]); ln = int(f[cols[6]])
                except ValueError: continue
                cl = f[cols[4]]; fam, let = ori.get((f[cols[0]], cl), (None, None))
                fkey = fam if fam else 'class:' + cl
                acc[r['_key']].append((s, e, fkey, let or ('unsupported:' + cl), idt, ln))
        log(G, 'copies streamed from', os.path.basename(os.path.dirname(p)))
    return acc


def load_windows(loci_keys):
    """profile windows of the needed loci: (G, locus) -> dict(start array, track matrix)"""
    W = collections.defaultdict(list)
    with gzip.open(os.path.join(PATHS['arch'], 'profile_windows.tsv.gz'), 'rt') as fh:
        h = fh.readline().rstrip('\n').split('\t'); ix = {k: i for i, k in enumerate(h)}; tj = [ix[t] for t in TRACKS]
        for l in fh:
            f = l.rstrip('\n').split('\t'); k = (f[0], f[1])
            if k not in loci_keys: continue
            try: W[k].append([float(f[ix['window_start0']])] + [float(f[j]) for j in tj])
            except ValueError: continue
    out = {}
    for k, v in W.items():
        a = np.array(v, np.float32); a = a[np.argsort(a[:, 0])]; out[k] = a
    return out


# ---------------------------------------------------------------- per-piece signature object
class Piece:
    def __init__(self, run, a, b, seq, copies, win, locus_norm, s4cap, maxlag):
        self.a, self.b = a, b; minus = run['strand_on_chromosome'] == '-'
        cp = [c for c in copies if a <= (c[0] + c[1]) // 2 < b]
        if minus: cp = cp[::-1]
        conf = [c for c in cp if c[4] >= TH['COPY_MIN_ID']]
        self.n_copies = len(cp); self.n_conf = len(conf)
        self.comp = collections.Counter(c[3] for c in conf); self.fcomp = collections.Counter(c[2] for c in conf)
        self.ids = np.array([c[4] for c in cp], float); self.lens = np.array([c[5] for c in cp], float)
        keys = [c[2] for c in conf]; self.words = words_of(keys); self.words_rev = words_of(keys[::-1])
        s = seq[a - run['start0']: b - run['start0']]
        if minus: s = rc(s)
        if len(s) > TH['SEQ_CAP']: m = (len(s) - TH['SEQ_CAP']) // 2; s = s[m:m + TH['SEQ_CAP']]
        self.mono = max(20, maxlag // TH['MAXLAG_MULT'])
        self.k6 = k6_counts(s); self.k6rc = self.k6[RC6]; self.spec = lag_spectrum(s, maxlag)
        gc = s.count(b'G') + s.count(b'C'); acgt = gc + s.count(b'A') + s.count(b'T'); self.gc = gc / max(1, acgt)
        if len(s) > s4cap: m = (len(s) - s4cap) // 2; self.s4seq = s[m:m + s4cap]
        else: self.s4seq = s
        self.devs = []
        self.win = None
        if win is not None:
            w = win[(win[:, 0] >= a) & (win[:, 0] + TH['WIN'] <= b)].copy()
            med, mad = locus_norm; z = (w[:, 1:] - med) / mad
            if minus: j = TRACKS.index('GC_skew'); w[:, 1 + j] *= -1; z[:, j] *= -1; w = w[::-1]; z = z[::-1]
            self.win = w[:, 1:]; self.wpos = w[:, 0]; self.z = z
        self.len = b - a


def words_of(keys):
    w = collections.Counter()
    for k in (2, 3, 4):
        for i in range(len(keys) - k + 1): w['|'.join(keys[i:i + k])] += 1
    return w


def distances(P, Q):
    """orientation-free: the orientation of Q is the one with the smaller 6-mer JSD; it is then used for S2 words, S4 and S5 (GC skew sign)"""
    d = {}
    f = jsd_arr(P.k6, Q.k6) if P.k6.sum() and Q.k6.sum() else float('nan'); r = jsd_arr(P.k6, Q.k6rc) if P.k6.sum() and Q.k6.sum() else float('nan')
    rev = (r == r) and r < f; d['orientation'] = '-' if rev else '+'
    d['S1_comp_jsd'] = jsd(P.comp, Q.comp); d['S1_id_ks'] = ks(P.ids, Q.ids); d['S1_len_ks'] = ks(P.lens, Q.lens)
    d['S1'] = nanmean([d['S1_comp_jsd'], d['S1_id_ks'], d['S1_len_ks']])
    d['S2_spec'] = spec_dist(P.spec, Q.spec); d['S2_words_jsd'] = jsd(P.words, Q.words_rev if rev else Q.words); d['S2'] = nanmean([d['S2_spec'], d['S2_words_jsd']])
    d['S2_hor_spec'] = spec_dist(P.spec, Q.spec, int(1.5 * P.mono))         # POST HOC (added after the Mac_SAT00307 look): lags >= 1.5 x monomer only
    d['S3'] = r if rev else f
    lb = longest_block(P.s4seq, rc(Q.s4seq) if rev else Q.s4seq); d['S4_block_bp'] = lb['L']; d['S4_block_anchor_share'] = lb['ident']
    d['S4'] = -math.log10(max(lb['L'], 1))                            # no shared block = 0 (largest distance)
    if P.win is not None and Q.win is not None and len(P.win) >= 3 and len(Q.win) >= 3:
        js = TRACKS.index('GC_skew')
        d['S5'] = float(np.mean([ks(P.win[:, j], -Q.win[:, j] if (rev and j == js) else Q.win[:, j]) for j in range(len(TRACKS))]))
    else: d['S5'] = float('nan')
    return d


def pieces_of(run, seq, copies, win, norm, s4cap, maxlag):
    a, b = run['start0'], run['end']; L = b - a
    full = Piece(run, a, b, seq, copies, win, norm, s4cap, maxlag)
    h = [Piece(run, a + i * L // 2, a + (i + 1) * L // 2, seq, copies, win, norm, s4cap, maxlag) for i in range(2)]
    t = [Piece(run, a + i * L // 3, a + (i + 1) * L // 3, seq, copies, win, norm, s4cap, maxlag) for i in range(3)]
    return full, h, t


def pos_values(h, t):
    out = [distances(h[0], h[1])]
    for i, j in ((0, 1), (1, 2), (0, 2)): out.append(distances(t[i], t[j]))
    return out


def pair_inventory(x, y, between):
    """decision AR8: eligibility of one adjacent run pair under the legacy length rule, with its reason, and the assembly gaps between
    the two runs (a physical assembly gap is never a sequence-continuous link: the pair keeps its call, the gap is stated beside it)"""
    short = [f"run{i} {r['bp']} bp" for i, r in ((1, x), (2, y)) if r['bp'] < TH['MIN_RUN_BP']]; gaps = [it for it in between if it.get('kind') == 'GAP']
    return dict(eligible_legacy_rule='no' if short else 'yes',
                eligibility_reason=(f"{' and '.join(short)} < {TH['MIN_RUN_BP']} bp (halves/thirds too short for the legacy rule; adjacency kept)" if short else f"both runs >= {TH['MIN_RUN_BP']} bp"),
                assembly_gaps_between=len(gaps), assembly_gap_bp_between=sum(int(g['end']) - int(g['start0']) for g in gaps),
                link_note='assembly gap between the runs: continuity not shown by sequence' if gaps else '')


def call(d, POS, NEG):
    if d != d: return 'UNRESOLVED', '', '', 'no value'
    POS = [x for x in POS if x == x]; NEG = [x for x in NEG if x == x]
    if len(POS) < 2 or len(NEG) < 3: return 'UNRESOLVED', '', '', f'controls too few (POS- {len(POS)}, NEG- {len(NEG)})'
    ph = max(POS); nl = float(np.percentile(NEG, 5)) if len(NEG) >= 20 else min(NEG)
    if d <= ph and d < nl: c = 'within-array-like'
    elif d >= nl and d > ph: c = 'independent-array-like'
    else: c = 'UNRESOLVED'
    why = 'POS-/NEG- separable' if ph < nl else 'POS-/NEG- overlap'
    return c, ph, nl, why


def combine(calls):
    n_w = sum(c == 'within-array-like' for c in calls); n_i = sum(c == 'independent-array-like' for c in calls)
    if n_w and n_i: return 'MIXED', n_w, n_i
    if n_w >= 3: return 'within-array-like', n_w, n_i
    if n_i >= 3: return 'independent-array-like', n_w, n_i
    return 'UNRESOLVED', n_w, n_i


def locus_norm(win, lo, hi):
    w = win[(win[:, 0] >= lo) & (win[:, 0] + TH['WIN'] <= hi)]
    if len(w) < 10: w = win
    med = np.median(w[:, 1:], axis=0); mad = 1.4826 * np.median(np.abs(w[:, 1:] - med), axis=0) + 1e-3
    return med.astype(np.float32), mad.astype(np.float32)


def events(P, track, sign, locus_start, minus, locus_end):
    """merged windows with sign * z >= SPIKE_Z; returns centres in kb from the locus start (reading direction)"""
    if P.win is None or not len(P.win): return []
    j = TRACKS.index(track); hit = sign * P.z[:, j] >= TH['SPIKE_Z']; pos = P.wpos + TH['WIN'] / 2
    ev = []; cur = None
    for i in np.nonzero(hit)[0]:
        if cur and abs(pos[i] - cur[-1]) <= 2 * TH['STEP']: cur.append(pos[i])
        else:
            if cur: ev.append(cur)
            cur = [pos[i]]
    if cur: ev.append(cur)
    c = [float(np.mean(e)) for e in ev]
    return sorted(((locus_end - x) if minus else (x - locus_start)) / 1e3 for x in c)


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(); ap.add_argument('lane'); ap.add_argument('--locus', default='Mac_SAT00307'); ap.add_argument('--all', action='store_true')
    ap.add_argument('--genomes', nargs='+', default=None); ap.add_argument('--arch', default=''); ap.add_argument('--defs', default=''); a = ap.parse_args()
    PATHS['arch'] = a.arch or sc5.path('arch'); PATHS['defs'] = a.defs or sc5.path('defs_final'); a.genomes = a.genomes or list(sc5.genomes())
    for k, v in PATHS.items():
        if not os.path.isdir(v): sys.exit(f'{k} folder {v} not found (give --{k}, or run from the driver so the settings resolve it)')
    RES = os.path.join(a.lane, 'RESULTS'); os.makedirs(RES, exist_ok=True); rng = random.Random(TH['SEED'])
    R = load_runs(); RUNS = [r for r in R if r['kind'] == 'RUN']
    for i, r in enumerate(RUNS): r['_key'] = i
    LOCI = {(m['genome'], m['locus_id']): m for m in rd(os.path.join(PATHS['arch'], 'loci.tsv'))}
    FAMLEN = {}
    for G in a.genomes:
        for f in rd(os.path.join(PATHS['defs'], G, 'families.tsv')): FAMLEN[(G, f['family'])] = int(f['rep_length_bp'] or 0)
    grp = collections.defaultdict(list)
    for r in RUNS: grp[(r['genome'], r['locus_id'], r['family'])].append(r)
    pairs = []
    for k, v in grp.items():
        if len(v) < 2: continue
        v.sort(key=lambda r: r['start0'])
        for i, (x, y) in enumerate(zip(v, v[1:])): pairs.append((k, x, y, i + 1, len(v)))
    if not a.all: pairs = [p for p in pairs if p[0][1] == a.locus]
    fams = {(p[0][0], p[0][2]) for p in pairs}
    sel = [r for r in RUNS if (r['genome'], r['family']) in fams and r['genome'] in a.genomes]
    pairs = [p for p in pairs if p[0][0] in a.genomes]
    log(f'{len(pairs)} adjacent same-family run pairs; {len(sel)} runs of {len(fams)} families loaded')
    ALLITEMS = collections.defaultdict(list)
    for r in R: ALLITEMS[(r['genome'], r['locus_id'])].append(r)

    out_rows = []; POOL = {G: collections.defaultdict(list) for G in a.genomes}; detail = {}
    for G in a.genomes:
        gsel = [r for r in sel if r['genome'] == G]; gpairs = [p for p in pairs if p[0][0] == G]
        if not gpairs: continue
        COP = stream_copies(G, gsel)
        WIN = load_windows({(G, r['locus_id']) for r in gsel}); log(G, 'profile windows of', len(WIN), 'loci')
        fa = Fasta(satpaths.genome_fasta(sc5.path('func_root', ''), G))
        byfam = collections.defaultdict(list)
        for r in gsel: byfam[r['family']].append(r)
        famorder = sorted({p[0][2] for p in gpairs})
        for fi, fam in enumerate(famorder):
            fruns = [r for r in byfam[fam] if r['bp'] >= TH['MIN_RUN_BP']]
            maxlag = min(TH['MAXLAG_CAP'], TH['MAXLAG_MULT'] * max(FAMLEN.get((G, fam), 200), 20))
            s4cap = TH['S4_CAP_LOCUS'] if not a.all else TH['S4_CAP_ALL']
            cache = {}
            def get(r, need_parts=False):
                key = r['_key']
                if key in cache and (not need_parts or cache[key][1] is not None): return cache[key]
                seq = fa.get(r['chrom'], r['start0'], r['end']); win = WIN.get((G, r['locus_id'])); m = LOCI.get((G, r['locus_id']))
                norm = locus_norm(win, int(m['start0']), int(m['end'])) if (win is not None and m) else None
                if win is None: norm = None
                cp = COP.get(key, [])
                if need_parts: full, h, t = pieces_of(r, seq, cp, win if norm else None, norm, s4cap, maxlag); cache[key] = (full, (h, t))
                else: cache[key] = (Piece(r, r['start0'], r['end'], seq, cp, win if norm else None, norm, s4cap, maxlag), None)
                return cache[key]
            # pooled NEG-: same-family cross-locus run pairs of this family (up to POOL_PER_FAM)
            cross = [(x, y) for i, x in enumerate(fruns) for y in fruns[i + 1:] if x['locus_id'] != y['locus_id']]
            rng.shuffle(cross)
            for x, y in cross[:TH['POOL_PER_FAM'] if a.all else 0]:
                d = distances(get(x)[0], get(y)[0])
                for s in SIGS: POOL[G][s].append(d[s])
            for (k, x, y, ix, nrun) in [p for p in gpairs if p[0][2] == fam]:
                m = LOCI.get((G, k[1]), {}); between = [it for it in ALLITEMS[(G, k[1])] if it['start0'] >= x['end'] and it['end'] <= y['start0']]
                row = dict(genome=G, locus_id=k[1], chrom=x['chrom'], arch_class=x['arch_class'], family=fam, pair_index=f'{ix}/{nrun - 1}',
                           run1=f"{x['start0']}-{x['end']}", run2=f"{y['start0']}-{y['end']}", run1_bp=x['bp'], run2_bp=y['bp'],
                           run1_strand=x['strand_on_chromosome'], run2_strand=y['strand_on_chromosome'], gap_bp=y['start0'] - x['end'],
                           items_between=len(between), run1_level1=x['level1_call'], run2_level1=y['level1_call'],
                           run1_n_classes=x['n_monomer_classes'], run2_n_classes=y['n_monomer_classes'])
                row.update(pair_inventory(x, y, between))                                                         # decision AR8
                if row['eligible_legacy_rule'] == 'no':
                    row.update(combined_call='NOT_TESTED', note=row['eligibility_reason']); out_rows.append(row); continue
                F1, (h1, t1) = get(x, True); F2, (h2, t2) = get(y, True)
                P = pos_values(h1, t1) + pos_values(h2, t2); D = distances(F1, F2)
                others = [r for r in fruns if r['locus_id'] != k[1]]; rng.shuffle(others); others = others[:TH['NEG_K']]
                N = []
                for o in others:
                    O = get(o)[0]; N.append(distances(F1, O)); N.append(distances(F2, O))
                row['neg_runs'] = len(others); calls = []
                for s in SIGS:
                    pv = [p[s] for p in P]; nv = [n[s] for n in N]; basis = 'family'
                    if sum(v == v for v in nv) < 3: nv = None; basis = 'pooled'
                    row[f'{s}_d'] = round(D[s], 4) if D[s] == D[s] else ''
                    row[f'{s}_POS_max'] = round(max([v for v in pv if v == v] or [float('nan')]), 4)
                    row[f'{s}_POS_values'] = ';'.join(f'{v:.4f}' for v in pv)
                    row[f'{s}_NEG_basis'] = basis; row[f'{s}_NEG_values'] = ';'.join(f'{v:.4f}' for v in (nv or []))
                    row[f'_{s}_P'] = pv; row[f'_{s}_N'] = nv; row[f'_{s}_d'] = D[s]
                c_, ph_, nl_, why_ = call(D['S2_hor_spec'], [p['S2_hor_spec'] for p in P], [n['S2_hor_spec'] for n in N])
                row['S2c_hor_spec_posthoc_call'] = c_; row['S2c_hor_spec_POS_max'] = ph_; row['S2c_hor_spec_NEG_low'] = nl_
                for kx in ('S1_comp_jsd', 'S1_id_ks', 'S1_len_ks', 'S2_spec', 'S2_words_jsd', 'S2_hor_spec', 'S4_block_bp', 'S4_block_anchor_share'):
                    row[kx] = round(D[kx], 4) if isinstance(D[kx], float) and D[kx] == D[kx] else D[kx]
                row['run1_GC'] = round(F1.gc, 4); row['run2_GC'] = round(F2.gc, 4)
                row['run1_lag_peak_bp'] = int(np.argmax(F1.spec[100:]) + 100) if len(F1.spec) > 120 else ''
                row['run2_lag_peak_bp'] = int(np.argmax(F2.spec[100:]) + 100) if len(F2.spec) > 120 else ''
                row['run1_composition'] = ';'.join(f'{q}:{n}' for q, n in F1.fcomp.most_common()); row['run2_composition'] = ';'.join(f'{q}:{n}' for q, n in F2.fcomp.most_common())
                out_rows.append(row)
                if k[1] == a.locus and not a.all: detail = dict(row=row, F1=F1, F2=F2, h=(h1, h2), t=(t1, t2), x=x, y=y, P=P, N=N, others=others, fa=fa, COP=COP, WIN=WIN, LOC=m, maxlag=maxlag, get=get, fam=fam)
            cache.clear()
            if (fi + 1) % 10 == 0: log(G, f'{fi + 1}/{len(famorder)} families')
        if a.all:
            # the pooled NEG- (genome) is also kept for the Mac_SAT00307 page
            json.dump({s: POOL[G][s] for s in SIGS}, open(os.path.join(RES, f'pooled_NEG_{G}.json'), 'w'))
    # calls (pooled NEG- filled in after all families of a genome)
    for row in out_rows:
        if row.get('combined_call') == 'NOT_TESTED': continue
        calls = []
        for s in SIGS:
            nv = row[f'_{s}_N']
            if nv is None:
                nv = POOL.get(row['genome'], {}).get(s, [])
                if not a.all:
                    pp = os.path.join(RES, f'pooled_NEG_{row["genome"]}.json')
                    if os.path.exists(pp): nv = json.load(open(pp))[s]
                row[f'{s}_NEG_n'] = len(nv)
            else: row[f'{s}_NEG_n'] = len(nv)
            c, ph, nl, why = call(row[f'_{s}_d'], row[f'_{s}_P'], nv)
            row[f'{s}_NEG_low'] = round(nl, 4) if nl != '' else ''; row[f'{s}_call'] = c; row[f'{s}_note'] = why; calls.append(c)
        cc, nw, ni = combine(calls); row['combined_call'] = cc; row['n_within'] = nw; row['n_independent'] = ni
        row['neg_basis_summary'] = ','.join(sorted({row[f'{s}_NEG_basis'] for s in SIGS}))
    cols = ['genome', 'locus_id', 'chrom', 'arch_class', 'family', 'pair_index', 'run1', 'run2', 'run1_bp', 'run2_bp', 'run1_strand', 'run2_strand', 'gap_bp',
            'items_between', 'assembly_gaps_between', 'assembly_gap_bp_between', 'link_note', 'eligible_legacy_rule', 'eligibility_reason', 'run1_level1', 'run2_level1', 'run1_n_classes', 'run2_n_classes', 'run1_composition', 'run2_composition', 'neg_runs', 'neg_basis_summary']
    for s in SIGS: cols += [f'{s}_d', f'{s}_POS_max', f'{s}_NEG_low', f'{s}_NEG_basis', f'{s}_NEG_n', f'{s}_call', f'{s}_note']
    cols += ['S1_comp_jsd', 'S1_id_ks', 'S1_len_ks', 'S2_spec', 'S2_words_jsd', 'S2_hor_spec', 'S2c_hor_spec_posthoc_call', 'S4_block_bp', 'S4_block_anchor_share', 'run1_GC', 'run2_GC',
             'run1_lag_peak_bp', 'run2_lag_peak_bp', 'n_within', 'n_independent', 'combined_call', 'note']
    cols_v = cols + [f'{s}_{t}_values' for s in SIGS for t in ('POS', 'NEG')]
    name = 'RUN_PAIR_CONCORDANCE_ALL.tsv' if a.all else f'RUN_PAIR_CONCORDANCE_{a.locus}.tsv'
    with open(os.path.join(RES, name), 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(cols_v)
        for r in out_rows: w.writerow([r.get(c, '') for c in cols_v])
    log('wrote', name, len(out_rows), 'rows')
    if detail: locus_detail(a, RES, detail)


def locus_detail(a, RES, D):
    """Mac_SAT00307: composition per unit, shuffled-order NEG-, boundary analysis, spikes/dips, deviation features; json for the figure"""
    x, y, F1, F2 = D['x'], D['y'], D['F1'], D['F2']; m = D['LOC']; lo, hi = int(m['start0']), int(m['end']); rng = np.random.default_rng(7)
    J = dict(row={k: v for k, v in D['row'].items() if not k.startswith('_')}, POS={s: [p[s] for p in D['P']] for s in SIGS}, NEG={s: [n[s] for n in D['N']] for s in SIGS},
             neg_runs=[f"{o['locus_id']} {o['chrom']}:{o['start0']}-{o['end']} ({o['bp']} bp, class {o['arch_class']}, strand {o['strand_on_chromosome']})" for o in D['others']],
             d={s: D['row'][f'_{s}_d'] for s in SIGS})
    for kx in ('S1_comp_jsd', 'S1_id_ks', 'S1_len_ks', 'S2_spec', 'S2_words_jsd', 'S2_hor_spec', 'S4_block_bp'):
        J.setdefault('sub', {})[kx] = dict(d=D['row'][kx], POS=[p[kx] for p in D['P']], NEG=[n[kx] for n in D['N']])
    # composition explained (the "families per unit" labels): same rule as array_architecture.py (confident copies, family or class key)
    J['composition'] = {'run1': dict(F1.fcomp), 'run2': dict(F2.fcomp), 'run1_letters': dict(F1.comp), 'run2_letters': dict(F2.comp)}
    J['halves_composition'] = {f'run{i + 1}_h{j + 1}': dict(D['h'][i][j].fcomp) for i in range(2) for j in range(2)}
    # shuffled copy order (NEG- shuffle) for the ordered signatures: run 2 rebuilt from its copies in random order
    fa = D['fa']; cp2 = sorted(D['COP'].get(y['_key'], [])); seqs = [fa.get(y['chrom'], c[0], c[1]) for c in cp2]
    keys2 = [c[2] for c in cp2 if c[4] >= TH['COPY_MIN_ID']]
    sh = dict(S2_words_jsd=[], S2_spec=[], S4_block_bp=[], S4=[])
    for it in range(20):
        o = rng.permutation(len(seqs)); s = b''.join(seqs[i] for i in o)
        ko = [keys2[i] for i in rng.permutation(len(keys2))]; wd = collections.Counter()
        for k in (2, 3, 4):
            for i in range(len(ko) - k + 1): wd['|'.join(ko[i:i + k])] += 1
        sh['S2_words_jsd'].append(jsd(F1.words, wd)); sp = lag_spectrum(s, D['maxlag']); sh['S2_spec'].append(spec_dist(F1.spec, sp))
        lb = longest_block(F1.s4seq, s); sh['S4_block_bp'].append(lb['L']); sh['S4'].append(-math.log10(max(1, lb['L'])))
    J['shuffle'] = sh
    # shuffled run 2 vs itself as ordered (does order matter): run-2 own words vs shuffled
    # dot plot hits run1 vs run2 and self dot plots
    lb = longest_block(F1.s4seq, F2.s4seq, want_hits=True); J['blocks_12'] = lb['top_blocks']; J['S4_cap'] = lb['cap']
    np.savez_compressed(os.path.join(RES, f'dotplot_hits_{a.locus}.npz'), a=lb['hits'][0].astype(np.int32), b=lb['hits'][1].astype(np.int32))
    J['spec1'] = F1.spec.tolist(); J['spec2'] = F2.spec.tolist()
    J['spec_h'] = [D['h'][i][j].spec.tolist() for i in range(2) for j in range(2)]
    # boundary: class words across the junction (run-1 tail + run-2 head) vs words inside the runs; identity of the copies near each end
    c1 = sorted(D['COP'].get(x['_key'], [])); conf1 = [c for c in c1 if c[4] >= TH['COPY_MIN_ID']]; conf2 = [c for c in cp2 if c[4] >= TH['COPY_MIN_ID']]
    k1 = [c[2] for c in conf1]; k2 = [c[2] for c in conf2]
    inside = collections.Counter()
    for ks_ in (k1, k2):
        for i in range(len(ks_) - 3): inside['|'.join(ks_[i:i + 4])] += 1
    tot = sum(inside.values())
    def wfreq(w): return inside.get('|'.join(w), 0) / tot
    junction = [k1[-j:] + k2[:4 - j] for j in (1, 2, 3)]
    J['junction_words'] = [dict(word='|'.join(w), freq_inside=wfreq(w)) for w in junction]
    # POS-: words at random cut points inside run 1 (they are inside words by definition: share found = 1); NEG-: run-1 tail + random run-2 positions
    negf = []
    for i in range(200):
        p = int(rng.integers(0, len(k2) - 4)); negf.append(np.mean([wfreq(k1[-j:] + k2[p:p + 4 - j]) > 0 for j in (1, 2, 3)]))
    J['junction_found_share'] = float(np.mean([wfreq(w) > 0 for w in junction])); J['junction_NEG_random_head_found_share'] = negf
    J['last_classes_run1'] = k1[-8:]; J['first_classes_run2'] = k2[:8]; J['first_classes_run1'] = k1[:8]; J['last_classes_run2'] = k2[-8:]
    def idend(cps, first):
        v = [c[4] for c in (cps[:10] if first else cps[-10:])]; return float(np.mean(v)) if v else float('nan')
    J['end_identity'] = dict(run1_start=idend(c1, True), run1_end=idend(c1, False), run2_start=idend(cp2, True), run2_end=idend(cp2, False),
                             run1_all=float(np.mean([c[4] for c in c1])), run2_all=float(np.mean([c[4] for c in cp2])))
    J['copy_tracks'] = dict(run1=[(c[0], c[2], c[4]) for c in c1], run2=[(c[0], c[2], c[4]) for c in cp2])
    # 2-kb end windows: run-1 last 2 kb vs every 2-kb window of run 2 (6-mer JSD); rank of the run-2 first window
    def k6w(s): return k6_counts(s)
    s1 = fa.get(x['chrom'], x['start0'], x['end']); s2 = fa.get(y['chrom'], y['start0'], y['end'])
    e1 = k6w(s1[-2000:]); ws = [k6w(s2[i:i + 2000]) for i in range(0, len(s2) - 2000, 1000)]; dd = [jsd_arr(e1, w) for w in ws]
    J['end1_vs_run2_windows'] = dd
    b2 = k6w(s2[:2000]); ws1 = [k6w(s1[i:i + 2000]) for i in range(0, len(s1) - 2000, 1000)]; J['start2_vs_run1_windows'] = [jsd_arr(b2, w) for w in ws1]
    # label-free profile: spikes / dips (robust z inside the locus, gallery definition) and deviation features
    minus = False
    def ev(P, tr, sg): return events(P, tr, sg, lo, minus, hi)
    J['spikes'] = {}
    for nm, P in (('run1', F1), ('run2', F2)):
        J['spikes'][nm] = dict(simple_up=ev(P, 'simple_share', 1), simple_down=ev(P, 'simple_share', -1), period_dip=ev(P, 'period_strength', -1),
                               period_up=ev(P, 'period_strength', 1), GC_up=ev(P, 'GC', 1), entropy_down=ev(P, 'entropy3', -1),
                               n_windows=int(len(P.win)), kb=P.len / 1e3)
    # spike/dip event rates for POS- (halves, thirds) and NEG- (other-locus runs)
    def rate(P):
        n = sum(len(events(P, tr, sg, lo, False, hi)) for tr, sg in (('simple_share', 1), ('period_strength', -1)))
        return n / max(P.len / 1e4, 1e-9)
    r1, r2 = rate(F1), rate(F2); posr = []
    for i in range(2):
        hh, tt = D['h'][i], D['t'][i]; posr.append(abs(rate(hh[0]) - rate(hh[1])))
        for u, v in ((0, 1), (1, 2), (0, 2)): posr.append(abs(rate(tt[u]) - rate(tt[v])))
    negr = []
    for o in D['others']:
        O = D['get'](o)[0]; ro = rate(O); negr += [abs(r1 - ro), abs(r2 - ro)]
    J['S5b'] = dict(d=abs(r1 - r2), rate1=r1, rate2=r2, POS=posr, NEG=negr, call=call(abs(r1 - r2), posr, negr))
    # local period (profile column of array_profiles.py) per run
    devs = [d for d in rd(os.path.join(PATHS['arch'], 'deviation_features.tsv')) if d['genome'] == x['genome'] and d['locus_id'] == a.locus]
    J['deviation_features'] = [(int(d['start0']), int(d['end']), d['feature'], d['where'], d['overlapping_item']) for d in devs]
    def devsum(rn):
        v = sorted((int(d['start0']), int(d['end'])) for d in devs if d['where'] == 'in tandem run' and int(d['start0']) >= rn['start0'] and int(d['end']) <= rn['end'])
        if not v: return {}
        L = [b - a_ for a_, b in v]; gaps = [v[i + 1][0] - v[i][1] for i in range(len(v) - 1)]; st = [v[i + 1][0] - v[i][0] for i in range(len(v) - 1)]
        return dict(n=len(v), per_10kb=len(v) / (rn['bp'] / 1e4), median_len=float(np.median(L)), median_gap=float(np.median(gaps)) if gaps else None,
                    median_start_spacing=float(np.median(st)) if st else None, covered_share=sum(L) / rn['bp'])
    J['dev_summary'] = dict(run1=devsum(x), run2=devsum(y))
    # deviation-feature rate (features 'in tandem run' per 10 kb, and median feature length) with POS- / NEG-
    DV = collections.defaultdict(list)
    for d in rd(os.path.join(PATHS['arch'], 'deviation_features.tsv')):
        if d['genome'] == x['genome'] and d['where'] == 'in tandem run': DV[d['locus_id']].append((int(d['start0']), int(d['end'])))
    def dstat(loc, a_, b_):
        v = [(u, w) for u, w in DV.get(loc, []) if u >= a_ and w <= b_]; return len(v) / ((b_ - a_) / 1e4), (float(np.median([w - u for u, w in v])) if v else 0.0)
    def dd_(p, q): return abs(p[0] - q[0]) + abs(p[1] - q[1]) / 1e3          # features per 10 kb + median length in kb
    def pcs(r):
        L = r['end'] - r['start0']; a_ = r['start0']
        return [(a_ + i * L // 2, a_ + (i + 1) * L // 2) for i in range(2)], [(a_ + i * L // 3, a_ + (i + 1) * L // 3) for i in range(3)]
    posd = []
    for r in (x, y):
        hh, tt = pcs(r); posd.append(dd_(dstat(a.locus, *hh[0]), dstat(a.locus, *hh[1])))
        for u, v in ((0, 1), (1, 2), (0, 2)): posd.append(dd_(dstat(a.locus, *tt[u]), dstat(a.locus, *tt[v])))
    s1_, s2_ = dstat(a.locus, x['start0'], x['end']), dstat(a.locus, y['start0'], y['end']); negd = []
    for o in D['others']:
        so = dstat(o['locus_id'], o['start0'], o['end']); negd += [dd_(s1_, so), dd_(s2_, so)]
    J['S5c'] = dict(d=dd_(s1_, s2_), run1=s1_, run2=s2_, POS=posd, NEG=negd, NEG_runs=[dstat(o['locus_id'], o['start0'], o['end']) for o in D['others']], call=call(dd_(s1_, s2_), posd, negd))
    # HOR period candidates: lag-spectrum peaks above 1.5 x monomer
    def peaks(sp, mono=177):
        sp = np.asarray(sp); lo_ = int(1.5 * mono); v = sp[lo_:]; o = np.argsort(v)[::-1]; out = []
        for i in o:
            if all(abs(i + lo_ - q) > 30 for q, _ in out): out.append((int(i + lo_), float(v[i])))
            if len(out) == 5: break
        return out
    J['hor_peaks'] = dict(run1=peaks(F1.spec), run2=peaks(F2.spec), run1_h1=peaks(D['h'][0][0].spec), run1_h2=peaks(D['h'][0][1].spec), run2_h1=peaks(D['h'][1][0].spec), run2_h2=peaks(D['h'][1][1].spec))
    # profile tracks of the whole locus for the boundary panels
    win = D['WIN'][(x['genome'], a.locus)]; J['locus_windows'] = win.tolist(); J['locus'] = dict(start0=lo, end=hi, chrom=x['chrom'])
    J['other_items'] = [(it['start0'], it['end'], it['kind'], it['name'], it['feature_class']) for it in rd(os.path.join(PATHS['arch'], 'level1_runs.tsv')) if it['locus_id'] == a.locus]
    json.dump(J, open(os.path.join(RES, f'detail_{a.locus}.json'), 'w'), default=lambda o: o.tolist() if hasattr(o, 'tolist') else str(o))
    log('detail written')


if __name__ == '__main__':
    main()
