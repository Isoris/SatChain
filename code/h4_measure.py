"""h4_measure.py (2026-11-21; H4 lane 'E-family x repeat-substrate association', measurement step).
For every E-survey occurrence (extras/e_survey_2026-11-20/occurrences.tsv.gz; 94 element families, both genomes, both strands,
independent of SatChain annotation) the two flanks are read from the genome, the E sequence itself EXCLUDED: 200 bp on each side,
read outward from the element edge. Each side is classified:
  motif:(X)n   immediate tract (starts <= 8 bp from the edge) of a primitive 1-6 bp motif, X-drop extension (+1 / -3, drop 8),
               length >= 12 bp, lag-identity purity >= 0.80; canonical motif name ((GT)n = (AC)n; min rotation of both strands).
  mini         minisatellite unit 7-99 bp from a direct period scan (lag identity seed >= 80 % within 20 bp of the edge, X-drop
               +1 / -2, drop 12, purity >= 0.75, >= 2 copies), or a detector stretch (underdetected_2026-11-20, primitive >= 10 bp)
               overlapping the flank. A unit whose region is >= 85 % explained by a 1-6 bp motif (lag-q identity, q <= 6) is a
               PRIMITIVE MULTIPLE and is not called a minisatellite. Units are clustered into unit families in h4_analyse.py.
  complex      no qualifying tract, but the first 60 bp are low complexity (>= 50 % covered by perfect 1-6 bp runs >= 8 bp, or
               >= 85 % two bases).
  none         otherwise.
Upstream / downstream are relative to the element strand. Per occurrence: simple-sequence density = share of +-1 kb (21 x 100-bp
bins) covered by perfect 1-6 bp tracts >= 12 bp (genome-wide scan below), used to match random positions.
Also: a genome-wide perfect-tract scan (1-6 bp, >= 12 bp) gives the genome abundance of every canonical motif (bp, tracts), and a
pool of random positions (NEG-, 150 per chromosome x density class, pseudo-element 25 bp) is classified the same way.
Inputs: genome FASTA F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa; detector stretches
extras/underdetected_2026-11-20/detector_scan_{G}.tsv.gz; compounds_v3 regions (flag only).
Outputs (extras/hypotheses_2026-11-21/H4_E_substrate/RESULTS/): {G}_flanks.tsv.gz, {G}_pool.tsv.gz, {G}_genome_motifs.tsv
usage: python -E -P h4_measure.py   (no arguments; both genomes)"""
import sys, os, gzip, time
import numpy as np
import pandas as pd
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import io
V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'; EX = f'{V9}/extras'
R = f'{EX}/hypotheses_2026-11-21/H4_E_substrate/RESULTS'
FA = 'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa'
W = 200; BIN = 100; HALF = 10; CHUNK = 15000; KPOOL = 150
DEDGES = np.array([0, 0.0001, 0.01, 0.03, 0.06, 0.12, 0.25, 0.45, 0.7, 1.01])
LUT = np.full(256, 4, np.uint8)
for i, c in enumerate('ACGT'): LUT[ord(c)] = i; LUT[ord(c.lower())] = i
BASES = 'ACGTN'; COMPL = str.maketrans('ACGT', 'TGCA')
rng = np.random.default_rng(20261121)
_canon = {}


def primitive(m):
    n = len(m)
    for q in range(1, n):
        if n % q == 0 and m[:q] * (n // q) == m: return m[:q]
    return m


def canon(m):
    """canonical motif: primitive unit, then the lexicographically smallest rotation of it and of its reverse complement"""
    if m in _canon: return _canon[m]
    p = primitive(m); rc = p.translate(COMPL)[::-1]
    c = min([p[i:] + p[:i] for i in range(len(p))] + [rc[i:] + rc[:i] for i in range(len(rc))]); _canon[m] = c; return c


def chrom_codes(fa, chrom):
    s = fa.get(chrom, 0, fa.idx[chrom][0]); return LUT[np.frombuffer(s.encode(), np.uint8)]


def genome_tracts(s):
    """perfect tracts of primitive 1-6 bp motifs >= 12 bp. returns list of (start, end, canonical motif) arrays + coverage bool"""
    n = len(s); cov = np.zeros(n, bool); out = []
    for p in range(1, 7):
        M = (s[:-p] == s[p:]) & (s[:-p] < 4)
        d = np.diff(np.concatenate(([0], M.view(np.int8), [0])))
        st = np.flatnonzero(d == 1); en = np.flatnonzero(d == -1); del d, M
        keep = (en - st) >= (12 - p); st = st[keep]; en = en[keep] + p
        if not len(st): continue
        code = np.zeros(len(st), np.int64)
        for j in range(p): code = code * 5 + s[st + j]
        uq, inv = np.unique(code, return_inverse=True); names = []
        for u in uq:
            b = []; x = int(u)
            for _ in range(p): b.append(BASES[x % 5]); x //= 5
            m = ''.join(b[::-1]); names.append(canon(m) if len(primitive(m)) == p and 'N' not in m else '')
        names = np.array(names, object)[inv]; ok = names != ''
        st, en, names = st[ok], en[ok], names[ok]
        for a, b in zip(st, en): cov[a:b] = True
        out.append(pd.DataFrame({'start': st, 'end': en, 'motif': names}))
    return (pd.concat(out) if out else pd.DataFrame(columns=['start', 'end', 'motif'])), cov


def side_matrix(s, edge, outward_left):
    """n x W codes read outward from the edge (left side: edge = start0, reading start0-1, start0-2, ...)"""
    off = np.arange(W)
    idx = (edge[:, None] - 1 - off[None, :]) if outward_left else (edge[:, None] + off[None, :])
    bad = (idx < 0) | (idx >= len(s)); idx = np.clip(idx, 0, len(s) - 1); S = s[idx]; S[bad] = 4; return S


def cums(M):
    C = np.zeros((M.shape[0], M.shape[1] + 1), np.int16); np.cumsum(M, 1, out=C[:, 1:]); return C


def xdrop(M, C, o, has, mis, drop):
    n, w = M.shape; ar = np.arange(w)[None, :]
    sc = np.where(M, 1, -mis).astype(np.int16); sc[ar < o[:, None]] = 0
    cs = np.cumsum(sc, 1, dtype=np.int16); rm = np.maximum.accumulate(cs, 1); dr = (rm - cs) > drop
    cut = np.where(dr.any(1), dr.argmax(1), w); cs = np.where(ar < cut[:, None], cs, -30000)
    end = cs.argmax(1) + 1; end = np.maximum(end, o + 1); r = np.arange(n)
    span = end - o; mt = C[r, end] - C[r, o]; pur = mt / np.maximum(span, 1)
    span[~has] = 0; pur[~has] = 0; return span, pur


def classify_sides(S):
    """returns dict of arrays for one block of sides"""
    n = S.shape[0]; r = np.arange(n); res = {}
    best_L = np.zeros(n, int); best_p = np.zeros(n, int); best_o = np.zeros(n, int); best_pur = np.zeros(n)
    Cq = {}; Mq = {}
    cov60 = np.zeros((n, 60), bool)
    for p in range(1, 7):
        M = (S[:, :-p] == S[:, p:]) & (S[:, :-p] < 4); C = cums(M); Cq[p] = C
        sd = max(6, p + 2); win = C[:, sd:sd + 9] - C[:, 0:9]; ok = win == sd; has = ok.any(1); o = ok.argmax(1)
        span, pur = xdrop(M, C, o, has, 3, 8); L = span + p
        # primitive check of the seed unit
        unit = S[r[:, None], (o[:, None] + np.arange(p)[None, :])]
        if p > 1:
            prim = np.ones(n, bool)
            for q in range(1, p):
                if p % q == 0: prim &= ~np.all(unit == np.roll(unit, q, 1), 1)
            has &= prim
        good = has & (L >= 12) & (pur >= 0.80)
        upd = good & ((best_L == 0) | (L > best_L / 0.9))
        best_L = np.where(upd, L, best_L); best_p = np.where(upd, p, best_p); best_o = np.where(upd, o, best_o)
        best_pur = np.where(upd, pur, best_pur)
        if 'unit%d' % p not in res: res['unit%d' % p] = unit
        # coverage of the first 60 bp by perfect runs >= 8 bp
        k = max(8 - p, p)  # perfect run >= max(8, 2p) bp
        if k >= 1:
            Rr = (C[:, k:61 - p] - C[:, :61 - p - k]) == k if 61 - p - k > 0 else None
            if Rr is not None:
                for j in range(Rr.shape[1]): cov60[:, j:min(60, j + k + p)] |= Rr[:, j:j + 1]
    motif = np.array([''] * n, object)
    sel = np.flatnonzero(best_L > 0)
    for i in sel:
        p = best_p[i]; u = ''.join(BASES[x] for x in S[i, best_o[i]:best_o[i] + p]); motif[i] = canon(u) if 'N' not in u else ''
    res.update(micro_motif=motif, micro_len=best_L, micro_purity=np.round(best_pur, 3), micro_offset=best_o)
    # minisatellite / longer-period scan
    mini_p = np.zeros(n, int); mini_o = np.zeros(n, int); mini_L = np.zeros(n, int); mini_pur = np.zeros(n); primmult = np.zeros(n, bool)
    for p in range(7, 100):
        M = (S[:, :-p] == S[:, p:]) & (S[:, :-p] < 4); C = cums(M)
        ws = max(10, min(p, 20)); win = C[:, ws:ws + 21] - C[:, 0:21]; ok = win >= 0.8 * ws
        has = ok.any(1) & (mini_p == 0); o = ok.argmax(1)
        if not has.any(): continue
        span, pur = xdrop(M, C, o, has, 2, 12); L = span + p
        good = has & (pur >= 0.75) & (span >= max(p, 20)) & (L >= 2 * p)
        if not good.any(): continue
        gi = np.flatnonzero(good); a = o[gi]; b = np.minimum(o[gi] + span[gi], W - 7)
        pm = np.zeros(len(gi), bool)
        for q in range(1, 7):
            idq = (Cq[q][gi, b] - Cq[q][gi, a]) / np.maximum(b - a, 1); pm |= idq >= 0.85
        primmult[gi[pm]] = True
        gt = gi[~pm]; mini_p[gt] = p; mini_o[gt] = o[gt]; mini_L[gt] = L[gt]; mini_pur[gt] = pur[gt]
    mu = np.array([''] * n, object)
    for i in np.flatnonzero(mini_p > 0):
        u = ''.join(BASES[x] for x in S[i, mini_o[i]:mini_o[i] + mini_p[i]]); mu[i] = u
    res.update(mini_period=mini_p, mini_offset=mini_o, mini_len=mini_L, mini_purity=np.round(mini_pur, 3), mini_unit=mu,
               primitive_multiple_seen=primmult)
    # low complexity of the first 60 bp
    f60 = S[:, :60]; cnt = np.stack([(f60 == b).sum(1) for b in range(4)], 1); cnt.sort(1)
    two = (cnt[:, 2] + cnt[:, 3]) / np.maximum(cnt.sum(1), 1)
    res['cov60'] = np.round(cov60.mean(1), 3); res['two_base60'] = np.round(two, 3)
    res['complex'] = (res['cov60'] >= 0.5) | (two >= 0.85)
    for p in range(1, 7): res.pop('unit%d' % p, None)
    return res


def det_overlap(det, chrom, a, b):
    """detector stretch (primitive >= 10 bp) overlapping [a, b): unit, primitive_bp, class (longest overlap of two candidates)"""
    d = det.get(chrom)
    nU = np.array([''] * len(a), object); nP = np.zeros(len(a), int)
    if d is None: return nU, nP
    st, en, pb, un = d; i = np.searchsorted(st, b) - 1
    for k in (0, 1):
        j = np.clip(i - k, 0, len(st) - 1); ov = (i - k >= 0) & (en[j] > a) & (st[j] < b)
        take = ov & (nP == 0); nU[take] = un[j[take]]; nP[take] = pb[j[take]]
    return nU, nP


def unit_primitive_multiple(u):
    if not u: return False
    a = np.frombuffer(u.encode(), np.uint8)
    for q in range(1, 7):
        if len(a) > q and (a == np.roll(a, q)).mean() >= 0.85: return True
    return False


def side_class(res, dU, dP, j):
    if res['micro_len'][j] > 0 and res['micro_motif'][j]: return 'motif:(%s)n' % res['micro_motif'][j]
    if res['mini_period'][j] > 0: return 'mini'
    if dP[j] >= 10 and not unit_primitive_multiple(dU[j]): return 'mini'
    if res['complex'][j] or res['primitive_multiple_seen'][j]: return 'complex'
    return 'none'


def classify_positions(s, chrom, start0, end, strand, det):
    """both sides for a set of positions on one chromosome; returns DataFrame (up/down relative to strand)"""
    rows = []
    for c0 in range(0, len(start0), CHUNK):
        sl = slice(c0, c0 + CHUNK); st = start0[sl]; en = end[sl]; sd = strand[sl]
        out = {}
        for side, left in (('L', True), ('R', False)):
            S = side_matrix(s, st if left else en, left); res = classify_sides(S)
            a = (st - W) if left else en; b = st if left else (en + W)
            dU, dP = det_overlap(det, chrom, a, b)
            cls = np.array([side_class(res, dU, dP, j) for j in range(len(st))], object)
            out[side] = (res, dU, dP, cls)
        df = {}
        minus = (sd == '-')
        for tag, (A, B) in (('up', ('L', 'R')), ('down', ('R', 'L'))):
            for key in ('micro_motif', 'micro_len', 'micro_purity', 'micro_offset', 'mini_period', 'mini_len', 'mini_purity',
                        'mini_unit', 'primitive_multiple_seen', 'cov60', 'two_base60'):
                x = out[A][0][key]; y = out[B][0][key]; df[f'{tag}_{key}'] = np.where(minus, y, x)
            df[f'{tag}_det_unit'] = np.where(minus, out[B][1], out[A][1]); df[f'{tag}_det_primitive_bp'] = np.where(minus, out[B][2], out[A][2])
            df[f'{tag}_class'] = np.where(minus, out[B][3], out[A][3])
        rows.append(pd.DataFrame(df))
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()


def load_det(G):
    d = pd.read_csv(f'{EX}/underdetected_2026-11-20/detector_scan_{G}.tsv.gz', sep='\t', usecols=['chrom', 'start', 'end', 'primitive_bp', 'unit'])
    d = d[d.primitive_bp >= 10].sort_values(['chrom', 'start'])
    return {c: (g.start.values, g.end.values, g.primitive_bp.values, g.unit.astype(str).values) for c, g in d.groupby('chrom')}


def run(G):
    t0 = time.time(); fa = io.Fasta(FA.format(G=G)); det = load_det(G)
    occ = pd.read_csv(f'{EX}/e_survey_2026-11-20/occurrences.tsv.gz', sep='\t', low_memory=False,
                      usecols=['genome', 'element', 'chrom', 'start0', 'end', 'strand', 'edits', 'class', 'matched_sequence_element_orientation',
                               'primary_context', 'own_compound', 'simple_motifs', 'v49_run_family', 'in_tandem_region', 'TE_class'])
    occ['occ_id'] = np.arange(len(occ)); occ = occ[occ.genome == G].copy()
    reg = pd.read_csv(f'{EX}/compounds_v3/{G}_regions.tsv', sep='\t')
    motifs_all = []; flank_parts = []; pool_parts = []
    for chrom in fa.idx:
        s = chrom_codes(fa, chrom); tr, cov = genome_tracts(s)
        g = tr.assign(len=tr.end - tr.start, l20=(tr.end - tr.start) >= 20).groupby('motif').agg(tracts=('len', 'size'), bp=('len', 'sum'), tracts_20=('l20', 'sum')).reset_index()
        g['chrom'] = chrom; motifs_all.append(g)
        nb = len(s) // BIN; bins = cov[:nb * BIN].reshape(nb, BIN).sum(1); valid = (s[:nb * BIN].reshape(nb, BIN) < 4).mean(1) > 0.9
        cb = np.concatenate(([0], np.cumsum(bins))); lo = np.clip(np.arange(nb) - HALF, 0, nb); hi = np.clip(np.arange(nb) + HALF + 1, 0, nb)
        dens = (cb[hi] - cb[lo]) / ((hi - lo) * BIN); dcls = np.digitize(dens, DEDGES[1:-1])
        del cov
        o = occ[occ.chrom == chrom]
        if len(o):
            st = o.start0.values.astype(np.int64); en = o.end.values.astype(np.int64)
            f = classify_positions(s, chrom, st, en, o.strand.values, det)
            mid = np.clip(((st + en) // 2) // BIN, 0, nb - 1); f['density'] = np.round(dens[mid], 4); f['density_class'] = dcls[mid]
            rr = reg[reg.chrom == chrom]; inreg = np.array([''] * len(o), object)
            if len(rr):
                rs = rr.start0.values; re_ = rr.end.values; rm = rr.motif.values; order = np.argsort(rs); rs, re_, rm = rs[order], re_[order], rm[order]
                m2 = (st + en) // 2; i = np.searchsorted(rs, m2, 'right') - 1; okr = (i >= 0) & (re_[np.clip(i, 0, None)] > m2)
                inreg[okr] = rm[i[okr]]
            f['in_v3_region_motif'] = inreg
            f.index = o.index; flank_parts.append(pd.concat([o, f], axis=1))
        # NEG- pool: KPOOL random 100-bp bins per density class, uniform within the class
        ps = []; pc = []
        for k in range(len(DEDGES) - 1):
            cand = np.flatnonzero((dcls == k) & valid & (np.arange(nb) > 3) & (np.arange(nb) < nb - 4))
            if len(cand) == 0: continue
            pick = rng.choice(cand, min(KPOOL, len(cand)), replace=False); ps.append(pick * BIN + rng.integers(0, BIN - 25, len(pick))); pc.append(np.full(len(pick), k))
        if ps:
            pst = np.concatenate(ps).astype(np.int64); pcl = np.concatenate(pc); pen = pst + 25
            pf = classify_positions(s, chrom, pst, pen, np.array(['+'] * len(pst)), det)
            pf.insert(0, 'density_class', pcl); pf.insert(0, 'density', np.round(dens[np.clip(pst // BIN, 0, nb - 1)], 4))
            pf.insert(0, 'start0', pst); pf.insert(0, 'chrom', chrom); pool_parts.append(pf)
        print(G, chrom, len(s), 'occ', len(o), 'pool', len(pst) if ps else 0, f'{time.time() - t0:.0f}s', flush=True)
        del s
    pd.concat(flank_parts).sort_values('occ_id').to_csv(f'{R}/{G}_flanks.tsv.gz', sep='\t', index=False)
    pd.concat(pool_parts).to_csv(f'{R}/{G}_pool.tsv.gz', sep='\t', index=False)
    m = pd.concat(motifs_all); m.to_csv(f'{R}/{G}_genome_motifs_by_chrom.tsv', sep='\t', index=False)
    m.groupby('motif')[['tracts', 'bp', 'tracts_20']].sum().reset_index().sort_values('bp', ascending=False).to_csv(f'{R}/{G}_genome_motifs.tsv', sep='\t', index=False)
    print(G, 'done', f'{time.time() - t0:.0f}s', flush=True)


if __name__ == '__main__':
    gens = sys.argv[1:] or ['Gar', 'Mac']
    if gens == ['test']:
        # quick self-test on synthetic sides
        def enc(x): return LUT[np.frombuffer(x.encode(), np.uint8)]
        r0 = np.random.default_rng(1)
        def rnd(n): return ''.join('ACGT'[i] for i in r0.integers(0, 4, n))
        tests = {'AC': 'AC' * 120, 'AG': 'GA' * 120, 'AAT': 'AAT' * 80, 'mini30': (rnd(30)) * 8, 'acmult': ('ACACACACACAC') * 20, 'rand': rnd(240)}
        S = np.stack([enc(v[:W]) for v in tests.values()]); res = classify_sides(S)
        for i, k in enumerate(tests):
            print(k, res['micro_motif'][i], res['micro_len'][i], res['micro_purity'][i], res['mini_period'][i], res['primitive_multiple_seen'][i], res['complex'][i])
        sys.exit()
    for G in gens: run(G)
