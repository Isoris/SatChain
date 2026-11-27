#!/usr/bin/env python3
"""ui_measure.py (2026-11-21): measure the sequences behind the incompletely characterised interruption nodes of the SatChain v4.9
coarse feature-association graph (architecture_v49/features.tsv, coarse INT rows; read-only audit, v4.9 provisional pending v4.9b).

Sets (column 'set'):
  FOCUS     coarse INT rows whose graph node is unannotated|none, unannotated|TE_x (TE cover < 0.5 of the interruption),
            other:intron|none or other:exon_CDS|none
  BG-int    every other coarse INT row (TE_insertion, missed_TE_54, other:*|TE_x, SSR, ncRNA; assembly gaps skipped)
  BG-local  one genomic window per FOCUS interruption (<= 5 kb), same length, 5-50 kb outside the locus, no catalogue run inside
  NEG-shuf  dinucleotide-shuffled copy of every FOCUS sequence <= 5 kb (Altschul-Erickson), fixed seed
Per sequence: GC, dinucleotide entropy (bits, max 4; 100-bp windows step 50, whole sequence if < 100 bp), share in 1-6 bp primitive
tandem stretches (match runs >= max(8, 2p) at lag p) + canonical motif, best period (lags 1-500, first 5 kb; tandem = match >= 0.75
and >= 3 copies), identity to the adjacent satellite run (edlib HW, interruption <= 3 kb as query inside the 3 kb of run next to it,
both strands; only >= 50 bp), and by coordinates: EDTA cover (all features except repeat_region / TSD / LTR parts; no intrinsic-label
filter, the graph's TE_frac with that filter is kept as TE_frac_graph), provisional E-element cover (compounds_v4 element copies with
status 'element' + e_survey real elements' occurrences), independent tandem detector cover (detector_scan, stretches >= 300 bp),
cover by catalogue runs of any family (59_catalogue).
Similarity links (per set): single linkage at >= 80 % identity over the shorter sequence, length ratio >= 0.5, edlib HW (shorter
inside longer), both strands. Sequences < 200 bp: all against all; >= 100 bp: candidates from canonical 13-mers (1/4 hash-sampled,
13-mers in > 40 sequences dropped as low-complexity) with >= 3 shared and >= 20 % of the shorter one's sampled k-mers; shorter
> 5 kb linked on k-mer containment >= 0.5 alone. Extra link type 'TEsim' (no length-ratio rule): FOCUS <= 5 kb contained at >= 80 %
identity in a TE_insertion / missed_TE_54 interruption (similarity to annotated TE fragments in the same arrays).
Outputs (work/): ui_seqs_2026-11-21.tsv, ui_links_2026-11-21.tsv; FASTA_unknown_interruptions_2026-11-21.fa (FOCUS sequences).
usage: python -E -P ui_measure.py
"""
import sys, os, csv, gzip, collections, random, math, bisect, time
import numpy as np, edlib
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import seq as sq
csv.field_size_limit(1 << 30)
V49 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'; ARCH = V49 + '/architecture_v49'; EX = V49 + '/extras'
OUT = EX + '/unknown_interruptions_2026-11-21'; WORK = OUT + '/work'; DATE = '2026-11-21'
FUNC = 'F:/data/fClaHyb_func_annotation_v1.0'
FOCUS_NODES = {'unannotated|none', 'other:intron|none', 'other:exon_CDS|none'}
T0 = time.time()
def log(*x): print(f'[{time.time() - T0:7.1f}s]', *x, flush=True)
def rd(p):
    fh = gzip.open(p, 'rt') if p.endswith('.gz') else open(p, newline='')
    return csv.DictReader(fh, delimiter='\t')


class Fa:
    def __init__(s, p):
        s.fh = open(p, 'rb'); s.idx = {}
        for l in open(p + '.fai'):
            f = l.split('\t'); s.idx[f[0]] = tuple(int(x) for x in f[1:5])
    def get(s, c, a, b):
        L, off, lb, lB = s.idx[c]; a = max(0, a); b = min(L, b)
        if b <= a: return ''
        s0 = off + (a // lb) * lB + a % lb; s1 = off + (b // lb) * lB + b % lb
        s.fh.seek(s0); return s.fh.read(s1 - s0).replace(b'\n', b'').replace(b'\r', b'').decode().upper()


class IV:
    def __init__(s): s.d = collections.defaultdict(list)
    def add(s, c, a, b, p=None): s.d[c].append((a, b, p))
    def build(s):
        s.st = {}; s.ml = {}
        for c, v in s.d.items(): v.sort(key=lambda x: x[0]); s.st[c] = [x[0] for x in v]; s.ml[c] = max(x[1] - x[0] for x in v)
        return s
    def q(s, c, a, b):
        v = s.d.get(c)
        if not v: return []
        i = bisect.bisect_left(s.st[c], a - s.ml[c]); out = []
        while i < len(v) and v[i][0] < b:
            if v[i][1] > a: out.append(v[i])
            i += 1
        return out


def cov(h, a, b):
    t = 0; ce = a
    for s_, e_ in sorted((max(a, x[0]), min(b, x[1])) for x in h):
        if e_ > ce: t += e_ - max(s_, ce); ce = e_
    return t


LUT = np.full(256, 4, np.uint8)
for i, c in enumerate(b'ACGT'): LUT[c] = i
def codes(s): return LUT[np.frombuffer(s.encode(), np.uint8)]


def dient(s):
    ws = [s] if len(s) < 100 else [s[i:i + 100] for i in range(0, len(s) - 99, 50)]
    out = []
    for w in ws:
        c = collections.Counter(w[i:i + 2] for i in range(len(w) - 1)); n = sum(v for k, v in c.items() if 'N' not in k)
        out.append(-sum(v / n * math.log2(v / n) for k, v in c.items() if 'N' not in k) if n else 0.0)
    return float(np.mean(out)), float(np.min(out))


def canon(m):
    r = sq.rc(m); return min([m[i:] + m[:i] for i in range(len(m))] + [r[i:] + r[:i] for i in range(len(r))])


def prim(s):
    a = codes(s); L = len(a); tot = np.zeros(L, bool); best = (0, 0.0, '')
    for p in range(1, 7):
        if L <= 2 * p: break
        eq = np.concatenate([(a[:-p] == a[p:]) & (a[:-p] < 4), [False] * p]).astype(np.int8)
        d = np.diff(np.concatenate([[0], eq, [0]])); st = np.where(d == 1)[0]; en = np.where(d == -1)[0]
        m = np.zeros(L, bool)
        for s_, e_ in zip(st, en):
            if e_ - s_ >= max(8, 2 * p): m[s_:min(L, e_ + p)] = True
        if m.sum() > best[1] * L + 0.5 * p:   # a longer lag must add more than half a unit to win
            idx = np.where(m)[0]
            pm = collections.Counter(s[i:i + p] for i in idx[:: max(1, p)] if i + p <= L and 'N' not in s[i:i + p])
            best = (p, m.sum() / L, canon(pm.most_common(1)[0][0]) if pm else '')
        tot |= m
    return tot.sum() / max(L, 1), best[0], best[2]


def period_scan(s, maxp=500):
    a = codes(s[:5000]); L = len(a); best = (0, 0.0)
    for p in range(1, min(maxp, L // 3) + 1):
        m = float(np.mean(a[:-p] == a[p:]))
        if m >= 0.75: return p, m, L / p
        if m > best[1]: best = (p, m)
    return best[0], best[1], (L / best[0] if best[0] else 0)


def hw_ident(q, t):
    if not q or not t or len(q) > len(t): return 0.0
    k = int(0.3 * len(q)); best = -1
    for x in (q, sq.rc(q)):
        r = edlib.align(x, t, mode='HW', task='distance', k=k)
        if r['editDistance'] >= 0 and (best < 0 or r['editDistance'] < best): best = r['editDistance']
    return 1 - best / len(q) if best >= 0 else 0.0


def dishuffle(s, rng):
    if len(s) < 3: return s
    E = collections.defaultdict(list)
    for x, y in zip(s, s[1:]): E[x].append(y)
    last = s[-1]
    for _ in range(1000):
        le = {v: rng.choice(E[v]) for v in E if v != last}; ok = True
        for v in le:
            seen = set(); u = v
            while u != last:
                if u in seen or u not in le: ok = False; break
                seen.add(u); u = le[u]
            if not ok: break
        if ok: break
    Lx = {}
    for v, lst in E.items():
        lst = list(lst)
        if v in le: lst.remove(le[v]); rng.shuffle(lst); lst.append(le[v])
        else: rng.shuffle(lst)
        Lx[v] = lst
    out = [s[0]]; ptr = collections.Counter(); u = s[0]
    try:
        for _ in range(len(s) - 1):
            nx = Lx[u][ptr[u]]; ptr[u] += 1; out.append(nx); u = nx
    except IndexError:   # no valid arborescence drawn: fall back to a mononucleotide shuffle (counted in the log)
        DISHUF_FALLBACK[0] += 1; x = list(s); rng.shuffle(x); return ''.join(x)
    return ''.join(out)
DISHUF_FALLBACK = [0]


K = 13
def kmers(s):
    a = codes(s); n = len(a) - K + 1
    if n <= 0: return np.empty(0, np.uint64)
    bad = np.concatenate([[0], np.cumsum(a == 4)]); okw = (bad[K:] - bad[:-K]) == 0
    a2 = np.where(a == 4, 0, a).astype(np.uint64); f = np.zeros(n, np.uint64); r = np.zeros(n, np.uint64)
    for j in range(K):
        f = (f << np.uint64(2)) | a2[j:j + n]; r = r | ((np.uint64(3) - a2[j:j + n]) << np.uint64(2 * j))
    c = np.minimum(f, r)[okw]
    with np.errstate(over='ignore'): h = (c * np.uint64(0x9E3779B97F4A7C15)) >> np.uint64(60)
    return np.unique(c[h < 4])


def link_set(ids, seqs, extra_targets=None):
    """single-linkage links inside one set -> list of (i, j, identity, how); extra_targets: indices allowed as TEsim targets"""
    links = []; n = len(ids); L = np.array([len(x) for x in seqs])
    # short: all against all, length ratio >= 0.5
    sh = sorted([i for i in range(n) if 6 <= L[i] < 200], key=lambda i: L[i]); t1 = time.time()
    for a_, i in enumerate(sh):
        qi = seqs[i]; qr = sq.rc(qi)
        for j in sh[a_ + 1:]:
            if L[j] > 2 * L[i]: break
            k = int(0.2 * L[i]); best = 999
            for x in (qi, qr):
                r = edlib.align(x, seqs[j], mode='HW', task='distance', k=k)
                if r['editDistance'] >= 0: best = min(best, r['editDistance'])
            if best <= k: links.append((ids[i], ids[j], round(1 - best / L[i], 3), 'short_all_vs_all'))
    log(f'   short all-vs-all: {len(sh)} seqs, {len(links)} links, {time.time() - t1:.0f}s')
    lg = [i for i in range(n) if L[i] >= 100]
    km = {i: kmers(seqs[i]) for i in lg}
    allk = np.concatenate([km[i] for i in lg]) if lg else np.empty(0, np.uint64)
    alls = np.concatenate([np.full(len(km[i]), i, np.int64) for i in lg]) if lg else np.empty(0, np.int64)
    o = np.argsort(allk, kind='stable'); allk = allk[o]; alls = alls[o]
    br = np.flatnonzero(np.diff(allk)) + 1; st = np.concatenate([[0], br]); en = np.concatenate([br, [len(allk)]])
    cnt = en - st; sel = np.flatnonzero((cnt >= 2) & (cnt <= 40)); pairs = []
    for g in sel:
        mem = alls[st[g]:en[g]]; a1, b1 = np.triu_indices(len(mem), 1); pairs.append(mem[a1] * n + mem[b1])
    if pairs:
        pc, pn = np.unique(np.concatenate(pairs), return_counts=True)
    else:
        pc, pn = np.empty(0, np.int64), np.empty(0, np.int64)
    nl0 = len(links); nver = 0; tes = []
    for code, c in zip(pc, pn):
        i, j = divmod(int(code), n)
        if L[i] > L[j]: i, j = j, i
        ni = max(len(km[i]), 1)
        if c < 3 or c < 0.2 * min(ni, max(len(km[j]), 1)): continue
        ratio = L[i] / L[j]
        if extra_targets is not None and ((i in extra_targets) != (j in extra_targets)):
            f_, t_ = (i, j) if j in extra_targets else (j, i)
            if L[f_] <= 5000 and L[f_] <= L[t_]: tes.append((f_, t_, c))
        if ratio < 0.5: continue
        if L[i] > 5000:
            if c / ni >= 0.5: links.append((ids[i], ids[j], round(c / ni, 3), 'kmer_containment'))
            continue
        nver += 1; idt = hw_ident(seqs[i], seqs[j])
        if idt >= 0.8: links.append((ids[i], ids[j], round(idt, 3), 'kmer+edlib'))
    log(f'   k-mer regime: {len(lg)} seqs, {len(pc)} candidate pairs, {nver} verified, {len(links) - nl0} links')
    # TEsim: per focus sequence its 5 best TE targets
    by = collections.defaultdict(list)
    for f_, t_, c in tes: by[f_].append((c, t_))
    for f_, v in by.items():
        for c, t_ in sorted(v, reverse=True)[:5]:
            idt = hw_ident(seqs[f_], seqs[t_])
            if idt >= 0.8: links.append((ids[f_], ids[t_], round(idt, 3), 'TEsim')); break
    return links


def main():
    rng = random.Random(20261121)
    LOC = {(r['genome'], r['locus_id']): r for r in rd(ARCH + '/loci.tsv')}
    F = collections.defaultdict(list)
    for r in rd(ARCH + '/features.tsv'):
        if r['level'] == 'coarse': F[(r['genome'], r['locus_id'])].append(r)
    CAT = {}; CATIV = {}
    for G in ('Gar', 'Mac'):
        iv = IV()
        for r in rd(f'{V49}/run/cat59/59_catalogue_{G}.tsv'):
            CAT[r['run_id']] = r; iv.add(r['chrom'], int(r['start0']), int(r['end']), (r['run_id'], r.get('family_v46') or r['family'], r['element_class']))
        CATIV[G] = iv.build()
    LOCIV = {G: IV() for G in ('Gar', 'Mac')}
    for (G, lid), r in LOC.items(): LOCIV[G].add(r['chrom'], int(r['start0']), int(r['end']), lid)
    for v in LOCIV.values(): v.build()
    recs = []
    for (G, lid), rows in F.items():
        rows.sort(key=lambda r: int(r['order'])); lr = LOC[(G, lid)]; maj = lr['strand_major']
        toks = []
        for r in rows:
            if r['kind'] in ('RUN_SAT', 'RUN_GENE'): toks.append((r['label'] + r['strand'], r))
            elif r['kind'] == 'INT':
                te = r['sublabel'].split('|')[-1]; toks.append((f"{r['label']}|{te}" + (r['strand'] if te != 'none' else '.'), r))
        otoks = [(n if maj != '-' else n[:-1] + {'+': '-', '-': '+'}.get(n[-1], n[-1]), r) for n, r in (reversed(toks) if maj == '-' else toks)]
        for i, (n, r) in enumerate(otoks):
            if r['kind'] != 'INT' or r['label'] == 'assembly_gap': continue
            te = r['sublabel'].split('|')[-1]; node = f"{r['label']}|{te}"
            cat = node if node in FOCUS_NODES else 'unannotated|TE' if r['label'] == 'unannotated' else None
            det = dict(x.split('=', 1) for x in r['detail'].split(';') if '=' in x)
            # genomic left / right runs (not reading orientation)
            j = rows.index(r); left = next((x for x in reversed(rows[:j]) if x['kind'].startswith('RUN')), None)
            right = next((x for x in rows[j + 1:] if x['kind'].startswith('RUN')), None)
            def runinfo(x):
                if x is None: return ('', '', '', '', '')
                d = dict(y.split('=', 1) for y in x['detail'].split(';') if '=' in y); rid = d.get('run_id', '')
                return (x['label'], x['strand'], rid, (CAT.get(rid, {}).get('array_id_v46') or ''), d.get('unit_bp', ''))
            recs.append(dict(set='FOCUS' if cat else 'BG-int', category=cat or node, node_oriented=n, genome=G, locus_id=lid, chrom=r['chrom'],
                             start0=int(r['start0']), end=int(r['end']), bp=int(r['bp']), int_label=r['label'], te_id=te, te_class=r['sublabel'].split('|')[0],
                             te_strand=r['strand'], TE_frac_graph=det.get('TE_frac', ''), arch_class=lr['arch_class'], locus_strand_major=maj,
                             locus_start0=int(lr['start0']), locus_end=int(lr['end']),
                             prev_token=otoks[i - 1][0] if i > 0 else '', next_token=otoks[i + 1][0] if i + 1 < len(otoks) else '',
                             **dict(zip(['left_run_label', 'left_run_strand', 'left_run_id', 'left_array', 'left_unit_bp'], runinfo(left))),
                             **dict(zip(['right_run_label', 'right_run_strand', 'right_run_id', 'right_array', 'right_unit_bp'], runinfo(right)))))
    log('interruptions:', collections.Counter((x['genome'], x['set']) for x in recs))
    FA = {G: Fa(f'{FUNC}/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa') for G in ('Gar', 'Mac')}
    for x in recs: x['seq'] = FA[x['genome']].get(x['chrom'], x['start0'], x['end'])
    # BG-local windows and NEG-shuffles
    extra = []
    for x in [r for r in recs if r['set'] == 'FOCUS' and r['bp'] <= 5000]:
        G = x['genome']; L = x['bp']; clen = FA[G].idx[x['chrom']][0]
        for _ in range(20):
            d = rng.randint(5000, 50000)
            a = x['locus_start0'] - d - L if rng.random() < 0.5 else x['locus_end'] + d
            if a < 0 or a + L > clen or CATIV[G].q(x['chrom'], a, a + L) or LOCIV[G].q(x['chrom'], a, a + L): continue
            s = FA[G].get(x['chrom'], a, a + L)
            if s.count('N') > 0.05 * L: continue
            extra.append(dict(x, set='BG-local', start0=a, end=a + L, seq=s, source=f"{x['locus_id']}:{x['start0']}", prev_token='', next_token='')); break
        extra.append(dict(x, set='NEG-shuf', seq=dishuffle(x['seq'], rng), source=f"{x['locus_id']}:{x['start0']}"))
    recs += extra
    for i, x in enumerate(recs): x['uid'] = f"{x['genome']}_{x['set']}_{i:05d}"; x.setdefault('source', '')
    log('dinucleotide-shuffle fallbacks:', DISHUF_FALLBACK[0]); log('with backgrounds:', collections.Counter((x['genome'], x['set']) for x in recs))
    # coordinate layers (only near targets)
    TG = {G: IV() for G in ('Gar', 'Mac')}
    for x in recs:
        if x['set'] != 'NEG-shuf': TG[x['genome']].add(x['chrom'], x['start0'], x['end'])
    for v in TG.values(): v.build()
    EDTA = {}; EIV = {}; DIV = {}
    for G in ('Gar', 'Mac'):
        iv = IV(); n = 0
        for l in gzip.open(f'{FUNC}/fClaHyb_{G}/fClaHyb_{G}_repeats_EDTA/fClaHyb_{G}.TEanno.sorted.gff3.gz', 'rt'):
            if l[0] == '#': continue
            f = l.rstrip('\n').split('\t')
            if len(f) < 9 or f[2] in ('repeat_region', 'target_site_duplication', 'long_terminal_repeat'): continue
            a, b = int(f[3]) - 1, int(f[4])
            if not TG[G].q(f[0], a, b): continue
            at = dict(y.split('=', 1) for y in f[8].split(';') if '=' in y)
            iv.add(f[0], a, b, (at.get('classification', f[2]), '_'.join(at.get('Name', '').split('_')[:2]), f[6])); n += 1
        EDTA[G] = iv.build(); log(f'EDTA {G}: {n} features near targets')
        iv = IV(); stat = {r['element']: r['status'] for r in rd(f'{EX}/compounds_v4/{G}_elements.tsv')}
        for r in rd(f'{EX}/compounds_v4/{G}_element_copies.tsv'):
            if stat.get(r['element']) == 'element' and TG[G].q(r['chrom'], int(r['start0']), int(r['end'])):
                iv.add(r['chrom'], int(r['start0']), int(r['end']), r['element'])
        EIV[G] = iv
        iv = IV()
        for r in rd(f'{EX}/underdetected_2026-11-20/detector_scan_{G}.tsv.gz'):
            iv.add(r['chrom'], int(r['start']), int(r['end']), (r['period_bp'], r['unit_class']))
        DIV[G] = iv.build()
    real = {r['element'] for r in rd(f'{EX}/e_survey_2026-11-20/elements_scanned.tsv') if r['kind'] == 'real'}
    for r in rd(f'{EX}/e_survey_2026-11-20/occurrences.tsv.gz'):
        G = r['genome']
        if r['element'] in real and G in EIV and TG[G].q(r['chrom'], int(r['start0']), int(r['end'])):
            EIV[G].add(r['chrom'], int(r['start0']), int(r['end']), 'S:' + r['element'])
    for v in EIV.values(): v.build()
    log('layers loaded')
    # per-sequence measures
    for x in recs:
        s = x['seq']; L = len(s); G = x['genome']; c, a, b = x['chrom'], x['start0'], x['end']
        x['GC'] = round((s.count('G') + s.count('C')) / max(1, L - s.count('N')), 3)
        e1, e2 = dient(s); x['dient_mean'] = round(e1, 3); x['dient_min'] = round(e2, 3)
        ps, pp, pm = prim(s); x['prim1_6_share'] = round(ps, 3); x['prim_period'] = pp; x['prim_motif'] = pm
        p, m, cp = period_scan(s); x['period_bp'] = p; x['period_match'] = round(m, 3); x['period_copies'] = round(cp, 1)
        fid = ''
        if 50 <= L <= 3000 and x['left_run_label'] + x['right_run_label']:
            best = 0.0
            for side in ('left', 'right'):
                rid = x[f'{side}_run_id']; cr = CAT.get(rid)
                if not cr: continue
                rs, re_ = int(cr['start0']), int(cr['end'])
                if x['set'] == 'BG-local':   # window: compare with the adjacent run of its source interruption
                    pass
                t = FA[G].get(cr['chrom'], max(rs, re_ - 3000), re_) if side == 'left' else FA[G].get(cr['chrom'], rs, min(re_, rs + 3000))
                if len(t) >= L: best = max(best, hw_ident(s, t))
            fid = round(best, 3)
        x['flank_identity'] = fid
        if x['set'] == 'NEG-shuf':
            for k in ('EDTA_cover', 'EDTA_top_class', 'EDTA_top_family', 'E_cover', 'E_copies', 'E_top', 'detector_cover', 'detector_period', 'catalogue_cover', 'catalogue_families'): x[k] = ''
            continue
        h = EDTA[G].q(c, a, b); x['EDTA_cover'] = round(cov(h, a, b) / L, 3)
        tc = collections.Counter()
        for y in h: tc[(y[2][0], y[2][1])] += min(b, y[1]) - max(a, y[0])
        top = tc.most_common(1)[0][0] if tc else ('', ''); x['EDTA_top_class'], x['EDTA_top_family'] = top
        h = EIV[G].q(c, a, b); x['E_cover'] = round(cov(h, a, b) / L, 3); x['E_copies'] = len(h)
        x['E_top'] = collections.Counter(y[2] for y in h).most_common(1)[0][0] if h else ''
        h = DIV[G].q(c, a, b); x['detector_cover'] = round(cov(h, a, b) / L, 3)
        x['detector_period'] = ','.join(sorted({y[2][0] for y in h}, key=lambda v: float(v)))[:60] if h else ''
        h = [y for y in CATIV[G].q(c, a, b) if y[2][0] not in (x['left_run_id'], x['right_run_id'])]
        x['catalogue_cover'] = round(cov(h, a, b) / L, 3); x['catalogue_families'] = ','.join(sorted({y[2][1] for y in h}))[:80]
    log('measures done')
    # links per set and genome
    links = []
    for G in ('Gar', 'Mac'):
        for setname, keep in (('REAL', ('FOCUS', 'BG-int')), ('NEG-shuf', ('NEG-shuf',)), ('BG-local', ('BG-local',))):
            sub = [x for x in recs if x['genome'] == G and x['set'] in keep and len(x['seq']) >= 6 and x['seq'].count('N') < 0.5 * len(x['seq'])]
            ids = [x['uid'] for x in sub]; seqs = [x['seq'] for x in sub]
            tgt = {i for i, x in enumerate(sub) if x['int_label'] in ('TE_insertion', 'missed_TE_54')} if setname == 'REAL' else None
            if tgt is not None:   # TEsim only from FOCUS sequences: drop BG-int x BG-int target pairs later
                pass
            log(f'linking {G} {setname}: {len(sub)} seqs')
            ls = link_set(ids, seqs, tgt)
            fset = {x['uid'] for x in sub if x['set'] == 'FOCUS'}
            ls = [l for l in ls if l[3] != 'TEsim' or l[0] in fset]
            links += [(G, setname) + l for l in ls]
    cols = ['uid', 'set', 'category', 'genome', 'locus_id', 'chrom', 'start0', 'end', 'bp', 'source', 'int_label', 'te_id', 'te_class', 'te_strand', 'TE_frac_graph',
            'arch_class', 'locus_strand_major', 'node_oriented', 'prev_token', 'next_token', 'left_run_label', 'left_run_strand', 'left_run_id', 'left_array', 'left_unit_bp',
            'right_run_label', 'right_run_strand', 'right_run_id', 'right_array', 'right_unit_bp', 'GC', 'dient_mean', 'dient_min', 'prim1_6_share', 'prim_period',
            'prim_motif', 'period_bp', 'period_match', 'period_copies', 'flank_identity', 'EDTA_cover', 'EDTA_top_class', 'EDTA_top_family', 'E_cover', 'E_copies', 'E_top',
            'detector_cover', 'detector_period', 'catalogue_cover', 'catalogue_families', 'seq']
    with open(f'{WORK}/ui_seqs_{DATE}.tsv', 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(cols)
        for x in recs: w.writerow([x.get(k, '') for k in cols])
    with open(f'{WORK}/ui_links_{DATE}.tsv', 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(['genome', 'set', 'uid_a', 'uid_b', 'identity', 'how'])
        for l in links: w.writerow(l)
    with open(f'{OUT}/FASTA_unknown_interruptions_{DATE}.fa', 'w') as fh:
        for x in recs:
            if x['set'] == 'FOCUS':
                fh.write(f">{x['uid']} {x['category']} {x['chrom']}:{x['start0']}-{x['end']} {x['locus_id']} left={x['left_run_label']}{x['left_run_strand']} right={x['right_run_label']}{x['right_run_strand']}\n")
                for i in range(0, len(x['seq']), 80): fh.write(x['seq'][i:i + 80] + '\n')
    log('written', len(recs), 'sequences,', len(links), 'links')


if __name__ == '__main__':
    main()
