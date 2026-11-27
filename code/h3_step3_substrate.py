"""h3_step3_substrate.py (2026-11-21, lane H3_grape_modules, step 3). Alignment-substrate hierarchy between module copies.
Module copies from RESULTS/step1_modules.tsv (step 1); pairs = adjacent closed module copies (<= 6 per compound, modules <= 6 kb), for the
two Mac_SAT01513 ground-truth blocks (GT15 = E1 junction array, GT72 = module compound 423.9-426.7 kb) plus the e1_flank_test pair
(371,278-372,030 vs 372,300-373,035), and for every step-1 compound. GT72: the open last copy is kept (2 pairs).
Each pair: global DNA alignment (edlib NW, path). Column = element column when it falls in an element copy of either module copy.
Levels (longest segment, exact and >= 95 % identity windows, errors = mismatch + indel columns <= 5 % of the window):
 AC   = (motif)n tract register only: window with no element column (homology a pure tract can give; phase-ambiguous)
 E    = E-anchored: window containing >= 1 element column (elements spanned reported)
 MOD  = whole module: global identity of the module pair; whole_module_95 = 1 when the >= 95 % window covers >= 95 % of the longer copy
Controls on the same pairs:
 NEG-unit-shuffle : copy B rebuilt from its own units (element + following tract) in random order (same composition)
 NEG-genome       : copy B replaced by a window of the same length from a compound block of the same motif on another chromosome
                    (in the orientation closer to copy A)
 POS-dup          : copy A with 1 % substitutions (synthetic duplicated module)
 POS-dup-tract    : copy A with 1 % substitutions and 30 % of its tracts changed by +-1 motif unit (duplicate + tract-length change)
Outputs RESULTS/step3_pairs.tsv, step3_summary.tsv."""
import sys, os, collections, random, statistics as st, bisect, csv
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import h3_common as C
import edlib
rng = random.Random(20261121); MAXBP = 6000; MAXPAIRS = 6


def cols(a, b, ea, eb):
    """alignment columns: list of (err 0/1, elem_id or -1)"""
    r = edlib.align(b, a, mode='NW', task='path')  # query b, target a: I = extra in b, D = extra in a
    out = []; i = j = 0; num = ''
    for ch in r['cigar']:
        if ch.isdigit(): num += ch; continue
        n = int(num); num = ''
        for _ in range(n):
            if ch in '=X': e = int(ch == 'X'); el = ea[i] if ea[i] >= 0 else (eb[j] + 100000 if eb[j] >= 0 else -1); i += 1; j += 1
            elif ch == 'I': e = 1; el = eb[j] + 100000 if eb[j] >= 0 else -1; j += 1
            else: e = 1; el = ea[i] if ea[i] >= 0 else -1; i += 1
            out.append((e, el))
    return out


def longest(err, lo, hi, need=None):
    """longest window [i,j) in err[lo:hi] with 20*errors <= length; need = list nextE (index of next element column >= i) or None"""
    n = hi - lo
    if n <= 0: return 0, lo, lo
    P = [0] * (n + 1)
    for k in range(n): P[k + 1] = P[k] + 20 * err[lo + k] - 1
    R = P[:]
    for k in range(n - 1, -1, -1): R[k] = min(R[k], R[k + 1])
    best = (0, lo, lo)
    for i in range(n):
        j = bisect.bisect_right(R, P[i]) - 1
        if j <= i: continue
        if need is not None and not (need[lo + i] < lo + j): continue
        if j - i > best[0]: best = (j - i, lo + i, lo + j)
    return best


def measure(C_, la, lb):
    err = [c[0] for c in C_]; el = [c[1] for c in C_]; n = len(C_)
    nxt = [n] * (n + 1)
    for k in range(n - 1, -1, -1): nxt[k] = k if el[k] >= 0 else nxt[k + 1]
    # exact runs
    ex_ac = ex_e = 0; k = 0
    while k < n:
        if err[k]: k += 1; continue
        s = k
        while k < n and not err[k]: k += 1
        hasE = nxt[s] < k
        if hasE: ex_e = max(ex_e, k - s)
        # longest elementless exact piece inside the run
        q = s
        while q < k:
            if el[q] >= 0: q += 1; continue
            t = q
            while t < k and el[t] < 0: t += 1
            ex_ac = max(ex_ac, t - q); q = t
    # 95 % windows
    w_ac = 0; s = 0
    for k in range(n + 1):
        if k == n or el[k] >= 0:
            if k > s: w_ac = max(w_ac, longest(err, s, k)[0])
            s = k + 1
    wE, a, b = longest(err, 0, n, need=nxt)
    spanned = len({el[q] for q in range(a, b) if 0 <= el[q] < 100000})
    wany = longest(err, 0, n)[0]
    ident = 100.0 * (n - sum(err)) / max(1, n)
    return dict(exact_AC=ex_ac, w95_AC=w_ac, exact_E=ex_e, w95_E=wE, E_spanned=spanned, identity=round(ident, 2), w95_any=wany,
                whole_module_95=int(wany >= 0.95 * max(la, lb)), cover=round(wany / max(la, lb), 3))


def emask(L, starts, lens, s0):
    m = [-1] * L
    for k, (u, l) in enumerate(zip(starts, lens)):
        for q in range(max(0, u - s0), min(L, u - s0 + l)): m[q] = k
    return m


def mutate(s, r): return ''.join(rng.choice('ACGT'.replace(c, '') if c in 'ACGT' else 'ACGT') if rng.random() < r else c for c in s)


def main():
    mods = C.rows(f'{C.RES}/step1_modules.tsv'); comp = {(r['genome'], r['block']): r for r in C.rows(f'{C.RES}/step1_compounds.tsv')}
    fa = {G: C.io.Fasta(C.FASTA.format(G=G)) for G in ['Gar', 'Mac']}
    by = collections.defaultdict(list)
    for r in mods: by[(r['genome'], r['block'])].append(r)
    # NEG-genome pool: compound blocks per genome, motif, chromosome
    pool = collections.defaultdict(list)
    for G in ['Gar', 'Mac']:
        D = C.load_genome(G)
        for bid, cp in D['copies'].items():
            b = D['blocks'].get(bid)
            if not b or len(cp) < 3: continue
            pool[(G, b['motif'])].append((b['chrom'], int(b['start0']), int(b['end']), [(c['start0'], c['end'] - c['start0']) for c in cp]))
        del D
    def modseq(G, r):
        s0, e0 = int(r['start0']), int(r['end']); seq = fa[G].get(r['chrom'], s0, e0)
        st_ = [int(x) for x in r['unit_start0'].split()]; ln = [int(x) for x in r['element_bp'].split()]
        tr = [None if x == '' else int(x) for x in r['tract_bp_after_each_unit'].split(' ')] if r['tract_bp_after_each_unit'] else []
        return seq, emask(len(seq), st_, ln, s0), st_, ln, tr, s0
    OUT = []
    jobs = []
    for key, ms in by.items():
        ms.sort(key=lambda r: int(r['module']))
        closed = [r for r in ms if r['open_end'] == '0' and int(r['length_bp']) <= MAXBP]
        if key[1] == 'GT15':
            closed = [r for r in ms[1:] if int(r['length_bp']) <= MAXBP]  # first piece of the junction array is a 164-bp partial module
        if key[1] == 'GT72': closed = ms  # 3 anchor-cut copies; the last one ends at the block end (kept so that 2 pairs exist)
        prs = [(closed[k], closed[k + 1]) for k in range(len(closed) - 1) if int(closed[k + 1]['module']) == int(closed[k]['module']) + 1][:MAXPAIRS]
        for a, b in prs: jobs.append((key, a, b, 'adjacent module copies'))
    # e1_flank_test pair as a defined pair inside GT15
    gt = by.get(('Mac', 'GT15'))
    if gt:
        tmpl = dict(gt[0]); allst = [int(x) for r in gt for x in r['unit_start0'].split()]; allln = [int(x) for r in gt for x in r['element_bp'].split()]
        def seg(s, e):
            r = dict(tmpl); idx = [k for k, u in enumerate(allst) if s <= u < e]
            r.update(start0=str(s), end=str(e), unit_start0=' '.join(str(allst[k]) for k in idx), element_bp=' '.join(str(allln[k]) for k in idx), tract_bp_after_each_unit='', module='x', length_bp=str(e - s))
            return r
        jobs.append((('Mac', 'GT15'), seg(371277, 372030), seg(372299, 373035), 'e1_flank_test 12-copy block pair'))
    for (G, bid), ra, rb, kind in jobs:
        sa, ma, sta, lna, tra, s0a = modseq(G, ra); sb, mb, stb, lnb, trb, s0b = modseq(G, rb)
        if not sa or not sb: continue
        row = dict(genome=G, block=bid, pair=kind, module_a=ra['module'], module_b=rb['module'], bp_a=len(sa), bp_b=len(sb), elements_a=len(sta), elements_b=len(stb),
                   P_order=comp.get((G, bid), {}).get('P_order', ''), motif=ra['motif'])
        res = {'real': measure(cols(sa, sb, ma, mb), len(sa), len(sb))}
        # NEG-unit-shuffle of B
        if len(stb) >= 2:
            cuts = [u - s0b for u in stb] + [len(sb)]; pre = sb[:cuts[0]]
            units = [(sb[cuts[k]:cuts[k + 1]], lnb[k]) for k in range(len(stb))]; rng.shuffle(units)
            ns, nm, p_ = pre, [-1] * len(pre), len(pre)
            for k, (u, l) in enumerate(units): ns += u; nm += [k if q < l else -1 for q in range(len(u))]
            res['NEG-unit-shuffle'] = measure(cols(sa, ns, ma, nm), len(sa), len(ns))
        # NEG-genome
        cand = [x for x in pool[(G, ra['motif'])] if x[0] != ra['chrom'] and x[2] - x[1] >= len(sb)]
        if not cand: cand = [x for x in pool[(G, ra['motif'])] if x[0] != ra['chrom']]
        if cand:
            ch, bs, be, cp = cand[rng.randrange(len(cand))]; off = bs + rng.randrange(max(1, be - bs - len(sb) + 1))
            ns = fa[G].get(ch, off, off + len(sb)); nm = emask(len(ns), [c[0] for c in cp], [c[1] for c in cp], off)
            rc_, rm_ = C.sq.rc(ns), nm[::-1]   # orientation: the one closer to copy A (a (GT)n window is an (AC)n window read on the other strand)
            if edlib.align(rc_, sa, mode='NW')['editDistance'] < edlib.align(ns, sa, mode='NW')['editDistance']: ns, nm = rc_, rm_
            res['NEG-genome'] = measure(cols(sa, ns, ma, nm), len(sa), len(ns))
        # POS-
        res['POS-dup'] = measure(cols(sa, mutate(sa, 0.01), ma, ma), len(sa), len(sa))
        if tra and any(t is not None for t in tra):
            p = len(ra['motif']); cuts = [u - s0a for u in sta]; ns, nm = sa[:cuts[0]], ma[:cuts[0]]
            for k in range(len(sta)):
                e_ = cuts[k + 1] if k + 1 < len(cuts) else len(sa); piece, pm = sa[cuts[k]:e_], ma[cuts[k]:e_]
                if tra[k] is not None and tra[k] >= 2 * p and rng.random() < 0.3:
                    if rng.random() < 0.5: piece, pm = piece[:-p], pm[:-p]
                    else: piece, pm = piece + piece[-p:], pm + [-1] * p
                ns += piece; nm += pm
            res['POS-dup-tract'] = measure(cols(sa, mutate(ns, 0.01), ma, nm), len(sa), len(ns))
        for k, v in res.items():
            OUT.append(dict(row, comparison=k, **v))
    C.io.write_table(f'{C.RES}/step3_pairs.tsv', OUT)
    # summary per (set, comparison)
    def q(v):
        v = sorted(v); return (round(st.median(v), 1), round(v[len(v) // 4], 1), round(v[(3 * len(v)) // 4], 1)) if v else ('', '', '')
    sets = {'GT15 E1 junction array (Mac_SAT01513)': lambda r: r['block'] == 'GT15' and r['pair'].startswith('adjacent'),
            'GT15 e1_flank_test pair': lambda r: r['pair'].startswith('e1_flank'),
            'GT72 module compound 423.9 kb': lambda r: r['block'] == 'GT72',
            'Gar compounds P_order<0.05': lambda r: r['genome'] == 'Gar' and not r['block'].startswith('GT') and r['P_order'] not in ('',) and float(r['P_order']) < 0.05,
            'Mac compounds P_order<0.05': lambda r: r['genome'] == 'Mac' and not r['block'].startswith('GT') and r['P_order'] not in ('',) and float(r['P_order']) < 0.05,
            'Gar all compounds': lambda r: r['genome'] == 'Gar' and not r['block'].startswith('GT'),
            'Mac all compounds': lambda r: r['genome'] == 'Mac' and not r['block'].startswith('GT')}
    SUM = []
    for nm, f in sets.items():
        for cmpn in ['real', 'NEG-unit-shuffle', 'NEG-genome', 'POS-dup', 'POS-dup-tract']:
            rs = [r for r in OUT if f(r) and r['comparison'] == cmpn]
            if not rs: continue
            row = [nm, cmpn, len(rs), len({(r['genome'], r['block']) for r in rs})]
            for m in ['exact_AC', 'w95_AC', 'exact_E', 'w95_E', 'E_spanned', 'identity', 'cover']: row += list(q([r[m] for r in rs]))
            row += [round(sum(r['whole_module_95'] for r in rs) / len(rs), 3), round(st.median([max(r['bp_a'], r['bp_b']) for r in rs]))]
            SUM.append(row); print(row)
    H = ['set', 'comparison', 'pairs', 'compounds'] + [f'{m}_{x}' for m in ['longest_exact_AC_only_bp', 'longest_95pct_AC_only_bp', 'longest_exact_E_anchored_bp', 'longest_95pct_E_anchored_bp',
                                                                           'elements_spanned_by_95pct_E_window', 'module_identity_pct', 'longest_95pct_window_over_longer_module'] for x in ('median', 'q1', 'q3')] + \
        ['share_pairs_whole_module_95pct', 'module_bp_median']
    C.io.write_table(f'{C.RES}/step3_summary.tsv', SUM, C.TAB.join(H))


if __name__ == '__main__':
    main()
