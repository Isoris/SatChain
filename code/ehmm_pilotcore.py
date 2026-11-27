"""ehmm_pilotcore.py (2026-11-22) - VERBATIM copy of the alignment / core-refinement functions of
F:/data/satellite_FISH/satchain_v4.9_2026-11-18/code/emsa_refine.py (local-MSA pilot, 2026-11-22), so that the E-family HMM lane can
re-derive the core from TRAINING copies only (no held-out leakage) without importing emsa_refine.py (its import has side effects:
it opens and truncates the pilot's RESULTS/run.log). Functions copied unchanged: read, gid, periodic, breaks, informative, term_run,
dishuffle, path_ops, project, find_anchor, anchor_hit, star_msa, column_stats, fit_phase, refine, win_hit, best_prof, tokens.
Constants as in the pilot: FLK 40, MATCH 80, CONS 0.7, OCC 0.5, SEARCH 10. No genome access here."""
import sys, os, csv, re, random, collections, site
sys.path.append(site.getusersitepackages())
import edlib, numpy as np
FLK, MATCH, CONS, OCC, NCTRL, SEARCH = 40, 80.0, 0.7, 0.5, 200, 10


def read(path):
    return [r for r in csv.DictReader((l for l in open(path) if not l.startswith('#')), delimiter='\t')]


def gid(a, b):   # identical to compound_scan_v4.gid (MATCH 80, length ratio 0.8)
    if not a or not b or min(len(a), len(b)) / max(len(a), len(b)) < 0.8: return 0.0
    return 100 * (1 - edlib.align(a, b, mode='NW')['editDistance'] / max(len(a), len(b)))


def periodic(s, maxp=6):
    return any(len(s) >= 2 * p and all(s[i] == s[i - p] for i in range(p, len(s))) for p in range(1, maxp + 1))


def breaks(s, units=('A', 'C', 'G', 'T', 'AC', 'AG', 'AT', 'CG', 'CT', 'GT', 'TC', 'TG', 'GA', 'CA', 'TA', 'GC', 'ACAG', 'ACTC', 'AAC', 'AAT')):
    """positions of s NOT explained by the best-fitting primitive tract (unit <= 4 bp, any phase); informative anchor needs many"""
    best = len(s)
    for u in units:
        for ph in range(len(u)):
            t = (u * (len(s) // len(u) + 2))[ph:ph + len(s)]
            best = min(best, sum(a != b for a, b in zip(s, t)))
    return best


def informative(s):
    return not periodic(s) and breaks(s) >= max(3, -(-len(s) // 4))


def term_run(s, maxp=6, minlen=4):
    """length of the periodic run (p <= 6, >= max(minlen, 2p)) at the start of s, and its unit"""
    best = (0, '')
    for p in range(1, maxp + 1):
        k = p
        while k < len(s) and s[k] == s[k - p]: k += 1
        if k >= max(minlen, 2 * p) and k > best[0]: best = (k, s[:p])
    return best


def dishuffle(s, r):
    """dinucleotide-preserving shuffle (Altschul-Erickson / Kandel random Eulerian path)"""
    if len(s) < 4: return s
    edges = collections.defaultdict(list)
    for a, b in zip(s, s[1:]): edges[a].append(b)
    last = s[-1]
    for _ in range(200):
        le = {v: r.choice(edges[v]) for v in edges if v != last}
        ok = True
        for v in le:
            seen = set(); u = v
            while u != last:
                if u in seen or u not in le: ok = False; break
                seen.add(u); u = le[u]
            if not ok: break
        if not ok: continue
        lists = {}
        for v, l in edges.items():
            l = list(l)
            if v in le: l.remove(le[v]); r.shuffle(l); l.append(le[v])
            else: r.shuffle(l)
            lists[v] = l
        out = [s[0]]; ptr = collections.Counter(); u = s[0]
        for _ in range(len(s) - 1):
            nx = lists[u][ptr[u]]; ptr[u] += 1; out.append(nx); u = nx
        return ''.join(out)
    return s


# ------------------------------------------------------------------ alignment primitives
def path_ops(q, t, mode):
    """edlib path as a list of ops (op, qi, tj); target start = location start"""
    a = edlib.align(q, t, mode=mode, task='path'); j = a['locations'][0][0] if a['locations'] and a['locations'][0][0] is not None else 0
    i = 0; ops = []
    for n, op in re.findall(r'(\d+)([=XID])', a['cigar'] or ''):
        for _ in range(int(n)):
            if op in '=X': ops.append(('M', i, j)); i += 1; j += 1
            elif op == 'I': ops.append(('I', i, j)); i += 1
            else: ops.append(('D', i, j)); j += 1
    return ops, a['editDistance']


def project(row, roff, cseg, coff, mode, reverse, Lc):
    """align row segment onto centre segment; returns cols {centre pos: (base, window idx)} and ins {centre pos: [(base, idx)]}
    (insertion listed BEFORE centre pos). roff/coff = offsets of the segments in the row window / centre."""
    cols = {}; ins = collections.defaultdict(list)
    if not row or not cseg: return cols, ins
    q = row[::-1] if reverse else row; t = cseg[::-1] if reverse else cseg
    ops, _ = path_ops(q, t, mode); L = len(cseg); m = len(row)
    for op, i, j in ops:
        oi = roff + (m - 1 - i if reverse else i); oj = coff + (L - 1 - j if reverse else j)
        if op == 'M': cols[oj] = (q[i], oi)
        elif op == 'D': cols[oj] = ('-', None)
        else:
            slot = coff + (L - j if reverse else j); ins[slot].append((q[i], oi))
    if reverse:
        for k in ins: ins[k] = ins[k][::-1]
    return cols, ins


def find_anchor(rows, src):
    """longest non-primitive substring of src (>= 6 bp) found (<= 10 % edits) near the called element in >= 50 % of rows"""
    samp = rows if len(rows) <= 200 else random.Random(7).sample(rows, 200)
    best = None
    for L in range(len(src), 5, -1):
        for i in range(len(src) - L + 1):
            s = src[i:i + L]
            if not informative(s): continue
            k = int(0.1 * L); n = 0
            for r in samp:
                reg = r['w'][max(0, r['e0'] - SEARCH):r['e1'] + SEARCH]
                if edlib.align(s, reg, mode='HW', k=k)['editDistance'] != -1: n += 1
            sh = n / len(samp)
            if sh >= 0.5 and (best is None or sh > best[1]): best = (s, sh)
        if best: return best
    # no anchor: report the best share reached by any >= 6-bp non-primitive substring (control diagnostics)
    top = 0.0
    for L in (8, 6):
        for i in range(max(0, len(src) - L + 1)):
            s = src[i:i + L]
            if not informative(s): continue
            n = sum(edlib.align(s, r['w'][max(0, r['e0'] - SEARCH):r['e1'] + SEARCH], mode='HW', k=int(0.1 * L))['editDistance'] != -1 for r in samp)
            top = max(top, n / len(samp))
    return (None, top)


def anchor_hit(r, s):
    lo = max(0, r['e0'] - SEARCH); reg = r['w'][lo:r['e1'] + SEARCH]
    a = edlib.align(s, reg, mode='HW', k=int(0.1 * len(s)), task='locations')
    if a['editDistance'] == -1: return None
    st, en = a['locations'][0]; return lo + st, lo + en + 1


def star_msa(rows, anchor):
    """anchored star MSA; adds r['cols'] (MSA column per window index) and returns dict with column table"""
    for r in rows: r['ah'] = anchor_hit(r, anchor) if anchor else None
    withA = [r for r in rows if r['ah']] or rows
    samp = withA if len(withA) <= 120 else random.Random(11).sample(withA, 120)
    seg = lambda r: r['w'][max(0, r['e0'] - 10):r['e1'] + 10]
    cen = min(samp, key=lambda r: sum(edlib.align(seg(r), seg(o), mode='NW')['editDistance'] for o in samp))
    C = cen['w']; Lc = len(C); ca = cen['ah'] if cen.get('ah') else None
    per = []
    for r in rows:
        w = r['w']; cols = {}; ins = collections.defaultdict(list)
        if ca and r['ah']:
            ra0, ra1 = r['ah']; ca0, ca1 = ca
            m = max(0, min(ra0, ca0 - 4)); c1, i1 = project(w[ra0 - m:ra0], ra0 - m, C[:ca0], 0, 'SHW', True, Lc)
            c2, i2 = project(w[ra0:ra1], ra0, C[ca0:ca1], ca0, 'NW', False, Lc)
            m2 = max(0, min(len(w) - ra1, Lc - ca1 - 4)); c3, i3 = project(w[ra1:ra1 + m2], ra1, C[ca1:], ca1, 'SHW', False, Lc)
            for c, i in ((c1, i1), (c2, i2), (c3, i3)):
                cols.update(c)
                for k, v in i.items(): ins[k].extend(v)
            r['anchored'] = True
        else:
            cols, ins = project(w, 0, C, 0, 'NW', False, Lc); r['anchored'] = False
        per.append((cols, ins))
    M = [max([len(ins.get(j, ())) for _, ins in per] + [0]) for j in range(Lc + 1)]
    colid = []   # (centre pos or None, slot, k)
    for j in range(Lc + 1):
        for k in range(M[j]): colid.append(('ins', j, k))
        if j < Lc: colid.append(('c', j, 0))
    pos = {cid: n for n, cid in enumerate(colid)}
    N = len(colid); mat = []
    for r, (cols, ins) in zip(rows, per):
        line = ['.'] * N; wcol = {}
        for j in range(Lc):
            if j in cols:
                b, oi = cols[j]; n = pos[('c', j, 0)]; line[n] = b
                if oi is not None: wcol[oi] = n
        covered = set(cols)
        for j in range(Lc + 1):
            near = (j in covered) or (j - 1 in covered)
            v = ins.get(j, [])
            for k in range(M[j]):
                n = pos[('ins', j, k)]
                if k < len(v): line[n] = v[k][0]; wcol[v[k][1]] = n
                elif near: line[n] = '-'
        r['line'] = ''.join(line); r['wcol'] = wcol
    return dict(centre=cen['rid'], centre_anchor=ca, ncol=N)


def column_stats(rows):
    N = len(rows[0]['line']); st = []
    for c in range(N):
        cnt = collections.Counter(r['line'][c] for r in rows); cov = sum(v for k, v in cnt.items() if k != '.')
        nb = sum(cnt[b] for b in 'ACGT'); b, f = (max('ACGT', key=lambda x: cnt[x]), max(cnt[x] for x in 'ACGT') / nb) if nb else ('-', 0.0)
        st.append(dict(occ=nb / cov if cov else 0.0, cons=b, cfreq=f, cov=cov))
    return st


def fit_phase(seq):
    """smallest period p <= 6 with >= 75 % self-agreement over seq (>= 2 units); returns p or 0"""
    best = (0, 0.0)
    for p in range(1, 7):
        if len(seq) < 2 * p + 2: break
        agree = sum(seq[i] == seq[i - p] for i in range(p, len(seq))) / (len(seq) - p)
        if agree >= 0.75 and agree > best[1] + 1e-9: best = (p, agree)
        if agree >= 0.95: return p
    return best[0]


def refine(rows, label=''):
    """full pipeline on one group of rows (only rows of kind 'copy' or controls build the profile); returns result dict"""
    train = [r for r in rows if r['kind'] != 'junction']
    if len(train) < 3: return None
    src = collections.Counter(r['w'][r['e0']:r['e1']] for r in train).most_common()
    src = max(src, key=lambda kv: (kv[1], len(kv[0])))[0]
    anchor, ash = find_anchor(train, src)
    res = dict(label=label, n=len(train), src=src, anchor=anchor or '', anchor_share=round(ash, 3), core=False)
    msa = star_msa(rows, anchor); res.update(msa)
    st = column_stats(train); main = [c for c in range(len(st)) if st[c]['occ'] >= OCC]
    mi = {c: k for k, c in enumerate(main)}
    cons = ''.join(st[c]['cons'] for c in main); cf = [st[c]['cfreq'] for c in main]
    def to_main(c, right=False):
        if c in mi: return mi[c]
        cand = [k for k, m in enumerate(main) if (m >= c if right else m <= c)]
        return (cand[0] if right else cand[-1]) if cand else None
    eL = collections.Counter(); eR = collections.Counter()
    for r in train:
        a, b = r['wcol'].get(r['e0']), r['wcol'].get(r['e1'] - 1)
        if a is not None and b is not None:
            ka, kb = to_main(a, True), to_main(b)
            if ka is not None and kb is not None: eL[ka] += 1; eR[kb] += 1; r['eLk'], r['eRk'] = ka, kb
    res.update(cons=cons, cfreq=cf, main=main, stats=st)
    if not eL: return res
    mL = eL.most_common(1)[0][0]; mR = eR.most_common(1)[0][0]
    fl = cons[max(0, mL - 12):mL]; fr = cons[mR + 1:mR + 13]
    pL, pR = fit_phase(fl), fit_phase(fr)
    predL = {k: fl[len(fl) - pL + ((k - mL) % pL)] for k in range(len(cons))} if pL else {}
    predR = {k: fr[(k - mR - 1) % pR] for k in range(len(cons))} if pR else {}
    conserved = lambda k: cf[k] >= CONS
    res.update(mL=mL, mR=mR, pL=pL, pR=pR, unitL=fl[-pL:] if pL else '', unitR=fr[:pR] if pR else '', predL=predL, predR=predR)
    if not anchor: return res
    # anchor columns in main index
    ca0, ca1 = msa['centre_anchor']; cen = next(r for r in rows if r['rid'] == msa['centre'])
    A0 = to_main(cen['wcol'][ca0], True); A1 = to_main(cen['wcol'][ca1 - 1])
    def walk(start, step, pred, mod_edge, p):
        k = start + step; edge = start; bridge = miss = 0
        while 0 <= k < len(cons):
            inside = (k >= mod_edge) if step < 0 else (k <= mod_edge)
            if conserved(k):
                miss = 0
                if pred.get(k) != cons[k]: edge = k; bridge = 0
                else:
                    bridge += 1
                    if not inside and bridge > 2 * max(p, 1) + 1: break
            else:
                miss += 1
                if miss >= 2 or not inside: break
            k += step
        return edge
    cL = walk(A0, -1, predL, mL, pL); cR = walk(A1, +1, predR, mR, pR)
    core_cols = list(range(cL, cR + 1))
    uniq = sum(1 for k in core_cols if conserved(k) and predL.get(k) != cons[k] and predR.get(k) != cons[k])
    motl = sum(1 for k in core_cols if predL.get(k) == cons[k] or predR.get(k) == cons[k])
    # ambiguous terminal bases: conserved tract-compatible columns outside the core that >= 5 % of copies call as E
    n = sum(eL.values())
    def amb(side):
        out = []
        if side == 'L':
            k = cL - 1
            while k >= 0 and conserved(k) and predL.get(k) == cons[k] and sum(v for e, v in eL.items() if e <= k) >= 0.05 * n: out.append(k); k -= 1
        else:
            k = cR + 1
            while k < len(cons) and conserved(k) and predR.get(k) == cons[k] and sum(v for e, v in eR.items() if e >= k) >= 0.05 * n: out.append(k); k += 1
        return sorted(out)
    aL, aR = amb('L'), amb('R')
    alt = lambda cnt, ref: '; '.join(f'{k - ref:+d} bp {v / n:.0%}' for k, v in sorted(cnt.items(), key=lambda kv: -kv[1]) if v / n >= 0.05)
    prof = ''.join(cons[k] for k in core_cols)
    ext = ''.join(cons[k].lower() for k in aL) + prof + ''.join(cons[k].lower() for k in aR)
    res.update(core=True, cL=cL, cR=cR, A0=A0, A1=A1, profile=prof, ext_profile=ext, core_len=len(prof), unique=uniq, motiflike=motl,
               ambL=len(aL), ambR=len(aR), ambL_seq=''.join(cons[k] for k in aL), ambR_seq=''.join(cons[k] for k in aR),
               altL=alt(eL, cL), altR=alt(eR, cR), eL=dict(eL), eR=dict(eR),
               inside_L=round(sum(v for e, v in eL.items() if e > cL) / n, 3), inside_R=round(sum(v for e, v in eR.items() if e < cR) / n, 3))
    # per-row refined segment = window bases in the core columns
    cmin, cmax = main[cL], main[cR]
    for r in rows:
        idx = sorted(i for i, c in r['wcol'].items() if cmin <= c <= cmax)
        r['seg'] = (idx[0], idx[-1] + 1) if idx else None
    return res


def win_hit(prof, r):
    """best HW placement of a profile near the called element; returns (gid, segment, fingerprint, (s, e) window idx)"""
    lo = max(0, r['e0'] - SEARCH); reg = r['w'][lo:r['e1'] + SEARCH]
    if not prof or not reg: return 0.0, '', '', None
    ops, ed = path_ops(prof, reg, 'HW')
    if not ops: return 0.0, '', '', None
    js = [j for op, i, j in ops if op != 'I']; s, e = (min(js), max(js) + 1) if js else (0, 0)
    segm = reg[s:e]; fp = []
    for op, i, j in ops:
        if op == 'M' and prof[i] != reg[j]: fp.append(f'{i + 1}{prof[i]}>{reg[j]}')
        elif op == 'I': fp.append(f'{i + 1}{prof[i]}>-')
        elif op == 'D': fp.append(f'{i}_{i + 1}ins{reg[j]}')
    return gid(segm, prof), segm, ';'.join(fp), (lo + s, lo + e)


def best_prof(profs, r):
    best = (-1, None)
    for name, p in profs:
        h = win_hit(p, r)
        if h[0] > best[0]: best = (h[0], (name, p) + h)
    return best[1]


def tokens(copies, bounds, a, b):
    cuts = [a] + bounds + [b]; mods = [[] for _ in range(len(cuts) - 1)]
    for c in sorted(copies, key=lambda c: c[0]):
        mid = (c[0] + c[1]) / 2; k = max(0, min(len(mods) - 1, next((i for i in range(len(cuts) - 1) if cuts[i] <= mid < cuts[i + 1]), len(mods) - 1)))
        mods[k].append(c[2])
    out = []
    for m in mods:
        t = []
        for e in m:
            if t and t[-1][0] == e: t[-1][1] += 1
            else: t.append([e, 1])
        out.append(' '.join(f'{e}x{n}' if n > 1 else e for e, n in t))
    return out


