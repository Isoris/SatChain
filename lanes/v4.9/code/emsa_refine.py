"""emsa_refine.py (2026-11-22) - READ-ONLY local-MSA refinement PILOT for six compounds_v4 E families (Gar = C. gariepinus,
Mac = C. macrocephalus). Proposals only: nothing in the SatChain pipeline, the compound catalogue or compounds_v4 is changed.
Provisional pending the v4.9b catalogue.

Per family (copies grouped by v4 element id only, never mixed with other families):
 1 windows   = every v4 element copy + FLK bp flanks, motif reading (orientation-normalised), v4 id / member / block / coordinates kept;
               E-like hits nested inside recurring junctions (module_boundaries) are added as FLAGGED rows (junction not split, not
               used to build profiles).
 2 anchor    = longest non-primitive substring (>= 6 bp, not periodic with p <= 6) of the modal copy sequence that occurs (<= 10 %
               edits) in >= 50 % of the copies near their called element.
 3 MSA       = star alignment on the medoid window, split at the anchor: left part (reverse, semi-global), anchor (global), right part
               (semi-global); insertions merged into extra columns (indel-aware). Member clusters that are length/divergent variants
               (consensus < 80 % to the reference, >= 5 copies) get their own MSA and profile (length variants kept).
 4 boundary  = walk outward from the anchor over conserved columns (occupancy >= 0.5, majority base >= 0.7); a column is UNIQUE when
               its consensus is not the base predicted by the phase of the neighbouring primitive tract (period 1-6 fitted on the 12
               columns outside the modal called edge); the core ends at the last unique column; conserved tract-compatible columns
               are bridged inside the called element and at most 2p+1 columns outside it. Conserved tract-compatible columns beyond
               the core that copies call as E = AMBIGUOUS TERMINAL bases (not absorbed into the core).
 5 profiles  = core consensus per (sub)group; fingerprints from the indel-aware profile alignment (subst, del, ins).
 6 modules   = catalogue blocks holding the family: tokens per module, original (all v4 copies) vs refined (copies >= 80 % to a
               refined profile kept, others lost).
Safeguards: NEG-shuffle (element part dinucleotide-shuffled, flanks real), NEG-motif (random same-motif interruptions, length-
matched, other families), NEG-tract (random positions in same-motif compound blocks) run through the same pipeline; the family
profiles are also scored on them (false share >= 80 %). Held-out: refine on a random half, score the other half.
Writes extras/E_msa_refinement_2026-11-22/RESULTS/{emsa_family.tsv, emsa_copies_<family>.tsv, emsa_modules.tsv, emsa_controls.tsv,
emsa_state.pkl}.
usage: python -E -P emsa_refine.py   (no arguments; paths fixed; single process, modest memory)"""
import sys, os, csv, re, random, collections, pickle
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import io, seq as sq
import edlib, numpy as np

V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'; X = f'{V9}/extras'; C4 = f'{X}/compounds_v4'
OUT = f'{X}/E_msa_refinement_2026-11-22'; RES = f'{OUT}/RESULTS'; os.makedirs(RES, exist_ok=True)
FA = {G: io.Fasta(f'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa') for G in ('Gar', 'Mac')}
FLK, MATCH, CONS, OCC, NCTRL, SEARCH = 40, 80.0, 0.7, 0.5, 200, 10
VCOL = 'variants_position_ref>alt (negative = motif side before the element, >length = after)'
FAMS = [('Mac', 'Mac_AC_E90', 'nested/shifted 15-bp element (prototype E3/E5/E6 = v3 Mac_AC_E106; GCACAGCTTACACAG = CTGTGTAAGCTGTGC)'),
        ('Mac', 'Mac_AC_E71', 'E1 (prototype E1 ACGTGTGTACTGTATGTGTGTAAC; all 67 prototype copies are v4 Mac_AC_E71)'),
        ('Mac', 'Mac_AC_E5', 'SAT01513_E12 lineage (all 6 prototype E12 copies are v4 Mac_AC_E5)'),
        ('Gar', 'Gar_AC_E28', 'H4 (AT)n-end family (v4 home of survey Mac_AC_E57 / Gar_AC_E48-like (AT)n-ended copies)'),
        ('Gar', 'Gar_AC_E33', 'H4 (AT)n-end family (member c278 = survey Gar_AC_E60 sequence)'),
        ('Mac', 'Mac_AC_E28', 'control: non-motif ends (ATC...ACT), no terminal primitive run')]
rng = random.Random(20261122)
log = open(f'{RES}/run.log', 'w')
def say(*a):
    s = ' '.join(str(x) for x in a); print(s); log.write(s + '\n'); log.flush()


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


# ------------------------------------------------------------------ rows
def coords(r, i0, i1):
    a, b = r['start0'], r['end']
    if r['strand'] == '+': return a - FLK + i0, a - FLK + i1
    return b + FLK - i1, b + FLK - i0


def window(G, chrom, a, b, strand):
    if strand == '-': return sq.rc(FA[G].get(chrom, a - FLK, b + FLK))
    return FA[G].get(chrom, a - FLK, b + FLK)


def copy_rows(G, fam, cps):
    out = []
    for n, r in enumerate(x for x in cps if x['element'] == fam):
        a, b = int(r['start0']), int(r['end'])
        if a - FLK < 0: continue
        w = window(G, r['chrom'], a, b, r['flank_strand'])
        if len(w) != b - a + 2 * FLK: continue
        out.append(dict(rid=f'{r["chrom"].split("_")[-1]}:{a}', kind='copy', element=fam, member=r['cluster'], block=r['block'], chrom=r['chrom'],
                        start0=a, end=b, strand=r['flank_strand'], w=w, e0=FLK, e1=FLK + b - a, v4_variants=r[VCOL], v4_div=r['divergence_pct'],
                        seq=r['sequence_motif_reading']))
    return out


def junction_rows(G, fam, ref, motif, jb):
    out = []; k = int(0.1 * len(ref))
    for j in jb:
        if j['motif'] != motif: continue
        s = j['sequence']; a0 = int(j['start0'])
        for strand, t in (('+', s), ('-', sq.rc(s))):
            t = list(t)
            for _ in range(6):
                h = edlib.align(ref, ''.join(t), mode='HW', k=k, task='locations')
                if h['editDistance'] == -1: break
                st, en = h['locations'][0]
                if en - st + 1 >= 0.8 * len(ref):
                    ga, gb = (a0 + st, a0 + en + 1) if strand == '+' else (a0 + len(s) - en - 1, a0 + len(s) - st)
                    w = window(G, j['chrom'], ga, gb, strand)
                    if len(w) == gb - ga + 2 * FLK:
                        out.append(dict(rid=f'{j["chrom"].split("_")[-1]}:{ga}J', kind='junction', element=fam, member=j['junction_group'], block=j['block'],
                                        chrom=j['chrom'], start0=ga, end=gb, strand=strand, w=w, e0=FLK, e1=FLK + gb - ga, v4_variants='', v4_div='',
                                        seq=w[FLK:FLK + gb - ga], junction=f'{j["junction_group"]} {j["start0"]}-{j["end"]} ({j["length_bp"]} bp)'))
                for q in range(st, en + 1): t[q] = 'N'
    seen = set(); uniq = []
    for r in out:
        key = (r['chrom'], r['start0'])
        if key not in seen: seen.add(key); uniq.append(r)
    return uniq


def neg_rows(G, fam, cps_rows, its, members, cmp_blocks, motif):
    """NEG-shuffle, NEG-motif, NEG-tract windows (n <= NCTRL each)"""
    r_ = random.Random(sum(map(ord, fam)) * 7919); base = cps_rows if len(cps_rows) <= NCTRL else r_.sample(cps_rows, NCTRL)
    shuf = []
    for r in base:
        e = r['w'][r['e0']:r['e1']]; s = dishuffle(e, r_)
        shuf.append(dict(r, rid=r['rid'] + 'S', kind='NEG-shuffle', w=r['w'][:r['e0']] + s + r['w'][r['e1']:]))
    lens = sorted(r['e1'] - r['e0'] for r in cps_rows); lo, hi = lens[int(0.05 * (len(lens) - 1))], lens[int(0.95 * (len(lens) - 1))]
    pool = [x for x in its if x['motif'] == motif and lo <= int(x['end']) - int(x['start0']) <= hi and (x['chrom'], x['start0']) not in members]
    mot = []
    for x in r_.sample(pool, min(len(pool), NCTRL * 2)):
        a, b = int(x['start0']), int(x['end']); w = window(G, x['chrom'], a, b, x['flank_strand'])
        if len(w) == b - a + 2 * FLK:
            mot.append(dict(rid=f'{x["chrom"].split("_")[-1]}:{a}M', kind='NEG-motif', element='', member='', block=x['block'], chrom=x['chrom'],
                            start0=a, end=b, strand=x['flank_strand'], w=w, e0=FLK, e1=FLK + b - a, seq=x['sequence_motif_reading']))
        if len(mot) >= min(NCTRL, len(base)): break
    L = collections.Counter(lens).most_common(1)[0][0]; tr = []
    blocks = [b for b in cmp_blocks if b['motif'] == motif and int(b['length_bp']) > L + 2 * FLK + 20]
    while len(tr) < min(NCTRL, len(base)) and blocks:
        b = r_.choice(blocks); a = r_.randrange(int(b['start0']) + FLK, int(b['end']) - FLK - L); st = r_.choice('+-')
        w = window(G, b['chrom'], a, a + L, st)
        tr.append(dict(rid=f'{b["chrom"].split("_")[-1]}:{a}T', kind='NEG-tract', element='', member='', block=b['block'], chrom=b['chrom'],
                       start0=a, end=a + L, strand=st, w=w, e0=FLK, e1=FLK + L, seq=w[FLK:FLK + L]))
    return shuf, mot, tr


def share80(rows, profs):
    if not rows: return float('nan')
    return round(sum(best_prof(profs, r)[2] >= MATCH for r in rows) / len(rows), 3)


def ref_offsets(core, ref):
    """refined core vs v4 reference: 'core = reference a-b' (1-based) or extension"""
    if len(core) <= len(ref):
        h = edlib.align(core, ref, mode='HW', task='locations'); s, e = h['locations'][0]
        return f'core = reference {s + 1}-{e + 1} (left {s:+d} bp, right {-(len(ref) - e - 1):+d} bp; {h["editDistance"]} edits)', s, len(ref) - e - 1
    h = edlib.align(ref, core, mode='HW', task='locations'); s, e = h['locations'][0]
    return f'core extends reference (left {-s:+d} bp, right {len(core) - e - 1:+d} bp outward; {h["editDistance"]} edits)', -s, -(len(core) - e - 1)


# ------------------------------------------------------------------ modules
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


# ------------------------------------------------------------------ main
if __name__ == '__main__':
    D = {}
    for G in ('Gar', 'Mac'):
        D[G] = dict(el={r['element']: r for r in read(f'{C4}/{G}_elements.tsv')}, cp=read(f'{C4}/{G}_element_copies.tsv'),
                    jb=read(f'{C4}/{G}_module_boundaries.tsv'), it=read(f'{C4}/{G}_interruptions.tsv'),
                    cm=read(f'{C4}/{G}_cluster_members.tsv'), mem=read(f'{C4}/{G}_element_members.tsv'), cmp=[r for r in read(f'{C4}/{G}_compounds.tsv') if r['class'] not in ('plain (motif)n',)])
        D[G]['cmset'] = {(r['chrom'], r['start0']) for r in D[G]['cm']}
        say(G, 'loaded', len(D[G]['cp']), 'copies')
    cat = {(r['genome'], r['block']): r for r in read(f'{C4}/catalogue/catalogue_all.tsv')}
    FAMROWS, CTRL, MODS, STATE = [], [], [], {}
    for G, fam, role in FAMS:
        d = D[G]; el = d['el'][fam]; ref = el['reference_sequence']; motif = el['motif']
        rows = copy_rows(G, fam, d['cp']); jrows = junction_rows(G, fam, ref, motif, d['jb'])
        say(fam, 'copies', len(rows), 'junction E-like', len(jrows))
        # flank continuation of the terminal motif (H4 descriptor, v4 copies)
        def contin(r, side):
            e = r['w'][r['e0']:r['e1']]; s = e if side == 'L' else e[::-1]; k, u = term_run(s)
            if not k: return False
            fl = r['w'][:r['e0']][::-1] if side == 'L' else r['w'][r['e1']:]
            u2 = u[::-1] if side == 'L' else u   # unit read outward
            per = (u2 * 20)
            return any(fl[:len(u)] == per[i:i + len(u)] for i in range(len(u)))
        contL = np.mean([contin(r, 'L') for r in rows]); contR = np.mean([contin(r, 'R') for r in rows])
        # family-wide MSA (all copies + flagged junction rows)
        allrows = rows + jrows
        R = refine(allrows, fam)
        say(fam, 'anchor', R['anchor'], R['anchor_share'], 'core', R.get('profile'), 'ambL', R.get('ambL_seq'), 'ambR', R.get('ambR_seq'))
        # subgroups: member clusters whose consensus is < 80 % to the reference with >= 5 copies
        memc = {m['member_cluster']: m['member_consensus'] for m in d['mem'] if m['element'] == fam}
        byM = collections.defaultdict(list)
        for r in rows: byM[r['member']].append(r)
        subs = {mc: rs for mc, rs in byM.items() if len(rs) >= 5 and gid(memc.get(mc, ''), ref) < MATCH}
        mainrows = [r for r in rows if r['member'] not in subs]
        profs = [('core', R['profile'])] if R.get('core') else []
        SUB = {}
        for mc, rs in [('main', mainrows)] + sorted(subs.items()):
            if len(rs) < 5 or (mc == 'main' and not subs): continue
            cp_ = [dict(r) for r in rs]; S = refine(cp_, f'{fam} {mc}')
            SUB[mc] = (S, cp_)
            if S and S.get('core') and S['profile'] not in [p for _, p in profs]: profs.append((f'{mc} ({len(S["profile"])} bp)', S['profile']))
        say(fam, 'profiles', profs)
        # identities
        pcopy = []
        for r in rows:
            g0 = gid(r['seq'], ref); h_ref = win_hit(ref, r); bp = best_prof(profs, r) if profs else None; hm = win_hit(profs[0][1], r) if profs else (0, '', '', None)
            rs = r.get('seg'); c = coords(r, *rs) if rs else ('', '')
            pcopy.append(dict(genome=G, element_v4=fam, member_cluster_v4=r['member'], block_v4=r['block'], chrom=r['chrom'], start0_v4=r['start0'], end_v4=r['end'],
                              strand=r['strand'], sequence_v4=r['seq'], v4_variants=r['v4_variants'], id_pipeline_vs_reference=round(g0, 1),
                              id_window_vs_reference=round(h_ref[0], 1), id_window_vs_refined_core=round(hm[0], 1),
                              best_refined_profile=bp[0] if bp else '', id_best_refined=round(bp[2], 1) if bp else 0,
                              refined_start0=c[0], refined_end=c[1], refined_segment_msa=r['w'][rs[0]:rs[1]] if rs else '',
                              refined_fingerprint_indel_aware=bp[4] if bp else '', anchored=r.get('anchored'), kind='v4 copy'))
        for r in jrows:
            bp = best_prof(profs, r) if profs else None
            pcopy.append(dict(genome=G, element_v4=fam, member_cluster_v4='', block_v4=r['block'], chrom=r['chrom'], start0_v4=r['start0'], end_v4=r['end'],
                              strand=r['strand'], sequence_v4=r['seq'], v4_variants='', id_pipeline_vs_reference=round(gid(r['seq'], ref), 1),
                              id_window_vs_reference=round(win_hit(ref, r)[0], 1), id_window_vs_refined_core=round(win_hit(profs[0][1], r)[0], 1) if profs else 0,
                              best_refined_profile=bp[0] if bp else '', id_best_refined=round(bp[2], 1) if bp else 0, refined_start0='', refined_end='',
                              refined_segment_msa='', refined_fingerprint_indel_aware=bp[4] if bp else '', anchored=r.get('anchored'),
                              kind=f'FLAGGED E-like inside recurring junction {r["junction"]} (not counted, junction not split)'))
        io.write_table(f'{RES}/emsa_copies_{fam}.tsv', pcopy)
        cps = [p for p in pcopy if p['kind'] == 'v4 copy']; jps = [p for p in pcopy if p['kind'] != 'v4 copy']
        sh = lambda key, L: round(sum(p[key] >= MATCH for p in L) / len(L), 3) if L else float('nan')
        fpv4 = collections.Counter(p['v4_variants'] for p in cps); fpn = collections.Counter(p['refined_fingerprint_indel_aware'] for p in cps)
        insh = np.mean(['ins' in p['refined_fingerprint_indel_aware'] for p in cps])
        vc = collections.Counter(v for p in cps for v in p['refined_fingerprint_indel_aware'].split(';') if v)
        # controls
        shuf, mot, tr = neg_rows(G, fam, rows, d['it'], d['cmset'], d['cmp'], motif)
        cres = {}
        for nm, cr in (('NEG-shuffle', shuf), ('NEG-motif', mot), ('NEG-tract', tr)):
            cr = [dict(x) for x in cr]; C = refine(cr, f'{fam} {nm}') if len(cr) >= 3 else None
            own = share80(cr, [('c', C['profile'])]) if C and C.get('core') else 0.0
            cres[nm] = dict(n=len(cr), core=bool(C and C.get('core')), core_len=C.get('core_len', 0) if C else 0, anchor=C['anchor'] if C else '',
                            anchor_share=C['anchor_share'] if C else 0, own_share80=own, fam_ref_share80=share80(cr, [('r', ref)]),
                            fam_refined_share80=share80(cr, profs) if profs else float('nan'), fam_core_share80=share80(cr, profs[:1]) if profs else float('nan'), rows=cr, res=C)
            CTRL.append(dict(genome=G, element_v4=fam, control=nm, windows=len(cr), core_found=cres[nm]['core'], anchor=cres[nm]['anchor'] or '-',
                             anchor_share=cres[nm]['anchor_share'], core_len=cres[nm]['core_len'], control_share80_to_own_profile=own,
                             false_share80_to_family_reference=cres[nm]['fam_ref_share80'], false_share80_to_family_refined_profiles=cres[nm]['fam_refined_share80'], false_share80_to_family_core_only=cres[nm]['fam_core_share80']))
            say(fam, nm, CTRL[-1])
        # held-out: refine on a random half, test on the other half
        hr = random.Random(5); idx = list(range(len(rows))); hr.shuffle(idx); A = [dict(rows[i]) for i in idx[:len(idx) // 2]]; B = [dict(rows[i]) for i in idx[len(idx) // 2:]]
        RA = refine(A, f'{fam} half A'); RB = refine(B, f'{fam} half B')
        pA = [('A', RA['profile'])] if RA and RA.get('core') else []
        bySubA = collections.defaultdict(list)
        for r in A:
            if r['member'] in subs: bySubA[r['member']].append(r)
        for mc, rs in bySubA.items():
            if len(rs) >= 3:
                S = refine([dict(r) for r in rs], 'A ' + mc)
                if S and S.get('core'): pA.append((mc, S['profile']))
        ho = dict(test_n=len(B), test_share80_refined_from_A=share80(B, pA) if pA else 0.0, test_share80_reference=share80(B, [('r', ref)]),
                  core_A=RA.get('profile', '') if RA else '', core_B=RB.get('profile', '') if RB else '')
        ho['core_A_vs_B_edits'] = edlib.align(ho['core_A'], ho['core_B'], mode='NW')['editDistance'] if ho['core_A'] and ho['core_B'] else ''
        say(fam, 'held-out', ho)
        # modules
        refinable = bool(R.get('core'))
        blocks = sorted({r['block'] for r in rows}, key=int)
        # no informative core -> no refinement proposed: every v4 copy kept (modules unchanged by construction)
        okset = {(p['chrom'], p['start0_v4']) for p in cps if (p['id_best_refined'] >= MATCH or not refinable)}
        refok = {(p['chrom'], p['start0_v4']) for p in cps if p['id_window_vs_reference'] >= MATCH}
        short = lambda e: e.split('_')[-1]
        bycp = collections.defaultdict(list)
        for c in d['cp']:
            if c['block'] in blocks and c['motif'] == motif: bycp[c['block']].append(c)
        nmod = nchg = nchg_ref = lost = lost_ref = conf_loss = 0; famc = famk = 0; cls = collections.Counter()
        for b in blocks:
            cr_ = cat.get((G, b)); cpb = bycp[b]
            if not cr_: continue
            a0, a1 = int(cr_['start0']), int(cr_['end']); bounds = [int(x) for x in cr_['module_boundaries'].split(' / ') if x.strip()]
            orig = [(int(c['start0']), int(c['end']), short(c['element'])) for c in cpb]
            refd = [(int(c['start0']), int(c['end']), short(c['element'])) for c in cpb if c['element'] != fam or (c['chrom'], int(c['start0'])) in okset]
            refr = [(int(c['start0']), int(c['end']), short(c['element'])) for c in cpb if c['element'] != fam or (c['chrom'], int(c['start0'])) in refok]
            to, tn, trf = tokens(orig, bounds, a0, a1), tokens(refd, bounds, a0, a1), tokens(refr, bounds, a0, a1)
            ch = sum(x != y for x, y in zip(to, tn)); chr_ = sum(x != y for x, y in zip(to, trf))
            nf = sum(c['element'] == fam for c in cpb); nk = sum(c['element'] == fam and (c['chrom'], int(c['start0'])) in okset for c in cpb)
            famc += nf; famk += nk; nmod += len(to); nchg += ch; nchg_ref += chr_; cls[cr_['class']] += 1
            if cr_['class'] in ('CONFIRMED', 'CANDIDATE') and ch: conf_loss += 1
            MODS.append(dict(genome=G, element_v4=fam, block=b, chrom=cr_['chrom'], start0=a0, end=a1, catalogue_class=cr_['class'], modules=len(to),
                             family_copies_v4=nf, family_copies_kept_refined=nk, modules_changed_refined=ch, modules_changed_reference_filter=chr_,
                             element_order_v4=' | '.join(to[:12]), element_order_refined=' | '.join(tn[:12])))
        # TSV row
        o_txt, oL, oR = ref_offsets(R['profile'], ref) if R.get('core') else ('no core', '', '')
        verdict = ('NOT REFINABLE: no informative core shared by >= 50 % of copies (low-information, tract-like element); v4 kept' if not refinable else
                   'core supported' + (' and held-out halves agree' if ho['core_A_vs_B_edits'] == 0 else ' (held-out halves differ by %s edit(s))' % ho['core_A_vs_B_edits']))
        FAMROWS.append(dict(
            genome=G, element_v4=fam, family_role=role, refinement_verdict=verdict, motif=motif, copies_v4=len(rows), member_clusters_v4=len(byM),
            subgroups_aligned_separately=', '.join(f'{mc} n={len(rs)} {memc.get(mc, "")}' for mc, rs in sorted(subs.items())) or 'none',
            junction_E_like_flagged=len(jrows), reference_v4=ref, reference_bp=len(ref),
            original_boundary='v4 reference 1-%d; called copies %d-%d bp (median %d)' % (len(ref), min(r['e1'] - r['e0'] for r in rows), max(r['e1'] - r['e0'] for r in rows), int(np.median([r['e1'] - r['e0'] for r in rows]))),
            anchor=R['anchor'], anchor_share=R['anchor_share'], refined_core_profile=R.get('profile', ''), core_bp=R.get('core_len', 0),
            core_unique_bases=R.get('unique', 0), core_tract_compatible_bases=R.get('motiflike', 0), refined_boundary_vs_reference=o_txt,
            ambiguous_terminal_bases_L=f"{R.get('ambL', 0)} {R.get('ambL_seq', '')}".strip(), ambiguous_terminal_bases_R=f"{R.get('ambR', 0)} {R.get('ambR_seq', '')}".strip(),
            neighbour_tract_unit_L=R.get('unitL', ''), neighbour_tract_unit_R=R.get('unitR', ''),
            alternative_boundary_placements_L=R.get('altL', ''), alternative_boundary_placements_R=R.get('altR', ''),
            extended_profile_lowercase_ambiguous=R.get('ext_profile', ''), length_variant_profiles='; '.join(f'{n}={p}' for n, p in profs),
            flank_continues_terminal_motif_L=round(contL, 3), flank_continues_terminal_motif_R=round(contR, 3),
            share80_pipeline_copy_vs_reference=sh('id_pipeline_vs_reference', cps), share80_window_vs_reference=sh('id_window_vs_reference', cps),
            share80_refined_core=sh('id_window_vs_refined_core', cps), share80_refined_best_profile=sh('id_best_refined', cps),
            junction_E_like_share80_refined=sh('id_best_refined', jps), junction_E_like_share80_reference=sh('id_window_vs_reference', jps),
            fingerprints_v4_distinct=len(fpv4), fingerprints_refined_distinct=len(fpn), share_copies_with_insertion=round(float(insh), 3),
            top_variants_refined='; '.join(f'{v} x{n}' for v, n in vc.most_common(5)),
            NEG_shuffle_core='%s (anchor share %.2f, core %d bp, own share80 %.2f)' % ('FOUND' if cres['NEG-shuffle']['core'] else 'none', cres['NEG-shuffle']['anchor_share'], cres['NEG-shuffle']['core_len'], cres['NEG-shuffle']['own_share80']),
            NEG_motif_core='%s (anchor share %.2f, core %d bp, own share80 %.2f)' % ('FOUND' if cres['NEG-motif']['core'] else 'none', cres['NEG-motif']['anchor_share'], cres['NEG-motif']['core_len'], cres['NEG-motif']['own_share80']),
            NEG_tract_core='%s (anchor share %.2f, core %d bp, own share80 %.2f)' % ('FOUND' if cres['NEG-tract']['core'] else 'none', cres['NEG-tract']['anchor_share'], cres['NEG-tract']['core_len'], cres['NEG-tract']['own_share80']),
            NEG_false_share80_reference='shuffle %.2f / motif %.2f / tract %.2f' % tuple(cres[k]['fam_ref_share80'] for k in ('NEG-shuffle', 'NEG-motif', 'NEG-tract')),
            NEG_false_share80_refined_core='shuffle %.2f / motif %.2f / tract %.2f' % tuple(cres[k]['fam_core_share80'] for k in ('NEG-shuffle', 'NEG-motif', 'NEG-tract')),
            NEG_false_share80_refined_all_profiles='shuffle %.2f / motif %.2f / tract %.2f' % tuple(cres[k]['fam_refined_share80'] for k in ('NEG-shuffle', 'NEG-motif', 'NEG-tract')),
            heldout_test_n=ho['test_n'], heldout_share80_refined_from_half_A=ho['test_share80_refined_from_A'], heldout_share80_reference=ho['test_share80_reference'],
            heldout_core_A=ho['core_A'], heldout_core_B=ho['core_B'], heldout_core_A_vs_B_edits=ho['core_A_vs_B_edits'],
            blocks_with_family=len(blocks), blocks_by_class='; '.join(f'{k} {v}' for k, v in sorted(cls.items())), modules_in_blocks=nmod,
            family_copies_in_blocks_v4=famc, family_copies_kept_refined=famk, modules_changed_refined=nchg, modules_changed_reference80_filter=nchg_ref,
            CONFIRMED_or_CANDIDATE_blocks_with_changed_modules=conf_loss))
        STATE[fam] = dict(G=G, role=role, ref=ref, R=R, rows=allrows, SUB={k: (v[0], v[1]) for k, v in SUB.items()}, profs=profs, ctrl={k: dict(res=v['res'], rows=v['rows']) for k, v in cres.items()},
                          ho=ho, row=FAMROWS[-1], cps=cps)
    io.write_table(f'{RES}/emsa_family.tsv', FAMROWS); io.write_table(f'{RES}/emsa_controls.tsv', CTRL); io.write_table(f'{RES}/emsa_modules.tsv', MODS)
    pickle.dump(STATE, open(f'{RES}/emsa_state.pkl', 'wb'))
    say('done')
