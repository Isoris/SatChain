"""e_survey_context.py  (2026-11-20, E-element survey)
Context, flank homology, controls and summaries for the genome-wide element scan (e_survey_scan.py).
Context of each occurrence (at its midpoint), flags for every layer plus one primary context by priority:
  own_compound (Mac_SAT01513 array for SAT01513 elements; a compounds block whose compound_type lists the element, or a
  called copy, for library elements; same genome only) > other_compound_same_motif > compound_other_motif >
  simple_seq_same_motif / simple_seq_other_motif (v4.9 Micro/LowC runs, or detector calls with period <= 9) >
  satellite (other v4.9 run family or step-02 array) > TE (EDTA class) > exon > intron (LiftOn gene) > none.
Flanks: 200 bp each side, in element orientation. Masked before comparison: simple sequence (periodic stretches,
period 1-6, >= 8 matching positions in a row) and element copies (strict = every scanned real element; lenient = only the
focal element). Flank homology = number of distinct 12-mers (unmasked) shared on the same side by two occurrences at
different genomic positions; an edge needs >= T_EDGE shared 12-mers (strict masking); groups = connected components
(both genomes together). 12-mers present in > KCAP occurrences are skipped (high-copy repeats; counted in a column).
Controls: NEG- shuffled elements (scan), NEG- random genome positions matched for masked flank fraction (flank pairs),
POS- BISER segmental-duplication pairs (flank pairs), POS- E1 inside Mac_SAT01513, POS- recall of called library copies.
Outputs in extras/e_survey_2026-11-20/."""
import sys, os, gzip, re, random, array, bisect
from collections import defaultdict, Counter
import numpy as np
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import io, seq as sq
B = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18/'; OUT = B + 'extras/e_survey_2026-11-20/'
ANN = 'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_{G}/'
FA = ANN + 'fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa'
LIB = 'compounds_v2'
FL, KM, T_EDGE, KCAP, MAXOCC = 200, 12, 8, 300, 2500
GEN = ('Gar', 'Mac')
def canon(u):
    u = u.upper(); c = [u[i:] + u[:i] for i in range(len(u))]; r = sq.rc(u); c += [r[i:] + r[:i] for i in range(len(r))]; return min(c)
class Iv:
    """point-in-interval lookup per chromosome (intervals may overlap)"""
    def __init__(self): self.d = defaultdict(lambda: (array.array('i'), array.array('i'), []))
    def add(self, ch, s, e, lab):
        a = self.d[ch]; a[0].append(s); a[1].append(e); a[2].append(lab)
    def done(self):
        self.x = {}
        for ch, (s, e, l) in self.d.items():
            s = np.frombuffer(s, np.int32) if len(s) else np.zeros(0, np.int32); e = np.frombuffer(e, np.int32) if len(e) else np.zeros(0, np.int32)
            o = np.argsort(s, kind='stable'); s, e = s[o], e[o]; l = [l[i] for i in o]
            self.x[ch] = (s, e, np.maximum.accumulate(e) if len(e) else e, l)
        self.d = None; return self
    def at(self, ch, p):
        if ch not in self.x: return []
        s, e, cm, l = self.x[ch]; i = int(np.searchsorted(s, p, 'right')) - 1; res = []
        while i >= 0 and cm[i] > p:
            if e[i] > p: res.append(l[i])
            i -= 1
        return res
def load_ann(G):
    A = {}
    cat = Iv(); arr = Iv(); det = Iv()
    for r in io.rows(B + f'run/cat59/59_catalogue_{G}.tsv'): cat.add(r['chrom'], int(r['start0']), int(r['end']), r['family'])
    for r in io.rows(B + f'out/fClaHyb_{G}_satellites/02_satellite_arrays.tsv'): arr.add(r['chrom'], int(r['start_0based']), int(r['end']), r['array_id'])
    with gzip.open(B + f'extras/underdetected_2026-11-20/detector_scan_{G}.tsv.gz', 'rt') as fh:
        h = fh.readline().rstrip('\n').split('\t'); I = {x: i for i, x in enumerate(h)}
        for l in fh:
            f = l.rstrip('\n').split('\t')
            det.add(f[I['chrom']], int(f[I['start']]), int(f[I['end']]), (int(f[I['primitive_bp']]), f[I['unit']]))
    comp = Iv()
    for r in io.rows(B + f'extras/{LIB}/{G}_compounds.tsv'):
        if r['class'] == 'compound': comp.add(r['chrom'], int(r['start0']), int(r['end']), (r['motif'], set(r['compound_type'].split('+'))))
    cop = Iv()
    for r in io.rows(B + f'extras/{LIB}/{G}_element_copies.tsv'): cop.add(r['chrom'], int(r['start0']) - 2, int(r['end']) + 2, r['element'])
    te = Iv()
    with gzip.open(ANN.format(G=G) + f'fClaHyb_{G}_repeats_EDTA/fClaHyb_{G}.TEanno.sorted.gff3.gz', 'rt') as fh:
        for l in fh:
            if l[0] == '#': continue
            f = l.split('\t')
            if len(f) < 9 or f[2] in ('target_site_duplication', 'repeat_region'): continue
            m = re.search(r'classification=([^;\n]+)', f[8])
            if m: te.add(f[0], int(f[3]) - 1, int(f[4]), m.group(1))
    gene = Iv(); exon = Iv()
    with gzip.open(ANN.format(G=G) + f'fClaHyb_{G}_genes_lifton/fClaHyb_{G}.lifton.sorted.gff3.gz', 'rt') as fh:
        for l in fh:
            if l[0] == '#': continue
            f = l.split('\t')
            if len(f) < 9: continue
            if f[2] == 'gene':
                m = re.search(r'(?:gene_name|Name)=([^;\n]+)', f[8]); gene.add(f[0], int(f[3]) - 1, int(f[4]), m.group(1) if m else 'gene')
            elif f[2] == 'exon': exon.add(f[0], int(f[3]) - 1, int(f[4]), 1)
    for k, v in dict(cat=cat, arr=arr, det=det, comp=comp, cop=cop, te=te, gene=gene, exon=exon).items(): A[k] = v.done()
    sat = [r for r in io.rows(B + f'out/fClaHyb_{G}_satellites/02_satellite_arrays.tsv') if r['array_id'] == f'{G}_SAT01513']
    A['sat01513'] = (sat[0]['chrom'], int(sat[0]['start_0based']), int(sat[0]['end'])) if sat else None
    return A
def fam_motif(f):
    m = re.search(r'(Micro|LowC)_([ACGT]+)$', f); return canon(m.group(2)) if m else None
def context(A, G, el, ch, s, e):
    p = (s + e) // 2; c = {}
    name = el['parent']; short = name.split('_')[-1]; motif = el['motif']
    own = False
    if el['source'] == 'Mac_SAT01513':
        if G == 'Mac' and A['sat01513'] and A['sat01513'][0] == ch and A['sat01513'][1] <= p < A['sat01513'][2]: own = True
    elif el['genome_of_library'] == G:
        if name in A['cop'].at(ch, p): own = True
    comps = A['comp'].at(ch, p)
    if el['source'] != 'Mac_SAT01513' and el['genome_of_library'] == G and any(m == motif and short in t for m, t in comps): own = True
    c['own_compound'] = own
    c['compound_motifs'] = ','.join(sorted({m for m, t in comps}))
    cat = A['cat'].at(ch, p); c['v49_run_family'] = ','.join(sorted(set(cat)))
    c['step02_array'] = ','.join(sorted(set(A['arr'].at(ch, p))))
    dt = A['det'].at(ch, p); c['detector_units'] = ','.join(sorted({canon(u) if pb <= 9 else f'{pb}bp' for pb, u in dt}))
    simple = {fam_motif(f) for f in cat if fam_motif(f)} | {canon(u) for pb, u in dt if pb <= 9}
    c['simple_motifs'] = ','.join(sorted(simple))
    te = A['te'].at(ch, p); c['TE_class'] = te[0] if te else ''
    g = A['gene'].at(ch, p); c['gene'] = g[0] if g else ''; c['exon'] = bool(A['exon'].at(ch, p))
    satfam = [f for f in cat if not fam_motif(f)]
    c['in_tandem_region'] = bool(cat or c['step02_array'] or dt or comps)
    if own: pc = 'own_compound'
    elif motif in c['compound_motifs'].split(','): pc = 'other_compound_same_motif'
    elif comps: pc = 'compound_other_motif'
    elif motif in simple: pc = 'simple_seq_same_motif'
    elif simple: pc = 'simple_seq_other_motif'
    elif satfam or c['step02_array'] or dt: pc = 'satellite_or_other_tandem'
    elif te: pc = 'TE:' + te[0].split('/')[0]
    elif c['exon']: pc = 'gene_exon'
    elif g: pc = 'gene_intron'
    else: pc = 'none'
    c['primary_context'] = pc
    return c
def simple_mask(s):
    n = len(s); m = bytearray(n)
    for p in range(1, 7):
        run = 0
        for i in range(n - p):
            if s[i] == s[i + p] and s[i] != 'N': run += 1
            else:
                if run >= 8:
                    for j in range(i - run, i + p): m[j] = 1
                run = 0
        if run >= 8:
            for j in range(n - p - run, n): m[j] = 1
    for i, ch in enumerate(s):
        if ch == 'N': m[i] = 1
    return m
def cover(iv, lo, hi):
    """positions in [lo, hi) covered by sorted intervals iv (element copies are < 100 bp long)"""
    i = bisect.bisect_left(iv, (lo - 100, 0)); out = set()
    while i < len(iv) and iv[i][0] < hi:
        a, b = iv[i]
        if b > lo: out.update(range(max(a, lo), min(b, hi)))
        i += 1
    return out
def flanks(fa, ch, s, e, st):
    """left/right flank strings in element orientation with genome coordinate of each base"""
    Ls, Rs = fa.get(ch, max(0, s - FL), s), fa.get(ch, e, e + FL)
    Lc = list(range(s - len(Ls), s)); Rc = list(range(e, e + len(Rs)))
    if st == '+': return (Ls, Lc), (Rs, Rc)
    return (sq.rc(Rs), Rc[::-1]), (sq.rc(Ls), Lc[::-1])
def kmerset(seqc, mask_pos, extra_mask):
    s, c = seqc; m = simple_mask(s); out = {}
    for i, x in enumerate(c):
        if x in extra_mask: m[i] = 1
    for i in range(len(s) - KM + 1):
        if not any(m[i:i + KM]): out.setdefault(s[i:i + KM], c[i])
    return out, (sum(m) / len(s) if s else 1.0)
def pair_edges(occ_k, cap=KCAP):
    """occ_k: list of (dictL, dictR) kmer->genomic key. returns Counter{(i,j): shared} and number of capped k-mers"""
    idx = defaultdict(list)
    for i, (dl, dr) in enumerate(occ_k):
        for k, g in dl.items(): idx[('L', k)].append((i, g))
        for k, g in dr.items(): idx[('R', k)].append((i, g))
    pc = Counter(); capped = 0
    for k, lst in idx.items():
        if len(lst) < 2: continue
        if len(lst) > cap: capped += 1; continue
        for a in range(len(lst)):
            for b in range(a + 1, len(lst)):
                i, gi = lst[a]; j, gj = lst[b]
                if i != j and gi != gj: pc[(min(i, j), max(i, j))] += 1
    return pc, capped
def uf_groups(n, edges):
    par = list(range(n))
    def f(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    for i, j in edges: par[f(i)] = f(j)
    return [f(i) for i in range(n)]
HITCOLS = ['genome', 'element', 'chrom', 'start0', 'end', 'strand', 'edits', 'k', 'cigar', 'class', 'matched_sequence_element_orientation']
CTXCOLS = ['primary_context', 'own_compound', 'compound_motifs', 'simple_motifs', 'v49_run_family', 'step02_array', 'detector_units', 'TE_class', 'gene', 'exon', 'in_tandem_region']
FLCOLS = ['flank_analysed', 'flank_masked_frac', 'flank_kmers_strict', 'max_shared_12mers_strict', 'max_shared_12mers_lenient', 'flank_partners', 'flank_group', 'flank_group_size', 'partner_in_tandem', 'partner_in_own_compound', 'partner_other_genome']
def main():
    """memory-light: contexts streamed to tmp/occ_ctx_{G}.tsv; only a compact tuple per real hit is kept in memory"""
    els = {r['element']: r for r in io.rows(OUT + 'elements_scanned.tsv')}
    occ = []; neg = Counter()        # occ item: [G, element, chrom, s, e, strand, in_tandem, own, (G, row)]
    for G in GEN:
        A = load_ann(G); print(G, 'annotation loaded', flush=True)
        files = [f for f in sorted(os.listdir(OUT + 'tmp')) if f.startswith(f'hits_{G}_') and f.split('.')[0].split('_')[-1] in ('sat', 'lib', 'libGar', 'libMac', 'libMacRest', 'satlibGar', 'all')]
        print(G, 'hit files', files, flush=True)
        row = 0
        with open(OUT + f'tmp/occ_ctx_{G}.tsv', 'w', newline='\n') as fo:
            fo.write('\t'.join(HITCOLS + CTXCOLS) + '\n')
            for f in files:
                with (gzip.open(OUT + 'tmp/' + f, 'rt') if f.endswith('.gz') else open(OUT + 'tmp/' + f)) as fh:
                    h = fh.readline().rstrip('\n').split('\t'); I = {x: i for i, x in enumerate(h)}
                    for l in fh:
                        v = l.rstrip('\n').split('\t'); el = els[v[I['element']]]; s, e = int(v[I['start0']]), int(v[I['end']])
                        c = context(A, G, el, v[I['chrom']], s, e)
                        if v[I['kind']] == 'real':
                            fo.write('\t'.join([v[I[x]] for x in HITCOLS] + [str(c[x]) for x in CTXCOLS]) + '\n')
                            occ.append([G, v[I['element']], v[I['chrom']], s, e, v[I['strand']], c['in_tandem_region'], c['own_compound'], (G, row)]); row += 1
                        else:
                            neg[(G, el['parent'], v[I['element']], c['primary_context'], c['in_tandem_region'])] += 1
        print(G, 'contexts done', row, flush=True)
        hits_by = defaultdict(list)
        for o in occ:
            if o[0] == G: hits_by[(o[1], o[2])].append((o[3], o[4]))
        def found(name, ch, s, e): return any(a < e and b > s for a, b in hits_by.get((name, ch), []))
        rec = []
        if G == 'Mac':
            sat_copies = io.rows(B + 'extras/ACn_split_check/Mac_SAT01513_element_copies.tsv')
            for nm, r in els.items():
                if r['kind'] != 'real' or r['source'] != 'Mac_SAT01513': continue
                ids = ['E3', 'E5', 'E6'] if nm == 'SAT01513_E3/5/6' else [nm.split('_')[1]]
                cc = [x for x in sat_copies if x['element'] in ids]
                rec.append(('Mac', nm, len(cc), sum(found(nm, 'C_mac_LG22', int(x['start0']), int(x['end'])) for x in cc)))
        libc = defaultdict(list)
        for x in io.rows(B + f'extras/{LIB}/{G}_element_copies.tsv'): libc[x['element']].append(x)
        for nm, r in els.items():
            if r['kind'] == 'real' and r['source'] != 'Mac_SAT01513' and r['genome_of_library'] == G:
                cc = libc.get(nm, []); rec.append((G, nm, len(cc), sum(found(nm, x['chrom'], int(x['start0']), int(x['end'])) for x in cc)))
        io.write_table(OUT + f'tmp/recall_{G}.tsv', rec, 'genome\telement\tcalled_copies\trecovered_by_scan')
        del A, hits_by
    io.write_table(OUT + 'tmp/neg_hits_context.tsv', [k + (v,) for k, v in sorted(neg.items())], 'genome\tparent\tshuffle\tprimary_context\tin_tandem_region\tcount')
    # ---- flanks ----
    fas = {G: io.Fasta(FA.format(G=G)) for G in GEN}
    elem_iv = defaultdict(list)
    for o in occ: elem_iv[(o[0], o[2])].append((o[3], o[4]))
    for v in elem_iv.values(): v.sort()
    byel = defaultdict(list)
    for i, o in enumerate(occ): byel[o[1]].append(i)
    rnd = random.Random(11); FR = {}; masked = []
    for nm, ids in byel.items():
        if len(ids) > MAXOCC:
            keep = [i for i in ids if occ[i][6] and occ[i][7]][:MAXOCC]; ks_ = set(keep)
            rest = [i for i in ids if i not in ks_]; rnd.shuffle(rest); sel = keep + rest[:max(0, MAXOCC - len(keep))]
        else: sel = list(ids)
        sel = sorted(sel); ks = []; ksl = []; info = []
        fiv = defaultdict(list)
        for i in ids: fiv[(occ[i][0], occ[i][2])].append((occ[i][3], occ[i][4]))
        for v in fiv.values(): v.sort()
        for i in sel:
            G, _, ch, s0, e0, st = occ[i][:6]
            L, R = flanks(fas[G], ch, s0, e0, st)
            lo, hi = s0 - FL - 1, e0 + FL + 1
            ep = cover(elem_iv[(G, ch)], lo, hi); fp = cover(fiv[(G, ch)], lo, hi)
            (kl, ml), (kr, mr) = kmerset(L, None, ep), kmerset(R, None, ep)
            (kl2, _), (kr2, _) = kmerset(L, None, fp), kmerset(R, None, fp)
            tag = lambda d: {k: (G, ch, v) for k, v in d.items()}
            ks.append((tag(kl), tag(kr))); ksl.append((tag(kl2), tag(kr2)))
            info.append((round((ml + mr) / 2, 3), len(kl) + len(kr))); masked.append((ml + mr) / 2)
        pc, cap = pair_edges(ks); pcl, _ = pair_edges(ksl)
        edges = [p for p, v in pc.items() if v >= T_EDGE]
        gr = uf_groups(len(sel), edges); size = Counter(gr)
        tand = {j for j, i in enumerate(sel) if occ[i][6]}; own = {j for j, i in enumerate(sel) if occ[i][7]}
        nb = defaultdict(set)
        for a, b in edges: nb[a].add(b); nb[b].add(a)
        best = defaultdict(int); bestl = defaultdict(int)
        for (a, b), v in pc.items(): best[a] = max(best[a], v); best[b] = max(best[b], v)
        for (a, b), v in pcl.items(): bestl[a] = max(bestl[a], v); bestl[b] = max(bestl[b], v)
        gid = {g: f'{nm}_fg{n+1}' for n, g in enumerate(sorted({g for g in gr if size[g] > 1}, key=lambda g: -size[g]))}
        for j, i in enumerate(sel):
            g = gr[j]
            FR[occ[i][8]] = [True, info[j][0], info[j][1], best[j], bestl[j], len(nb[j]), gid.get(g, 'singleton'), size[g], bool(nb[j] & tand), bool(nb[j] & own),
                             any(occ[sel[x]][0] != occ[i][0] for x in nb[j])]
        del ks, ksl, pc, pcl
        print('flanks', nm, len(ids), len(sel), 'edges', len(edges), 'capped', cap, flush=True)
    with gzip.open(OUT + 'occurrences.tsv.gz', 'wt', newline='\n') as fo:
        fo.write('\t'.join(HITCOLS + CTXCOLS + FLCOLS) + '\n')
        for G in GEN:
            with open(OUT + f'tmp/occ_ctx_{G}.tsv') as fh:
                fh.readline()
                for r, l in enumerate(fh):
                    f = FR.get((G, r), [False] + [''] * (len(FLCOLS) - 1))
                    fo.write(l.rstrip('\n') + '\t' + '\t'.join(str(x) for x in f) + '\n')
    print('occurrences written', flush=True)
    flank_controls(fas, masked)
def pos_kmers(fa, G, ch, p, st):
    L, R = flanks(fa, ch, p, p + 1, st)
    (kl, ml), (kr, mr) = kmerset(L, None, set()), kmerset(R, None, set())
    return ({k: (G, ch, v) for k, v in kl.items()}, {k: (G, ch, v) for k, v in kr.items()}), (ml + mr) / 2
def flank_controls(fas, mf):
    rnd = random.Random(5); rows = []
    bins = [0, 0.2, 0.4, 0.6, 0.8, 1.01]
    want = Counter(min(4, int(x / 0.2)) for x in mf); tot = max(1, sum(want.values()))
    target = {b: max(20, round(800 * want[b] / tot)) for b in range(5)}
    # pool: uniform random positions + positions next to detector simple-sequence calls (to reach high masked bins)
    got = defaultdict(list)
    for G in GEN:
        fa = fas[G]; chs = [(c, v[0]) for c, v in fa.idx.items()]; tl = sum(l for c, l in chs)
        det = []
        with gzip.open(B + f'extras/underdetected_2026-11-20/detector_scan_{G}.tsv.gz', 'rt') as fh:
            fh.readline()
            for l in fh:
                f = l.split('\t')
                if int(f[5]) <= 9 and rnd.random() < 0.05: det.append((f[0], int(f[1]), int(f[2])))
        tries = 0; gG = Counter()
        while tries < 30000 and any(gG[b] < target[b] / 2 for b in range(5)):
            tries += 1
            if rnd.random() < 0.5:
                x = rnd.randrange(tl)
                for c, l in chs:
                    if x < l: break
                    x -= l
                ch, p = c, x
            else:
                ch, a, b = det[rnd.randrange(len(det))]; p = rnd.randrange(max(0, a - 150), b + 150)
            k, m = pos_kmers(fa, G, ch, p, rnd.choice('+-'))
            if sum(len(d) for d in k) == 0 and m < 0.99: continue
            b = min(4, int(m / 0.2))
            if gG[b] < target[b] / 2: got[b].append((k, m, G, ch, p)); gG[b] += 1
    allr = [x for b in range(5) for x in got[b]]
    pc, cap = pair_edges([x[0] for x in allr])
    n = len(allr); npairs = n * (n - 1) // 2; ne = sum(1 for v in pc.values() if v >= T_EDGE)
    partner = Counter(); mx = Counter()
    for (a, b), v in pc.items():
        mx[a] = max(mx[a], v); mx[b] = max(mx[b], v)
        if v >= T_EDGE: partner[a] += 1; partner[b] += 1
    io.write_table(OUT + 'tmp/neg_random_positions.tsv', [(x[2], x[3], x[4], round(x[1], 3), mx[i], partner[i]) for i, x in enumerate(allr)], 'genome	chrom	pos	masked_frac	max_shared_12mers	partners')
    rows.append(('NEG-random_matched_positions', 'all', n, npairs, ne, round(ne / max(1, npairs), 6), round(len(partner) / max(1, n), 4), f'masked-fraction bins {dict((b, len(got[b])) for b in range(5))}; capped k-mers {cap}'))
    for b in range(5):
        ids = [i for i, x in enumerate(allr) if min(4, int(x[1] / 0.2)) == b]; s = set(ids)
        e = sum(1 for (i, j), v in pc.items() if v >= T_EDGE and i in s and j in s); npp = len(ids) * (len(ids) - 1) // 2
        rows.append(('NEG-random_matched_positions', f'masked {bins[b]:.1f}-{bins[b+1]:.1f}', len(ids), npp, e, round(e / max(1, npp), 6), round(sum(1 for i in ids if partner[i]) / max(1, len(ids)), 4), ''))
    # POS- segmental duplications (BISER), pid 90-99.9, >= 2 kb, anchor 24-mer re-found in the partner copy
    import edlib
    for G in GEN:
        fa = fas[G]; sd = []
        with gzip.open(ANN.format(G=G) + f'fClaHyb_{G}_segmental_duplications/fClaHyb_{G}_LG.biser.segdup.gff3.gz', 'rt') as fh:
            for l in fh:
                if l[0] == '#': continue
                f = l.rstrip('\n').split('\t'); m = re.search(r'Target=(\S+) (\d+) (\d+) ([+-])', f[8]); pid = float(re.search(r'pid=([\d.]+)', f[8]).group(1))
                a, b = int(f[3]) - 1, int(f[4]); ta, tb = int(m.group(2)) - 1, int(m.group(3))
                if 90 <= pid < 99.9 and b - a >= 2000 and tb - ta >= 2000 and abs((b - a) - (tb - ta)) < 0.05 * (b - a) and not (m.group(1) == f[0] and ta < b and tb > a):
                    sd.append((f[0], a, b, m.group(1), ta, tb, f[6], m.group(4), pid))
        rnd.shuffle(sd); res = []
        for ch, a, b, tc, ta, tb, s1, s2, pid in sd:
            if len(res) >= 120: break
            pa = a + (b - a) // 3; anc = fa.get(ch, pa, pa + 24)
            same = (s1 == s2); frac = (pa - a) / (b - a)
            pb = ta + int(frac * (tb - ta)) if same else tb - int(frac * (tb - ta))
            w0 = max(0, pb - 500); w = fa.get(tc, w0, pb + 500)
            q = anc if same else sq.rc(anc)
            al = edlib.align(q, w, mode='HW', task='locations')
            if al['editDistance'] > 3: continue
            st2 = '+' if same else '-'
            loc = w0 + (al['locations'][0][0] if same else al['locations'][0][1] + 1 - 1)
            k1, m1 = pos_kmers(fa, G, ch, pa, '+'); k2, m2 = pos_kmers(fa, G, tc, loc if same else loc, st2)
            p2, _ = pair_edges([k1, k2]); v = p2.get((0, 1), 0)
            res.append((pid, v, round((m1 + m2) / 2, 3)))
        for lo, hi in ((90, 95), (95, 98), (98, 99.9)):
            sel = [x for x in res if lo <= x[0] < hi]
            if sel: rows.append(('POS-segdup_pairs', f'{G} pid {lo}-{hi}', len(sel), len(sel), sum(1 for x in sel if x[1] >= T_EDGE), round(sum(1 for x in sel if x[1] >= T_EDGE) / len(sel), 4), round(float(np.median([x[1] for x in sel])), 1), 'value col7 = median shared 12-mers'))
        io.write_table(OUT + f'tmp/pos_segdup_{G}.tsv', res, 'pid\tshared_12mers\tmasked_frac')
    io.write_table(OUT + 'controls_flank_homology.tsv', rows, 'control\tstratum\tn_positions\tn_pairs\tpairs_with_edge(>=%d shared 12-mers)\tpair_edge_rate\tshare_positions_with_partner_or_median\tnote' % T_EDGE)
    print('flank controls done', flush=True)
if __name__ == '__main__':
    main()
