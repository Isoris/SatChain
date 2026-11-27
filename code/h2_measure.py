"""h2_measure.py (2026-11-21; H2 'insulator / abundance' lane, measurement step).
Question H2: within a genome, is the density of recurring E elements (compound scan v2, status 'element') related to (a) micro-/mini-
satellite content (independent tandem detector, not based on E calls) and (b) the length of UNINTERRUPTED primitive-motif tracts
(measured here directly from the sequence)? Descriptive / associational only.
Inputs (auto-resolved; compounds_v3 has no REPORT.txt on 2026-11-21, so the v2 tables are used):
  extras/compounds_v2/<G>_{regions,elements,element_copies,compounds}.tsv  (code/compound_scan.py)
  extras/underdetected_2026-11-20/detector_scan_<G>.tsv.gz                    (code/underdetected_detector.py)
  F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_<G>/fClaHyb_<G>_genome/fClaHyb_<G>_LG.fa (+ .fai)
  F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_<G>/fClaHyb_<G>_repeats_EDTA/fClaHyb_<G>.TEanno.sorted.gff3.gz
Units:
  LOCI = compound-scan regions (one primitive motif each; v4.9 Micro/LowC runs merged within 2 kb, padded 500 bp).
  WINDOWS = 100-kb genome windows per chromosome.
Tracts (same rule as compound_scan.py step 1, recomputed from sequence): base i is in a run when s[i] == s[i+p] and s[i:i+p] is a
  rotation of the motif (+) or of its reverse complement (-); a tract = one maximal run, length >= max(12, 4p) bp. A tract is
  UNINTERRUPTED by construction (any mismatch ends it). Each tract side is classed by the gap to the neighbouring tract:
  E = the gap holds a copy of an element of this motif with status 'element'; point = gap <= max(4, p+1) bp; nonE = other gap <= 40 bp;
  end = longer gap or region edge. 'nonE-adjacent tracts' = both sides not E. 'Substrate' = tract bp chained through E gaps (E copies
  excised), i.e. the motif stretch between non-E breaks.
Other per-unit values: detector micro / mini / satellite bp (overlap), detector micro bp with the locus motif, mean dinucleotide
  Shannon entropy of the 100-bp blocks inside the unit (bits, max 4), EDTA TE share (TSD and repeat_region rows skipped), GC.
Outputs (lane RESULTS): <G>_loci.tsv, <G>_tracts.tsv.gz, <G>_windows.tsv, <G>_measure_check.tsv
usage: python -E -P h2_measure.py [Gar|Mac|both]"""
import sys, os, gzip, re, csv, collections, time, array
import numpy as np
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import io, seq as sq
V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'; CMP = f'{V9}/extras/compounds_v2'; DET = f'{V9}/extras/underdetected_2026-11-20'
ANN = 'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_{G}/'
OUT = f'{V9}/extras/hypotheses_2026-11-21/H2_insulator_abundance/RESULTS'; os.makedirs(OUT, exist_ok=True)
GEN = ['Gar', 'Mac'] if len(sys.argv) < 2 or sys.argv[1] == 'both' else [sys.argv[1]]
WIN, LONG, EB = 100_000, 40, 100
B_TE, B_MI, B_MN, B_SA, B_BL, B_RG, B_E, B_MIAC = 1, 2, 4, 8, 16, 32, 64, 128
LUT = np.full(256, 4, np.uint8)
for i, c in enumerate(b'ACGT'): LUT[c] = i; LUT[c + 32] = i


def primitive(m):
    for p in range(1, len(m) + 1):
        if len(m) % p == 0 and m[:p] * (len(m) // p) == m: return m[:p]


def canonical(m):
    r = sq.rc(m); return min([m[i:] + m[:i] for i in range(len(m))] + [r[i:] + r[:i] for i in range(len(r))])


def kcode(s): return sum('ACGT'.index(ch) * 4 ** (len(s) - 1 - j) for j, ch in enumerate(s))


def call_tracts(c, motif):
    """c = uint8 codes (0-3, 4 = other). Returns list of [start, end, strand] (compound_scan.py step-1 rule, vectorised)."""
    p = len(motif); L = len(c); MINTRACT = max(12, 4 * p)
    if L <= 2 * p: return []
    rots = [kcode(motif[i:] + motif[:i]) for i in range(p)]; r = sq.rc(motif); rrots = [kcode(r[i:] + r[:i]) for i in range(p)]
    n = L - p; k = np.zeros(n, np.int64); bad = np.zeros(n, bool)
    for j in range(p): x = c[j:j + n]; k = k * 4 + np.minimum(x, 3); bad |= x > 3
    eq = (c[:n] == c[p:p + n]) & ~bad & (c[:n] < 4)
    st = np.zeros(n, np.int8); st[eq & np.isin(k, rots)] = 1; st[eq & np.isin(k, rrots) & (st == 0)] = -1
    if not st.any(): return []
    d = np.flatnonzero(np.diff(np.concatenate(([0], st, [0]))) != 0)       # change points
    tr = []
    for a, b in zip(d[:-1], d[1:]):
        if st[a] == 0: continue
        e = min(L, b + p)
        if e - a >= MINTRACT:
            if tr and a <= tr[-1][1] and tr[-1][2] == st[a]: tr[-1][1] = max(tr[-1][1], e)
            else: tr.append([int(a), int(e), int(st[a])])
    return tr


def classify(tr, p, emask, L):
    """per tract: (start, end, left, right); emask = bool array over the locus (E copies of this motif)."""
    POINT = max(4, p + 1); gaps = []
    for x, y in zip(tr, tr[1:]):
        g0, g1 = x[1], y[0]; n = g1 - g0
        if n <= 0: gaps.append('point'); continue
        if emask[g0:g1].any(): gaps.append('E')
        elif n <= POINT: gaps.append('point')
        elif n <= LONG: gaps.append('nonE')
        else: gaps.append('end')
    out = []
    for i, t in enumerate(tr):
        out.append((t[0], t[1], gaps[i - 1] if i > 0 else 'end', gaps[i] if i < len(gaps) else 'end'))
    return out


def substrate(cl):
    """chain tract bp through E gaps"""
    seg = []; cur = 0
    for i, (a, b, l, r) in enumerate(cl):
        cur += b - a
        if r != 'E': seg.append(cur); cur = 0
    if cur: seg.append(cur)
    return seg


def entropy_blocks(c):
    nb = len(c) // EB
    if nb == 0: return np.zeros(0, np.float32)
    c2 = c[:nb * EB].reshape(nb, EB); a = c2[:, :-1]; b = c2[:, 1:]
    d = np.where((a < 4) & (b < 4), a * 4 + b, 16).astype(np.uint8)
    cnt = np.stack([(d == k).sum(1) for k in range(16)], 1).astype(np.float32); tot = cnt.sum(1, keepdims=True)
    with np.errstate(divide='ignore', invalid='ignore'):
        pp = cnt / tot; h = -np.nansum(np.where(pp > 0, pp * np.log2(pp), 0), 1)
    h[tot[:, 0] < 50] = np.nan; return h.astype(np.float32)


def med(v): return float(np.median(v)) if len(v) else ''


for G in GEN:
    t0 = time.time()
    fa = io.Fasta(ANN.format(G=G) + f'fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa')
    chroms = list(fa.idx)
    status = {r['element']: r['status'] for r in io.rows(f'{CMP}/{G}_elements.tsv')}
    ecop = collections.defaultdict(list)
    for r in csv.DictReader(open(f'{CMP}/{G}_element_copies.tsv'), delimiter='\t'):
        if status.get(r['element']) == 'element': ecop[r['chrom']].append((int(r['start0']), int(r['end']), r['motif'], r['element']))
    regs = collections.defaultdict(list)
    for r in io.rows(f'{CMP}/{G}_regions.tsv'): regs[r['chrom']].append((r['motif'], int(r['region']), int(r['start0']), int(r['end'])))
    blocks = collections.defaultdict(list)
    for r in io.rows(f'{CMP}/{G}_compounds.tsv'): blocks[r['chrom']].append((int(r['start0']), int(r['end'])))
    det = collections.defaultdict(list)
    with gzip.open(f'{DET}/detector_scan_{G}.tsv.gz', 'rt') as fh:
        rd = csv.DictReader(fh, delimiter='\t')
        for r in rd:
            u = r['unit_class']; cl = 'micro' if u.startswith('micro') else 'mini' if u.startswith('mini') else 'sat'
            unit = canonical(primitive(r['unit'][:int(r['primitive_bp'])])) if cl == 'micro' and r['unit'] and set(r['unit']) <= set('ACGT') else ''
            det[r['chrom']].append((int(r['start']), int(r['end']), cl, unit))
    te = collections.defaultdict(lambda: (array.array('i'), array.array('i')))
    with gzip.open(ANN.format(G=G) + f'fClaHyb_{G}_repeats_EDTA/fClaHyb_{G}.TEanno.sorted.gff3.gz', 'rt') as fh:
        for l in fh:
            if l[0] == '#': continue
            f = l.split('\t', 5)
            if len(f) < 5 or f[2] in ('target_site_duplication', 'repeat_region'): continue
            a, b = te[f[0]]; a.append(int(f[3]) - 1); b.append(int(f[4]))
    print(G, 'inputs read', round(time.time() - t0), 's', flush=True)
    LOC, TRA, WRO = [], [], []; chk = collections.Counter()
    for ch in chroms:
        L = fa.idx[ch][0]; c = LUT[np.frombuffer(fa.get(ch, 0, L).encode(), np.uint8)]
        fl = np.zeros(L, np.uint8)
        a, b = te[ch]
        for x, y in zip(a, b): fl[x:y] |= B_TE
        for x, y, cl, unit in det[ch]:
            fl[x:y] |= {'micro': B_MI, 'mini': B_MN, 'sat': B_SA}[cl]
            if unit == 'AC': fl[x:y] |= B_MIAC
        for x, y in blocks[ch]: fl[x:y] |= B_BL
        for m, rid, x, y in regs[ch]: fl[x:y] |= B_RG
        emk = collections.defaultdict(list)
        for x, y, m, e in ecop[ch]: fl[x:y] |= B_E; emk[m].append((x, y, e))
        ent = entropy_blocks(c)
        nw = (L + WIN - 1) // WIN; tract_bp = np.zeros(nw); nonE_tr = [[] for _ in range(nw)]
        # loci
        for m, rid, X0, X1 in regs[ch]:
            p = len(m); sub = c[X0:X1]; Ls = len(sub); em = np.zeros(Ls, bool); fams = set(); nE = 0; ebp = 0
            for x, y, e in emk[m]:
                if x < X1 and y > X0: em[max(0, x - X0):min(Ls, y - X0)] = True; nE += 1; ebp += y - x; fams.add(e)
            tr = call_tracts(sub, m); cl = classify(tr, p, em, Ls)
            lens = np.array([q[1] - q[0] for q in cl]); nonE = np.array([q[1] - q[0] for q in cl if q[2] != 'E' and q[3] != 'E'])
            gaps = collections.Counter(q[3] for q in cl[:-1]); sub_seg = substrate(cl)
            nbrk = gaps['E'] + gaps['point'] + gaps['nonE']; motif_bp = int(lens.sum()) if len(lens) else 0
            nonEint_bp = sum(cl[i + 1][0] - cl[i][1] for i in range(len(cl) - 1) if cl[i][3] == 'nonE')
            chk['E_copies'] += nE; chk['E_gaps'] += gaps['E']
            f = fl[X0:X1]; b0 = (X0 + EB - 1) // EB; b1 = X1 // EB; eh = ent[b0:b1] if b1 > b0 else np.zeros(0)
            gc = float(np.isin(sub, (1, 2)).sum() / max(1, (sub < 4).sum()))
            LOC.append(dict(genome=G, motif=m, region=rid, chrom=ch, start0=X0, end=X1, span_bp=Ls, motif_bp=motif_bp, n_tracts=len(cl),
                            n_E=nE, n_E_fam=len(fams), E_bp=ebp, n_E_gaps=gaps['E'], n_point=gaps['point'], n_nonE_int=gaps['nonE'], n_end_gaps=gaps['end'],
                            E_per_kb_motif=round(1000 * nE / motif_bp, 3) if motif_bp else '', E_share_of_breaks=round(gaps['E'] / nbrk, 4) if nbrk else '',
                            E_bp_frac=round(ebp / (motif_bp + ebp + nonEint_bp), 4) if motif_bp else '',
                            tract_median_all=med(lens), tract_p90_all=float(np.percentile(lens, 90)) if len(lens) else '', tract_max=int(lens.max()) if len(lens) else '',
                            n_tracts_nonE=len(nonE), tract_median_nonE=med(nonE), tract_p90_nonE=float(np.percentile(nonE, 90)) if len(nonE) else '',
                            substrate_median=med(sub_seg), substrate_max=max(sub_seg) if sub_seg else '',
                            det_micro_bp=int(((f & B_MI) > 0).sum()), det_mini_bp=int(((f & B_MN) > 0).sum()), det_sat_bp=int(((f & B_SA) > 0).sum()),
                            det_micro_AC_bp=int(((f & B_MIAC) > 0).sum()), entropy_mean=round(float(np.nanmean(eh)), 4) if np.isfinite(eh).any() else '',
                            entropy_min=round(float(np.nanmin(eh)), 4) if np.isfinite(eh).any() else '', te_frac=round(float(((f & B_TE) > 0).mean()), 4), gc=round(gc, 4)))
            for q in cl:
                TRA.append((G, m, rid, ch, X0 + q[0], q[1] - q[0], q[2], q[3]))
                w = (X0 + q[0]) // WIN; tract_bp[w] += q[1] - q[0]
        # windows
        ew = collections.defaultdict(list)
        for x, y, m, e in ecop[ch]: ew[((x + y) // 2) // WIN].append((m, e))
        bits = {}
        for nm, bt in (('te', B_TE), ('micro', B_MI), ('mini', B_MN), ('sat', B_SA), ('block', B_BL), ('region', B_RG), ('E', B_E), ('microAC', B_MIAC)):
            v = (fl & bt) > 0; pad = np.zeros(nw * WIN, bool); pad[:L] = v; bits[nm] = pad.reshape(nw, WIN).sum(1)
        v = ((fl & B_MN) > 0) & ((fl & B_BL) == 0); pad = np.zeros(nw * WIN, bool); pad[:L] = v; mini_out = pad.reshape(nw, WIN).sum(1)
        v = ((fl & B_MI) > 0) & ((fl & B_RG) == 0); pad = np.zeros(nw * WIN, bool); pad[:L] = v; micro_out = pad.reshape(nw, WIN).sum(1)
        acgt = np.zeros(nw * WIN, bool); acgt[:L] = c < 4; acgt = acgt.reshape(nw, WIN).sum(1)
        epw = WIN // EB
        for w in range(nw):
            ee = ew.get(w, []); eh = ent[w * epw:(w + 1) * epw]
            WRO.append(dict(genome=G, chrom=ch, start0=w * WIN, end=min(L, (w + 1) * WIN), acgt_bp=int(acgt[w]), E_copies=len(ee), E_families=len({e for _, e in ee}),
                            E_copies_AC=sum(1 for m, _ in ee if m == 'AC'), E_copies_AG=sum(1 for m, _ in ee if m == 'AG'), E_bp=int(bits['E'][w]),
                            region_bp=int(bits['region'][w]), block_bp=int(bits['block'][w]), motif_tract_bp=int(tract_bp[w]),
                            det_micro_bp=int(bits['micro'][w]), det_micro_AC_bp=int(bits['microAC'][w]), det_micro_outside_regions_bp=int(micro_out[w]),
                            det_mini_bp=int(bits['mini'][w]), det_mini_outside_blocks_bp=int(mini_out[w]), det_sat_bp=int(bits['sat'][w]),
                            te_frac=round(float(bits['te'][w] / max(1, acgt[w])), 4), entropy_mean=round(float(np.nanmean(eh)), 4) if np.isfinite(eh).any() else ''))
        del fl, c, ent
        print(G, ch, len(regs[ch]), 'loci', round(time.time() - t0), 's', flush=True)
    io.write_table(f'{OUT}/{G}_loci.tsv', LOC); io.write_table(f'{OUT}/{G}_windows.tsv', WRO)
    with gzip.open(f'{OUT}/{G}_tracts.tsv.gz', 'wt') as fh:
        fh.write('genome\tmotif\tregion\tchrom\tstart0\tlength\tleft\tright\n')
        for r in TRA: fh.write('\t'.join(map(str, r)) + '\n')
    io.write_table(f'{OUT}/{G}_measure_check.tsv', [dict(genome=G, check=k, value=v) for k, v in chk.items()] +
                   [dict(genome=G, check='E_copies_matched_to_a_tract_gap_share', value=round(chk['E_gaps'] / max(1, chk['E_copies']), 4))])
    print(G, 'done', round(time.time() - t0), 's', flush=True)
