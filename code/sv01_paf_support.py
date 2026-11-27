#!/usr/bin/env python
"""sv01_paf_support.py - independent-assembly support of runs, junctions and loci (gates GT13/GT14/GT15/GT25).

Run with no arguments:  python code/sv01_paf_support.py
Reads (read-only): supermatrix_all_loci_2026-11-23/RESULTS/loci.tsv, architecture_v49/level1_runs.tsv,
  F:/data/manuscript_ready/_fusion_fission/junctions/remap_2026-11/paf/{CMA_Flye_contigs,CGA_Flye_contigs,CGA_Flye_edges}_vs_ref.paf
Writes (this lane only): RESULTS/PAF_RUN_BOUNDARIES_2026-11-23.tsv, PAF_JUNCTIONS_..., PAF_LOCI_..., _paf_stdout.txt

Window statistics are computed by walking the cs tag (cg fallback) of one primary block (tp:A:P, MAPQ >= 20) that spans the whole
window, so query/target span ratio, identity and the largest indel are WINDOW-level (not block-level).  Amendment to gate text:
the PAFs DO carry cg/cs tags, so base-level boundary support (GT14) is computable at the resolution of the alignment CIGAR.
Independence caveat: the Flye assemblies are parent-individual assemblies; the deposited F1 assembly carries one parental haplotype.
"""
import os, re, sys, csv, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
EXTRAS = os.path.dirname(LANE)
ROOT = os.path.dirname(EXTRAS)
RES = os.path.join(LANE, 'RESULTS')
PAFDIR = 'F:/data/manuscript_ready/_fusion_fission/junctions/remap_2026-11/paf'
ASSEMBLIES = {'Mac': ['CMA_Flye_contigs'], 'Gar': ['CGA_Flye_contigs', 'CGA_Flye_edges']}
FLANK_RUN = 250
FLANK_JUNC = 500
FLANK_LOCUS = 1000
RATIO_LO, RATIO_HI = 0.90, 1.10
MIN_IDENT = 0.90
MAX_INDEL = 50
CS_RE = re.compile(r'(:[0-9]+|\*[a-z][a-z]|[=+\-][A-Za-z]+|~[a-z]+[0-9]+[a-z]+)')
CG_RE = re.compile(r'([0-9]+)([MIDNSHP=X])')


def load_paf(path):
    """primary MAPQ>=20 blocks per chromosome; returns dict chrom -> dict of numpy arrays + list of tag strings"""
    blocks = {}
    n = kept = 0
    with open(path) as fh:
        for line in fh:
            n += 1
            f = line.rstrip('\n').split('\t')
            mapq = int(f[11])
            tp = ''
            cs = cg = None
            for t in f[12:]:
                if t.startswith('tp:A:'): tp = t[5:]
                elif t.startswith('cs:Z:'): cs = t[5:]
                elif t.startswith('cg:Z:'): cg = t[5:]
            if tp != 'P' or mapq < 20:
                continue
            kept += 1
            b = blocks.setdefault(f[5], {'ts': [], 'te': [], 'q': [], 'tag': [], 'qs': [], 'qe': [], 'strand': [], 'qlen': []})
            b['ts'].append(int(f[7])); b['te'].append(int(f[8])); b['q'].append(f[0])
            b['qs'].append(int(f[2])); b['qe'].append(int(f[3])); b['strand'].append(f[4]); b['qlen'].append(int(f[1]))
            b['tag'].append(('cs', cs) if cs else (('cg', cg) if cg else ('none', '')))
    for c, b in blocks.items():
        b['ts'] = np.array(b['ts'], dtype=np.int64); b['te'] = np.array(b['te'], dtype=np.int64)
        b['parsed'] = [None] * len(b['ts'])
    return blocks, n, kept


def parse_block(b, i):
    """token arrays for one block: type(0 match,1 mismatch,2 ins,3 del), t0 (target start), tl, ql"""
    if b['parsed'][i] is not None:
        return b['parsed'][i]
    kind, s = b['tag'][i]
    ty, t0, tl, ql = [], [], [], []
    t = int(b['ts'][i])
    if kind == 'cs':
        for tok in CS_RE.findall(s):
            c = tok[0]
            if c == ':':
                L = int(tok[1:]); ty.append(0); t0.append(t); tl.append(L); ql.append(L); t += L
            elif c == '*':
                ty.append(1); t0.append(t); tl.append(1); ql.append(1); t += 1
            elif c == '+':
                L = len(tok) - 1; ty.append(2); t0.append(t); tl.append(0); ql.append(L)
            elif c == '-':
                L = len(tok) - 1; ty.append(3); t0.append(t); tl.append(L); ql.append(0); t += L
            elif c == '=':
                L = len(tok) - 1; ty.append(0); t0.append(t); tl.append(L); ql.append(L); t += L
            else:  # ~ intron
                L = int(re.findall(r'[0-9]+', tok)[0]); ty.append(3); t0.append(t); tl.append(L); ql.append(0); t += L
    elif kind == 'cg':
        for n_, op in CG_RE.findall(s):
            L = int(n_)
            if op in 'M=X':
                ty.append(0); t0.append(t); tl.append(L); ql.append(L); t += L   # cg M hides mismatches: identity = upper bound
            elif op == 'I':
                ty.append(2); t0.append(t); tl.append(0); ql.append(L)
            elif op in 'DN':
                ty.append(3); t0.append(t); tl.append(L); ql.append(0); t += L
    arr = (np.array(ty, dtype=np.int8), np.array(t0, dtype=np.int64), np.array(tl, dtype=np.int64), np.array(ql, dtype=np.int64), kind)
    b['parsed'][i] = arr
    return arr


def window_stats(b, i, lo, hi):
    ty, t0, tl, ql, kind = parse_block(b, i)
    t1 = t0 + tl
    # overlap of target intervals with [lo,hi)
    ov = np.minimum(t1, hi) - np.maximum(t0, lo)
    inside_ins = (ty == 2) & (t0 >= lo) & (t0 <= hi)
    m = (ty == 0) & (ov > 0)
    mm = (ty == 1) & (ov > 0)
    d = (ty == 3) & (ov > 0)
    matches = int(ov[m].sum()); mism = int(ov[mm].sum()); dels = int(ov[d].sum()); ins = int(ql[inside_ins].sum())
    mi = 0
    if d.any(): mi = max(mi, int(tl[d].max()))
    if inside_ins.any(): mi = max(mi, int(ql[inside_ins].max()))
    qspan = matches + mism + ins
    tspan = matches + mism + dels
    ident = matches / max(1, matches + mism + ins + dels)
    return qspan, tspan, ident, mi, kind


def best_window(blocks, chrom, lo, hi):
    """best spanning block of one assembly for target window [lo,hi); None if no block spans it"""
    b = blocks.get(chrom)
    if b is None:
        return None
    idx = np.nonzero((b['ts'] <= lo) & (b['te'] >= hi))[0]
    if len(idx) == 0:
        return {'n_cover': 0}
    best = None
    for i in idx:
        qspan, tspan, ident, mi, kind = window_stats(b, int(i), lo, hi)
        ratio = qspan / tspan if tspan else float('nan')
        rec = dict(n_cover=len(idx), contig=b['q'][i], ident=ident, ratio=ratio, max_indel=mi, tspan=tspan, qspan=qspan, tag=kind)
        key = (abs(ratio - 1.0) if ratio == ratio else 9, -ident)
        if best is None or key < best[0]:
            best = (key, rec)
    return best[1]


def read_tsv(path, comment='#'):
    with open(path, newline='') as fh:
        rows = [r for r in csv.reader(fh, delimiter='\t') if r and not r[0].startswith(comment)]
    h = rows[0]
    return [dict(zip(h, r)) for r in rows[1:]]


def main():
    t0 = time.time()
    os.makedirs(RES, exist_ok=True)
    loci = read_tsv(os.path.join(EXTRAS, 'supermatrix_all_loci_2026-11-23', 'RESULTS', 'loci.tsv'))
    runs = {}
    kinds = {}
    with open(os.path.join(ROOT, 'architecture_v49', 'level1_runs.tsv'), newline='') as fh:
        rd = csv.DictReader(fh, delimiter='\t')
        for r in rd:
            kinds[r['kind']] = kinds.get(r['kind'], 0) + 1
            if r['kind'] != 'RUN':
                continue
            runs.setdefault(r['locus_id'], []).append((int(r['start0']), int(r['end']), r['name']))
    print('level1_runs kinds', kinds, flush=True)
    pafs = {}
    for sp, names in ASSEMBLIES.items():
        for nm in names:
            p = os.path.join(PAFDIR, nm + '_vs_ref.paf')
            blocks, n, kept = load_paf(p)
            pafs[(sp, nm)] = blocks
            print(f'{nm}: {n} PAF lines, {kept} primary MAPQ>=20 blocks kept, {time.time()-t0:.0f}s', flush=True)

    def query(sp, chrom, lo, hi):
        lo = max(0, lo)
        best = None
        ncov = 0
        for nm in ASSEMBLIES[sp]:
            r = best_window(pafs[(sp, nm)], chrom, lo, hi)
            if r is None or r.get('n_cover', 0) == 0:
                continue
            r = dict(r, assembly=nm)
            ncov += r['n_cover']
            key = (abs(r['ratio'] - 1.0) if r['ratio'] == r['ratio'] else 9, -r['ident'])
            if best is None or key < best[0]:
                best = (key, r)
        return (best[1] if best else None), ncov

    def classify(r, need_ident):
        if r is None:
            return 'INCONCLUSIVE'
        okr = RATIO_LO <= r['ratio'] <= RATIO_HI
        if need_ident:
            return 'SUPPORTED' if (okr and r['ident'] >= MIN_IDENT and r['max_indel'] <= MAX_INDEL) else 'DISCORDANT'
        return 'SUPPORTED' if okr else 'DISCORDANT'

    fb = open(os.path.join(RES, 'PAF_RUN_BOUNDARIES_2026-11-23.tsv'), 'w', newline='')
    fj = open(os.path.join(RES, 'PAF_JUNCTIONS_2026-11-23.tsv'), 'w', newline='')
    fl = open(os.path.join(RES, 'PAF_LOCI_2026-11-23.tsv'), 'w', newline='')
    wb = csv.writer(fb, delimiter='\t'); wj = csv.writer(fj, delimiter='\t'); wl = csv.writer(fl, delimiter='\t')
    hdr_common = ['species', 'locus_id', 'chrom']
    wb.writerow(hdr_common + ['run_start0', 'run_end', 'family', 'edge', 'window', 'support', 'assembly', 'contig', 'ident', 'ratio', 'max_indel', 'n_cover'])
    wj.writerow(hdr_common + ['junction_start0', 'junction_end', 'junction_bp', 'window', 'support', 'assembly', 'contig', 'ident', 'ratio', 'max_indel', 'n_cover'])
    wl.writerow(hdr_common + ['locus_start0', 'locus_end', 'span_bp', 'n_runs', 'n_junctions', 'locus_support', 'locus_assembly', 'locus_contig', 'locus_ident', 'locus_ratio',
                              'n_boundaries', 'n_boundaries_supported', 'n_junctions_supported', 'n_junctions_discordant', 'n_junctions_inconclusive', 'caveat'])
    CAV = 'independent parent-individual Flye assembly; F1 reference carries one parental haplotype; block-window analysis, not read-level'
    for k, L in enumerate(loci):
        sp, lid, chrom = L['species'], L['locus_id'], L['chrom']
        ls, le = int(L['start0']), int(L['end'])
        rr = sorted(runs.get(lid, []))
        nb = nbs = 0
        for (s, e, fam) in rr:
            for edge, c in (('start', s), ('end', e)):
                r, nc = query(sp, chrom, c - FLANK_RUN, c + FLANK_RUN)
                sup = classify(r, True)
                nb += 1; nbs += sup == 'SUPPORTED'
                wb.writerow([sp, lid, chrom, s, e, fam, edge, f'{c-FLANK_RUN}-{c+FLANK_RUN}', sup] + ([r['assembly'], r['contig'], f"{r['ident']:.4f}", f"{r['ratio']:.3f}", r['max_indel'], nc] if r else ['', '', '', '', '', 0]))
        nj = njs = njd = nji = 0
        for (s1, e1, _), (s2, e2, _) in zip(rr[:-1], rr[1:]):
            if s2 <= e1:
                continue
            r, nc = query(sp, chrom, e1 - FLANK_JUNC, s2 + FLANK_JUNC)
            sup = classify(r, False)
            nj += 1; njs += sup == 'SUPPORTED'; njd += sup == 'DISCORDANT'; nji += sup == 'INCONCLUSIVE'
            wj.writerow([sp, lid, chrom, e1, s2, s2 - e1, f'{e1-FLANK_JUNC}-{s2+FLANK_JUNC}', sup] + ([r['assembly'], r['contig'], f"{r['ident']:.4f}", f"{r['ratio']:.3f}", r['max_indel'], nc] if r else ['', '', '', '', '', 0]))
        r, nc = query(sp, chrom, ls - FLANK_LOCUS, le + FLANK_LOCUS)
        sup = classify(r, False)
        wl.writerow([sp, lid, chrom, ls, le, le - ls, len(rr), nj, sup] + ([r['assembly'], r['contig'], f"{r['ident']:.4f}", f"{r['ratio']:.3f}"] if r else ['', '', '', '']) + [nb, nbs, njs, njd, nji, CAV])
        if k % 50 == 0:
            print(f'locus {k}/{len(loci)} {time.time()-t0:.0f}s', flush=True)
    fb.close(); fj.close(); fl.close()
    print('done', f'{time.time()-t0:.0f}s')


if __name__ == '__main__':
    main()
