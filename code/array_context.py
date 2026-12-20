#!/usr/bin/env python3
"""array_context.py (NEW 2026-12-20, lane WL143; author: "yes add the three steps to SatChain"). Three steps that put the satellite
arrays of the architecture layer in their genomic context. Ported from lane scripts (genes_near_arrays.py of r73; L26 l07_03 /
l07_14 / s10 and L35 s02v2), made general: no species, chromosome or family name in the code.

  genes        genes inside or within a flank of every array (locus of loci.tsv), and a per-array summary
  major        the major satellite array of every chromosome: the satellite array with the most satellite sequence inside the main
               cluster of runs with a period in [period_min, period_max] (default 200-240 bp) merged within merge_bp (500 kb) and holding
               at least min_bp (20 kb) of repeat. A cluster without satellite runs (only an RNA-gene array, e.g. 5S rDNA or tRNA) gives
               no major array and is reported as such
  correspond   the position that corresponds to every major array on the corresponding chromosome of the other genome: its two flanks
               are placed there by colinear 20-mers that occur once in the flank, else by single-copy flank genes (gene ids, never names);
               the position is H (the major array of that chromosome is there), O (another array: >= o_min_bp of satellite runs), N
               (less), U (flanks not placed), X (no corresponding chromosome). Reciprocal pair = two major arrays that are H of each other

Coordinates: 0-based, half-open everywhere (GFF3 input is converted). Every output column is documented in docs/ARRAY_CONTEXT_COLUMNS.tsv.
usage: array_context.py genes|major|correspond -h"""
import argparse, bisect, collections, csv, json, os, sys, time
from urllib.parse import unquote

SKIP_CHILD = {'exon', 'CDS', 'five_prime_UTR', 'three_prime_UTR', 'start_codon', 'stop_codon'}


# ===================================================================================================================== shared readers
def kv(specs, what):
    """['G=path', ...] -> {G: path}"""
    out = {}
    for s in specs or []:
        if '=' not in s: sys.exit(f'!! {what}: "{s}" is not GENOME=path')
        g, p = s.split('=', 1); out[g] = p
    return out


def rows(path):
    with open(path, encoding='utf-8', newline='') as fh:
        lines = [l for l in fh if l.strip() and not l.startswith('#')]
    return list(csv.DictReader(lines, delimiter='\t'))


def wtsv(path, cols, data):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, 'w', encoding='utf-8', newline='') as fo:
        w = csv.writer(fo, delimiter='\t', lineterminator='\n'); w.writerow(cols)
        for r in data: w.writerow([r.get(c, '') for c in cols] if isinstance(r, dict) else r)


def pick(row, names):
    for n in names:
        if n in row: return row[n]
    return ''


def read_loci(path):
    """architecture loci.tsv (or any table with genome|haplotype, locus_id|array_id, chrom, start0, end)"""
    R = rows(path); out = []
    idcol = 'array_id' if R and 'array_id' in R[0] else 'locus_id'
    for r in R:
        out.append(dict(haplotype=pick(r, ['haplotype', 'genome']), id=pick(r, ['array_id', 'locus_id']), chrom=r['chrom'], start0=int(pick(r, ['start0', 'array_start0'])),
                        end=int(pick(r, ['end', 'array_end'])), family=pick(r, ['family', 'dominant_family', 'array_family']), architecture_class=pick(r, ['architecture_class', 'arch_class'])))
    return out, idcol


def parse_attrs(s):
    d = {}
    for part in s.strip().split(';'):
        if part and '=' in part:
            k, v = part.split('=', 1); d[k] = unquote(v)
    return d


def gene_key(attrs, key):
    """the id two genomes share for one gene: 'dbxref:GeneID' = the GeneID entry of Dbxref (the source gene of a lift-over), else a plain
    attribute name (e.g. ID). Never a name or symbol."""
    if key.lower().startswith('dbxref:'):
        db = key.split(':', 1)[1]
        for x in attrs.get('Dbxref', '').split(','):
            if x.startswith(db + ':'): return x
        return ''
    return attrs.get(key, '')


def read_gff(path, key='dbxref:GeneID'):
    """top-level gene / pseudogene features -> {chrom: index}; transcript = the child with the largest summed exon length"""
    genes, tx_parent, exon_len = {}, {}, {}
    with open(path, encoding='utf-8') as fh:
        for line in fh:
            if not line or line[0] == '#': continue
            f = line.rstrip('\n').split('\t')
            if len(f) < 9: continue
            typ = f[2]
            if typ == 'exon':
                for p in parse_attrs(f[8]).get('Parent', '').split(','):
                    if p: exon_len[p] = exon_len.get(p, 0) + int(f[4]) - int(f[3]) + 1
                continue
            if typ in SKIP_CHILD: continue
            a = parse_attrs(f[8]); fid = a.get('ID', ''); par = a.get('Parent', '')
            if not par and typ in ('gene', 'pseudogene'):
                genes[fid] = dict(chrom=f[0], start0=int(f[3]) - 1, end=int(f[4]), strand=f[6], gene_id=fid, gene_name=a.get('Name', a.get('gene', '')),
                                  gene_biotype=a.get('gene_biotype', typ), description=a.get('description', ''), key=gene_key(a, key) or fid)
            elif par:
                for p in par.split(','): tx_parent[fid] = (p, int(f[4]) - int(f[3]) + 1)
    best = {}
    for tid, (gid, span) in tx_parent.items():
        k = (exon_len.get(tid, 0), span, tid)
        if gid not in best or k > best[gid][0]: best[gid] = (k, tid)
    by_chrom = {}
    for gid, g in genes.items():
        g['transcript_id'] = best[gid][1] if gid in best else ''
        by_chrom.setdefault(g['chrom'], []).append(g)
    index = {}
    for c, lst in by_chrom.items():
        lst.sort(key=lambda g: (g['start0'], g['end'], g['gene_id']))
        ends = sorted(lst, key=lambda g: (g['end'], g['start0'], g['gene_id']))
        index[c] = dict(by_start=lst, starts=[g['start0'] for g in lst], by_end=ends, ends=[g['end'] for g in ends], maxlen=max(g['end'] - g['start0'] for g in lst))
    return index, len(genes)


def read_runs(path):
    """run catalogue (59_catalogue_<G>.tsv or any table with chrom, start0, end, unit_bp, element_class, family) -> {chrom: [run]}"""
    out = collections.defaultdict(list)
    for r in rows(path):
        try: u = float(r.get('unit_bp', '') or 'nan')
        except ValueError: u = float('nan')
        out[r['chrom']].append((int(r['start0']), int(r['end']), u, r.get('element_class', ''), r.get('family', '')))
    for v in out.values(): v.sort()
    return out


def union_bp(iv):
    t, end = 0, -1
    for s, e in sorted(iv):
        if e > end: t += e - max(s, end); end = e
    return t


def read_sizes(fai):
    out = {}
    with open(fai, encoding='utf-8') as fh:
        for l in fh:
            f = l.rstrip('\n').split('\t')
            if len(f) >= 2 and f[1].isdigit(): out[f[0]] = int(f[1])
    return out


# ===================================================================================================================== 1 genes
def cmd_genes(a):
    t0 = time.time(); gff = kv(a.gff, '--gff'); idx = {}
    for h, p in gff.items():
        idx[h], n = read_gff(p, a.gene_key); print(f'[gff] {h}: {n} genes on {len(idx[h])} sequences from {os.path.basename(p)}', file=sys.stderr)
    os.makedirs(a.out_dir, exist_ok=True)
    sets = [('all', a.loci, f'genes_within_{a.flank // 1000}kb_all_loci.tsv', f'summary_all_loci.tsv')]
    if a.major: sets.append(('major', a.major, f'genes_within_{a.flank // 1000}kb_major_arrays.tsv', 'summary_major_arrays.tsv'))
    receipt = dict(step='genes', flank=a.flank, gene_key=a.gene_key, outputs={})
    for lab, path, out, summ in sets:
        loci, idcol = read_loci(path)
        if lab == 'major': loci = [L for L in loci if L['id'] not in ('', 'none')]
        n, nmiss = genes_one(loci, idcol, idx, a.flank, os.path.join(a.out_dir, out), os.path.join(a.out_dir, summ))
        receipt['outputs'][out] = dict(loci=len(loci), gene_rows=n, loci_without_annotated_sequence=nmiss)
        print(f'[done] {lab}: loci={len(loci)} gene_rows={n} loci_without_annotated_sequence={nmiss}', file=sys.stderr)
    receipt['seconds'] = round(time.time() - t0, 1)
    with open(os.path.join(a.out_dir, 'genes_DONE.json'), 'w', encoding='utf-8') as fh: json.dump(receipt, fh, indent=1)
    return 0


def genes_one(loci, idcol, idx, flank, out, summary):
    """exactly the rows of the lane script genes_near_arrays.py (r73): same columns, order and values"""
    cols = ['haplotype', idcol, 'chrom', 'array_start0', 'array_end', 'family', 'architecture_class', 'gene_id', 'transcript_id', 'gene_name', 'gene_biotype', 'gene_description',
            'gene_start0', 'gene_end', 'strand', 'side', 'overlap', 'distance_bp']
    scols = ['haplotype', idcol, 'chrom', 'array_start0', 'array_end', 'family', 'architecture_class', 'genes_inside', 'genes_within_50kb', 'genes_within_100kb', 'genes_within_200kb',
             'nearest_left_gene_id', 'nearest_left_gene_name', 'nearest_left_distance_bp', 'nearest_right_gene_id', 'nearest_right_gene_name', 'nearest_right_distance_bp']
    nrow = 0; miss = 0; srows = []
    with open(out, 'w', encoding='utf-8', newline='') as fo:
        w = csv.writer(fo, delimiter='\t', lineterminator='\n'); w.writerow(cols)
        for L in loci:
            ci = idx.get(L['haplotype'], {}).get(L['chrom']); base = [L['haplotype'], L['id'], L['chrom'], L['start0'], L['end'], L['family'], L['architecture_class']]
            if ci is None: miss += 1; srows.append(base + [0, 0, 0, 0, '', '', '', '', '', '']); continue
            s, e = L['start0'], L['end']
            lo = bisect.bisect_left(ci['starts'], s - flank - ci['maxlen']); hi = bisect.bisect_right(ci['starts'], e + flank); hits = []
            for g in ci['by_start'][lo:hi]:
                if g['end'] > s and g['start0'] < e: side, d, ov = 'inside', 0, ('full' if (g['start0'] >= s and g['end'] <= e) else 'partial')
                elif g['end'] <= s: side, d, ov = 'left', s - g['end'], ''
                else: side, d, ov = 'right', g['start0'] - e, ''
                if d <= flank: hits.append((g, side, ov, d))
            hits.sort(key=lambda x: (x[0]['start0'], x[0]['end'], x[0]['gene_id']))
            for g, side, ov, d in hits:
                w.writerow(base + [g['gene_id'], g['transcript_id'], g['gene_name'], g['gene_biotype'], g['description'], g['start0'], g['end'], g['strand'], side, ov, d]); nrow += 1
            j = bisect.bisect_right(ci['ends'], s) - 1; left = None
            if j >= 0:
                bd = s - ci['ends'][j]; k = j; c = []
                while k >= 0 and s - ci['ends'][k] == bd: c.append(ci['by_end'][k]); k -= 1
                left = (sorted(c, key=lambda g: g['gene_id'])[0], bd)
            k = bisect.bisect_left(ci['starts'], e); right = None
            if k < len(ci['starts']):
                bd = ci['starts'][k] - e; c = []
                while k < len(ci['starts']) and ci['starts'][k] - e == bd: c.append(ci['by_start'][k]); k += 1
                right = (sorted(c, key=lambda g: g['gene_id'])[0], bd)
            srows.append(base + [sum(1 for h in hits if h[1] == 'inside'), sum(1 for h in hits if h[3] <= min(flank, 50000)), sum(1 for h in hits if h[3] <= min(flank, 100000)),
                                 sum(1 for h in hits if h[3] <= min(flank, 200000)),
                                 left[0]['gene_id'] if left else '', left[0]['gene_name'] if left else '', left[1] if left else '',
                                 right[0]['gene_id'] if right else '', right[0]['gene_name'] if right else '', right[1] if right else ''])
    wtsv(summary, scols, srows)
    return nrow, miss


# ===================================================================================================================== 2 major
def read_clusters_bed(path):
    out = collections.defaultdict(list)
    with open(path, encoding='utf-8') as fh:
        for l in fh:
            f = l.rstrip('\n').split('\t')
            if len(f) >= 3 and f[1].isdigit() and f[2].isdigit(): out[f[0]].append((int(f[1]), int(f[2])))
    return out


def clusters_from_runs(runs, pmin, pmax, merge_bp, min_bp):
    """runs with a period in [pmin, pmax] (any element class) merged when <= merge_bp apart; clusters with >= min_bp of runs (union)"""
    v = sorted((s, e) for s, e, u, ec, f in runs if pmin <= u <= pmax); cl = []
    for s, e in v:
        if cl and s - cl[-1][1] <= merge_bp: cl[-1][1] = max(cl[-1][1], e); cl[-1][2].append((s, e))
        else: cl.append([s, e, [(s, e)]])
    return [(a, b, union_bp(iv)) for a, b, iv in cl if union_bp(iv) >= min_bp]


def major_one(G, chrom, runs, loci, cl, all_cl, a, size):
    """one trace row (and the major array, when there is one) for a chromosome"""
    base = dict(haplotype=G, chrom=chrom, chrom_bp=size if size is not None else '', n_clusters=len(all_cl), cluster_source=a.cluster_source)
    if not cl: return dict(base, status='no_cluster', note=f'no cluster of runs with a period of {a.period_min:g}-{a.period_max:g} bp holding >= {a.min_bp} bp'), None
    cs, ce = cl[0], cl[1]; inside = [(max(s, cs), min(e, ce), u, ec, f) for s, e, u, ec, f in runs if e > cs and s < ce]
    sat = [r for r in inside if r[3] == a.satellite_class]; per = collections.defaultdict(list)
    for s, e, u, ec, f in sat:
        best, bo = None, 0
        for L in loci:
            o = min(e, L['end']) - max(s, L['start0'])
            if o > bo: best, bo = L, o
        if best is not None: per[best['id']].append((s, e, f))
    sc = {k: union_bp([(s, e) for s, e, f in v]) for k, v in per.items()}
    tbp = collections.Counter()
    for s, e, u, ec, f in inside: tbp[ec or 'unclassified'] += e - s
    top_class = tbp.most_common(1)[0][0] if tbp else ''
    row = dict(base, cluster_start0=cs, cluster_end=ce, cluster_kb=round((ce - cs) / 1e3, 1), cluster_period_bp_in_window=cl[2],
               satellite_bp_in_cluster=union_bp([(s, e) for s, e, *_ in sat]), satellite_share_of_cluster=round(union_bp([(s, e) for s, e, *_ in sat]) / max(1, ce - cs), 3),
               main_tandem_class_in_cluster=top_class)
    if not sc:
        st = 'rna_gene_array_cluster' if any(k.startswith('gene_array') for k in tbp) else 'no_satellite_in_cluster'
        return dict(row, status=st, note='the cluster holds no satellite run' + (f'; its runs are {top_class}' if top_class else '')), None
    bid = max(sc, key=lambda k: (sc[k], k)); L = next(x for x in loci if x['id'] == bid)
    fam = collections.Counter()
    for s, e, f in per[bid]: fam[f] += e - s
    largest = max((x for x in loci if x['chrom'] == chrom), key=lambda x: (sum(e - s for s, e, u, ec, f in runs if ec == a.satellite_class and e > x['start0'] and s < x['end']), x['id']))
    row.update(status='major_array', array_id=bid, array_start0=L['start0'], array_end=L['end'], array_kb=round((L['end'] - L['start0']) / 1e3), array_family=L['family'],
               array_main_family_in_cluster=fam.most_common(1)[0][0] if fam else '', architecture_class=L['architecture_class'], array_satellite_bp_in_cluster=sc[bid],
               n_satellite_arrays_in_cluster=len(sc), largest_satellite_array_of_chromosome=largest['id'], largest_satellite_array_outside_cluster='yes' if (largest['end'] <= cs or largest['start0'] >= ce) else 'no')
    return row, row


MAJOR_COLS = ['haplotype', 'chrom', 'array_id', 'array_start0', 'array_end', 'array_kb', 'array_family', 'array_main_family_in_cluster', 'architecture_class', 'cluster_start0', 'cluster_end',
              'cluster_kb', 'array_satellite_bp_in_cluster', 'satellite_share_of_cluster', 'n_satellite_arrays_in_cluster']
TRACE_COLS = ['haplotype', 'chrom', 'chrom_bp', 'status', 'cluster_source', 'n_clusters', 'cluster_start0', 'cluster_end', 'cluster_kb', 'cluster_period_bp_in_window', 'satellite_bp_in_cluster',
              'satellite_share_of_cluster', 'main_tandem_class_in_cluster', 'array_id', 'array_start0', 'array_end', 'array_family', 'architecture_class', 'array_satellite_bp_in_cluster',
              'n_satellite_arrays_in_cluster', 'largest_satellite_array_of_chromosome', 'largest_satellite_array_outside_cluster', 'note']


def cmd_major(a):
    t0 = time.time(); cat = kv(a.catalogue, '--catalogue'); bed = kv(a.clusters, '--clusters'); fai = kv(a.fai, '--fai')
    loci_all, _ = read_loci(a.loci); M, T = [], []; src = {}
    for G in sorted(cat):
        runs = read_runs(cat[G]); sizes = read_sizes(fai[G]) if G in fai else {}
        given = read_clusters_bed(bed[G]) if bed.get(G) else None     # a genome without a BED: clusters from its runs
        a.cluster_source = 'runs' if given is None else 'bed'; src[G] = a.cluster_source
        loci = collections.defaultdict(list)
        for L in loci_all:
            if L['haplotype'] == G: loci[L['chrom']].append(L)
        chroms = sorted(set(sizes) | set(runs) | set(loci) | (set(given) if given else set()))
        for c in chroms:
            if given is not None:
                # given clusters: the run content of each one decides which one is the main cluster when a chromosome has several
                all_cl = [(s, e, union_bp([(max(x, s), min(y, e)) for x, y, u, ec, f in runs.get(c, []) if a.period_min <= u <= a.period_max and y > s and x < e])) for s, e in given.get(c, [])]
            else: all_cl = clusters_from_runs(runs.get(c, []), a.period_min, a.period_max, a.merge_bp, a.min_bp)
            main = max(all_cl, key=lambda x: (x[2], x[1] - x[0], -x[0])) if all_cl else None
            tr, m = major_one(G, c, runs.get(c, []), loci.get(c, []), main, all_cl, a, sizes.get(c))
            T.append(tr)
            if m: M.append(m)
    os.makedirs(a.out_dir, exist_ok=True)
    wtsv(os.path.join(a.out_dir, 'major_arrays.tsv'), MAJOR_COLS, M); wtsv(os.path.join(a.out_dir, 'major_arrays_trace.tsv'), TRACE_COLS, T)
    st = collections.Counter((t['haplotype'], t['status']) for t in T)
    rec = dict(step='major', period_min=a.period_min, period_max=a.period_max, merge_bp=a.merge_bp, min_bp=a.min_bp, satellite_class=a.satellite_class, cluster_source=src,
               counts={f'{g}|{s}': n for (g, s), n in sorted(st.items())}, major_arrays=len(M), seconds=round(time.time() - t0, 1))
    with open(os.path.join(a.out_dir, 'major_DONE.json'), 'w', encoding='utf-8') as fh: json.dump(rec, fh, indent=1)
    print(f'[done] major arrays {len(M)}; ' + '; '.join(f'{g} {s} {n}' for (g, s), n in sorted(st.items())), file=sys.stderr)
    return 0


# ===================================================================================================================== 3 correspond
class Fasta:
    """random access through the .fai next to the FASTA; sequence in upper case"""
    def __init__(self, path):
        self.path = path; self.idx = {}
        with open(path + '.fai', encoding='utf-8') as fh:
            for l in fh:
                f = l.rstrip('\n').split('\t'); self.idx[f[0]] = tuple(int(x) for x in f[1:5])
        self.cache = (None, None)

    def size(self, c): return self.idx[c][0]

    def chrom(self, c):
        if self.cache[0] != c:
            n, off, lb, lw = self.idx[c]; nl = n // lb + 1
            with open(self.path, 'rb') as fh: fh.seek(off); raw = fh.read(nl * lw + lw)
            self.cache = (c, raw.replace(b'\n', b'').replace(b'\r', b'')[:n].upper())
        return self.cache[1]

    def fetch(self, c, a, b):
        a, b = max(0, a), min(self.size(c), b)
        if self.cache[0] == c: return self.cache[1][a:b]
        n, off, lb, lw = self.idx[c]; s = off + (a // lb) * lw + a % lb; e = off + (b // lb) * lw + b % lb
        with open(self.path, 'rb') as fh: fh.seek(s); raw = fh.read(e - s)
        return raw.replace(b'\n', b'').replace(b'\r', b'').upper()


def _np():
    import numpy as np
    return np


def rc(s): return s[::-1].translate(bytes.maketrans(b'ACGTN', b'TGCAN'))


def kmer_codes(seq, k):
    """2-bit codes of every k-mer; ok = the word holds only A C G T. Built by doubling (codes of length 1, 2, 4, ... joined), in place"""
    np = _np(); lut = np.full(256, 4, np.uint8)
    for i, ch in enumerate(b'ACGT'): lut[ch] = i
    v = lut[np.frombuffer(seq, np.uint8)]; n = len(v) - k + 1
    if n <= 0: return np.zeros(0, np.int64), np.zeros(0, bool)
    isn = v == 4; bad = np.concatenate([[0], np.cumsum(isn, dtype=np.int64)]); ok = (bad[k:] - bad[:-k]) == 0
    v[isn] = 0; c = v.astype(np.int64); L = 1                     # c[i] = code of the word of length L at i
    parts = []
    while L * 2 <= k:
        parts.append((L, c)); m = len(c) - L; c2 = c[:m] << (2 * L); c2 |= c[L:L + m]; c = c2; L *= 2
    while L < k:                                                   # add the largest block that still fits
        for bl, bc in reversed(parts):
            if L + bl <= k:
                m = min(len(c), len(bc) - L); c = c[:m] << (2 * bl); c |= bc[L:L + m]; L += bl; break
    return c[:n], ok

def place_flanks(flanks, fa2, c2, a):
    """each flank on the corresponding chromosome by COLINEAR words (port of lane L26 l07_03 place_both): words that occur once in the flank
    (every --word-step-th position) are looked up along the chromosome; for every hit the diagonal = position there - position in the flank
    (flank read on + and on -). Per flank and strand the best band of 3 x diag_bin bp holds the hits of the corresponding sequence; the flank
    is placed when that band holds >= min_share of its words. Returns per flank (lo, hi, share, strand, n_words) or None."""
    np = _np(); K = a.word; W = []
    for fi, fl in enumerate(flanks):
        for st, q in (('+', fl), ('-', rc(fl))):
            if len(fl) < a.min_flank_bp: W.append((fi, st, np.zeros(0, np.int64), np.zeros(0, np.int64))); continue
            c, ok = kmer_codes(q, K); idx = np.nonzero(ok)[0][::a.word_step]; w = c[idx]; u, first, n = np.unique(w, return_index=True, return_counts=True)
            W.append((fi, st, u[n == 1], idx[first][n == 1]))
    L2 = fa2.size(c2); H = [[] for _ in W]; seq = fa2.chrom(c2); piece = 2_000_000
    nonempty = [w[2] for w in W if len(w[2])]
    U = np.unique(np.concatenate(nonempty)) if nonempty else np.zeros(0, np.int64)   # every word of every flank: one lookup per piece
    MASK = (1 << 26) - 1; BITS = np.zeros(1 << 26, bool); BITS[U & MASK] = True
    for p0 in range(0, L2, piece) if len(U) else []:
        cc, ok2 = kmer_codes(seq[p0:min(L2, p0 + piece + K - 1)], K); pp = np.nonzero(ok2)[0]; cv = cc[pp]
        pre = BITS[cv & MASK]; pp, cv = pp[pre], cv[pre]          # bitmap of the low 26 bits first: few words reach the binary search
        k = np.searchsorted(U, cv); k[k == len(U)] = 0; hit = U[k] == cv
        if not hit.any(): continue
        pp, cv = pp[hit], cv[hit]
        for j, (fi, st, u, pos) in enumerate(W):
            if not len(u): continue
            k = np.searchsorted(u, cv); k[k == len(u)] = 0; m = u[k] == cv
            if m.any(): H[j].append(np.stack([pp[m] + p0, pos[k[m]]], 1))
    res = [None] * len(flanks)
    for j, (fi, st, u, pos) in enumerate(W):
        if not H[j]: continue
        h = np.concatenate(H[j]); d = h[:, 0] - h[:, 1]; b = (d - d.min()) // a.diag_bin; cnt = np.bincount(b); t = int(np.argmax(np.convolve(cnt, np.ones(3), 'same'))); m = np.abs(b - t) <= 1
        share = len(np.unique(h[m, 1])) / max(1, len(u)); cand = (int(h[m, 0].min()), int(h[m, 0].max()), round(share, 3), st, int(len(u)))
        if share >= a.min_share and (res[fi] is None or share > res[fi][2]): res[fi] = cand
    return res


def single_copy(ci, keymap=None):
    """{key: midpoint} of the genes whose key occurs exactly once on the chromosome"""
    if not ci: return {}
    ks = [(keymap.get(g['gene_id'], '') if keymap is not None else g['key']) for g in ci['by_start']]; n = collections.Counter(ks)
    return {k: (g['start0'] + g['end']) // 2 for k, g in zip(ks, ci['by_start']) if k and n[k] == 1}


def place_by_genes(o1, o2, s, e, a):
    """port of lane L26 l07_14 (keys are gene ids, not names): genes of each flank (gene_flank_bp) found once on both chromosomes; >= gene_min per
    flank; window = the partner positions of the nearest gene_n of each flank, + gene_pad; refused when wider than gene_max_span"""
    left = sorted((s - p, k) for k, p in o1.items() if s - a.gene_flank_bp <= p < s and k in o2); right = sorted((p - e, k) for k, p in o1.items() if e < p <= e + a.gene_flank_bp and k in o2)
    if len(left) < a.gene_min or len(right) < a.gene_min: return None, f'{len(left)} and {len(right)} single-copy flank genes shared (>= {a.gene_min} per flank needed)', left, right
    L_, R_ = left[:a.gene_n], right[:a.gene_n]; pos = [o2[k] for _, k in L_ + R_]; lo, hi = min(pos), max(pos)
    if hi - lo > a.gene_max_span: return None, f'the nearest flank genes lie {round((hi - lo) / 1e6, 1)} Mb apart there (limit {a.gene_max_span / 1e6:g} Mb)', L_, R_
    return (max(0, lo - a.gene_pad), hi + a.gene_pad), ('wide: the genes of the two flanks are not adjacent there' if hi - lo > a.gene_wide else ''), L_, R_


def read_pairs(path):
    """table chrom<TAB>corresponding_chrom (one direction per row; both directions may be given)"""
    out = {}
    for r in rows(path):
        c1 = pick(r, ['chrom', 'chrom_1']); c2 = pick(r, ['corresponding_chrom', 'chrom_2'])
        if c1 and c2: out[c1] = c2
    return out


def derive_pairs(idx1, idx2, km1=None, km2=None, min_shared=20):
    """corresponding chromosome = the chromosome of the other genome that shares the most single-copy gene keys (and >= min_shared)"""
    S2 = {c: set(single_copy(ci, km2)) for c, ci in idx2.items()}; out = {}
    for c, ci in idx1.items():
        o = set(single_copy(ci, km1)); best = max(((len(o & v), c2) for c2, v in S2.items()), default=(0, ''))
        if best[0] >= min_shared: out[c] = best[1]
    return out


CORR_COLS = ['haplotype', 'chrom', 'array_id', 'array_start0', 'array_end', 'array_kb', 'array_family', 'architecture_class', 'corresponding_genome', 'corresponding_chrom',
             'corresponding_major_array', 'placement_method', 'left_flank_placement', 'right_flank_placement', 'placement_note', 'window_start0', 'window_end', 'position_configuration',
             'satellite_kb_in_window', 'top_family_in_window', 'corresponding_major_array_in_window', 'largest_locus_in_window', 'largest_locus_in_window_family', 'largest_locus_in_window_class']
PAIR_COLS = ['haplotype_1', 'array_id_1', 'chrom_1', 'haplotype_2', 'array_id_2', 'chrom_2', 'chroms_correspond_both_ways', 'position_configuration_1', 'position_configuration_2',
             'reciprocal_pair', 'same_family', 'same_architecture_class']


def cmd_correspond(a):
    t0 = time.time(); os.makedirs(a.out_dir, exist_ok=True); fas = kv(a.fasta, '--fasta'); cat = kv(a.catalogue, '--catalogue'); gff = kv(a.gff, '--gff')
    M = rows(a.major); G = sorted({r['haplotype'] for r in M} | set(fas))
    if len(G) < 2 or len(fas) < 2:
        wtsv(os.path.join(a.out_dir, 'array_correspondence.tsv'), CORR_COLS, []); wtsv(os.path.join(a.out_dir, 'array_correspondence_pairs.tsv'), PAIR_COLS, [])
        msg = f'skipped: the step needs two genomes with a FASTA; given genomes {G}, FASTA for {sorted(fas)}'
        with open(os.path.join(a.out_dir, 'correspond_DONE.json'), 'w', encoding='utf-8') as fh: json.dump(dict(step='correspond', status='skipped', reason=msg), fh, indent=1)
        print('[skip] ' + msg, file=sys.stderr); return 0
    if len(G) > 2: sys.exit(f'!! correspond compares two genomes; {G} given: run once per pair (--genomes A B)')
    g1, g2 = G; other = {g1: g2, g2: g1}; FA = {g: Fasta(fas[g]) for g in G}; runs = {g: read_runs(cat[g]) for g in G} if cat else {}
    loci = collections.defaultdict(list)
    if a.loci:
        L, _ = read_loci(a.loci)
        for x in L: loci[x['chrom']].append(x)
    idx = {g: read_gff(gff[g], a.gene_key)[0] for g in gff}
    keymap = None
    if a.orthologs:   # gene_id_1 (first genome) <TAB> gene_id_2 (second genome): the second genome's genes take the key of their partner
        keymap = {}; k1 = {gg['gene_id']: gg['key'] for ci in idx.get(g1, {}).values() for gg in ci['by_start']}
        for r in rows(a.orthologs): keymap[r['gene_id_2']] = k1.get(r['gene_id_1'], r['gene_id_1'])
    pairs, notes = {}, []
    if a.pairs: pairs = read_pairs(a.pairs); notes.append(f'corresponding chromosomes from {a.pairs}')
    elif len(idx) == 2:
        pairs = derive_pairs(idx[g1], idx[g2], None, keymap); pairs.update(derive_pairs(idx[g2], idx[g1], keymap, None))
        notes.append('corresponding chromosomes derived from shared single-copy gene keys (>= 20)')
    else: notes.append('no --pairs and no annotation of both genomes: every array is X')
    MAJ = {r['chrom']: r for r in M}; out = []
    order = sorted(M, key=lambda r: (pairs.get(r['chrom'], ''), r['haplotype'], r['chrom']))
    for r in order:
        h, c1 = r['haplotype'], r['chrom']; c2 = pairs.get(c1, ''); s, e = int(r['array_start0']), int(r['array_end']); d = {k: r.get(k, '') for k in ('haplotype', 'chrom', 'array_id', 'array_start0', 'array_end', 'array_kb', 'array_family', 'architecture_class')}
        d['corresponding_genome'] = other[h]; d['corresponding_chrom'] = c2
        if not c2 or c2 not in FA[other[h]].idx:
            d.update(placement_method='no corresponding chromosome', position_configuration='X'); out.append(d); continue
        p2 = MAJ.get(c2); d['corresponding_major_array'] = p2['array_id'] if p2 else ''
        fa1 = FA[h]; n1 = fa1.size(c1)
        pl, pr = place_flanks([fa1.fetch(c1, s - a.flank, s), fa1.fetch(c1, e, e + a.flank)], FA[other[h]], c2, a); P = [p for p in (pl, pr) if p]
        fmt = lambda p: f'{p[0]}-{p[1]} {p[3]} share {p[2]} of {p[4]} words' if p else 'not placed'
        d['left_flank_placement'], d['right_flank_placement'] = fmt(pl), fmt(pr); win = None; note = []
        if s - a.flank < 0 or e + a.flank > n1: note.append('array within one flank of a chromosome end: a flank is shorter')
        if P:
            lo, hi = min(p[0] for p in P), max(p[1] for p in P)
            if len(P) == 2 and hi - lo > a.max_window:
                lo, hi = (pl[0], pl[1]) if pl[2] >= pr[2] else (pr[0], pr[1]); note.append(f'the two flanks lie > {a.max_window / 1e6:g} Mb apart there: window = the better placed flank')
            if len(P) == 1: note.append(f"only the {'left' if pl else 'right'} flank placed")
            win = (max(0, lo - a.pad), min(FA[other[h]].size(c2), hi + a.pad)); d['placement_method'] = f'{a.word}-mers'
        elif h in idx and other[h] in idx:
            o1 = single_copy(idx[h].get(c1), keymap if h == g2 else None); o2 = single_copy(idx[other[h]].get(c2), keymap if other[h] == g2 else None)
            w2, why, L_, R_ = place_by_genes(o1, o2, s, e, a)
            if w2:
                win = (w2[0], min(FA[other[h]].size(c2), w2[1])); d['placement_method'] = 'flank genes'
                d['left_flank_placement'] = 'genes ' + ','.join(k for _, k in L_); d['right_flank_placement'] = 'genes ' + ','.join(k for _, k in R_)
                if why: note.append(why)
            else: note.append(f'{a.word}-mers: no flank placed; flank genes: {why}')
        else: note.append(f'{a.word}-mers: no flank placed; flank genes not tried (no annotation of both genomes)')
        d['placement_note'] = '; '.join(note)
        if not win: d.update(placement_method='not placed', position_configuration='U'); out.append(d); continue
        wa, wb = win; d['window_start0'], d['window_end'] = wa, wb
        fam = collections.Counter(); bp = 0
        for x, y, u, ec, f in (runs.get(other[h], {}).get(c2, []) if runs else []):
            if y <= wa or x >= wb or ec != a.satellite_class: continue
            o = min(y, wb) - max(x, wa); bp += o; fam[f] += o
        inwin = bool(p2 and int(p2['array_end']) > wa and int(p2['array_start0']) < wb)
        d['satellite_kb_in_window'] = round(bp / 1e3, 1); d['top_family_in_window'] = fam.most_common(1)[0][0] if fam else 'none'; d['corresponding_major_array_in_window'] = 'yes' if inwin else 'no'
        big = [x for x in loci.get(c2, []) if x['end'] > wa and x['start0'] < wb]
        if big and not inwin:
            b = max(big, key=lambda x: (min(x['end'], wb) - max(x['start0'], wa), x['id'])); d['largest_locus_in_window'] = b['id']; d['largest_locus_in_window_family'] = b['family']; d['largest_locus_in_window_class'] = b['architecture_class']
        d['position_configuration'] = 'H' if inwin else ('O' if bp >= a.o_min_bp else 'N'); out.append(d)
        print(f"  {c1} {r['array_id']} -> {c2}: {d['placement_method']} {d['position_configuration']}", file=sys.stderr, flush=True)
    out.sort(key=lambda d: (d['haplotype'], d['chrom']))
    wtsv(os.path.join(a.out_dir, 'array_correspondence.tsv'), CORR_COLS, out)
    by = {d['chrom']: d for d in out}; P = []
    for d in out:
        if d['haplotype'] != g1: continue
        q = by.get(d['corresponding_chrom']); both = bool(q and q['corresponding_chrom'] == d['chrom'])
        P.append(dict(haplotype_1=d['haplotype'], array_id_1=d['array_id'], chrom_1=d['chrom'], haplotype_2=q['haplotype'] if q else other[d['haplotype']], array_id_2=q['array_id'] if q else '',
                      chrom_2=d['corresponding_chrom'], chroms_correspond_both_ways='yes' if both else 'no', position_configuration_1=d.get('position_configuration', ''),
                      position_configuration_2=q.get('position_configuration', '') if q else '',
                      reciprocal_pair='yes' if (both and d.get('position_configuration') == 'H' and q.get('position_configuration') == 'H') else 'no',
                      same_family=('yes' if d['array_family'] == q['array_family'] else 'no') if q else '', same_architecture_class=('yes' if d['architecture_class'] == q['architecture_class'] else 'no') if q else ''))
    wtsv(os.path.join(a.out_dir, 'array_correspondence_pairs.tsv'), PAIR_COLS, P)
    cn = collections.Counter(d.get('position_configuration', '') for d in out); me = collections.Counter(d.get('placement_method', '') for d in out)
    rec = dict(step='correspond', genomes=G, notes=notes, configuration=dict(cn), method=dict(me), reciprocal_pairs=sum(p['reciprocal_pair'] == 'yes' for p in P),
               params={k: getattr(a, k) for k in ('flank', 'word', 'word_step', 'diag_bin', 'min_share', 'min_flank_bp', 'pad', 'max_window', 'gene_flank_bp', 'gene_n', 'gene_min', 'gene_max_span', 'gene_wide', 'gene_pad', 'o_min_bp', 'satellite_class', 'gene_key')},
               seconds=round(time.time() - t0, 1))
    with open(os.path.join(a.out_dir, 'correspond_DONE.json'), 'w', encoding='utf-8') as fh: json.dump(rec, fh, indent=1)
    print(f"[done] {len(out)} major arrays: " + ' '.join(f'{k} {cn[k]}' for k in 'HONUX') + f"; placed by {dict(me)}; reciprocal pairs {rec['reciprocal_pairs']}", file=sys.stderr)
    return 0


# ===================================================================================================================== CLI
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); sp = ap.add_subparsers(dest='cmd', required=True)
    p = sp.add_parser('genes', help='genes inside or near every array')
    p.add_argument('--loci', required=True, help='architecture loci.tsv'); p.add_argument('--gff', nargs='+', required=True, metavar='G=GFF3'); p.add_argument('--flank', type=int, default=200000)
    p.add_argument('--major', default='', help='major_arrays.tsv of step major: also writes the rows of these arrays alone'); p.add_argument('--gene-key', default='dbxref:GeneID'); p.add_argument('--out-dir', required=True)
    p = sp.add_parser('major', help='the major satellite array of every chromosome')
    p.add_argument('--loci', required=True); p.add_argument('--catalogue', nargs='+', required=True, metavar='G=59_catalogue_G.tsv'); p.add_argument('--clusters', nargs='*', metavar='G=BED', help='given clusters (one or more per chromosome) instead of clusters from the runs')
    p.add_argument('--fai', nargs='*', metavar='G=FASTA.fai', help='chromosome list and sizes (chromosomes without any run are reported too)')
    p.add_argument('--period-min', type=float, default=200); p.add_argument('--period-max', type=float, default=240); p.add_argument('--merge-bp', type=int, default=500000); p.add_argument('--min-bp', type=int, default=20000)
    p.add_argument('--satellite-class', default='satellite', help='element_class of a satellite run'); p.add_argument('--out-dir', required=True)
    p = sp.add_parser('correspond', help='arrays at corresponding positions of two genomes')
    p.add_argument('--major', required=True); p.add_argument('--fasta', nargs='*', default=[], metavar='G=FASTA'); p.add_argument('--catalogue', nargs='*', default=[], metavar='G=TSV')
    p.add_argument('--loci', default=''); p.add_argument('--gff', nargs='*', default=[], metavar='G=GFF3'); p.add_argument('--gene-key', default='dbxref:GeneID')
    p.add_argument('--orthologs', default='', help='gene_id_1<TAB>gene_id_2 table (GFF ID values of the first and second genome)'); p.add_argument('--pairs', default='', help='chrom<TAB>corresponding_chrom')
    p.add_argument('--flank', type=int, default=200000); p.add_argument('--word', type=int, default=20); p.add_argument('--word-step', type=int, default=5); p.add_argument('--diag-bin', type=int, default=20000)
    p.add_argument('--min-share', type=float, default=0.03); p.add_argument('--min-flank-bp', type=int, default=5000); p.add_argument('--pad', type=int, default=100000); p.add_argument('--max-window', type=int, default=1500000)
    p.add_argument('--gene-flank-bp', type=int, default=500000); p.add_argument('--gene-n', type=int, default=4); p.add_argument('--gene-min', type=int, default=2); p.add_argument('--gene-max-span', type=int, default=6000000)
    p.add_argument('--gene-wide', type=int, default=3000000); p.add_argument('--gene-pad', type=int, default=50000); p.add_argument('--o-min-bp', type=int, default=20000); p.add_argument('--satellite-class', default='satellite')
    p.add_argument('--out-dir', required=True)
    a = ap.parse_args(argv)
    return dict(genes=cmd_genes, major=cmd_major, correspond=cmd_correspond)[a.cmd](a)


if __name__ == '__main__': sys.exit(main())
