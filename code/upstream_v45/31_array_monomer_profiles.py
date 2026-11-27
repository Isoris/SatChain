#!/usr/bin/env python3
"""
31_array_monomer_profiles.py  (v4.5.1; profile products asked for in docs/ and
methods/: SAT-013/018/051 registered variant + conservation profile, A17 length
variability, SAT-075 within/between-class divergence, MIS L120 composition
features, V041 L25 GC-matched shuffled nulls, 07_annotation_schema summary
tables)

All products are descriptive; nothing here changes arrays, copies or families.

Outputs (<out>/):
  31_array_profiles.tsv            one row per array: length, N fraction,
      GC/AT, GC skew, mono/di/tri-nucleotide entropy (bits), the full 16-
      dinucleotide frequency vector and obs/exp ratios, k5/k7 entropy and top-
      fraction, k7 entropy of GC-matched shuffles (mean, z), low-complexity
      fraction (64 bp windows), copy statistics (n, length mean/sd/cv/mode,
      identity mean/sd, divergence quantiles, reverse/truncated fractions,
      n classes, dominant-class fraction), orientation_level
  31_monomer_class_profiles.tsv    one row per (array, class): consensus length,
      GC, entropy, palindromy, k5/k7 entropy, copy length mean/sd/cv, within-
      class divergence mean/sd/p90, min/mean identity to the other classes of
      the same array, n variable positions, n conserved windows
  31_monomer_position_profiles.tsv.gz
      per (array, class, consensus position): A/C/G/T/deletion counts,
      insertions after the position, consensus base, conservation, MAF.
      Copies are phase-registered by their StringDecomposer boundaries and
      strand-oriented in step 03; each is NW-aligned to its class consensus
      (edlib). This is a STAR alignment to the consensus, not a progressive MSA.
  31_registered_variants.tsv       positions with minor-allele frequency >= --maf
  31_conserved_windows.tsv         runs of >= --window-bp consensus positions
      with conservation >= --conserved; candidate primer-site context only,
      no specificity claim
  31_family_profiles.tsv           per family: arrays, classes, bp, consensus
      GC/length stats, within-family identity stats, period stats
  31_chromosome_TR_summary.tsv     per chromosome, from TRF + arrays
  31_window250kb_TR_classes.tsv    TRF interval-length classes per 250 kb window
  31_centromere_summary.tsv        per putative centromere (when --centromeres)
"""
import argparse, collections, csv, gzip, math, os, random, sys
import numpy as np
import edlib

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from faidx_lite import Fai

BASES = 'ACGT'
DINUC = [a + b for a in BASES for b in BASES]


def entropy_bits(counter):
    n = sum(counter.values())
    if n == 0: return float('nan')
    return -sum(c / n * math.log2(c / n) for c in counter.values() if c)


def kmer_counts(s, k):
    c = collections.Counter()
    for i in range(len(s) - k + 1):
        w = s[i:i + k]
        if 'N' not in w: c[w] += 1
    return c


def composition(seq):
    """array-level sequence features"""
    n = len(seq)
    cnt = collections.Counter(seq)
    acgt = sum(cnt[b] for b in BASES)
    nfrac = 1 - acgt / max(1, n)
    gc = (cnt['G'] + cnt['C']) / max(1, acgt)
    skew = (cnt['G'] - cnt['C']) / max(1, cnt['G'] + cnt['C'])
    d = kmer_counts(seq, 2); dt = sum(d.values())
    di_freq = {x: d[x] / max(1, dt) for x in DINUC}
    p = {b: cnt[b] / max(1, acgt) for b in BASES}
    di_oe = {x: (di_freq[x] / (p[x[0]] * p[x[1]])) if p[x[0]] * p[x[1]] > 0 else float('nan') for x in DINUC}
    k3 = kmer_counts(seq, 3)
    k5 = kmer_counts(seq, 5); k7 = kmer_counts(seq, 7)
    k7top = max(k7.values()) / max(1, sum(k7.values())) if k7 else float('nan')
    # low complexity: 64 bp windows with mononucleotide entropy < 1.0 bits or
    # fewer than 12 distinct trinucleotides
    lc = 0; nw = 0
    for i in range(0, n - 64 + 1, 64):
        w = seq[i:i + 64]
        if 'N' in w: continue
        nw += 1
        if entropy_bits(collections.Counter(w)) < 1.0 or len(set(w[j:j + 3] for j in range(62))) < 12: lc += 1
    return dict(n_bp=n, N_fraction=round(nfrac, 5), GC_fraction=round(gc, 5), AT_fraction=round(1 - gc, 5),
                GC_skew=round(skew, 5), entropy_mono_bits=round(entropy_bits(collections.Counter(b for b in seq if b in BASES)), 4),
                entropy_dinuc_bits=round(entropy_bits(d), 4), entropy_trinuc_bits=round(entropy_bits(k3), 4),
                entropy_k5_bits=round(entropy_bits(k5), 4), entropy_k7_bits=round(entropy_bits(k7), 4),
                k7_top_fraction=round(k7top, 5), k7_distinct=len(k7), CpG_obs_exp=round(di_oe['CG'], 4),
                low_complexity_fraction_64bp=round(lc / max(1, nw), 4),
                **{f'di_{x}': round(di_freq[x], 5) for x in DINUC},
                **{f'di_oe_{x}': (round(di_oe[x], 4) if di_oe[x] == di_oe[x] else 'NA') for x in DINUC})


def shuffled_k7_null(seq, n=3, seed=31):
    rng = random.Random(seed)
    vals = []
    s = [b for b in seq if b in BASES]
    for _ in range(n):
        rng.shuffle(s)
        vals.append(entropy_bits(kmer_counts(''.join(s), 7)))
    return float(np.mean(vals)), float(np.std(vals))


def star_profile(cons, copies):
    """per consensus position base counts from NW alignments of copies to cons"""
    L = len(cons)
    cnt = np.zeros((L, 5), dtype=np.int64)      # A C G T del
    ins = np.zeros(L + 1, dtype=np.int64)
    idx = {b: i for i, b in enumerate(BASES)}
    for m in copies:
        r = edlib.align(m, cons, task='path', mode='NW')
        ni = edlib.getNiceAlignment(r, m, cons)
        ci = 0
        for x, y in zip(ni['query_aligned'], ni['target_aligned']):
            if y == '-':
                ins[min(ci, L)] += 1; continue
            if ci < L:
                if x == '-': cnt[ci, 4] += 1
                elif x in idx: cnt[ci, idx[x]] += 1
            ci += 1
    return cnt, ins


def copy_stats(rows):
    L = np.array([int(r['observed_length_bp']) for r in rows], dtype=float)
    I = np.array([float(r['best_alignment_identity']) for r in rows], dtype=float)
    mode = collections.Counter(L.astype(int).tolist()).most_common(1)[0][0] if len(L) else 'NA'
    return dict(n_copies=len(rows), copy_len_mean=round(float(L.mean()), 2), copy_len_sd=round(float(L.std()), 2),
                copy_len_cv=round(float(L.std() / max(1e-9, L.mean())), 4), copy_len_mode=mode,
                copy_len_min=int(L.min()), copy_len_max=int(L.max()),
                identity_mean=round(float(I.mean()), 2), identity_sd=round(float(I.std()), 2),
                divergence_p10=round(float(np.percentile(100 - I, 10)), 2), divergence_p50=round(float(np.percentile(100 - I, 50)), 2),
                divergence_p90=round(float(np.percentile(100 - I, 90)), 2))


def circ_id(x, y):
    best = 1e9
    rc = y.translate(str.maketrans('ACGTN', 'TGCAN'))[::-1]
    for t in (y + y, rc + rc):
        r = edlib.align(x, t, mode='HW')
        if r['editDistance'] >= 0: best = min(best, r['editDistance'])
    return 100 * (1 - best / len(x))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--genome', required=True); ap.add_argument('--out', required=True); ap.add_argument('--tag', required=True)
    ap.add_argument('--max-array-bp', type=int, default=500000, help='composition computed on the first N bp')
    ap.add_argument('--max-copies-per-class', type=int, default=200)
    ap.add_argument('--maf', type=float, default=0.10); ap.add_argument('--conserved', type=float, default=0.95)
    ap.add_argument('--window-bp', type=int, default=20)
    ap.add_argument('--centromeres', default=None, help='BED of putative centromeres (same assembly)')
    ap.add_argument('--array-id', action='append', default=[])
    a = ap.parse_args()
    P = lambda f: os.path.join(a.out, f)
    run_id = os.environ.get('RUN_ID', 'na')
    rng = random.Random(31)

    arrays = list(csv.DictReader(open(P('02_satellite_arrays.tsv')), delimiter='\t'))
    if a.array_id: arrays = [r for r in arrays if r['array_id'] in set(a.array_id)]
    arrays.sort(key=lambda r: (r['chrom'], int(r['start_0based'])))
    amap = {r['array_id']: r for r in arrays}
    cons = collections.defaultdict(dict)
    for r in csv.DictReader(open(P('03_array_consensus.tsv')), delimiter='\t'):
        cons[r['array_id']][r['monomer_class']] = r
    fam_of = {}
    if os.path.exists(P('04_class_family_assignments.tsv')):
        for r in csv.DictReader(open(P('04_class_family_assignments.tsv')), delimiter='\t'):
            fam_of[(r['array_id'], r['monomer_class'])] = r['family_id']
    dom = {r['array_id']: r['dominant_family_id'] for r in csv.DictReader(open(P('04_array_dominant_family.tsv')), delimiter='\t')} if os.path.exists(P('04_array_dominant_family.tsv')) else {}
    strings = {r['array_id']: r for r in csv.DictReader(open(P('05_array_symbolic_strings.tsv')), delimiter='\t')} if os.path.exists(P('05_array_symbolic_strings.tsv')) else {}

    fai = Fai(a.genome)
    _cache = {'c': None, 's': None}
    def chromseq(c):
        if _cache['c'] != c: _cache['c'] = c; _cache['s'] = fai.get(c)
        return _cache['s']

    # ---- stream copies per array
    def iter_arrays(path):
        cur, buf = None, []
        with open(path, newline='') as fh:
            for r in csv.DictReader(fh, delimiter='\t'):
                if r['array_id'] != cur:
                    if cur is not None: yield cur, buf
                    cur, buf = r['array_id'], []
                buf.append(r)
        if cur is not None: yield cur, buf

    keep = set(amap)
    copies_by_array = {}
    for aid, rows in iter_arrays(P('03_monomer_copies.tsv')):
        if aid in keep: copies_by_array[aid] = rows

    arr_rows, cls_rows, var_rows, win_rows = [], [], [], []
    pos_fh = gzip.open(P('31_monomer_position_profiles.tsv.gz'), 'wt')
    pos_fh.write('array_id\tmonomer_class\tposition_1based\tconsensus_base\tA\tC\tG\tT\tdel\tins_after\tn_aligned\tconservation\tMAF\n')
    fam_acc = collections.defaultdict(lambda: dict(arrays=set(), classes=0, bp=0, gc=[], length=[], period=[], ident=[]))
    ncls = 0
    for k, r in enumerate(arrays, 1):
        aid, c, s, e = r['array_id'], r['chrom'], int(r['start_0based']), int(r['end'])
        seq = chromseq(c)[s:min(e, s + a.max_array_bp)]
        feat = composition(seq)
        nm, ns = shuffled_k7_null(seq[:200000])
        feat['k7_entropy_shuffled_mean'] = round(nm, 4); feat['k7_entropy_shuffled_sd'] = round(ns, 4)
        feat['k7_entropy_z_vs_shuffled'] = round((feat['entropy_k7_bits'] - nm) / ns, 2) if ns > 0 else 'NA'
        rows = copies_by_array.get(aid, [])
        cs = copy_stats(rows) if rows else {}
        cls_n = collections.Counter(x['monomer_class'] for x in rows)
        domfrac = cls_n.most_common(1)[0][1] / max(1, len(rows)) if rows else 'NA'
        rev = sum(1 for x in rows if x['strand'] == '-') / max(1, len(rows)) if rows else 'NA'
        trunc = sum(1 for x in rows if x['complete_or_truncated'] == 'truncated') / max(1, len(rows)) if rows else 'NA'
        st = strings.get(aid, {})
        # orientation level (METH L244): monomer-level mixing vs array-level uniform
        olevel = ('array' if isinstance(rev, float) and (rev <= 0.10 or rev >= 0.90) else
                  'monomer_mixed' if isinstance(rev, float) else 'NA')
        arr_rows.append(dict(array_id=aid, chrom=c, start_0based=s, end=e, family_id=dom.get(aid, 'unassigned'),
                             period_mode_bp=r['period_mode_bp'], **feat, **cs,
                             reverse_fraction=(round(rev, 4) if isinstance(rev, float) else rev),
                             truncated_fraction=(round(trunc, 4) if isinstance(trunc, float) else trunc),
                             n_monomer_classes=len(cls_n), dominant_class_fraction=(round(domfrac, 4) if isinstance(domfrac, float) else domfrac),
                             n_variant_classes_92pct=st.get('n_variant_classes', 'NA'), orientation_level=olevel, run_id=run_id))
        # ---- per class
        classes = cons.get(aid, {})
        cons_seqs = {cl: x['consensus_sequence'] for cl, x in classes.items()}
        for cl, crow in classes.items():
            cseq = cons_seqs[cl]
            mem = [x for x in rows if x['monomer_class'] == cl and x['complete_or_truncated'] == 'complete']
            samp = mem if len(mem) <= a.max_copies_per_class else rng.sample(mem, a.max_copies_per_class)
            nvar = ncw = 0
            div = np.array([100 - float(x['best_alignment_identity']) for x in mem]) if mem else np.array([])
            if samp:
                cnt, ins = star_profile(cseq, [x['sequence'] for x in samp])
                tot = cnt.sum(axis=1)
                consv = np.zeros(len(cseq)); maf = np.zeros(len(cseq))
                for i in range(len(cseq)):
                    if tot[i] == 0: continue
                    srt = np.sort(cnt[i])[::-1]
                    consv[i] = srt[0] / tot[i]; maf[i] = srt[1] / tot[i]
                    pos_fh.write(f'{aid}\t{cl}\t{i + 1}\t{cseq[i]}\t{cnt[i,0]}\t{cnt[i,1]}\t{cnt[i,2]}\t{cnt[i,3]}\t{cnt[i,4]}\t{ins[i]}\t{tot[i]}\t{consv[i]:.4f}\t{maf[i]:.4f}\n')
                    if maf[i] >= a.maf:
                        nvar += 1
                        var_rows.append([aid, cl, i + 1, cseq[i], *cnt[i].tolist(), tot[i], round(maf[i], 4),
                                         BASES[int(np.argsort(cnt[i, :4])[::-1][1])] if cnt[i, :4].sum() else 'NA'])
                # conserved windows
                i = 0
                while i < len(cseq):
                    if consv[i] >= a.conserved and tot[i] > 0:
                        j = i
                        while j < len(cseq) and consv[j] >= a.conserved and tot[j] > 0: j += 1
                        if j - i >= a.window_bp:
                            ncw += 1
                            win_rows.append([aid, cl, i + 1, j, j - i, round(float(consv[i:j].mean()), 4), cseq[i:j], 'CANDIDATE_NOT_SCREENED'])
                        i = j
                    else: i += 1
            others = [circ_id(cseq, o) for ocl, o in cons_seqs.items() if ocl != cl]
            L = np.array([int(x['observed_length_bp']) for x in mem], dtype=float) if mem else np.array([])
            cls_rows.append([aid, cl, fam_of.get((aid, cl), 'unassigned'), len(cseq),
                             crow['consensus_GC_percent'], round(entropy_bits(collections.Counter(cseq)), 4),
                             round(entropy_bits(kmer_counts(cseq + cseq[:4], 5)), 4), round(entropy_bits(kmer_counts(cseq + cseq[:6], 7)), 4),
                             crow['palindromy_call'], crow['self_vs_revcomp_identity'], crow['n_copies_in_class'], crow['pct_of_array_copies'],
                             len(mem), (round(float(L.mean()), 2) if len(L) else 'NA'), (round(float(L.std()), 2) if len(L) else 'NA'),
                             (round(float(L.std() / max(1e-9, L.mean())), 4) if len(L) else 'NA'),
                             (round(float(div.mean()), 2) if len(div) else 'NA'), (round(float(div.std()), 2) if len(div) else 'NA'),
                             (round(float(np.percentile(div, 90)), 2) if len(div) else 'NA'),
                             (round(min(others), 2) if others else 'NA'), (round(float(np.mean(others)), 2) if others else 'NA'),
                             len(samp), nvar, ncw])
            ncls += 1
            f = fam_of.get((aid, cl), 'unassigned'); acc = fam_acc[f]
            acc['arrays'].add(aid); acc['classes'] += 1; acc['gc'].append(float(crow['consensus_GC_percent']))
            acc['length'].append(len(cseq)); acc['period'].append(int(r['period_mode_bp']))
        if dom.get(aid) in fam_acc: fam_acc[dom[aid]]['bp'] += e - s
        if k % 100 == 0 or k == len(arrays):
            print(f'    {k}/{len(arrays)} arrays, {ncls} classes profiled', flush=True)
    pos_fh.close()

    # ---- write array / class / variant / window tables
    if arr_rows:
        with open(P('31_array_profiles.tsv'), 'w', newline='') as fh:
            w = csv.DictWriter(fh, fieldnames=list(arr_rows[0].keys()), delimiter='\t', lineterminator='\n', extrasaction='ignore')
            w.writeheader()
            for row in arr_rows: w.writerow({k: row.get(k, 'NA') for k in arr_rows[0].keys()})
    with open(P('31_monomer_class_profiles.tsv'), 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(['array_id', 'monomer_class', 'family_id', 'consensus_length_bp', 'consensus_GC_percent', 'consensus_entropy_bits',
                    'consensus_k5_entropy_bits', 'consensus_k7_entropy_bits', 'palindromy_call', 'self_vs_revcomp_identity',
                    'n_copies_in_class', 'pct_of_array_copies', 'n_complete_copies', 'copy_len_mean', 'copy_len_sd', 'copy_len_cv',
                    'within_class_divergence_mean', 'within_class_divergence_sd', 'within_class_divergence_p90',
                    'min_identity_to_other_classes', 'mean_identity_to_other_classes', 'n_copies_in_profile',
                    f'n_variable_positions_maf{a.maf}', f'n_conserved_windows_ge{a.window_bp}bp'])
        w.writerows(cls_rows)
    with open(P('31_registered_variants.tsv'), 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(['array_id', 'monomer_class', 'position_1based', 'consensus_base', 'A', 'C', 'G', 'T', 'del', 'n_aligned', 'MAF', 'minor_base'])
        w.writerows(var_rows)
    with open(P('31_conserved_windows.tsv'), 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(['array_id', 'monomer_class', 'start_1based', 'end_1based', 'length_bp', 'mean_conservation', 'consensus_window', 'assay_status'])
        w.writerows(win_rows)

    # ---- family profiles (within-family identity from the saved matrix when present)
    with open(P('31_family_profiles.tsv'), 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(['family_id', 'n_arrays_dominant', 'n_arrays_containing', 'n_class_consensuses', 'dominant_bp', 'consensus_len_mean',
                    'consensus_len_sd', 'consensus_GC_mean', 'consensus_GC_sd', 'period_mode_median', 'period_min', 'period_max'])
        ndom = collections.Counter(dom.values())
        for f, acc in sorted(fam_acc.items(), key=lambda kv: -len(kv[1]['arrays'])):
            w.writerow([f, ndom.get(f, 0), len(acc['arrays']), acc['classes'], acc['bp'],
                        round(float(np.mean(acc['length'])), 1), round(float(np.std(acc['length'])), 1),
                        round(float(np.mean(acc['gc'])), 2), round(float(np.std(acc['gc'])), 2),
                        int(np.median(acc['period'])), min(acc['period']), max(acc['period'])])

    # ---- schema summary tables from TRF + arrays
    trf_path = P('01_trf_calls_extended.tsv')
    sizes = fai.sizes()
    if os.path.exists(trf_path) and not a.array_id:
        per = collections.defaultdict(lambda: collections.defaultdict(list))
        win = collections.defaultdict(lambda: collections.defaultdict(list))   # (chrom, w) -> class -> intervals
        W = 250000
        for r in csv.DictReader(open(trf_path), delimiter='\t'):
            c = r['chrom']; s, e = int(r['start_0based']), int(r['end']); L = e - s; p = int(r['period_bp'])
            cls = 'micro' if p <= 6 else ('mini' if p <= 60 else 'sat')
            per[c][cls].append((L, p, float(r['copy_number']), float(r['AT_percent'])))
            lc = 'TR_101_500' if 101 <= L <= 500 else ('TR_501_2000' if 501 <= L <= 2000 else ('TR_gt2000' if L > 2000 else None))
            if lc:
                for wi in range(s // W, (e - 1) // W + 1):
                    win[(c, wi)][lc].append((max(s, wi * W), min(e, (wi + 1) * W)))
        arr_by_c = collections.defaultdict(list)
        for r in arrays: arr_by_c[r['chrom']].append(r)
        with open(P('31_chromosome_TR_summary.tsv'), 'w', newline='') as fh:
            w = csv.writer(fh, delimiter='\t', lineterminator='\n')
            w.writerow(['chrom', 'chromosome_length_bp', 'Microsatellite_loci', 'Microsatellite_bp', 'Minisatellite_loci', 'Minisatellite_bp',
                        'Satellite_loci_gt60', 'Satellite_bp_gt60', 'Satellite_pct', 'period_median_bp', 'period_mode_bp',
                        'copy_number_median', 'maximum_array_length_bp', 'n_arrays', 'n_arrays_gt10kb', 'n_arrays_gt100kb',
                        'AT_percent_by_class', 'class_definition'])
            for c in sizes:
                d = per.get(c, {})
                def agg(k):
                    v = d.get(k, []); return len(v), sum(x[0] for x in v)
                mi, mib = agg('micro'); mn, mnb = agg('mini'); sa, sab = agg('sat')
                sat = d.get('sat', [])
                pers = [x[1] for x in sat]
                arrs = arr_by_c.get(c, [])
                atc = ';'.join(f'{k}={np.mean([x[3] for x in d[k]]):.1f}' for k in ('micro', 'mini', 'sat') if d.get(k))
                w.writerow([c, sizes[c], mi, mib, mn, mnb, sa, sab, round(100 * sab / sizes[c], 4),
                            (int(np.median(pers)) if pers else 'NA'), (collections.Counter(pers).most_common(1)[0][0] if pers else 'NA'),
                            (round(float(np.median([x[2] for x in sat])), 1) if sat else 'NA'),
                            (max(int(x['array_length_bp']) for x in arrs) if arrs else 0), len(arrs),
                            sum(1 for x in arrs if int(x['array_length_bp']) > 10000), sum(1 for x in arrs if int(x['array_length_bp']) > 100000),
                            atc, 'TRF period: micro<=6; mini 7-60; satellite>60 bp'])
        with open(P('31_window250kb_TR_classes.tsv'), 'w', newline='') as fh:
            w = csv.writer(fh, delimiter='\t', lineterminator='\n')
            w.writerow(['chrom', 'win_start', 'win_end', 'non_N_bp', 'TR_101_500_bp', 'TR_101_500_fraction', 'TR_501_2000_bp',
                        'TR_501_2000_fraction', 'TR_gt2000_bp', 'TR_gt2000_fraction', 'class_definition'])
            for c in sizes:
                seq = chromseq(c)
                for wi in range(0, (sizes[c] - 1) // W + 1):
                    ws, we = wi * W, min(sizes[c], (wi + 1) * W)
                    nonN = (we - ws) - seq[ws:we].count('N')
                    row = [c, ws, we, nonN]
                    for lc in ('TR_101_500', 'TR_501_2000', 'TR_gt2000'):
                        iv = sorted(win.get((c, wi), {}).get(lc, []))
                        cov = 0; last = ws
                        for x, y in iv:
                            if y > last: cov += y - max(x, last); last = y
                        row += [cov, round(cov / max(1, nonN), 5)]
                    row.append('TRF interval length (bp), not period; union bp per 250 kb window')
                    w.writerow(row)
    # ---- centromere summary
    if a.centromeres and os.path.exists(a.centromeres) and not a.array_id:
        gaps = {}
        with open(P('31_centromere_summary.tsv'), 'w', newline='') as fh:
            w = csv.writer(fh, delimiter='\t', lineterminator='\n')
            w.writerow(['chrom', 'cen_start_0based', 'cen_end', 'centromere_length_bp', 'chromosome_length_bp', 'n_arrays_overlapping',
                        'satellite_bp_in_centromere', 'dominant_satellite_family', 'secondary_satellite_families', 'period_mode_bp',
                        'period_range_bp', 'n_monomers', 'array_orientation', 'AT_percent', 'N_content_bp', 'centromere_confidence',
                        'source_version', 'qc_flag'])
            for line in open(a.centromeres):
                if line.startswith(('#', 'track')) or not line.strip(): continue
                f = line.rstrip('\n').split('\t'); c, s, e = f[0], int(f[1]), int(f[2])
                if c not in sizes: continue
                ov = [x for x in arrays if x['chrom'] == c and int(x['end']) > s and int(x['start_0based']) < e]
                fams = collections.Counter()
                for x in ov: fams[dom.get(x['array_id'], 'unassigned')] += min(e, int(x['end'])) - max(s, int(x['start_0based']))
                nm = sum(len(copies_by_array.get(x['array_id'], [])) for x in ov)
                pers = [int(x['period_mode_bp']) for x in ov]
                revs = [float(strings[x['array_id']]['reverse_fraction']) for x in ov if x['array_id'] in strings]
                orient = ('mixed' if any(0.35 < v < 0.65 for v in revs) else 'uniform') if revs else 'NA'
                seg = chromseq(c)[s:e]
                at = 100 * (seg.count('A') + seg.count('T')) / max(1, len(seg) - seg.count('N'))
                w.writerow([c, s, e, e - s, sizes[c], len(ov), sum(fams.values()),
                            (fams.most_common(1)[0][0] if fams else 'NA'), ';'.join(k for k, _ in fams.most_common()[1:4]) or 'NA',
                            (collections.Counter(pers).most_common(1)[0][0] if pers else 'NA'), (f'{min(pers)}-{max(pers)}' if pers else 'NA'),
                            nm, orient, round(at, 2), seg.count('N'), (f[4] if len(f) > 4 else 'NA'), run_id,
                            'putative_centromere_not_validated'])
    print(f'    profiles: {len(arr_rows)} arrays, {ncls} classes, {len(var_rows)} variable positions, {len(win_rows)} conserved windows')


if __name__ == '__main__':
    main()
