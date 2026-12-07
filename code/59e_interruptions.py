#!/usr/bin/env python3
"""59e: interruptions between neighbouring catalogue runs of the same family (gap <= --max-gap), classified without EDTA's satellite labels.
For each gap: EDTA features whose label is intrinsic to the flanking runs (59c intrinsic_labels at --intrinsic-cut) are ignored; the rest give
TE coverage. Class: TE_insertion (TE >= --class-cut of the gap) [until 2026-12-04 also missed_TE_54 (a step-54 known-TE insertion family covers
>= cut): since WL45.PENDING.STEP54_REPORT_ONLY the step-54 tables = the v4.5 insertion set are REPORT ONLY, columns hist_v45_step54_frac,
hist_v45_step54_class, hist_v45_step54_coverage (code/step54_hist.py); they do not enter the column class],
other:exon_CDS / other:intron / other:ncRNA / other:SSR (the covering annotation type; 2026-11-01, audit C16: 'other_annotation' used to
pool whole gene spans with exons and never loaded SSR), unannotated.
v2 (2026-10-21): the intrinsic-label filter is per feature, not per label. An EDTA feature with a label intrinsic to the flanking runs still
counts as TE when it is a whole element sitting in the gap (>= OWN of its length inside the gap and >= MINLEN bp): EDTA gives MacSat03 and a
7.5-kb LTR element interleaved with it the same label (LTR/unknown), and the v1 filter dropped the element.
v4.7 (2026-10-26): no interruption across an assembly gap (env SATCHAIN_GAPS or --gaps = gap BED); reported as refused; 2026-11-01: a
zero-length contig join exactly on a run edge is refused too (closed test, audit HB07).
2026-11-01 (audit C16): neighbours are consecutive SATELLITE runs of the same family (family_v46 when present) on a chromosome, whatever
their array_id (the old rule chained inside one v4.5 array_id only, so runs of one family in adjacent candidate intervals were never
examined and runs of different families inside one interval counted as one array). --sweep writes 59e_sweep_<G>.tsv over class-cut
0.3 / 0.5 / 0.7 x intrinsic-cut 0.2 / 0.3 / 0.5 (the 59c table carries all three) x max-gap 10 / 20 / 50 kb.
2026-11-10 (review R4): cover() looks back by the longest interval of each track (was a fixed 200 kb that missed genes > 200 kb, so
intron cover was under-counted); --intrinsic-cut matched by value and refused when absent from 59c (was a silent fallback); runs with
no 59c row are reported. Known limit (not changed): an interruption may contain catalogue runs of OTHER families (their bp are classified
like any other sequence of the gap).
Output: <cat59 dir>/59e_interruptions_<G><suffix>.tsv and a summary.
usage: 59e_interruptions.py <G> <cat59 dir> <func folder> <ins54 dir> [--max-gap 50000] [--own 0.8] [--min-len 500] [--class-cut 0.5]
       [--intrinsic-cut 0.3] [--gaps <bed>] [--suffix s] [--sweep] [--all-classes]"""
import sys, csv, gzip, collections, bisect, os, glob, argparse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from satpaths import func_path, func_dir; from gaps import Gaps
ap = argparse.ArgumentParser(); ap.add_argument('G'); ap.add_argument('C'); ap.add_argument('FUNC'); ap.add_argument('INS')
ap.add_argument('--max-gap', type=int, default=50000); ap.add_argument('--own', type=float, default=0.8); ap.add_argument('--min-len', type=int, default=500)
ap.add_argument('--class-cut', type=float, default=0.5); ap.add_argument('--intrinsic-cut', default='0.3'); ap.add_argument('--gaps', default=os.environ.get('SATCHAIN_GAPS', ''))
ap.add_argument('--suffix', default=''); ap.add_argument('--sweep', action='store_true'); ap.add_argument('--all-classes', action='store_true', help='chain gene arrays too (default: satellite runs only)')
a = ap.parse_args(); G, C, FUNC, INS = a.G, a.C, a.FUNC, a.INS; MAXGAP, OWN, MINLEN, SUF = a.max_gap, a.own, a.min_len, a.suffix
runs = [r for r in csv.DictReader(open(f'{C}/59_catalogue_{G}.tsv'), delimiter='\t') if a.all_classes or r['element_class'] == 'satellite']
FAM = lambda r: r.get('family_v46') or r['family']
AID = lambda r: r.get('array_id_v46') or r['array_id'].split('~g')[0]   # 2026-11-10 (R4): same fallback as 59c / 59d (was a bare r['array_id_v46'])
intr = collections.defaultdict(dict)
for r in csv.DictReader(open(f'{C}/59c_te_{G}.tsv'), delimiter='\t'):
    for k, v in r.items():
        if k.startswith('intrinsic_labels_'): intr[k.split('_')[-1]][r['run_id']] = set(x for x in v.split(',') if x != 'none')
GAPS = Gaps(a.gaps) if a.gaps else None
te = collections.defaultdict(list)
for l in gzip.open(func_path(FUNC, G, '_repeats_EDTA', f'fClaHyb_{G}.TEanno.sorted.gff3.gz'), 'rt'):
    if l.startswith('#'): continue
    f = l.rstrip('\n').split('\t')
    if len(f) < 9 or f[2] in ('repeat_region', 'target_site_duplication', 'long_terminal_repeat'): continue
    te[f[0]].append((int(f[3]) - 1, int(f[4]), dict(x.split('=', 1) for x in f[8].split(';') if '=' in x).get('classification', f[2])))
for v in te.values(): v.sort()
other = {k: collections.defaultdict(list) for k in ('exon_CDS', 'gene', 'ncRNA', 'SSR')}
for l in gzip.open(func_path(FUNC, G, '_genes_lifton', f'fClaHyb_{G}.lifton.sorted.gff3.gz'), 'rt'):
    if l.startswith('#'): continue
    f = l.split('\t')
    if len(f) > 4 and f[2] in ('exon', 'CDS'): other['exon_CDS'][f[0]].append((int(f[3]) - 1, int(f[4])))
    elif len(f) > 4 and f[2] == 'gene': other['gene'][f[0]].append((int(f[3]) - 1, int(f[4])))
for sub, name in (('_ncRNA_rfam', 'rfam.all_classes'), ('_tRNA_tRNAscan', 'tRNA'), ('_rRNA_barrnap', 'rRNA'), ('_ncRNA_all', 'ncRNA_all')):
    p = func_path(FUNC, G, sub, f'fClaHyb_{G}.{name}.sorted.gff3.gz', required=False)
    if not p: continue
    for l in gzip.open(p, 'rt'):
        if l.startswith('#'): continue
        f = l.split('\t')
        if len(f) > 4 and f[2] not in ('gene', 'region'): other['ncRNA'][f[0]].append((int(f[3]) - 1, int(f[4])))
for p in glob.glob(os.path.join(func_dir(FUNC, G, '_TR'), 'GMATA_SSR', f'fClaHyb_{G}.SSR.*.bed.gz')):
    for l in gzip.open(p, 'rt'):
        f = l.split('\t'); other['SSR'][f[0]].append((int(f[1]), int(f[2])))
for d in other.values():
    for v in d.values(): v.sort()
# 2026-12-04 (lane WL45 L13; author decision WL45.PENDING.STEP54_REPORT_ONLY). The step-54 tables are the v4.5 insertion set (code/step54_hist.py):
# made on the arrays of the v4.5 runs, by no stage of v5.0. Until this date the class of an interruption came from them in one case: an
# interruption with EDTA TE cover below the cut and step-54 known-TE cover >= the cut got the class missed_TE_54 (before other:* and unannotated).
# Now the column class is computed WITHOUT these tables (TE_insertion, else other:<type>, else unannotated); what the former rule gave is kept in
# the history column hist_v45_step54_class, the cover in hist_v45_step54_frac (was missed_TE54_frac), with hist_v45_step54_coverage.
# Effect: an interruption that was missed_TE_54 is now other:<type> or unannotated (v4.9 run: 98 of 3,179 Gar and 97 of 7,033 Mac interruptions);
# array_architecture.py takes its interruption class from the column class, so its features no longer depend on the v4.5 insertion set.
import step54_hist as H54
S54 = H54.load(INS, G)
kte = {c: [(s, e) for s, e, _ in v] for c, v in S54['known'].items()}


def own(x, s, e):                      # whole element inside the gap: counts as TE even with an intrinsic label
    L = x[1] - x[0]; return L >= MINLEN and (min(e, x[1]) - max(s, x[0])) >= OWN * L


def maxlen(iv):                        # longest interval per chromosome: the look-back for the bisect in cover() / te_top()
    return {c: max((x[1] - x[0] for x in v), default=0) for c, v in iv.items()}


TEML = maxlen(te); KML = maxlen(kte); OML = {k: maxlen(d) for k, d in other.items()}


def cover(iv, c, s, e, skip=None, ml=None):
    # 2026-11-10 (R4): the look-back was a fixed 200 kb, so a feature starting > 200 kb before the gap was never seen (194 Gar / 180 Mac
    # LiftOn genes and 6 / 3 EDTA features are longer than 200 kb): intron and TE cover were under-counted. Look-back = longest interval
    # of the track on that chromosome.
    lb = ml.get(c, 0) if ml is not None else maxlen({c: iv.get(c, [])}).get(c, 0)
    v = iv.get(c, []); i = bisect.bisect_left(v, (s - lb,)); pts = []
    for x in v[i:]:
        if x[0] >= e: break
        if x[1] > s and (skip is None or len(x) < 3 or x[2] not in skip or own(x, s, e)): pts.append((max(s, x[0]), min(e, x[1])))
    pts.sort(); t = 0; cur = None
    for a_, b in pts:
        if cur and a_ <= cur[1]: cur[1] = max(cur[1], b)
        else:
            if cur: t += cur[1] - cur[0]
            cur = [a_, b]
    return t + (cur[1] - cur[0] if cur else 0)


by = collections.defaultdict(list)
for r in runs: by[(r['chrom'], FAM(r))].append(r)
pairs = []                                                   # (a, b) consecutive runs of one family on one chromosome
for key, rs in by.items():
    rs.sort(key=lambda r: int(r['start0']))
    for x, y in zip(rs, rs[1:]): pairs.append((x, y))


def classify(a_, b, cut, icut, maxgap):
    s, e = int(a_['end']), int(b['start0']); c = a_['chrom']
    if e <= s or e - s > maxgap: return None
    if GAPS is not None and GAPS.between(c, s, e, closed=True): return 'refused'
    skip = intr[icut].get(a_['run_id'], set()) | intr[icut].get(b['run_id'], set()); L = e - s
    t = cover(te, c, s, e, skip, TEML); k = cover(kte, c, s, e, ml=KML)
    ex = cover(other['exon_CDS'], c, s, e, ml=OML['exon_CDS']); gn = cover(other['gene'], c, s, e, ml=OML['gene'])
    nc = cover(other['ncRNA'], c, s, e, ml=OML['ncRNA']); ss = cover(other['SSR'], c, s, e, ml=OML['SSR']); intron = max(0, gn - ex)
    oth = max((('exon_CDS', ex), ('intron', intron), ('ncRNA', nc), ('SSR', ss)), key=lambda kv: kv[1])
    cls = 'TE_insertion' if t >= cut * L else f'other:{oth[0]}' if oth[1] >= cut * L else 'unannotated'      # 2026-12-04: no step-54 class (report only, see above)
    h54 = 'missed_TE_54' if t < cut * L and k >= cut * L else ''                                               # what the rule of before 2026-12-04 gave: HISTORY column
    top = collections.Counter(); v = te.get(c, [])           # 2026-11-10 (R4): bisect window instead of a scan of the whole chromosome (same result)
    for x in v[bisect.bisect_left(v, (s - TEML.get(c, 0),)):]:
        if x[0] >= e: break
        if x[1] > s and (x[2] not in skip or own(x, s, e)): top[x[2]] += min(e, x[1]) - max(s, x[0])
    return [G, FAM(a_), a_['array_id'], b['array_id'], 'same_array' if AID(a_) == AID(b) else 'across_arrays', c, s, e, L, a_['run_id'], b['run_id'],
            round(t / L, 3), round(k / L, 3), round(ex / L, 3), round(intron / L, 3), round(nc / L, 3), round(ss / L, 3), cls, top.most_common(1)[0][0] if top else 'none',
            h54, H54.coverage(S54, c, s, e)]


HDR = ['subgenome', 'family', 'array_left', 'array_right', 'array_relation', 'chrom', 'start0', 'end', 'bp', 'run_left', 'run_right', 'TE_frac', 'hist_v45_step54_frac', 'exon_CDS_frac',
       'intron_frac', 'ncRNA_frac', 'SSR_frac', 'class', 'top_TE_label', 'hist_v45_step54_class', 'hist_v45_step54_coverage']      # 2026-12-04: column 13 renamed (was missed_TE54_frac); two history columns added at the end
# 2026-11-10 (R4): the cut is matched by value ('0.30' = '0.3'); a cut absent from 59c used to fall back silently to the smallest one.
icut0 = next((k for k in sorted(intr) if abs(float(k) - float(a.intrinsic_cut)) < 1e-9), None)
if icut0 is None: sys.exit(f'--intrinsic-cut {a.intrinsic_cut} not in 59c_te_{G}.tsv (cuts there: {sorted(intr)})')
no59c = sorted({r['run_id'] for r in runs} - set(intr[icut0]))
if no59c: print(f'WARNING {G}: {len(no59c)} runs have no 59c row (no intrinsic-label filter next to them), e.g. {no59c[:3]}', file=sys.stderr)
out = []; refused = 0; S = collections.Counter(); B = collections.Counter()
for x, y in pairs:
    r = classify(x, y, a.class_cut, icut0, MAXGAP)
    if r is None: continue
    if r == 'refused': refused += 1; continue
    out.append(r); S[r[17]] += 1; B[r[17]] += r[8]
with open(f'{C}/59e_interruptions_{G}{SUF}.tsv', 'w', newline='') as fh:
    w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(HDR); w.writerows(out)
print(G, 'interruptions between consecutive same-family satellite runs (<= %d bp, own %.2f, minlen %d, class cut %.2f, intrinsic cut %s):' % (MAXGAP, OWN, MINLEN, a.class_cut, icut0),
      {k: (S[k], round(B[k] / 1e6, 3)) for k in sorted(S)}, '| refused at assembly gaps / joins:', refused if GAPS is not None else 'no gap BED given',
      '| across arrays:', sum(1 for r in out if r[4] == 'across_arrays'))
tl = collections.Counter(x[18] for x in out if x[17] == 'TE_insertion'); print('   top TE labels:', tl.most_common(6))
h54n = collections.Counter(x[17] for x in out if x[19] == 'missed_TE_54')
print(f'   REPORT ONLY, {H54.LABEL}: interruptions the rule of before 2026-12-04 would have called missed_TE_54: {sum(h54n.values())} (their class now: {dict(h54n)}); column hist_v45_step54_class, the column class does not read the tables')
print('   ' + H54.missingness([(x[20], x[8]) for x in out], 'interruptions'))
if a.sweep:
    with open(f'{C}/59e_sweep_{G}{SUF}.tsv', 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(['class_cut', 'intrinsic_cut', 'max_gap', 'n', 'Mb', 'class', 'n_class', 'Mb_class'])
        for cut in (0.3, 0.5, 0.7):
            for icut in sorted(intr):
                for mg in (10000, 20000, 50000):
                    Sx = collections.Counter(); Bx = collections.Counter(); n = 0; t = 0
                    for x, y in pairs:
                        r = classify(x, y, cut, icut, mg)
                        if r is None or r == 'refused': continue
                        n += 1; t += r[8]; Sx[r[17]] += 1; Bx[r[17]] += r[8]
                    for k in sorted(Sx): w.writerow([cut, icut, mg, n, round(t / 1e6, 3), k, Sx[k], round(Bx[k] / 1e6, 3)])
    print('   sweep written')
