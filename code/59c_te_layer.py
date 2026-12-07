#!/usr/bin/env python3
"""
59c_te_layer.py  (v4.6; TE content of the catalogue runs without counting EDTA calls on the satellite itself)

Per run, every EDTA feature overlapping it (repeat_region / TSD / LTR-terminal records excluded), grouped by EDTA label:
  carried share = fraction of the run's confident copies that one feature of the label covers >= 50 % of (the copy length by default;
                  min of copy / feature length with SATCHAIN_59C_CARRY=min)
  intrinsic     carried share > cut (0.2 / 0.3 / 0.5, all three written) -> the label describes the satellite (EDTA calling it TE);
                its bp are NOT TE insertions (2026-11-10, R4: the 'uniform' / 'partial' kind named here before was never computed)
  insertion     all other features of the run: TE inserted in the array (bp, n, superfamilies)
Plus, REPORT ONLY (2026-12-04, WL45.PENDING.STEP54_REPORT_ONLY): the v4.5 insertion set (step 54 of the v4.5 runs; code/step54_hist.py): members of
54c 'known_TE' families inside the run, in the columns hist_v45_step54_insertions / hist_v45_step54_bp, with hist_v45_step54_coverage (is the run
inside a place step 54 searched). An array the v4.5 runs did not have was never searched: an empty value there is missing information.
2026-11-01 (audit C10, C17): copies are joined on array_id_v46 (the '~g' gap-split ids of 59 have no copies of their own); a copy 'carries' a
feature only when the feature covers >= 50 % of the COPY (a 60-bp TE fragment inside one copy no longer counts); annotation paths through
satpaths; output goes to <dest>; duplicate tiles dropped (CB01); runs carried from an earlier catalogue (no 03 table) are skipped and counted.
Outputs: <dest>/59c_te_<G>.tsv (per run), summary printed (per intrinsic cut). Env SATCHAIN_59C_CARRY=copy (default) or min selects the carry rule.
usage: 59c_te_layer.py <G> <catalogue> <pipeline out> <new03|-> <func> <ins54 dir> [dest]
"""
import sys, csv, gzip, collections, bisect, os
csv.field_size_limit(1 << 30)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from satpaths import func_path
G, CAT, OUT, N03, FUNC, INS = sys.argv[1:7]; DEST = sys.argv[7] if len(sys.argv) > 7 else os.path.dirname(os.path.abspath(CAT)); os.makedirs(DEST, exist_ok=True)
rows = [r for r in csv.DictReader(open(CAT), delimiter='\t')]
skipped = sum(1 for r in rows if r.get('carried_from', 'none') != 'none'); rows = [r for r in rows if r.get('carried_from', 'none') == 'none']
AID = lambda r: r.get('array_id_v46') or r['array_id'].split('~g')[0]
need = collections.defaultdict(set)
for r in rows: need['existing' if r['source'] == 'existing' else 'new'].add(AID(r))
cop = collections.defaultdict(list)
for src, path in (('existing', os.path.join(OUT, f'fClaHyb_{G}_satellites', '03_monomer_copies.tsv')), ('new', os.path.join(N03, '03_monomer_copies.tsv') if N03 not in ('', '-') else '')):
    if not path or not os.path.exists(path): continue
    with open(path, newline='') as fh:
        rd = csv.reader(fh, delimiter='\t'); h = next(rd); ix = {k: i for i, k in enumerate(h)}
        for row in rd:
            if row[ix['array_id']] not in need[src]: continue
            try: idt = float(row[ix['best_alignment_identity']])
            except ValueError: continue
            if row[ix['complete_or_truncated']] == 'complete' and idt >= 80: cop[row[ix['array_id']]].append((int(row[ix['genomic_start_0based']]), int(row[ix['genomic_end']])))
for k, v in cop.items(): cop[k] = sorted(set(v))
te = collections.defaultdict(list)
for l in gzip.open(func_path(FUNC, G, '_repeats_EDTA', f'fClaHyb_{G}.TEanno.sorted.gff3.gz'), 'rt'):
    if l.startswith('#'): continue
    f = l.rstrip('\n').split('\t')
    if len(f) < 9 or f[2] in ('repeat_region', 'target_site_duplication', 'long_terminal_repeat'): continue
    cl = dict(x.split('=', 1) for x in f[8].split(';') if '=' in x).get('classification', f[2])
    te[f[0]].append((int(f[3]) - 1, int(f[4]), cl))
for v in te.values(): v.sort()
tst = {c: [x[0] for x in v] for c, v in te.items()}; tml = {c: max(x[1] - x[0] for x in v) for c, v in te.items()}
# 2026-12-04 (lane WL45 L13; author decision WL45.PENDING.STEP54_REPORT_ONLY): the step-54 tables are the v4.5 insertion set (code/step54_hist.py).
# They are reported in the columns hist_v45_step54_* (were missed_TE_insertions_54 / missed_TE_bp_54) with a coverage column; they entered no
# other column of this table before and enter none now.
import step54_hist as H54
S54 = H54.load(INS, G); kte = S54['known']
kml = {c: max(x[1] - x[0] for x in v) for c, v in kte.items()}
CUTS = (0.2, 0.3, 0.5)
RULE = os.environ.get('SATCHAIN_59C_CARRY', 'copy')          # 'copy' (2026-11-01: feature covers >= 50 % of the copy) or 'min' (v4.6: >= 50 % of min(copy, feature)); run both and quote the range
if RULE not in ('copy', 'min'): sys.exit(f'SATCHAIN_59C_CARRY must be copy or min, not {RULE!r}')   # 2026-11-10 (R4): any other value silently meant 'min'
out = []; summ = {c: collections.Counter() for c in CUTS}
for r in rows:
    c, s, e = r['chrom'], int(r['start0']), int(r['end']); cs = [x for x in cop.get(AID(r), []) if x[0] >= s and x[1] <= e]
    assert cs or r['source'] not in ('existing', 'new') or int(r['n_conf']) == 0, f"{r['run_id']}: no confident copies matched (array {AID(r)})"
    i0 = bisect.bisect_left(tst.get(c, []), s - tml.get(c, 0)); i1 = bisect.bisect_left(tst.get(c, []), e)
    F = [x for x in te.get(c, [])[i0:i1] if x[1] > s]
    by = collections.defaultdict(list)
    for x in F: by[x[2]].append(x)
    carried = {}
    for lab, v in by.items():
        vs = sorted(v); vst = [x[0] for x in vs]; ml = max(x[1] - x[0] for x in vs); hit = 0
        for a, b in cs:
            j0, j1 = bisect.bisect_left(vst, a - ml), bisect.bisect_left(vst, b)
            hit += any(min(b, vs[k][1]) - max(a, vs[k][0]) >= 0.5 * ((b - a) if RULE == 'copy' else min(b - a, vs[k][1] - vs[k][0])) for k in range(j0, j1))   # 2026-11-01: >= 50 % of the COPY (C17); SATCHAIN_59C_CARRY=min restores v4.6
        carried[lab] = hit / max(1, len(cs))
    def clipped(xs):
        iv = sorted((max(s, x[0]), min(e, x[1])) for x in xs); t = 0; cur = None
        for a, b in iv:
            if cur and a <= cur[1]: cur[1] = max(cur[1], b)
            else:
                if cur: t += cur[1] - cur[0]
                cur = [a, b]
        return t + (cur[1] - cur[0] if cur else 0)
    rec = dict(run_id=r['run_id'], chrom=c, start0=s, end=e, bp=e - s, family=r['family'], seq_cluster=r.get('seq_cluster', r.get('lineage', 'none')), element_class=r['element_class'],
               EDTA_overlap_bp=clipped(F), labels_carried=';'.join(f'{k}:{v:.2f}' for k, v in sorted(carried.items(), key=lambda kv: -kv[1])[:4]))
    for cut in CUTS:
        intr = {k for k, v in carried.items() if v > cut}
        ins = [x for x in F if x[2] not in intr]
        rec[f'intrinsic_labels_{cut}'] = ','.join(sorted(intr)) or 'none'
        rec[f'TE_insert_bp_{cut}'] = clipped(ins); rec[f'TE_insert_n_{cut}'] = len(ins)
        summ[cut]['runs'] += 1; summ[cut]['bp'] += e - s; summ[cut]['edta_bp'] += rec['EDTA_overlap_bp']; summ[cut]['ins_bp'] += rec[f'TE_insert_bp_{cut}']
        summ[cut]['runs_with_ins'] += rec[f'TE_insert_n_{cut}'] > 0; summ[cut]['runs_intrinsic'] += bool(intr)
    # 2026-11-10 (R4): members OVERLAPPING the run, clipped at both ends (was: members starting inside, clipped at the end only; Gar v4.7:
    # one 460-bp member reaching into a run from the left was missed). Members of 54b never overlap each other (checked), so the sum is a union.
    v = kte.get(c, []); j = bisect.bisect_left(v, (s - kml.get(c, 0), 0, '')); k = [x for x in v[j:] if x[0] < e and x[1] > s]
    rec['hist_v45_step54_insertions'] = len(k); rec['hist_v45_step54_bp'] = sum(min(e, x[1]) - max(s, x[0]) for x in k); rec['hist_v45_step54_coverage'] = H54.coverage(S54, c, s, e)
    out.append(rec)
if not out: sys.exit(f'{G}: no catalogue run to measure ({skipped} carried runs skipped)')   # 2026-11-10 (R4): was an IndexError / ZeroDivisionError
with open(os.path.join(DEST, f'59c_te_{G}.tsv'), 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0].keys()), delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(out)
m54 = sum(x['hist_v45_step54_bp'] for x in out); n54 = sum(x['hist_v45_step54_insertions'] > 0 for x in out)
if skipped: print(f'{G}: {skipped} runs carried from an earlier catalogue skipped (no 03 copies)')
for cut in CUTS:
    S = summ[cut]
    print(f"{G} intrinsic>{cut}: runs {S['runs']}, satellite {S['bp'] / 1e6:.2f} Mb, EDTA overlap {S['edta_bp'] / 1e6:.2f} Mb -> TE insertions {S['ins_bp'] / 1e6:.2f} Mb "
          f"({S['ins_bp'] / S['bp']:.3f} of run bp) in {S['runs_with_ins']} runs; runs where EDTA labels the satellite: {S['runs_intrinsic']}")
print(f'{G}: REPORT ONLY, {H54.LABEL}: known-TE members in {n54} runs, {m54 / 1e6:.2f} Mb (columns hist_v45_step54_*; no class and no other column reads them)')
print(f'{G}: ' + H54.missingness([(x['hist_v45_step54_coverage'], x['bp']) for x in out], 'catalogue runs'))
