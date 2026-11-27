"""lm_validation_f2.py (2026-11-21, G2 rerun on FREEZE 2: frozen outputs from validation50_f2; copy of lm_validation.py): per-array validation of the FROZEN step 03 against v4.8 and v4.9 on the 48 stratified
arrays (large_monomers/SELECTION.tsv). All three versions are scored by step 56 with the SAME HMM of record (v4.9 run/hmm56_<G>/56_hmm_params.tsv,
--params), --continuity evidence --genome, --gaps, posterior 0.95 (folders validation50/hmm_<v48|v49|frozen>_ev_<G>).
Per array and version:
  tiles, confident_bp (union of tiles >= 80 % identity to their class consensus) and its share of the array, runs and run bp (step 56),
  identity distribution of all tiles (q10 / median / q90, share >= 80 %), dominant class by confident bp (consensus length, family type by the
  denovo_v3.py rules as in pilot_regression.py: micro / lowC / complex), top-3 classes,
  phase consistency = share of confident complete tiles of the dominant class with length within 10 % of its consensus AND abutting the
  next tile (|start(i+1) - end(i)| <= 3 bp), boundary agreement = share of tile starts within 5 bp of a v4.9 tile start, truncated / boundary
  tiles share, homology of the dominant unit to the v4.8 and v4.9 dominant units (circular identity of the shorter against the longer
  doubled consensus, both strands; 'same unit' = length within 5 % and >= 80 %),
  split decisions (03_unit_reduction.tsv) with the evidence columns of the frozen rule (A_n, confidence, slot identity, primitive share,
  information gain, decision).
Flags: REGRESSION when the frozen run is worse than BOTH v4.8 and v4.9 on confident bp (< 0.98 x min), runs (> max + 1 with less run bp),
bp-weighted tile identity (< min - 1 point), UNIT_CHANGE (to review) when the dominant unit (by confident bp)
matches neither v4.8 nor v4.9 (class identity: length within 5 % and >= 80 %); IMPROVEMENT when better than
both on confident bp (> 1.02 x max), fewer runs with no less run bp, or bp-weighted identity (> max + 1). (The tile median is reported but not
flagged: many short added tiles move it without changing coverage.)
Outputs large_monomers/LARGE_MONOMER_VALIDATION_freeze2_2026-11-21.tsv (one row per array x version) and VALIDATION_FLAGS_freeze2_2026-11-21.tsv (one row per array).
usage: lm_validation.py (no arguments)"""
import csv, collections, os
import numpy as np, edlib
V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'; VAL = f'{V9}/pilot_evidence_2026-11-20/validation50'
LM = f'{V9}/run/preproduction_audit_2026-11-21/large_monomers'; TAB = chr(9); NL = chr(10)
csv.field_size_limit(10 ** 9)
VERS = [('v4.8', 'v48_subset', 'hmm_v48_ev'), ('v4.9', 'v49_subset', 'hmm_v49_ev'), ('frozen', '../validation50_f2', '../validation50_f2/hmm_frozen_ev')]
COMP = str.maketrans('ACGTNRYKMBVDHSWacgtnrykmbvdhsw', 'TGCANYRMKVBHDSWtgcanyrmkvbhdsw')
rc = lambda s: s.translate(COMP)[::-1]


def circ(a, b):
    if not a or not b: return None
    if len(a) > len(b): a, b = b, a
    best = 0.0
    for bb in (b, rc(b)):
        r = edlib.align(a, bb + bb, mode='HW')
        if r['editDistance'] >= 0: best = max(best, 100.0 * (1 - r['editDistance'] / len(a)))
    return round(best, 1)


def ftype(c):                                           # pilot_regression.py / denovo_v3.py rules
    c = c.upper()
    if not c: return ''
    for p in range(1, 7):
        if len(c) > p and sum(1 for i in range(len(c)) if c[i] == (c[p:] + c[:p])[i]) / len(c) >= 0.85: return 'micro'
    if len(c) < 80 and max(c.count(a) + c.count(b) for a in 'ACGT' for b in 'ACGT' if a < b) / max(1, len(c)) >= 0.85: return 'lowC'
    return 'complex'


def load(d, ids):
    T = collections.defaultdict(list); cons = {}; red = collections.defaultdict(list)
    with open(f'{d}/03_monomer_copies.tsv', newline='') as fh:
        h = fh.readline().rstrip('\r\n').split(TAB); ix = {k: i for i, k in enumerate(h)}
        for l in fh:
            f = l.rstrip('\r\n').split(TAB)
            if f[ix['array_id']] not in ids: continue
            try: idt = float(f[ix['best_alignment_identity']])
            except ValueError: idt = 0.0
            T[f[ix['array_id']]].append((int(f[ix['genomic_start_0based']]), int(f[ix['genomic_end']]), idt, f[ix['monomer_class']],
                                         f[ix['complete_or_truncated']] == 'complete', f[ix['boundary_copy']] not in ('no', '', 'NA', 'False')))
    for r in csv.DictReader(open(f'{d}/03_array_consensus.tsv'), delimiter=TAB): cons[(r['array_id'], r['monomer_class'])] = r['consensus_sequence'].upper()
    p = f'{d}/03_unit_reduction.tsv'
    for r in (csv.DictReader(open(p), delimiter=TAB) if os.path.exists(p) else []): red[r['array_id']].append(r)
    return T, cons, red


def runs(p):
    R = collections.defaultdict(list)
    if not os.path.exists(p): return None
    for l in open(p):
        f = l.split(TAB); R[f[0]].append((int(f[1]), int(f[2])))
    return R


def union(iv, a, b):
    m = np.zeros(b - a, bool)
    for s, e in iv:
        s, e = max(s, a), min(e, b)
        if e > s: m[s - a:e - a] = True
    return m


def main():
    S = list(csv.DictReader(open(f'{LM}/SELECTION.tsv'), delimiter=TAB)); rows = []; flags = []
    for G in ('Gar', 'Mac'):
        A = {r['array_id']: r for r in csv.DictReader(open(f'{VAL}/inputs/02_arrays_{G}.tsv'), delimiter=TAB)}
        ids = set(A); D = {}
        for vn, sub, hd in VERS:
            d = f'{VAL}/{sub}/{G}' if sub != '.' else f'{VAL}/{G}'
            D[vn] = load(d, ids) + (runs(f'{VAL}/{hd}_{G}/56_runs_post0.95.bed'),)
        st = {r['array_id']: r for r in csv.DictReader(open(f'{VAL}/../validation50_f2/{G}/03_array_status.tsv'), delimiter=TAB)}
        for s in [x for x in S if x['genome'] == G]:
            aid = s['array_id']; a, b, ch = int(A[aid]['start_0based']), int(A[aid]['end']), A[aid]['chrom']
            M = {}
            for vn, _, _ in VERS:
                T, cons, red, R = D[vn]; ts = sorted(T.get(aid, []))
                conf = union([(x[0], x[1]) for x in ts if x[2] >= 80], a, b)
                rr = [(x, y) for x, y in (R or {}).get(ch, []) if y > a and x < b]
                ids_ = np.array([x[2] for x in ts]) if ts else np.array([0.0])
                bp = collections.Counter()
                for x in ts:
                    if x[2] >= 80: bp[x[3]] += min(x[1], b) - max(x[0], a)
                dom = bp.most_common(1)[0][0] if bp else (collections.Counter(x[3] for x in ts).most_common(1)[0][0] if ts else '')
                dc = cons.get((aid, dom), '')
                dt = [x for x in ts if x[3] == dom]
                ok = 0; nc = 0
                for i, x in enumerate(dt):
                    if not (x[2] >= 80 and x[4]): continue
                    nc += 1; nxt = dt[i + 1] if i + 1 < len(dt) else None
                    if dc and abs((x[1] - x[0]) - len(dc)) <= 0.1 * len(dc) and nxt is not None and abs(nxt[0] - x[1]) <= 3: ok += 1
                M[vn] = dict(ts=ts, dom=dom, dc=dc, red=red.get(aid, []))
                rows.append(dict(genome=G, array_id=aid, stratum=s['stratum'], stratum_label=s['stratum_label'], array_bp=b - a, family_v49=s['family_v49'], version=vn,
                                 tiles=len(ts), confident_bp=int(conf.sum()), confident_share=round(float(conf.mean()), 3),
                                 runs=len(rr) if R is not None else 'NA', run_bp=int(union(rr, a, b).sum()) if R is not None else 'NA',
                                 identity_q10=round(float(np.percentile(ids_, 10)), 1), identity_median=round(float(np.median(ids_)), 1),
                                 identity_q90=round(float(np.percentile(ids_, 90)), 1), identity_bp_weighted=round(float(np.average(ids_, weights=np.array([max(1, x[1] - x[0]) for x in ts]))) if ts else 0.0, 1), share_tiles_ge80=round(float((ids_ >= 80).mean()), 3),
                                 dominant_class=dom, dominant_unit_bp=len(dc), dominant_family_type=ftype(dc),
                                 top3_classes='; '.join(f"{c} {len(cons.get((aid, c), ''))} bp {ftype(cons.get((aid, c), ''))} {v} bp" for c, v in bp.most_common(3)),
                                 classes=len({x[3] for x in ts}), phase_consistency=round(ok / nc, 3) if nc else '',
                                 truncated_share=round(sum(1 for x in ts if not x[4]) / max(1, len(ts)), 3), boundary_copies=sum(1 for x in ts if x[5]),
                                 split_decisions='; '.join(f"{r['parent_class']} {r['parent_unit_bp']}->{r['n_subunits']}x{r['subunit_bp']} {r['unit_label']} {r['decision']}"
                                                           + (f" [A_n {r['A_n']}, {r['confidence']}, slot id {r['slot_identity_mean']}, prim {r.get('primitive_share', '')}{'/' + r.get('primitive_motif', '') if r.get('primitive_motif') else ''}, gain {r.get('info_gain_pts', '')}]" if vn == 'frozen' else '')
                                                           for r in red.get(aid, [])) or 'none'))
            # cross-version: unit homology, boundary agreement, flags
            v9starts = np.array(sorted(x[0] for x in M['v4.9']['ts'])) if M['v4.9']['ts'] else np.array([])
            for r in rows[-3:]:
                vn = r['version']; dc = M[vn]['dc']
                r['unit_identity_to_v48'] = circ(dc, M['v4.8']['dc']); r['unit_identity_to_v49'] = circ(dc, M['v4.9']['dc'])
                L8, L9 = len(M['v4.8']['dc']), len(M['v4.9']['dc'])
                r['same_unit_as_v48'] = bool(L8 and abs(len(dc) - L8) <= 0.05 * L8 and (r['unit_identity_to_v48'] or 0) >= 80)
                r['same_unit_as_v49'] = bool(L9 and abs(len(dc) - L9) <= 0.05 * L9 and (r['unit_identity_to_v49'] or 0) >= 80)
                if len(v9starts):
                    xs = np.array([x[0] for x in M[vn]['ts']]); k = np.searchsorted(v9starts, xs)
                    dmin = np.minimum(np.abs(xs - v9starts[np.clip(k, 0, len(v9starts) - 1)]), np.abs(xs - v9starts[np.clip(k - 1, 0, len(v9starts) - 1)]))
                    r['boundary_agreement_v49'] = round(float((dmin <= 5).mean()), 3) if len(xs) else ''
                else: r['boundary_agreement_v49'] = ''
                sr = st.get(r['array_id'], {})
                r['frozen_status'] = sr.get('status', '') if vn == 'frozen' else ''
                r['frozen_detector_seeded_or_kmer'] = f"kmer_accepted {sr.get('kmer_accepted', '')}; edge_changed {sr.get('edge_changed', '')}" if vn == 'frozen' else ''
            r8, r9, rf = rows[-3:]
            reg, imp = [], []
            if rf['confident_bp'] < 0.98 * min(r8['confident_bp'], r9['confident_bp']): reg.append(f"confident bp {rf['confident_bp']} < 0.98 x min({r8['confident_bp']}, {r9['confident_bp']})")
            if rf['confident_bp'] > 1.02 * max(r8['confident_bp'], r9['confident_bp']): imp.append(f"confident bp {rf['confident_bp']} > 1.02 x max({r8['confident_bp']}, {r9['confident_bp']})")
            if 'NA' not in (rf['runs'], r8['runs'], r9['runs']):
                if rf['runs'] > max(r8['runs'], r9['runs']) + 1 and rf['run_bp'] < min(r8['run_bp'], r9['run_bp']): reg.append(f"runs {rf['runs']} vs {r8['runs']}/{r9['runs']} with less run bp")
                if rf['runs'] < min(r8['runs'], r9['runs']) and rf['run_bp'] >= max(r8['run_bp'], r9['run_bp']): imp.append(f"fewer runs {rf['runs']} vs {r8['runs']}/{r9['runs']}, run bp not lower")
            K = 'identity_bp_weighted'
            if rf[K] < min(r8[K], r9[K]) - 1: reg.append(f"bp-weighted identity {rf[K]} < min({r8[K]}, {r9[K]}) - 1")
            if rf[K] > max(r8[K], r9[K]) + 1: imp.append(f"bp-weighted identity {rf[K]} > max({r8[K]}, {r9[K]}) + 1")
            uc = []
            if not rf['same_unit_as_v48'] and not rf['same_unit_as_v49']: uc.append(f"dominant unit differs from both: {r8['dominant_unit_bp']} / {r9['dominant_unit_bp']} -> {rf['dominant_unit_bp']} bp ({rf['dominant_class']})")
            unit = 'same as v4.9' if rf['same_unit_as_v49'] else ('same as v4.8' if rf['same_unit_as_v48'] else f"changed: {r8['dominant_unit_bp']} / {r9['dominant_unit_bp']} -> {rf['dominant_unit_bp']} bp")
            flags.append(dict(genome=G, array_id=aid, stratum=s['stratum'], stratum_label=s['stratum_label'], array_bp=b - a, family_v49=s['family_v49'],
                              verdict='REGRESSION' if reg else ('UNIT_CHANGE' if uc else ('IMPROVEMENT' if imp else 'PASS')), regressions=' | '.join(reg), unit_change=' | '.join(uc), improvements=' | '.join(imp), dominant_unit=unit,
                              confident_bp_v48_v49_frozen=f"{r8['confident_bp']} / {r9['confident_bp']} / {rf['confident_bp']}",
                              runs_v48_v49_frozen=f"{r8['runs']} / {r9['runs']} / {rf['runs']}",
                              median_identity_v48_v49_frozen=f"{r8['identity_median']} / {r9['identity_median']} / {rf['identity_median']}",
                              bp_weighted_identity_v48_v49_frozen=f"{r8['identity_bp_weighted']} / {r9['identity_bp_weighted']} / {rf['identity_bp_weighted']}",
                              tiles_v48_v49_frozen=f"{r8['tiles']} / {r9['tiles']} / {rf['tiles']}",
                              family_type_v48_v49_frozen=f"{r8['dominant_family_type']} / {r9['dominant_family_type']} / {rf['dominant_family_type']}",
                              frozen_split_decisions=rf['split_decisions']))
    cols = list(rows[0].keys())
    for r in rows:
        for k in r:
            if k not in cols: cols.append(k)
    with open(f'{LM}/LARGE_MONOMER_VALIDATION_freeze2_2026-11-21.tsv', 'w', newline='') as fh:
        fh.write(TAB.join(cols) + NL)
        for r in rows: fh.write(TAB.join(str(r.get(c, '')) for c in cols) + NL)
    with open(f'{LM}/VALIDATION_FLAGS_freeze2_2026-11-21.tsv', 'w', newline='') as fh:
        fh.write(TAB.join(flags[0]) + NL + NL.join(TAB.join(str(v) for v in f.values()) for f in flags) + NL)
    print(collections.Counter(f['verdict'] for f in flags))
    for f in flags: print(f['genome'], f['array_id'], f['stratum'], f['verdict'], f['confident_bp_v48_v49_frozen'], f['runs_v48_v49_frozen'], f['bp_weighted_identity_v48_v49_frozen'], f['tiles_v48_v49_frozen'], f['dominant_unit'], f['regressions'][:160], f['unit_change'][:90], '||', f['improvements'][:80])


if __name__ == '__main__':
    main()
