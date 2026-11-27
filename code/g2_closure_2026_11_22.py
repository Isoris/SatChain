"""g2_closure_2026_11_22.py (2026-11-22): closing checks of the detector-seed validation (G2) on FREEZE 2, read-only.
(1) manual review of the arrays whose dominant unit differed from v4.8 and v4.9 (5 under freeze 1, 3 under freeze 2): old / new unit,
    lag identity of the array sequence at the old and new unit length (share of positions with s[i] == s[i+L]), confident copies of the
    new dominant class and their median identity, confident bp of all versions.
(2) runs-count reductions: for every array whose freeze-2 run count is lower than v4.9, run bp not covered by a confident tile (>= 80 %)
    of the same version and not covered by an independent-detector stretch = unsupported join bp.
Outputs run/preproduction_audit_2026-11-21/large_monomers/G2_CLOSURE_UNITS_2026-11-22.tsv and G2_CLOSURE_RUNS_2026-11-22.tsv."""
import sys, csv, gzip, collections
import numpy as np
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import io
V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'; P = f'{V9}/pilot_evidence_2026-11-20'; LM = f'{V9}/run/preproduction_audit_2026-11-21/large_monomers'
TAB = chr(9); NL = chr(10); csv.field_size_limit(10 ** 9)
FOLD = {'v4.8': f'{P}/validation50/v48_subset', 'v4.9': f'{P}/validation50/v49_subset', 'freeze2': f'{P}/validation50_f2'}
HMM = {'v4.8': f'{P}/validation50/hmm_v48_ev', 'v4.9': f'{P}/validation50/hmm_v49_ev', 'freeze2': f'{P}/validation50_f2/hmm_frozen_ev'}
FA = {G: io.Fasta(f'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa') for G in ('Gar', 'Mac')}
ARR = {}
for G in ('Gar', 'Mac'):
    for r in csv.DictReader(open(f'{P}/validation50/inputs/02_arrays_{G}.tsv'), delimiter=TAB): ARR[r['array_id']] = (G, r['chrom'], int(r['start_0based']), int(r['end']))


def tiles(v, G, aid):
    out = []
    with open(f'{FOLD[v]}/{G}/03_monomer_copies.tsv') as fh:
        h = next(fh).rstrip(NL).split(TAB); ix = {k: i for i, k in enumerate(h)}
        for l in fh:
            if aid not in l: continue
            f = l.rstrip(NL).split(TAB)
            if f[ix['array_id']] != aid: continue
            try: idt = float(f[ix['best_alignment_identity']])
            except ValueError: idt = 0.0
            out.append((int(f[ix['genomic_start_0based']]), int(f[ix['genomic_end']]), idt, f[ix['monomer_class']]))
    return out


def cons(v, G, aid):
    return {r['monomer_class']: r['consensus_sequence'] for r in csv.DictReader(open(f'{FOLD[v]}/{G}/03_array_consensus.tsv'), delimiter=TAB) if r['array_id'] == aid}


def runs(v, G, ch, a, b):
    return [(int(l.split(TAB)[1]), int(l.split(TAB)[2])) for l in open(f'{HMM[v]}_{G}/56_runs_post0.95.bed') if l.split(TAB)[0] == ch and int(l.split(TAB)[2]) > a and int(l.split(TAB)[1]) < b]


def lag(s, L):
    if len(s) <= 2 * L or L < 1: return float('nan')
    x = np.frombuffer(s.encode(), dtype=np.uint8); return float((x[:-L] == x[L:]).mean())


def mask(iv, a, b):
    m = np.zeros(b - a, bool)
    for s, e in iv:
        s, e = max(s, a), min(e, b)
        if e > s: m[s - a:e - a] = True
    return m


DET = collections.defaultdict(list)
for G in ('Gar', 'Mac'):
    with gzip.open(f'{V9}/extras/underdetected_2026-11-20/detector_scan_{G}.tsv.gz', 'rt') as fh:
        for r in csv.DictReader(fh, delimiter=TAB): DET[(G, r['chrom'])].append((int(r['start']), int(r['end'])))
flags = {r['array_id']: r for r in csv.DictReader(open(f'{LM}/VALIDATION_FLAGS.tsv'), delimiter=TAB)}
flags2 = {r['array_id']: r for r in csv.DictReader(open(f'{LM}/VALIDATION_FLAGS_freeze2_2026-11-21.tsv'), delimiter=TAB)}
review = sorted({a for a, r in flags.items() if r['verdict'] == 'UNIT_CHANGE'} | {a for a, r in flags2.items() if r['verdict'] == 'UNIT_CHANGE'})
rowsU = []
for aid in review:
    G, ch, a, b = ARR[aid]; s = FA[G].get(ch, a, b).upper(); rec = {}
    for v in FOLD:
        T = tiles(v, G, aid); C = cons(v, G, aid); bp = collections.Counter()
        for x, y, i, c in T:
            if i >= 80: bp[c] += y - x
        dom = bp.most_common(1)[0][0] if bp else ''
        ids = [i for x, y, i, c in T if c == dom]
        rec[v] = (dom, len(C.get(dom, '')), int(mask([(x, y) for x, y, i, c in T if i >= 80], a, b).sum()), len([1 for i in ids if i >= 80]), float(np.median(ids)) if ids else float('nan'), len(runs(v, G, ch, a, b)))
    Lold, Lnew = rec['v4.9'][1], rec['freeze2'][1]
    lo, ln = lag(s, Lold), lag(s, Lnew)
    verdict = ('PASS (new unit better supported)' if ln >= lo - 0.02 and rec['freeze2'][2] >= rec['v4.9'][2] else
               'PARTIAL (more coverage, weaker periodicity)' if rec['freeze2'][2] > rec['v4.9'][2] else 'FAIL')
    rowsU.append((G, aid, flags[aid]['verdict'] if aid in flags else '', flags2[aid]['verdict'] if aid in flags2 else '',
                  f"{rec['v4.8'][0]} {rec['v4.8'][1]} bp", f"{rec['v4.9'][0]} {Lold} bp", f"{rec['freeze2'][0]} {Lnew} bp",
                  round(lo, 3), round(ln, 3), rec['freeze2'][3], round(rec['freeze2'][4], 1),
                  ' / '.join(str(rec[v][2]) for v in FOLD), ' / '.join(str(rec[v][5]) for v in FOLD), verdict))
io.write_table(f'{LM}/G2_CLOSURE_UNITS_2026-11-22.tsv', rowsU, TAB.join(['genome', 'array_id', 'freeze1_verdict', 'freeze2_verdict', 'dominant_v48', 'dominant_v49', 'dominant_freeze2',
              'lag_identity_at_v49_unit', 'lag_identity_at_freeze2_unit', 'freeze2_dominant_copies_ge80', 'freeze2_dominant_median_identity', 'confident_bp_v48_v49_f2', 'runs_v48_v49_f2', 'verdict']))
for r in rowsU: print(' | '.join(map(str, r)))
rowsR = []
for aid, (G, ch, a, b) in ARR.items():
    r9, rf = runs('v4.9', G, ch, a, b), runs('freeze2', G, ch, a, b)
    if len(rf) >= len(r9): continue
    T = tiles('freeze2', G, aid); conf = mask([(x, y) for x, y, i, c in T if i >= 80], a, b); det = mask(DET[(G, ch)], a, b); rm = mask(rf, a, b)
    uns = int((rm & ~conf & ~det).sum())
    rowsR.append((G, aid, len(r9), len(rf), int(rm.sum()), int((rm & ~conf).sum()), uns, round(uns / max(1, rm.sum()), 4), 'PASS' if uns <= 0.02 * max(1, rm.sum()) else 'CHECK'))
io.write_table(f'{LM}/G2_CLOSURE_RUNS_2026-11-22.tsv', rowsR, TAB.join(['genome', 'array_id', 'runs_v49', 'runs_freeze2', 'run_bp_freeze2', 'bridged_bp', 'unsupported_bp', 'unsupported_share', 'verdict']))
print(); [print(' | '.join(map(str, r))) for r in rowsR]
