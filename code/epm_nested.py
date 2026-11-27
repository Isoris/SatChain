"""epm_nested.py (2026-11-23) - Task 2 (nested periodicity per E family) + Task 3 (E71 / E90 spacing definition).
Needs RESULTS/_stage1.pkl.gz from epm_build.py. usage: python -I epm_nested.py

Task 2, per E family (reference = compounds_v4 <G>_elements.tsv reference_sequence; copies = <G>_element_copies.tsv
sequence_motif_reading, up to 300 per family):
  lag identity at lag p = share of positions i < L-p with s[i] == s[i+p]; tested p = 1..12 with L >= 2p.
  periodic variant of host / minisatellite unit   : a period 3-12 with lag identity >= 0.8 over the whole E and above the lag-1/2
                                                    identity (+0.02), OR the E is the host motif read with one phase change
                                                    (indel-like frame shift) and <= 1 substitution (host motif = block motif of
                                                    compounds_v4 and the modal measured host motif). Checked in this order.
  host motif tract (period 1-2)                   : otherwise, lag-1 or lag-2 identity >= 0.8 (the E is the host microsatellite
                                                    itself with a few substitutions).
  E family (non-periodic insert)                  : neither.
  The verdict is given for the reference and as the share of copies per class; family verdict = reference verdict, and
  copy_share_periodic_or_tract reports how many copies agree.
Task 3: start-to-start (E_to_E_spacing_bp) vs end-to-start (intervening_tract_bp) for Mac_AC_E71 and Mac_AC_E90, all consecutive pairs
  and pairs <= 100 bp apart, per SAT run.
"""
import os, sys, pickle, gzip, collections
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from epm_common import *

PER_MIN = 0.8


def lagid(s, p):
    L = len(s)
    if L < 2 * p: return float('nan')
    return sum(1 for i in range(L - p) if s[i] == s[i + p]) / (L - p)


def best_phase_mm(s, mo):
    best = len(s)
    for x in (mo, rc(mo)):
        p = len(x)
        for k in range(p):
            per = ((x[k:] + x[:k]) * (len(s) // p + 2))[:len(s)]
            best = min(best, sum(1 for u, v in zip(s, per) if u != v))
    return best


def phase_variant(s, mo):
    """one phase change: s[:j] and s[j:] each read in their own best phase of the motif; returns (total mismatches, needs_shift)"""
    if not mo or len(mo) > 12: return 99, False
    whole = best_phase_mm(s, mo); best = whole
    for j in range(3, len(s) - 2):
        best = min(best, best_phase_mm(s[:j], mo) + best_phase_mm(s[j:], mo))
    return best, best < whole


def classify(s, motifs):
    s = s.upper().replace('-', '')
    ids = {p: lagid(s, p) for p in range(1, 13)}
    p12 = max((ids[p] for p in (1, 2) if ids[p] == ids[p]), default=0)
    best3 = max(((ids[p], p) for p in range(3, 13) if ids[p] == ids[p]), default=(float('nan'), None))
    pv = min((phase_variant(s, m) for m in motifs if m), default=(99, False))
    if best3[1] and best3[0] >= PER_MIN and best3[0] > p12 + 0.02:
        v = 'periodic variant of host / minisatellite unit'; det = f'period {best3[1]} lag identity {best3[0]:.2f} (lag-1/2 {p12:.2f})'
    elif pv[1] and pv[0] <= 1: v = 'periodic variant of host / minisatellite unit'; det = f'phase variant of host motif ({pv[0]} substitution(s), one phase change)'
    elif p12 >= PER_MIN: v = 'host motif tract (period 1-2)'; det = f'lag-{1 if ids[1] >= ids[2] else 2} identity {p12:.2f}'
    else: v = 'E family (non-periodic insert)'; det = f'best period {best3[1]} lag identity {best3[0]:.2f}; host-motif phase reading {pv[0]} mismatches' if best3[1] else 'too short for period test'
    return v, det, ids, best3


def main():
    with gzip.open(f'{RES}/_stage1.pkl.gz', 'rb') as fh: rows = pickle.load(fh)
    hostm = collections.defaultdict(collections.Counter); ncp = collections.Counter(); cls = collections.defaultdict(collections.Counter)
    for r in rows:
        hostm[r['E_family']][r['host_primitive_motif']] += 1; ncp[r['E_family']] += 1; cls[r['E_family']][r['host_repeat_class']] += 1
    out = []
    for G in GENOMES:
        els = {r['element']: r for r in read_tsv(f'{C4}/{G}_elements.tsv')}
        cps = collections.defaultdict(list)
        for r in read_tsv(f'{C4}/{G}_element_copies.tsv'):
            if len(cps[r['element']]) < 300: cps[r['element']].append(r['sequence_motif_reading'])
        for fam in sorted(f for f in ncp if f.startswith(G)):
            e = els.get(fam)
            if not e: continue
            ref = e['reference_sequence']; hm = hostm[fam].most_common(1)[0][0]
            motifs = [e['motif']] + ([hm] if hm and hm != 'none' and len(hm) <= 12 and not hm.endswith('unit') else [])
            v, det, ids, b3 = classify(ref, motifs)
            cc = collections.Counter(classify(s, motifs)[0] for s in cps.get(fam, []) if s)
            nc = sum(cc.values())
            out.append(dict(species=G, E_family=fam, block_motif=e['motif'], modal_measured_host_motif=hm, reference=ref, reference_bp=len(ref),
                            copies_in_table=ncp[fam], copies_tested=nc, host_class_modal=cls[fam].most_common(1)[0][0],
                            lag_id_p1=round(ids[1], 2), lag_id_p2=round(ids[2], 2), best_period_3_12=b3[1] or '',
                            best_period_lag_id=round(b3[0], 2) if b3[1] else '', nested_periodicity_verdict=v, verdict_detail=det,
                            copy_share_periodic_variant=round(cc['periodic variant of host / minisatellite unit'] / nc, 3) if nc else '',
                            copy_share_host_tract=round(cc['host motif tract (period 1-2)'] / nc, 3) if nc else '',
                            copy_share_nonperiodic=round(cc['E family (non-periodic insert)'] / nc, 3) if nc else '',
                            E_model_status=next((r['E_model_status'] for r in rows if r['E_family'] == fam), '')))
    write_tsv(f'{RES}/E_NESTED_PERIODICITY_2026-11-23.tsv', out, comments=[
        f'E_NESTED_PERIODICITY_2026-11-23 ({STAMP}). One row per E family. Gar = C. gariepinus, Mac = C. macrocephalus.',
        'lag identity at p = share of positions i < L-p with s[i] == s[i+p] (tested when L >= 2p). Verdicts: host motif tract (period 1-2): lag-1/2 '
        'identity >= 0.8; periodic variant of host / minisatellite unit: a period 3-12 with lag identity >= 0.8, or host motif read with one phase '
        'change and <= 1 substitution; E family (non-periodic insert): neither. Family verdict = reference; copy_share_* = share of up to 300 copies.'])
    vc = collections.Counter((r['species'], r['nested_periodicity_verdict']) for r in out)
    for k in sorted(vc): print(k, vc[k])
    for f in ('Mac_AG_E2', 'Mac_AC_E6', 'Mac_AC_E12', 'Mac_AC_E71', 'Mac_AC_E90', 'Mac_AC_E5', 'Mac_AC_E28', 'Gar_AC_E28', 'Gar_AC_E33'):
        r = next((x for x in out if x['E_family'] == f), None)
        if r: print(f, r['reference'], '|', r['nested_periodicity_verdict'], '|', r['verdict_detail'], '| copies', r['copy_share_periodic_variant'], r['copy_share_host_tract'], r['copy_share_nonperiodic'])
    # Task 3
    sp = []
    for fam in ('Mac_AC_E71', 'Mac_AC_E90'):
        fr = [r for r in rows if r['E_family'] == fam]
        byrun = collections.defaultdict(list)
        for r in fr: byrun[(r['SAT_run'], r['SAT_array'], r['LG'], r['direct_run_overlap'])].append(r)
        for (run, arr, lg, d), g in sorted(byrun.items(), key=lambda kv: -len(kv[1])):
            ss = [int(r['E_to_E_spacing_bp']) for r in g if r['E_to_E_spacing_bp'] != '']
            tt = [int(r['intervening_tract_bp']) for r in g if r['intervening_tract_bp'] != '']
            ln = [int(r['E_end']) - int(r['E_start']) for r in g]
            near = [(a, b) for a, b in zip(ss, tt) if a <= 100]
            sp.append(dict(E_family=fam, SAT_run=run, SAT_array=arr, LG=lg, direct_run_overlap=d, copies=len(g), copy_length_median=float(np.median(ln)),
                           pairs=len(ss), start_to_start_median=float(np.median(ss)) if ss else '', end_to_start_median=float(np.median(tt)) if tt else '',
                           pairs_le100=len(near), start_to_start_median_le100=float(np.median([a for a, _ in near])) if near else '',
                           end_to_start_median_le100=float(np.median([b for _, b in near])) if near else '',
                           start_to_start_values=','.join(map(str, ss[:80])), end_to_start_values=','.join(map(str, tt[:80]))))
    write_tsv(f'{RES}/E71_E90_SPACING_DEFINITION_2026-11-23.tsv', sp, comments=[
        f'E71_E90_SPACING_DEFINITION_2026-11-23 ({STAMP}). Consecutive copies of the same E family in the same SAT run (sorted by start).',
        'start_to_start = E_to_E_spacing_bp (start - previous start); end_to_start = intervening_tract_bp (start - previous end). '
        'The HMM lane (ehmm_architecture.py periodic()) computed spacing as max(0, start - previous end) = end-to-start.'])
    for r in sp[:6]: print({k: r[k] for k in ('E_family', 'SAT_run', 'SAT_array', 'copies', 'copy_length_median', 'start_to_start_median', 'end_to_start_median', 'pairs_le100', 'start_to_start_median_le100', 'end_to_start_median_le100')})


if __name__ == '__main__':
    main()
