"""abl_evidence_state.py (SatChain v5.0, 2026-11-25): evidence state of the architecture class of every locus. REPORT-ONLY: reads a
finished architecture folder (loci.tsv, axes_loci.tsv, level5_loci.tsv, features.tsv) and writes one table and one report into --out.
No class is reassigned and no table of the architecture folder is changed. Spec: docs/SPEC_ambiguity_ablation_v5.0.md, part B.

WHY. The classes P (composite, regular units) and C (continuous) are defined by a positive property (a recurring unit; runs covering
the span). I (interrupted) and S (scattered) are defined by what the locus does NOT show (no regular unit; low run density), so
they can also hold loci that the detector did not organise. The table therefore carries, per locus:
  class, class margin (distance to the nearest rule boundary, array_architecture.py:47-48,525) and the runner-up class
  threshold-sweep stability (share of the 45 one-at-a-time threshold settings that keep the class)
  boundary stability: pieces of the locus when its runs are regrouped by single linkage at 5 / 10 / 20 / 50 kb (computed here from
     the run coordinates of features.tsv: the architecture tables hold no regrouping sweep)
  evidence state:
     supported            P: margin >= MARGIN_MIN, sweep stability >= SWEEP_MIN, and unit recurrence beyond its own null
                             (grammar z <= -Z_MIN, or core conservation - null >= CORE_DELTA, or unit-period z >= Z_MIN)
                          C, V, R, G: margin >= MARGIN_MIN, sweep stability >= SWEEP_MIN, no ambiguous axis
     descriptive_pending  I and S by default: descriptive category, pending recurrence and boundary analyses
                          (and P with a stable class but no recurrence beyond the null)
     unresolved           margin < MARGIN_MIN, or sweep stability < SWEEP_MIN, or an ambiguous axis, or no class
'Irregular' (I.irr) means unit lengths outside the tolerance, not a random arrangement; 'scattered' means a low run density, not
unrelated runs. Thresholds (proposals for the author): MARGIN_MIN 0.05 (= BORDER, array_architecture.py:67), SWEEP_MIN 0.90,
Z_MIN 2.0, CORE_DELTA 0.10, REGROUP_BP 20000 (the distance used by locus_table.py:14), REGROUP_SWEEP 5 / 10 / 20 / 50 kb.
usage: python -B -P -X utf8 abl_evidence_state.py --arch <architecture folder> --out <dir>"""
import os, sys, csv, argparse, collections, datetime
import numpy as np
csv.field_size_limit(1 << 30)
MARGIN_MIN = 0.05; SWEEP_MIN = 0.90; Z_MIN = 2.0; CORE_DELTA = 0.10; REGROUP_BP = 20000; REGROUP_SWEEP = (5000, 10000, 20000, 50000)
rd = lambda p: csv.DictReader(open(p, newline=''), delimiter='\t')


def fl(x):
    try: return float(x)
    except (TypeError, ValueError): return float('nan')


def pieces(runs, d):
    """number of pieces when runs (start, end) further than d bp apart are not grouped (single linkage); and the largest gap"""
    runs = sorted(runs); n = 1; end = runs[0][1]; big = 0
    for s, e in runs[1:]:
        g = s - end; big = max(big, g); n += g > d; end = max(end, e)
    return n, big


def state_of(cl, margin, sweep, amb_axes, rec):
    weak = []
    if cl in ('', '-'): return 'unresolved', 'no class: the locus meets no definition'
    if margin != margin or margin < MARGIN_MIN: weak.append(f'class margin {margin:.3f} < {MARGIN_MIN}')
    if sweep == sweep and sweep < SWEEP_MIN: weak.append(f'class kept in {sweep:.2f} of the threshold settings (< {SWEEP_MIN})')
    if amb_axes: weak.append(f'ambiguous on axis {amb_axes}')
    if weak: return 'unresolved', '; '.join(weak)
    if cl == 'P':
        return ('supported', 'regular unit; ' + rec[1]) if rec[0] else ('descriptive_pending', 'regular unit by the rule, but ' + rec[1])
    if cl in ('I', 'S'):
        what = 'uneven or mixed blocks (a measured property, not a random arrangement)' if cl == 'I' else 'low run density (runs are not shown to be unrelated)'
        return 'descriptive_pending', f'descriptive category, pending recurrence and boundary analyses: {what}'
    return 'supported', 'class defined by a measured share; margin and sweep stability above the limits'


def main():
    ap = argparse.ArgumentParser(description='evidence state of the architecture class per locus (report only)')
    ap.add_argument('--arch', required=True); ap.add_argument('--out', required=True); a = ap.parse_args(); A = a.arch; os.makedirs(a.out, exist_ok=True)
    L5 = {(r['genome'], r['locus_id']): r for r in rd(f'{A}/level5_loci.tsv')} if os.path.exists(f'{A}/level5_loci.tsv') else {}
    AX = {(r['genome'], r['locus_id']): r for r in rd(f'{A}/axes_loci.tsv')} if os.path.exists(f'{A}/axes_loci.tsv') else {}
    runs = collections.defaultdict(list)
    for r in rd(f'{A}/features.tsv'):
        if r['level'] == 'coarse' and r['kind'] in ('RUN_SAT', 'RUN_GENE'): runs[(r['genome'], r['locus_id'])].append((int(r['start0']), int(r['end'])))
    rows = []
    for r in rd(f'{A}/loci.tsv'):
        k = (r['genome'], r['locus_id']); cl = r['arch_class']; l5 = L5.get(k, {}); ax = AX.get(k, {}); margin = fl(r['margin']); sweep = fl(r['sweep_stability'])
        sw = [x.split(':') for x in r.get('sweep_classes', '').split(';') if ':' in x]; other = sorted(((int(n), c) for c, n in sw if c != cl), reverse=True)
        runner = f'{other[0][1]} (in {other[0][0]} of {sum(int(n) for _, n in sw)} threshold settings)' if other else 'none in the threshold sweep'
        gz = fl(l5.get('grammar_z')); cc = fl(l5.get('core_conservation')); cn = fl(l5.get('core_conservation_null')); pz = fl(l5.get('unit_period_z')); ev = []
        if gz == gz and gz <= -Z_MIN: ev.append(f'unit strings closer than the null (grammar z {gz:.1f})')
        if cc == cc and cn == cn and cc - cn >= CORE_DELTA: ev.append(f'core conservation {cc:.2f} vs null {cn:.2f}')
        if pz == pz and pz >= Z_MIN: ev.append(f'unit period z {pz:.1f}')
        rec = (bool(ev), '; '.join(ev) if ev else f'no unit recurrence beyond the null (grammar z {gz:.1f}, core conservation - null {cc - cn:.2f}, unit-period z {pz:.1f})'.replace('nan', 'NA'))
        st, why = state_of(cl, margin, sweep, ax.get('ambiguous_axes', ''), rec)
        rr = runs.get(k, []); pc = {d: pieces(rr, d) for d in REGROUP_SWEEP} if rr else {}; npc = pc[REGROUP_BP][0] if rr else 0; big = pc[REGROUP_BP][1] if rr else 0
        bst = 'no run in the feature table' if not rr else ('single run' if len(rr) == 1 else ('one piece' if npc == 1 else f'splits in {npc} pieces'))
        rows.append(collections.OrderedDict(genome=r['genome'], locus_id=r['locus_id'], chrom=r['chrom'], span_bp=r['span_bp'], arch_class=cl or '-', class_name=r['class_name'], class_subtype=l5.get('class_subtype', ''),
            class_on_axes=ax.get('new_class', ''), candidate_centromere_array=r['candidate_centromere_array'], dominant_family=r['dominant_family'], n_runs=r['n_runs'], run_share_of_span=r['rel_span'],
            class_margin=r['margin'], nearest_boundary=r['nearest_boundary'], runner_up_class=runner, sweep_stability=r['sweep_stability'], ambiguous_axes=ax.get('ambiguous_axes', ''), axes_without_a_class=ax.get('unclassified_axes', ''),
            axis_gaps='; '.join(f"{x}: {ax.get(x + '_gap', '')} (next: {ax.get(x + '_second', '')})" for x in 'ABC') if ax else '', unit_recurrence_evidence=rec[1] if cl in ('P', 'I', 'S') else 'not used for this class',
            largest_gap_between_runs_bp=big, pieces_at_regrouping=';'.join(f'{d // 1000} kb: {pc[d][0]}' for d in REGROUP_SWEEP) if rr else '', boundary_stability_at_20kb=bst,
            evidence_state=st, reason=why + ('' if cl not in ('I', 'S') or npc <= 1 else f'; the locus {bst} at {REGROUP_BP // 1000} kb regrouping (largest gap {big / 1000:.1f} kb)')))
    tsv = f'{a.out}/abl_evidence_state.tsv'
    with open(tsv, 'w', newline='') as fh:
        w = csv.DictWriter(fh, list(rows[0]), delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(rows)
    with open(f'{a.out}/REPORT_abl_evidence_state_{datetime.date.today()}.txt', 'w', newline='\n') as fh:
        def say(s): print(s); fh.write(s + '\n')
        say(f'abl_evidence_state.py {datetime.date.today()}  architecture {A}  (report only; no class reassigned)')
        say(f'thresholds (proposals): MARGIN_MIN={MARGIN_MIN}, SWEEP_MIN={SWEEP_MIN}, Z_MIN={Z_MIN}, CORE_DELTA={CORE_DELTA}, REGROUP_BP={REGROUP_BP}')
        q = lambda v: 'NA' if not len(v) else f'median {np.median(v):.2f} (IQR {np.percentile(v, 25):.2f}-{np.percentile(v, 75):.2f}, min {np.min(v):.3f})'
        for G in sorted({r['genome'] for r in rows}):
            say(f'== {G}: {sum(1 for r in rows if r["genome"] == G)} loci')
            for cl in 'PCVISRG-':
                x = [r for r in rows if r['genome'] == G and r['arch_class'] == cl]
                if not x: continue
                c = collections.Counter(r['evidence_state'] for r in x); m = np.array([fl(r['class_margin']) for r in x]); m = m[~np.isnan(m)]
                sp = sum(1 for r in x if r['boundary_stability_at_20kb'].startswith('splits'))
                say(f"  {cl}: {len(x)} loci; supported {c['supported']}, descriptive_pending {c['descriptive_pending']}, unresolved {c['unresolved']}; class margin {q(m)}; "
                    f"margin < {MARGIN_MIN}: {int((m < MARGIN_MIN).sum())}; split at {REGROUP_BP // 1000} kb regrouping: {sp}")
        sub = collections.Counter((r['genome'], r['class_subtype'], r['evidence_state']) for r in rows if r['arch_class'] in ('I', 'S'))
        say('I and S by subtype: ' + '; '.join(f'{g} {s or "S"} {e}: {n}' for (g, s, e), n in sorted(sub.items())))
        say(f'table {tsv}')


if __name__ == '__main__':
    main()
