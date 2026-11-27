#!/usr/bin/env python3
"""gates_hor.py (SatChain v5.0, 2026-11-26): GATE ghor for the HOR stage (hor_detect_v50.py). Same convention as gates_v50.py (its Gate
class is imported): PASS|FAIL|INFO <item> <text>, <logdir>/gate_ghor.txt + .json, exit 1 when an item FAILs.

What the gate guarantees (evidence_status.py):
  ghor_controls_present     hor_controls.tsv, hor_power.tsv, hor_method.json are stored next to the calls, with POS- and NEG- arrays
  ghor_validation_<tier>    method_validation per unit tier is RECOMPUTED from hor_controls.tsv and equals hor_method.json
  ghor_neg_<type>_<tier>    in a VALIDATED tier no single NEG- type (mono, shuffled, gradient, two-domain, blocks) is called above MAX_FALSE
  ghor_rows_<G>             every catalogue run has exactly one row and one status of the vocabulary; the five evidence columns exist
  ghor_validated_only_<G>   a row is SUPPORTED or NOT_DETECTED_WITH_VALIDATED_POWER only where its unit tier is VALIDATED: with failed
                            or missing controls every call is at most SUPPORTED_PROVISIONAL
  ghor_no_absence_without_power_<G>   a NOT_DETECTED row carries a cell power >= MIN_POWER that is found again in hor_power.tsv, an
                            absence scope (orders, divergence) and no order above the run's cap; every other row without a call
                            is UNRESOLVED or NOT_TESTED with a reason
  ghor_supported_complete_<G>   a SUPPORTED row has an order within the tested range, a unit length from genomic distance (never
                            order x nominal unit) and no disagreement with the k-mer spectrum
  ghor_promotion_<G>        hor_promoted_<G>.tsv holds exactly the SUPPORTED rows (the promotion rule)
Orientation reading (hor_strand_v50.py, 2026-11-27; checked when hor_strand_<G>.tsv is in the folder, INFO when it is not):
  ghor_strand_power_recomputed   hor_strand_power.tsv / hor_strand_cut_power.tsv equal the tables recomputed from hor_strand_controls.tsv
  ghor_strand_validation_<tier>  method_validation of hor_orientation_v50 and of strand_two_domain_v50 per unit tier RECOMPUTED = stored
  ghor_strand_neg_<type>_<tier>  in a VALIDATED tier no NEG- type (single inversion, random orientation, blocks, palindromic) is called periodic above MAX_FALSE
  ghor_strand_rows_<G>      every catalogue run has exactly one row, one strand_pattern_class and one status
  ghor_strand_validated_only_<G>   SUPPORTED / NOT_DETECTED orientation rows only in a VALIDATED tier; absence only with a power cell and scope;
                            runs with a unit < 20 bp are NOT_TESTED / uncertain
  ghor_strand_classes_consistent_<G>   a periodic row has order, unit bp and a pattern with both strands; a two_domains row has its breakpoint
                            and spans, passed the cut test, carries the breakpoint status of its tier's cut controls and is never an orientation
                            call; no orientation call outside the periodic class, no breakpoint outside two_domains
  ghor_strand_promotion_<G> hor_strand_promoted_<G>.tsv holds exactly the SUPPORTED orientation rows
  ghor_strand_breakpoints_<G>   hor_strand_breakpoints_<G>.tsv holds exactly the two_domains rows
Array-level orientation reading (hor_strand_v50.py section 6, added 2026-11-27; checked when hor_strand_arrays_<G>.tsv is in the folder):
  ghor_strand_array_validation   method_validation of strand_array_v50 per test (unit, insertion, block) and its power table RECOMPUTED = stored
  ghor_strand_array_neg_<test>_<type>   in a VALIDATED test no NEG- array type of that test is called above MAX_FALSE
  ghor_strand_arrays_rows_<G>   segment names unique, every catalogue run in exactly one segment, every catalogue array_id present
  ghor_strand_arrays_status_<G> per test: SUPPORTED only with a VALIDATED test and p <= A_P_CALL, a passed test is never written as
                            absence, NOT_DETECTED only with a VALIDATED test; periodic_orientation_unit exactly where the unit test passed
  ghor_strand_array_units_<G>   hor_strand_array_units_<G>.tsv holds the units of the periodic segments, as many as each segment reports
A method that FAILED its validation does not fail the gate by itself: the gate fails when a result claims more than its controls allow.
usage: gates_hor.py ghor --tree <run root> [--hor <dir of the HOR tables; default <tree>/run/hor>] [--catalogues <dir with 59_catalogue_<G>.tsv;
       default <tree>/run/cat59>] [--genome G ...]"""
import sys, os, argparse, collections, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gates_v50 import Gate, rd
import evidence_status as ES
import hor_detect_v50 as H


def ghor(a):
    D = a.hor or os.path.join(a.tree, 'run', 'hor'); CD = a.catalogues or os.path.join(a.tree, 'run', 'cat59'); g = Gate(a.tree, 'ghor')
    need = [os.path.join(D, f) for f in ('hor_controls.tsv', 'hor_power.tsv', 'hor_method.json')]
    have = all(os.path.exists(p) for p in need); VAL, power = {}, {}
    if have:
        C = rd(need[0]); meth = json.load(open(need[2])); P, SUM, M, m2 = H.power_tables(C)
        npos = sum(r['type'].startswith('POS-') for r in C); nneg = sum(r['type'].startswith('NEG-') for r in C)
        g.check(npos > 0 and nneg > 0, 'ghor_controls_present', f'POS- arrays {npos}, NEG- arrays {nneg} in {need[0]}')
        VAL = meth.get('method_validation', {})
        power = {(r['unit_tier'], r['noise_tier'], float(r['between_div']), int(r['copies']), int(r['order'])): float(r['power']) for r in rd(need[1])}
        stored = {(p['unit_tier'], p['noise_tier'], float(p['between_div']), int(p['copies']), int(p['order'])): float(p['power']) for p in P}
        g.check(stored == power, 'ghor_power_recomputed', f'hor_power.tsv equals the power recomputed from hor_controls.tsv ({len(power)} cells)')
        for ut in sorted(set(VAL) | set(m2['method_validation'])):
            s = {x['set']: x for x in SUM if x['unit_tier'] == ut}; pos = s.get('POS-planted reference cells', {}); neg = s.get('NEG- all types', {})
            g.check(VAL.get(ut) == m2['method_validation'].get(ut) and VAL.get(ut) in ES.METHOD_VALIDATION, f'ghor_validation_{ut}',
                    f"unit tier {ut}: {VAL.get(ut)} (recomputed {m2['method_validation'].get(ut)}); POS- reference cells recovered {pos.get('called_or_recovered')} / {pos.get('n')} "
                    f"(limit >= {ES.MIN_POWER}); NEG- called {neg.get('called_or_recovered')} / {neg.get('n')} (limit <= {ES.MAX_FALSE})")
            for t in H.NEG_TYPES:
                x = s.get(t)
                if not x: g.say('FAIL' if VAL.get(ut) == 'VALIDATED' else 'INFO', f'ghor_neg_{t}_{ut}', 'no array of this NEG- type'); continue
                txt = f"unit tier {ut}: {t} called {x['called_or_recovered']} / {x['n']} (limit <= {ES.MAX_FALSE})"
                if VAL.get(ut) == 'VALIDATED': g.check(float(x['rate']) <= ES.MAX_FALSE, f'ghor_neg_{t}_{ut}', txt)
                else: g.say('INFO', f'ghor_neg_{t}_{ut}', txt + f'; tier is {VAL.get(ut)}')
        g.data.update(method_validation=VAL, controls=len(C))
    else:
        g.say('INFO', 'ghor_controls_present', f'controls missing in {D}: method_validation = PROVISIONAL, no row may be SUPPORTED or NOT_DETECTED')
    counts = {}
    for G in a.genome:
        pc, ph, pp = os.path.join(CD, f'59_catalogue_{G}.tsv'), os.path.join(D, f'hor_calls_{G}.tsv'), os.path.join(D, f'hor_promoted_{G}.tsv')
        if not (os.path.exists(pc) and os.path.exists(ph)):
            g.check(False, f'ghor_rows_{G}', f'missing {pc if not os.path.exists(pc) else ph}'); continue
        cat = [r['run_id'] for r in rd(pc)]; R = rd(ph); ids = collections.Counter(r['run_id'] for r in R)
        cols = all(c in R[0] for c in ES.COLUMNS) if R else False
        bad = [r['run_id'] for r in R if r['evidence_status'] not in ES.STATUS or not r['status_reason'] or r['method'] != H.METHOD or r['observed'] not in ('yes', 'no')]
        g.check(cols and set(cat) == set(ids) and len(cat) == len(R) and max(ids.values(), default=0) == 1 and not bad, f'ghor_rows_{G}',
                f'catalogue runs {len(cat)}, rows {len(R)}, run ids with more than one row {sum(v > 1 for v in ids.values())}, catalogue runs without a row {len(set(cat) - set(ids))}, '
                f'rows with an unknown status / empty reason / other method {len(bad)} {bad[:3]}')
        S = collections.Counter(r['evidence_status'] for r in R); counts[G] = dict(S)
        g.say('INFO', f'ghor_status_{G}', ' '.join(f'{k}={S.get(k, 0)}' for k in ES.STATUS))
        strong = [r for r in R if r['evidence_status'] in ('SUPPORTED', 'NOT_DETECTED_WITH_VALIDATED_POWER')]
        over = [r['run_id'] for r in strong if r['method_validation'] != 'VALIDATED' or VAL.get(H.unit_tier(int(float(r['median_copy_bp'] or 0)))) != 'VALIDATED']
        g.check(not over, f'ghor_validated_only_{G}', f'SUPPORTED / NOT_DETECTED rows {len(strong)}; of these in a unit tier that is not VALIDATED: {len(over)} {over[:3]}')
        nd = [r for r in R if r['evidence_status'] == 'NOT_DETECTED_WITH_VALIDATED_POWER']; badnd = []
        for r in nd:
            try:
                cell, cp, scope = H.absence_cell(power, H.unit_tier(int(r['median_copy_bp'])), 1 - float(r['id_lag1']), int(r['copies_usable']), int(r['max_order_testable']))
                ok = cp is not None and cp >= ES.MIN_POWER and float(r['cell_power']) >= ES.MIN_POWER and abs(cp - float(r['cell_power'])) < 1e-3 and r['absence_scope'] == scope and scope and not r['hor_order']
            except (ValueError, KeyError): ok = False
            if not ok: badnd.append(r['run_id'])
        nocall = [r['run_id'] for r in R if not r['hor_order'] and r['evidence_status'] not in ('NOT_DETECTED_WITH_VALIDATED_POWER', 'UNRESOLVED', 'NOT_TESTED')]
        nt = [r['run_id'] for r in R if r['evidence_status'] == 'NOT_TESTED' and not r['status_reason'].startswith('not tested: ')]
        g.check(not badnd and not nocall and not nt, f'ghor_no_absence_without_power_{G}',
                f'NOT_DETECTED rows {len(nd)}, without a matching power cell >= {ES.MIN_POWER} or scope: {len(badnd)} {badnd[:3]}; rows without a call and with another status: {len(nocall)}; NOT_TESTED without reason: {len(nt)}')
        sup = [r for r in R if r['evidence_status'] == 'SUPPORTED']; badsup = []
        for r in sup:
            try: ok = int(r['hor_order']) >= 2 and int(r['unit_bp_genomic_median']) > 0 and int(r['unit_bp_genomic_n']) > 0 and r['unit_bp_agree'] != 'no' and (r['call_scope'] != 'run' or int(r['hor_order']) <= int(r['max_order_testable']))
            except ValueError: ok = False
            if not ok: badsup.append(r['run_id'])
        g.check(not badsup, f'ghor_supported_complete_{G}', f'SUPPORTED rows {len(sup)} (gene arrays among them {sum(r["is_gene_array"] == "yes" for r in sup)}), incomplete {len(badsup)} {badsup[:3]}')
        prom = [r['run_id'] for r in rd(pp)] if os.path.exists(pp) else None
        g.check(prom is not None and sorted(prom) == sorted(r['run_id'] for r in sup), f'ghor_promotion_{G}',
                f'hor_promoted_{G}.tsv rows {len(prom) if prom is not None else "file missing"}, SUPPORTED rows {len(sup)}: only SUPPORTED rows may be promoted')
    g.data['status_counts'] = counts
    strand_checks(g, a, D, CD)
    g.done()


def strand_checks(g, a, D, CD):
    """the orientation reading (hor_strand_v50.py), checked when its tables are in the folder; absent = INFO (the reading is a second table set)"""
    import hor_strand_v50 as HS
    files = [os.path.join(D, f'hor_strand_{G}.tsv') for G in a.genome]
    if not any(os.path.exists(p) for p in files):
        g.say('INFO', 'ghor_strand', f'no hor_strand_<G>.tsv in {D}: the orientation reading was not run; nothing of it can be promoted'); return
    need = [os.path.join(D, f) for f in ('hor_strand_controls.tsv', 'hor_strand_power.tsv', 'hor_strand_method.json', 'hor_strand_cut_power.tsv')]; VAL, CVAL, power = {}, {}, {}
    if all(os.path.exists(p) for p in need):
        C = rd(need[0]); P, PC, SUM, m2 = HS.o_power(C); mj = json.load(open(need[2])); VAL, CVAL = mj.get('method_validation', {}), mj.get('method_validation_cut', {})
        power = {(r['unit_tier'], int(r['copies']), int(r['order']), float(r['error'])): float(r['power']) for r in rd(need[1])}
        cpower = {(r['unit_tier'], r['type'], int(r['copies'])): float(r['power']) for r in rd(need[3])}
        same = (power == {(p['unit_tier'], p['copies'], p['order'], p['error']): p['power'] for p in P} and cpower == {(p['unit_tier'], p['type'], p['copies']): p['power'] for p in PC})
        g.check(same, 'ghor_strand_power_recomputed', f'hor_strand_power.tsv ({len(power)} cells) and hor_strand_cut_power.tsv ({len(cpower)} cells) equal the tables recomputed from hor_strand_controls.tsv')
        for ut in sorted(set(VAL) | set(m2['method_validation'])):
            s = {(x['method'], x['set']): x for x in SUM if x['unit_tier'] == ut}
            pos, neg = s.get((HS.METHOD, 'POS-orientation-unit reference cells'), {}), s.get((HS.METHOD, 'NEG- all types (called periodic)'), {})
            cpos = [x for k, x in s.items() if k[0] == HS.METHOD_CUT and x['limit'].startswith('>=')]; cneg = [x for k, x in s.items() if k[0] == HS.METHOD_CUT and x['limit'].startswith('<=')]
            ok = (VAL.get(ut) == m2['method_validation'].get(ut) and VAL.get(ut) in ES.METHOD_VALIDATION and CVAL.get(ut) == m2['method_validation_cut'].get(ut) and CVAL.get(ut) in ES.METHOD_VALIDATION)
            g.check(ok, f'ghor_strand_validation_{ut}',
                    f"unit tier {ut}: {HS.METHOD} {VAL.get(ut)} (recomputed {m2['method_validation'].get(ut)}; POS- reference cells recovered {pos.get('called_or_recovered')} / {pos.get('n')}, "
                    f"NEG- called periodic {neg.get('called_or_recovered')} / {neg.get('n')}); {HS.METHOD_CUT} {CVAL.get(ut)} (recomputed {m2['method_validation_cut'].get(ut)}; "
                    f"cut recovered {cpos[0]['called_or_recovered'] if cpos else '-'} / {cpos[0]['n'] if cpos else '-'}, negatives called two_domains {cneg[0]['called_or_recovered'] if cneg else '-'} / {cneg[0]['n'] if cneg else '-'})")
            for t in HS.O_NEG:
                x = s.get((HS.METHOD, t))
                if not x: g.say('FAIL' if VAL.get(ut) == 'VALIDATED' else 'INFO', f'ghor_strand_neg_{t}_{ut}', 'no array of this NEG- type'); continue
                txt = f"unit tier {ut}: {t} called periodic {x['called_or_recovered']} / {x['n']} (limit <= {ES.MAX_FALSE}); classes {x['classes']}"
                if VAL.get(ut) == 'VALIDATED': g.check(float(x['rate']) <= ES.MAX_FALSE, f'ghor_strand_neg_{t}_{ut}', txt)
                else: g.say('INFO', f'ghor_strand_neg_{t}_{ut}', txt)
            x = s.get((HS.METHOD, 'POS-seqHOR-inverted-half'))
            if x: g.say('INFO', f'ghor_strand_inverted_half_{ut}', f"unit tier {ut}: sequence HOR with an inverted half: same sequence order on the whole array and both spans in {x['called_or_recovered']} / {x['n']}; classes {x['classes']}")
    else:
        g.say('INFO', 'ghor_strand_validation', f'orientation controls missing in {D}: method_validation = PROVISIONAL, no orientation row may be SUPPORTED or NOT_DETECTED, no breakpoint SUPPORTED')
    g.data.update(orientation_method_validation=VAL, cut_method_validation=CVAL); cls_counts = {}
    for G in a.genome:
        pc, ph, pp = os.path.join(CD, f'59_catalogue_{G}.tsv'), os.path.join(D, f'hor_strand_{G}.tsv'), os.path.join(D, f'hor_strand_promoted_{G}.tsv')
        if not (os.path.exists(pc) and os.path.exists(ph)):
            g.check(False, f'ghor_strand_rows_{G}', f'missing {pc if not os.path.exists(pc) else ph}'); continue
        cat = [r['run_id'] for r in rd(pc)]; R = rd(ph); ids = collections.Counter(r['run_id'] for r in R)
        bad = [r['run_id'] for r in R if r['strand_pattern_class'] not in HS.CLASSES or r['evidence_status'] not in ES.STATUS or not r['status_reason'] or r['method'] != HS.METHOD]
        g.check(bool(R) and all(c in R[0] for c in ES.COLUMNS) and set(cat) == set(ids) and len(cat) == len(R) and not bad, f'ghor_strand_rows_{G}',
                f'catalogue runs {len(cat)}, rows {len(R)} (exactly one strand class and one status per run), rows with an unknown class / status / empty reason {len(bad)} {bad[:3]}')
        K = collections.Counter(r['strand_pattern_class'] for r in R); cls_counts[G] = dict(K)
        g.say('INFO', f'ghor_strand_classes_{G}', ' '.join(f'{k}={K.get(k, 0)}' for k in HS.CLASSES) + f" | mixed_strand before {sum(r['mixed_strand_before'] == 'yes' for r in R)}, on confident orientations {sum(r['mixed_strand_confident'] == 'yes' for r in R)}")
        strong = [r for r in R if r['evidence_status'] in ('SUPPORTED', 'NOT_DETECTED_WITH_VALIDATED_POWER')]
        over = [r['run_id'] for r in strong if VAL.get(r['unit_tier']) != 'VALIDATED' or r['method_validation'] != 'VALIDATED']
        nd = []
        for r in strong:
            if r['evidence_status'] == 'SUPPORTED': continue
            m = int(r['orient_confident']); cap = max(HS.O_ORDERS) if r['strand_pattern_class'] == 'single_strand' else int(r['orientation_max_order_testable'] or m // 2)
            cell, cp, scope = HS.o_absence_cell(power, r['unit_tier'], m, cap)
            if not (cp is not None and cp >= ES.MIN_POWER and scope and r['absence_scope'] == scope and r['cell_power'] and abs(float(r['cell_power']) - cp) < 1e-3 and not r['orientation_order']): nd.append(r['run_id'])
        short = [r['run_id'] for r in R if r['unit_bp_catalogue'] and float(r['unit_bp_catalogue']) < HS.MIN_UNIT_BP and (r['evidence_status'] != 'NOT_TESTED' or r['strand_pattern_class'] != 'uncertain')]
        g.check(not over and not nd and not short, f'ghor_strand_validated_only_{G}', f'SUPPORTED / NOT_DETECTED orientation rows {len(strong)}; in a unit tier whose method is not VALIDATED {len(over)}; '
                f'absence without a power cell >= {ES.MIN_POWER} or scope {len(nd)} {nd[:3]}; runs with a unit < {HS.MIN_UNIT_BP} bp given a class or a test {len(short)}')
        per = [r for r in R if r['strand_pattern_class'] == 'periodic_orientation']; two = [r for r in R if r['strand_pattern_class'] == 'two_domains']
        badp = [r['run_id'] for r in per if not (r['orientation_order'] and int(r['orientation_order']) >= 2 and r['orientation_unit_bp'] and '+' in r['orientation_pattern'] and '-' in r['orientation_pattern'])]
        badt = [r['run_id'] for r in two if r['orientation_order'] or r['evidence_status'] in ('SUPPORTED', 'SUPPORTED_PROVISIONAL') or not (r['breakpoint_left_end'] and r['breakpoint_right_start'] and r['domain_left'] and r['domain_right'])
                or r['breakpoint_method'] != HS.METHOD_CUT or r['breakpoint_status'] != ES.status(True, True, CVAL.get(r['unit_tier'], 'PROVISIONAL')) or r['breakpoint_method_validation'] != CVAL.get(r['unit_tier'], 'PROVISIONAL')
                or float(r['cut_p']) > HS.CUT_P_CALL or min(float(r['cut_purity_left']), float(r['cut_purity_right'])) < HS.DOMAIN_SIDE_PURITY]
        calls_elsewhere = [r['run_id'] for r in R if r['strand_pattern_class'] != 'periodic_orientation' and (r['orientation_order'] or r['evidence_status'] in ('SUPPORTED', 'SUPPORTED_PROVISIONAL'))]
        bp_elsewhere = [r['run_id'] for r in R if r['strand_pattern_class'] != 'two_domains' and (r['breakpoint_status'] or r['breakpoint_left_end'])]
        g.check(not badp and not badt and not calls_elsewhere and not bp_elsewhere, f'ghor_strand_classes_consistent_{G}',
                f'periodic_orientation rows {len(per)} (without order, unit bp or a pattern with both strands: {len(badp)}); two_domains rows {len(two)} (called periodic, without breakpoint and spans, '
                f'cut test not passed or breakpoint status not from the {HS.METHOD_CUT} controls: {len(badt)} {badt[:3]}); orientation calls outside the periodic class {len(calls_elsewhere)}; breakpoints outside two_domains {len(bp_elsewhere)}')
        sup = sorted(r['run_id'] for r in R if r['evidence_status'] == 'SUPPORTED'); prom = sorted(r['run_id'] for r in rd(pp)) if os.path.exists(pp) else None
        g.check(prom == sup, f'ghor_strand_promotion_{G}', f'hor_strand_promoted_{G}.tsv rows {len(prom) if prom is not None else "file missing"}, SUPPORTED orientation rows {len(sup)}: only SUPPORTED rows may be promoted')
        pb = os.path.join(D, f'hor_strand_breakpoints_{G}.tsv'); bps = sorted(r['run_id'] for r in rd(pb)) if os.path.exists(pb) else None
        g.check(bps == sorted(r['run_id'] for r in two), f'ghor_strand_breakpoints_{G}', f'hor_strand_breakpoints_{G}.tsv rows {len(bps) if bps is not None else "file missing"}, two_domains rows {len(two)} '
                f"(breakpoint SUPPORTED {sum(r['breakpoint_status'] == 'SUPPORTED' for r in two)})")
    g.data['strand_classes'] = cls_counts
    array_checks(g, a, D, CD)


def array_checks(g, a, D, CD):
    """the array-level orientation reading (hor_strand_v50.py section 6), checked when hor_strand_arrays_<G>.tsv is in the folder"""
    import hor_strand_v50 as HS
    if not any(os.path.exists(os.path.join(D, f'hor_strand_arrays_{G}.tsv')) for G in a.genome):
        g.say('INFO', 'ghor_strand_arrays', f'no hor_strand_arrays_<G>.tsv in {D}: the array-level reading was not run'); return
    need = [os.path.join(D, f) for f in ('hor_strand_array_controls.tsv', 'hor_strand_array_power.tsv', 'hor_strand_array_method.json')]; AV = {}
    if all(os.path.exists(p) for p in need):
        C = rd(need[0]); P, SUM, m2 = HS.a_power(C); AV = json.load(open(need[2])).get('method_validation', {})
        stored = {(r['k'], r['n0'], r['m0']): tuple(r[f'{t}_recovered'] for t in HS.A_TESTS) for r in rd(need[1])}
        recomp = {(str(p['k']), str(p['n0']), str(p['m0'])): tuple(str(p[f'{t}_recovered']) for t in HS.A_TESTS) for p in P}
        g.check(AV == m2['method_validation'] and stored == recomp and all(v in ES.METHOD_VALIDATION for v in AV.values()), 'ghor_strand_array_validation',
                f"{HS.A_METHOD}: {AV} (recomputed {m2['method_validation']}); power table ({len(stored)} cells) equals the recomputed one; " +
                '; '.join(f"{x['test']} {x['set']} {x['called_or_recovered']}/{x['n']}" for x in SUM if x['limit']))
        for x in SUM:
            if x['limit'] or not x['set'].startswith('NEG-'): continue
            txt = f"{x['test']}: {x['set']} called {x['called_or_recovered']} / {x['n']} (limit <= {ES.MAX_FALSE}); classes {x.get('classes', '')}"
            if AV.get(x['test']) == 'VALIDATED' and x['set'] in HS.A_NEG[x['test']]: g.check(float(x['rate']) <= ES.MAX_FALSE, f"ghor_strand_array_neg_{x['test']}_{x['set']}", txt)
            else: g.say('INFO', f"ghor_strand_array_neg_{x['test']}_{x['set']}", txt)
    else:
        g.say('INFO', 'ghor_strand_array_validation', f'array controls missing in {D}: array tests PROVISIONAL, nothing SUPPORTED or NOT_DETECTED')
    for G in a.genome:
        pc, pa, pu = os.path.join(CD, f'59_catalogue_{G}.tsv'), os.path.join(D, f'hor_strand_arrays_{G}.tsv'), os.path.join(D, f'hor_strand_array_units_{G}.tsv')
        if not (os.path.exists(pc) and os.path.exists(pa)):
            g.check(False, f'ghor_strand_arrays_rows_{G}', f'missing {pc if not os.path.exists(pc) else pa}'); continue
        cat = rd(pc); R = rd(pa); names = collections.Counter(r['array_segment'] for r in R)
        nruns = sum(int(r['runs']) for r in R); aids = {r['array_id'] for r in cat}
        g.check(max(names.values(), default=0) == 1 and nruns == len(cat) and aids == {r['array_id'] for r in R}, f'ghor_strand_arrays_rows_{G}',
                f'array segments {len(R)} (duplicate names {sum(v > 1 for v in names.values())}); runs in segments {nruns} = catalogue runs {len(cat)}; every catalogue array_id has a segment: {aids == {r["array_id"] for r in R}}')
        K = collections.Counter(r['array_pattern_class'] for r in R)
        g.say('INFO', f'ghor_strand_arrays_classes_{G}', ' '.join(f'{k}={v}' for k, v in sorted(K.items())) + f" | segments cut at assembly gaps {sum(r['segment_reason'] != 'whole array' for r in R)}")
        bad = []
        for r in R:
            for t, pk in (('unit', 'unit_p'), ('insertion', 'insertion_p'), ('block', 'block_p')):
                st = r[f'{t}_status']; passed = r[pk] != '' and float(r[pk]) <= (HS.A_P_CALL_UNIT if t == 'unit' else HS.A_P_CALL)
                if st not in ES.STATUS or (st == 'SUPPORTED' and (AV.get(t) != 'VALIDATED' or not passed)) or (st == 'SUPPORTED_PROVISIONAL' and not passed) or (passed and st not in ('SUPPORTED', 'SUPPORTED_PROVISIONAL')):
                    bad.append((r['array_segment'], t)); continue
                if st == 'NOT_DETECTED_WITH_VALIDATED_POWER' and AV.get(t) != 'VALIDATED': bad.append((r['array_segment'], t))
            per = r['array_pattern_class'] == 'periodic_orientation_unit'
            if per != (r['unit_status'] in ('SUPPORTED', 'SUPPORTED_PROVISIONAL')) or (per and not (r['array_orientation_unit_bp'] and r['array_unit_composition'])): bad.append((r['array_segment'], 'class'))
        g.check(not bad, f'ghor_strand_arrays_status_{G}', f'segments whose test statuses do not follow their p values, their controls or their class: {len(bad)} {bad[:3]}')
        U = rd(pu) if os.path.exists(pu) else None; want = {r['array_segment']: int(r['array_orientation_units']) for r in R if r['array_pattern_class'] == 'periodic_orientation_unit'}
        have = collections.Counter(u['array_segment'] for u in U) if U is not None else None
        g.check(have is not None and dict(have) == want, f'ghor_strand_array_units_{G}', f'hor_strand_array_units_{G}.tsv: {sum(have.values()) if have else 0} unit rows for {len(have or {})} segments; '
                f'periodic segments {len(want)} with {sum(want.values())} units')


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('gate', choices=['ghor']); ap.add_argument('--tree', required=True); ap.add_argument('--hor', default='')
    ap.add_argument('--catalogues', default=''); ap.add_argument('--genome', nargs='+', default=None)
    a = ap.parse_args()
    if a.genome is None:
        import sc5; a.genome = list(sc5.genomes())
    ghor(a)


if __name__ == '__main__':
    main()
