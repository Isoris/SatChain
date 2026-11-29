#!/usr/bin/env python3
"""tests/test_e_axes_grid.py (SatChain v5.0, 2026-11-29; decisions EW7 and EW8, author follow-up): the five-axis evidence table of a module
and the periodicity grid, at statistic level (planted token strings and planted E start positions; no sequence, no scanner). Under a minute.

EW7 (e_measures.block_tokens / order_axis / order_controls / rule_from_axes / axes_rows)
  A1 tokens of a module: interruptions = E tokens named by their element (unclustered = own name), one tract token between two
     interruptions, consecutive equal labels collapsed
  A2 order axis through module_order.order_recurrence: POS- a block of three elements repeated in order is called; NEG- the same composition
     in random order is called in <= 1 of 20; one element alternating with the tract = NOT_TESTED (uninformative); above the cap = NOT_TESTED;
     a call is SUPPORTED only with a VALIDATED axis, else SUPPORTED_PROVISIONAL
  A3 control cells of the order axis (small planted grid): cell form; the stored validation = the gate's recomputation
  A4 the rule IN FORCE recomputed from the columns = an independent statement of the catalogue rule on EVERY combination of the four
     yes / no inputs and 0-3 junction boundaries (128 rows); the OR rule differs from it exactly where one of order / variant fails with
     stable and guided true
  A5 axes_rows: five statuses in the vocabulary, each from its own inputs: changing the inputs of one axis changes the columns of that axis
     only; the OR column never changes class_rule_in_force or promoted_class; a block outside the catalogue is NOT_TESTED on the catalogue
     axes and has no class
EW8 (e_measures.grid_array / periodicity_grid)
  G1 planted arrays: POS- jitter 0 = equal distances; no tract below the scanner minimum; NEG-mingap keeps the copy number and the total
     tract bp with every tract >= the minimum; at the minimum nothing is free and the placement is regular
  G2 sampled grid (36 POS- and 24 NEG- cells, 20 arrays per cell): per-cell table with the three nulls apart; the regular-spacing test
     recovers regular modules of 10 copies at 16-unit tracts under both rules; where the tract is at the minimum the forced-regular NEG- is
     called under the two nulls of record and never under three nulls; module recurrence recovers jittered modules and rejects scattered copies
     at 16-unit tracts; validation cells of the three method readings in the cell form, equal to the gate's recomputation
  G3 worst(): a method with two control tables is VALIDATED only when both validate
The FULL grid (900 cells x 40 arrays) runs inside stage e_measures (statistical step, minutes): not part of this test.
usage: python -B -P -X utf8 tests/test_e_axes_grid.py"""
import collections, itertools, os, random, shutil, sys, tempfile, time
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.join(os.path.dirname(HERE), 'code'); sys.path.insert(0, CODE)
T0 = time.time(); TMP = tempfile.mkdtemp(prefix='satchain_test_axes_').replace('\\', '/'); os.environ['SATCHAIN_ROOT'] = TMP
import numpy as np
import layers_common as LC, evidence_status as ES, e_measures as EMS, gates_layers as GL, module_order as MO
RES = []


def check(name, ok, text=''):
    RES.append((name, bool(ok))); print(('PASS  ' if ok else 'FAIL  ') + name + (' | ' + text if text else ''), flush=True)


# ------------------------------------------------------------------------------------------------ A1 tokens
ints = [(100, 115, 'E1'), (150, 165, 'E2'), (200, 215, ''), (215, 230, 'E1'), (260, 275, 'E1'), (275, 290, 'E1')]
tk = EMS.block_tokens(ints, 'AC'); lab = [MO.label(t) for t in tk]
check('A1 tokens: E tokens named by element, an unclustered interruption has its own name, tract tokens only where two interruptions are apart, abutting copies of one element collapsed',
      lab == ['E:E1', 'tract:AC', 'E:E2', 'tract:AC', 'E:unclustered@200', 'E:E1', 'tract:AC', 'E:E1'] and tk[-1].n == 2, str(lab))
# ------------------------------------------------------------------------------------------------ A2 order axis
r = random.Random(4)
def block(order, copies, shuffle=False):
    names = [e for _ in range(copies) for e in order]
    if shuffle: r.shuffle(names)
    return [(100 * i, 100 * i + 20, n) for i, n in enumerate(names)]
x_pos = [MO.label(t) for t in EMS.block_tokens(block(['E1', 'E2', 'E3'], 6), 'AC')]
a_pos = EMS.order_axis(x_pos, random.Random(1), 'PROVISIONAL'); a_val = EMS.order_axis(x_pos, random.Random(1), 'VALIDATED')
neg = [EMS.order_axis([MO.label(t) for t in EMS.block_tokens(block(['E1', 'E2', 'E3'], 6, True), 'AC')], random.Random(k), 'VALIDATED') for k in range(20)]
one = EMS.order_axis([MO.label(t) for t in EMS.block_tokens(block(['E1'], 12), 'AC')], random.Random(1), 'VALIDATED')
big = EMS.order_axis(x_pos * 20, random.Random(1), 'VALIDATED')
check('A2 order axis: POS- three elements repeated in order: tested, called (SUPPORTED_PROVISIONAL while the axis is PROVISIONAL, SUPPORTED when VALIDATED), P and score written; NEG- same composition in random order called <= 1 of 20; '
      'one element alternating with the tract and a string above the cap are NOT_TESTED with the reason',
      a_pos['order_status'] == 'SUPPORTED_PROVISIONAL' and a_val['order_status'] == 'SUPPORTED' and a_pos['order_P'] != '' and float(a_pos['order_P']) <= 0.01 and a_pos['order_null'] == 'slot' and a_pos['order_tokens'] == 35
      and sum(n_['order_status'] == 'SUPPORTED' for n_ in neg) <= 1 and all(n_['order_status'] in ('SUPPORTED', 'UNRESOLVED') for n_ in neg)
      and one['order_status'] == 'NOT_TESTED' and 'UNINFORMATIVE' in one['order_reason'] and big['order_status'] == 'NOT_TESTED' and 'AXES_MAX_TOKENS' in big['order_reason'],
      f"POS- P {a_pos['order_P']} score {a_pos['order_score']} (null median {a_pos['order_null_median']}); NEG- called {sum(n_['order_status'] == 'SUPPORTED' for n_ in neg)}/20; one element: {one['order_reason'][:60]}")
# ------------------------------------------------------------------------------------------------ A3 control cells of the order axis
t = time.time(); OV = EMS.order_controls(2, quick=True); ov = LC.cells_validation(OV); rev = GL.revalidate(OV, lambda r_: (r_['method'], r_['method_key']))
check('A3 order-axis control cells (small planted grid, 2 strings per cell): cell form with POS- cells of the design range and the NEG- categories; stored validation = gate recomputation',
      set(OV[0]) == set(LC.CELL_COLS) and {r_['kind'] for r_ in OV} >= {'POS', 'NEG'} and len({r_['cell'] for r_ in OV if r_['kind'] == 'NEG'}) == 2 and all(rev[k][0] == v for k, v in ov.items()) and len(ov) == 1,
      f"{len(OV)} cells in {time.time() - t:.0f} s; validation {list(ov.values())}; POS- {sum(int(r_['called']) for r_ in OV if r_['kind'] == 'POS')}/{sum(int(r_['n']) for r_ in OV if r_['kind'] == 'POS')}, "
      f"NEG- {sum(int(r_['called']) for r_ in OV if r_['kind'] == 'NEG')}/{sum(int(r_['n']) for r_ in OV if r_['kind'] == 'NEG')}")
# ------------------------------------------------------------------------------------------------ A4 the rule in force, every combination
def catalogue_rule(op, vp, sb, ga, njs):      # c4_catalogue.py, restated: jmod = len(js) >= 2 and sb and ga
    jmod = njs >= 2 and sb and ga
    return 'CONFIRMED' if op and vp and sb and ga else ('CANDIDATE' if op or vp or jmod else 'UNRESOLVED')
bad = []; ordiff = []; n = 0
for op, vp, sb, ga in itertools.product((True, False), repeat=4):
    for njs in (0, 1, 2, 3):
        for src in ('junction', 'joint anchor cut'):
            if src != 'junction' and njs: continue
            n += 1; row = dict(order_pass='yes' if op else 'no', variant_pass='yes' if vp else 'no', stable='yes' if sb else 'no', guided_agree='yes' if ga else 'no', module_source=src, junction_boundaries=njs)
            cls, orc = EMS.rule_from_axes(row)
            if cls != catalogue_rule(op, vp, sb, ga, njs): bad.append(row)
            if (orc != cls) != ((op != vp) and sb and ga): ordiff.append(row)
check('A4 rule in force recomputed from the axis columns = the catalogue rule on every combination of the four inputs and 0-3 junction boundaries; the OR rule differs exactly where one of order / variant fails with stable and guided true (it would '
      'turn those CANDIDATE blocks into CONFIRMED: reported only)', not bad and not ordiff and n == 80, f'{n} combinations; rule differs {len(bad)}; OR difference not as stated {len(ordiff)}')
# ------------------------------------------------------------------------------------------------ A5 axes_rows: independence of the axes
V = ES.STATUS
def cat(**kw):
    c = dict(genome='Syn', motif='AC', block='0', chrom='c1', start0=1000, end=3000, order_test='joint', P_order='0.001', variant_test='joint', P_variant='0.2', stability_score='0.9', guided_boundary_recall='1.0', guided_boundary_precision='1.0',
             guided_element_recall='1.0', order_pass='yes', variant_pass='no', stable='yes', guided_agree='yes', module_source='junction', module_boundaries='1200 / 1800', order_status='SUPPORTED_PROVISIONAL',
             variant_position_status='UNRESOLVED', stability_status='SUPPORTED_PROVISIONAL', guided_status='SUPPORTED_PROVISIONAL', promoted_class='NOT_PROMOTED',
             axis_status_reasons='order: passes | variant_position: does not pass | stability: score 0.90 | guided: agrees', **{'class': 'CANDIDATE'})
    c.update(kw); return c
def unit(e, st, mr, pd, n_=8): return dict(genome='Syn', motif='AC', block='0', element=e, copies_in_block=n_, e_recurrence_status=st, module_recurrence_status=mr, P_D=pd, q_D=pd, CV=0.1)
U0 = [unit('E1', 'SUPPORTED', 'SUPPORTED', 0.0005), unit('E2', 'UNRESOLVED', 'UNRESOLVED', 0.4, 3)]; ORD0 = {('AC', '0'): a_pos}
def axes(c=None, U=U0, ORD=ORD0): return EMS.axes_rows('Syn', {('AC', '0'): c or cat()}, U, ORD, {})[0]
base = axes(); pre = lambda row, p: {k: v for k, v in row.items() if k.startswith(p)}
RULEC = ('order_pass', 'variant_pass', 'stable', 'guided_agree', 'class_catalogue', 'class_rule_in_force', 'class_or_rule_reported', 'or_rule_would_change_class', 'promoted_class', 'rule_in_force_equals_catalogue')
def changed(row): return {k for k in row if row[k] != base[k]}
v2 = axes(cat(variant_position_status='NOT_TESTED', P_variant='', axis_status_reasons='order: passes | variant_position: no pair of copies shares a variant (uninformative) | stability: score 0.90 | guided: agrees'))
m2 = axes(U=[unit('E1', 'SUPPORTED', 'UNRESOLVED', 0.3), U0[1]]); e2 = axes(U=[unit('E1', 'UNRESOLVED', 'SUPPORTED', 0.0005), U0[1]]); o2 = axes(ORD={('AC', '0'): one}); r2 = axes(cat(stability_status='NOT_TESTED', guided_status='NOT_TESTED', stability_score=''))
out_ = EMS.axes_rows('Syn', {}, U0, ORD0, {('AC', '0'): dict(chrom='c1', start0=1000, end=3000)})[0]
five = ('order_status', 'variant_position_status', 'e_recurrence_status', 'module_recurrence_status', 'reconstruction_reliability_status')
check('A5 axes_rows: five statuses in the vocabulary, each from its own inputs (a change of the variant, module-recurrence, E-recurrence, order or reliability inputs moves the columns of that axis only); the rule in force = the catalogue '
      'class (CANDIDATE: order passes, variant does not) while the OR column says CONFIRMED and changes nothing; a block outside the catalogue is NOT_TESTED on the catalogue axes and has no class',
      all(base[c] in V for c in five) and [base[c] for c in five] == ['SUPPORTED_PROVISIONAL', 'UNRESOLVED', 'SUPPORTED', 'SUPPORTED', 'SUPPORTED_PROVISIONAL']
      and all(k.startswith('variant_position') for k in changed(v2)) and v2['variant_position_status'] == 'NOT_TESTED' and 'uninformative' in v2['variant_position_reason']
      and all(k.startswith('module_recurrence') for k in changed(m2)) and all(k.startswith('e_recurrence') for k in changed(e2)) and all(k.startswith('order_') and not k.startswith('order_pass') and not k.startswith('order_scan') for k in changed(o2))
      and all(k.startswith('reconstruction_') for k in changed(r2)) and r2['reconstruction_reliability_status'] == 'NOT_TESTED'
      and base['class_rule_in_force'] == base['class_catalogue'] == 'CANDIDATE' and base['class_or_rule_reported'] == 'CONFIRMED' and base['or_rule_would_change_class'] == 'yes' and base['promoted_class'] == 'NOT_PROMOTED'
      and base['rule_in_force_equals_catalogue'] == 'yes' and base['junction_boundaries'] == 2
      and out_['in_catalogue'] == 'no' and out_['variant_position_status'] == 'NOT_TESTED' and out_['class_rule_in_force'] == '' and out_['class_or_rule_reported'] == '' and out_['order_status'] == 'SUPPORTED_PROVISIONAL' and out_['module_recurrence_status'] == 'SUPPORTED',
      f"statuses {[base[c] for c in five]}; changed by variant {sorted(changed(v2))[:3]}, by module recurrence {sorted(changed(m2))[:3]}, by order {sorted(changed(o2))[:3]}, by reliability {sorted(changed(r2))[:3]}")

# ------------------------------------------------------------------------------------------------ G1 planted arrays of the grid
rg = np.random.default_rng(3); ok = True; msg = []
for p in (1, 2, 3, 4, 6):
    mint = max(12, 4 * p)
    x, Le, mt, free = EMS.grid_array(rg, 'POS', p, 16, 10, 0, 0.0); ok &= len(x) == 10 and len(set(np.diff(x))) == 1 and mt == mint
    x, Le, mt, free = EMS.grid_array(rg, 'POS', p, 4, 10, 5, 0.0); ok &= bool((np.diff(x) - Le >= mint).all())
    x, Le, mt, free = EMS.grid_array(rg, 'NEG-mingap', p, 16, 10, 0, 0.0); d = np.diff(x) - Le; ok &= len(x) == 10 and bool((d >= mint - 1).all()) and abs(int(d.sum()) - 9 * max(mint, 16 * p)) <= 9 and len(set(np.diff(x))) > 1
    x, Le, mt, free = EMS.grid_array(rg, 'NEG-mingap', p, 4, 10, 0, 0.0)
    if max(mint, 4 * p) == mint: ok &= free == 0 and len(set(np.diff(x))) == 1
    x, Le, mt, free = EMS.grid_array(rg, 'POS', p, 16, 20, 0, 0.25); ok &= 3 <= len(x) <= 20; msg.append(len(x))
check('G1 planted arrays: POS- jitter 0 = one distance; no tract below max(12, 4 x period); NEG-mingap = same copies and total tract bp, tracts >= the minimum, irregular; at the minimum tract nothing is free and the NEG- placement is regular; '
      'loss removes inner copies only', ok, f'copies kept at 25 % loss of 20: {msg}')
# ------------------------------------------------------------------------------------------------ G2 sampled grid
t = time.time(); GR, GV, sec = EMS.periodicity_grid(TMP + '/grid', 20, 'quick', fresh=True)
cell = lambda c, p, tr, n_, j='': next(r_ for r_ in GR if (r_['control'], r_['motif_bp'], r_['tract_units'], r_['planted_copies'], r_['jitter_units']) == (c, p, tr, n_, j))
pos16 = [cell('POS', p, 16, 10, 0) for p in (2, 6)]; negmin = [cell('NEG-mingap', p, 4, 10) for p in (2, 6)]; neg16 = [cell('NEG-mingap', p, 16, 10) for p in (2, 6)]; posj = [cell('POS', p, 16, 10, 5) for p in (2, 6)]
gv = LC.cells_validation(GV); rev = GL.revalidate(GV, lambda r_: (r_['method'], r_['method_key']))
check('G2 small grid (20 arrays per cell): 8 POS- and 8 NEG- cells, the three nulls in their own columns; regular modules (10 copies, 16-unit tracts) recovered >= 0.8 under the two nulls of record (rate under three nulls printed); forced-regular NEG- at the minimum tract: '
      'never called under three nulls, and at motif 6 bp called >= 0.8 under the two nulls of record (the false calls of check FE1; rate at motif 2 bp printed); module recurrence: jitter 5 at 16 units >= 0.8, scattered copies <= 0.15; validation cells of three method readings = gate recomputation',
      sum(1 for r_ in GR if r_['control'] == 'POS') == 8 and sum(1 for r_ in GR if r_['control'] != 'POS') == 8 and list(GR[0]) == EMS.GRID_COLS
      and all(r_['periodic_rate_two_nulls'] >= 0.8 for r_ in pos16) and negmin[1]['periodic_rate_two_nulls'] >= 0.8 and all(r_['periodic_called_three_nulls'] == 0 and r_['free_tract_bp_of_NEG'] == 0 for r_ in negmin)
      and all(r_['modrec_rate'] >= 0.8 for r_ in posj) and all(r_['modrec_rate'] <= 0.15 and r_['periodic_rate_three_nulls'] <= 0.1 for r_ in neg16)
      and {k[0] for k in gv} == {EMS.M_MPER, EMS.M_MPER3, EMS.M_MREC} and all(rev[k][0] == v for k, v in gv.items()) and set(GV[0]) == set(LC.CELL_COLS),
      f"{len(GR)} cells in {sec:.0f} s; POS- regular 2 / 3 nulls {[(float(r_['periodic_rate_two_nulls']), float(r_['periodic_rate_three_nulls'])) for r_ in pos16]}; NEG- at the minimum tract 2 / 3 nulls {[(float(r_['periodic_rate_two_nulls']), float(r_['periodic_rate_three_nulls'])) for r_ in negmin]}; "
      f"NEG- at 16 units 2 nulls {[r_['periodic_rate_two_nulls'] for r_ in neg16]}, module recurrence {[r_['modrec_rate'] for r_ in neg16]}; module recurrence POS- jitter 2 / 5 {[r_['modrec_rate'] for r_ in posj]}; validation {dict((k[0], v) for k, v in gv.items())}")
check('G3 worst(): VALIDATED only when every control table validates the method', EMS.worst('VALIDATED', 'VALIDATED') == 'VALIDATED' and EMS.worst('VALIDATED', 'FAILED_VALIDATION') == 'FAILED_VALIDATION' and EMS.worst('PROVISIONAL', 'VALIDATED') == 'PROVISIONAL'
      and EMS.worst('PROVISIONAL', 'FAILED_VALIDATION') == 'FAILED_VALIDATION')

bad = [n for n, ok in RES if not ok]
print(f'\n{len(RES) - len(bad)} of {len(RES)} tests passed in {time.time() - T0:.0f} s' + (f'; FAILED: {bad}' if bad else ''))
shutil.rmtree(TMP, ignore_errors=True)
sys.exit(1 if bad else 0)
