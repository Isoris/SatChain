#!/usr/bin/env python3
"""tests/test_e_validation_cells.py (SatChain v5.0 closure, 2026-11-29): the rule of fork/<G>/evidence_validation_cells.tsv that gate gsplit
can ask (fork_evidence.check_validation_cells), against two fixture files written here to tests/fixtures/:
  evidence_validation_cells_VALID.tsv     every check of fork_evidence.CHECKS with POS- and NEG- cells, rates, limits and verdicts consistent
  evidence_validation_cells_INVALID.tsv   the same table with four defects: the NEG- rows of one check removed; a POS- cell under 0.80
                                          written within_limit = yes; a rate that is not called / n; a check VALIDATED with a failing cell
The rule (columns fork_evidence.VC_COLS): kind in POS / NEG / REPORTED; every check has >= 1 POS and >= 1 NEG row with n > 0; rate = called / n;
within_limit by the per-cell limits (POS >= 0.80, NEG <= 0.05; blank for REPORTED); check_validation = VALIDATED only when every POS and NEG
row of the check is within its limit. usage: python -B -P -X utf8 tests/test_e_validation_cells.py"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(HERE), 'code'))
import fork_evidence as fe
FX = os.path.join(HERE, 'fixtures'); os.makedirs(FX, exist_ok=True)


def table(cells):
    """rows as fork_evidence.main writes them, from (check, kind, cell, called, n)"""
    val = fe.validate_checks([dict(check=c, kind=k, cell=x, called=a, n=n) for c, k, x, a, n in cells]); rows = []
    for c, k, x, a, n in cells:
        rate = a / n; lim = f'>= {fe.ES.MIN_POWER}' if k == 'POS' else f'<= {fe.ES.MAX_FALSE}' if k == 'NEG' else ''
        ok = '' if not lim else 'yes' if (rate >= fe.ES.MIN_POWER if k == 'POS' else rate <= fe.ES.MAX_FALSE) else 'no'
        rows.append(dict(genome='Syn', micro_motif_range='1-6', check=c, decision=c.split('_')[0], check_description=fe.CHECKS[c], kind=k, cell=x, counted='fixture', called=a, n=n, rate=f'{rate:.4f}', limit=lim, within_limit=ok,
                         check_validation=val[c]['validation']))
    return rows


cells = []
for i, c in enumerate(fe.CHECKS):      # half of the checks pass every cell, half hold one failing POS- cell and one failing NEG- category
    cells += [(c, 'POS', 'cell A', 19, 20), (c, 'POS', 'cell B', 20 if i % 2 == 0 else 12, 20), (c, 'NEG', 'category X', 1, 100), (c, 'NEG', 'category Y', 0 if i % 2 == 0 else 9, 100), (c, 'REPORTED', 'cell outside the range', 3, 20)]
good = table(cells); pv = os.path.join(FX, 'evidence_validation_cells_VALID.tsv'); fe.write(pv, fe.VC_COLS, good)
first = next(iter(fe.CHECKS)); second = list(fe.CHECKS)[2]
bad = [dict(r) for r in good if not (r['check'] == first and r['kind'] == 'NEG')]                                   # defect 1: a check without NEG- rows
r = next(x for x in bad if x['check'] == list(fe.CHECKS)[1] and x['cell'] == 'cell B'); r['within_limit'] = 'yes'     # defect 2: 12/20 written within the limit
r = next(x for x in bad if x['check'] == second and x['cell'] == 'cell A'); r['rate'] = '0.9900'                      # defect 3: rate is not called / n
for x in bad:
    if x['check'] == list(fe.CHECKS)[3]: x['check_validation'] = 'VALIDATED'                                           # defect 4: VALIDATED with a failing cell
pi = os.path.join(FX, 'evidence_validation_cells_INVALID.tsv'); fe.write(pi, fe.VC_COLS, bad)
v = fe.check_validation_cells(pv); w = fe.check_validation_cells(pi)
print('VALID fixture:', v or 'no problem'); print('INVALID fixture:'); [print('   ', x) for x in w]
assert v == [], v
assert any('no NEG- category' in x and first in x for x in w) and any('within_limit' in x for x in w) and any('is not called / n' in x for x in w) and any(list(fe.CHECKS)[3] in x and 'check_validation' in x for x in w), w
assert fe.check_validation_cells(os.path.join(FX, 'no_such_file.tsv')) != []
print('test_e_validation_cells: all passed')
