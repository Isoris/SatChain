#!/usr/bin/env python3
"""tests/test_locus_table_c9.py (SatChain v5.0; 2026-12-01, lane DRIVERREQ; request 5 of receipt WIRING; contract v1 row C9): the locus
table column that counts the compound modules whose module test PASSED is named n_compound_modules_test_passed (it was
n_compound_modules_supported: 'supported' read as an evidence status). Synthetic objects only.
  POS- C01 header: the new name, at the position of the old one; the promoted count stays a separate column at the end
  NEG- C02 the old name is in no header and in no script, stage or test of the tree (nothing reads the column by the old name)
  POS- C03 values: modules with status test=module_support... are counted; NEG- a module with another status is not; a promoted
           module is counted in the promoted column only by its promotion_state; an absent layer gives '' (not 0)
usage: python -B -P -X utf8 tests/test_locus_table_c9.py"""
import os, re, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); CODE = os.path.join(ROOT, 'code'); sys.path.insert(0, CODE)
T0 = time.time(); RES = []
import locus_table as L


def check(name, ok, text=''):
    RES.append((name, bool(ok))); print(('PASS  ' if ok else 'FAIL  ') + name + (' | ' + text if text else ''), flush=True)


NEW, OLD = 'n_compound_modules_test_passed', 'n_compound_modules_supported'
i = L.LCOLS.index(NEW) if NEW in L.LCOLS else -1
check('POS- C01 header: new name between n_E_copies and motifs_union_bp; n_compound_modules_promoted is the last column', i > 0 and L.LCOLS[i - 1] == 'n_E_copies' and L.LCOLS[i + 1] == 'motifs_union_bp' and L.LCOLS[-1] == 'n_compound_modules_promoted'
      and L.MODULES_TEST_PASSED == NEW and L.MODULES_TEST_PASSED_OLD == OLD and len(L.LCOLS) == len(set(L.LCOLS)), f'position {i} of {len(L.LCOLS)}')
hits = []
for sub in ('code', 'tests', 'tools', 'dag', 'config'):
    for dp, dn, fn in os.walk(os.path.join(ROOT, sub)):
        dn[:] = [d for d in dn if d not in ('__pycache__', 'retired')]
        for f in fn:
            if not f.endswith(('.py', '.toml', '.sh')) or f == os.path.basename(__file__): continue
            p = os.path.join(dp, f)
            try: txt = open(p, encoding='utf-8', errors='replace').read()
            except OSError: continue
            for m in re.finditer(OLD, txt):
                line = txt[txt.rfind('\n', 0, m.start()) + 1:txt.find('\n', m.end())]
                if not (f == 'locus_table.py' and ('MODULES_TEST_PASSED_OLD' in line or line.lstrip().startswith('#'))): hits.append(os.path.relpath(p, ROOT))
check('NEG- C02 the old name is in no header and read by no script, stage, config or test of the tree', OLD not in L.LCOLS and not hits, f'other mentions: {sorted(set(hits)) or "none"}')


def obj(layer, a, b, **k):
    o = dict(genome='T', locus_id='', layer=layer, object_id=f'{layer}_{a}', chrom='c1', start0=a, end=b, way=L.WAY.get(layer, ''), forming='', family='', global_family='', unit_bp='', unit_class='', element_class='', old_id='',
             evidence_label='', library='', library_id='', size_bin_legacy_v49='', size_bin_design='', motif='', detail='', status='', promotion_state='')
    o.update(k); return o


c = [obj('monomer_run', 100, 900, family='TSat01'),
     obj('compound_module', 100, 300, status='test=module_support;p=0.01', promotion_state='PROMOTED'), obj('compound_module', 300, 500, status='test=module_support_weak', promotion_state=''),
     obj('compound_module', 500, 700, status='test=not_supported', promotion_state=''), obj('compound_module', 700, 900, status='', promotion_state='PROMOTED')]
try:
    row = L.locus_row('T', 'T_L1', 'c1', 100, 900, c, set(), set(), {}, 'v'); row0 = L.locus_row('T', 'T_L1', 'c1', 100, 900, c, set(), {'compound_module'}, {}, 'v'); why = ''
except Exception as e: row, row0, why = {}, {}, f'{type(e).__name__}: {e}'
check('POS- C03 2 modules passed the module test (counted); NEG- the 2 with another status are not; promoted = 2 by promotion_state (one of them did not pass the test: the two columns are separate counts); absent layer = empty, old key absent',
      row.get(NEW) == 2 and row.get('n_compound_modules_promoted') == 2 and OLD not in row and row0.get(NEW) == '' and set(row) >= set(c_ for c_ in L.LCOLS if c_ in (NEW, 'n_compound_modules_promoted')),
      why or f'test passed {row.get(NEW)}, promoted {row.get("n_compound_modules_promoted")}, layer absent -> {row0.get(NEW)!r}')

bad = [n for n, o in RES if not o]
print(f'\n{len(RES) - len(bad)} of {len(RES)} checks passed in {time.time() - T0:.1f} s' + (f'; FAILED: {bad}' if bad else ''))
sys.exit(1 if bad else 0)
