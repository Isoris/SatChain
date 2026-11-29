#!/usr/bin/env python3
"""tests/test_nonb_ends_neg.py (SatChain v5.0, lane F6, round F6b 2026-11-30): the NEG- control of the chromosome-end comparison
(nonb_ends.py): the synthetic fixture built with balanced=True (the same share of intact elements near the ends and inside; nothing
here is project data). Split from tests/test_nonb_ends.py to keep each test file under five minutes.

  N1  NEG- no association is called in any family test; the mirror-repeat test of family E1 is in the family, tested and not called;
      its status is UNRESOLVED and says that no absence of a difference is stated
  N2  the same tree: no row outside the family carries a q or a call; the resolution table is written
usage: python -B -P -X utf8 tests/test_nonb_ends_neg.py [--keep]"""
import os, shutil, sys, tempfile, time
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.join(os.path.dirname(HERE), 'code'); sys.path.insert(0, CODE); sys.path.insert(0, HERE)
T0 = time.time(); TMP = tempfile.mkdtemp(prefix='satchain_test_nonb_endsneg_').replace('\\', '/'); KEEP = '--keep' in sys.argv; RES = []
import test_nonb_fixture as FX


def check(name, ok, text=''):
    RES.append((name, bool(ok))); print(('PASS  ' if ok else 'FAIL  ') + name + (' | ' + text if text else ''), flush=True)


fn = FX.build(f'{TMP}/neg', balanced=True); Gn = FX.gargs(fn); lid = {r['scan_name']: r['library_id'] for r in fn['lib'] if r['entry_type'] == 'E_element'}
FX.run('nonb_scan.py', *Gn, *FX.largs(fn), '--control-n', 4, '--flanks', 50); FX.run('nonb_variants.py', *Gn, *FX.largs(fn))
rc_, out = FX.run('nonb_ends.py', *Gn, '--nonb', fn['out'], '--telomeres', fn['telomeres'], '--no-windows'); AN = FX.rd(f"{fn['out']}/nonB_chromosome_end_association.tsv"); RS = FX.rd(f"{fn['out']}/nonB_chromosome_end_resolution.tsv")
calls = [r for r in AN if r['call'] == 'association_called']; famrows = [r for r in AN if r['bh_family']]
n1 = [r for r in famrows if r['family_id'] == lid['E1'] and r['track'] == 'MR_gfa' and r['scope'] == 'within_E_family']
check('N1 NEG- same share of intact elements at both positions: no association called; the mirror-repeat test of E1 is tested and not called', rc_ == 0 and not calls and len(n1) == 1 and n1[0]['call'] == 'not_called' and n1[0]['status'] == 'UNRESOLVED'
      and 'no absence of a difference is stated' in n1[0]['status_reason'] and float(n1[0]['P_empirical_two_sided']) > 0.05,
      f"{len(famrows)} family tests, {len(calls)} called; E1 mirror repeat: means {n1[0]['mean_end_proximal']} vs {n1[0]['mean_internal']}, P {n1[0]['P_empirical_two_sided']}, q {n1[0]['q_BH']}" if n1 else 'no family row for E1')
outside = [r for r in AN if not r['bh_family']]
check('N2 no row outside the family carries a q, a call or SUPPORTED_PROVISIONAL; resolution table written', outside and all(r['q_BH'] == '' and r['call'] != 'association_called' and r['status'] != 'SUPPORTED_PROVISIONAL' for r in outside) and RS and int(RS[0]['tests_m']) == len(famrows),
      f"{len(outside)} descriptive / sensitivity rows; m = {RS[0]['tests_m'] if RS else None}")

nf = sum(1 for _, ok in RES if not ok)
print(f'\n{len(RES) - nf} of {len(RES)} checks passed; {time.time() - T0:.0f} s' + ('' if not nf else f'; FAILED: {[n for n, ok in RES if not ok]}'))
if not KEEP: shutil.rmtree(TMP, ignore_errors=True)
else: print('kept: ' + TMP)
sys.exit(1 if nf else 0)
