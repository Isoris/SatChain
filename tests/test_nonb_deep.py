#!/usr/bin/env python3
"""tests/test_nonb_deep.py (SatChain v5.0, lane F6, 2026-11-30): the optional DEEP tier (nonb_deep.py) and the opt-in example figures (nonb_examples.py) of the non-B lane,
on the synthetic fixture (tests/test_nonb_fixture.py; nothing here is project data, and a fixture result is never a result).
Every stage runs as its own process, as the driver runs it.

  F1  DEEP: DNA parameters, temperature and sodium on every row, both strands, never the RNA default model; too long = NOT_TESTED
      (when `import RNA` fails the rows are NOT_IMPLEMENTED with the reason: the check then asserts that)
  X1  example figures: opt-in, PNG + SVG + manifest with the claim tier
usage: python -B -P -X utf8 tests/test_nonb_deep.py [--keep]"""
import collections, hashlib, json, os, shutil, sys, tempfile, time
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.join(os.path.dirname(HERE), 'code'); sys.path.insert(0, CODE); sys.path.insert(0, HERE)
T0 = time.time(); TMP = tempfile.mkdtemp(prefix='satchain_test_nonb_deep_').replace('\\', '/'); KEEP = '--keep' in sys.argv; RES = []
import nonb_common as NB, test_nonb_fixture as FX
TAB = chr(9); NL = chr(10)


def check(name, ok, text=''):
    RES.append((name, bool(ok))); print(('PASS  ' if ok else 'FAIL  ') + name + (' | ' + text if text else ''), flush=True)


def md5f(p): return hashlib.md5(open(p, 'rb').read()).hexdigest()
def fnum(x): return float(x) if x not in ('', None) else None


f = FX.build(f'{TMP}/pos'); OUT = f['out']; G = FX.gargs(f); lid = {r['scan_name']: r['library_id'] for r in f['lib'] if r['entry_type'] == 'E_element'}
FX.run('nonb_scan.py', *G, *FX.largs(f), '--no-controls', '--flanks', 50)
# ------------------------------------------------------------------ DEEP tier
JU = FX.rd(f'{OUT}/E_module_nonB_junction_candidates.tsv'); jid = next(r['junction_id'] for r in JU if r['row_type'] == 'candidate' and r['track'] == 'IR_gfa' and r['crosses_boundary'] == 'true' and r['requested_flank_bp'] == '50')
sq = f'{TMP}/pos/deep_sequences.tsv'; open(sq, 'w', encoding='utf-8', newline=NL).write('id' + TAB + 'sequence' + NL + 'hairpin_planted' + TAB + 'GACTGCATGGCA' + 'TTTT' + 'TGCCATGCAGTC' + NL + 'too_long' + TAB + 'ACGT' * 150 + NL + 'purine_only' + TAB + 'AG' * 20 + NL)
rc_, out = FX.run('nonb_deep.py', '--nonb', OUT, '--library', f['library'], '--library-ids', lid['E2'], '--junction-ids', jid, '--sequences', sq); DP = FX.rd(f'{OUT}/E_module_nonB_deep_thermodynamics.tsv')
hp = [r for r in DP if r['id'] == 'hairpin_planted']; tl = [r for r in DP if r['id'] == 'too_long']; po = [r for r in DP if r['id'] == 'purine_only']
if DP and DP[0]['implementation_state'] == 'NOT_IMPLEMENTED':
    check('F1 DEEP tier: ViennaRNA not importable here -> NOT_IMPLEMENTED rows with the reason (nothing installed)', all(r['status'] == 'NOT_TESTED' and 'import RNA' in r['status_reason'] for r in DP), DP[0]['status_reason'][:100])
else:
    check('F1 DEEP tier: DNA parameters, conditions on every row, both strands, RNA default never used, G-quadruplex option off; too long = NOT_TESTED',
          rc_ == 0 and len(DP) == 10 and all('DNA' in r['model'] and 'DNA_Mathews2004' in r['parameter_file'] and r['temperature_c'] == '37.0' and r['sodium_molar'] == '1.021' and r['pH'] == 'not modelled' and r['g_quadruplex_option'].startswith('off')
                                             and 'PROPOSAL' in r['conditions_state'] for r in DP) and {r['strand'] for r in hp} == {'+', '-'} and all(float(r['mfe_kcal_mol']) < -5 and int(r['longest_stem_bp']) == 12 for r in hp)
          and all(r['status'] == 'NOT_TESTED' and 'deep_max_bp' in r['status_reason'] for r in tl) and all(r['status'] == 'UNRESOLVED' and r['paired_bases'] == '0' for r in po)
          and {r['status'] for r in DP} <= {'SUPPORTED_PROVISIONAL', 'UNRESOLVED', 'NOT_TESTED'} and any('claim tier: MODEL-CONDITIONAL' in l for l in open(f'{OUT}/E_module_nonB_deep_thermodynamics.tsv', encoding='utf-8')),
          f"{DP[0]['model']}; planted 12-bp hairpin: {hp[0]['mfe_kcal_mol']} kcal/mol, stem {hp[0]['longest_stem_bp']} bp, {hp[0]['seconds']} s; purine-only: {po[0]['paired_bases']} paired bases; too long: {tl[0]['status']}")

# ------------------------------------------------------------------ example figures (opt-in)
rc_, out = FX.run('nonb_examples.py', '--nonb', OUT, '--junction-ids', jid, '--auto', 1); MAN = FX.rd(f'{OUT}/nonb_examples/nonB_examples_manifest.tsv')
figs = [x for x in os.listdir(f'{OUT}/nonb_examples')] if os.path.isdir(f'{OUT}/nonb_examples') else []
check('X1 opt-in example figures: PNG + SVG per selected window, manifest with claim tier and caption', rc_ == 0 and len([m for m in MAN if m['status'] == 'drawn']) == 2 and sum(x.endswith('.png') for x in figs) == 2 and sum(x.endswith('.svg') for x in figs) == 2
      and all('DESCRIPTIVE' in m['claim_tier'] and m['caption'] == NB.CAPTION for m in MAN) and all(os.path.getsize(f'{OUT}/nonb_examples/{x}') > 20000 for x in figs if x.endswith('.png')), f'{sorted(figs)[:2]} ...; {MAN[0]["note"] if MAN else ""}')

nf = sum(1 for _, ok in RES if not ok)
print(f'\n{len(RES) - nf} of {len(RES)} checks passed; {time.time() - T0:.0f} s' + ('' if not nf else f'; FAILED: {[n for n, ok in RES if not ok]}'))
if not KEEP: shutil.rmtree(TMP, ignore_errors=True)
else: print('kept: ' + TMP)
sys.exit(1 if nf else 0)