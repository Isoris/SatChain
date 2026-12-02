#!/usr/bin/env python3
"""test_g03_v3_runtables.py: g03 v3 on the new sets of the run of record (read only; 02 rows altered in memory). SKIP when the run or the
counterfactual tables are absent. SATCHAIN_G03CF = folder with <G>/H0.. (default <run>/g03cf).
usage: python -B -X utf8 tests/test_g03_v3_runtables.py"""
import sys, os, copy, csv
sys.dont_write_bytecode = True
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(ROOT, 'code'))
RUN = os.environ.get('SATCHAIN_ROOT') or 'D:/satchain_v5.0_run_v1.0.2_2026-12-01'; CF = os.environ.get('SATCHAIN_G03CF') or RUN + '/g03cf'
os.environ.setdefault('SATCHAIN_CONFIG', os.path.join(ROOT, 'config', 'genomes_v102.toml')); os.environ['SATCHAIN_ROOT'] = RUN
import sc5, g03_classes as GC
F = []
def check(n, ok, t=''):
    print('PASS' if ok else 'FAIL', n, t, flush=True); ok or F.append(n)
if not all(os.path.isfile(f'{CF}/{G}/MANIFEST.json') for G in ('Gar', 'Mac')): print('SKIP: no run / counterfactual tables'); sys.exit(0)
rd0 = GC.rd; scan0 = GC.scan_copies; cache = {}
def scan(p, **k):          # the copies tables are not altered: one pass per table is enough
    if p not in cache: cache[p] = scan0(p, **k)
    return cache[p]
for G, dele, per, ctrl in (('Gar', 'Gar_NEW01350', ('Gar_NEW01344', '1397'), 'Gar_NEW00354'), ('Mac', 'Mac_NEW00823', ('Mac_NEW00784', '2240'), 'Mac_NEW00192')):
    cache.clear(); GC.scan_copies = scan; K = GC.gate_setup(sc5, G, RUN); D = f'{RUN}/s03_pristine/{G}/new'; D9 = sc5._expand(sc5.config()['genome'][G]['baseline']['prev_tree'], G) + f'/new03_{G}'
    seeds = {r['array_id'] for r in rd0(sc5.g(G, 'seeds'))}; p02 = os.path.normpath(f'{D}/02_satellite_arrays.tsv'); A = rd0(p02)
    mb = GC.min_array_bp_of(open(f'{D}/SWITCHES_v50.txt').read())
    def run(rows):
        GC.rd = lambda p: copy.deepcopy(rows) if os.path.normpath(p) == p02 else rd0(p)
        try: return GC.compare_set(G, 'new', D, D9, K['mask'], seeds, None, f'{CF}/{G}', K['L'], mb, K['edge_bp'], run_root=RUN)
        finally: GC.rd = rd0
    r = run(A); cls = [d for d in r['diffs'] if d['kind'].startswith(('class', 'input02', 'status'))]
    check(f'{G}-structural', all(v[0] for v in r['structural'].values()), str([k for k, v in r['structural'].items() if not v[0]]))
    check(f'{G}-catalogue_differences_explained', cls and all(d['verdict'] == 'EXPLAINED' for d in cls), f'{len(cls)} rows, {r["cf_note"][:120]}')
    check(f'{G}-state', r['state'] in ('REVIEW_REQUIRED', 'PASS_WITH_WARNINGS') and all(d['kind'] == 'tiles' and d['group'] in ('seeded', 'decision_changed') for d in r['review']), f'{r["state"]}, {len(r["review"])} review rows')
    if G == 'Mac': check('Mac_NEW00865', any(d['kind'] == 'status_unmatched' and d['array_id_run'] == 'Mac_NEW00865' and d['rule'] == 'follows counterfactual' for d in r['diffs']))
    P = copy.deepcopy(A)
    for x in P:
        if x['array_id'] == per[0]: x['period_mode_bp'] = per[1]
    for nm, rows in (('deleted_' + dele, [x for x in A if x['array_id'] != dele]), (f'period_{per[0]}_{per[1]}', P), ('control_deleted_' + ctrl, [x for x in A if x['array_id'] != ctrl])):
        q = run(rows); check(f'{G}-{nm}', q['state'] in ('REVIEW_REQUIRED', 'FAIL') and any(d['verdict'] == 'UNEXPLAINED' and d['kind'].startswith(('class', 'input02')) for d in q['diffs']), f'{q["state"]}; structural failed: {[k for k, v in q["structural"].items() if not v[0]]}')
print('ALL PASS' if not F else 'FAILED ' + ' '.join(F)); sys.exit(1 if F else 0)
