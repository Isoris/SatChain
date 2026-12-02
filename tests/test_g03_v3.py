#!/usr/bin/env python3
"""test_g03_v3.py: gate g03 v3 (g03_classes.py, the states and the acceptance of gates_v50.py) on synthetic tables. The ADV cases are
the adversarial cases that defeated g03 v2 (verification of 2026-12-02). Writes only a temporary folder.
usage: python -B -X utf8 tests/test_g03_v3.py     (exit 0 = every line PASS)"""
import sys, os, csv, json, shutil, hashlib, tempfile, subprocess
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.join(os.path.dirname(HERE), 'code'); sys.path.insert(0, CODE)
import g03_classes as GC
FAILS = []
def check(name, ok, txt=''):
    print(f'{"PASS" if ok else "FAIL"}  {name}  {txt}', flush=True)
    if not ok: FAILS.append(name)
MASK = {'chrA': [(1000, 2000, 'm')]}; LEN = {'chr0': 20000, 'chrA': 20000, 'chrB': 200000}
KEEP = [('k01', 'chr0', 100, 700, 50), ('k02', 'chrA', 100, 400, 30)]


def write(p, cols, rows):
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(cols); w.writerows(rows)


def t02(p, arrays): write(p, ['array_id', 'chrom', 'start_0based', 'end', 'array_length_bp', 'period_mode_bp', 'source'], [[a, c, s, e, e - s, per, 'scan57_p99.9'] for a, c, s, e, per in arrays])


def build(d, arrays, status=None, off=None, cls=None, red=(), extra=(), drop=()):
    status, off, cls = status or {}, off or {}, cls or {}; t02(f'{d}/02_satellite_arrays.tsv', arrays); cp, cons = [], []
    write(f'{d}/03_array_status.tsv', ['array_id', 'status'], [[a, status.get(a, 'DECOMPOSED')] for a, *_ in arrays if a not in drop])
    write(f'{d}/03_unit_reduction.tsv', ['array_id', 'parent_class', 'decision', 'n_subunits', 'subunit_bp'], list(red))
    for a, c, s, e, per in arrays:
        if status.get(a, 'DECOMPOSED') != 'DECOMPOSED': continue
        k = cls.get(a, 'C01'); cons.append([a, k]); p = s + off.get(a, 0); i = 0
        while p + per <= e: i += 1; cp.append([a, c, p, p + per, '+', k, '95.0', per, 'complete', i]); p += per
    cp += list(extra)
    write(f'{d}/03_array_consensus.tsv', ['array_id', 'monomer_class'], cons)
    write(f'{d}/03_monomer_copies.tsv', ['array_id', 'chrom', 'genomic_start_0based', 'genomic_end', 'strand', 'monomer_class', 'best_alignment_identity', 'observed_length_bp', 'complete_or_truncated', 'monomer_index'], cp)


def cf(d, H0, H1, bad_run=0, bad_base=0):
    t02(f'{d}/H0_02_new.tsv', H0); t02(f'{d}/H1_02_new.tsv', H1); h = lambda f: dict(sha256=hashlib.sha256(open(f'{d}/{f}', 'rb').read()).hexdigest())
    json.dump(dict(replay_run=dict(windows=9, different=bad_run), replay_baseline=dict(windows=9, different=bad_base), outputs=dict(H0=h('H0_02_new.tsv'), H1=h('H1_02_new.tsv')), inputs={}), open(f'{d}/MANIFEST.json', 'w'))
    return d


TMP = tempfile.mkdtemp(prefix='g03_v3_')
def case(name, base, run, H0=None, H1=None, set_='new', cfk=None, seeds=(), **kw):
    d = f'{TMP}/{name}'; build(f'{d}/b', base, **{k[2:]: v for k, v in kw.items() if k.startswith('b_')}); build(f'{d}/r', run, **{k: v for k, v in kw.items() if not k.startswith('b_')})
    c = cf(f'{d}/cf', H0, H1, **(cfk or {})) if H0 is not None else None
    return GC.compare_set('Tst', set_, f'{d}/r', f'{d}/b', MASK, set(seeds), None, c, LEN, 300)
V = lambda r, i: [(d['kind'], d['rule'], d['verdict']) for d in r['diffs'] if i in (d['array_id_run'], d['array_id_baseline'])]


def main():
    r = case('same', KEEP, [('x1',) + KEEP[0][1:], ('x2',) + KEEP[1][1:]]); check('POS-renumbered_copy_is_PASS', r['state'] == 'PASS' and not r['diffs'] and r['id_changed'] == 2, r['state'])
    # ---- ADV-1..10: H0 / H1 are what the reruns of the uncorrupted scan give
    b20 = ('b20', 'chrB', 33000, 33600, 100); B = KEEP + [b20]
    r = case('adv1', B, KEEP, B, B); check('ADV-1_deleted_array', r['state'] == 'REVIEW_REQUIRED', str(V(r, 'b20')))
    r = case('adv2', KEEP, KEEP + [('r21', 'chrB', 60000, 60400, 37)], KEEP, KEEP); check('ADV-2_invented_array', r['state'] == 'REVIEW_REQUIRED', str(V(r, 'r21')))
    b22 = ('b22', 'chrB', 70000, 72600, 100); r = case('adv3', KEEP + [b22], KEEP + [('r22', 'chrB', 70000, 72600, 33)], KEEP + [b22], KEEP + [b22]); check('ADV-3_period_altered', r['state'] == 'REVIEW_REQUIRED', str(V(r, 'r22')))
    b23 = ('b23', 'chrA', 1999, 11999, 100)
    for st in ('new', 'sat'):
        r = case('adv4' + st, KEEP + [b23], KEEP, None, None, st); check(f'ADV-4_one_masked_bp_{st}', r['state'] == 'REVIEW_REQUIRED', str(V(r, 'b23')))
    for st in ('new', 'sat'):
        r = case('adv4c' + st, KEEP + [('b23', 'chrA', 1999, 3999, 100)], KEEP, None, None, st); check(f'ADV-4c_one_masked_bp_of_2_kb_{st}', r['state'] == 'REVIEW_REQUIRED', str(V(r, 'b23')))
    b24 = ('b24', 'chrA', 2300, 2900, 50); r = case('adv5', KEEP + [b24], KEEP); check('ADV-5_other_set_explains_nothing', r['state'] == 'REVIEW_REQUIRED', str(V(r, 'b24')))
    r = case('adv6', KEEP, KEEP + [('r25', 'chrB', 80000, 80400, 40)], status={'r25': 'SKIPPED_FEWER_THAN_THREE_PERIODS'}); check('ADV-6_status_against_its_row', r['state'] == 'FAIL' and not r['structural']['g03s_status_rule'][0])
    r = case('adv6b', KEEP, KEEP + [('r25', 'chrB', 80000, 80400, 140)], status={'r25': 'SKIPPED_FEWER_THAN_THREE_PERIODS'}); check('ADV-6b_unmatched_status_row', r['state'] == 'REVIEW_REQUIRED' and ('status_unmatched', 'follows none', 'UNEXPLAINED') in V(r, 'r25'), str(V(r, 'r25')))
    b26 = ('b26', 'chrB', 90000, 90600, 50); r = case('adv7', KEEP + [b26], KEEP + [('r26',) + b26[1:]], off={'r26': 7}); check('ADV-7_control_strict_tiles', r['state'] == 'FAIL' and not r['structural']['g03s_reproducible'][0])
    b27 = ('b27', 'chr0', 2000, 2600, 50); r = case('adv8', KEEP + [b27], KEEP, KEEP + [b27], KEEP + [b27]); check('ADV-8_control_before_mask', r['state'] == 'REVIEW_REQUIRED')
    b28 = ('b28', 'chrB', 100000, 107000, 100); sp = [('r28', 'chrB', 100000, 103000, 100), ('r29', 'chrB', 104000, 106900, 100)]
    r = case('adv9', KEEP + [b28], KEEP + sp + [('r30', 'chrB', 106900, 110000, 13)], KEEP + sp, KEEP + [b28]); check('ADV-9_extra_array_in_a_split', r['state'] == 'REVIEW_REQUIRED' and all(x[2] == 'UNEXPLAINED' for x in V(r, 'r30')), str(V(r, 'r30')))
    r = case('adv10', KEEP + [('b31', 'chrB', 50000, 50600, 50), ('b32', 'chrB', 50000, 50600, 25)], KEEP + [('r31', 'chrB', 50000, 50600, 50)]); check('ADV-10_control_duplicate_coordinates', r['state'] == 'REVIEW_REQUIRED' and bool(V(r, 'b32')))
    # ---- ADV-11: the SCAN is altered, so H0 reproduces the run and H1 the baseline: only the replay can see it
    for tag, k in (('run', dict(bad_run=1)), ('baseline', dict(bad_base=1))):
        r = case('adv11' + tag, B, KEEP, KEEP, B, cfk=k); check(f'ADV-11_altered_{tag}_scan', r['state'] == 'REVIEW_REQUIRED' and 'replay' in r['cf_note'], r['cf_note'][:90])
    r = case('adv12', B, KEEP, KEEP, B); d = f'{TMP}/adv12'; t02(f'{d}/cf/H1_02_new.tsv', KEEP); r = GC.compare_set('Tst', 'new', f'{d}/r', f'{d}/b', MASK, set(), None, f'{d}/cf', LEN, 300); check('ADV-12_H1_edited_after_the_manifest', r['state'] == 'REVIEW_REQUIRED' and 'MANIFEST' in r['cf_note'])
    # ---- rules that must apply
    r = case('cf_ok', B, KEEP, KEEP, B); check('POS-counterfactual', r['state'] == 'PASS_WITH_WARNINGS' and V(r, 'b20') == [('class:removed', 'counterfactual', 'EXPLAINED')])
    b = ('b65', 'chrB', 33000, 38000, 874); x = ('r65', 'chrB', 33000, 35000, 932)
    r = case('mac865', KEEP + [b], KEEP + [x], KEEP + [x], KEEP + [b], status={'r65': 'SKIPPED_FEWER_THAN_THREE_PERIODS'}); check('POS-Mac_NEW00865_pattern', r['state'] == 'PASS_WITH_WARNINGS' and ('status_unmatched', 'follows counterfactual', 'EXPLAINED') in V(r, 'r65'), str(V(r, 'r65')))
    r = case('mask_in', KEEP + [('b03', 'chrA', 1200, 1800, 30)], KEEP, set_='sat'); check('POS-mask_inside', r['state'] == 'PASS_WITH_WARNINGS')
    r = case('mask_cut', KEEP + [('b04', 'chrA', 1200, 2900, 30)], KEEP + [('r04', 'chrA', 2100, 2900, 30)], set_='sat'); check('POS-mask_cut', r['state'] == 'PASS_WITH_WARNINGS', str(V(r, 'r04')))
    r = case('mask_grow', KEEP + [('b04', 'chrA', 1500, 2900, 30)], KEEP + [('r04', 'chrA', 2100, 3100, 30)], set_='sat'); check('NEG-mask_cannot_extend', r['state'] == 'REVIEW_REQUIRED')
    a = ('b40', 'chrB', 1000, 1600, 50); q = KEEP + [('r40',) + a[1:]]
    r = case('seed_D', KEEP + [a], q, seeds={'r40'}, cls={'r40': 'D01'}); check('POS-seeding_with_D_class', r['state'] == 'PASS_WITH_WARNINGS')
    r = case('seed_noD', KEEP + [a], q, seeds={'r40'}, off={'r40': 7}); check('NEG-seeding_without_D_class', r['state'] == 'REVIEW_REQUIRED')
    r = case('seed_bD', KEEP + [a], q, seeds={'r40'}, cls={'r40': 'D01'}, off={'r40': 7}, b_cls={'b40': 'D01'}); check('NEG-seeding_baseline_has_D', r['state'] == 'REVIEW_REQUIRED')
    r = case('red', KEEP + [a], q, off={'r40': 7}, b_red=[['b40', 'C01', 'applied', 2, 25]]); check('POS-reduction_applied', r['state'] == 'PASS_WITH_WARNINGS')
    r = case('red2', KEEP + [a], q, off={'r40': 7}, red=[['r40', 'C01', 'not_reduced_primitive', 2, 25]], b_red=[['b40', 'C01', 'not_reduced_weak', 2, 25]]); check('NEG-reduction_label_only', r['state'] == 'REVIEW_REQUIRED')
    r = case('bound', KEEP, KEEP, red=[['k01', 'C01', 'applied', 2, 25]]); check('NEG-applied_bound', r['state'] == 'REVIEW_REQUIRED')
    # ---- structural
    T = lambda a, s, e, i, c='chrB': [a, c, s, e, '+', 'C01', '95.0', e - s, 'complete', i]
    for nm, kw, item in (('tile_outside_array', dict(extra=[T('r40', 1600, 1650, 99)]), 'g03s_copies'), ('tile_unknown_array', dict(extra=[T('zz', 1000, 1050, 1)]), 'g03s_copies'),
                         ('index_repeated', dict(extra=[T('r40', 1000, 1050, 1)]), 'g03s_copies'), ('no_status_row', dict(drop=('r40',)), 'g03s_status_rows')):
        r = case('st_' + nm, KEEP + [a], q, **kw); check('STRUCT-' + nm, r['state'] == 'FAIL' and not r['structural'][item][0])
    r = case('st_mask', KEEP, KEEP + [('r50', 'chrA', 1500, 1800, 30)]); check('STRUCT-array_in_mask', r['state'] == 'FAIL')
    r = case('st_dup', KEEP, KEEP + [KEEP[0]]); check('STRUCT-duplicated_id', r['state'] == 'FAIL')
    r = case('st_chrom', KEEP, KEEP + [('r51', 'chrA', 19900, 20400, 30)]); check('STRUCT-outside_chromosome', r['state'] == 'FAIL')
    # ---- states, exit codes, acceptance (in a child process: Gate.done exits)
    cfgs = f'{TMP}/tree'; os.makedirs(f'{cfgs}/config'); shutil.copytree(CODE, f'{cfgs}/code', ignore=lambda d, n: [x for x in n if x not in ('gates_v50.py', 'g03_classes.py', 'sc5.py')])
    open(f'{cfgs}/config/settings.toml', 'w').write(''); open(f'{cfgs}/config/genomes.toml', 'w').write('')
    rows = [dict(genome='Tst', kind='tiles', detail=f'row {i}') for i in range(3)]; dg = GC.review_digest(rows); json.dump(rows, open(f'{TMP}/rows.json', 'w'))
    prog = f"import sys, json; sys.path.insert(0, r'{cfgs}/code'); import gates_v50 as G; g = G.Gate(r'{TMP}/log', sys.argv[1]); R = json.load(open(r'{TMP}/rows.json'))\nif sys.argv[2] == 'rev': g.review('g03_confinement', R, 't')\nif sys.argv[2] == 'fail': g.check(False, 'g03s_copies', 't')\nif sys.argv[2] == 'warn': g.warn('x', 't')\ng.done()"
    def gate(name, what, accept=None, env=None):
        open(f'{cfgs}/config/gate_review_accept.toml', 'w').write(accept or ''); e = dict(os.environ, SATCHAIN_GATE_LOGDIR=f'{TMP}/log', **(env or {}))
        for k in ('SATCHAIN_CONFIG', 'SATCHAIN_SETTINGS'): e.pop(k, None)
        rc = subprocess.run([sys.executable, '-B', '-c', prog, name, what], env=e, capture_output=True, text=True); p = f'{TMP}/log/gate_{name}.json'
        return rc.returncode, (json.load(open(p))['result'] if os.path.exists(p) else rc.stderr[-200:])
    E = lambda **k: '[[accept]]\n' + ''.join(f'{a} = {json.dumps(v)}\n' for a, v in dict(dict(gate='g03_new_Tst', check='g03_confinement', digest=dg, n_rows=3, reason='r', by='author', date='2026-12-03'), **k).items())
    check('STATE-pass', gate('a', 'none') == (0, 'PASS')); check('STATE-warnings', gate('b', 'warn') == (0, 'PASS_WITH_WARNINGS')); check('STATE-review', gate('g03_new_Tst', 'rev') == (12, 'REVIEW_REQUIRED')); check('STATE-fail', gate('c', 'fail') == (1, 'FAIL'))
    check('ACCEPT-exact', gate('g03_new_Tst', 'rev', E()) == (0, 'PASS_WITH_WARNINGS'))
    for nm, k in (('other_digest', dict(digest='sha256:0')), ('other_count', dict(n_rows=2)), ('other_genome', dict(gate='g03_new_Oth')), ('other_check', dict(check='g03_input02'))): check('ACCEPT-not_' + nm, gate('g03_new_Tst', 'rev', E(**k)) == (12, 'REVIEW_REQUIRED'))
    json.dump(rows + [dict(genome='Tst', kind='tiles', detail='unseen')], open(f'{TMP}/rows.json', 'w')); check('ACCEPT-not_an_unseen_row', gate('g03_new_Tst', 'rev', E()) == (12, 'REVIEW_REQUIRED')); json.dump(rows, open(f'{TMP}/rows.json', 'w'))
    check('ACCEPT-reason_required', gate('g03_new_Tst', 'rev', E(reason=''))[0] == 1)
    check('ACCEPT-env_not_for_review', gate('g03_new_Tst', 'rev', env=dict(SATCHAIN_GATE_ACCEPT='g03_confinement')) == (12, 'REVIEW_REQUIRED')); check('ACCEPT-env_not_for_structural', gate('c', 'fail', env=dict(SATCHAIN_GATE_ACCEPT='g03s_copies')) == (1, 'FAIL'))
    class S:
        settings = staticmethod(lambda: dict(g03_classes=dict(explain=[dict(rule='scan57_stream_shift', reason='x')]))); config = staticmethod(lambda: dict(genome=dict(Tst={}))); _expand = staticmethod(lambda p, G=None: p)
    try: GC.gate_setup(S, 'Tst', TMP); ok = False
    except ValueError: ok = True
    check('RETIRED-explain_raises', ok)


if __name__ == '__main__':
    try: main()
    finally: shutil.rmtree(TMP, ignore_errors=True)
    print('ALL PASS' if not FAILS else 'FAILED: ' + ' '.join(FAILS)); sys.exit(1 if FAILS else 0)
