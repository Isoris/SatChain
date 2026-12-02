#!/usr/bin/env python3
"""test_g03_classes.py (lane L20, 2026-12-02): g03_classes.py on small synthetic tables with a known answer. Writes only into a
temporary folder. POS- = a planted difference that must be reported with the stated class / verdict; NEG- = a case in which no
difference (or no explanation) may be reported.
Synthetic genome Tst, FASTA order chr0, chrA, chrB; masked interval chrA:1000-2000. Run ids are renumbered against the baseline.
  chr0  b01 100-700     = r01 same coordinates, period 50 -> 60, other tiles; BEFORE the mask              NEG- rule: stays UNEXPLAINED
  chrA  b02 100-400     = r02 identical tiles                                                              NEG- unchanged, no difference
        b03 1200-1800   no run array, inside the mask                                                      POS- removed, masked_interval
        b04 1500-2400   -> r03 2000-2400 (raw reciprocal overlap 0.44, 1.00 outside the mask)              POS- boundary_modified, masked_interval
        b05 5000-6000   -> r04 5100-6000 (shift +100, scan windows identical)                              POS- boundary_modified, UNEXPLAINED
        b06 8000-8600   = r05, strict, other tiles, same input row                                         POS- tile difference, UNEXPLAINED
        b07 9000-9600   = r06, seeded, other tiles                                                         POS- recorded, ALLOWED_BY_GROUP
        b08 9700-9900   = r07, reduction rows differ, other tiles                                          POS- recorded, ALLOWED_BY_GROUP
  chrB  r08 100-300     no baseline array, scan windows differ                                             POS- new, scan57_stream_shift
        r09 3000-3200   no baseline array, scan windows identical                                          NEG- rule: new, UNEXPLAINED
        b09 5000-5500   no run array, outside the mask, scan windows identical                             POS- removed outside, UNEXPLAINED
        b10 10000-13000 -> r10 10000-11000 + r11 11500-13000                                               POS- split
        b11 20000-21000 + b12 21000-22000 -> r12 20000-22000                                               POS- merged
        b13 30000-30600 = r13, period 100 -> 110 = best lags of the changed scan window, other tiles       POS- input_row_differs -> scan57_stream_shift
        b14 40000-40400 = r14, status DECOMPOSED -> SKIPPED_X in the run                                   POS- status, UNEXPLAINED
        b15 50000-51000 / r15 50800-52500 (reciprocal overlap 0.12)                                        POS- unresolved_overlap
        b16 45000-45600 = r16, period 100 -> 120, scan window changed but its lags are 50 -> 51            NEG- rule: no direct link, UNEXPLAINED
usage: python -B -X utf8 test_g03_classes.py     (exit 0 = every line PASS)"""
import sys, os, csv, tempfile, shutil, collections
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [os.path.join(os.path.dirname(HERE), 'code'), HERE]   # in the tree the module lives in code/
import g03_classes as GC

FAILS = []
def check(name, ok, txt=''):
    print(f'{"PASS" if ok else "FAIL"}  {name}  {txt}', flush=True)
    if not ok: FAILS.append(name)

BASE = [('b01', 'chr0', 100, 700, 50), ('b02', 'chrA', 100, 400, 30), ('b03', 'chrA', 1200, 1800, 30), ('b04', 'chrA', 1500, 2400, 30), ('b05', 'chrA', 5000, 6000, 50),
        ('b06', 'chrA', 8000, 8600, 50), ('b07', 'chrA', 9000, 9600, 50), ('b08', 'chrA', 9700, 9900, 20), ('b09', 'chrB', 5000, 5500, 50), ('b10', 'chrB', 10000, 13000, 100),
        ('b11', 'chrB', 20000, 21000, 100), ('b12', 'chrB', 21000, 22000, 100), ('b13', 'chrB', 30000, 30600, 100), ('b14', 'chrB', 40000, 40400, 40), ('b16', 'chrB', 45000, 45600, 100), ('b15', 'chrB', 50000, 51000, 100)]
RUN = [('r01', 'chr0', 100, 700, 60), ('r02', 'chrA', 100, 400, 30), ('r03', 'chrA', 2000, 2400, 30), ('r04', 'chrA', 5100, 6000, 50), ('r05', 'chrA', 8000, 8600, 50),
       ('r06', 'chrA', 9000, 9600, 50), ('r07', 'chrA', 9700, 9900, 20), ('r08', 'chrB', 100, 300, 20), ('r09', 'chrB', 3000, 3200, 20), ('r10', 'chrB', 10000, 11000, 100),
       ('r11', 'chrB', 11500, 13000, 100), ('r12', 'chrB', 20000, 22000, 100), ('r13', 'chrB', 30000, 30600, 110), ('r14', 'chrB', 40000, 40400, 40), ('r16', 'chrB', 45000, 45600, 120), ('r15', 'chrB', 50800, 52500, 100)]
OFFSET = {'r05': 7, 'r06': 3, 'r07': 5}                      # tile sets shifted against the baseline although the input row is the same
SKIP = {'r14'}                                               # no copies, status SKIPPED_X in the run
CH = ['genomic_start_0based', 'genomic_end']


def write(path, cols, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(cols); w.writerows(rows)


def tiles(aid, c, s, e, per, off=0):
    out = []; p = s + off
    while p + per <= e:
        out.append([aid, c, p, p + per, '+', 'C01', '95.0', per, 'complete']); p += per
    return out


def build(folder, arrays, scan_source, reduction, skip=(), offsets=None):
    cols = ['array_id', 'chrom', 'start_0based', 'end', 'array_length_bp', 'period_mode_bp'] + (['source'] if scan_source else [])
    write(os.path.join(folder, '02_satellite_arrays.tsv'), cols, [[a, c, s, e, e - s, per] + (['scan57_p99.9'] if scan_source else []) for a, c, s, e, per in arrays])
    write(os.path.join(folder, '03_array_status.tsv'), ['array_id', 'status'], [[a, 'SKIPPED_X' if a in skip else 'DECOMPOSED'] for a, *_ in arrays])
    write(os.path.join(folder, '03_unit_reduction.tsv'), ['array_id', 'parent_class', 'decision', 'n_subunits', 'subunit_bp'], reduction)
    cp = []
    for a, c, s, e, per in arrays:
        if a not in skip: cp += tiles(a, c, s, e, per, (offsets or {}).get(a, 0))
    write(os.path.join(folder, '03_monomer_copies.tsv'), ['array_id', 'chrom', 'genomic_start_0based', 'genomic_end', 'strand', 'monomer_class', 'best_alignment_identity', 'observed_length_bp', 'complete_or_truncated'], cp)


def scan(path, changed):
    """changed = {(chrom, window start): best lag written for that window}; such a window also gets another max_excess"""
    rows = []
    for c, L in (('chr0', 4000), ('chrA', 12000), ('chrB', 56000)):
        for s in range(0, L - 1000, 1000):
            ex = '0.2100' if (c, s) in changed else '0.2000'; lag = str(changed.get((c, s), 50))
            rows.append([c, 'small', s, s + 2000, '0.000', ex, lag, '0.1000', '0.3000'])
    write(path, ['chrom', 'scale', 'start', 'end', 'n_frac', 'max_excess', 'best_lag', 'excess_at_2x', 'recur_frac'], rows)


def main():
    tmp = tempfile.mkdtemp(prefix='g03_classes_test_')
    try:
        run = os.path.join(tmp, 'run').replace('\\', '/'); prev = os.path.join(tmp, 'prev').replace('\\', '/'); old = os.path.join(tmp, 'old').replace('\\', '/'); tree = os.path.join(tmp, 'tree').replace('\\', '/')
        for st, sub_run, sub_prev in (('new', 's03_pristine/Tst/new', 'new03_Tst'), ('sat', 's03_pristine/Tst/existing', 'out/pfx_Tst_satellites')):
            build(f'{run}/{sub_run}', RUN, st == 'new', [['r07', 'C01', 'not_reduced_primitive', '2', '10']], SKIP, OFFSET)
            build(f'{prev}/{sub_prev}', BASE, st == 'new', [['b08', 'C01', 'not_reduced_weak', '2', '10']])
        # scan tables: the run scan has other values under r01 (chr0, before the mask), r08 and r13; identical elsewhere
        scan(f'{old}/scan57/scan57_Tst_job0.tsv', {('chrB', 30000): 100}); scan(f'{run}/scan57/scan57_Tst_job0.tsv', {('chr0', 0): 51, ('chrB', 0): 51, ('chrB', 30000): 110, ('chrB', 45000): 51})
        write(f'{run}/seeds/Tst/seeds_rekeyed.tsv', ['array_id', 'unit'], [['r06', 'ACGTACGTAC']])
        # frozen pilot: b02 (reproduced by r02) and b06 (r05 has other tiles)
        pil = f'{prev}/pilot/Tst'
        build(pil, [x for x in BASE if x[0] in ('b02', 'b06')], False, [])
        os.makedirs(f'{tree}/config'); os.makedirs(f'{tmp}/fa')
        open(f'{tmp}/fa/Tst.fa.fai', 'w').write('chr0\t4000\t6\t60\t61\nchrA\t12000\t5000\t60\t61\nchrB\t56000\t20000\t60\t61\n')
        open(f'{tmp}/fa/MASK_INTERVALS_test.bed', 'w').write('chrA\t1000\t2000\tTst_masked\n')
        open(f'{tree}/config/genomes_v102.toml', 'w').write(f'[genome.Tst]\nuse = true\nprefix = "pfx_Tst"\nsource_fasta = "{tmp.replace(chr(92), "/")}/fa/Tst.fa"\nseeds = "{{run}}/seeds/Tst/seeds_rekeyed.tsv"\n'
                                                            f'[genome.Tst.baseline]\nprev_tree = "{prev}"\nold_tree = "{old}"\npilot = "{prev}/pilot"\ncopies_old = 1\ncopies_prev = 100000\nconfbp_old = 1\n')
        mask = GC.load_mask([f'{tmp}/fa/MASK_INTERVALS_test.bed']); order = GC.fasta_order(f'{tmp}/fa/Tst.fa.fai')

        # ---- helpers
        check('NEG-mask_outside', GC.mask_relation(mask, 'chrA', 100, 400) == 'outside' and GC.masked_bp(mask, 'chrB', 1000, 2000) == 0)
        check('POS-mask_inside_partial', GC.mask_relation(mask, 'chrA', 1200, 1800) == 'inside' and GC.mask_relation(mask, 'chrA', 1500, 2400) == 'partial' and GC.clip(mask, 'chrA', 1500, 2400) == [(2000, 2400)])

        # ---- classes
        ex = GC.Explainer(mask, GC.RULES, order, f'{run}/scan57/scan57_Tst_job0.tsv', f'{old}/scan57/scan57_Tst_job0.tsv')
        res = GC.compare_set('Tst', 'new', f'{run}/s03_pristine/Tst/new', f'{prev}/new03_Tst', mask, {'r06'}, None, pil, ex)
        R = {r['array_id_run']: r for r in res['rows'] if r['row_of'] in ('both', 'run')}; Bq = {r['array_id_baseline']: r for r in res['rows'] if r['row_of'] == 'baseline'}
        D = collections.defaultdict(list)
        for d in res['diffs']: D[(d['kind'], d['array_id_run'] or d['array_id_baseline'])].append(d)
        one = lambda k, a: D[(k, a)][0] if len(D[(k, a)]) == 1 else {}
        check('NEG-unchanged_identical', R['r02']['class'] == 'unchanged' and R['r02']['array_id_baseline'] == 'b02' and R['r02']['verdict'] == 'NO_DIFFERENCE' and R['r02']['identical_tiles'] == 1, 'r02 = b02 although the id differs')
        check('POS-class_counts_run', dict(res['counts']) == {'unchanged': 8, 'boundary_modified': 2, 'new': 2, 'split': 2, 'merged': 1, 'unresolved_overlap': 1}, str(dict(res['counts'])))
        check('POS-class_counts_baseline', dict(res['counts_base']) == {'removed': 2, 'split': 1, 'merged': 2}, str(dict(res['counts_base'])))
        check('POS-one_row_per_array', len(res['rows']) == len(RUN) + 5 and res['id_changed'] == 8, f"{len(res['rows'])} rows for {len(RUN)} run arrays + 5 baseline arrays without a one-to-one counterpart")
        check('POS-removed_in_mask', Bq['b03']['class'] == 'removed' and Bq['b03']['mask_relation'] == 'inside' and one('class:removed', 'b03').get('rule') == 'masked_interval' and one('class:removed', 'b03').get('verdict') == 'EXPLAINED')
        check('POS-removed_outside_mask', Bq['b09']['class'] == 'removed' and Bq['b09']['mask_relation'] == 'outside' and one('class:removed', 'b09').get('verdict') == 'UNEXPLAINED')
        r = R['r03']
        check('POS-boundary_cut_by_mask', r['class'] == 'boundary_modified' and r['array_id_baseline'] == 'b04' and r['shift_start_bp'] == 500 and r['shift_end_bp'] == 0 and r['reciprocal_overlap'] == '0.444' and r['reciprocal_overlap_outside_mask'] == '1.000'
              and one('class:boundary_modified', 'r03').get('rule') == 'masked_interval', f"shift {r['shift_start_bp']}/{r['shift_end_bp']} reciprocal {r['reciprocal_overlap']} -> {r['reciprocal_overlap_outside_mask']}")
        r = R['r04']
        check('POS-boundary_shift', r['class'] == 'boundary_modified' and r['array_id_baseline'] == 'b05' and r['shift_start_bp'] == 100 and r['baseline_bp_in_mask'] == 0 and one('class:boundary_modified', 'r04').get('verdict') == 'UNEXPLAINED')
        t = one('tiles', 'r04')
        check('POS-boundary_tiles_common_interval', 'shared 18, only baseline 0, only run 0' in t.get('detail', '') and t.get('verdict') == 'UNEXPLAINED', t.get('detail', ''))
        check('POS-new_explained_by_windows', R['r08']['class'] == 'new' and one('class:new', 'r08').get('rule') == 'scan57_stream_shift' and one('class:new', 'r08').get('verdict') == 'EXPLAINED')
        check('NEG-new_windows_identical', R['r09']['class'] == 'new' and one('class:new', 'r09').get('verdict') == 'UNEXPLAINED')
        check('POS-split', R['r10']['class'] == 'split' and R['r11']['class'] == 'split' and Bq['b10']['class'] == 'split' and Bq['b10']['array_id_run'] == 'r10,r11' and R['r10']['array_id_baseline'] == 'b10')
        check('POS-merged', R['r12']['class'] == 'merged' and R['r12']['array_id_baseline'] == 'b11,b12' and Bq['b11']['class'] == 'merged' and Bq['b12']['class'] == 'merged')
        check('POS-unresolved_overlap', R['r15']['class'] == 'unresolved_overlap' and R['r15']['reciprocal_overlap'] == '0.118' and one('class:unresolved_overlap', 'r15').get('verdict') == 'UNEXPLAINED')
        check('POS-tile_difference_strict', R['r05']['group'] == 'strict' and R['r05']['identical_tiles'] == 0 and one('tiles', 'r05').get('verdict') == 'UNEXPLAINED')
        check('POS-tile_difference_seeded', R['r06']['group'] == 'seeded' and one('tiles', 'r06').get('verdict') == 'ALLOWED_BY_GROUP')
        check('POS-tile_difference_decision_changed', R['r07']['group'] == 'decision_changed' and one('tiles', 'r07').get('verdict') == 'ALLOWED_BY_GROUP')
        check('POS-input_row_explained_after_mask', one('input02:period_mode_bp', 'r13').get('rule') == 'scan57_stream_shift' and one('tiles', 'r13').get('rule') == 'input_row_differs -> scan57_stream_shift' and one('tiles', 'r13').get('verdict') == 'EXPLAINED')
        check('NEG-period_not_a_window_lag_unexplained', one('input02:period_mode_bp', 'r16').get('verdict') == 'UNEXPLAINED' and one('tiles', 'r16').get('verdict') == 'UNEXPLAINED', 'after the mask and with a changed window, but the periods 100 / 120 are not the best lags of a changed window')
        check('NEG-input_row_before_mask_unexplained', one('input02:period_mode_bp', 'r01').get('verdict') == 'UNEXPLAINED' and one('tiles', 'r01').get('verdict') == 'UNEXPLAINED', 'chr0 is scanned before the masked interval: the rule may not apply although its windows differ')
        check('POS-status', one('status', 'r14').get('verdict') == 'UNEXPLAINED' and 'SKIPPED_X' in one('status', 'r14').get('detail', ''))
        p = one('pilot', 'r05')
        check('POS-pilot_by_coordinates', [(a, x, ok) for a, x, c, s, e, ok in res['pilot']] == [('b02', 'r02', True), ('b06', 'r05', False)] and p.get('verdict') == 'UNEXPLAINED', str([(a, x, ok) for a, x, c, s, e, ok in res['pilot']]))
        ck = res['checks']
        check('POS-checks_fail', [k for k, v in ck.items() if not v[0]] == ['g03_input02', 'g03_status_vs_prev', 'g03_confinement', 'g03_pilot_frozen2'] and ck['g03_applied_le_prev'][0], str({k: v[0] for k, v in ck.items()}))
        n_un = sum(1 for d in res['diffs'] if d['verdict'] == 'UNEXPLAINED')
        got = sorted((d['kind'], d['array_id_run'] or d['array_id_baseline']) for d in res['diffs'] if d['verdict'] == 'UNEXPLAINED')
        want = sorted([('class:removed', 'b09'), ('class:boundary_modified', 'r04'), ('tiles', 'r04'), ('tiles', 'r05'), ('class:new', 'r09'), ('class:unresolved_overlap', 'r15'), ('input02:period_mode_bp', 'r01'), ('tiles', 'r01'),
                       ('status', 'r14'), ('tiles', 'r14'), ('pilot', 'r05'), ('input02:period_mode_bp', 'r16'), ('tiles', 'r16'), ('class:split', 'r10'), ('class:split', 'r11'), ('class:split', 'r10,r11'), ('class:merged', 'r12'), ('class:merged', 'r12'), ('class:merged', 'r12')])
        check('POS-unexplained_rows_exact', got == want, f'{n_un} UNEXPLAINED of {len(res["diffs"])} differences; split and merged groups with identical scan windows stay UNEXPLAINED')
        check('POS-explained_rows_exact', sorted((d['kind'], d['array_id_run'] or d['array_id_baseline'], d['verdict']) for d in res['diffs'] if d['verdict'] != 'UNEXPLAINED') == sorted([('class:removed', 'b03', 'EXPLAINED'),
              ('class:boundary_modified', 'r03', 'EXPLAINED'), ('tiles', 'r03', 'EXPLAINED'), ('class:new', 'r08', 'EXPLAINED'), ('input02:period_mode_bp', 'r13', 'EXPLAINED'), ('tiles', 'r13', 'EXPLAINED'),
              ('tiles', 'r06', 'ALLOWED_BY_GROUP'), ('tiles', 'r07', 'ALLOWED_BY_GROUP')]))

        # ---- the stream rule switched off, and the main set (no scan source): nothing is explained by it
        ex2 = GC.Explainer(mask, [x for x in GC.RULES if x != 'scan57_stream_shift'], order, f'{run}/scan57/scan57_Tst_job0.tsv', f'{old}/scan57/scan57_Tst_job0.tsv')
        res2 = GC.compare_set('Tst', 'new', f'{run}/s03_pristine/Tst/new', f'{prev}/new03_Tst', mask, {'r06'}, None, None, ex2)
        check('NEG-rule_off', not any(d['rule'].endswith('scan57_stream_shift') for d in res2['diffs']) and sum(1 for d in res2['diffs'] if d['verdict'] == 'UNEXPLAINED') == n_un - 1 + 3, 'r08, r13 input + tiles become UNEXPLAINED (pilot not given here)')
        res3 = GC.compare_set('Tst', 'sat', f'{run}/s03_pristine/Tst/existing', f'{prev}/out/pfx_Tst_satellites', mask, {'r06'}, None, pil, ex)
        check('NEG-rule_not_for_main_set', not any(d['rule'].endswith('scan57_stream_shift') for d in res3['diffs']) and dict(res3['counts']) == dict(res['counts']), 'a set whose 02 rows do not come from scan 57')

        # ---- no difference at all: baseline against itself under other ids
        same = os.path.join(tmp, 'same'); build(same, [('x' + a[1:],) + tuple(rest) for a, *rest in BASE], True, [['x08', 'C01', 'not_reduced_weak', '2', '10']])
        res4 = GC.compare_set('Tst', 'new', same, f'{prev}/new03_Tst', mask, set(), None, None, ex)
        check('NEG-renumbered_copy_of_the_baseline', not res4['diffs'] and all(v[0] for v in res4['checks'].values()) and res4['counts']['unchanged'] == len(BASE) and res4['id_changed'] == len(BASE), f'{len(res4["diffs"])} differences, every array unchanged, every id changed')

        # ---- the same functions as the gate (read-only import of the frozen tree, skipped when the tree is not there)
        try:
            sys.path.insert(0, 'F:/data/SatChain/code'); import gates_v50 as GV
            p = f'{run}/s03_pristine/Tst/new/03_monomer_copies.tsv'; a = GC.scan_copies(p); b = GV.scan_copies(p)
            check('POS-same_hash_as_gates_v50', dict(a[0]) == dict(b[0]) and a[1] == b[1] and a[2] == b[2] and a[3] == b[3] and GC.red_sig(f'{run}/s03_pristine/Tst/new/03_unit_reduction.tsv') == GV.red_sig(f'{run}/s03_pristine/Tst/new/03_unit_reduction.tsv') and GC.TILE == GV.TILE)
        except Exception as e: print(f'SKIP  POS-same_hash_as_gates_v50  gates_v50 not importable here ({e!r})')

        # ---- command line with the paths resolved from a config
        outd = os.path.join(tmp, 'RESULTS')
        rc = GC.main(['--tree', tree, '--run-root', run, '--out', outd, '--date', 'TEST'])
        files = sorted(os.listdir(outd)); txt = open(os.path.join(outd, 'G03_CLASSES_summary_TEST.txt'), encoding='utf-8').read()
        nd = sum(1 for _ in open(os.path.join(outd, 'G03_DIFFERENCES_TEST.tsv'))) - 1
        check('POS-cli_outputs', rc == 1 and files == ['G03_CLASSES_Tst_new_TEST.tsv', 'G03_CLASSES_Tst_sat_TEST.tsv', 'G03_CLASSES_summary_TEST.txt', 'G03_DIFFERENCES_TEST.tsv'] and 'Tst new FAIL' in txt and nd == len(res['diffs']) - 1 + len(res3['diffs']) and 'Tst new UNEXPLAINED 18' in txt, f'exit {rc}; {files}; {nd} difference rows (new set without the pilot row); the main set, whose changes are unexplained, explains nothing in the new set')
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print(f'\n{"ALL PASS" if not FAILS else "FAILED: " + " ".join(FAILS)}')
    return 1 if FAILS else 0


if __name__ == '__main__':
    sys.exit(main())
