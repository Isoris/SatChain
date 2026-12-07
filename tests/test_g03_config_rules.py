#!/usr/bin/env python3
"""test_g03_config_rules.py (2026-12-04, lane WL45 L01; author decision of 4 Dec 2026: "option 1"; round 2 the same day: the conditions
F1-F4 of the independent verifier, lane WL45 L02; round 3: the author decisions WL45.G03 SEEDED_REDUCTION and LAIDOVER_STRUCTURAL; round 4: N1-N4 of the second verifier): code/g03_config_rules.py on synthetic
tables: the group tracts, the rules tracts / tracts_masked, the pilot items. POS = the rule must hold, NEG = it must not, CTRL = a
reproducibility fault must still FAIL, SAME = without a definition difference the result of g03_classes.py is returned as it is.
The expected run tiles are written by hand (not with the module's own splice). Writes only a temporary folder.
usage: python -B -X utf8 tests/test_g03_config_rules.py     (exit 0 = every line PASS)"""
import sys, os, csv, shutil, tempfile
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.join(os.path.dirname(HERE), 'code'); sys.path.insert(0, CODE)
import g03_classes as GC, g03_config_rules as GR
FAILS = []
def check(name, ok, txt=''):
    print(f'{"PASS" if ok else "FAIL"}  {name}  {txt}', flush=True)
    if not ok: FAILS.append(name)
LEN = {'chrB': 1000000}; TMP = tempfile.mkdtemp(prefix='g03_cfg_rules_')
MD5 = 'FROZEN:\n' + 'a' * 32 + ' *03_monomer_copies.py\n' + 'b' * 32 + ' *seedfix.py\n' + 'c' * 32 + ' *56_path_hmm.py\n'
SW = 'CONFIG=T\nSATCHAIN_TRACTS=1\nSATCHAIN_SEED_ADMIT=tested\nSATCHAIN_TRACT_MASK_MIN_SHARE=0.05\nSATCHAIN_SEED_UNITS=/x/seeds.tsv\nSEED_MD5=' + 'e' * 32 + '\nOPTIONS=--min-array-bp 300\n' + MD5
TC = ['tract_regions', 'tract_region_bp', 'tract_tiles', 'interruption_tiles', 'tracts_outside_regions', 'sd_tiles_dropped_in_regions', 'sd_tiles_trimmed_at_regions']


def write(p, cols, rows):
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(cols); w.writerows(rows)


def per_tiles(s, e, per, cls='C01', off=0): return [(p, p + per, '+', cls) for p in range(s + off, e - per + 1, per)]


def build(d, arrays, tiles=None, tract=None, red=(), tract_cols=False, seed_cols=False, status=None, seedacc=None):
    """arrays = [(id, chrom, start, end, period)]; tiles = {id: [(start, end, strand, class)]} (default: one C01 tile per period);
    tract = {id: (regions, region bp, T tiles, I tiles, dropped, cut)}"""
    tiles, tract, status = tiles or {}, tract or {}, status or {}
    write(f'{d}/02_satellite_arrays.tsv', ['array_id', 'chrom', 'start_0based', 'end', 'array_length_bp', 'period_mode_bp'], [[a, c, s, e, e - s, per] for a, c, s, e, per in arrays])
    cols = ['array_id', 'status'] + (TC if tract_cols else []) + (['seeds_tested', 'seeds_accepted'] if seed_cols else []); st = []
    for a, *_ in arrays:
        t = tract.get(a, (0, 0, 0, 0, 0, 0)); st.append([a, status.get(a, 'DECOMPOSED')] + ([t[0], t[1], t[2], t[3], 0, t[4], t[5]] if tract_cols else []) + ([1, (seedacc or {}).get(a, 'none')] if seed_cols else []))
    write(f'{d}/03_array_status.tsv', cols, st)
    write(f'{d}/03_unit_reduction.tsv', ['array_id', 'parent_class', 'decision', 'n_subunits', 'subunit_bp'], list(red))
    cp, cons = [], set()
    for a, c, s, e, per in arrays:
        for i, (x, y, sd, k) in enumerate(tiles.get(a, per_tiles(s, e, per)), 1): cp.append([a, c, x, y, sd, k, '95.0', y - x, 'complete', i]); cons.add((a, k))
    write(f'{d}/03_array_consensus.tsv', ['array_id', 'monomer_class'], sorted(cons))
    write(f'{d}/03_monomer_copies.tsv', ['array_id', 'chrom', 'genomic_start_0based', 'genomic_end', 'strand', 'monomer_class', 'best_alignment_identity', 'observed_length_bp', 'complete_or_truncated', 'monomer_index'], cp)


N = [0]
def run(base, runa, sw=SW, seeds=(), pilot=None, rerun=(), mod=GR, **kw):
    N[0] += 1; d = f'{TMP}/c{N[0]}'
    build(f'{d}/b', base, **{k[2:]: v for k, v in kw.items() if k.startswith('b_')}); build(f'{d}/r', runa, **{k: v for k, v in kw.items() if not k.startswith('b_')})
    if mod is GC: return GC.compare_set('Tst', 'sat', f'{d}/r', f'{d}/b', {}, set(seeds), pilot, None, LEN, 300)
    return GR.compare_set('Tst', 'sat', f'{d}/r', f'{d}/b', {}, set(seeds), pilot, None, LEN, 300, sw=sw, pilot_rerun=list(rerun))
V = lambda r, i: [(d['kind'], d['group'], d['rule'], d['verdict']) for d in r['diffs'] if d['array_id_run'] == i]
ST = lambda r, k: r['structural'].get(k, (None, ''))[0]

# ---- the arrays: k01 control without tract regions; a10 = 10 kb, period 100 (100 tiles); m20 = 1 kb, period 100 (10 tiles)
K = ('k01', 'chrB', 1000, 1600, 50); A = ('a10', 'chrB', 100000, 110000, 100); M = ('m20', 'chrB', 200000, 201000, 100)
# a10: region 101230-101345 = T 101230-101290, I 101290-101300, T 101300-101345 (115 bp = 1.15 % of the array: laid over).
#      by hand: tile 101200-101300 is 70 % inside -> dropped; tile 101300-101400 is 45 % inside -> cut to 101345-101400; every other tile stays
TI = [(101230, 101290, '+', 'T01'), (101290, 101300, '+', 'I00'), (101300, 101345, "-", 'T01')]
A_RUN = sorted([t for t in per_tiles(100000, 110000, 100) if t[0] not in (101200, 101300)] + [(101345, 101400, '+', 'C01')] + TI)
A_TR = (1, 115, 2, 1, 1, 1)
# m20: region 200300-200400 = one T tile (100 bp = 10 % of the array: masked before the decomposition); the run tiling is another one
M_RUN = sorted([(200000, 200150, '+', 'C02'), (200150, 200300, '+', 'C02'), (200400, 200550, '-', 'C02'), (200550, 200700, '+', 'C02'), (200700, 200850, '+', 'C02'), (200850, 201000, '+', 'C02'), (200300, 200400, '+', 'T01')])
M_TR = (1, 100, 1, 0, 1, 0)


def main():
    B = [K, A, M]
    # ---- SAME: no definition difference -> g03_classes as it is
    for nm, kw in (('identical', {}), ('strict_fault', dict(tiles={'k01': per_tiles(1000, 1600, 50, off=7)})), ('seeded', dict(tiles={'k01': per_tiles(1000, 1600, 50, 'D01')}, seeds={'k01'}))):
        N0 = N[0]; r0 = run(B, B, mod=GC, **kw); N[0] = N0; r1 = run(B, B, **kw)
        check(f'SAME-{nm}', (r0['state'], r0['digest'], dict(r0['structural']), dict(r0['checks']), r0['diffs'], r0['arrays'], dict(r0['tiles'])) == (r1['state'], r1['digest'], dict(r1['structural']), dict(r1['checks']), r1['diffs'], r1['arrays'], dict(r1['tiles'])) and not r1['tract_tests'], r1['state'])
    # ---- POS: regions laid over the tiling, exact prediction
    r = run(B, B, tiles={'a10': A_RUN}, tract={'a10': A_TR}, tract_cols=True)
    check('POS-laid_over_exact', r['state'] == 'PASS_WITH_WARNINGS' and V(r, 'a10') == [('tiles', 'tracts', 'tracts', 'EXPLAINED')] and ST(r, 'g03s_reproducible') and 'tested 2;' in r['structural']['g03s_reproducible'][1] and ST(r, 'g03s_reproducible_tracts') is True and 'identical input fields) 1, put through the test (a)-(d) 1;' in r['structural']['g03s_reproducible_tracts'][1], str(V(r, 'a10')) + r['structural']['g03s_reproducible'][1][:90])
    check('POS-group_tracts_bookkeeping', r['tiles'][('tracts', False)] == 1 and r['tiles'][('strict', True)] == 2 and r['tiles'][('strict', False)] == 0 and [t[1] for t in r['arrays'] if t[0] == 'a10'] == ['tracts'] and r['copies_delta'].get('tracts') == 2 and r['copies_delta'].get('strict') == 0, str(dict(r['tiles'])) + str(r['copies_delta']))
    # round 4, N1 (verifier case A1): the status row claims a laid-over region, the run tiles are the baseline tiles (no T / I tile)
    r = run(B, B, tract={'a10': A_TR}, tract_cols=True); it = r['structural']['g03s_reproducible_tracts']
    check('STRUCT-status_claims_regions_tiles_equal_baseline', r['state'] == 'FAIL' and it[0] is False and 'a10=a10 part (a)' in it[1] and 'put through the test (a)-(d) 1;' in it[1] and not V(r, 'a10') and [t['verdict'] for t in r['tract_tests']] == ['FAIL'], it[1][:300])
    b0 = run(B, B, mod=GC, tiles={'a10': A_RUN}, tract={'a10': A_TR}, tract_cols=True); check('CTRL-g03_classes_alone_fails_here', b0['state'] == 'FAIL' and not ST(b0, 'g03s_reproducible'))
    # ---- NEG: the laid-over test must not hold
    far = [t for t in A_RUN if t[0] != 105000] + [(105000, 105093, '+', 'C01')]
    for nm, tl, tr_, part in (('a_fault_far_from_the_region', far, A_TR, '(c)'), ('tile_dropped_that_should_be_cut', [t for t in A_RUN if t[0] != 101345], (1, 115, 2, 1, 2, 0), '(c)'),
                              ('cut_piece_with_another_class', [t for t in A_RUN if t[0] != 101345] + [(101345, 101400, '+', 'C09')], A_TR, '(c)'),
                              ('status_counts_other_than_the_tiles', A_RUN, (2, 115, 2, 1, 1, 1), '(a)'), ('tile_left_inside_a_region', A_RUN + [(101200, 101300, '+', 'C01')], A_TR, '(b)'),
                              ('dropped_count_other_than_status', A_RUN, (1, 115, 2, 1, 3, 1), '(d)')):
        r = run(B, B, tiles={'a10': tl}, tract={'a10': tr_}, tract_cols=True); v = V(r, 'a10'); d = [x for x in r['diffs'] if x['array_id_run'] == 'a10']
        it = r['structural']['g03s_reproducible_tracts']      # round 3: a laid-over former strict array that fails the exact test is a structural FAIL, no review row
        check(f'STRUCT-{nm}', r['state'] == 'FAIL' and it[0] is False and f'a10=a10 part {part}' in it[1] and not d and not r['review'] and ST(r, 'g03s_reproducible') and [t['verdict'] for t in r['tract_tests']] == ['FAIL'], it[1][:260])
        r = run(B, B, tiles={'a10': tl}, tract={'a10': tr_}, tract_cols=True, seeds={'a10'}); v = V(r, 'a10')      # the same fault in an array that was never strict stays a review row
        check(f'NEG-{nm}', r['state'] == 'REVIEW_REQUIRED' and v == [('tiles', 'seeded', 'none', 'UNEXPLAINED')] and part in [x for x in r['diffs'] if x['array_id_run'] == 'a10'][0]['explanation'] and ST(r, 'g03s_reproducible_tracts') is True, str(v))
    r = run(B, B, tiles={'a10': A_RUN}, tract={'a10': A_TR}, tract_cols=True, sw=SW.replace('SATCHAIN_TRACT_MASK_MIN_SHARE=0.05\n', ''))
    check('NEG-share_switch_not_recorded', r['state'] == 'REVIEW_REQUIRED' and V(r, 'a10') == [('tiles', 'tracts', 'none', 'UNEXPLAINED')])
    # ---- masked before the decomposition
    r = run(B, B, tiles={'m20': M_RUN}, tract={'m20': M_TR}, tract_cols=True); d = [x for x in r['diffs'] if x['array_id_run'] == 'm20']
    check('POS-masked', r['state'] == 'PASS_WITH_WARNINGS' and V(r, 'm20') == [('tiles', 'tracts', 'tracts_masked', 'EXPLAINED')] and 'NOT TESTED' in d[0]['explanation'], str(V(r, 'm20')))
    r = run(B, B, tiles={'m20': M_RUN}, tract={'m20': (1, 100, 2, 0, 1, 0)}, tract_cols=True); check('NEG-masked_status_counts', r['state'] == 'REVIEW_REQUIRED' and V(r, 'm20') == [('tiles', 'tracts', 'none', 'UNEXPLAINED')])
    r = run(B, B, tiles={'m20': M_RUN + [(200350, 200380, '+', 'C02')]}, tract={'m20': M_TR}, tract_cols=True); check('NEG-masked_tile_inside_a_region', r['state'] == 'REVIEW_REQUIRED' and V(r, 'm20') == [('tiles', 'tracts', 'none', 'UNEXPLAINED')])
    # the same tiling with a region below the share is laid over: the other tiling is then NOT explained
    M5 = ('m20', 'chrB', 200000, 203000, 100); r = run([K, A, M5], [K, A, M5], tiles={'m20': M_RUN}, tract={'m20': M_TR}, tract_cols=True)
    check('STRUCT-other_tiling_below_the_share', r['state'] == 'FAIL' and ST(r, 'g03s_reproducible_tracts') is False and not V(r, 'm20'), r['structural']['g03s_reproducible_tracts'][1][:200])
    r = run(B, B, tiles={'m20': M_RUN}, tract={'m20': M_TR}, tract_cols=True, status={'m20': 'DECOMPOSED'}, b_status={'m20': 'SKIPPED_FEWER_THAN_THREE_PERIODS'}, b_tiles={'m20': []})
    check('NEG-status_change_of_a_tract_array', r['state'] == 'REVIEW_REQUIRED' and ('status', 'tracts', 'none', 'UNEXPLAINED') in V(r, 'm20'), str(V(r, 'm20')))
    # ---- CTRL: a reproducibility fault in an array WITHOUT tract regions still FAILS, next to explained tract arrays
    r = run(B, B, tiles={'a10': A_RUN, 'm20': M_RUN, 'k01': per_tiles(1000, 1600, 50, off=7)}, tract={'a10': A_TR, 'm20': M_TR}, tract_cols=True)
    check('CTRL-strict_fault_still_FAIL', r['state'] == 'FAIL' and not ST(r, 'g03s_reproducible') and 'k01=k01' in r['structural']['g03s_reproducible'][1] and 'a10=' not in r['structural']['g03s_reproducible'][1], r['structural']['g03s_reproducible'][1][:130])
    # ---- CTRL: the baseline ran WITH the tract scan too -> no array leaves strict; a difference is a FAIL, identity a PASS
    kw = dict(tiles={'a10': A_RUN}, tract={'a10': A_TR}, tract_cols=True, b_tract={'a10': A_TR}, b_tract_cols=True)
    r = run(B, B, b_tiles={'a10': A_RUN}, **kw); check('CTRL-same_definition_identical_PASS', r['state'] == 'PASS' and not r['tract_tests'])
    r = run(B, B, b_tiles={'a10': far}, **kw); check('CTRL-same_definition_difference_FAIL', r['state'] == 'FAIL' and not ST(r, 'g03s_reproducible') and not r['tract_tests'])
    # ---- one explanation per difference: seeding and reduction keep theirs; a seeded array without a seed class gets the tract test
    D_RUN = sorted([(p, p + 100, '+', 'D01') for p in range(100000, 110000, 100) if p not in (101200, 101300)] + [(101345, 101400, '+', 'D01')] + TI)
    r = run(B, B, tiles={'a10': D_RUN}, tract={'a10': A_TR}, tract_cols=True, seeds={'a10'}); check('ONE-seeding_keeps_its_explanation', V(r, 'a10') == [('tiles', 'seeded', 'seeding', 'EXPLAINED')] and not r['tract_tests'], str(V(r, 'a10')))
    r = run(B, B, tiles={'a10': A_RUN}, tract={'a10': A_TR}, tract_cols=True, seeds={'a10'}); check('ONE-seeded_without_seed_class_laid_over', V(r, 'a10') == [('tiles', 'seeded', 'tracts', 'EXPLAINED')] and r['state'] == 'PASS_WITH_WARNINGS', str(V(r, 'a10')))
    r = run(B, B, tiles={'a10': far}, tract={'a10': A_TR}, tract_cols=True, seeds={'a10'}); check('ONE-seeded_without_seed_class_fault', V(r, 'a10') == [('tiles', 'seeded', 'none', 'UNEXPLAINED')] and 'seed class' in [x for x in r['diffs'] if x['array_id_run'] == 'a10'][0]['explanation'])
    r = run(B, B, tiles={'a10': far}, tract={'a10': A_TR}, tract_cols=True, b_red=[['a10', 'C01', 'applied', 2, 50]]); check('ONE-reduction_keeps_its_explanation', V(r, 'a10') == [('tiles', 'decision_changed', 'reduction', 'EXPLAINED')] and not r['tract_tests'], str(V(r, 'a10')))
    r = run(B, B, tiles={'a10': A_RUN}, tract={'a10': A_TR}, tract_cols=True, red=[['a10', 'C01', 'not_reduced_primitive', 2, 50]], b_red=[['a10', 'C01', 'not_reduced_weak', 2, 50]])
    check('ONE-reduction_label_only_laid_over', V(r, 'a10') == [('tiles', 'decision_changed', 'tracts', 'EXPLAINED')], str(V(r, 'a10')))
    # ---- digest covers the rows that stay UNEXPLAINED
    r = run(B, B, tiles={'a10': far, 'm20': M_RUN}, tract={'a10': A_TR, 'm20': M_TR}, tract_cols=True, seeds={'a10'}); check('DIGEST-review_rows', len(r['review']) == 1 and r['digest'] == GC.review_digest(r['review']) and r['checks']['g03_confinement'][1].endswith('2; UNEXPLAINED 1'), r['checks']['g03_confinement'][1])
    # ---- pilot: frozen pilot (no tract scan, no tested seeds) = the baseline tiles of a10 / k01
    LOG = '    step-03 switches: SATCHAIN_TRACTS=1 SATCHAIN_SEED_ADMIT=tested SATCHAIN_TRACT_MASK_MIN_SHARE=0.05\n'
    def folder(name, arrays, tiles=None, md5=MD5, log=LOG, red=(), settings="    settings: {'POOL_LOW': False, 'KMER_RESCUE': 'all'}\n", hits=0, extra=''):
        """hits = sd_cache_hits written into 03_profile.tsv (None: no profile); extra = more log lines"""
        d = f'{TMP}/{name}'; build(d, arrays, tiles=tiles, red=red)
        if md5 is not None: open(f'{d}/CODE_MD5.txt', 'w').write('\n'.join(l.replace(' *', '  ') for l in md5.splitlines()[1:3]) + '\n')
        if log is not None: open(f'{d}/03.log', 'w').write(settings + log + extra)
        if hits is not None: write(f'{d}/03_profile.tsv', ['array_id', 'array_bp', 'operation', 'wall_s', 'sd_calls', 'sd_wall_s', 'dp_wall_s', 'sd_cache_hits'], [[a[0], a[3] - a[2], 'seed', 1, 5, 1, 1, hits] for a in arrays])
        return d
    PA = ('p_a', 'chrB', 100000, 110000, 100); PK = ('p_k', 'chrB', 1000, 1600, 50); fz = f'{TMP}/frozen'; build(fz, [PA, PK])
    kw = dict(tiles={'a10': A_RUN}, tract={'a10': A_TR}, tract_cols=True, pilot=fz)
    b0 = run(B, B, mod=GC, **kw); check('CTRL-g03_classes_alone_fails_the_pilot', not ST(b0, 'g03_pilot_frozen2'))
    r = run(B, B, **kw); t = r['structural'].get('g03_pilot_frozen2', (None, ''))[1]
    check('PILOT-tract_array_not_comparable', ST(r, 'g03_pilot_frozen2') is True and 'p_k = k01 reproduces' in t and 'NOT COMPARABLE {definition}' in t and 'p_a = a10' in t.split('NOT COMPARABLE')[1] and 'NONE' in t, t[:200])
    t = r['structural'].get('g03_pilot_rerun', (None, ''))[1]      # F3: no folder listed, a frozen array without a verdict -> FAIL, not INFO only
    check('PILOT-not_comparable_without_rerun_is_FAIL', ST(r, 'g03_pilot_rerun') is False and r['state'] == 'FAIL' and 'p_a = a10' in t and 'no folder is listed' in t, t[:200])
    r = run(B, B, **dict(kw, tiles={'a10': A_RUN, 'k01': per_tiles(1000, 1600, 50, off=7)})); check('PILOT-comparable_array_still_FAILS', ST(r, 'g03_pilot_frozen2') is False and r['state'] == 'FAIL')
    fz1 = f'{TMP}/frozen1'; build(fz1, [PA]); r = run(B, B, **dict(kw, pilot=fz1)); check('PILOT-nothing_comparable_is_INFO_not_PASS', 'g03_pilot_frozen2' not in r['structural'] and any(i == 'g03_pilot_frozen2' for i, _ in r['info']) and ST(r, 'g03_pilot_rerun') is False)
    r = run(B, B, pilot=fz, seeds={'k01'}); t = r['structural']['g03_pilot_frozen2'][1]; check('PILOT-seed_units_under_tested_admission_not_comparable', 'p_k = k01' in t.split('NOT COMPARABLE')[-1] and 'p_a = a10 reproduces' in t, t[:160])
    r = run(B, B, pilot=fz, seeds={'k01'}, sw=SW.replace('=tested', '=direct')); check('PILOT-seed_units_direct_comparable', 'NOT COMPARABLE' not in r['structural']['g03_pilot_frozen2'][1] and ST(r, 'g03_pilot_frozen2') is True)
    # ---- pilot rerun control
    L = ('L_a', 'chrB', 100000, 110000, 100); ok = folder('rr_ok', [L], {'L_a': A_RUN}); r = run(B, B, rerun=[ok], **kw); t = r['structural']['g03_pilot_frozen2'][1]
    check('RERUN-reproduces', ST(r, 'g03_pilot_rerun') is True and 'L_a = a10 reproduces' in r['structural']['g03_pilot_rerun'][1] and 'rerun control: reproduces rr_ok/L_a' in t and r['state'] == 'PASS_WITH_WARNINGS', r['structural']['g03_pilot_rerun'][1][:160])
    r = run(B, B, rerun=[folder('rr_tile', [L], {'L_a': far})], **kw); check('RERUN-other_tiles_FAIL', ST(r, 'g03_pilot_rerun') is False and 'tiles differ' in r['structural']['g03_pilot_rerun'][1] and r['state'] == 'FAIL')
    r = run(B, B, rerun=[folder('rr_red', [L], {'L_a': A_RUN}, red=[['L_a', 'C01', 'applied', 2, 50]])], **kw); check('RERUN-other_reduction_rows_FAIL', ST(r, 'g03_pilot_rerun') is False and 'reduction rows differ' in r['structural']['g03_pilot_rerun'][1])
    r = run(B, B, rerun=[folder('rr_md5', [L], {'L_a': A_RUN}, md5=MD5.replace('a' * 32, 'd' * 32))], **kw); check('RERUN-other_code_md5_FAIL', ST(r, 'g03_pilot_rerun') is False and 'DIFFERENT' in r['structural']['g03_pilot_rerun'][1] and 'no array compared' in r['structural']['g03_pilot_rerun'][1])
    r = run(B, B, rerun=[folder('rr_sw', [L], {'L_a': A_RUN}, log='    step-03 switches: SATCHAIN_TRACTS=1 SATCHAIN_SEED_ADMIT=direct SATCHAIN_TRACT_MASK_MIN_SHARE=0.05\n')], **kw); check('RERUN-other_switch_FAIL', ST(r, 'g03_pilot_rerun') is False)
    r = run(B, B, rerun=[folder('rr_nolog', [L], {'L_a': A_RUN}, log='    nothing\n')], **kw); check('RERUN-switches_not_recorded_FAIL', ST(r, 'g03_pilot_rerun') is False)
    r = run(B, B, rerun=[f'{TMP}/absent'], **kw); check('RERUN-folder_missing_FAIL', ST(r, 'g03_pilot_rerun') is False and 'folder missing' in r['structural']['g03_pilot_rerun'][1])
    r = run(B, B, rerun=[folder('rr_coord', [('L_z', 'chrB', 500000, 501000, 100)])], **kw); check('RERUN-no_run_array_FAIL', ST(r, 'g03_pilot_rerun') is False and 'no run array' in r['structural']['g03_pilot_rerun'][1])
    # ---- round 2 (verifier F3 / F4): the folder must match OPTIONS and the seed md5, must not have used a cache; no array loses its verdict
    RT = lambda r: r['structural'].get('g03_pilot_rerun', (None, ''))[1]
    check('RERUN-text_says_what_it_is', 'not an independent decomposition' in RT(run(B, B, rerun=[ok], **kw)) and 'seed table md5 not recorded' in RT(run(B, B, rerun=[ok], **kw)))
    LK = ('L_k', 'chrB', 1000, 1600, 50); r = run(B, B, rerun=[folder('rr_other_array', [LK])], **kw)
    check('RERUN-listed_folder_without_the_array_FAIL', ST(r, 'g03_pilot_rerun') is False and 'L_k = k01 reproduces' in RT(r) and 'p_a = a10' in RT(r).split('FAILED')[1], RT(r)[:220])
    for nm, k2 in (('pool_low_other', dict(settings="    settings: {'POOL_LOW': True, 'KMER_RESCUE': 'all'}\n")), ('kmer_rescue_other', dict(settings="    settings: {'POOL_LOW': False, 'KMER_RESCUE': None}\n")),
                   ('settings_line_missing', dict(settings='')), ('seed_md5_other', dict(extra='SEED_MD5=' + 'f' * 32 + '\n')), ('profile_missing', dict(hits=None)),
                   ('cache_env_in_log', dict(extra='SATCHAIN_SD_CACHE=/w/sdcache\n'))):
        r = run(B, B, sw=SW.replace('OPTIONS=', 'OPTIONS=--kmer-rescue all '), rerun=[folder('rr_' + nm, [L], {'L_a': A_RUN}, **k2)], **kw); check(f'RERUN-{nm}_FAIL', ST(r, 'g03_pilot_rerun') is False and 'L_a = a10' not in RT(r).split(' | ')[0], RT(r)[-200:])
    r = run(B, B, rerun=[folder('rr_seed_same', [L], {'L_a': A_RUN}, extra='SEED_MD5=' + 'e' * 32 + '\n')], **kw); check('RERUN-seed_md5_recorded_equal', ST(r, 'g03_pilot_rerun') is True and 'seed table md5 eeeeeeee (recorded) = run' in RT(r))
    sp = f'{TMP}/seeds_named.tsv'; open(sp, 'w').write('array_id\tunit\n'); import hashlib as HL; m5 = HL.md5(open(sp, 'rb').read()).hexdigest()
    r = run(B, B, sw=SW.replace('e' * 32, m5), rerun=[folder('rr_seed_path', [L], {'L_a': A_RUN}, extra=f'SATCHAIN_SEED_UNITS={sp}\n')], **kw); check('RERUN-seed_md5_computed_from_the_named_table', ST(r, 'g03_pilot_rerun') is True and 'computed from the seed table' in RT(r), RT(r)[-260:])
    r = run(B, B, rerun=[folder('rr_seed_path2', [L], {'L_a': A_RUN}, extra=f'SATCHAIN_SEED_UNITS={sp}\n')], **kw); check('RERUN-seed_md5_computed_other_FAIL', ST(r, 'g03_pilot_rerun') is False)
    r = run(B, B, sw=SW.replace('OPTIONS=', 'OPTIONS=--pool-low '), rerun=[ok], **kw); check('RERUN-run_option_not_in_the_folder_FAIL', ST(r, 'g03_pilot_rerun') is False and '--pool-low' in RT(r))
    r = run(B, B, sw=SW.replace('OPTIONS=', 'OPTIONS=--new-option 3 '), rerun=[ok], **kw); check('RERUN-unknown_option_FAIL', ST(r, 'g03_pilot_rerun') is False and 'not known' in RT(r))
    r = run(B, B, sw=SW.replace('--min-array-bp 300', '--min-array-bp 20000'), rerun=[ok], **kw); check('RERUN-min_array_bp_above_a_folder_array_FAIL', ST(r, 'g03_pilot_rerun') is False and 'shorter' in RT(r))
    r = run(B, B, sw=SW.replace('OPTIONS=--min-array-bp 300\n', ''), rerun=[ok], **kw); check('RERUN-run_without_OPTIONS_FAIL', ST(r, 'g03_pilot_rerun') is False)
    # round 4, N4: FASTA_MD5 of the folder against the genome FASTA of the run
    check('RERUN-fasta_not_recorded_is_said', 'genome FASTA of the folder not compared' in RT(run(B, B, rerun=[ok], **kw)))
    gf = f'{TMP}/genome.fa'; open(gf, 'w').write('>chrB\nACGT\n'); import hashlib as HL2; g5 = HL2.md5(open(gf, 'rb').read()).hexdigest()
    def runf(fold, fasta):
        N[0] += 1; d_ = f'{TMP}/c{N[0]}'; build(f'{d_}/b', B); build(f'{d_}/r', B, tiles={'a10': A_RUN}, tract={'a10': A_TR}, tract_cols=True)
        return GR.compare_set('Tst', 'sat', f'{d_}/r', f'{d_}/b', {}, set(), fz, None, LEN, 300, sw=SW, pilot_rerun=[fold], genome_fasta=fasta)
    r = runf(folder('rr_fa_same', [L], {'L_a': A_RUN}, extra=f'FASTA_MD5={g5}\n'), gf); check('RERUN-fasta_md5_equal', ST(r, 'g03_pilot_rerun') is True and '(recorded) = genome FASTA of the run' in RT(r), RT(r)[-260:])
    r = runf(folder('rr_fa_other', [L], {'L_a': A_RUN}, extra='FASTA_MD5=' + '9' * 32 + '\n'), gf); check('RERUN-fasta_md5_other_FAIL', ST(r, 'g03_pilot_rerun') is False and 'DIFFERENT from the genome FASTA of the run' in RT(r))
    r = runf(folder('rr_fa_nogenome', [L], {'L_a': A_RUN}, extra=f'FASTA_MD5={g5}\n'), None); check('RERUN-fasta_md5_recorded_but_no_run_genome_FAIL', ST(r, 'g03_pilot_rerun') is False)
    ch = folder('rr_cache', [L], {'L_a': A_RUN}, hits=5); r = run(B, B, rerun=[ch], **kw)
    check('RERUN-cache_folder_alone_FAIL', ST(r, 'g03_pilot_rerun') is False and 'CACHE' in RT(r) and 'no other listed folder' in RT(r) and r['state'] == 'FAIL', RT(r)[:260])
    r = run(B, B, rerun=[ch, ok], **kw); check('RERUN-cache_folder_beside_a_qualifying_one', ST(r, 'g03_pilot_rerun') is True and '1 of 2 listed folders qualify' in RT(r) and 'reproduces rr_ok/L_a' in r['structural']['g03_pilot_frozen2'][1], RT(r)[:200])
    r = run(B, B, rerun=[folder('rr_cache_wrong', [L], {'L_a': far}, hits=5), ok], **kw); check('RERUN-cache_folder_is_never_compared', ST(r, 'g03_pilot_rerun') is True and 'tiles differ' not in RT(r))
    # ---- round 2 (verifier F1 / F2): the masked rule needs equal applied reductions and the coverage bound
    mk = dict(tiles={'m20': M_RUN}, tract={'m20': M_TR}, tract_cols=True, seeds={'m20'})
    r = run(B, B, **mk); check('POS-masked_seeded_without_seed_class', V(r, 'm20') == [('tiles', 'seeded', 'tracts_masked', 'EXPLAINED')] and 'ratio 1.000 >= 0.9' in [x for x in r['diffs'] if x['array_id_run'] == 'm20'][0]['explanation'], str(V(r, 'm20')))
    r = run(B, B, b_red=[['m20', 'C01', 'applied', 2, 50]], **mk); d = [x for x in r['diffs'] if x['array_id_run'] == 'm20'][0]
    check('SEEDRED-masked_with_changed_applied_reductions', r['state'] == 'PASS_WITH_WARNINGS' and V(r, 'm20') == [('tiles', 'seeded', 'reduction', 'EXPLAINED')] and d['cause'].startswith('{definition} / {execution version}') and 'WL45.G03.SEEDED_REDUCTION (4 Dec 2026)' in d['cause'] and 'WL45.G03.SEEDED_REDUCTION' in d['explanation'] and '(r) masked tracts and changed applied reductions' in d['explanation']
          and r['tract_tests'][0]['applied_reductions_differ'] == 'yes' and r['tract_tests'][0]['rule'] == 'reduction', d['explanation'][-230:])
    # ---- round 3, author decision SEEDED_REDUCTION: seed rows, no admitted seed, applied reductions differ -> rule reduction {execution version}
    RB = [['k01', 'C01', 'applied', 2, 25]]; KO = {'k01': per_tiles(1000, 1600, 50, off=7)}; VK = lambda r: V(r, 'k01')
    r = run(B, B, tiles=KO, seeds={'k01'}, b_red=RB); d = [x for x in r['diffs'] if x['array_id_run'] == 'k01'][0]
    check('SEEDRED-no_tract_regions', r['state'] == 'PASS_WITH_WARNINGS' and VK(r) == [('tiles', 'seeded', 'reduction', 'EXPLAINED')] and d['cause'] == '{execution version}: unit-reduction rules of step 03' and 'no seed was admitted' in d['explanation'], str(VK(r)))
    r = run(B, B, tiles=KO, seeds={'k01'}, b_red=RB, seed_cols=True); check('SEEDRED-status_says_none_accepted', VK(r) == [('tiles', 'seeded', 'reduction', 'EXPLAINED')], str(VK(r)))
    r = run(B, B, tiles=KO, seeds={'k01'}, b_red=RB, seed_cols=True, seedacc={'k01': 'D01'}); check('NEG-seedred_status_says_a_seed_was_accepted', r['state'] == 'REVIEW_REQUIRED' and VK(r) == [('tiles', 'seeded', 'none', 'UNEXPLAINED')], str(VK(r)))
    r = run(B, B, tiles=KO, seeds={'k01'}); check('NEG-seedred_applied_reductions_same', VK(r) == [('tiles', 'seeded', 'none', 'UNEXPLAINED')], str(VK(r)))
    r = run(B, B, tiles=KO, seeds={'k01'}, red=[['k01', 'C01', 'not_reduced_primitive', 2, 25]], b_red=[['k01', 'C01', 'not_reduced_weak', 2, 25]]); check('NEG-seedred_labels_only', VK(r) == [('tiles', 'seeded', 'none', 'UNEXPLAINED')], str(VK(r)))
    r = run(B, B, tiles={'k01': per_tiles(1000, 1600, 50, 'D01', off=7)}, b_tiles={'k01': per_tiles(1000, 1600, 50, 'D01')}, seeds={'k01'}, b_red=[['k01', 'D01', 'applied', 2, 25]]); check('NEG-seedred_seed_class_in_the_run', VK(r) == [('tiles', 'seeded', 'none', 'UNEXPLAINED')], str(VK(r)))
    # round 4, N2 (verifier cases A2, A3): a seed accepted in the status row keeps the row UNEXPLAINED, masked (r) and laid over (c)
    r = run(B, B, b_red=[['m20', 'C01', 'applied', 2, 50]], seed_cols=True, seedacc={'m20': 'D01'}, **mk); d = [x for x in r['diffs'] if x['array_id_run'] == 'm20'][0]
    check('NEG-seedred_masked_seed_accepted_in_status', r['state'] == 'REVIEW_REQUIRED' and V(r, 'm20') == [('tiles', 'seeded', 'none', 'UNEXPLAINED')] and '(r)' in d['explanation'], str(V(r, 'm20')))
    r = run(B, B, tiles={'a10': far}, tract={'a10': A_TR}, tract_cols=True, seed_cols=True, seedacc={'a10': 'D02'}, seeds={'a10'}, b_red=[['a10', 'C01', 'applied', 2, 50]]); d = [x for x in r['diffs'] if x['array_id_run'] == 'a10'][0]
    check('NEG-seedred_laid_over_fails_c_seed_accepted_in_status', r['state'] == 'REVIEW_REQUIRED' and V(r, 'a10') == [('tiles', 'seeded', 'none', 'UNEXPLAINED')] and '(c)' in d['explanation'], str(V(r, 'a10')))
    kwa = dict(tract={'a10': A_TR}, tract_cols=True, seeds={'a10'}, b_red=[['a10', 'C01', 'applied', 2, 50]])
    r = run(B, B, tiles={'a10': far}, **kwa); d = [x for x in r['diffs'] if x['array_id_run'] == 'a10'][0]
    check('SEEDRED-laid_over_fails_c', V(r, 'a10') == [('tiles', 'seeded', 'reduction', 'EXPLAINED')] and '(c)' in d['explanation'] and d['cause'].startswith('{execution version}'), str(V(r, 'a10')))
    r = run(B, B, tiles={'a10': A_RUN}, **dict(kwa, tract={'a10': (2, 115, 2, 1, 1, 1)})); check('NEG-seedred_laid_over_fails_a', V(r, 'a10') == [('tiles', 'seeded', 'none', 'UNEXPLAINED')], str(V(r, 'a10')))
    r = run(B, B, tiles={'a10': A_RUN + [(101200, 101300, '+', 'C01')]}, **kwa); check('NEG-seedred_laid_over_fails_b', V(r, 'a10') == [('tiles', 'seeded', 'none', 'UNEXPLAINED')], str(V(r, 'a10')))
    r = run(B, B, tiles={'m20': [(200000, 200150, '+', 'C02'), (200300, 200400, '+', 'T01')]}, tract={'m20': (1, 100, 1, 0, 0, 0)}, tract_cols=True, seeds={'m20'}, b_red=[['m20', 'C01', 'applied', 2, 50]])
    check('NEG-seedred_masked_fails_e', r['state'] == 'REVIEW_REQUIRED' and V(r, 'm20') == [('tiles', 'seeded', 'none', 'UNEXPLAINED')] and '(e)' in [x for x in r['diffs'] if x['array_id_run'] == 'm20'][0]['explanation'], str(V(r, 'm20')))
    r = run(B, B, red=[['m20', 'C02', 'not_reduced_primitive', 2, 75]], b_red=[['m20', 'C01', 'not_reduced_weak', 2, 50]], **mk); check('POS-masked_reduction_labels_only', V(r, 'm20') == [('tiles', 'seeded', 'tracts_masked', 'EXPLAINED')], str(V(r, 'm20')))
    COLL = [(200000, 200150, '+', 'C02'), (200300, 200400, '+', 'T01')]; r = run(B, B, tiles={'m20': COLL}, tract={'m20': (1, 100, 1, 0, 0, 0)}, tract_cols=True); d = [x for x in r['diffs'] if x['array_id_run'] == 'm20'][0]
    check('NEG-masked_collapsed_tiling_is_a_review_row', r['state'] == 'REVIEW_REQUIRED' and ST(r, 'g03s_reproducible_tracts') is True and 'LIMIT: 1 former strict' in r['structural']['g03s_reproducible_tracts'][1] and V(r, 'm20') == [('tiles', 'tracts', 'none', 'UNEXPLAINED')] and '(e)' in d['explanation'] and 'run 150, baseline 900, ratio 0.167 < 0.9' in d['explanation'], d['explanation'][-160:])
    M85 = [t for t in M_RUN if t[0] != 200850] + [(200850, 200950, '+', 'C02')]      # 850 of 900 bp = 0.944
    for bound, want in ((0.90, 'tracts_masked'), (0.95, 'none')):
        N[0] += 1; d_ = f'{TMP}/c{N[0]}'; build(f'{d_}/b', B); build(f'{d_}/r', B, tiles={'m20': M85}, tract={'m20': M_TR}, tract_cols=True)
        r = GR.compare_set('Tst', 'sat', f'{d_}/r', f'{d_}/b', {}, set(), None, None, LEN, 300, sw=SW, cov_min=bound); check(f'BOUND-coverage_0.944_at_{bound}', [v[2] for v in V(r, 'm20')] == [want], str(V(r, 'm20')))
    # ---- configuration: pilot_rerun and the numeric bound only
    class S:
        X = {}
        settings = staticmethod(lambda: dict(g03_config_rules=S.X)); _expand = staticmethod(lambda p, G=None: p.replace('{g}', G))
    S.X = dict(pilot_rerun=dict(Tst=['/p/{g}'])); check('SETUP-pilot_rerun', GR.gate_setup(S, 'Tst') == dict(pilot_rerun=['/p/Tst'], masked_min_covered_ratio=0.9) and GR.gate_setup(S, 'Oth')['pilot_rerun'] == [])
    S.X = dict(masked_min_covered_ratio=0.95); check('SETUP-bound', GR.gate_setup(S, 'Tst') == dict(pilot_rerun=[], masked_min_covered_ratio=0.95))
    for bad in (dict(explain=['tracts']), dict(pilot_rerun={}, accept_masked=True), dict(masked_min_covered_ratio=0), dict(masked_min_covered_ratio=1.5), dict(masked_min_covered_ratio=False)):
        S.X = bad
        try: GR.gate_setup(S, 'Tst'); okk = False
        except ValueError: okk = True
        check(f'SETUP-raises_{sorted(bad)[0]}_{list(bad.values())[-1]}', okk)
    # ---- the splice of the module against the hand-made tiles, and a tie of two free pieces
    base = [('chrB',) + t for t in per_tiles(100000, 110000, 100)]; pred, nd, nt = GR.splice_tiles(base, [(101230, 101345)])
    check('UNIT-splice_by_hand', sorted(pred) == sorted(('chrB',) + t for t in A_RUN if t[3] == 'C01') and (nd, nt) == (1, 1))
    pred, nd, nt = GR.splice_tiles([('c', 0, 100, '+', 'C01')], [(40, 60)]); check('UNIT-splice_tie_takes_the_first_piece', pred == [('c', 0, 40, '+', 'C01')] and (nd, nt) == (0, 1), str(pred))
    pred, nd, nt = GR.splice_tiles([('c', 0, 100, '+', 'C01')], [(10, 30), (50, 70)]); check('UNIT-splice_longest_piece_of_three', pred == [('c', 70, 100, '+', 'C01')], str(pred))


if __name__ == '__main__':
    try: main()
    finally: shutil.rmtree(TMP, ignore_errors=True)
    print('ALL PASS' if not FAILS else 'FAILED: ' + ' '.join(FAILS)); sys.exit(1 if FAILS else 0)
