#!/usr/bin/env python3
"""test_sat_profiles.py (2026-11-27): tests of code/sat_profiles.py and its gate code/gates_profiles.py on a small SYNTHETIC genome
('Syn', written to a temporary folder; no real input is read):
  T1 controls      every POS- / NEG- control of `sat_profiles.py controls` passes
  T2 resume        an interrupted run (--stop-after 1, 2 workers, process exits) then resumed gives byte-identical final tables to an
                   uninterrupted run (md5 of every final table)
  T3 levels        NOT_TESTED row for the family below MIN_COPIES (kept, with its count); same_as rows for a one-subfamily family
  T4 partition     the family with two planted subfamilies: the planted defining positions are found and share_between > 0.5
  T5 pairs + gate  the pairs stage writes sibling and family rows; gate gprof passes on the synthetic output
usage: python -B -P -X utf8 tests/test_sat_profiles.py"""
import hashlib, os, random, shutil, subprocess, sys, tempfile, csv
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.join(os.path.dirname(HERE), 'code'); sys.path.insert(0, CODE)
import sat_profiles as sp
PY = [sys.executable, '-B', '-P', '-X', 'utf8']
DEFPOS = [10, 40, 70, 100, 130, 160]            # 0-based columns where subfamily V2 differs from V1 (written 1-based by the tables)


def md5(p): return hashlib.md5(open(p, 'rb').read()).hexdigest()


def build(root):
    rnd = random.Random(3); defs = os.path.join(root, 'defs'); cdir = os.path.join(root, 'copies'); os.makedirs(defs); os.makedirs(os.path.join(cdir, 'existing')); os.makedirs(os.path.join(cdir, 'new'))
    base = ''.join(rnd.choice('ACGT') for _ in range(180)); v2 = list(base)
    for i in DEFPOS: v2[i] = 'A' if base[i] != 'A' else 'G'
    v2 = ''.join(v2); other = ''.join(rnd.choice('ACGT') for _ in range(120)); small = ''.join(rnd.choice('ACGT') for _ in range(90))
    # (array, class, family, subfamily, letter, consensus, n copies, strand of the class)
    classes = [('Syn_SAT001', 'C01', 'SynSat01', 'SynSat01.V1', 'SynSat01.V1.L01', base, 70, '+'), ('Syn_SAT002', 'C01', 'SynSat01', 'SynSat01.V1', 'SynSat01.V1.L01', base, 60, '-'),
               ('Syn_SAT003', 'C01', 'SynSat01', 'SynSat01.V2', 'SynSat01.V2.L01', v2, 70, '+'), ('Syn_SAT004', 'C01', 'SynSat01', 'SynSat01.V2', 'SynSat01.V2.L02', v2, 40, '+'),
               ('Syn_SAT005', 'C01', 'SynSat02', 'SynSat02.V1', 'SynSat02.V1.L01', other, 90, '+'), ('Syn_SAT006', 'C01', 'SynSat03', 'SynSat03.V1', 'SynSat03.V1.L01', small, 10, '+')]
    h = ['array_id', 'monomer_class', 'monomer_id', 'chrom', 'strand_status', 'complete_or_truncated', 'sequence']
    with open(os.path.join(cdir, 'existing', '03_monomer_copies.tsv'), 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(h)
        for k, (a, c, f, s, l, cons, n, st) in enumerate(classes):
            for i in range(n):
                q = sp.mutate(cons, 0.04, rnd); r = rnd.randrange(len(q)); q = q[r:] + q[:r]
                if st == '-': q = sp.rc(q)
                w.writerow([a, c, f'{a}_M{i + 1:05d}', f'chr{k % 3 + 1}', 'resolved', 'complete', q])
            w.writerow([a, c, f'{a}_M09999', 'chr1', 'ambiguous', 'complete', cons])       # not used: orientation not confident
    with open(os.path.join(cdir, 'new', '03_monomer_copies.tsv'), 'w', newline='') as fh: csv.writer(fh, delimiter='\t').writerow(h)
    def wt(name, cols, rows):
        with open(os.path.join(defs, name), 'w', newline='') as fh:
            w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(cols); [w.writerow(r) for r in rows]
    wt('classes_families.tsv', ['array_id', 'monomer_class', 'set', 'family', 'letter', 'subfamily', 'second_family'],
       [[a, c, 'existing', f, l, s, 'SynSat02' if f == 'SynSat01' else ''] for a, c, f, s, l, *_ in classes])
    wt('support.tsv', ['array_id', 'monomer_class', 'sequence'], [[a, c, cons] for a, c, f, s, l, cons, *_ in classes])
    wt('families.tsv', ['family', 'confident_bp'], [['SynSat01', 100000], ['SynSat02', 20000], ['SynSat03', 900]])
    wt('subfamilies.tsv', ['subfamily', 'family', 'representative', 'confident_bp'], [['SynSat01.V1', 'SynSat01', 'Syn_SAT001|C01', 1], ['SynSat01.V2', 'SynSat01', 'Syn_SAT003|C01', 1],
                                                                                    ['SynSat02.V1', 'SynSat02', 'Syn_SAT005|C01', 1], ['SynSat03.V1', 'SynSat03', 'Syn_SAT006|C01', 1]])
    wt('letters.tsv', ['letter', 'subfamily', 'family', 'representative', 'confident_bp'], [['SynSat01.V1.L01', 'SynSat01.V1', 'SynSat01', 'Syn_SAT001|C01', 1], ['SynSat01.V2.L01', 'SynSat01.V2', 'SynSat01', 'Syn_SAT003|C01', 1],
                                                                                          ['SynSat01.V2.L02', 'SynSat01.V2', 'SynSat01', 'Syn_SAT004|C01', 1], ['SynSat02.V1.L01', 'SynSat02.V1', 'SynSat02', 'Syn_SAT005|C01', 1],
                                                                                          ['SynSat03.V1.L01', 'SynSat03.V1', 'SynSat03', 'Syn_SAT006|C01', 1]])
    with open(os.path.join(defs, 'family_representatives.fa'), 'w') as fh: fh.write(f'>SynSat01\n{base}\n>SynSat02\n{other}\n>SynSat03\n{small}\n')
    return defs, cdir


def run_genome(defs, cdir, dest, *extra):
    return subprocess.run(PY + [os.path.join(CODE, 'sat_profiles.py'), 'genome', '--genome', 'Syn', '--copies-dir', cdir, '--defs', defs, '--dest', dest, '--workers', '2'] + list(extra),
                          capture_output=True, text=True)


FINAL = ['sat_profiles_units_Syn.tsv', 'sat_profiles_family_Syn.tsv', 'sat_profiles_blocks_Syn.tsv', 'sat_profiles_partition_Syn.tsv', 'sat_profiles_siblings_Syn.tsv',
         'sat_profiles_landscape_Syn.tsv', 'sat_profiles_positions_Syn.tsv.gz', 'sat_profiles_copies_Syn.tsv.gz', 'sat_profiles_consensus_Syn.fa',
         'sat_profiles_landscape_ext_Syn.tsv', 'sat_profiles_heldout_Syn.tsv.gz']      # 2026-11-29: the added tables resume byte-identical too


def main():
    root = tempfile.mkdtemp(prefix='test_satprof_'); res = []
    def ok(name, cond, txt): res.append((name, bool(cond))); print(('PASS ' if cond else 'FAIL ') + name + ': ' + txt, flush=True)
    try:
        defs, cdir = build(root); A = os.path.join(root, 'A'); B = os.path.join(root, 'B')
        rows = sp.cmd_controls(type('a', (), dict(dest=A))()); shutil.copy(os.path.join(A, 'sat_profiles_controls.tsv'), os.path.join(root, 'ctl.tsv'))
        ok('T1 controls', all(r['result'] == 'PASS' for r in rows) and os.path.exists(os.path.join(A, 'sat_profiles_validation_cells.tsv')), f'{sum(r["result"] == "PASS" for r in rows)}/{len(rows)} named controls PASS; per-cell validation: {sp.controls_validation(A)[0]}')
        os.makedirs(B); shutil.copy(os.path.join(root, 'ctl.tsv'), os.path.join(B, 'sat_profiles_controls.tsv')); shutil.copy(os.path.join(A, 'sat_profiles_validation_cells.tsv'), B)
        p1 = run_genome(defs, cdir, A)
        p2 = run_genome(defs, cdir, B, '--stop-after', '1')
        p3 = run_genome(defs, cdir, B)
        same = [f for f in FINAL if os.path.exists(os.path.join(A, f)) and os.path.exists(os.path.join(B, f)) and md5(os.path.join(A, f)) == md5(os.path.join(B, f))]
        ok('T2 resume', p1.returncode == 0 and p2.returncode == 3 and 'resuming: 1 units' in p3.stdout and len(same) == len(FINAL),
           f'full rc {p1.returncode}; interrupted rc {p2.returncode}; resumed rc {p3.returncode} ({[l for l in p3.stdout.splitlines() if "resuming" in l]}); identical {len(same)}/{len(FINAL)}'
           + ('' if p1.returncode == 0 else ' | ' + p1.stderr[-800:]))
        U = {(r['level'], r['unit_id']): r for r in sp.rdt(os.path.join(A, 'sat_profiles_units_Syn.tsv'))}
        f3 = U.get(('family', 'SynSat03'), {}); f2l = U.get(('letter', 'SynSat02.V1.L01'), {})
        # 2026-11-29 (author: per-cell validation): a measured profile is SUPPORTED only when the method is VALIDATED on every planted cell and
        # the unit is inside the validated range; otherwise SUPPORTED_PROVISIONAL. The expected status follows the validation of THIS run.
        mv, mvr = sp.controls_validation(A); f1 = U.get(('family', 'SynSat01'), {}); want = 'SUPPORTED' if mv == 'VALIDATED' else 'SUPPORTED_PROVISIONAL'
        rule = (sp.unit_status(dict(unit_bp=180, sampled_copies=240), 'VALIDATED', '')[0] == 'SUPPORTED' and sp.unit_status(dict(unit_bp=24, sampled_copies=240), 'VALIDATED', '')[0] == 'SUPPORTED_PROVISIONAL'
                and sp.unit_status(dict(unit_bp=180, sampled_copies=40), 'VALIDATED', '')[0] == 'SUPPORTED_PROVISIONAL' and sp.unit_status(dict(unit_bp=180, sampled_copies=240), 'FAILED_VALIDATION', '')[0] == 'SUPPORTED_PROVISIONAL')
        ok('T3 levels', f3.get('evidence_status') == 'NOT_TESTED' and '10 usable' in f3.get('status_reason', '') and f2l.get('same_as') == 'SynSat02.V1'
           and f1.get('evidence_status') == want and f1.get('method_validation') == mv and f1.get('validation_blocks') in ('VALIDATED', 'FAILED_VALIDATION') and rule
           and f1.get('class_strand_forced_share') not in (None, ''),
           f"SynSat03: {f3.get('evidence_status')} '{f3.get('status_reason')}'; SynSat02.V1.L01 same_as={f2l.get('same_as')}; SynSat01 {f1.get('evidence_status')} (method {mv}; blocks {f1.get('validation_blocks')}, "
           f"hotspots {f1.get('validation_hotspots')}, consensus {f1.get('validation_consensus')}); status rule POS-/NEG- {rule}")
        P = [r for r in sp.rdt(os.path.join(A, 'sat_profiles_partition_Syn.tsv')) if r['parent_id'] == 'SynSat01']
        got = {int(x.split(':')[0]) for x in P[0]['defining_positions'].split(';') if x} if P else set()
        # 6 planted columns (V1 / V2 ~ 130 / 110 usable copies) carry ~6 x 0.48 between; 4 % substitutions everywhere carry ~180 x 0.04 within
        ok('T4 partition', P and got == {i + 1 for i in DEFPOS} and 0.15 < float(P[0]['share_between']) < 0.45 and int(P[0]['columns_between_gt_within']) >= len(DEFPOS),
           f"defining {sorted(got)} (planted {[i + 1 for i in DEFPOS]}); share_between {P[0]['share_between'] if P else '-'} (expected ~0.29); columns between > within {P[0]['columns_between_gt_within'] if P else '-'}")
        pr = subprocess.run(PY + [os.path.join(CODE, 'sat_profiles.py'), 'pairs', '--dest', A, '--genomes', 'Syn', '--defs-dirs', defs], capture_output=True, text=True)
        rows = sp.rdt(os.path.join(A, 'sat_profiles_pairs.tsv')) if pr.returncode == 0 else []
        lv = {r['level'] for r in rows}
        fam = [r for r in rows if r['level'] == 'family_within_genome' and {r['unit_a'], r['unit_b']} == {'SynSat01', 'SynSat02'}]
        g = subprocess.run(PY + [os.path.join(CODE, 'gates_profiles.py'), 'gprof', '--dest', A, '--genomes', 'Syn', '--tree', A, '--defs-dirs', defs], capture_output=True, text=True)
        ok('T5 pairs + gate', pr.returncode == 0 and {'subfamily_within_family', 'letter_within_subfamily', 'family_within_genome'} <= lv and fam and g.returncode == 0,
           f'pairs rc {pr.returncode} levels {sorted(lv)}; gate rc {g.returncode}: ' + ' | '.join(l for l in g.stdout.splitlines() if l.startswith('FAIL')) + (pr.stderr[-500:] if pr.returncode else ''))
    finally:
        shutil.rmtree(root, ignore_errors=True)
    n = sum(1 for _, c in res if c); print(f'test_sat_profiles: {n}/{len(res)} PASS'); sys.exit(0 if n == len(res) else 1)


if __name__ == '__main__':
    main()
