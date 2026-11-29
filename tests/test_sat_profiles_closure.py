#!/usr/bin/env python3
"""test_sat_profiles_closure.py (2026-11-29, dispatch F-C01, lane F2): fixtures for the decisions PR1-PR5 in code/sat_profiles.py and
code/sat_profiles_scoring.py, on a SYNTHETIC genome 'Abn' (temporary folder; no real table is read). POS- and NEG- cases per decision.
  P01 PR2 / PR5  sample accounting; class-strata estimate of the eligible repeat bp and of the copy spectrum in a family with a large
                 conserved class and a rare divergent class (known totals); NOT_TESTED family kept as UNPROFILED; genome denominators
  P02 PR1        pairs: consensus-to-consensus identity is the primary pair identity, the representative identity stays beside it; a pair
                 with an unprofiled unit is NOT_TESTED in its own columns; held-out copies written
  P03 PR3        a periodic 24-bp unit keeps its equivalent phases (PROFILE_AVAILABLE_PHASE_AMBIGUOUS); an anchors table resolves them;
                 a broken anchors table stops the run
  P04 PR4        scoring scheme as a parameter; left-normalisation; review queue (AUTO_PASS / AMBIGUOUS / UNRESOLVED / REVIEWED_PASS by a
                 recorded override), diagnostics and receipt; calibration cells with the per-cell rule
  P05 PR2        robust: two disjoint samples per cap; a cap the pool cannot fill twice is NOT_TESTED; families chosen by the tool
  P06            settings [profiles]: an unknown key stops; named pairs from the config; equivalent rotations
usage: python -B -P -X utf8 tests/test_sat_profiles_closure.py"""
import contextlib, csv, gzip, io, os, random, shutil, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.join(os.path.dirname(HERE), 'code'); sys.path.insert(0, CODE)
import sat_profiles as sp, sat_profiles_scoring as sc
RES = []


def ok(name, cond, txt=''):
    RES.append((name, bool(cond))); print(('PASS ' if cond else 'FAIL ') + name + (': ' + txt if txt else ''), flush=True)


def quiet(fn, *a):
    with contextlib.redirect_stdout(io.StringIO()) as f: fn(*a)
    return f.getvalue()


def gz(p):
    with gzip.open(p, 'rt', encoding='utf-8', newline='') as fh: return list(csv.DictReader(fh, delimiter='\t'))


def build(root):
    rnd = random.Random(5); defs = os.path.join(root, 'defs'); cdir = os.path.join(root, 'copies'); os.makedirs(defs); os.makedirs(os.path.join(cdir, 'existing')); os.makedirs(os.path.join(cdir, 'new'))
    base = ''.join(rnd.choice('ACGT') for _ in range(200)); short = base[:60] + base[110:]; rel = sp.mutate(base, 0.12, rnd); small = ''.join(rnd.choice('ACGT') for _ in range(90))
    per, pc, truth = sp.short_unit(6, 60, rnd)
    # (array, class, family, consensus, n copies, substitutions, chromosome)
    classes = [('Abn_SAT001', 'C01', 'AbnSat01', base, 900, 0.03, 'chr1'), ('Abn_SAT002', 'C01', 'AbnSat01', short, 40, 0.15, 'chr2'), ('Abn_SAT003', 'C01', 'AbnSat02', rel, 80, 0.04, 'chr1'),
               ('Abn_SAT004', 'C01', 'AbnSat03', small, 10, 0.02, 'chr1')]
    h = ['array_id', 'monomer_class', 'monomer_id', 'chrom', 'strand_status', 'complete_or_truncated', 'sequence']; elig = {}; anchors = []
    with open(os.path.join(cdir, 'existing', '03_monomer_copies.tsv'), 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(h)
        for a, c, f, cons, n, d, ch in classes:
            for i in range(n):
                q = sp.mutate(cons, d, rnd); r = rnd.randrange(len(q)); q = q[r:] + q[:r]; w.writerow([a, c, f'{a}_M{i + 1:05d}', ch, 'resolved', 'complete', q]); elig[f] = elig.get(f, 0) + len(q)
        for uid, arr, ch, cl, st, q in pc:        # the periodic family: array per class so that one class = one orientation
            a = 'Abn_SAT10' + ('1' if cl == 'C02' else '0'); w.writerow([a, 'C01', f'{a}_{uid}', 'chr3', 'resolved', 'complete', q]); r_, fl = truth[uid]; p_ = (24 - r_) % 24
            anchors.append(['existing', f'{a}_{uid}', 'interruption', 23 - p_ if fl else p_, 0, 'left', 'fixture', 'planted'])
    with open(os.path.join(cdir, 'new', '03_monomer_copies.tsv'), 'w', newline='') as fh: csv.writer(fh, delimiter='\t').writerow(h)
    def wt(name, cols, rows, d=defs):
        with open(os.path.join(d, name), 'w', newline='') as fh: w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(cols); [w.writerow(r) for r in rows]
    allc = [(a, c, f, cons) for a, c, f, cons, *_ in classes] + [('Abn_SAT100', 'C01', 'AbnSatP', per), ('Abn_SAT101', 'C01', 'AbnSatP', sp.rc(per))]
    wt('classes_families.tsv', ['array_id', 'monomer_class', 'set', 'family', 'letter', 'subfamily', 'second_family'], [[a, c, 'existing', f, f + '.V1.L01', f + '.V1', 'AbnSat02' if f == 'AbnSat01' else ''] for a, c, f, _ in allc])
    wt('support.tsv', ['array_id', 'monomer_class', 'sequence'], [[a, c, cons] for a, c, f, cons in allc])
    fams = ['AbnSat01', 'AbnSat02', 'AbnSat03', 'AbnSatP']; first = {f: next(a for a, c, f2, _ in allc if f2 == f) for f in fams}
    wt('families.tsv', ['family', 'confident_bp'], [[f, 1000] for f in fams]); wt('subfamilies.tsv', ['subfamily', 'family', 'representative', 'confident_bp'], [[f + '.V1', f, first[f] + '|C01', 1] for f in fams])
    wt('letters.tsv', ['letter', 'subfamily', 'family', 'representative', 'confident_bp'], [[f + '.V1.L01', f + '.V1', f, first[f] + '|C01', 1] for f in fams])
    with open(os.path.join(defs, 'family_representatives.fa'), 'w') as fh: fh.write(f'>AbnSat01\n{base}\n>AbnSat02\n{rel}\n>AbnSat03\n{small}\n>AbnSatP\n{per}\n')
    wt('anchors.tsv', ['set', 'monomer_id', 'anchor_type', 'copy_pos0', 'unit_col0', 'side', 'source', 'confidence'], anchors, root)
    wt('anchors_bad.tsv', ['set', 'monomer_id', 'anchor_type'], [r[:3] for r in anchors], root); wt('den.tsv', ['genome', 'name', 'bp'], [['Abn', 'assembly_bp', 10000000], ['Abn', 'nonN_bp', 9000000]], root)
    return defs, cdir, elig


def genome(defs, cdir, dest, *extra):
    return quiet(sp.main, ['genome', '--genome', 'Abn', '--copies-dir', cdir, '--defs', defs, '--dest', dest, '--workers', '1'] + list(extra))


def main():
    root = tempfile.mkdtemp(prefix='test_satprofc_')
    try:
        defs, cdir, elig = build(root); A = os.path.join(root, 'A'); B = os.path.join(root, 'B'); genome(defs, cdir, A); genome(defs, cdir, B, '--anchors', os.path.join(root, 'anchors.tsv'), '--denominators', os.path.join(root, 'den.tsv'))
        U = {(r['level'], r['unit_id']): r for r in sp.rdt(os.path.join(A, 'sat_profiles_units_Abn.tsv'))}; f1 = U[('family', 'AbnSat01')]
        LX = sp.rdt(os.path.join(A, 'sat_profiles_landscape_ext_Abn.tsv')); L0 = sp.rdt(os.path.join(A, 'sat_profiles_landscape_Abn.tsv'))
        est = sum(float(r['estimated_eligible_repeat_bp']) for r in LX if r['unit_id'] == 'AbnSat01' and r['metric'] == 'repeat_bp_spectrum'); old = sum(float(r['bp_scaled']) for r in L0 if r['scope'] == 'family' and r['scope_id'] == 'AbnSat01')
        truth = elig['AbnSat01']; e_new = abs(est - truth) / truth; e_old = abs(old - truth) / truth
        wsh = sum(float(r['value']) for r in LX if r['unit_id'] == 'AbnSat01' and r['metric'] == 'copy_spectrum_abundance_weighted' and r['bin'] != 'NA' and int(r['bin']) >= 9)
        ssh = sum(float(r['value']) for r in LX if r['unit_id'] == 'AbnSat01' and r['metric'] == 'copy_spectrum' and r['bin'] != 'NA' and int(r['bin']) >= 9)
        acc = (f1['copies_usable_in_genome'], f1['copies_in_pool'], f1['copies_pool_dropped'], f1['sampled_copies'], f1['sampled_classes'], f1['cap_used'], f1['sampling_fraction'], f1['heldout_copies'], f1['sampling_limited_by'])
        pos = acc == ('940', '340', '600', '300', '2', '300', '0.3191', '20', 'cap') and e_new < 0.005 and e_new < e_old and abs(wsh - 40 / 940) < 0.012 and ssh > 0.11 \
            and float(f1['k2p_cpg_to_consensus_abundance_weighted_median']) <= float(f1['k2p_cpg_to_consensus_median']) and f1['array_bootstrap'].startswith('not done: 2 sampled arrays') and int(f1['pairwise_pairs']) == 200
        un = [r for r in LX if r['metric'] == 'unprofiled' and r['unit_id'] == 'AbnSat03']; gun = [r for r in LX if r['scope'] == 'genome' and r['metric'] == 'unprofiled']
        ctx = [r for r in LX if r['metric'].startswith('genome_context')]; ctxB = [r for r in sp.rdt(os.path.join(B, 'sat_profiles_landscape_ext_Abn.tsv')) if r['metric'].startswith('genome_context:')]
        neg = len(un) == 1 and float(un[0]['unprofiled_bp']) == elig['AbnSat03'] and U[('family', 'AbnSat03')]['evidence_status'] == 'NOT_TESTED' and float(gun[0]['numerator']) == elig['AbnSat03'] \
            and not any(r['unit_id'] == 'AbnSat03' and r['metric'] == 'repeat_bp_spectrum' for r in LX) and len(ctx) == 1 and ctx[0]['alignment_status'] == 'NOT_TESTED' and {r['metric'] for r in ctxB} == {'genome_context:assembly_bp', 'genome_context:nonN_bp'}
        ok('P01 PR2 / PR5 sample accounting and class-strata landscape', pos and neg and f1['evidence_status'] == 'SUPPORTED_PROVISIONAL',
           f'POS- accounting usable/pool/dropped/sampled/classes/cap/fraction/held-out/limit {acc}; eligible bp {truth}: class-strata estimate {est:.0f} (error {e_new:.4f}), old bp_scaled {old:.0f} (error {e_old:.4f}); '
           f'divergent copies (bin >= 9 %): truth {40 / 940:.3f}, abundance-weighted {wsh:.3f}, sample {ssh:.3f}: {pos}; NEG- NOT_TESTED family kept as unprofiled bp, no spectrum; denominators absent = NOT_TESTED row, given = 2 rows: {neg}; '
           f'status without the controls table: {f1["evidence_status"]}')
        # ---- P02
        quiet(sp.main, ['pairs', '--dest', A, '--genomes', 'Abn', '--defs-dirs', defs, '--extra', 'AbnSat01:AbnSat03'])
        PR = {(r['unit_a'], r['unit_b']): r for r in sp.rdt(os.path.join(A, 'sat_profiles_pairs.tsv'))}; p12 = PR[('AbnSat01', 'AbnSat02')]; p13 = PR[('AbnSat01', 'AbnSat03')]; H = gz(os.path.join(A, 'sat_profiles_heldout_Abn.tsv.gz'))
        pos = p12['primary_representation'] == 'copy_consensus' and p12['consensus_identity'] != '' and p12['primary_identity'] == p12['consensus_identity'] and p12['rep_identity'] != '' and p12['comparison'] == 'within_genome' \
            and p12['representation_discordance'] in ('yes', 'no') and p12['pair_status'] == 'TESTED' and f1['consensus_id'] == 'AbnSat01|consensus' and f1['rep_consensus_discordance'] == 'no' \
            and sum(r['unit_id'] == 'AbnSat01' for r in H) == 20 and f1['heldout_identity_to_consensus_median'] != ''
        neg = p13['pair_status'] == 'NOT_TESTED' and p13['rep_identity'] == '' and 'AbnSat03 not profiled' in p13['status_reason'] and sum(r['unit_id'] == 'AbnSat02' for r in H) == 0
        ok('P02 PR1 consensus as the primary pair identity', pos and neg, f"POS- AbnSat01 / AbnSat02: representative {p12['rep_identity']}, consensus {p12['consensus_identity']} (primary), discordance {p12['representation_discordance']}; "
           f"20 held-out copies of AbnSat01: {pos}; NEG- pair with an unprofiled unit NOT_TESTED in its own columns, no held-out copy when the sample took the whole pool: {neg}")
        # ---- P03
        fp = U[('family', 'AbnSatP')]; UB = {(r['level'], r['unit_id']): r for r in sp.rdt(os.path.join(B, 'sat_profiles_units_Abn.tsv'))}; fpB = UB[('family', 'AbnSatP')]
        CA = [r for r in gz(os.path.join(A, 'sat_profiles_copies_Abn.tsv.gz')) if r['level'] == 'family']; CB = [r for r in gz(os.path.join(B, 'sat_profiles_copies_Abn.tsv.gz')) if r['level'] == 'family']
        neg = fp['phase_status'] == 'PROFILE_AVAILABLE_PHASE_AMBIGUOUS' and fp['copies_phase_ambiguous_share'] == '1.0' and all(r['phase_source'] == 'ambiguous' and r['n_equivalent_rotations'] == '4' for r in CA if r['unit_id'] == 'AbnSatP') \
            and 'outside the validated range' not in fp['status_reason'] and fp['evidence_status'] == 'SUPPORTED_PROVISIONAL' and all(r['phase_source'] == 'sequence_only' for r in CA if r['unit_id'] == 'AbnSat02')
        pos = fpB['phase_status'] == 'PHASE_ANCHORED' and fpB['copies_anchored'] == '60' and all(r['phase_source'] == 'junction_anchored' and r['anchor_type'] == 'interruption' for r in CB if r['unit_id'] == 'AbnSatP') \
            and UB[('family', 'AbnSat01')]['phase_status'] == 'PHASE_SEQUENCE_ONLY' and fpB['consensus_identity_to_rep'] == '1.0'
        try: genome(defs, cdir, os.path.join(root, 'C'), '--anchors', os.path.join(root, 'anchors_bad.tsv')); bad = False
        except SystemExit as e: bad = 'columns missing' in str(e)
        ok('P03 PR3 short periodic unit: equivalent phases kept, anchors resolve', pos and neg and bad, f"NEG- unanchored 6-bp period in a 24-bp unit: {fp['phase_status']}, 4 phases per copy, no phase chosen as unique: {neg}; "
           f"POS- anchors table: {fpB['phase_status']}, {fpB['copies_anchored']} copies junction_anchored: {pos}; NEG- anchors table without its columns stops the run: {bad}")
        # ---- P04
        ref = 'ACGTTGCA' + 'A' * 6 + 'CGTCAGGCTAAGTCCGATTGCAAGT'; q = ref[:10] + ref[11:]; raw = [(10, '='), (1, 'D'), (28, '=')]; ln = sp.left_normalise(raw, q, ref)      # the deletion written in the middle of the run of 7 A (columns 8-14)
        def rebuild(cig):
            i = j = 0; a = b = ''
            for n, op in cig:
                if op in '=X': a += q[i:i + n]; b += ref[j:j + n]; i += n; j += n
                elif op == 'I': a += q[i:i + n]; b += '-' * n; i += n
                else: a += '-' * n; b += ref[j:j + n]; j += n
            return a.replace('-', ''), b.replace('-', ''), sum(x == y for x, y in zip(a, b))
        ev = sc.events(ln); lnok = ev == [('D', 7, 1)] and sc.events(sp.nw(q, ref, left=True)) == ev and rebuild(ln)[:2] == (q, ref) and rebuild(ln)[2] == rebuild(raw)[2] and sp.left_normalise(ln, q, ref) == ln
        rnd = random.Random(8); u = ''.join(rnd.choice('ACGT') for _ in range(120)); cl = [(f'c{i}', 'a', 'chr1', 'C01', 'x', sp.mutate(u, 0.03, rnd)) for i in range(30)]
        per, pcopies, _ = sp.short_unit(6, 6, rnd); S = {x: sc.scheme(x) for x in ('5/2', '16/1')}
        # a copy with 15 % substitutions and two close 1-bp deletions: the schemes place different events
        hard = None
        for _ in range(300):
            s_ = list(sp.mutate(u, 0.18, rnd)); at = rnd.randrange(20, 90); del s_[at]; del s_[at + 3]; s_ = ''.join(s_); a1 = sc.align(s_, u, S['5/2'], False); a2 = sc.align(s_, u, S['16/1'], False)
            if a1['events'] != a2['events']: hard = s_; break
        D4 = os.path.join(root, 'rev'); os.makedirs(D4); sample = cl + [('hard1', 'a', 'chr1', 'C01', 'x', hard)]
        M, Q = sc.write_review(D4, 'Abn', 'U1', u, sample, S); st = {r['copy_id']: r for r in Q}
        M2, Q2 = sc.write_review(D4, 'Abn', 'U1', u, sample, S, overrides={('U1', 'hard1'): dict(decision='REVIEWED_PASS', reason='two 1-bp deletions confirmed by eye', reviewer='fixture')})
        _, Qp, _ = sc.review_unit('Abn', 'UP', per, pcopies, S); files = os.listdir(os.path.join(D4, 'diagnostics', 'U1')); rc_ = [f for f in os.listdir(os.path.join(D4, 'alignment_review_receipts'))]
        pos = sum(r['status'] == 'AUTO_PASS' for r in Q) >= 27 and 'scheme_discordance' in st['hard1']['flags'] and st['hard1']['status'] == 'UNRESOLVED' and st['hard1']['diagnostic'] != '' and 'hard1.svg' in files and 'hard1.txt' in files \
            and {r['copy_id']: r for r in Q2}['hard1']['status'] == 'REVIEWED_PASS' and sum(r['status'] == 'REVIEWED_PASS' for r in Q2) == 1 and len(rc_) == 1 and len(M) == 2 * len(sample)
        neg = all(r['status'] == 'AMBIGUOUS' and r['flags'] == 'phase_ambiguous' for r in Qp) and all(r['status'] in sc.STATUS for r in Q + Q2 + Qp)
        rows = sc.calibrate(S, reps=2, ncopies=8, lengths=(60, 200), subs=(0.05,)); summ = sc.calibration_summary(rows)
        cal = {r['kind'] for r in rows} == {'POS', 'NEG'} and len(summ) == 4 and all(x['validation'] in ('VALIDATED', 'FAILED_VALIDATION') for x in summ) and len(rows) == 2 * 2 * 2 * 4
        ok('P04 PR4 scoring schemes, left-normalisation, review queue', lnok and pos and neg and cal and 'gap open 5 extend 2' in f1['scoring_scheme'],
           f"left-normalised 1-bp deletion in a run of 6 A moved from the middle of the run to its first A, same matches: {lnok}; POS- clean copies AUTO_PASS, scheme-discordant copy UNRESOLVED with diagnostics, override -> REVIEWED_PASS for that copy only, receipt: {pos}; "
           f"NEG- periodic copies AMBIGUOUS (never forced): {neg}; calibration cells per scheme with the per-cell rule ({[x['scheme'] + ' ' + x['normalisation'] + ': ' + x['validation'] for x in summ]}): {cal}")
        # ---- P05
        quiet(sp.main, ['robust', '--genome', 'Abn', '--copies-dir', cdir, '--defs', defs, '--dest', A, '--families', 'AbnSat01', '--caps', '30', '100', '300', '--pool', '300'])
        R = {r['cap']: r for r in sp.rdt(os.path.join(A, 'sat_profiles_robust_Abn.tsv'))}
        out = quiet(sp.main, ['robust', '--genome', 'Abn', '--copies-dir', cdir, '--defs', defs, '--dest', B, '--top', '2', '--caps', '30'])
        R2 = sp.rdt(os.path.join(B, 'sat_profiles_robust_Abn.tsv'))
        pos = R['30']['result'] in ('PASS', 'LOW') and R['100']['sample2'] == '100' and R['100']['consensus_edit_distance_1_vs_2'] != '' and R['100']['share_columns_div_le_0.05_1'] != '' and R['100']['seconds'] != ''
        neg = R['300']['result'] == 'NOT_TESTED' and 'cannot fill two disjoint samples' in R['300']['note'] and [r['family'] for r in R2] == ['AbnSat01', 'AbnSat02'] and 'no --families given' in out
        ok('P05 PR2 robust: caps and disjoint samples', pos and neg, f"POS- caps 30 and 100 compared on two disjoint samples (Spearman {R['30'].get('spearman_column_divergence')} / {R['100'].get('spearman_column_divergence')}): {pos}; "
           f"NEG- cap 300 with a pool of 340 is NOT_TESTED; without --families the tool takes the largest families: {neg}")
        # ---- P06
        keep = dict(sp.CFG); cap0 = sp.CAP
        try: sp.apply_config(dict(capp=10)); unk = False
        except SystemExit as e: unk = 'unknown key capp' in str(e)
        sp.apply_config(dict(cap=120)); capok = sp.CAP == 120; sp.apply_config(dict(cap=cap0))
        sp.CFG['named_pairs'] = ['Abn:AbnSat01|Abn:AbnSat02', 'Abn:AbnSat01|Zzz:ZzzSat01']; npairs = sp.named_pairs(['Abn']); sp.CFG.clear(); sp.CFG.update(keep)
        o = sp.orient_all('ACGTTG' * 4, 'GTTGAC' * 4); o2 = sp.orient_all('ACGGTCATTGACCAGTTAGCAGGA', sp.rc('ACGGTCATTGACCAGTTAGCAGGA'[5:] + 'ACGGT'))
        ok('P06 settings [profiles], named pairs, equivalent rotations', unk and capok and npairs == [('Abn', 'AbnSat01', 'Abn', 'AbnSat02')] and len(o[4]) == 4 and len(o2[4]) == 1 and o2[0] == '-',
           f'NEG- unknown key stops: {unk}; POS- key sets the constant: {capok}; named pairs of the call only: {npairs}; periodic copy {len(o[4])} rotations, unique copy {len(o2[4])} on strand {o2[0]}')
    finally: shutil.rmtree(root, ignore_errors=True)
    n = sum(1 for _, c in RES if c); print(f'test_sat_profiles_closure: {n}/{len(RES)} PASS'); sys.exit(0 if n == len(RES) else 1)


if __name__ == '__main__':
    main()
