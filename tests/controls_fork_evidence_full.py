"""tests/controls_fork_evidence_full.py (SatChain v5.0; split from tests/test_fork_evidence.py in round F1c, 2026-11-29): the FULL planted control grid of
fork_evidence.py (run_controls: 8,400 stretches in 486 cells, both micro-motif ranges, three test versions) with every assertion on the thresholds and
counts of record, UNCHANGED from the test file it came from. This is a STATISTICAL CONTROL STEP, not a 5-minute test (author rule: a long control grid is
not a test): measured 2026-11-29, one process: 41 s fixed-lag controls + 17 s to draw the stretches + about 17 min of evaluations (0.05-0.65 s per
stretch); with 2 workers about 10-15 min on a free machine, more than 30 min on a loaded one. Nothing was removed from the control coverage by the split:
the same grid runs in every real run of stage fork_evidence (evidence_controls.tsv, evidence_validation_cells.tsv), and gate gpromote reads its cells.
FORK_EVIDENCE_CONTROLS_CACHE = a controls pickle of THIS code version (fork_evidence.py --controls-cache): the grid is then read, not recomputed (seconds).
--write-cache <file>: save the computed controls as such a pickle.
usage: python -B -P -X utf8 tests/controls_fork_evidence_full.py [--write-cache controls.pkl]"""
import os, random, sys, tempfile, time
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.join(HERE, '..', 'code'); sys.path.insert(0, CODE)
import numpy as np
import fork_evidence as fe, module_test


def main():
    T0 = time.time()
    # ---- synthetic controls: thresholds of both versions (v1 = the v4.9 lane value for motifs 1-6 bp, same seed, same draws)
    # FORK_EVIDENCE_CONTROLS_CACHE = a controls pickle written by fork_evidence.py --controls-cache with THIS code version: the controls are then
    # read, not recomputed (about 15 minutes with 3 workers), here and in the end-to-end runs below
    cache0 = os.environ.get('FORK_EVIDENCE_CONTROLS_CACHE', '')
    if cache0 and os.path.exists(cache0):
        import pickle
        with open(cache0, 'rb') as fh: thr, rows, summ = pickle.load(fh)
        for v in thr: fe.THR[v].update(thr[v])
        print('controls read from', cache0)
    else:      # computed here once (2 workers) and handed to the end-to-end runs below as their controls cache
        with Pool(2) as pool: rows, summ = fe.run_controls(lambda f, xs: pool.map(f, xs, chunksize=1))
        import pickle
        cache0 = os.path.join(tempfile.mkdtemp(prefix='fe_ctl_'), 'controls.pkl')
        with open(cache0, 'wb') as fh: pickle.dump((fe.THR, rows, summ), fh)
    d6, f6 = fe.THR[1][6]; assert abs(d6 - 0.0041) < 5e-5 and 0.4 < f6 < 0.9, (d6, f6)
    pos = [r for r in rows if r['control'] == 'POS-synthetic' and r['micro_motif_range'] == '1-6']; assert len(pos) == 600 and sum(r['gr2_lag_rule_pass'] for r in pos) == 600
    def rec(control, col, lab='monomer_satellite', **kw):
        x = [r for r in rows if r['control'] == control and r['micro_motif_range'] == '1-6' and all(r[k] == v for k, v in kw.items())]; return sum(1 for r in x if r[col] == lab) / max(1, len(x)), len(x)
    print('thresholds', fe.THR)
    for c in ('POS-synthetic', 'POS-synthetic-grid', 'POS-synthetic-polyA-unit', 'POS-synthetic-lattice-offset', 'NEG-shuffled-grid', 'NEG-microsat', 'NEG-microsat-v2'):
        print(f'  {c}: monomer_satellite v2 {rec(c, "evidence_label")[0]:.3f}, v1 {rec(c, "evidence_label_fixedlag")[0]:.3f}; motif_tract v2 {rec(c, "evidence_label", "motif_tract")[0]:.3f}, v1 {rec(c, "evidence_label_fixedlag", "motif_tract")[0]:.3f} (n = {rec(c, "evidence_label")[1]})')
    assert rec('POS-synthetic', 'evidence_label')[0] >= 0.98                                   # units 10-99 bp, 1 % indels: v2 keeps the v1 recovery
    assert rec('POS-synthetic-grid', 'evidence_label')[0] >= 0.95 and rec('POS-synthetic-grid', 'evidence_label')[0] >= rec('POS-synthetic-grid', 'evidence_label_fixedlag')[0]
    assert rec('POS-synthetic-lattice-offset', 'evidence_label')[0] >= 0.9 > rec('POS-synthetic-lattice-offset', 'evidence_label_fixedlag')[0]
    assert rec('POS-synthetic-polyA-unit', 'evidence_label')[0] >= 0.9 and rec('POS-synthetic-polyA-unit', 'evidence_label')[0] >= rec('POS-synthetic-polyA-unit', 'evidence_label_fixedlag')[0]
    assert rec('NEG-shuffled-grid', 'evidence_label')[0] <= 0.06 and rec('NEG-shuffled-grid', 'evidence_label', 'motif_tract')[0] <= 0.02
    assert rec('NEG-microsat-v2', 'evidence_label')[0] <= 0.03 and rec('NEG-microsat', 'evidence_label')[0] <= 0.03 and rec('NEG-microsat-v2', 'evidence_label', 'motif_tract')[0] >= 0.97
    # strand-aware reading (round 3): inverted tandems are seen, direct tandems stay direct, shuffles and microsatellites stay where they were
    ori = lambda c, o: rec(c, 'periodicity_orientation', o)[0]
    for c in ('POS-inverted-tandem', 'POS-two-domain', 'NEG-palindromic-unit', 'POS-synthetic-grid', 'NEG-shuffled-grid'):
        print(f'  {c}: monomer_satellite v2 {rec(c, "evidence_label")[0]:.3f}, strand-aware {rec(c, "evidence_label_strand_aware")[0]:.3f}; orientation direct {ori(c, "direct"):.3f} inverted {ori(c, "inverted"):.3f} both {ori(c, "both"):.3f} none {ori(c, "none"):.3f} (n = {rec(c, "evidence_label")[1]})')
    assert rec('POS-inverted-tandem', 'evidence_label_strand_aware')[0] >= 0.9 and ori('POS-inverted-tandem', 'inverted') >= 0.9
    assert rec('POS-two-domain', 'evidence_label')[0] >= 0.9 and rec('POS-two-domain', 'evidence_label_strand_aware')[0] >= 0.9 and ori('POS-two-domain', 'inverted') <= 0.05
    assert ori('NEG-palindromic-unit', 'inverted') <= 0.05 and rec('NEG-palindromic-unit', 'unit_self_revcomp', 'yes')[0] == 1.0
    assert ori('POS-synthetic-grid', 'direct') >= 0.97 and ori('POS-synthetic-grid', 'inverted') <= 0.01 and rec('POS-synthetic-grid', 'evidence_label_strand_aware')[0] >= 0.95
    assert rec('NEG-shuffled-grid', 'evidence_label_strand_aware')[0] <= 0.06 and rec('NEG-microsat-v2', 'evidence_label_strand_aware', 'motif_tract')[0] >= 0.97
    # ---- 2026-11-29 (decisions FE1-FE9). The controls added today are drawn AFTER the old ones: the thresholds of the code before today are reproduced to the last digit
    # (values of the baseline run of this test on the code of 2026-11-28)
    BASE = {1: {6: (0.004128685929668009, 0.681979), 9: (0.0030064755653659184, 0.668472)}, 2: {6: (0.05627771645284791, 0.5923449113163735), 9: (0.09917645947757173, 0.5388983500237863)},
            3: {6: (0.05797037297938289, 0.5923449113163735), 9: (0.11496005817153274, 0.5388983500237863)}}
    assert all(abs(fe.THR[v][mm][i] - BASE[v][mm][i]) < 1e-12 for v in BASE for mm in BASE[v] for i in (0, 1)), ('thresholds moved', fe.THR)
    cells = fe.control_cells(rows, '1-6'); srows = fe.strand_controls(); cells += fe.strand_cells(srows); VAL = fe.validate_checks(cells)
    def cellrate(chk, kind, pred=lambda c: True):
        x = [c for c in cells if c['check'] == chk and c['kind'] == kind and pred(c['cell'])]; return sum(c['called'] for c in x), sum(c['n'] for c in x)
    print('  per-cell validation of the planted controls (every POS- cell >= 0.80, every NEG- category <= 0.05):')
    for chk in fe.CHECKS: print(f'    {chk}: {VAL[chk]["validation"]} | {VAL[chk]["text"]}' + (f' | failing: {VAL[chk]["failing"][:3]}' if VAL[chk]['failing'] else ''))
    assert set(VAL) == set(fe.CHECKS) and all(v['validation'] in ('VALIDATED', 'FAILED_VALIDATION') for v in VAL.values()), VAL      # every check has its POS- and NEG- cells
    # FE1: NEG- of the module test (E copies at random places) is rarely called; planted regular modules are
    k, n = cellrate('FE1_module_test', 'NEG'); kp, np_ = cellrate('FE1_module_test', 'POS'); print(f'    FE1 module test: POS- regular {kp}/{np_}, NEG- scattered {k}/{n}'); assert n == 100 and np_ == 100, (k, n, kp, np_)
    # FE2: low-share planted modules reach the rescue lane; a monomer with one tract per copy can be called by the module test too (why the lane is never promoted)
    kp, np_ = cellrate('FE2_rescue_lane', 'POS'); k, n = cellrate('FE2_rescue_lane', 'NEG'); print(f'    FE2 rescue lane: POS- low-share modules {kp}/{np_}, NEG- monomer with one tract per copy {k}/{n}'); assert np_ == 100 and n == 48, (kp, np_, k, n)
    # author follow-up 2026-11-29: (a) with the min-gap null the E copies at random places are no longer called (before: 26 of 100, all at tracts near the minimum);
    # (b) with the monomer guard no monomer with one tract per copy is supported in the rescue lane (before: 43 of 48); the planted low-share modules are then not
    # supported either (inside one array they are the same structure), so the lane stays unvalidated: both numbers are printed, before and after
    kb, nb = cellrate('FE1_module_test', 'REPORTED', lambda c: c == 'BEFORE (uniform + phase nulls) | NEG-synthetic-compound-scattered'); ka, na = cellrate('FE1_module_test', 'NEG')
    print(f'    FE1 NEG- scattered E copies called: before {kb}/{nb}, after (min-gap null) {ka}/{na}; by tract length after: ' + '; '.join(f"{c['cell'].split(' | ')[-1]} {c['called']}/{c['n']}" for c in cells if c['check'] == 'FE1_module_test' and c['cell'].startswith('NEG-synthetic-compound-scattered | tract')))
    print('    FE1 POS- regular modules after, by tract length: ' + '; '.join(f"{c['cell'].split(' | ')[-1]} {c['called']}/{c['n']}" for c in cells if c['check'] == 'FE1_module_test' and c['cell'].startswith('regular modules by tract length')))
    assert kb == 26 and nb == 100 and ka / na <= 0.05, (kb, nb, ka, na)
    kb, nb = cellrate('FE2_rescue_lane', 'REPORTED', lambda c: c == 'BEFORE (no monomer guard, uniform + phase nulls) | NEG-monomer-with-tract'); ka, na = cellrate('FE2_rescue_lane', 'NEG'); kpa, npa = cellrate('FE2_rescue_lane', 'POS')
    print(f'    FE2 NEG- monomers with one tract per copy supported in the rescue lane: before {kb}/{nb}, after (monomer guard) {ka}/{na}; POS- low-share modules after {kpa}/{npa}'); assert kb == 43 and ka == 0 and VAL['FE2_rescue_lane']['validation'] == 'FAILED_VALIDATION', (kb, ka)
    low = [r for r in rows if r['control'] == 'POS-synthetic-compound-lowshare' and r['micro_motif_range'] == '1-6']; assert low and all(r['evidence_label'] != 'compound_module' for r in low), 'a rescue-lane unit was promoted to compound_module'
    assert sum(1 for r in low if r['compound_screen'] == 'rescue_lane_share_lt_0p50') >= 0.95 * len(low)
    # FE3: short planted monomers (10-30 bp) are monomer_satellite; no planted motif tract is promoted, whatever its motif period
    kp, np_ = cellrate('FE3_short_monomer_label', 'POS'); k, n = cellrate('FE3_short_monomer_label', 'NEG', lambda c: c.startswith('NEG-microsat-v2')); print(f'    FE3 short monomers: POS- {kp}/{np_}, NEG- motif tracts promoted {k}/{n}')
    assert np_ == 4 * 9 * 8 and kp / np_ >= 0.97 and n == 630 and k == 0, (kp, np_, k, n)
    # FE4: scattered sister variants get the label and series support; an unrelated unit of similar length gets NO series support
    kp, np_ = cellrate('FE4_array_run_series', 'POS'); k, n = cellrate('FE4_array_run_series', 'NEG'); print(f'    FE4 array run: POS- interleaved variants {kp}/{np_}, NEG- unrelated inserts with series support {k}/{n}'); assert np_ == 72 and kp / np_ >= 0.90 and n == 72 and k == 0, (kp, np_, k, n)
    # FE5: with the rescue reading the 3x multiples whose sub-units are 15 % apart are recovered; a unit of three unrelated blocks gets no submultiple
    kp, np_ = cellrate('FE5_r1_with_rescue', 'POS', lambda c: c == 'sub-units 0.15 apart'); kb, nb = cellrate('FE5_r1_with_rescue', 'REPORTED', lambda c: c.startswith('sub-units 0.15 apart | R1 alone')); k, n = cellrate('FE5_r1_with_rescue', 'NEG')
    print(f'    FE5 3x multiples 15 % apart: R1 alone {kb}/{nb}, R1 or rescue {kp}/{np_}; NEG- distinct 3-block units with a submultiple {k}/{n}'); assert np_ == 50 and kp >= kb and kp / np_ >= 0.90 and n == 50 and k / n <= 0.05, (kp, np_, kb, k, n)
    # FE6: copy-strand controls: the step-03 rule is confident and right on direct units; the strict rule abstains more and is never more wrong
    k3, n3 = cellrate('FE6_copy_strand_margin3', 'POS'); ks, ns = cellrate('FE6_copy_strand_margin10_id80', 'POS'); w3, _ = cellrate('FE6_copy_strand_margin3', 'NEG'); ws, nw = cellrate('FE6_copy_strand_margin10_id80', 'NEG')
    print(f'    FE6 copy strand: margin >= 3 correct {k3}/{n3}, wrong {w3}/{nw}; margin >= 10 and identity >= 80 % correct {ks}/{ns}, wrong {ws}/{nw}'); assert k3 / n3 >= 0.95 and ks <= k3 and ws <= w3 and w3 / nw <= 0.01, (k3, n3, ks, w3, ws)
    # FE8: one more control type each way; the estimate stays a report
    kp, np_ = cellrate('FE8_transition_estimate', 'POS'); k, n = cellrate('FE8_transition_estimate', 'NEG'); kg, ng_ = cellrate('FE8_transition_estimate', 'NEG', lambda c: 'NEG-gap-direct' in c)
    print(f'    FE8 transition estimate: POS- located {kp}/{np_}; NEG- reported on a direct tandem {k}/{n} (with a run of N: {kg}/{ng_})'); assert np_ == 96 and ng_ == 48 and kg == 0, (np_, ng_, kg)      # a run of N inside a direct tandem is not reported as a transition
    out = sys.argv[sys.argv.index('--write-cache') + 1] if '--write-cache' in sys.argv else ''
    if out:
        import pickle, shutil
        if os.path.abspath(out) != os.path.abspath(cache0): shutil.copyfile(cache0, out)
        print('controls cache written:', out)
    if cache0 != os.environ.get('FORK_EVIDENCE_CONTROLS_CACHE', ''):
        import shutil; shutil.rmtree(os.path.dirname(cache0), ignore_errors=True)
    print(f'controls_fork_evidence_full: all passed in {time.time() - T0:.0f} s')


if __name__ == '__main__':
    main()
