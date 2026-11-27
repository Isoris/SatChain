#!/usr/bin/env python3
"""
35_array_definition_sweep.py  (v4.5.1; A03/A04/A05 array definition:
SRC-03 window/lag sweeps, S-A09 change-point segmentation, S-A11 hidden
(semi-)Markov segmentation, S-A14 mixed-domain splitting, S-A10 multiscale)

Every strategy below produces its OWN candidate interval set; candidates are
crosswalked to the baseline arrays by genomic overlap (02_compare semantics)
and never replace or renumber them.

  rescans   02_satellite_arrays.py run genome-wide with other scanner
            parameters (window/step, lag range incl. 2-39 bp primitive lags,
            identity threshold), each into array_definition/<config>/
  S_hmm2    two-state Gaussian HMM (background / array) Viterbi path over the
            per-window lag-identity profile of the baseline scan; geometric
            durations, minimum array duration 2 windows (semi-Markov floor)
  S_cpt     binary-segmentation change points (BIC-like penalty) on the same
            profile; segments whose mean identity >= threshold are candidates
  S_period_split  baseline arrays split where the per-window period mode
            changes (>15 %) for >= 2 consecutive windows (mixed domains)

Outputs (<out>/array_definition/):
  35_candidates.tsv, 35_vs_baseline.tsv, 35_strategy_summary.tsv,
  <config>/02_satellite_arrays.tsv ... for each rescan
"""
import argparse, collections, csv, gzip, importlib.util, math, os, subprocess, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
spec = importlib.util.spec_from_file_location('cmp02', os.path.join(HERE, '02_compare_array_strategies.py'))
CMP = importlib.util.module_from_spec(spec); spec.loader.exec_module(CMP)

RESCANS = {
    'win5k_step2500':   ['--win', '5000', '--step', '2500'],
    'win20k_step10k':   ['--win', '20000', '--step', '10000'],
    'lag2_1000':        ['--lag-min', '2'],
    'lag40_2000':       ['--lag-max', '2000'],
    'id030_exc003':     ['--id-thresh', '0.30', '--excess', '0.03'],
    'id045_exc010':     ['--id-thresh', '0.45', '--excess', '0.10'],
}


def load_sidecar(path):
    per = collections.defaultdict(list)
    with gzip.open(path, 'rt') as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            # primitive period: the winning lag alternates with its harmonics
            per[r['chrom']].append((int(r['start']), int(r['end']), r['primitive_period'], r['lag_identity_max']))
    for c in per: per[c].sort()
    return per


def viterbi_2state(x, mu0, sd0, mu1, sd1, stay0=0.98, stay1=0.90):
    """returns state path (0 background, 1 array)"""
    n = len(x)
    lp = np.empty((n, 2)); bt = np.zeros((n, 2), dtype=np.int8)
    def ll(v, mu, sd): return -0.5 * ((v - mu) / sd) ** 2 - math.log(sd)
    e0 = ll(x, mu0, sd0); e1 = ll(x, mu1, sd1)
    lp[0] = [math.log(0.95) + e0[0], math.log(0.05) + e1[0]]
    T = np.log(np.array([[stay0, 1 - stay0], [1 - stay1, stay1]]))
    for i in range(1, n):
        for s in (0, 1):
            c = lp[i - 1] + T[:, s]
            bt[i, s] = int(np.argmax(c)); lp[i, s] = c[bt[i, s]] + (e0[i] if s == 0 else e1[i])
    path = np.zeros(n, dtype=np.int8); path[-1] = int(np.argmax(lp[-1]))
    for i in range(n - 1, 0, -1): path[i - 1] = bt[i, path[i]]
    return path


def runs(mask, starts, ends, min_len=2):
    out = []; i = 0; n = len(mask)
    while i < n:
        if mask[i]:
            j = i
            while j < n and mask[j]: j += 1
            if j - i >= min_len: out.append((starts[i], ends[j - 1]))
            i = j
        else: i += 1
    return out


def binary_segmentation(x, pen):
    """change points by recursive best split with cost = sum of squared deviations"""
    cps = []
    def rec(lo, hi):
        n = hi - lo
        if n < 4: return
        seg = x[lo:hi]; cs = np.cumsum(seg); cs2 = np.cumsum(seg ** 2)
        tot = cs2[-1] - cs[-1] ** 2 / n
        k = np.arange(1, n)
        left = cs2[k - 1] - cs[k - 1] ** 2 / k
        right = (cs2[-1] - cs2[k - 1]) - (cs[-1] - cs[k - 1]) ** 2 / (n - k)
        gain = tot - (left + right)
        j = int(np.argmax(gain))
        if gain[j] > pen:
            cps.append(lo + j + 1); rec(lo, lo + j + 1); rec(lo + j + 1, hi)
    rec(0, len(x))
    return sorted(cps)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--genome', required=True); ap.add_argument('--out', required=True); ap.add_argument('--tag', required=True)
    ap.add_argument('--threads', type=int, default=3)
    ap.add_argument('--configs', default=','.join(RESCANS), help='subset of rescan configs, or "none"')
    ap.add_argument('--id-thresh', type=float, default=0.34)
    a = ap.parse_args()
    P = lambda f: os.path.join(a.out, f)
    D = P('array_definition'); os.makedirs(D, exist_ok=True)
    run_id = os.environ.get('RUN_ID', 'na')

    base = [dict(candidate_id=r['array_id'], chrom=r['chrom'], start=int(r['start_0based']), end=int(r['end']),
                 score=r['lag_identity_max'], n_windows=r['n_windows'], period=int(r['period_mode_bp']))
            for r in csv.DictReader(open(P('02_satellite_arrays.tsv')), delimiter='\t')]
    cands = []     # (strategy, chrom, start, end, score, n)

    # ---- rescans (genome-wide, parallel, each single-threaded)
    cfgs = [c for c in a.configs.split(',') if c and c != 'none' and c in RESCANS]
    procs = []
    env = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    for cfg in cfgs:
        od = os.path.join(D, cfg); os.makedirs(od, exist_ok=True)
        if os.path.exists(os.path.join(od, '02_satellite_arrays.tsv')):
            print(f'    rescan {cfg}: cached'); continue
        cmd = [sys.executable, os.path.join(HERE, '02_satellite_arrays.py'), '--genome', a.genome, '--trf', P('01_trf_calls_extended.tsv'),
               '--tag', a.tag, '--out', od, '--threads', '1'] + RESCANS[cfg]
        procs.append((cfg, subprocess.Popen(cmd, stdout=open(os.path.join(od, 'rescan.log'), 'w'), stderr=subprocess.STDOUT, env=env)))
        while sum(1 for _, p in procs if p.poll() is None) >= max(1, a.threads):
            time.sleep(5)                     # throttle: at most --threads rescans at once
    for cfg, p in procs:
        rc = p.wait(); print(f'    rescan {cfg}: exit {rc}')
    for cfg in cfgs:
        f = os.path.join(D, cfg, '02_satellite_arrays.tsv')
        if not os.path.exists(f): continue
        for r in csv.DictReader(open(f), delimiter='\t'):
            cands.append((f'S_rescan_{cfg}', r['chrom'], int(r['start_0based']), int(r['end']), r['lag_identity_max'], r['n_windows']))

    # ---- segmentation strategies on the baseline per-window profile
    sw = P('02_scan_windows.tsv.gz')
    if os.path.exists(sw):
        per = load_sidecar(sw)
        allv = np.array([float(v) for rows in per.values() for _, _, _, v in rows if v != 'NA'])
        mu0, sd0 = float(np.median(allv)), float(np.std(allv[allv < a.id_thresh]) + 1e-3)
        hi = allv[allv >= a.id_thresh]
        mu1, sd1 = (float(np.mean(hi)), float(np.std(hi) + 1e-3)) if len(hi) > 10 else (a.id_thresh + 0.1, 0.05)
        pen_scale = 2.0 * sd0 ** 2
        for c, rows in per.items():
            x = np.array([float(v) if v != 'NA' else mu0 for _, _, _, v in rows])
            st = [r[0] for r in rows]; en = [r[1] for r in rows]
            path = viterbi_2state(x, mu0, sd0, mu1, sd1)
            for s, e in runs(path == 1, st, en):
                cands.append(('S_hmm2', c, s, e, round(float(x[(np.array(st) >= s) & (np.array(st) < e)].mean()), 4), int((e - s) / 5000)))
            cps = binary_segmentation(x, pen_scale * math.log(max(2, len(x))))
            bounds = [0] + cps + [len(x)]
            # consecutive above-threshold segments are one array (change points
            # inside an array mark internal structure, not array boundaries)
            above = [(bounds[i], bounds[i + 1]) for i in range(len(bounds) - 1)
                     if float(x[bounds[i]:bounds[i + 1]].mean()) >= a.id_thresh]
            merged = []
            for lo, hi_ in above:
                if merged and lo == merged[-1][1]: merged[-1][1] = hi_
                else: merged.append([lo, hi_])
            for lo, hi_ in merged:
                if hi_ - lo >= 2:
                    cands.append(('S_cpt', c, st[lo], en[hi_ - 1], round(float(x[lo:hi_].mean()), 4), hi_ - lo))
            # mixed-domain split of baseline arrays by per-window period runs
            wmap = {r[0]: r for r in rows}
            for b in base:
                if b['chrom'] != c: continue
                ws = [wmap[k] for k in range(b['start'], b['end'] - 5000, 5000) if k in wmap and wmap[k][2] not in ('-1', 'NA')]
                if len(ws) < 4: continue
                pers = [int(w[2]) for w in ws]
                # same domain when the periods are within 15 % OR harmonic
                # multiples of each other (113/226/452 are one unit)
                def same_domain(pr, mode):
                    r = math.log2(max(pr, 1) / max(mode, 1))
                    return abs(r - round(r)) <= math.log2(1.15)
                segs = []; cur = [ws[0]]
                for w, pr in zip(ws[1:], pers[1:]):
                    mode = collections.Counter(int(z[2]) for z in cur).most_common(1)[0][0]
                    if same_domain(pr, mode): cur.append(w)
                    else: segs.append(cur); cur = [w]
                segs.append(cur)
                segs = [s_ for s_ in segs if len(s_) >= 2]
                if len(segs) >= 2:
                    for s_ in segs:
                        mode = collections.Counter(int(z[2]) for z in s_).most_common(1)[0][0]
                        cands.append(('S_period_split', c, s_[0][0], s_[-1][1], mode, len(s_)))
    else:
        print('    02_scan_windows.tsv.gz absent: HMM / change-point / period-split strategies skipped')

    # ---- crosswalk
    by_s = collections.defaultdict(list)
    for s_, c, s, e, sc, n in cands: by_s[s_].append((c, s, e, sc, n))
    base_cmp = [dict(candidate_id=b['candidate_id'], chrom=b['chrom'], start=b['start'], end=b['end']) for b in base]
    base_bp = sum(b['end'] - b['start'] for b in base)
    with open(os.path.join(D, '35_candidates.tsv'), 'w', newline='') as fh, \
         open(os.path.join(D, '35_vs_baseline.tsv'), 'w', newline='') as fx, \
         open(os.path.join(D, '35_strategy_summary.tsv'), 'w', newline='') as fs:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); wx = csv.writer(fx, delimiter='\t', lineterminator='\n'); ws = csv.writer(fs, delimiter='\t', lineterminator='\n')
        w.writerow(['strategy_id', 'candidate_id', 'chrom', 'start_0based', 'end', 'interval_bp', 'strategy_score', 'n_windows', 'identity_status'])
        wx.writerow(['strategy_id', 'candidate_id', 'matched_scan_array_id', 'overlap_bp', 'reciprocal_candidate', 'reciprocal_scan', 'relationship'])
        ws.writerow(['strategy_id', 'n_candidates', 'total_bp', 'fraction_of_baseline_bp_recovered', 'fraction_of_candidate_bp_in_baseline',
                     'n_unmatched', 'n_reciprocal_gt50', 'n_split_or_merge', 'n_baseline_arrays_hit', 'run_id'])
        for s_, items in sorted(by_s.items()):
            views = []
            for i, (c, s, e, sc, n) in enumerate(sorted(items), 1):
                cid = f'{s_}_C{i:06d}'
                w.writerow([s_, cid, c, s, e, e - s, sc, n, 'UNRESOLVED_CANDIDATE'])
                views.append(dict(candidate_id=cid, chrom=c, start=s, end=e))
            rel = CMP.compare(base_cmp, views)
            for r in rel: wx.writerow([s_, r['candidate_id'], r['matched_scan_array_id'], r['overlap_bp'], r['reciprocal_candidate'], r['reciprocal_scan'], r['relationship']])
            tot = sum(v['end'] - v['start'] for v in views)
            ov_b = CMP_inter(views, base_cmp); ov_c = CMP_inter(base_cmp, views)
            ws.writerow([s_, len(views), tot, round(ov_b / max(1, base_bp), 4), round(ov_c / max(1, tot), 4) if tot else 'NA',
                         sum(1 for r in rel if r['relationship'] == 'UNMATCHED'), sum(1 for r in rel if r['relationship'] == 'RECIPROCAL_GT50'),
                         sum(1 for r in rel if r['relationship'] == 'OVERLAP_SPLIT_OR_MERGE_REVIEW'),
                         len({r['matched_scan_array_id'] for r in rel if r['matched_scan_array_id'] != 'NA'}), run_id])
    print(f'    array definition: {len(by_s)} strategies, {len(cands)} candidates -> {D}')


def CMP_inter(a, b):
    """union-aware overlap bp of interval set b covered by set a (both lists of dicts)"""
    by = collections.defaultdict(list)
    for r in a: by[r['chrom']].append((r['start'], r['end']))
    tot = 0
    for c, iv in by.items():
        iv.sort(); merged = []
        for s, e in iv:
            if merged and s <= merged[-1][1]: merged[-1][1] = max(merged[-1][1], e)
            else: merged.append([s, e])
        by[c] = merged
    tb = collections.defaultdict(list)
    for r in b: tb[r['chrom']].append((r['start'], r['end']))
    for c, iv in tb.items():
        iv.sort(); merged = []
        for s, e in iv:
            if merged and s <= merged[-1][1]: merged[-1][1] = max(merged[-1][1], e)
            else: merged.append([s, e])
        A = by.get(c, []); i = j = 0
        while i < len(A) and j < len(merged):
            lo = max(A[i][0], merged[j][0]); hi = min(A[i][1], merged[j][1])
            if hi > lo: tot += hi - lo
            if A[i][1] < merged[j][1]: i += 1
            else: j += 1
    return tot


if __name__ == '__main__':
    main()
