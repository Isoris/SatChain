"""epm_build.py (2026-11-23) - Task 1 (period-aware E-copy table, stage 1) + Task 2 (nested periodicity per E family) + Task 3 (E71 / E90
spacing definitions). Exploratory, v4 catalogue. Read-only inputs; writes into <lane>/RESULTS only. usage: python -I epm_build.py

Per E copy (one row of E_GENOME_TABLE_2026-11-22.tsv):
  host_local_period_bp     lag identity on the genome window copy +-300 bp, lags 1-300, ALL E copies of the table masked (so the
                           period is that of the substrate, not of the E series); period = smallest lag with identity >= max - 0.05;
                           kept when identity >= 0.50 (host_local_lag_identity reported).
  host_primitive_motif     majority unit at that period, reduced to its primitive and written as the canonical rotation (both strands);
                           periods > 12 bp: '<p>-bp unit'.
  detector_*               largest-overlap stretch of underdetected_2026-11-20/detector_scan_<G>.tsv.gz (independent SatChain detector).
  host_sat_monomer_period_bp  step-03 monomer (out/fClaHyb_<G>_satellites/03_monomer_copies.tsv) of a class with consensus >= 100 bp
                           that contains the copy midpoint (local class of the array, never a family number).
  host_period_bp / host_period_source / host_repeat_class  = monomer period >= 100 if present, else local period, else detector
                           primitive period; class microsatellite 1-9 / minisatellite 10-99 / satellite >= 100 / no_period_detected.
  E_to_E_spacing_bp        start-to-start distance to the previous copy of the same E family in the same SAT_run (same direct /
                           proximity status); intervening_tract_bp = start - previous end (end-to-start).
  flank_tract_left_bp / _right_bp  contiguous sequence next to the copy that repeats at the host period (base equal to the base one
                           period away, <= 2 mismatches per 10 bp, stops at another E copy), host period <= 99 bp, cap 1000 bp.
  E_call_shift_stable      yes when the copy keeps >= 4 informative bases (eg_common rule) under 9 boundary/phase perturbations
                           (start/end -2..+2, whole-copy shift +-2); copy-level only. The module-level phase_shift_stable column is
                           added by epm_modules.py.
  direct_run_overlap       yes = copy overlaps its SAT run (host_distance_bp 0); proximity-only = nearest run within 2.5 kb.
  E_model_status           status in the HMM LIBRARY_INDEX (6 families, all FAIL / no model); others not_in_HMM_lane.
"""
import os, sys, time, collections, bisect
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from epm_common import *

t0 = time.time()
def log(*a): print(f'[{time.time() - t0:7.1f}s]', *a, flush=True)


def load_detector(G):
    d = collections.defaultdict(list)
    for r in read_tsv(DETECTOR.format(G=G)):
        d[r['chrom']].append((int(r['start']), int(r['end']), int(r['period_bp']), int(r['primitive_bp']), r['unit'], float(r['lag_identity'])))
    for c in d: d[c].sort()
    return d


def best_overlap(lst, starts, s, e, maxlen=20000):
    i = bisect.bisect_left(starts, s - maxlen); best = None; bo = 0
    while i < len(lst) and lst[i][0] < e:
        o = min(e, lst[i][1]) - max(s, lst[i][0])
        if o > bo: bo, best = o, lst[i]
        i += 1
    return best


def load_step03(G, arrays):
    cons = read_tsv(f'{STEP03.format(G=G)}/03_array_consensus.tsv')
    keep = {(r['array_id'], r['monomer_class']): int(r['consensus_length_bp']) for r in cons
            if r['array_id'] in arrays and int(r['consensus_length_bp']) >= 100}
    log(G, 'step-03 classes >= 100 bp in E-bearing arrays:', len(keep))
    mono = collections.defaultdict(list)
    if not keep: return mono, keep
    with open(f'{STEP03.format(G=G)}/03_monomer_copies.tsv', encoding='utf-8') as fh:
        h = fh.readline().rstrip('\n').split('\t'); ix = {k: i for i, k in enumerate(h)}
        ia, ic, i0, i1, ip, im = ix['array_id'], ix['chrom'], ix['genomic_start_0based'], ix['genomic_end'], ix['expected_period_bp'], ix['monomer_class']
        for line in fh:
            f = line.split('\t', im + 2)
            if (f[ia], f[im]) in keep:
                mono[f[ic]].append((int(f[i0]), int(f[i1]), int(f[ip]), f[ia] + ':' + f[im]))
    for c in mono: mono[c].sort()
    log(G, 'step-03 monomers kept:', sum(len(v) for v in mono.values()))
    return mono, keep


def tract_len(m, hard):
    """m = bool periodic-match flags walking away from the copy; hard = bool stop flags (other E copy)."""
    n = len(m)
    if n == 0: return 0
    stop = n
    hs = np.flatnonzero(hard)
    if len(hs): stop = int(hs[0])
    bad = (~m[:stop]).astype(np.int32)
    if len(bad) >= 1:
        cs = np.concatenate([[0], np.cumsum(bad)])
        j = np.arange(1, len(bad) + 1); cnt = cs[j] - cs[np.maximum(0, j - 10)]
        over = np.flatnonzero(cnt > 2)
        if len(over): stop = min(stop, int(over[0]))
    ok = np.flatnonzero(m[:stop])
    return int(ok[-1]) + 1 if len(ok) else 0


PERTURB = [(0, 0, 0), (-2, -2, 0), (-2, 2, 0), (2, -2, 0), (2, 2, 0), (-1, 1, 0), (1, -1, 0), (0, 0, -2), (0, 0, 2)]


def main():
    os.makedirs(RES, exist_ok=True)
    rows = read_tsv(E_TABLE_IN); log('E copies', len(rows))
    hmm = {r['family']: r['status'] for r in read_tsv(HMM_INDEX)} if os.path.exists(HMM_INDEX) else {}   # v5.0: optional layer (stage e_hmm)
    cat = {G: {r['run_id']: r for r in read_tsv(CAT59.format(G=G))} for G in GENOMES}
    for i, r in enumerate(rows): r['_i'] = i
    for G in GENOMES:
        GR = [r for r in rows if r['species'] == G]
        det = load_detector(G); dst = {c: [x[0] for x in v] for c, v in det.items()}
        mono, keep = load_step03(G, {r['SAT_array'] for r in GR}); mst = {c: [x[0] for x in v] for c, v in mono.items()}
        fai = Fai(G); byc = collections.defaultdict(list)
        for r in GR: byc[r['LG']].append(r)
        for c in sorted(byc):
            seqb = fai.chrom(c); a_all = encode(seqb); L = len(a_all)
            emask = np.zeros(L, bool)
            for r in byc[c]: emask[int(r['E_start']):int(r['E_end'])] = True
            for r in byc[c]:
                s, e = int(r['E_start']), int(r['E_end'])
                w0, w1 = max(0, s - FLANK_WIN), min(L, e + FLANK_WIN)
                a = a_all[w0:w1]; valid = ~emask[w0:w1]
                l0, l1 = max(0, s - WIN) - w0, min(L, e + WIN) - w0
                prof = lag_profile(a[l0:l1], valid[l0:l1]); p, pid = pick_period(prof)
                r['host_local_lag_identity'] = round(pid, 3) if pid == pid else ''
                lp = p if (p and pid >= MIN_LAG_ID) else None
                r['host_local_period_bp'] = lp or ''
                if lp and lp <= 12:
                    u = unit_consensus(a[l0:l1], valid[l0:l1], lp); r['host_primitive_motif'] = canon(primitive(u))
                elif lp: r['host_primitive_motif'] = f'{lp}-bp unit'
                else: r['host_primitive_motif'] = 'none'
                # detector
                d = best_overlap(det.get(c, []), dst.get(c, []), s, e)
                r['detector_period_bp'] = d[2] if d else ''; r['detector_primitive_bp'] = d[3] if d else ''
                r['detector_unit'] = (canon(primitive(d[4])) if d and len(d[4]) <= 12 else (f'{d[3]}-bp unit' if d else 'none'))
                r['detector_lag_identity'] = d[5] if d else ''
                # step-03 monomer class >= 100 bp containing the copy midpoint
                mid = (s + e) // 2; mp = best_overlap(mono.get(c, []), mst.get(c, []), mid, mid + 1, maxlen=50000)
                r['host_sat_monomer_period_bp'] = mp[2] if mp else ''; r['host_sat_monomer_class'] = mp[3] if mp else ''
                if mp: hp, src = mp[2], 'step03_monomer_class'
                elif lp: hp, src = lp, 'local_lag_identity'
                elif d: hp, src = d[3], 'detector_scan'
                else: hp, src = None, 'none'
                r['host_period_bp'] = hp or ''; r['host_period_source'] = src; r['host_repeat_class'] = host_class(hp)
                # flank tracts at the local period
                fp = lp if (lp and lp <= 99) else None
                if fp:
                    v = valid & (a < 4); n = len(a); mm = np.zeros(n, bool)
                    eq = (a[fp:] == a[:-fp]) & v[fp:] & v[:-fp]
                    mm[fp:] |= eq; mm[:-fp] |= eq
                    sr, er = s - w0, e - w0
                    hard = ~valid
                    r['flank_tract_left_bp'] = tract_len(mm[:sr][::-1], hard[:sr][::-1])
                    r['flank_tract_right_bp'] = tract_len(mm[er:], hard[er:])
                else:
                    r['flank_tract_left_bp'] = r['flank_tract_right_bp'] = ''
                r['flank_tract_lengths'] = f"{r['flank_tract_left_bp']}/{r['flank_tract_right_bp']}" if fp else 'na'
                # copy-level shift stability
                motif = r['host_primitive_motif'] if (lp and lp <= 12) else r['E_motif']
                mn = 99
                for ds, de, ph in PERTURB:
                    x0, x1 = s + ds + ph, e + de + ph
                    if x1 - x0 < 3 or x0 < 0 or x1 > L: continue
                    mn = min(mn, informative_bases(seqb[x0:x1].decode(), motif))
                r['E_call_min_informative_shifted'] = mn
                r['E_call_shift_stable'] = 'yes' if mn >= 4 else 'no'
                r['direct_run_overlap'] = 'yes' if r['host_distance_bp'] in ('0', '') else 'proximity-only'
                r['E_model_status'] = hmm.get(r['E_family'], 'not_in_HMM_lane')
                run = cat[G].get(r['SAT_run'])
                r['SAT_run_start0'] = run['start0'] if run else ''; r['SAT_run_end'] = run['end'] if run else ''
                r['SAT_run_unit_bp'] = run['unit_bp'] if run else ''
            log(G, c, len(byc[c]), 'copies')
            del a_all, seqb, emask
    # spacing within (species, SAT_run, E_family, direct status)
    grp = collections.defaultdict(list)
    for r in rows: grp[(r['species'], r['SAT_run'], r['E_family'], r['direct_run_overlap'])].append(r)
    for k, g in grp.items():
        g.sort(key=lambda r: (int(r['E_start']), int(r['E_end'])))
        for j, r in enumerate(g):
            r['copies_of_family_in_run'] = len(g)
            if j == 0: r['E_to_E_spacing_bp'] = r['intervening_tract_bp'] = ''
            else:
                r['E_to_E_spacing_bp'] = int(r['E_start']) - int(g[j - 1]['E_start'])
                r['intervening_tract_bp'] = int(r['E_start']) - int(g[j - 1]['E_end'])
    import pickle, gzip
    with gzip.open(f'{RES}/_stage1.pkl.gz', 'wb') as fh: pickle.dump(rows, fh, protocol=4)
    log('stage1 written')


if __name__ == '__main__':
    main()
