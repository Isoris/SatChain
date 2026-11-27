#!/usr/bin/env python3
"""underdetected_analyse.py (2026-11-20, diagnostic; reads only) missed tandem stretches of SatChain v4.8 / v4.9 and their cause.

Inputs: the genome scan of underdetected_detector.py (<scan dir>/scan_<G>.tsv), the runs of record of both versions
(run/cat59/59_catalogue_<G>.tsv, every row whatever its element class), the step-02 arrays (out/fClaHyb_<G>_satellites and new03_<G>;
identical in v4.8 and v4.9), the v4.9 step-03 tables (status, consensus, copies, rebuild ledger, 03k candidates), the v4.9 HMM runs
(run/hmm56_<G>/56_runs_post0.95.bed and 56_runs_validated_q0.9.bed).
MISSED = a stretch with < 10 % of its bp in a run of v4.8 AND < 10 % in a run of v4.9 (column cov_v48 / cov_v49 keep the values).
Micro (unit < 10 bp) stretches are counted but not traced (the pipeline does not aim at them: step 02 lag >= 40, 58b lag >= 7).
CAUSE (first that applies, per missed mini / satellite stretch):
  outside_arrays:<sub>    < 50 % of the stretch inside a step-02 array (old 02 scan or new 58b/58c arrays); sub = unit_above_1000bp
                          (02 lags stop at 1,000 bp), scan57_<best tier reached by >= 50 % of the stretch> when no 58b candidate,
                          58b_<tier>_not_kept_by_58c when a 58b candidate exists but 58c did not make it an array
  array_not_decomposed    the array's 03 status is not DECOMPOSED (e.g. SKIPPED_FEWER_THAN_THREE_PERIODS)
  val56_dropped           an HMM run (post 0.95) covers >= 50 % but the validated q0.9 set does not
  catalogue_dropped       a validated run covers >= 50 % but the catalogue does not (59 overlap resolution)
  no_tiles                < 30 % of the stretch covered by step-03 tiles
  hmm_no_run              >= 4 confident tiles (complete, >= 80 %) in the stretch but no HMM run
  no_class_at_period      no library class of the array has the stretch unit length (consensus length within 15 % of the primitive;
                          classes at 2-4 x or 1/2-1/4 of it are listed in classes_at_multiple); band_in = primitive within [0.70, 1.30] x seed period (the
                          length window of the class rebuild, 03_monomer_copies.py:379), band_multiple_in = only 2-4 x primitive is, band_out = neither
                          (03_monomer_copies.py:379 drops such copies from class building) or band_in
  class_low_identity:<l>  a class of the right length exists but < 4 confident tiles fall in the stretch; l = raw_seed_library (no
                          rebuild: < MIN_CLASS = 8 copies passed, the library is one raw genome window) or rebuilt_library
Outputs (<out dir>): missed_stretches.tsv (all missed mini + satellite stretches, with cause), missed_summary.tsv (counts / Mb by
genome x class x in-array x qc flag), missed_causes.tsv (counts / Mb per cause x class), detector_stretches_coverage.tsv.gz is NOT
written (size); the scan files stay in the scratch folder.
usage: python -E -P underdetected_analyse.py <scan dir> <out dir>
"""
import sys, os, csv, collections, bisect, gzip
import numpy as np
csv.field_size_limit(1 << 30)
V8 = 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15'; V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'
MISS = 0.10


def merge(v):
    m = []
    for s, e in sorted(v):
        if m and s <= m[-1][1]: m[-1][1] = max(m[-1][1], e)
        else: m.append([s, e])
    return m


class IV:
    """merged intervals per chrom with fast overlap bp"""
    def __init__(self, d): self.d = {c: merge(v) for c, v in d.items()}; self.st = {c: [x[0] for x in v] for c, v in self.d.items()}
    def bp(self, c, s, e):
        v = self.d.get(c);
        if not v: return 0
        i = max(0, bisect.bisect_right(self.st[c], s) - 1); t = 0
        while i < len(v) and v[i][0] < e:
            t += max(0, min(e, v[i][1]) - max(s, v[i][0])); i += 1
        return t


def cat_runs(V, G):
    d = collections.defaultdict(list)
    for r in csv.DictReader(open(f'{V}/run/cat59/59_catalogue_{G}.tsv'), delimiter='\t'): d[r['chrom']].append((int(r['start0']), int(r['end'])))
    return IV(d)


def bed(p):
    d = collections.defaultdict(list)
    for l in open(p):
        f = l.split('\t'); d[f[0]].append((int(f[1]), int(f[2])))
    return IV(d)


def main():
    scan, od = sys.argv[1], sys.argv[2]; os.makedirs(od, exist_ok=True)
    allrows, summ, causes = [], collections.Counter(), collections.Counter()
    for G in ('Gar', 'Mac'):
        R8, R9 = cat_runs(V8, G), cat_runs(V9, G)
        H95, HV = bed(f'{V9}/run/hmm56_{G}/56_runs_post0.95.bed'), bed(f'{V9}/run/hmm56_{G}/56_runs_validated_q0.9.bed')
        sets = [f'{V9}/out/fClaHyb_{G}_satellites', f'{V9}/new03_{G}']
        arrays = {}; arr_by_chrom = collections.defaultdict(list); status = {}; libs = collections.defaultdict(dict); kc = collections.defaultdict(list)
        for D in sets:
            for r in csv.DictReader(open(f'{D}/02_satellite_arrays.tsv'), delimiter='\t'):
                r['_set'] = os.path.basename(D); arrays[r['array_id']] = r; arr_by_chrom[r['chrom']].append((int(r['start_0based']), int(r['end']), r['array_id']))
            for r in csv.DictReader(open(f'{D}/03_array_status.tsv'), delimiter='\t'): status[r['array_id']] = r
            for r in csv.DictReader(open(f'{D}/03_array_consensus.tsv'), delimiter='\t'): libs[r['array_id']][r['monomer_class']] = int(r['consensus_length_bp'])
            p = f'{D}/03k_candidates.tsv'
            if os.path.exists(p):
                for r in csv.DictReader(open(p), delimiter='\t'): kc[r['array_id']].append(r)
        AI = IV({c: [(s, e) for s, e, _ in v] for c, v in arr_by_chrom.items()})
        C58 = {q: bed(f'{V8}/cal58_{G}/58_candidates_p{q}.bed') for q in ('0.95', '0.99', '0.999')}     # step-57 windows over the null quantile
        T58 = collections.defaultdict(list)                                                             # 58b tiers (outside the 02 arrays)
        for r in csv.DictReader(open(f'{V8}/cal58_{G}/58b_new_candidates.tsv'), delimiter='\t'): T58[r['chrom']].append((int(r['start_0based']), int(r['end']), r['tier'], r['lag']))
        # ---- stretches
        st = list(csv.DictReader(open(os.path.join(scan, f'scan_{G}.tsv')), delimiter='\t'))
        for r in st:
            c, s, e = r['chrom'], int(r['start']), int(r['end']); L = e - s
            r['haplotype'] = G; r['cov_v48'] = round(R8.bp(c, s, e) / L, 3); r['cov_v49'] = round(R9.bp(c, s, e) / L, 3)
            r['missed'] = 'yes' if r['cov_v48'] < MISS and r['cov_v49'] < MISS else 'no'
            best = None
            for a0, a1, aid in arr_by_chrom.get(c, []):
                o = max(0, min(e, a1) - max(s, a0))
                if o > 0 and (best is None or o > best[0]): best = (o, aid)
            r['in_array_frac'] = round(AI.bp(c, s, e) / L, 3)
            r['array_id'] = best[1] if best else 'none'
            a = arrays.get(r['array_id'], {})
            r['array_set'] = a.get('_set', 'none'); r['array_bp'] = a.get('array_length_bp', 'NA'); r['qc_flag'] = a.get('qc_flag', 'none')
            r['period_mode_02'] = a.get('period_mode_bp', 'NA'); r['period_min_02'] = a.get('period_min_bp', 'NA'); r['period_max_02'] = a.get('period_max_bp', 'NA')
            s3 = status.get(r['array_id'], {}); r['status_03'] = s3.get('status', 'NA'); r['seed_period_03'] = s3.get('seed_period_bp', 'NA')
            r['scan57_tier'] = next((f'p{q}' for q in ('0.999', '0.99', '0.95') if C58[q].bp(c, s, e) >= 0.5 * L), 'below_p0.95')
            t5 = [f'{t}:lag{lg}' for a0, a1, t, lg in T58.get(c, []) if min(e, a1) - max(s, a0) >= 0.5 * L]
            r['tier_58b'] = ','.join(t5) or 'none'
            r['hmm95_frac'] = round(H95.bp(c, s, e) / L, 3); r['val_q09_frac'] = round(HV.bp(c, s, e) / L, 3)
            for k in ('primitive_bp', 'copies', 'adj_copy_identity'): r[k] = float(r[k])
            r['primitive_bp'] = int(r['primitive_bp'])
        miss = [r for r in st if r['missed'] == 'yes' and r['unit_class'] != 'micro_1-9']
        # ---- step-03 tiles in the missed stretches (streamed; only arrays that hold a missed stretch)
        want = collections.defaultdict(list)
        for i, r in enumerate(miss):
            if r['array_id'] != 'none': want[r['array_id']].append(i)
        agg = [dict(tiles=0, tile_bp=np.zeros(0), conf=0, weak=0, junk=0, ids=[], cls=collections.Counter()) for _ in miss]
        cover = [np.zeros(int(r['length']), bool) for r in miss]
        for D in sets:
            with open(f'{D}/03_monomer_copies.tsv', newline='') as fh:
                rd = csv.reader(fh, delimiter='\t'); h = next(rd); ix = {k: j for j, k in enumerate(h)}
                ia, igs, ige, iid, icl, ict = ix['array_id'], ix['genomic_start_0based'], ix['genomic_end'], ix['best_alignment_identity'], ix['monomer_class'], ix['complete_or_truncated']
                for row in rd:
                    lst = want.get(row[ia])
                    if not lst: continue
                    a0, a1 = int(row[igs]), int(row[ige])
                    for i in lst:
                        s, e = int(miss[i]['start']), int(miss[i]['end'])
                        if a1 <= s or a0 >= e: continue
                        cover[i][max(0, a0 - s):min(e, a1) - s] = True
                        if min(e, a1) - max(s, a0) < 0.5 * (a1 - a0): continue
                        try: idt = float(row[iid])
                        except ValueError: idt = 0.0
                        g = agg[i]; g['tiles'] += 1; g['ids'].append(idt); g['cls'][row[icl]] += 1
                        if row[ict] == 'complete' and idt >= 80: g['conf'] += 1
                        elif idt >= 65: g['weak'] += 1
                        else: g['junk'] += 1
            print(G, D, 'copies streamed', flush=True)
            with open(f'{D}/03_rebuild_ledger.tsv', newline='') as fh:     # copies the last library rebuild left out, with the reason
                rd = csv.reader(fh, delimiter='\t'); h = next(rd); ix = {k: j for j, k in enumerate(h)}
                for row in rd:
                    lst = want.get(row[ix['array_id']])
                    if not lst: continue
                    a0, a1 = int(row[ix['genomic_start_0based']]), int(row[ix['genomic_end']])
                    for i in lst:
                        s, e = int(miss[i]['start']), int(miss[i]['end'])
                        if min(e, a1) - max(s, a0) >= 0.5 * max(1, a1 - a0): agg[i].setdefault('led', collections.Counter())[row[ix['reason']]] += 1
        for i, r in enumerate(miss):
            g = agg[i]; P = r['primitive_bp']; lib = libs.get(r['array_id'], {})
            r['tile_cover'] = round(float(cover[i].mean()), 3); r['n_tiles'] = g['tiles']; r['n_conf'] = g['conf']; r['n_weak'] = g['weak']; r['n_junk'] = g['junk']
            r['tile_id_median'] = round(float(np.median(g['ids'])), 1) if g['ids'] else 'NA'
            r['n_classes_in_span'] = len(g['cls']); r['top_classes'] = ','.join(f'{k}:{lib.get(k, "?")}bp:{v}' for k, v in g['cls'].most_common(4)) or 'none'
            match = [k for k, Lc in lib.items() if abs(Lc - P) <= 0.15 * P]                       # a class of the stretch unit length
            mult = [k for k, Lc in lib.items() if k not in match and any(abs(Lc - m * P) <= 0.15 * m * P or abs(Lc * m - P) <= 0.15 * P for m in (2, 3, 4))]
            r['classes_at_multiple'] = ','.join(f'{k}:{lib[k]}' for k in mult) or 'none'
            r['ledger_reasons'] = ','.join(f'{k}:{v}' for k, v in g.get('led', collections.Counter()).most_common()) or 'none'
            r['library_rebuilt'] = status.get(r['array_id'], {}).get('library_rebuilt', 'NA')
            r['library_classes'] = len(lib); r['classes_at_period'] = ','.join(match) or 'none'
            try: seed = float(r['seed_period_03'])
            except ValueError: seed = None
            r['band_03'] = 'NA' if not seed else ('in' if abs(P - seed) <= 0.30 * seed else
                                                  'multiple_in' if any(abs(k * P - seed) <= 0.30 * seed for k in (2, 3, 4)) else 'out')
            kk = [x for x in kc.get(r['array_id'], []) if abs(float(x['length'] or 0) - P) <= 0.15 * P or abs(float(x['peak_bp'] or 0) - P) <= 0.15 * P]
            r['kmer_rescue'] = ';'.join(f"{x['candidate']}:{x['peak_bp']}bp:{x['decision']}:{x['reasons'] or '-'}" for x in kk) or (
                'no_candidate_at_period' + ('_below_SPMIN30' if P < 30 else '') if r['array_id'] != 'none' else 'NA')
            # cause
            if r['in_array_frac'] < 0.5:
                cause = 'outside_arrays:' + ('unit_above_1000bp' if P > 1000 else 'scan57_' + r['scan57_tier'] if r['tier_58b'] == 'none'
                                             else '58b_' + r['tier_58b'].split(':')[0] + '_not_kept_by_58c')
            elif r['status_03'] != 'DECOMPOSED': cause = 'array_not_decomposed'
            elif r['hmm95_frac'] >= 0.5 and r['val_q09_frac'] < 0.5: cause = 'val56_dropped'
            elif r['val_q09_frac'] >= 0.5: cause = 'catalogue_dropped'
            elif r['tile_cover'] < 0.3: cause = 'no_tiles'
            elif g['conf'] >= 4: cause = 'hmm_no_run'
            elif not match: cause = 'no_class_at_period:band_' + r['band_03']
            else: cause = 'class_low_identity:' + ('raw_seed_library' if r['library_rebuilt'] == 'no' else 'rebuilt_library')
            r['cause'] = cause
            causes[(G, r['unit_class'], cause, 'n')] += 1; causes[(G, r['unit_class'], cause, 'bp')] += int(r['length'])
        for r in st:
            k = (G, r['unit_class'], 'in_array' if r['in_array_frac'] >= 0.5 else 'outside_arrays', r['qc_flag'] if r['in_array_frac'] >= 0.5 else 'none')
            summ[k + ('all_n',)] += 1; summ[k + ('all_bp',)] += int(r['length'])
            if r['missed'] == 'yes': summ[k + ('miss_n',)] += 1; summ[k + ('miss_bp',)] += int(r['length'])
        allrows += [r for r in st if r['missed'] == 'yes']
        if G == 'Mac':                                       # all stretches of the worked case (figure 3)
            wc = ['chrom', 'start', 'end', 'length', 'primitive_bp', 'copies', 'adj_copy_identity', 'cov_v48', 'cov_v49', 'missed', 'unit']
            with open(os.path.join(od, 'detector_stretches_Mac_SAT01513.tsv'), 'w', newline='\n') as fh:
                fh.write('\t'.join(wc) + '\n')
                for r in st:
                    if r['chrom'] == 'C_mac_LG22' and int(r['end']) > 365000 and int(r['start']) < 525000: fh.write('\t'.join(str(r[k]) for k in wc) + '\n')
        # per-genome totals for the stdout
        for cl in ('micro_1-9', 'mini_10-99', 'satellite_100plus'):
            x = [r for r in st if r['unit_class'] == cl]; m = [r for r in x if r['missed'] == 'yes']
            print(G, cl, len(x), 'stretches', round(sum(int(r['length']) for r in x) / 1e6, 2), 'Mb; missed', len(m), round(sum(int(r['length']) for r in m) / 1e6, 2), 'Mb', flush=True)
    cols = ['haplotype', 'chrom', 'start', 'end', 'length', 'unit_class', 'primitive_bp', 'period_bp', 'copies', 'adj_copy_identity', 'lag_identity',
            'entropy_mean', 'entropy_min', 'cov_v48', 'cov_v49', 'in_array_frac', 'scan57_tier', 'tier_58b', 'array_id', 'array_set', 'array_bp', 'qc_flag', 'period_mode_02',
            'period_min_02', 'period_max_02', 'status_03', 'seed_period_03', 'band_03', 'library_rebuilt', 'library_classes', 'classes_at_period', 'classes_at_multiple', 'tile_cover', 'n_tiles',
            'n_conf', 'n_weak', 'n_junk', 'tile_id_median', 'n_classes_in_span', 'top_classes', 'ledger_reasons', 'kmer_rescue', 'hmm95_frac', 'val_q09_frac', 'cause', 'unit']
    mm = [r for r in allrows if r['unit_class'] != 'micro_1-9']
    mm.sort(key=lambda r: (r['unit_class'] != 'satellite_100plus', -int(r['length'])))
    with open(os.path.join(od, 'missed_stretches.tsv'), 'w', newline='\n') as fh:
        fh.write('\t'.join(cols) + '\n')
        for r in mm: fh.write('\t'.join(str(r.get(c, 'NA')) for c in cols) + '\n')
    with gzip.open(os.path.join(od, 'missed_micro_stretches.tsv.gz'), 'wt', newline='\n') as fh:
        mc = cols[:15] + ['in_array_frac', 'array_id', 'qc_flag', 'unit']; fh.write('\t'.join(mc) + '\n')
        for r in allrows:
            if r['unit_class'] == 'micro_1-9': fh.write('\t'.join(str(r.get(c, 'NA')) for c in mc) + '\n')
    with open(os.path.join(od, 'missed_summary.tsv'), 'w', newline='\n') as fh:
        fh.write('haplotype\tunit_class\tlocation\tarray_qc_flag\tstretches\tstretch_Mb\tmissed\tmissed_Mb\tmissed_share_bp\n')
        for k in sorted({k[:4] for k in summ}):
            a_n, a_bp, m_n, m_bp = (summ[k + (x,)] for x in ('all_n', 'all_bp', 'miss_n', 'miss_bp'))
            fh.write('\t'.join(map(str, k)) + f'\t{a_n}\t{a_bp / 1e6:.3f}\t{m_n}\t{m_bp / 1e6:.3f}\t{m_bp / max(1, a_bp):.3f}\n')
    with open(os.path.join(od, 'missed_causes.tsv'), 'w', newline='\n') as fh:
        fh.write('haplotype\tunit_class\tcause\tstretches\tMb\n')
        for k in sorted({k[:3] for k in causes}):
            fh.write('\t'.join(k) + f"\t{causes[k + ('n',)]}\t{causes[k + ('bp',)] / 1e6:.3f}\n")
    print(open(os.path.join(od, 'missed_causes.tsv')).read())


if __name__ == '__main__':
    main()
