#!/usr/bin/env python3
"""ppa_reconcile.py (pre-production audit G3 add-on, 2026-11-21): RUN-LEVEL RECONCILIATION of the v4.9 catalogue runs against the
independent tandem detector (extras/underdetected_2026-11-20). Read-only on all inputs; writes RECONCILIATION.tsv,
RECONCILIATION_SUMMARY.tsv and fig_reconciliation.png/.pdf into run/preproduction_audit_2026-11-21/architecture/.

DISCREPANCY TYPES (per detector stretch of detector_scan_<G>.tsv.gz, all unit classes; per catalogue run for the last type)
  missing            < 10 % of the stretch covered by catalogue runs (run/cat59/59_catalogue_<G>.tsv)
  partial            10-90 % covered by one run (uncovered pieces >= 50 bp are diagnosed)
  fragmented         >= 2 runs overlap the stretch (the gaps between them inside the stretch are diagnosed; coverage can be any)
  run_without_support  a catalogue run with < 10 % cover by detector stretches of any class
ORIGIN of an uncovered piece g (first rule that applies; a stretch takes the origin holding most uncovered bp, all origins are listed):
  missed_stretches.tsv mechanism when the stretch is there: M1/M2 -> step02_no_array; M3 -> step03_wrong_unit (period outside the
     0.70-1.30 band); M4 -> step03_unit_not_represented (no class); M5 -> step56_confidence (copies 65-80 %); M6 hmm_no_run -> step56_no_run;
     M6 val56_dropped -> filter_val56. Otherwise (micro stretches, partial / fragmented pieces):
  filter_val56        >= 50 % of g in a step-56 HMM run (run/hmm56_<G>/56_runs_post0.95.bed) not kept by val56 (56_runs_validated_q0.95.bed)
  filter_step59       >= 50 % of g in a validated step-56 run or a 59_dropped_runs row, but not in the catalogue
  step02_no_array     >= 50 % of g outside every step-02 array (out/.../02_satellite_arrays.tsv + new03_<G>/02_satellite_arrays.tsv)
  step03_unit_not_represented   < 50 % of g tiled by step-03 copies (03_monomer_copies.tsv)
  step56_fragmentation >= 50 % of g in confident tiles (>= 80 %) but no run: the HMM path breaks (gap / class-switch symbols)
  step03_wrong_unit   median tile length not within 0.8-1.25 x k x detector unit for k = 1-4 nor 1/k (unit of another period)
  step56_confidence   >= 50 % of tiled bp at 65-80 % (weak tiles; --conf 80)
  step03_wrong_class  otherwise (tiles < 65 % to every class)
  fragmented stretches whose flanking runs carry different classes get the extra flag class_switch (step 03 assigns two classes).
  run_without_support origins: detector_limit_length (< 300 bp), detector_limit_copies (< 5 copies), detector_limit_divergence (adjacent
     identity < 70 %), detector_splits_compound (architecture class LowC compound / interrupted / mixed), else possible_overcall.
EXPECTED EFFECT of the frozen step 03 (evidence rule + detector seeds with sub-unit skip) + step-56 evidence continuity (no rerun;
calibrated on the frozen 4-array pilot, pilot_evidence_2026-11-20/WINDOWS.tsv, REGRESSION.tsv):
  fixed_expected      step03_* with a detector seed (run/detector_seeds_2026-11-21/seeds_<G>.tsv) overlapping g whose unit is within
                      10 % of the detector unit or of a multiple (pilot: 21-bp 0 -> 1,973/2,200 bp, 26-bp 654 -> 3,109/3,200 bp confident);
                      step03_wrong_unit / step56_fragmentation in arrays where v4.9 split a primitive parent that the evidence rule
                      rejects (pilot Mac_SAT01513: 154 -> 18 runs, E1 modules 21 -> 1 run);
                      step56_fragmentation with gaps <= 100 bp in a primitive-dominated (LowC) context (W/J relabelling with evidence)
  partly_expected     step56_confidence pieces <= 100 bp between confident tiles of LowC sequence; step56_fragmentation gaps > 100 bp in
                      a LowC context (only the <= 100-bp breaks are relabelled)
  unchanged_expected  step02_*, filter_*, step03_* without a seed, step56_* in complex arrays (pilot: complex arrays identical bp and runs
                      to v4.9), runs without detector support
usage: python -E -P ppa_reconcile.py"""
import sys, os, csv, gzip, bisect, collections, re
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ppa_arch_features as F
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import plot
csv.field_size_limit(1 << 30)
V = F.V; A = V + '/run/preproduction_audit_2026-11-21/architecture'; U = V + '/extras/underdetected_2026-11-20'
MECH = {'M1': 'step02_no_array', 'M2': 'step02_no_array', 'M3': 'step03_wrong_unit', 'M4': 'step03_unit_not_represented',
        'M5': 'step56_confidence'}
ORIGINS = ['step02_no_array', 'step03_unit_not_represented', 'step03_wrong_unit', 'step03_wrong_class', 'step56_fragmentation',
           'step56_confidence', 'step56_no_run', 'filter_val56', 'filter_step59', 'detector_limit_length', 'detector_limit_copies',
           'detector_limit_divergence', 'detector_splits_compound', 'possible_overcall']
OCOL = dict(zip(ORIGINS, ['#7F7F7F', '#4E79A7', '#A0CBE8', '#76B7B2', '#E15759', '#FF9DA7', '#D37295', '#B07AA1', '#8C6D31', '#EDC948',
                          '#F28E2B', '#FFBE7D', '#59A14F', '#3B3B3B']))
LOWC = {'LowC_compound_E', 'interrupted_LowC', 'simple_LowC', 'mixed_heterogeneous'}


def ucls(u):
    return 'micro_1-9' if u < 10 else 'mini_10-99' if u < 100 else 'satellite_100plus'


def merged(iv):
    return [tuple(x) for x in F.C.merge([[a, b] for a, b in iv if b > a])]


def ovl(hits, s, e):
    return sum(max(0, min(e, h[1]) - max(s, h[0])) for h in merged([(h[0], h[1]) for h in hits]))


def bed(path):
    iv = F.Iv()
    for l in open(path):
        f = l.split('\t'); iv.add(f[0], int(f[1]), int(f[2]), f[3])
    return iv.done()


def load(G):
    d = {}
    d['runs'] = F.Iv(); runs = []
    for r in csv.DictReader(open(V + '/run/cat59/59_catalogue_%s.tsv' % G), delimiter='\t'):
        r['s'], r['e'] = int(r['start0']), int(r['end']); runs.append(r); d['runs'].add(r['chrom'], r['s'], r['e'], r)
    d['runs'].done(); d['runlist'] = runs
    d['arr'] = F.Iv()
    for p in (V + '/out/fClaHyb_%s_satellites/02_satellite_arrays.tsv' % G, V + '/new03_%s/02_satellite_arrays.tsv' % G):
        for r in csv.DictReader(open(p), delimiter='\t'): d['arr'].add(r['chrom'], int(r['start_0based']), int(r['end']), r['array_id'])
    d['arr'].done()
    h = V + '/run/hmm56_%s/' % G
    d['hmm'] = bed(h + '56_runs_post0.95.bed'); d['val'] = bed(h + '56_runs_validated_q0.95.bed')
    d['drop'] = F.Iv()
    for r in csv.DictReader(open(V + '/run/cat59/59_dropped_runs_%s.tsv' % G), delimiter='\t'): d['drop'].add(r['chrom'], int(r['start0']), int(r['end']), r['reason'])
    d['drop'].done(); d['seeds'] = F.load_seeds(G)
    d['missed'] = {}
    for r in csv.DictReader(open(U + '/missed_stretches.tsv'), delimiter='\t'):
        if r['haplotype'] == G: d['missed'][(r['chrom'], int(r['start']), int(r['end']))] = r
    aud = {}
    for r in csv.DictReader((l for l in open(A + '/ARCHITECTURE_AUDIT.tsv') if not l.startswith('#') and l.strip()), delimiter='\t'):
        if r['genome'] == G and r['scope'] == 'run': aud[r['run_id']] = r
    d['aud'] = aud
    return d


def main():
    out = []; summ = collections.defaultdict(lambda: [0, 0])
    for G in ('Gar', 'Mac'):
        d = load(G); pieces = []    # (chrom, a, b, row_index)
        rows = []
        with gzip.open(U + '/detector_scan_%s.tsv.gz' % G, 'rt') as fh:
            for r in csv.DictReader(fh, delimiter='\t'):
                c, s, e = r['chrom'], int(r['start']), int(r['end']); u = int(float(r['primitive_bp'] or r['period_bp']))
                hits = d['runs'].q(c, s, e); cov = ovl(hits, s, e) / (e - s)
                inside = sorted([h for h in hits], key=lambda h: h[0])
                if cov >= 0.9 and len(inside) <= 1: continue
                typ = 'missing' if cov < 0.1 else ('fragmented' if len(inside) >= 2 else 'partial')
                row = dict(genome=G, type=typ, chrom=c, start0=s, end=e, bp=e - s, unit_class=r['unit_class'], detector_unit_bp=u,
                           detector_adj_id=r['adj_copy_identity'], run_cover=round(cov, 3), n_runs=len(inside),
                           runs=','.join(h[2]['run_id'] for h in inside)[:400], pieces=[])
                m = d['missed'].get((c, s, e))
                if m is not None and typ == 'missing':
                    mech = m['mechanism'].split('_')[0]
                    o = MECH.get(mech) or ('filter_val56' if m['cause'].startswith('val56') else 'step56_no_run')
                    row['pieces'].append([s, e, o, 'missed_stretches %s (%s)' % (m['mechanism'], m['cause'])]); row['array_id'] = m['array_id']
                else:
                    cv = merged([(max(s, h[0]), min(e, h[1])) for h in inside])
                    gaps = []; x = s
                    for a, b in cv:
                        if a - x >= 50: gaps.append((x, a))
                        x = max(x, b)
                    if e - x >= 50: gaps.append((x, e))
                    if typ == 'fragmented':      # only gaps BETWEEN runs are fragmentation; end pieces stay partial cover
                        for a, b in gaps:
                            between = cv and a >= cv[0][1] and b <= cv[-1][0]
                            row['pieces'].append([a, b, None, 'between runs' if between else 'end piece'])
                    else:
                        for a, b in gaps: row['pieces'].append([a, b, None, 'uncovered'])
                    ar = d['arr'].q(c, s, e); row['array_id'] = ','.join(sorted(set(h[2] for h in ar))[:3]) or 'none'
                    if inside:
                        cl = set(h[2]['dominant_class'] for h in inside); fam = set(h[2]['family'] for h in inside)
                        row['class_switch'] = 'yes' if len(cl) > 1 or len(fam) > 1 else 'no'
                        row['flank_arch'] = ','.join(sorted(set(d['aud'].get(h[2]['run_id'], {}).get('primary', 'NA') for h in inside)))
                        row['flank_v49_split'] = 'yes' if any(d['aud'].get(h[2]['run_id'], {}).get('subunit_run') == 'yes' and
                                                              d['aud'].get(h[2]['run_id'], {}).get('frozen_evidence_decision', '').startswith('reject') for h in inside) else 'no'
                for p in row['pieces']:
                    if p[2] is None: pieces.append((c, p[0], p[1], len(rows), p))
                rows.append(row)
        print(G, len(rows), 'stretch discrepancies,', len(pieces), 'pieces to diagnose', flush=True)
        # tile statistics for pieces (stream step-03 copies once)
        byarr = collections.defaultdict(list)
        for k, (c, a, b, i, p) in enumerate(pieces):
            for h in d['arr'].q(c, a, b): byarr[h[2]].append(k)
        st = [dict(tiled=0, conf=0, weak=0, lens=[]) for _ in pieces]
        for path in (V + '/out/fClaHyb_%s_satellites/03_monomer_copies.tsv' % G, V + '/new03_%s/03_monomer_copies.tsv' % G):
            with open(path, encoding='utf-8', errors='replace') as fh:
                fh.readline()
                for l in fh:
                    f = l.split('\t', 23); ks = byarr.get(f[3])
                    if not ks: continue
                    try: s0, e0, idn = int(f[6]), int(f[7]), float(f[21])
                    except ValueError: continue
                    for k in ks:
                        a, b = pieces[k][1], pieces[k][2]; o = min(b, e0) - max(a, s0)
                        if o <= 0: continue
                        x = st[k]; x['tiled'] += o
                        if idn >= 80: x['conf'] += o
                        elif idn >= 65: x['weak'] += o
                        if len(x['lens']) < 200: x['lens'].append(e0 - s0)
        for k, (c, a, b, i, p) in enumerate(pieces):
            row = rows[i]; L = b - a; u = row['detector_unit_bp']; x = st[k]
            hm = d['hmm'].q(c, a, b); vl = d['val'].q(c, a, b); dr = d['drop'].q(c, a, b)
            hm_bp, vl_bp, dr_bp = ovl(hm, a, b), ovl(vl, a, b), ovl(dr, a, b)
            if hm_bp >= 0.5 * L and vl_bp < 0.5 * L: o, why = 'filter_val56', 'step-56 HMM run not kept by val56'
            elif vl_bp >= 0.5 * L or dr_bp >= 0.5 * L: o, why = 'filter_step59', 'validated step-56 run / 59 drop not in the catalogue'
            elif ovl(d['arr'].q(c, a, b), a, b) < 0.5 * L: o, why = 'step02_no_array', 'outside step-02 arrays'
            elif x['tiled'] < 0.5 * L: o, why = 'step03_unit_not_represented', 'tiled %.0f %%' % (100 * x['tiled'] / L)
            elif x['conf'] >= 0.5 * L: o, why = 'step56_fragmentation', 'confident tiles %.0f %% but no run' % (100 * x['conf'] / L)
            else:
                ml = float(np.median(x['lens'])) if x['lens'] else 0
                ok = any(0.8 <= ml / (k_ * u) <= 1.25 for k_ in (1, 2, 3, 4)) or any(0.8 <= ml * k_ / u <= 1.25 for k_ in (2, 3, 4)) if u and ml else False
                if not ok: o, why = 'step03_wrong_unit', 'median tile %.0f bp vs detector unit %d bp' % (ml, u)
                elif x['weak'] >= 0.5 * x['tiled']: o, why = 'step56_confidence', 'weak tiles (65-80 %%) %.0f %%' % (100 * x['weak'] / x['tiled'])
                else: o, why = 'step03_wrong_class', 'tiles mostly < 65 %'
            p[2] = o; p[3] = p[3] + ': ' + why
            p.append(dict(conf=x['conf'], tiled=x['tiled']))
        # expectations + rows
        for row in rows:
            c = row['chrom']; obp = collections.Counter(); exp_bp = collections.Counter()
            lowc = any(a in LOWC for a in row.get('flank_arch', '').split(',')) or (row['unit_class'] == 'micro_1-9')
            for p in row['pieces']:
                a, b, o = p[0], p[1], p[2]; L = b - a; obp[o] += L
                sd = [h for h in d['seeds'].q(c, a, b) if row['detector_unit_bp'] and
                      any(abs(h[2] - k_ * row['detector_unit_bp']) <= 0.1 * k_ * row['detector_unit_bp'] for k_ in (1, 2, 3, 4))]
                if o.startswith('step03'):
                    ex = 'fixed_expected' if sd else ('fixed_expected' if row.get('flank_v49_split') == 'yes' and o == 'step03_wrong_unit' else 'unchanged_expected')
                elif o == 'step56_fragmentation':
                    if row.get('flank_v49_split') == 'yes' or (lowc and L <= 100): ex = 'fixed_expected'
                    elif lowc: ex = 'partly_expected'
                    elif sd: ex = 'fixed_expected'
                    else: ex = 'unchanged_expected'
                elif o == 'step56_confidence': ex = 'partly_expected' if (lowc and L <= 100) or sd else 'unchanged_expected'
                else: ex = 'unchanged_expected'
                p.append(ex); exp_bp[ex] += L
            top = obp.most_common(1)[0][0] if obp else 'none'
            exp = exp_bp.most_common(1)[0][0] if exp_bp else 'none'
            row['origin'] = top; row['origin_bp'] = ';'.join('%s:%d' % kv for kv in obp.most_common()); row['affected_bp'] = sum(obp.values())
            row['expected_frozen'] = exp; row['expected_bp'] = ';'.join('%s:%d' % kv for kv in exp_bp.most_common())
            row['pieces_txt'] = '|'.join('%d-%d %s %s' % (p[0], p[1], p[2], p[-1]) for p in row['pieces'])[:1500]
            row['detail'] = '; '.join(sorted(set(p[3] for p in row['pieces'])))[:600]
            out.append(row)
            for p in row['pieces']:
                k = (G, row['type'], row['unit_class'], p[2], p[-1]); summ[k][0] += 1; summ[k][1] += p[1] - p[0]
        # runs without detector support
        det = F.Iv()
        with gzip.open(U + '/detector_scan_%s.tsv.gz' % G, 'rt') as fh:
            for r in csv.DictReader(fh, delimiter='\t'): det.add(r['chrom'], int(r['start']), int(r['end']))
        det.done(); n = 0
        for r in d['runlist']:
            cv = ovl(det.q(r['chrom'], r['s'], r['e']), r['s'], r['e']) / (r['e'] - r['s'])
            if cv >= 0.1: continue
            a = d['aud'].get(r['run_id'], {}); bp = r['e'] - r['s']; u = float(r['unit_bp'])
            ncp = bp / u if u else 0; adj = F_num(a.get('adj_id_med'))
            if bp < 300: o = 'detector_limit_length'
            elif ncp < 5: o = 'detector_limit_copies'
            elif adj is not None and adj < 70: o = 'detector_limit_divergence'
            elif a.get('primary') in LOWC: o = 'detector_splits_compound'
            else: o = 'possible_overcall'
            row = dict(genome=G, type='run_without_support', chrom=r['chrom'], start0=r['s'], end=r['e'], bp=bp, unit_class=ucls(u),
                       detector_unit_bp='NA', detector_adj_id='NA', run_cover='NA', n_runs=1, runs=r['run_id'], array_id=r['array_id'],
                       origin=o, origin_bp='%s:%d' % (o, bp), affected_bp=bp, expected_frozen='unchanged_expected', expected_bp='unchanged_expected:%d' % bp,
                       class_switch='NA', flank_arch=a.get('primary', 'NA'), flank_v49_split='NA', pieces_txt='',
                       detail='detector cover %.0f %%, run %d bp, %.1f copies, adjacent identity %s, class %s' % (100 * cv, bp, ncp, a.get('adj_id_med'), a.get('primary')))
            out.append(row); summ[(G, 'run_without_support', ucls(u), o, 'unchanged_expected')][0] += 1
            summ[(G, 'run_without_support', ucls(u), o, 'unchanged_expected')][1] += bp; n += 1
        print(G, n, 'runs without detector support', flush=True)
    cols = ['genome', 'type', 'chrom', 'start0', 'end', 'bp', 'unit_class', 'detector_unit_bp', 'detector_adj_id', 'run_cover', 'n_runs', 'runs',
            'array_id', 'origin', 'affected_bp', 'origin_bp', 'expected_frozen', 'expected_bp', 'class_switch', 'flank_arch', 'flank_v49_split',
            'detail', 'pieces_txt']
    with open(A + '/RECONCILIATION.tsv', 'w', newline='') as fh:
        for l in ['# RUN-LEVEL RECONCILIATION v4.9 catalogue runs vs independent detector (ppa_reconcile.py, 2026-11-21); one row per discrepancy',
                  '# affected_bp = uncovered bp of the stretch (missing / partial / fragmented) or run bp (run_without_support); pieces_txt =',
                  '# start-end origin expectation of every diagnosed piece. RULES:'] + ['#' + x for x in __doc__.split('DISCREPANCY TYPES')[1].split('usage:')[0].rstrip().split('\n')]:
            fh.write(l + '\n')
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(cols)
        for r in out: w.writerow([r.get(c, 'NA') for c in cols])
    with open(A + '/RECONCILIATION_SUMMARY.tsv', 'w', newline='') as fh:
        fh.write('# pieces (uncovered parts of detector stretches) and unsupported runs by genome x type x unit class x origin x expected effect of\n'
                 '# the frozen step 03 + step-56 evidence continuity (expectation from the frozen 4-array pilot, no rerun)\n')
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(['genome', 'type', 'unit_class', 'origin', 'expected_frozen', 'items', 'Mb'])
        for k in sorted(summ): w.writerow(list(k) + [summ[k][0], round(summ[k][1] / 1e6, 4)])
        w.writerow([]); w.writerow(['TOTAL_by_origin', 'genome', 'unit_class', 'origin', 'items', 'Mb', 'Mb_fixed_expected', 'Mb_partly_expected'])
        agg = collections.defaultdict(lambda: [0, 0, 0, 0])
        for (G, t, uc, o, ex), (n, bp) in summ.items():
            a = agg[(G, uc, o)]; a[0] += n; a[1] += bp; a[2] += bp if ex == 'fixed_expected' else 0; a[3] += bp if ex == 'partly_expected' else 0
        for k in sorted(agg): a = agg[k]; w.writerow(['TOTAL_by_origin'] + list(k) + [a[0], round(a[1] / 1e6, 4), round(a[2] / 1e6, 4), round(a[3] / 1e6, 4)])
    figure(summ)


def F_num(x):
    try:
        v = float(x); return v if v == v else None
    except (TypeError, ValueError): return None


def figure(summ):
    plt = plot.setup(); plt.rcParams.update({'font.size': 10})
    from matplotlib.patches import Patch
    UC = ['micro_1-9', 'mini_10-99', 'satellite_100plus']; UCL = {'micro_1-9': 'micro 1-9 bp', 'mini_10-99': 'mini 10-99 bp', 'satellite_100plus': 'satellite >= 100 bp'}
    fig, axs = plt.subplots(1, 2, figsize=(10, 8.0), sharey=True)
    used = set()
    for ax, G in zip(axs, ('Gar', 'Mac')):
        labels = []; y = 0
        for uc in UC:
            for grp, types in (('detector stretches', ('missing', 'partial', 'fragmented')), ('unsupported runs', ('run_without_support',))):
                left = 0.0
                for o in ORIGINS:
                    v = sum(bp for (g, t, u, oo, ex), (n, bp) in summ.items() if g == G and u == uc and oo == o and t in types) / 1e6
                    if v > 0:
                        ax.barh(y, v, left=left, color=OCOL[o], edgecolor='white', linewidth=0.4); left += v; used.add(o)
                fx = sum(bp for (g, t, u, oo, ex), (n, bp) in summ.items() if g == G and u == uc and t in types and ex == 'fixed_expected') / 1e6
                ax.text(left, y, ' %.2f Mb (%.2f fixable)' % (left, fx) if grp == 'detector stretches' else ' %.2f Mb' % left, va='center', fontsize=9)
                labels.append('%s, %s' % (UCL[uc], grp)); y += 1
        ax.set_yticks(range(len(labels))); ax.set_yticklabels(labels, fontsize=10); ax.invert_yaxis(); ax.tick_params(labelsize=10)
        ax.set_xlabel('affected sequence (Mb)', fontsize=11); ax.set_xlim(0, ax.get_xlim()[1] * 1.45)
        ax.set_title(r'$\it{C.\ gariepinus}$ (Gar)' if G == 'Gar' else r'$\it{C.\ macrocephalus}$ (Mac)', fontsize=12)
    fig.legend(handles=[Patch(color=OCOL[o], label=o.replace('_', ' ')) for o in ORIGINS if o in used], loc='lower center', ncol=3, fontsize=9, frameon=False)
    fig.suptitle('Detector vs catalogue runs: origin of each discrepancy', fontsize=14)
    fig.text(0.5, 0.155, 'Bars: uncovered bp of detector stretches (missing, partial, fragmented) and bp of runs without detector support, '
             'split by origin.\n"fixable" = bp expected to be fixed by the frozen step 03 + step-56 evidence continuity (calibrated on the 4-array pilot).',
             ha='center', fontsize=9)
    fig.tight_layout(rect=(0, 0.2, 1, 0.95)); fig.savefig(A + '/fig_reconciliation.png', dpi=plot.DPI); fig.savefig(A + '/fig_reconciliation.pdf'); plt.close(fig)


if __name__ == '__main__': main()
