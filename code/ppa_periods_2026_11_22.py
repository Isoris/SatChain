#!/usr/bin/env python3
"""ppa_periods_2026_11_22.py (pre-production audit G3 follow-up, 2026-11-22): CANDIDATE PERIOD MODELS for the unresolved runs of the
architecture audit, component labels of heterogeneous runs, step-02 omission groups and the redesigned reconciliation Figure A.
Read-only on all inputs (ARCHITECTURE_AUDIT.tsv, RECONCILIATION.tsv, DETECTOR_LAYER.tsv of the 2026-11-21 audit; v4.9 step-03 copies;
genome; EDTA). No HOR is assigned: candidate models only. Writes into run/preproduction_audit_2026-11-21/architecture/:
  UNRESOLVED_PERIOD_MODELS_2026-11-22.tsv   block A = unresolved runs; block B = runs rescued only at 2-4 x unit (flag period_kxunit /
                                            strand_switch)
  HETEROGENEOUS_COMPONENTS_2026-11-22.tsv   one row per component of the heterogeneous runs
  STEP02_OMISSION_GROUPS_2026-11-22.tsv     mini + satellite reconciliation rows with origin step02_no_array, grouped
  FIG_A_discrepancy_origin_2026-11-22.png/.pdf
PERIOD MODEL RULES
  class order       step-03 copies with midpoint in the run, sorted by position; order string (run-length encoded) and orientation
                    string; class-order periodicity = for lag k (copies) the share of i with class_i == class_{i+k}; best k = smallest k
                    whose share >= 0.80 (else the k with the highest share), k <= 60 and <= n/3
  genome lag scan   on up to 3 evenly spaced 20-kb slices of the run: for every lag L from 0.5 x unit to min(run/3, 12,000 bp) the share
                    of positions with s[i] == s[i+L] (Hamming lag identity, N excluded); candidate periods = up to 3 local maxima
                    >= 0.15 above the slice median, preferring the smallest of near-equal peaks (within 0.03)
  support           per candidate period P: adjacent-copy identity at P (edlib infix, up to 25 positions), on the same strand and on either
                    strand (max of the next window vs its reverse complement); period copies = run bp / P; repeatability = share of
                    positions with identity >= 80 %
  orientation/phase reverse share of copies, strand switches along the copy order, phase = median phase_offset spread (IQR, bp)
  verdict (reason it stays unresolved; candidate only)
    candidate_period_supported   a candidate P >= 2 x unit with identity >= 80 %, repeatability >= 0.6 and >= 3 period copies
                                 (a model to test; not called a HOR here)
    orientation_switches         identity >= 65 % only on either strand, or >= 3 strand switches per 100 copies
    irregular_class_interleaving class order share < 0.6 at every k and no supported candidate
    weak_periodic_signal         a candidate exists but identity 65-80 % or repeatability < 0.6
    no_periodic_signal           nothing above
STEP-02 OMISSION GROUPS (mini + satellite stretches; TE share from EDTA as in the audit)
    TE_SD_long_periodic          detector unit > 1,000 bp or EDTA TE share >= 0.50
    high_confidence_missed_array unit 10-1,000 bp, >= 1,000 bp, >= 10 copies, adjacent identity >= 80 %, TE share < 0.5
    short_isolated_ambiguous     everything else (< 1 kb, < 10 copies or identity < 80 %)
usage: python -E -P ppa_periods_2026_11_22.py"""
import sys, os, csv, collections, re
import numpy as np
import edlib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ppa_arch_features as F
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import plot
csv.field_size_limit(1 << 30)
V = F.V; A = V + '/run/preproduction_audit_2026-11-21/architecture'; D = '2026-11-22'
RC = str.maketrans('ACGTN', 'TGCAN')


def table(p):
    return list(csv.DictReader((l for l in open(p) if not l.startswith('#') and l.strip()), delimiter='\t'))


def lag_scan(s, u):
    L = len(s); lo = max(2, int(0.5 * u)); hi = int(min(L / 3, 12000))
    if hi <= lo: return [], 'NA'
    sl = [s] if L <= 20000 else [s[int(x):int(x) + 20000] for x in np.linspace(0, L - 20000, 3)]
    prof = np.zeros(hi - lo + 1); n = 0
    for q in sl:
        b = np.frombuffer(q.encode(), dtype=np.uint8); nn = b != 78
        for j, lag in enumerate(range(lo, hi + 1)):
            if lag >= len(b) - 50: continue
            m = (b[:-lag] == b[lag:]) & nn[:-lag]; prof[j] += m.mean()
        n += 1
    prof /= n; med = float(np.median(prof)); lags = np.arange(lo, hi + 1)
    pk = [j for j in range(1, len(prof) - 1) if prof[j] >= prof[j - 1] and prof[j] >= prof[j + 1] and prof[j] >= med + 0.15]
    pk.sort(key=lambda j: -prof[j]); out = []
    for j in pk:
        if any(abs(lags[j] - o[0]) < 0.05 * o[0] for o in out): continue
        out.append((int(lags[j]), round(float(prof[j]), 3)))
        if len(out) >= 6: break
    # prefer the smallest of near-equal peaks
    out.sort(key=lambda x: (-round(x[1] / 0.03), x[0]))
    return out[:3], round(med, 3)


def support(s, P):
    L = len(s)
    if L < 2 * P + 2: return None
    d = max(3, P // 10); xs = np.linspace(0, L - 2 * P - 1, num=min(25, max(1, (L - 2 * P) // P))).astype(int)
    same, either = [], []
    for x in xs.tolist():
        a = s[x:x + P]; b = s[max(0, x + P - d): x + 2 * P + d]
        if 'N' in a: continue
        e1 = edlib.align(a, b, mode='HW')['editDistance']; e2 = edlib.align(a[::-1].translate(RC), b, mode='HW')['editDistance']
        same.append(100 * (1 - e1 / P)); either.append(100 * (1 - min(e1, e2) / P))
    if not same: return None
    return round(float(np.median(same)), 1), round(float(np.median(either)), 1), round(float(np.mean(np.array(same) >= 80)), 2), len(same)


def class_period(cl):
    n = len(cl); best = (0, 0.0)
    for k in range(1, min(60, n // 3) + 1):
        sh = sum(cl[i] == cl[i + k] for i in range(n - k)) / (n - k)
        if sh >= 0.8: return k, round(sh, 2)
        if sh > best[1]: best = (k, round(sh, 2))
    return best


def rle(x, cap=40):
    out = []
    for c in x:
        if out and out[-1][0] == c: out[-1][1] += 1
        else: out.append([c, 1])
    t = ' '.join('%s%s' % (c, ('x%d' % k) if k > 1 else '') for c, k in out[:cap])
    return t + (' ... (%d blocks)' % len(out) if len(out) > cap else ''), len(out)


def periods():
    aud = table(A + '/ARCHITECTURE_AUDIT.tsv')
    runs = [r for r in aud if r['scope'] == 'run']
    comps = collections.defaultdict(list)
    for r in aud:
        if r['scope'] == 'component': comps[r['run_id']].append(r)
    selA = [r for r in runs if r['primary'] == 'unresolved']
    selB = [r for r in runs if r['primary'] != 'unresolved' and re.search(r'period_\dxunit|strand_switch', r['flags'])]
    cols = ['block', 'genome', 'run_id', 'chrom', 'start0', 'end', 'bp', 'family', 'unit_bp', 'dominant_class', 'hor_label', 'audit_class',
            'audit_flags', 'n_copies', 'n_classes', 'class_order_rle', 'class_blocks', 'class_period_k', 'class_period_share',
            'class_period_bp', 'reverse_share', 'strand_switches_per_100', 'phase_iqr_bp', 'adj_id_unit_same', 'adj_id_unit_either',
            'lag_baseline', 'candidates (period:lag_identity)', 'best_candidate_bp', 'best_candidate_x_unit', 'cand_id_same', 'cand_id_either',
            'cand_repeatability', 'cand_period_copies', 'components', 'verdict', 'reason']
    out = []
    for G in ('Gar', 'Mac'):
        sel = [('A_unresolved', r) for r in selA if r['genome'] == G] + [('B_rescued_2-4x', r) for r in selB if r['genome'] == G]
        want = collections.defaultdict(list)
        for _, r in sel: want[r['array_id'].split('~')[0]].append(r)
        cp = collections.defaultdict(list)
        for path in (V + '/out/fClaHyb_%s_satellites/03_monomer_copies.tsv' % G, V + '/new03_%s/03_monomer_copies.tsv' % G):
            with open(path, encoding='utf-8', errors='replace') as fh:
                fh.readline()
                for l in fh:
                    f = l.split('\t', 23); rs = want.get(f[3])
                    if not rs: continue
                    m = (int(f[6]) + int(f[7])) // 2
                    for r in rs:
                        if int(r['start0']) <= m < int(r['end']):
                            try: ph = int(f[16])
                            except ValueError: ph = 0
                            cp[r['item_id']].append((m, f[19], f[13], ph))
        fa = F.C.Fai(F.GEN.format(G=G))
        for blk, r in sel:
            s = fa.get(r['chrom'], int(r['start0']), int(r['end'])); u = int(round(float(r['unit_bp']))); L = len(s)
            c = sorted(cp.get(r['item_id'], []))
            cl = [x[1] for x in c]; st = [x[2] for x in c]
            order, nb = rle(cl); k, sh = class_period(cl) if len(cl) >= 6 else (0, 0.0)
            rev = round(sum(x == '-' for x in st) / len(st), 2) if st else 'NA'
            sw = round(100 * sum(a != b for a, b in zip(st, st[1:])) / max(1, len(st) - 1), 1) if st else 'NA'
            ph = round(float(np.subtract(*np.percentile([x[3] for x in c], [75, 25]))), 1) if c else 'NA'
            su = support(s, u)
            cand, med = lag_scan(s, u) if L >= 3 * u else ([], 'NA')
            if k > 1 and k * u not in [x[0] for x in cand] and k * u <= L / 3: cand = cand + [(k * u, 'class_order')]
            best = None
            for P, li in cand:
                if P < 1.5 * u: continue
                sp = support(s, P)
                if sp and (best is None or sp[0] > best[1][0]): best = (P, sp)
            if best is None and cand:
                P = cand[0][0]; sp = support(s, P); best = (P, sp) if sp else None
            cs = comps.get(r['run_id'], [])
            comp_txt = ';'.join('%s-%s %s %s' % (x['start0'], x['end'], x['component_labels'], x['primary']) for x in cs) or 'none'
            # verdict
            if best and best[0] >= 2 * u and best[1][0] >= 80 and best[1][2] >= 0.6 and L / best[0] >= 3:
                v, why = 'candidate_period_supported', 'period %d bp (%.1f x unit) at %.1f %% identity, repeatability %.2f, %.1f period copies; not assigned as HOR' % (
                    best[0], best[0] / u, best[1][0], best[1][2], L / best[0])
            elif (su and su[1] >= 65 and su[0] < 65) or (sw != 'NA' and sw >= 3):
                v, why = 'orientation_switches', 'unit identity same strand %s / either %s, %s strand switches per 100 copies' % (su[0] if su else 'NA', su[1] if su else 'NA', sw)
            elif sh < 0.6 and not (best and best[1][0] >= 65):
                v, why = 'irregular_class_interleaving', '%d class blocks, best class-order share %.2f at k=%d, no periodic genome signal' % (nb, sh, k)
            elif best:
                v, why = 'weak_periodic_signal', 'best period %d bp identity %.1f %%, repeatability %.2f' % (best[0], best[1][0], best[1][2])
            else:
                v, why = 'no_periodic_signal', 'no lag peak and unit identity %s' % (su[0] if su else 'NA')
            if blk.startswith('B') and v == 'candidate_period_supported': why += ' (audit rescue confirmed)'
            out.append(dict(block=blk, genome=G, run_id=r['run_id'], chrom=r['chrom'], start0=r['start0'], end=r['end'], bp=L, family=r['family'],
                            unit_bp=u, dominant_class=r['dominant_class'], hor_label=r['hor_label'], audit_class=r['primary'], audit_flags=r['flags'],
                            n_copies=len(c), n_classes=len(set(cl)), class_order_rle=order, class_blocks=nb, class_period_k=k, class_period_share=sh,
                            class_period_bp=k * u if k else 'NA', reverse_share=rev, strand_switches_per_100=sw, phase_iqr_bp=ph,
                            adj_id_unit_same=su[0] if su else 'NA', adj_id_unit_either=su[1] if su else 'NA', lag_baseline=med,
                            **{'candidates (period:lag_identity)': ','.join('%s:%s' % x for x in cand) or 'none'},
                            best_candidate_bp=best[0] if best else 'NA', best_candidate_x_unit=round(best[0] / u, 2) if best else 'NA',
                            cand_id_same=best[1][0] if best else 'NA', cand_id_either=best[1][1] if best else 'NA',
                            cand_repeatability=best[1][2] if best else 'NA', cand_period_copies=round(L / best[0], 1) if best else 'NA',
                            components=comp_txt[:800], verdict=v, reason=why))
        print(G, 'period models', sum(1 for x in out if x['genome'] == G), flush=True)
    with open(A + '/UNRESOLVED_PERIOD_MODELS_%s.tsv' % D, 'w', newline='') as fh:
        for l in ['# CANDIDATE PERIOD MODELS (ppa_periods_2026_11_22.py, %s); no HOR assigned. block A = unresolved runs, block B = runs the' % D,
                  '# audit rescued only at 2-4 x unit or on either strand. RULES:'] + ['#' + x for x in __doc__.split('PERIOD MODEL RULES')[1].split('STEP-02')[0].rstrip().split('\n')]:
            fh.write(l + '\n')
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(cols)
        for r in out: w.writerow([r.get(c, 'NA') for c in cols])
    # heterogeneous components
    hc = ['genome', 'run_id', 'component', 'chrom', 'start0', 'end', 'bp', 'contiguous_with_previous', 'window_label', 'component_class',
          'run_class', 'run_secondary', 'family', 'unit_bp', 'prim_motif', 'prim_frac', 'prim_lag_med', 'adj_id_med', 'copy_id_med', 'copy_n',
          'H2_100', 'E_max', 'recur_max', 'int_per_kb', 'te_frac', 'reasons']
    rmap = {r['run_id']: r for r in runs}; n = 0
    with open(A + '/HETEROGENEOUS_COMPONENTS_%s.tsv' % D, 'w', newline='') as fh:
        fh.write('# components of heterogeneous runs (ARCHITECTURE_AUDIT.tsv scope=component), in physical order; window_label = 1-6 bp motif\n'
                 '# dominating the 100-bp windows of the segment, X = non-primitive; component_class = class of the segment on its own features\n')
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(hc)
        for rid in sorted(comps, key=lambda x: (x[:3], x)):
            prev = None; rr = rmap.get(rid, {})
            for i, x in enumerate(sorted(comps[rid], key=lambda y: int(y['start0']))):
                w.writerow([x['genome'], rid, i + 1, x['chrom'], x['start0'], x['end'], x['bp'], ('yes' if prev == x['start0'] else 'no') if prev else 'first',
                            x['component_labels'], x['primary'], rr.get('primary', 'NA'), rr.get('secondary', 'NA'), x['family'], x['unit_bp'],
                            x['prim_motif'], x['prim_frac'], x['prim_lag_med'], x['adj_id_med'], x['copy_id_med'], x['copy_n'], x['H2_100'], x['E_max'],
                            x['recur_max'], x['int_per_kb'], x['te_frac'], x['reasons']])
                prev = x['end']; n += 1
    print('components', n, 'of', len(comps), 'runs', flush=True)
    return out


def step02_groups():
    rec = table(A + '/RECONCILIATION.tsv')
    det = {(r['genome'], r['chrom'], r['start0'], r['end']): r for r in table(A + '/DETECTOR_LAYER.tsv')}
    rows = [r for r in rec if r['unit_class'] in ('mini_10-99', 'satellite_100plus') and r['type'] != 'run_without_support']
    te = {}
    for G in ('Gar', 'Mac'):
        need = [r for r in rows if r['genome'] == G and 'step02_no_array' in r['origin_bp'] and (G, r['chrom'], r['start0'], r['end']) not in det]
        if need:
            T = F.load_te(G)
            for r in need:
                s, e = int(r['start0']), int(r['end']); te[(G, r['chrom'], r['start0'], r['end'])] = F.ovbp(T.q(r['chrom'], s, e), s, e) / (e - s)
            del T
    out = []
    for r in rows:
        m = re.search(r'step02_no_array:(\d+)', r['origin_bp'])
        if not m: continue
        bp2 = int(m.group(1)); k = (r['genome'], r['chrom'], r['start0'], r['end']); dl = det.get(k)
        tf = float(dl['te_frac']) if dl else te.get(k, 0.0); u = int(r['detector_unit_bp']); L = int(r['bp'])
        adj = float(r['detector_adj_id']) if r['detector_adj_id'] not in ('NA', '') else 0.0; cop = L / u if u else 0
        if u > 1000 or tf >= 0.5: g = 'TE_SD_long_periodic'
        elif L >= 1000 and cop >= 10 and adj >= 80: g = 'high_confidence_missed_array'
        else: g = 'short_isolated_ambiguous'
        out.append(dict(genome=r['genome'], chrom=r['chrom'], start0=r['start0'], end=r['end'], bp=L, step02_bp=bp2, unit_class=r['unit_class'],
                        detector_unit_bp=u, copies=round(cop, 1), detector_adj_id=adj, te_frac=round(tf, 3), te_top=dl['te_top'] if dl else 'NA',
                        audit_class=dl['primary'] if dl else 'NA', group=g, type=r['type']))
    cols = ['genome', 'group', 'unit_class', 'type', 'chrom', 'start0', 'end', 'bp', 'step02_bp', 'detector_unit_bp', 'copies', 'detector_adj_id',
            'te_frac', 'te_top', 'audit_class']
    with open(A + '/STEP02_OMISSION_GROUPS_%s.tsv' % D, 'w', newline='') as fh:
        fh.write('# step-02 omissions (mini + satellite detector stretches whose uncovered bp lie outside step-02 arrays), grouped. RULES:\n')
        for x in __doc__.split('STEP-02 OMISSION GROUPS')[1].split('usage:')[0].rstrip().split('\n'): fh.write('#' + x + '\n')
        fh.write('# SUMMARY (genome, group, unit_class, stretches, Mb of step-02 bp)\n')
        sm = collections.Counter(); sb = collections.Counter()
        for r in out: sm[(r['genome'], r['group'], r['unit_class'])] += 1; sb[(r['genome'], r['group'], r['unit_class'])] += r['step02_bp']
        for k in sorted(sm): fh.write('#\t%s\t%s\t%s\t%d\t%.3f\n' % (k + (sm[k], sb[k] / 1e6)))
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(cols)
        for r in out: w.writerow([r.get(c, 'NA') for c in cols])
    return out, sm, sb


def fig_a(groups):
    summ = table(A + '/RECONCILIATION_SUMMARY.tsv')
    s3 = collections.Counter(); s56 = collections.Counter()
    for r in summ:
        if r.get('genome') in ('Gar', 'Mac') and r['type'] != 'run_without_support' and r['unit_class'] in ('mini_10-99', 'satellite_100plus'):
            o = r['origin']; mb = float(r['Mb'])
            if o.startswith('step03'): s3[(r['genome'], o)] += mb
            elif o.startswith('step56') or o.startswith('filter'): s56[(r['genome'], o)] += mb
    _, sm, sb = groups; s2 = collections.Counter()
    for (G, g, uc), b in sb.items(): s2[(G, g)] += b / 1e6
    plt = plot.setup(); plt.rcParams.update({'font.size': 10})
    from matplotlib.patches import Patch
    SEG = [('step 02', [('high_confidence_missed_array', 'high-confidence missed mini/satellite arrays', '#4D4D4D'),
                        ('TE_SD_long_periodic', 'TE/SD-associated long periodic regions (unit > 1 kb or >= 50 % TE)', '#A6A6A6'),
                        ('short_isolated_ambiguous', 'short isolated / ambiguous signals', '#D9D9D9')], s2),
           ('step 03', [('step03_wrong_unit', 'wrong unit (period outside the class band)', '#2F5597'),
                        ('step03_unit_not_represented', 'unit not represented (no class)', '#6F9BD1'),
                        ('step03_wrong_class', 'wrong class (tiles < 65 %)', '#B4CBEA')], s3),
           ('step 56 + filters', [('step56_confidence', 'step 56: copies 65-80 % (below --conf 80)', '#C0392B'),
                                  ('step56_no_run', 'step 56: confident tiles, HMM made no run', '#E67E73'),
                                  ('step56_fragmentation', 'step 56: one stretch split into several runs', '#F2B5AE'),
                                  ('filter_val56', 'filter: val56 drop', '#8C6D31'), ('filter_step59', 'filter: step 59 drop', '#C9A96E')], s56)]
    fig, axs = plt.subplots(2, 1, figsize=(10, 9.5), sharex=True)
    for ax, G in zip(axs, ('Gar', 'Mac')):
        for y, (name, parts, src) in enumerate(SEG):
            left = 0
            for key, lab, col in parts:
                v = src.get((G, key), 0)
                ax.barh(y, v, left=left, color=col, edgecolor='white', linewidth=0.6, height=0.62)
                if v >= 0.25: ax.text(left + v / 2, y, '%.2f' % v, ha='center', va='center', fontsize=9, color='white' if col in ('#4D4D4D', '#2F5597', '#C0392B') else 'black')
                left += v
            ax.text(left, y, '  %.2f Mb' % left, va='center', fontsize=10)
        ax.set_yticks(range(3)); ax.set_yticklabels([s[0] for s in SEG], fontsize=11); ax.invert_yaxis(); ax.tick_params(labelsize=10)
        ax.set_title(r'$\it{C.\ gariepinus}$ (Gar)' if G == 'Gar' else r'$\it{C.\ macrocephalus}$ (Mac)', fontsize=12, loc='left')
    axs[1].set_xlabel('detector-stretch sequence not in catalogue runs (Mb; mini 10-99 bp + satellite >= 100 bp)', fontsize=11)
    axs[1].set_xlim(0, max(a.get_xlim()[1] for a in axs) * 1.12)
    h = [Patch(color=c, label=l) for _, parts, _ in SEG for _, l, c in parts]
    fig.legend(handles=h, loc='lower center', ncol=2, fontsize=9, frameon=False)
    fig.suptitle('Where the v4.9 catalogue loses detector-found tandem repeats', fontsize=14)
    fig.text(0.5, 0.215, 'Each bar = pipeline step that lost the sequence; segments = cause (numbers in Mb when >= 0.25). '
             'Micro (1-9 bp) stretches and runs without detector support are not shown.', ha='center', fontsize=9)
    fig.tight_layout(rect=(0, 0.23, 1, 0.95))
    fig.savefig(A + '/FIG_A_discrepancy_origin_%s.png' % D, dpi=plot.DPI); fig.savefig(A + '/FIG_A_discrepancy_origin_%s.pdf' % D); plt.close(fig)


if __name__ == '__main__':
    g = step02_groups(); fig_a(g); periods()
