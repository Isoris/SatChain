#!/usr/bin/env python3
"""underdetected_figures.py (2026-11-20, diagnostic) three PNG figures (450 dpi) of extras/underdetected_2026-11-20:
  fig1_controls.png         POS-synthetic sensitivity per unit length x mutation rate, POS-real coverage per family, NEG calls per Mb
  fig2_missed_overview.png  missed Mb per haplotype x unit class x location, and missed stretches per cause (mini / satellite, Mb)
  fig3_Mac_SAT01513.png     the worked case: detector stretches, v4.8 / v4.9 runs and the step-03 tile identities along
                            C_mac_LG22 486-503 kb (v4.9 copy table, streamed)
usage: python -E -P underdetected_figures.py <out dir>
"""
import sys, os, csv, collections
import numpy as np
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code'); from satutils import plot, io
csv.field_size_limit(1 << 30)
V8 = 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15'; V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'
P = plot.PALETTE
SP = {'Gar': r'Gar ($\it{C.\ gariepinus}$)', 'Mac': r'Mac ($\it{C.\ macrocephalus}$)'}
PROV = 'underdetected_figures.py 2026-11-20 | detector: underdetected_detector.py | SatChain v4.8 + v4.9 runs of record'


def fig1(od, plt):
    rows = io.rows(os.path.join(od, 'controls.tsv'))
    fig, ax = plt.subplots(1, 3, figsize=(11.69, 4.2), gridspec_kw=dict(width_ratios=[2.2, 1.4, 1]))
    syn = [r for r in rows if r['group'] == 'POS-synthetic']; units = ['21', '50', '150', '400']; muts = ['0.05', '0.1', '0.15']
    w = 0.26
    for j, m in enumerate(muts):
        y = [np.mean([r['detected'] == 'yes' for r in syn if r['unit_bp'] == u and r['mutation'] == m]) for u in units]
        ax[0].bar(np.arange(4) + (j - 1) * w, y, w * 0.92, color=P[j], label=f'POS-synthetic, {int(float(m) * 100)} % of bases mutated per copy')
    ax[0].set_xticks(range(4)); ax[0].set_xticklabels([f'unit {u} bp' for u in units]); ax[0].set_ylim(0, 1.3); ax[0].set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax[0].set_ylabel('SENSITIVITY (share of 8 inserted arrays found\nwith the right period)'); ax[0].legend(frameon=False, fontsize=6, loc='upper left')
    ax[0].set_title('POS-synthetic: random units in random genome windows', fontsize=8, loc='left')
    real = [r for r in rows if r['group'] == 'POS-real']; fams = list(dict.fromkeys(r['item'].split('|')[0] for r in real))
    for j, key, lab in ((0, 'covered_frac', 'covered at the family unit (or a multiple / divisor)'), (1, 'covered_any_period', 'covered at any period')):
        y = [np.median([float(r[key]) for r in real if r['item'].startswith(f + '|')]) for f in fams]
        ax[1].bar(np.arange(len(fams)) + (j - 0.5) * 0.38, y, 0.35, color=P[3 + j], label=lab)
    ax[1].set_xticks(range(len(fams))); ax[1].set_xticklabels([f'POS-real\n{f}' for f in fams], fontsize=6.5); ax[1].set_ylim(0, 1.3); ax[1].set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax[1].set_ylabel('MEDIAN SHARE OF RUN bp COVERED (15 runs each)'); ax[1].legend(frameon=False, fontsize=6, loc='upper left')
    ax[1].set_title('POS-real: captured runs of known families', fontsize=8, loc='left')
    neg = [r for r in rows if r['group'].startswith('NEG')]
    grp = ['NEG-shuffled', 'NEG-genome']; bottom = np.zeros(2)
    for j, (k, lab) in enumerate((('calls_micro', 'microsatellite (unit 1-9 bp)'), ('calls_mini', 'minisatellite (10-99 bp)'), ('calls_sat', 'satellite (>= 100 bp)'))):
        y = np.array([sum(int(r[k]) for r in neg if r['group'] == g) / (sum(int(r['length']) for r in neg if r['group'] == g) / 1e6) for g in grp])
        ax[2].bar(range(2), y, 0.6, bottom=bottom, color=P[6 + j], label=lab, edgecolor='white', linewidth=1); bottom += y
    ax[2].text(0, 1, '0 calls', ha='center', fontsize=7)
    ax[2].set_xticks(range(2)); ax[2].set_xticklabels(['NEG-shuffled\n(300 x 30 kb)', 'NEG-genome\n(300 x 30 kb)'])
    ax[2].set_ylabel('STRETCHES CALLED PER Mb'); ax[2].legend(frameon=False, fontsize=6, loc='upper left')
    ax[2].set_title('NEG: random and base-shuffled windows', fontsize=8, loc='left')
    fig.suptitle('Detector controls (POS- and NEG- groups)', x=0.02, ha='left', fontsize=11, fontweight='bold'); fig.tight_layout(rect=(0, 0.03, 1, 0.94))
    plot.provenance(fig, PROV + ' | underdetected_controls.py'); fig.savefig(os.path.join(od, 'fig1_controls.png'), dpi=plot.DPI); plt.close(fig)


def fig2(od, plt):
    S = io.rows(os.path.join(od, 'missed_summary.tsv')); C = io.rows(os.path.join(od, 'missed_mechanisms.tsv'))
    NAMES = {'M1_no_02_array_long_unit': 'no step-02 array: unit > 1,000 bp', 'M2_no_02_array': 'no step-02 array (scan / 58b / 58c gates)',
             'M3_period_outside_band': 'in array: unit outside 0.70-1.30 x seed period', 'M4_unit_class_lost': 'in array: no class of this unit (tiles < 65 %)',
             'M5_near_threshold_identity': 'in array: copies 65-80 % (< 4 confident)', 'M6_hmm_or_filter': 'in array: HMM / val56 / 59 rejected'}
    fig, ax = plt.subplots(1, 2, figsize=(11.69, 5.2), gridspec_kw=dict(width_ratios=[1, 1.5]))
    cls = [('micro_1-9', 'micro 1-9 bp'), ('mini_10-99', 'mini 10-99 bp'), ('satellite_100plus', 'satellite >= 100 bp')]
    locs = [('in_array', 'PASS', 'inside a step-02 array, qc PASS'), ('in_array', 'WARN_heterogeneous_period_windows', 'inside an array, WARN_heterogeneous_period_windows'),
            ('in_array', 'other', 'inside an array, other qc flag / new array'), ('outside_arrays', None, 'outside every step-02 array')]
    labels = [f'{g} {c[1]}' for g in ('Gar', 'Mac') for c in cls]; bottom = np.zeros(len(labels))
    for j, (loc, flag, lab) in enumerate(locs):
        y = []
        for g in ('Gar', 'Mac'):
            for c, _ in cls:
                v = 0.0
                for r in S:
                    if r['haplotype'] != g or r['unit_class'] != c or r['location'] != loc: continue
                    f = r['array_qc_flag']
                    if flag is None or flag == f or (flag == 'other' and f not in ('PASS', 'WARN_heterogeneous_period_windows')): v += float(r['missed_Mb'])
                y.append(v)
        y = np.array(y); ax[0].barh(range(len(labels)), y, left=bottom, color=P[j], label=lab, edgecolor='white', linewidth=1); bottom += y
    for i, b in enumerate(bottom): ax[0].text(b, i, f' {b:.2f}', va='center', fontsize=6)
    ax[0].set_yticks(range(len(labels))); ax[0].set_yticklabels(labels); ax[0].invert_yaxis()
    ax[0].set_xlabel('MISSED Mb (stretches with < 10 % run cover in v4.8 and in v4.9)'); ax[0].legend(frameon=False, fontsize=6, loc='lower right')
    ax[0].set_title('Missed tandem stretches by unit class and location', fontsize=8, loc='left')
    agg = collections.defaultdict(lambda: np.zeros(4))
    for r in C:
        if r['unit_class'] == 'micro_1-9': continue
        k = (0 if r['haplotype'] == 'Gar' else 2) + (0 if r['unit_class'] == 'mini_10-99' else 1); agg[r['mechanism']][k] += float(r['Mb'])
    causes = sorted(agg, key=lambda c: -agg[c].sum()); left = np.zeros(len(causes))
    for k, lab in enumerate(['Gar minisatellite', 'Gar satellite (>= 100 bp)', 'Mac minisatellite', 'Mac satellite (>= 100 bp)']):
        y = np.array([agg[c][k] for c in causes]); ax[1].barh(range(len(causes)), y, left=left, color=P[4 + k], label=lab, edgecolor='white', linewidth=1); left += y
    for i, b in enumerate(left): ax[1].text(b, i, f' {b:.2f}', va='center', fontsize=6)
    ax[1].set_yticks(range(len(causes))); ax[1].set_yticklabels([NAMES.get(c, c) for c in causes], fontsize=6.5); ax[1].invert_yaxis()
    ax[1].set_xlabel('MISSED Mb (minisatellite + satellite stretches)'); ax[1].legend(frameon=False, fontsize=6, loc='lower right')
    ax[1].set_title('Where they were lost (mechanism per missed stretch)', fontsize=8, loc='left')
    fig.suptitle(f"Tandem stretches without a run: {SP['Gar']} and {SP['Mac']}", x=0.02, ha='left', fontsize=11, fontweight='bold')
    fig.tight_layout(rect=(0, 0.03, 1, 0.94)); plot.provenance(fig, PROV + ' | underdetected_analyse.py'); fig.savefig(os.path.join(od, 'fig2_missed_overview.png'), dpi=plot.DPI); plt.close(fig)


def fig3(od, plt):
    c, lo, hi, aid = 'C_mac_LG22', 486000, 503000, 'Mac_SAT01513'
    tiles = []
    with open(f'{V9}/out/fClaHyb_Mac_satellites/03_monomer_copies.tsv', newline='') as fh:
        rd = csv.reader(fh, delimiter='\t'); h = next(rd); ix = {k: j for j, k in enumerate(h)}; seen = False
        for row in rd:
            if row[ix['array_id']] != aid:
                if seen: break
                continue
            seen = True; s, e = int(row[ix['genomic_start_0based']]), int(row[ix['genomic_end']])
            if e > lo and s < hi: tiles.append((s, e, float(row[ix['best_alignment_identity']] or 0), row[ix['monomer_class']]))
    st = [r for r in io.rows(os.path.join(od, 'missed_stretches.tsv')) if r['chrom'] == c and int(r['end']) > lo and int(r['start']) < hi]
    scan = io.rows(os.path.join(od, 'detector_stretches_Mac_SAT01513.tsv'))
    runs = {}
    for V, lab in ((V8, 'v4.8'), (V9, 'v4.9')):
        runs[lab] = [(int(r['start0']), int(r['end']), r['family']) for r in csv.DictReader(open(f'{V}/run/cat59/59_catalogue_Mac.tsv'), delimiter='\t')
                     if r['chrom'] == c and int(r['end']) > lo and int(r['start0']) < hi]
    fig, ax = plt.subplots(2, 1, figsize=(11.69, 5.8), sharex=True, gridspec_kw=dict(height_ratios=[1, 2.2]))
    lanes = ['detector stretch', 'v4.8 run', 'v4.9 run']
    for r in scan:
        s, e = int(r['start']), int(r['end'])
        if e < lo or s > hi: continue
        missed = r['missed'] == 'yes'
        ax[0].broken_barh([(s / 1e3, (e - s) / 1e3)], (2.6, 0.8), color=P[3] if missed else P[0])
        if int(r['primitive_bp']) >= 10: ax[0].text((s + e) / 2e3, 3.5, f"{r['primitive_bp']} bp x {float(r['copies']):.0f}", ha='center', fontsize=6)
    for k, lab in enumerate(('v4.8', 'v4.9')):
        for s, e, f in runs[lab]: ax[0].broken_barh([(s / 1e3, (e - s) / 1e3)], (1.6 - k, 0.8), color=P[2])
    ax[0].set_yticks([3, 2, 1]); ax[0].set_yticklabels(lanes); ax[0].set_ylim(0.4, 4.1)
    from matplotlib.patches import Patch
    ax[0].legend(handles=[Patch(color=P[3], label='detector stretch with no run (missed)'), Patch(color=P[0], label='detector stretch covered by a run'),
                          Patch(color=P[2], label='SatChain run of record (any family)')], frameon=False, fontsize=6, loc='upper left', ncol=3, bbox_to_anchor=(0, 1.25))
    cl = collections.Counter(t[3] for t in tiles); top = [k for k, _ in cl.most_common(6)]
    for j, k in enumerate(top + ['other']):
        x = [((t[0] + t[1]) / 2e3, t[2]) for t in tiles if (t[3] == k if k != 'other' else t[3] not in top)]
        if x: ax[1].scatter(*zip(*x), s=3, color=P[j] if k != 'other' else '#999999', label=f'step-03 tile, class {k}' if k != 'other' else 'step-03 tile, other classes')
    ax[1].axhline(80, color='#333333', lw=0.8, ls='--'); ax[1].text(hi / 1e3, 81, 'confident copy (56_path_hmm.py --conf 80)', fontsize=6, ha='right', bbox=dict(fc='white', ec='none', pad=1))
    ax[1].axhline(65, color='#777777', lw=0.8, ls=':'); ax[1].text(hi / 1e3, 66, 'weak copy (--weak 65); below = junk', fontsize=6, ha='right', bbox=dict(fc='white', ec='none', pad=1))
    for r in st:
        ax[1].axvspan(int(r['start']) / 1e3, int(r['end']) / 1e3, color=P[3], alpha=0.12, lw=0)
    ax[1].set_ylabel('TILE IDENTITY TO ITS LIBRARY CLASS (%)'); ax[1].set_xlabel(f'POSITION ON {c} (kb); array {aid}, seed period 40 bp')
    ax[1].legend(frameon=False, fontsize=6, ncol=4, loc='lower left', markerscale=3)
    fig.suptitle(r'Worked case: $\it{C.\ macrocephalus}$ Mac_SAT01513, two minisatellites without a run (shaded)', x=0.02, ha='left', fontsize=11, fontweight='bold')
    fig.tight_layout(rect=(0, 0.03, 1, 0.93)); plot.provenance(fig, PROV + ' | 03_monomer_copies.tsv (v4.9)'); fig.savefig(os.path.join(od, 'fig3_Mac_SAT01513.png'), dpi=plot.DPI); plt.close(fig)


def main():
    od = sys.argv[1]; plt = plot.setup()
    for f in (fig1, fig2, fig3): f(od, plt); print('done', f.__name__, flush=True)


if __name__ == '__main__':
    main()
