"""c4_calib_summary.py (2026-11-21, compounds_v4 step 4b): calibration tables and figure from c4_calibrate.py outputs.
Order test = P_joint_order (if the block has a joint test) else P_order; variant test = P_joint_variant_order else P_variant_order
(the same slot-pair statistic; the old per-element tests are calibrated with the joint-test factor of the genome).
Inflation c (per genome and test) = max(1, max over a in {0.02, 0.05, 0.10} of FPR(a) / a), FPR(a) = share of NEG- tests with P < a
(NEG- = complete pipeline on base-shuffled interruptions, all replicates pooled). Calibrated P = min(1, c P); calibrated q = BH over
the genome's real tests. FPR on NEG- reported at: nominal P < 0.05; the real-data BH cut (largest raw P with q < 0.05 in the real v4
run); the calibrated cut (largest raw P with calibrated q < 0.05); combined rule = order AND variant at the same cuts.
POS- power at the calibrated cuts (pos_tests.tsv; module copies 3 / 4 / 6).
Outputs extras/compounds_v4/calibration/{calibration,real_calibrated,power}.tsv and CALIBRATION.png. usage: c4_calib_summary.py"""
import os as _os5, sys as _sys5; _sys5.path.insert(0, _os5.path.dirname(_os5.path.abspath(__file__))); import sc5   # v5.0: genomes and paths from config
import sys, os, collections
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import c4_common as C
S = C.scanner(); OUT = f'{C.C4}/calibration'; ALPHAS = (0.02, 0.05, 0.10)
fl = lambda x: float(x) if x not in ('', None) else float('nan')
CAL, REAL, POW = [], [], []; cuts = {}; negd = {}; bhcut = {}
for G in sc5.genomes():
    import glob
    fs = sorted(glob.glob(f'{OUT}/neg_tests_{G}*.tsv'))
    if not fs: continue
    neg = [r for f in fs for r in C.io.rows(f)]; T = C.load(G, C.C4); print(G, 'NEG- files', [os.path.basename(f) for f in fs], len(neg), 'tests')
    nP = np.array([fl(r['P_joint_order']) for r in neg]); nV = np.array([fl(r['P_joint_variant']) for r in neg]); negd[G] = (nP, nV)
    tst = [t for t in T['tests'] if t['P_joint_order'] or t['P_order'] or t['P_joint_variant_order'] or t['P_variant_order']]
    po = np.array([fl(t['P_joint_order'] or t['P_order']) for t in tst]); pv = np.array([fl(t['P_joint_variant_order'] or t['P_variant_order']) for t in tst])
    fac = {}
    for nm, nv in (('order', nP), ('variant', nV)):
        v = nv[~np.isnan(nv)]; fpr = {a: (float(np.mean(v < a)) if len(v) else float('nan')) for a in ALPHAS}
        fac[nm] = max([1.0] + [fpr[a] / a for a in ALPHAS if fpr[a] == fpr[a]])
    pco, pcv = np.minimum(1, fac['order'] * po), np.minimum(1, fac['variant'] * pv)
    q_raw_o, q_raw_v = np.array(S['bh'](list(po))), np.array(S['bh'](list(pv))); qo, qv = np.array(S['bh'](list(pco))), np.array(S['bh'](list(pcv)))
    def cut(p, q): ok = [a for a, b in zip(p, q) if b == b and b < 0.05]; return max(ok) if ok else 0.0
    cr = dict(order=cut(po, q_raw_o), variant=cut(pv, q_raw_v)); cbh = dict(order=cut(po, qo), variant=cut(pv, qv))
    def tau(nv):
        """calibrated per-test cut: the largest raw P (<= 0.05) at which <= 5 % of the NEG- tests are positive (P <= cut)"""
        v = np.sort(nv[~np.isnan(nv)]); best = 0.0
        for t in sorted(set(list(v) + [0.05, 0.04, 0.03, 0.025, 0.02, 0.015, 0.01, 0.005, 0.002, 0.001])):
            if t <= 0.05 and np.mean(v <= t) <= 0.05: best = max(best, t)
        return float(best)
    cc = dict(order=tau(nP), variant=tau(nV)); cuts[G] = (fac, cr, cc); bhcut[G] = cbh
    both = ~np.isnan(nP) & ~np.isnan(nV)
    for nm, nv, real in (('order', nP, po), ('variant', nV, pv)):
        v = nv[~np.isnan(nv)]
        CAL.append((G, nm, len(neg), len(v), *[round(float(np.mean(v < a)), 4) if len(v) else '' for a in ALPHAS], round(fac[nm], 3), round(float(np.mean(v < cr[nm])), 4) if len(v) else '', f'{cr[nm]:.5f}',
                    round(float(np.mean(v < cc[nm] * 1.0000001)) if len(v) else 0, 4), f'{cc[nm]:.5f}', int(np.sum(~np.isnan(real))), int(np.sum(real < 0.05)), int(np.sum(np.array(S['bh'](list(real))) < 0.05)), int(np.sum((qo if nm == 'order' else qv) < 0.05)), f"{cbh[nm]:.5f}", int(np.sum(real <= cc[nm]))))
    nb = int(np.sum(both))
    CAL.append((G, 'order AND variant', len(neg), nb, *[round(float(np.mean((nP[both] < a) & (nV[both] < a))), 4) if nb else '' for a in ALPHAS], '',
                round(float(np.mean((nP[both] < cr['order']) & (nV[both] < cr['variant']))), 4) if nb else '', '', round(float(np.mean((nP[both] <= cc['order']) & (nV[both] <= cc['variant']))), 4) if nb else '', '',
                int(np.sum(~np.isnan(po) & ~np.isnan(pv))), int(np.sum((po < 0.05) & (pv < 0.05))), int(np.sum((q_raw_o < 0.05) & (q_raw_v < 0.05))), int(np.sum((qo < 0.05) & (qv < 0.05))), '', int(np.sum((po <= cc['order']) & (pv <= cc['variant'])))))
    for t, a, b, c, d, e, f in zip(tst, po, pv, pco, pcv, qo, qv):
        REAL.append((G, t['motif'], t['block'], t['chrom'], t['start0'], t['end'], 'joint' if t['P_joint_order'] else ('per-element' if t['P_order'] else ''), a if a == a else '', 'joint' if t['P_joint_variant_order'] else ('per-element' if t['P_variant_order'] else ''), b if b == b else '',
                     round(c, 5) if c == c else '', round(e, 5) if e == e else '', round(d, 5) if d == d else '', round(f, 5) if f == f else '', 'yes' if a == a and a <= cc['order'] else 'no', 'yes' if b == b and b <= cc['variant'] else 'no', 'yes' if e == e and e < 0.05 else 'no', 'yes' if f == f and f < 0.05 else 'no'))
C.io.write_table(f'{OUT}/calibration.tsv', CAL, C.TAB.join(['genome', 'test', 'NEG_tests_all', 'NEG_tests_with_P', 'FPR_P<0.02', 'FPR_P<0.05', 'FPR_P<0.10', 'inflation_c', 'FPR_at_real_BH_cut', 'real_BH_cut_rawP', 'FPR_at_calibrated_cut', 'calibrated_cut_rawP',
                                                     'real_tests', 'real_P<0.05', 'real_q<0.05', 'real_BH_calibrated_q<0.05', 'BH_calibrated_cut_rawP', 'real_pass_calibrated_cut']))
C.io.write_table(f'{OUT}/real_calibrated.tsv', REAL, C.TAB.join(['genome', 'motif', 'block', 'chrom', 'start0', 'end', 'order_test', 'P_order', 'variant_test', 'P_variant', 'P_order_calibrated', 'q_order_calibrated', 'P_variant_calibrated', 'q_variant_calibrated', 'order_pass', 'variant_pass', 'order_pass_BH_calibrated_q', 'variant_pass_BH_calibrated_q']))
# POS- power at the calibrated cuts (cut of each genome; the stricter genome reported too)
if os.path.exists(f'{OUT}/pos_tests.tsv') and cuts:
    pos = C.io.rows(f'{OUT}/pos_tests.tsv')
    for G, (fac, cr, cc) in cuts.items():
        for nc in sorted({r['module_copies'] for r in pos}, key=int):
            rs = [r for r in pos if r['module_copies'] == nc]; o = [fl(r['P_joint_order']) for r in rs]; v = [fl(r['P_joint_variant']) for r in rs]
            po_ = [x == x and x <= cc['order'] for x in o]; pv_ = [x == x and x <= cc['variant'] for x in v]
            POW.append((G, nc, len(rs), sum(1 for x in o if x == x and x < 0.05), sum(po_), sum(pv_), sum(a and b for a, b in zip(po_, pv_)), round(sum(a and b for a, b in zip(po_, pv_)) / len(rs), 3), f"{cc['order']:.5f}", f"{cc['variant']:.5f}"))
    C.io.write_table(f'{OUT}/power.tsv', POW, C.TAB.join(['calibration_genome', 'module_copies', 'replicates', 'order_P<0.05', 'order_pass_calibrated', 'variant_pass_calibrated', 'both_pass_calibrated', 'power_both', 'order_cut_rawP', 'variant_cut_rawP']))
for r in CAL + POW: print(r)
# ---- figure ----
from satutils import plot
from matplotlib.patches import Patch
plt = plot.setup(); FS = C.FS
fig, axs = plt.subplots(2, 2, figsize=(10, 9)); fig.subplots_adjust(hspace=0.5, wspace=0.35, left=0.1, right=0.97, top=0.88, bottom=0.17)
bins = np.linspace(0, 1, 21); CC = {'neg': '#BAB0AC', 'real': '#4E79A7', 'pos': '#59A14F'}
for j, (nm, col) in enumerate((('order', 'P_joint_order'), ('variant', 'P_joint_variant'))):
    for i, G in enumerate(sc5.genomes()):
        ax = axs[i, j]
        if G not in negd: ax.axis('off'); continue
        nv = negd[G][j]; nv = nv[~np.isnan(nv)]
        rr = np.array([fl(r['P_order' if nm == 'order' else 'P_variant']) for r in REAL if r[0] == G]) if False else np.array([x[7 if nm == 'order' else 9] for x in REAL if x[0] == G and x[7 if nm == 'order' else 9] != ''], float)
        ax.hist(nv, bins=bins, color=CC['neg'], density=True, label=f'NEG- shuffled interruptions ({len(nv)} tests)')
        ax.hist(rr, bins=bins, color=CC['real'], alpha=0.55, density=True, label=f'real v4 tests ({len(rr)})')
        fac, cr, cc = cuts[G]
        ax.axvline(0.05, color='black', ls=':', lw=1, label='P = 0.05'); ax.axvline(cc[nm], color='#E15759', lw=1.5, label=f'calibrated cut, NEG- <= 5 % (raw P {cc[nm]:.4f})')
        ax.set_title(f'{"ABCD"[2 * i + j]}  {G}: {"joint order" if nm == "order" else "variant position"} (c = {fac[nm]:.2f})', loc='left', fontsize=FS['title'], fontweight='bold')
        ax.set_xlabel(f'P of the {"order" if nm == "order" else "variant-position"} test', fontsize=FS['label']); ax.set_ylabel('density', fontsize=FS['label']); ax.tick_params(labelsize=FS['tick'])
        ax.legend(fontsize=FS['text'] - 1, frameon=False)
fig.text(0.02, 0.02, 'Key: NEG- = the whole pipeline (clustering, candidate rule, anchor search, sequential P) rerun on base-shuffled interruptions kept in their blocks.\n'
         'Calibrated cut = largest raw P (<= 0.05) with <= 5 % of NEG- tests positive. c = largest FPR(a) / a over a = 0.02, 0.05, 0.10 (BH version only).\n'
         r'Gar = $\it{C.\ gariepinus}$, Mac = $\it{C.\ macrocephalus}$.', fontsize=FS['text'] - 1, va='bottom')
fig.suptitle('Calibration of the order and variant tests on NEG- runs', fontsize=FS['suptitle'], fontweight='bold', x=0.02, ha='left')
plot.provenance(fig, 'c4_calibrate.py + c4_calib_summary.py 2026-11-21')
fig.savefig(f'{OUT}/CALIBRATION.png', dpi=max(450, plot.DPI)); print('figure')
