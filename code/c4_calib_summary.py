"""c4_calib_summary.py (2026-11-21, compounds_v4 step 4b): calibration tables and figure from c4_calibrate.py outputs.
Order test = P_joint_order (if the block has a joint test) else P_order; variant test = P_joint_variant_order else P_variant_order
(the same slot-pair statistic; the old per-element tests are calibrated with the joint-test factor of the genome).
Inflation c (per genome and test) = max(1, max over a in {0.02, 0.05, 0.10} of FPR(a) / a), FPR(a) = share of NEG- tests with P < a
(NEG- = complete pipeline on base-shuffled interruptions, all replicates pooled). Calibrated P = min(1, c P); calibrated q = BH over
the genome's real tests. FPR on NEG- reported at: nominal P < 0.05; the real-data BH cut (largest raw P with q < 0.05 in the real v4
run); the calibrated cut (largest raw P with calibrated q < 0.05); combined rule = order AND variant at the same cuts.
POS- power at the calibrated cuts (pos_tests.tsv; module copies 3 / 4 / 6).
Outputs extras/compounds_v4/calibration/{calibration,real_calibrated,power}.tsv and CALIBRATION.png. usage: c4_calib_summary.py

v5.0 closure (2026-11-29):
 EW6  the NEG- files of a genome are pooled only when they belong to this run: the file name is exactly neg_tests_<G>.tsv or
      neg_tests_<G><TAG>.tsv with a TAG that starts with '_' or '-' (so genome Cap never takes the files of a genome Capu), its provenance
      file (written by c4_calibrate.py) names the md5 of the CURRENT interruption and module-boundary tables and of the current scanner,
      and its base seed is not the seed of a file already pooled (the same unit key would be counted twice). Every candidate file is a row
      of calibration/neg_files_used.tsv with the decision and the reason. SATCHAIN_C4_POOL_UNCHECKED=1 pools by the old glob (a file
      without provenance is otherwise refused).
 EW7  order and variant position are SEPARATE axes. Added: per-axis power columns in power.tsv; axis_validation.tsv (per-cell rule of
      evidence_status.validate_cells for each axis alone: POS- cells = planted module copies 3 / 4 / 6, NEG- = the NEG- tests of each
      genome at the calibrated cut); rule_comparison.tsv (recovery on the planted modules and call rate on the NEG- runs of four candidate
      rules: order AND variant (the rule of the class), order alone, variant alone, order OR variant). Nothing here changes a class."""
import os as _os5, sys as _sys5; _sys5.path.insert(0, _os5.path.dirname(_os5.path.abspath(__file__))); import sc5   # v5.0: genomes and paths from config
import sys, os, collections
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import c4_common as C
S = C.scanner(); OUT = f'{C.C4}/calibration'; ALPHAS = (0.02, 0.05, 0.10)
fl = lambda x: float(x) if x not in ('', None) else float('nan')
CAL, REAL, POW = [], [], []; cuts = {}; negd = {}; bhcut = {}
import glob, json, re
import layers_common as LC
# round F1d (2026-11-29): the tail P is not conservative, so every call is ALSO read on the empirical permutation P alone (empirical P of the test against a cut
# recomputed on the empirical P of the NEG- tests). Nothing of record changes (P, cuts, pass flags, cells); ADDED: columns at the end of real_calibrated.tsv
# and of axis_validation.tsv. cutE[G] = {axis: (empirical-only cut or '', basis)}; negE[G] = empirical NEG- P per axis or None.
cutE = {}; negE = {}
def emp_col(rows, col): return np.array([fl(r.get(col, '')) for r in rows]) if rows and all(col in r for r in rows) else None
import checkpoint as CK
NEGF = []; SRCD = C.C4


def neg_files(G):
    """EW6: the NEG- tables of genome G that belong to this run (see the docstring); every candidate is recorded in NEGF"""
    cand = sorted(f for f in glob.glob(f'{OUT}/neg_tests_{G}*.tsv') if re.fullmatch(rf'neg_tests_{re.escape(G)}([_-].*)?\.tsv', os.path.basename(f)))
    if os.environ.get('SATCHAIN_C4_POOL_UNCHECKED') == '1':
        for f in cand: NEGF.append((G, os.path.basename(f), 'pooled', 'SATCHAIN_C4_POOL_UNCHECKED=1: no provenance check', '', ''))
        return cand
    cur = {n: (CK.md5_of(f'{SRCD}/{G}_{n}.tsv') if os.path.exists(f'{SRCD}/{G}_{n}.tsv') else 'absent') for n in ('interruptions', 'module_boundaries')}
    scan_md5 = CK.md5_of(C.SCAN); ok = []; seeds = set()
    for f in cand:
        pp = f + '.provenance.json'; why = ''
        if not os.path.exists(pp): why = 'no provenance file (table written before 2026-11-29, or copied in): not pooled'
        else:
            d = json.load(open(pp, encoding='utf-8'))
            if d.get('inputs') != cur: why = 'stale: the interruption / module-boundary tables changed since this table was written'
            elif d.get('code', {}).get('e_compound_scan.py') != scan_md5: why = 'stale: the scanner (e_compound_scan.py) changed since this table was written'
            elif d.get('base_seed') in seeds: why = f"duplicate: base seed {d.get('base_seed')} already pooled (the same unit keys would be counted twice)"
            else: seeds.add(d.get('base_seed'))
        NEGF.append((G, os.path.basename(f), 'refused' if why else 'pooled', why or 'provenance matches the current inputs and scanner', '' if not os.path.exists(pp) else d.get('base_seed', ''), '' if not os.path.exists(pp) else d.get('replicates', '')))
        if not why: ok.append(f)
        else: print(f'{G}: NEG- file {os.path.basename(f)} NOT pooled: {why}', flush=True)
    return ok


for G in sc5.genomes():
    fs = neg_files(G)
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
    nPe, nVe = emp_col(neg, 'P_joint_order_empirical'), emp_col(neg, 'P_joint_variant_empirical'); negE[G] = dict(order=nPe, variant=nVe)
    usable = lambda e, rec: e is not None and bool(np.all(np.isnan(e) == np.isnan(rec)))      # an empirical P for every NEG- test that has a P
    cutE[G] = {nm: ((tau(e), 'cut recomputed on the empirical P of the NEG- tests') if usable(e, rec) else ('', 'no empirical P for every NEG- test of this axis (NEG- table older than round F1d): empirical-only call not computable'))
               for nm, e, rec in (('order', nPe, nP), ('variant', nVe, nV))}
    kindf = {nm: any(str((t.get(a) if t[pa] else t.get(b)) or '').startswith(LC.TAIL_KIND) for t in tst) for nm, pa, a, b in (('order', 'P_joint_order', 'P_joint_order_how', 'P_order_how'), ('variant', 'P_joint_variant_order', 'P_joint_variant_order_how', 'P_variant_order_how'))}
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
        ex = []      # round F1d: per axis: P kind, empirical P, the call under the empirical P alone, the empirical-only cut, does the tail decide, does the BH family of the genome hold a tail P
        for nm, has, pj, hj, ej, hp, ep, pv_ in (('order', a == a, 'P_joint_order', 'P_joint_order_how', 'P_joint_order_empirical', 'P_order_how', 'P_order_empirical', a), ('variant', b == b, 'P_joint_variant_order', 'P_joint_variant_order_how', 'P_joint_variant_order_empirical', 'P_variant_order_how', 'P_variant_order_empirical', b)):
            if not has: ex += ['', '', '', cutE[G][nm][0], 'no_test', 'yes' if kindf[nm] else 'no']; continue
            kind, pe = (t.get(hj, ''), t.get(ej, '')) if t[pj] else (t.get(hp, ''), t.get(ep, '')); pe_only, dec = LC.tail_decides(pv_ <= cc[nm], kind, pe, cutE[G][nm][0])
            ex += [kind, pe, pe_only, cutE[G][nm][0], dec, 'yes' if kindf[nm] else 'no']
        REAL[-1] = REAL[-1] + tuple(ex)
C.io.write_table(f'{OUT}/calibration.tsv', CAL, C.TAB.join(['genome', 'test', 'NEG_tests_all', 'NEG_tests_with_P', 'FPR_P<0.02', 'FPR_P<0.05', 'FPR_P<0.10', 'inflation_c', 'FPR_at_real_BH_cut', 'real_BH_cut_rawP', 'FPR_at_calibrated_cut', 'calibrated_cut_rawP',
                                                     'real_tests', 'real_P<0.05', 'real_q<0.05', 'real_BH_calibrated_q<0.05', 'BH_calibrated_cut_rawP', 'real_pass_calibrated_cut']))
C.io.write_table(f'{OUT}/neg_files_used.tsv', NEGF, C.TAB.join(['genome', 'file', 'decision', 'reason', 'base_seed', 'replicates']))
C.io.write_table(f'{OUT}/real_calibrated.tsv', REAL, C.TAB.join(['genome', 'motif', 'block', 'chrom', 'start0', 'end', 'order_test', 'P_order', 'variant_test', 'P_variant', 'P_order_calibrated', 'q_order_calibrated', 'P_variant_calibrated', 'q_variant_calibrated', 'order_pass', 'variant_pass', 'order_pass_BH_calibrated_q', 'variant_pass_BH_calibrated_q',
    'order_P_kind', 'P_order_empirical', 'order_pass_empirical_only', 'order_cut_empirical_only', 'order_tail_decides', 'order_BH_family_holds_tail_P',      # round F1d (added)
    'variant_P_kind', 'P_variant_empirical', 'variant_pass_empirical_only', 'variant_cut_empirical_only', 'variant_tail_decides', 'variant_BH_family_holds_tail_P']))
# POS- power at the calibrated cuts (cut of each genome; the stricter genome reported too)
if os.path.exists(f'{OUT}/pos_tests.tsv') and cuts:
    pos = C.io.rows(f'{OUT}/pos_tests.tsv')
    for G, (fac, cr, cc) in cuts.items():
        for nc in sorted({r['module_copies'] for r in pos}, key=int):
            rs = [r for r in pos if r['module_copies'] == nc]; o = [fl(r['P_joint_order']) for r in rs]; v = [fl(r['P_joint_variant']) for r in rs]
            po_ = [x == x and x <= cc['order'] for x in o]; pv_ = [x == x and x <= cc['variant'] for x in v]
            POW.append((G, nc, len(rs), sum(1 for x in o if x == x and x < 0.05), sum(po_), sum(pv_), sum(a and b for a, b in zip(po_, pv_)), round(sum(a and b for a, b in zip(po_, pv_)) / len(rs), 3), f"{cc['order']:.5f}", f"{cc['variant']:.5f}",
                        round(sum(po_) / len(rs), 3), round(sum(pv_) / len(rs), 3), sum(1 for x in o if x == x), sum(1 for x in v if x == x), round(sum(a or b for a, b in zip(po_, pv_)) / len(rs), 3)))
    C.io.write_table(f'{OUT}/power.tsv', POW, C.TAB.join(['calibration_genome', 'module_copies', 'replicates', 'order_P<0.05', 'order_pass_calibrated', 'variant_pass_calibrated', 'both_pass_calibrated', 'power_both', 'order_cut_rawP', 'variant_cut_rawP',
                                                         'power_order', 'power_variant', 'replicates_with_order_test', 'replicates_with_variant_test', 'power_order_or_variant']))      # EW7 (added 2026-11-29): each axis alone
# ---- EW7 (2026-11-29): each axis validated on its own (per-cell rule), and the candidate rules side by side. Nothing here changes a class.
import evidence_status as ES
AXV, RUL = [], []
for G, (fac, cr, cc) in cuts.items():
    nP, nV = negd[G]; pos = C.io.rows(f'{OUT}/pos_tests.tsv') if os.path.exists(f'{OUT}/pos_tests.tsv') else []
    ncs = sorted({r['module_copies'] for r in pos}, key=int)
    def passes(rs, col, cut): return [fl(r[col]) == fl(r[col]) and fl(r[col]) <= cut for r in rs]
    P_o = {nc: passes([r for r in pos if r['module_copies'] == nc], 'P_joint_order', cc['order']) for nc in ncs}; P_v = {nc: passes([r for r in pos if r['module_copies'] == nc], 'P_joint_variant', cc['variant']) for nc in ncs}
    no = ~np.isnan(nP); nv_ = ~np.isnan(nV); N_o = (nP <= cc['order']) & no; N_v = (nV <= cc['variant']) & nv_
    for axis, Pp, Nn, nt in (('order', P_o, N_o, no), ('variant_position', P_v, N_v, nv_)):
        val = ES.validate_cells([(f'planted module copies {nc}', sum(Pp[nc]), len(Pp[nc])) for nc in ncs], [(f'NEG- shuffled interruptions ({G})', int(Nn.sum()), int(nt.sum()))])
        # round F1d: the same cells counted on empirical P alone (POS- and NEG- empirical P against the empirical-only cut); blank = not computable (a table without empirical P)
        nm_ = 'order' if axis == 'order' else 'variant'; ce = cutE[G][nm_][0]; pcol = 'P_joint_order' if axis == 'order' else 'P_joint_variant'; ecol = pcol + '_empirical'; ne = negE[G][nm_]
        okE = ce != '' and bool(pos) and all(ecol in r for r in pos) and all((r[ecol] != '') == (r[pcol] != '') for r in pos)
        PE = {nc: passes([r for r in pos if r['module_copies'] == nc], ecol, ce) for nc in ncs} if okE else {}; NE = int(np.sum((ne <= ce) & ~np.isnan(ne))) if okE else ''
        valE = ES.validate_cells([(f'planted module copies {nc}', sum(PE[nc]), len(PE[nc])) for nc in ncs], [(f'NEG- shuffled interruptions ({G})', NE, int(nt.sum()))])['validation'] if okE else 'PROVISIONAL'
        ntail = sum(1 for r in pos if str(r.get(pcol + '_how', '')).startswith(LC.TAIL_KIND))
        for nc in ncs: AXV.append((G, axis, 'POS', f'planted module copies {nc}', sum(Pp[nc]), len(Pp[nc]), round(sum(Pp[nc]) / len(Pp[nc]), 3) if Pp[nc] else '', f'>= {ES.MIN_POWER}', val['validation'], val['text'], sum(PE[nc]) if okE else '', valE, ce, ntail))
        AXV.append((G, axis, 'NEG', f'NEG- shuffled interruptions ({G}), tests with a P at the calibrated cut', int(Nn.sum()), int(nt.sum()), round(float(Nn.sum()) / max(1, int(nt.sum())), 4), f'<= {ES.MAX_FALSE}', val['validation'], val['text'], NE, valE, ce, ''))
    both = no & nv_
    for rule, fp_, fn_ in (('order AND variant_position (the rule of the class)', lambda a, b: a and b, N_o & N_v), ('order alone', lambda a, b: a, N_o), ('variant_position alone', lambda a, b: b, N_v), ('order OR variant_position', lambda a, b: a or b, N_o | N_v)):
        for nc in ncs:
            k = sum(fp_(a, b) for a, b in zip(P_o[nc], P_v[nc])); RUL.append((G, rule, 'POS planted modules', f'module copies {nc}', k, len(P_o[nc]), round(k / len(P_o[nc]), 3) if P_o[nc] else ''))
        den = int(both.sum()) if 'AND' in rule else int(no.sum()) if rule == 'order alone' else int(nv_.sum()) if rule.startswith('variant') else int((no | nv_).sum())
        RUL.append((G, rule, 'NEG- shuffled interruptions', 'tests of the genome with the P value(s) the rule needs', int(fn_.sum()), den, round(float(fn_.sum()) / max(1, den), 4)))
C.io.write_table(f'{OUT}/axis_validation.tsv', AXV, C.TAB.join(['calibration_genome', 'axis', 'kind', 'cell', 'called', 'n', 'rate', 'limit', 'axis_validation', 'cells',
    'called_empirical_only', 'axis_validation_empirical_only', 'cut_empirical_only', 'POS_tests_with_tail_P']))      # round F1d (added)
C.io.write_table(f'{OUT}/rule_comparison.tsv', RUL, C.TAB.join(['calibration_genome', 'rule', 'control', 'cell', 'called', 'n', 'rate']))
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
