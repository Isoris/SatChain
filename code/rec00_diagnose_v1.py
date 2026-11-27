#!/usr/bin/env python
"""rec00_diagnose_v1.py (SatChain v5.0, 2026-11-26): the diagnosis of the v4.9 MSSP run, recomputed from its stored tables (read only).
Nothing is rerun: every number comes from BASELINE RESULTS (RECURRENCE_PROFILE, RECURRENCE_NEG, CONTROLS_RAW, MSSP_BETWEEN_NULLS,
MSSP_BETWEEN_SEQ, MSSP_WITHIN_LOCUS_TEST) and from the text of run_chain.sh.  Writes REPORT_rec_v50_diagnosis_<date>.txt and
DIAGNOSIS_v1_numbers_<date>.tsv (item, value, source) to the output folder.
usage: python -B -P -X utf8 code/rec00_diagnose_v1.py [--out <folder>]"""
import os, sys, argparse
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rec_common as C


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); ap.add_argument('--out', default=C.OUT); a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True); B = C.PATHS['baseline']; rows = []; L = []
    def put(item, value, source): rows.append(dict(item=item, value=value, source=source)); L.append(f'  {item}: {value}')
    rd = lambda n: pd.read_csv(os.path.join(B, n), sep='\t')
    O = rd('RECURRENCE_PROFILE_2026-11-23.tsv'); N = rd('RECURRENCE_NEG_2026-11-23.tsv'); Ct = rd('CONTROLS_RAW_recurrence_2026-11-23.tsv')
    mk = N[N.null == 'markov2']; ws = N[N.null == 'windowshuffle']; q = [0.05, 0.25, 0.5, 0.75, 0.95]
    L.append('1 LOCAL call (defect 1)')
    put('loci / v1 LOCAL calls / v1 DISPERSED calls', f'{len(O)} / {int(O.local_recurrence.sum())} / {int(O.dispersed_recurrence.sum())}', 'RECURRENCE_PROFILE')
    put('observed local_cov, quantiles 5 25 50 75 95 %', ' '.join(f'{x:.3f}' for x in O.local_cov.quantile(q)), 'RECURRENCE_PROFILE')
    put('order-2 Markov copies (2 per locus) local_cov, same quantiles', ' '.join(f'{x:.3f}' for x in mk.local_cov.quantile(q)), 'RECURRENCE_NEG null = markov2')
    put('window-shuffled copies local_cov, same quantiles', ' '.join(f'{x:.3f}' for x in ws.local_cov.quantile(q)), 'RECURRENCE_NEG null = windowshuffle')
    put('Markov copies with local_cov >= 0.90', f'{int((mk.local_cov >= 0.9).sum())} of {len(mk)} ({(mk.local_cov >= 0.9).mean():.1%})', 'RECURRENCE_NEG')
    per = mk.groupby('locus_id').local_cov.min()
    put('loci whose two Markov copies both have local_cov >= 0.90', f'{int((per >= 0.9).sum())} of {len(per)} ({(per >= 0.9).mean():.1%})', 'RECURRENCE_NEG')
    put('smallest v1 P_local over the 425 loci; loci at that P; smallest BH q', f'{O.P_local_cov.min():.4f}; {int((O.P_local_cov <= O.P_local_cov.min() + 1e-12).sum())}; {O.q_local_cov.min():.3f}', 'RECURRENCE_PROFILE')
    put('loci with P <= 0.05 against the window-shuffle pool (the null the threshold came from) and local_cov >= 0.05', f'{int(((O.Pws_local_cov <= 0.05) & (O.local_cov >= 0.05)).sum())} of {len(O)}', 'RECURRENCE_PROFILE column Pws_local_cov')
    pl = Ct[Ct.control == 'POS-planted-local']; ne = Ct[Ct.control == 'NEG-unplanted']
    put('v1 controls: planted local arrays called local', f'{int(pl.called_local.sum())} of {len(pl)}; smallest P_local of ALL {len(Ct)} controls {Ct.P_local.min():.3f}', 'CONTROLS_RAW')
    put('v1 unplanted Markov backgrounds: local_cov median; share with local_cov >= 0.90', f'{ne.local_cov.median():.3f}; {(ne.local_cov >= 0.9).mean():.1%} ({int((ne.local_cov >= 0.9).sum())} of {len(ne)})', 'CONTROLS_RAW')
    put('planted local arrays: local_cov median (expected from a 6-kb array alone: median of 6,600 / span)', f'{pl.local_cov.median():.3f} ({(6600 / pl.span_bp).median():.3f})', 'CONTROLS_RAW')
    L.append('2 DISPERSED call (defect 2)')
    put('v1 DISPERSED call rate per class', '; '.join(f'{k} {v:.0%}' for k, v in O.groupby('arch_class').dispersed_recurrence.mean().items()), 'RECURRENCE_PROFILE')
    for d, g in pl.groupby('divergence'): put(f'planted TANDEM arrays at {d:.0%} called DISPERSED by v1', f'{int(g.called_dispersed.sum())} of {len(g)}', 'CONTROLS_RAW')
    L.append('3 q-column names (defect 3)')
    BN = rd('MSSP_BETWEEN_NULLS_2026-11-23.tsv.gz'); qc = [c for c in BN.columns if c.endswith('_q')]
    put('q columns in the stored between-locus table', ' '.join(qc), 'MSSP_BETWEEN_NULLS')
    bad = [c for c in qc if '_qN_q' in c]
    put('columns hit by str.replace', ' '.join(bad) + '  (mp06 reads FCS_w_PN_q, which does not exist)', 'MSSP_BETWEEN_NULLS; mp03 line "col.replace(\'_P\', \'_q\')"')
    if 'FCS_w_qN_q' in BN:
        s1 = (BN.FCS_w_qN_q <= 0.05) & (BN.FCS_w_PN_excess > 0); s2 = (BN.ROI_g_CN_q <= 0.05) & (BN.ROI_g_CN_excess > 0); s3 = (BN.ASI_CN_q <= 0.05) & (BN.ASI_CN_excess > 0)
        put('pairs with q <= 0.05 and positive excess: FCS_w / ROI_g / ASI', f'{int(s1.sum())} / {int(s2.sum())} / {int(s3.sum())}', 'MSSP_BETWEEN_NULLS')
        put('graph edges of the stored run / edges had FCS been read under its real name (>= 2 of FCS_w, ROI_g, ASI; BSI had no q <= 0.05)', f'0 / {int(((s1.astype(int) + s2.astype(int) + s3.astype(int)) >= 2).sum())}', 'MSSP_GRAPH_edges; recomputed')
    L.append('4 null resolution (defect 4)')
    L.append('   (a P at the floor is rejected by BH only when the floor is <= 0.05 x k / m for some rank k; with 100 draws the floor is 0.0099)')
    for c in [c for c in BN.columns if c.endswith('_P')]:
        p = BN[c].dropna(); fl = p.min(); k = int((p <= fl + 1e-12).sum()); qq = BN[c.replace('_P', '_q')].dropna()     # the stored q (BH per scope), under the name mp03 gave it
        put(f'{c}: tested / at the floor {fl:.4f} / P <= 0.05 / smallest stored q / stored q <= 0.05', f'{len(p)} / {k} / {int((p <= 0.05).sum())} / {qq.min():.4f} / {int((qq <= 0.05).sum())}', 'MSSP_BETWEEN_NULLS')
    thr = {}
    for c in [c for c in BN.columns if c.endswith('_P')]:
        qc = c.replace('_P', '_q')
        thr[c[:-2]] = {sc: (float(d.loc[d[qc] <= 0.05, c].max()) if (d[qc] <= 0.05).any() else 0.0) for sc, d in BN.groupby('scope_file')}
    put('largest P that v1 rejected (BH q <= 0.05), per index and scope; 0 = no P could be rejected, so a planted pair could not be called either',
        '; '.join(f'{k} ' + '/'.join(f'{sc} {v:.4f}' for sc, v in d.items()) for k, d in thr.items()), 'MSSP_BETWEEN_NULLS')
    for gname in ('Gar', 'Mac'):
        S = rd(f'MSSP_BETWEEN_SEQ_{gname}_2026-11-23.tsv.gz'); p = S.BSI_P.dropna(); fl = p.min(); k = int((p <= fl + 1e-12).sum())
        put(f'BSI {gname}: candidate pairs / BSI > 0 / at the floor {fl:.4f} (30 draws) / smallest BH q / q <= 0.05', f'{len(p)} / {int((S.BSI > 0).sum())} / {k} / {S.BSI_q.min():.4f} / {int((S.BSI_q <= 0.05).sum())}', 'MSSP_BETWEEN_SEQ')
        put(f'BSI {gname}: candidate pairs with BSI = 0 that still got 30 null draws', f'{int(((S.BSI == 0) & S.BSI_P.notna()).sum())} (their P is 1 by construction)', 'MSSP_BETWEEN_SEQ')
    Wt = rd('MSSP_WITHIN_LOCUS_TEST_2026-11-23.tsv')
    for c in ('FCS_p_P', 'ROI_g_P', 'ASI_P'):
        p = Wt[c].dropna(); put(f'within-locus {c} (40 draws): tested / smallest P / P <= 0.05 / q <= 0.05', f'{len(p)} / {p.min():.4f} / {int((p <= 0.05).sum())} / {int((Wt[c[:-2] + "_q"] <= 0.05).sum())}', 'MSSP_WITHIN_LOCUS_TEST')
    put('v1 screen: pairs tested / pairs not tested', f'{int((BN.screen == "screened").sum())} / {int((BN.screen != "screened").sum())} (the screen used FCS_p, ROI_g and ASI, the tested statistics)', 'MSSP_BETWEEN_NULLS')
    L.append('5 driver (defect 5)')
    sh = os.path.join(C.LANE49, 'code', 'run_chain.sh'); txt = open(sh).read() if os.path.exists(sh) else ''
    put('steps named in run_chain.sh', ' '.join(w for w in txt.replace(';', ' ').split() if w.startswith('mp0')) + f'  (mp02 present: {"mp02" in txt})', 'code/run_chain.sh')
    lg = os.path.join(B, '_mp02_stdout.txt'); cl = os.path.join(B, '_chain_log.txt')
    if os.path.exists(lg) and os.path.exists(cl):
        import time
        put('token table written / chain started', f'{time.strftime("%Y-%m-%d %H:%M", time.localtime(os.path.getmtime(os.path.join(B, "_tokens.pkl"))))} / first line of the chain log: {open(cl).readline().strip()}', '_tokens.pkl mtime; _chain_log.txt')
    L.append('6 controls of the between-locus indices (defect 6)')
    put('planted pairs for FCS / ROI / ASI / DSI / OSI / BSI in the stored run', 'none (the only controls are sequences with planted arrays or blocks, read by the recurrence profile)', 'CONTROLS_* files of the lane')
    head = ['REPORT rec_v50 diagnosis of the v4.9 MSSP run', f'date {C.DATE}; source tables (read only): {B}', 'Every number is recomputed from the stored tables by code/rec00_diagnose_v1.py.', '']
    open(os.path.join(a.out, f'REPORT_rec_v50_diagnosis_{C.DATE}.txt'), 'w', encoding='utf-8').write('\n'.join(head + L) + '\n')
    C.write_tsv(pd.DataFrame(rows), os.path.join(a.out, f'DIAGNOSIS_v1_numbers_{C.DATE}.tsv'))
    print('\n'.join(L))


if __name__ == '__main__':
    main()
