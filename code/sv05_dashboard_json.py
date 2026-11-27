#!/usr/bin/env python
"""sv05_dashboard_json.py - RESULTS/VALIDATION_DASHBOARD_DATA.json (< 2 MB) for the main session's page.
Run with no arguments after sv04 (and after the MSSP lane, which feeds GT26 / RC01 when its RECURRENCE_PROFILE exists).

Cell codes (5 characters per locus x feature, in feature order of meta.features):
  state    V validated | O observed, not validated | T tested, not detected | U unresolved | N not analysed | A not applicable
  analysis A analysed | P pending | x not applicable
  qc       p pass | f fail | s sensitivity-limited | i inconclusive | - not tested | . n/a            (internal robustness gates only)
  orth     v pass | f fail | e E type provisional (HMM gate not passed) | l limited (RC01 only: exploratory profile, controls do not support the call; never counts as pass) | - not tested | . n/a   (independent computational method)
  indep    y supported | p partial | d discordant | n inconclusive (no block) | - not tested | . n/a  (read / assembly support)
"""
import os, json, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(HERE); EXTRAS = os.path.dirname(LANE)
RES = os.path.join(LANE, 'RESULTS'); SM = os.path.join(EXTRAS, 'supermatrix_all_loci_2026-11-23', 'RESULTS'); MS = os.path.join(EXTRAS, 'mssp_recurrence_2026-11-23', 'RESULTS')
D = '2026-11-23'
SC = {'VALIDATED': 'V', 'OBSERVED_NOT_VALIDATED': 'O', 'TESTED_NOT_DETECTED': 'T', 'UNRESOLVED': 'U', 'NOT_ANALYZED': 'N', 'NOT_APPLICABLE': 'A'}
ORD = ['UNRESOLVED', 'VALIDATED', 'OBSERVED_NOT_VALIDATED', 'TESTED_NOT_DETECTED', 'NOT_ANALYZED', 'NOT_APPLICABLE']


def cell_state(s):
    for o in ORD:
        if o in set(s): return o
    return 'NOT_ANALYZED'


def qc_code(s):
    s = set(s)
    if 'FAIL' in s: return 'f'
    if 'SENSITIVITY_LIMITED' in s: return 's'
    if 'INCONCLUSIVE' in s: return 'i'
    if 'PASS' in s: return 'p'
    if s <= {'NOT_APPLICABLE'}: return '.'
    return '-'


def orth_code(s):
    s = set(s)
    if 'NOT_PASSED_E_PROVISIONAL' in s: return 'e'
    if 'FAIL' in s: return 'f'
    if 'PASS' in s: return 'v'
    if s <= {'NOT_APPLICABLE'}: return '.'
    return '-'


def ind_code(s):
    s = set(s)
    for k, c in (('DISCORDANT', 'd'), ('PARTIAL', 'p'), ('SUPPORTED', 'y'), ('NO_SUPPORT_INCONCLUSIVE', 'n')):
        if k in s: return c
    if s <= {'NOT_APPLICABLE'}: return '.'
    return '-'


def main():
    st = pd.read_pickle(os.path.join(RES, '_build_state.pkl')); E2 = st['E2']; MT = st['MT'].copy(); RG = st['RG']
    fd = pd.read_csv(os.path.join(SM, 'feature_dictionary.tsv'), sep='\t', dtype=str, keep_default_na=False)
    gates = pd.read_csv(os.path.join(RES, 'VALIDATION_GATES_2026-11-23.tsv'), sep='\t', comment='#', dtype=str, keep_default_na=False)
    loci = pd.read_csv(os.path.join(SM, 'loci.tsv'), sep='\t')
    fix = pd.read_csv(os.path.join(LANE, 'inputs_Gar_fastagaps_arch', 'loci.tsv'), sep='\t', usecols=['locus_id', 'arch_class']).set_index('locus_id').arch_class
    loci['arch_class_v49'] = loci.arch_class
    m = loci.species == 'Gar'; loci.loc[m, 'arch_class'] = loci.loc[m, 'locus_id'].map(fix).fillna(loci.loc[m, 'arch_class'])
    feats = list(fd.feature_code)
    # RC01 from the MSSP lane
    rp = os.path.join(MS, 'RECURRENCE_PROFILE_2026-11-23.tsv'); have_rc = os.path.exists(rp)
    rc = {}
    if have_rc:
        P = pd.read_csv(rp, sep='\t').set_index('locus_id')
        for l, r in P.iterrows():
            if r.arch_class in ('I', 'S'):
                rc[l] = ('L' if r.local_recurrence else '') + ('D' if r.dispersed_recurrence else '') or '-'
        feats_ext = feats + ['RC01']
    else: feats_ext = feats
    # ---- cell aggregation
    g = E2.groupby(['locus_id', 'feature_code'])
    cell = g.agg(state=('state_v2', cell_state), analysis=('analysis_status', lambda s: 'A' if 'ANALYZED' in set(s) else ('P' if 'PENDING' in set(s) else 'x')),
                 qc=('internal_qc_status', qc_code), orth=('orthogonal_validation_status', orth_code), ind=('independent_data_support', ind_code)).reset_index()
    cell['state'] = cell.state.map(SC)
    cm = {(r.locus_id, r.feature_code): r.state + r.analysis + r.qc + r.orth + r.ind for r in cell.itertuples()}
    rows = []
    for _, L in loci.iterrows():
        s = ''.join(cm.get((L.locus_id, f), 'Nx...') for f in feats)
        if have_rc:
            if L.locus_id in rc: s += 'OA.l.'
            else: s += 'Ax...'
        rows.append(dict(id=L.locus_id, sp=L.species, cls=L.arch_class, cls49=L.arch_class_v49, fam=str(L.dominant_family), chr=L.chrom, s=int(L.start0), e=int(L.end), cells=s, rc=rc.get(L.locus_id, '')))
    # ---- metrics (cells)
    app = cell[cell.analysis != 'x']
    req = set(fd[fd.required == 'yes'].feature_code)
    def metrics(c):
        n_app = len(c); n_an = int((c.analysis == 'A').sum())
        qt = int(c.qc.isin(list('pfsi')).sum()); op = int(c.orth.isin(['v', 'f', 'e']).sum()); it = int(c.ind.isin(list('ypdn')).sum())
        return dict(applicable_cells=n_app, analytical_coverage=round(n_an / n_app, 4) if n_app else None,
                    internal_qc_coverage=round(qt / n_an, 4) if n_an else None, internal_qc_pass_rate=round(int((c.qc == 'p').sum()) / qt, 4) if qt else None,
                    orthogonal_coverage=round(op / n_an, 4) if n_an else None, orthogonal_pass_rate=round(int((c.orth == 'v').sum()) / op, 4) if op else None,
                    independent_data_tested=it, independent_data_support_rate=round(int((c.ind == 'y').sum()) / it, 4) if it else None,
                    structural_interpretation_resolved=round(int(((c.analysis == 'A') & (c.state != 'U')).sum()) / n_an, 4) if n_an else None,
                    validated_cells=int((c.state == 'V').sum()), unresolved_cells=int((c.state == 'U').sum()), pending_cells=int((c.analysis == 'P').sum()))
    allm = metrics(app); reqm = metrics(app[app.feature_code.isin(req)])
    dim = {}
    for key, col in (('by_feature', 'feature_code'),):
        dim[key] = {f: metrics(app[app.feature_code == f]) for f in feats}
    scale = fd.set_index('feature_code').scale
    app2 = app.assign(scale=app.feature_code.map(scale)); dim['by_scale'] = {s: metrics(app2[app2.scale == s]) for s in sorted(app2.scale.unique())}
    grp = fd.set_index('feature_code').group_name; app2 = app2.assign(group=app2.feature_code.map(grp)); dim['by_group'] = {s: metrics(app2[app2.group == s]) for s in sorted(app2.group.unique())}
    lm = loci.set_index('locus_id'); app2 = app2.assign(sp=app2.locus_id.map(lm.species), cls=app2.locus_id.map(lm.arch_class))
    dim['by_species'] = {s: metrics(app2[app2.sp == s]) for s in ('Gar', 'Mac')}; dim['by_class'] = {s: metrics(app2[app2.cls == s]) for s in sorted(app2.cls.unique())}
    # ---- GT26 / RC01 method row
    if have_rc:
        IS = P[P.arch_class.isin(['I', 'S'])]; det = int((IS.local_recurrence | IS.dispersed_recurrence).sum())
        MT.loc[MT.gate == 'GT26', ['eligible', 'tested', 'passed', 'rate', 'not_tested', 'failed_or_inconclusive', 'unresolved', 'note']] = [len(IS), len(IS), 0, None, 0, len(IS), len(IS),
                'LIMITED / PARTIALLY VALIDATED (GT26a): exploratory profile only. ' + str(det) + ' of ' + str(len(IS)) + ' I/S loci carry a local or dispersed call beyond the order-2 Markov NEG- pool (q <= 0.05); passed is set to 0 because the local call fired in 0 of 240 POS-planted-local controls and the dispersed call is called in 66-100% of loci per class; not counted as a pass, never upgrades a cell; the rest = not distinguishable from the tested null models']
        MT.loc[MT.gate == 'GT26', 'status'] = 'LIMITED'
    sc = pd.read_csv(os.path.join(RES, f'STATUS_CHANGES_{D}.tsv'), sep='\t'); acc = pd.read_csv(os.path.join(RES, f'BEFORE_AFTER_VALIDATION_ACCOUNTING_{D}.tsv'), sep='\t').fillna('')
    pri = pd.read_csv(os.path.join(RES, f'PRIORITIZED_ANALYSES_{D}.tsv'), sep='\t'); prop = pd.read_csv(os.path.join(RES, f'PROPOSED_CHANGES_{D}.tsv'), sep='\t')
    out = dict(meta=dict(date=D, coords='v4.9; Gar architecture tables from the FASTA-gap rerun (gaps.fromFASTA.bed); architecture_v49 untouched',
                         features=[dict(code=r.feature_code, group=r.group_name, scale=r.scale, name=r.feature, required=r.required) for r in fd.itertuples()] + ([dict(code='RC01', group='recurrence (MSSP lane)', scale='locus', name='local / dispersed recurrence within I / S (LIMITED: controls do not support the call)', required='no', status='limited')] if have_rc else []),
                         cell_codes=__doc__.split('Cell codes')[1].strip(), note='VALIDATED requires a documented gate with upgrade_allowed = yes; analysis complete != validated'),
               loci=rows, metrics=dict(all_applicable=allm, required_only=reqm, **dim),
               methods=MT.fillna('').to_dict('records'),
               rc_limited_note=open(os.path.join(MS, 'CALIBRATION_NOTE_recurrence_2026-11-23.txt')).read().replace(chr(10), ' ').strip() if have_rc else '',
               gates=gates[['gate_id', 'scale', 'features', 'criterion', 'evidence_type', 'upgrade_allowed']].to_dict('records'),
               accounting=acc.to_dict('records'), status_change_counts=sc.groupby(['kind', 'feature_code']).size().reset_index(name='n').to_dict('records'),
               remaining=RG[['feature_code', 'pending', 'unresolved', 'validated']].to_dict('records'), priorities=pri.to_dict('records'),
               proposed_change_counts=prop.groupby('kind').size().reset_index(name='n').to_dict('records'),
               filters=dict(species=['Gar', 'Mac'], architecture=sorted(loci.arch_class.unique()), family=sorted(loci.dominant_family.astype(str).unique()), feature_group=sorted(fd.group_name.unique()),
                            evidence_level=['VALIDATED', 'OBSERVED_NOT_VALIDATED', 'TESTED_NOT_DETECTED', 'UNRESOLVED', 'NOT_ANALYZED', 'NOT_APPLICABLE']))
    p = os.path.join(RES, 'VALIDATION_DASHBOARD_DATA.json'); json.dump(out, open(p, 'w'), separators=(',', ':'), default=lambda o: None if (isinstance(o, float) and np.isnan(o)) else str(o))
    print('bytes', os.path.getsize(p)); print(json.dumps(reqm))


if __name__ == '__main__':
    main()
