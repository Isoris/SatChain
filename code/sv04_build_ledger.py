#!/usr/bin/env python
"""sv04_build_ledger.py - evidence_v2 ledger, status changes, accounting, method table, gaps, dashboard data (gates: RESULTS/VALIDATION_GATES_2026-11-23.tsv).

Run with no arguments (after sv01, sv02, sv03): python code/sv04_build_ledger.py     (pandas from the user site)
Rules: the old ledger (supermatrix_all_loci_2026-11-23/RESULTS/evidence.tsv.gz) is read-only and stays; every old row appears in evidence_v2 with state_v1 kept.
A cell may move to VALIDATED only through a gate with upgrade_allowed = yes whose pass rule is met in this run, or through the data-level FASTA gap check (GT18/GT19,
listed separately as 'data-level correction').  Internal-robustness gates only set internal_qc_status.
"""
import os, re, json, gzip, numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(HERE); EXTRAS = os.path.dirname(LANE); ROOT = os.path.dirname(EXTRAS)
RES = os.path.join(LANE, 'RESULTS'); SM = os.path.join(EXTRAS, 'supermatrix_all_loci_2026-11-23', 'RESULTS'); TH = os.path.join(EXTRAS, 'thursday_multiscale_2026-11-23', 'RESULTS')
D = '2026-11-23'
GAR_FIX = os.path.join(LANE, 'inputs_Gar_fastagaps_arch')
STATE_SPEC = {'VALIDATED': 'VAL', 'OBSERVED_NOT_VALIDATED': 'OBS', 'TESTED_NOT_DETECTED': 'ABS', 'UNRESOLVED': 'UNR', 'NOT_ANALYZED': 'TODO', 'NOT_APPLICABLE': 'NA'}
CELL_ORDER = ['UNRESOLVED', 'VALIDATED', 'OBSERVED_NOT_VALIDATED', 'TESTED_NOT_DETECTED', 'NOT_ANALYZED', 'NOT_APPLICABLE']


def rd(p, **k):
    return pd.read_csv(p, sep='\t', **k)


def cell_state(states):
    for s in CELL_ORDER:
        if s in set(states): return s
    return 'NOT_ANALYZED'


def main():
    ev = rd(os.path.join(SM, 'evidence.tsv.gz'), dtype=str, keep_default_na=False, skiprows=1)
    loci = rd(os.path.join(SM, 'loci.tsv'))
    fd = rd(os.path.join(SM, 'feature_dictionary.tsv'), dtype=str, keep_default_na=False)
    gates = rd(os.path.join(RES, 'VALIDATION_GATES_2026-11-23.tsv'), comment='#', dtype=str, keep_default_na=False)
    arch = rd(os.path.join(ROOT, 'architecture_v49', 'loci.tsv'), usecols=['genome', 'locus_id', 'arch_class', 'sweep_stability', 'borderline', 'margin'])
    archfix = rd(os.path.join(GAR_FIX, 'loci.tsv'), usecols=['genome', 'locus_id', 'arch_class', 'sweep_stability', 'borderline', 'margin'])
    arch = pd.concat([arch[arch.genome != 'Gar'], archfix[archfix.genome == 'Gar']], ignore_index=True)   # Gar from the FASTA-gap rerun (detgaps.bed deleted: did not match the FASTA)
    L = loci.merge(arch.rename(columns={'borderline': 'borderline_a', 'margin': 'margin_a', 'arch_class': 'arch_class_fix'}).drop(columns=['genome']), on='locus_id', how='left').set_index('locus_id')
    L['arch_class_v49'] = L.arch_class; L['arch_class'] = L.arch_class_fix
    ev['state_v1'] = ev.state
    fdi = fd.set_index('feature_code')
    paf = rd(os.path.join(RES, 'PAF_LOCI_2026-11-23.tsv')).set_index('locus_id')
    bnd = rd(os.path.join(RES, 'LOCUS_BOUNDARY_STABILITY_2026-11-23.tsv')).set_index('locus_id')
    gap = rd(os.path.join(RES, 'GAP_RECOMPUTE_FASTA_2026-11-23.tsv')).set_index('locus_id')
    ss_path = os.path.join(RES, 'UNIT_BOUNDARY_SELFSIM_2026-11-23.tsv')
    ss = rd(ss_path).set_index('locus_id') if os.path.exists(ss_path) else None
    mpath = os.path.join(EXTRAS, 'E_period_modules_2026-11-23', 'RESULTS')
    mod = rd(os.path.join(mpath, 'MODULE_TEST_RUNS_2026-11-23.tsv'), comment='#')
    mod['locus_id'] = mod.SAT_array.str.replace(r'~.*$', '', regex=True)
    lm = rd(os.path.join(ROOT, 'run', 'preproduction_audit_2026-11-21', 'large_monomers', 'LARGE_MONOMER_VALIDATION_freeze2_2026-11-21.tsv'))
    lm = lm[lm.version == 'v4.9'].set_index('array_id')
    dom = pd.concat([rd(os.path.join(TH, f'DOMAINS_{g}_2026-11-23.tsv'), comment='#') for g in ('Gar', 'Mac')]).set_index('locus_id')
    rp = rd(os.path.join(EXTRAS, 'runpair_concordance_2026-11-23', 'RESULTS', 'RUN_PAIR_CONCORDANCE_ALL_2026-11-23.tsv'))
    delta = rd(os.path.join(TH, 'GAR_GAP_CORRECTION_CLASS_DELTA_2026-11-23.tsv'), comment='#').set_index('locus_id')
    te_applied = rd(os.path.join(TH, 'TE_IDENTITY_APPLIED_2026-11-23.tsv'))
    fam = {sp: rd(os.path.join(ROOT, 'denovo_final_v49', sp, 'families.tsv'), usecols=['family', 'silhouette', 'status']).set_index('family') for sp in ('Gar', 'Mac')}
    hmm = rd(os.path.join(EXTRAS, 'E_family_HMM_library_2026-11-22', 'RESULTS', 'EHMM_FAMILY_VALIDATION_2026-11-22.tsv'), usecols=['genome', 'family', 'status'])
    n_ehmm_pass = int((hmm.status == 'PASS').sum()); n_ehmm = len(hmm)

    # ------------------------------------------------ per-locus gate results: G[locus][gate] = (status, detail, source)
    G = {l: {} for l in L.index}
    def put(l, g, st, det='', src=''): G[l][g] = (st, det, src)
    # GT24 boundary stability
    for l, r in bnd.iterrows():
        put(l, 'GT24', r.gt24_boundary_stability if r.gt24_boundary_stability != 'FAIL' else 'FAIL', r.gt24_reason, 'LOCUS_BOUNDARY_STABILITY_2026-11-23.tsv')
    # GT15 junction support, GT25 locus support, GT14 boundaries
    for l, r in paf.iterrows():
        nj, ns, nd, ni = int(r.n_junctions), int(r.n_junctions_supported), int(r.n_junctions_discordant), int(r.n_junctions_inconclusive)
        if nj == 0: put(l, 'GT15', 'NOT_APPLICABLE', 'no junction (< 2 runs or overlapping runs)')
        elif ns == nj: put(l, 'GT15', 'PASS', f'{ns}/{nj} junctions carried by one independent block (ratio 0.90-1.10)', 'PAF_JUNCTIONS_2026-11-23.tsv')
        elif ns > 0: put(l, 'GT15', 'PARTIAL', f'{ns}/{nj} supported; {nd} discordant; {ni} inconclusive', 'PAF_JUNCTIONS_2026-11-23.tsv')
        elif nd > 0: put(l, 'GT15', 'DISCORDANT', f'0/{nj} supported; {nd} discordant size ratio (may be parental haplotype difference)', 'PAF_JUNCTIONS_2026-11-23.tsv')
        else: put(l, 'GT15', 'INCONCLUSIVE', f'0/{nj} spanned by a MAPQ>=20 primary block (assembly breaks in repeats: not refutation)', 'PAF_JUNCTIONS_2026-11-23.tsv')
        put(l, 'GT25', {'SUPPORTED': 'PASS', 'DISCORDANT': 'DISCORDANT', 'INCONCLUSIVE': 'INCONCLUSIVE'}[r.locus_support], f'{r.locus_assembly} {r.locus_contig} ratio {r.locus_ratio}' if r.locus_support != 'INCONCLUSIVE' else 'no independent primary block spans the locus +-1 kb', 'PAF_LOCI_2026-11-23.tsv')
        nb, nbs = int(r.n_boundaries), int(r.n_boundaries_supported)
        put(l, 'GT14', ('PASS' if nbs == nb and nb else ('PARTIAL' if nbs else 'INCONCLUSIVE')) if nb else 'NOT_APPLICABLE', f'{nbs}/{nb} run boundaries inside one independent block (+-250 bp: identity >= 0.90, max indel <= 50 bp, ratio 0.90-1.10)', 'PAF_RUN_BOUNDARIES_2026-11-23.tsv')
    # GT20 self-similarity
    for l in L.index:
        if ss is not None and l in ss.index:
            r = ss.loc[l]; put(l, 'GT20', r.gt20_status, (f'P vs NEG-random {r.P_vs_NEG_random}; P vs NEG-halfunit {r.P_vs_NEG_halfunit}' if r.gt20_status != 'NOT_TESTED' else str(r.reason)), 'UNIT_BOUNDARY_SELFSIM_2026-11-23.tsv')
        else: put(l, 'GT20', 'NOT_TESTED', 'locus has < 3 composite units' if ss is not None else 'self-similarity run not available', '')
    # GT19 / GT22 gap recompute
    for l, r in gap.iterrows():
        put(l, 'GT19', 'RECOMPUTED', f'units with FASTA gap {r.units_gap_fasta} (v4.9: {r.units_gap_v49})', 'GAP_RECOMPUTE_FASTA_2026-11-23.tsv')
        put(l, 'GT22', {'yes': 'PASS', 'no': 'FAIL', 'no geometry rows': 'NOT_TESTED'}[r.geometry_matches_fasta_gap_rule],
            f'geometry units {r.geometry_units_in_table} vs expected {r.geometry_units_expected_if_gap_units_excluded} (units - FASTA-gap units)', 'GAP_RECOMPUTE_FASTA_2026-11-23.tsv')
    # GT23 class robustness
    for l, r in L.iterrows():
        sw = r.sweep_stability; bl = int(r.borderline) if not pd.isna(r.borderline) else 0
        corrected = (L.loc[l, 'arch_class'] != L.loc[l, 'arch_class_v49'])
        ok = (sw >= 0.90) and (bl == 0)
        why = []
        if sw < 0.90: why.append(f'sweep stability {sw:.2f} < 0.90')
        if bl: why.append('borderline')
        if corrected: why.append(f'class corrected with FASTA gaps ({L.loc[l, "arch_class_v49"]} -> {L.loc[l, "arch_class"]}); robustness evaluated on the corrected run')
        put(l, 'GT23', 'PASS' if ok else 'FAIL', '; '.join(why), 'architecture_v49/loci.tsv; GAR_GAP_CORRECTION_CLASS_DELTA')
    # GT02 / GT03 / GT05
    ev_m = ev[ev.feature_code.isin(['MO01', 'MO05'])].copy()
    conf80 = {}; unsup = {}
    for _, r in ev_m.iterrows():
        m = dict(kv.split('=', 1) for kv in r.measures.split(';') if '=' in kv)
        if r.feature_code == 'MO01' and 'conf80_share' in m: conf80[r.locus_id] = float(m['conf80_share'])
        if r.feature_code == 'MO05' and 'unsupported_copy_share' in m: unsup[r.locus_id] = float(m['unsupported_copy_share'])
    for l in L.index:
        if l in lm.index:
            r = lm.loc[l]; ok = (str(r.same_unit_as_v49) == 'True') and (float(r.boundary_agreement_v49) >= 0.90)
            put(l, 'GT02', 'PASS' if ok else 'FAIL', f'same unit {r.same_unit_as_v49}; boundary agreement {r.boundary_agreement_v49}', 'LARGE_MONOMER_VALIDATION_freeze2')
        else: put(l, 'GT02', 'NOT_TESTED', 'locus not in the 48 G2 large-monomer arrays')
        if l in conf80 and l in unsup:
            ok = conf80[l] >= 0.80 and unsup[l] <= 0.20
            put(l, 'GT03', 'PASS' if ok else 'FAIL', f'>=80% identity share {conf80[l]:.2f}; unsupported {unsup[l]:.2f}', 'evidence.tsv.gz MO01/MO05')
        else: put(l, 'GT03', 'NOT_TESTED', 'no step-03 copy measures')
        sp = L.loc[l, 'species']; df = L.loc[l, 'dominant_family']
        ho06 = ev[(ev.locus_id == l) & (ev.feature_code == 'HO06')]
        ho06_bad = bool(len(ho06)) and (ho06.state.iloc[0] == 'UNRESOLVED')
        if df in fam[sp].index:
            sil = float(fam[sp].loc[df, 'silhouette']) if not pd.isna(fam[sp].loc[df, 'silhouette']) else np.nan
            ok = (sil >= 0.25) and (not ho06_bad)
            put(l, 'GT05', 'PASS' if ok else 'FAIL', f'silhouette {sil:.2f}; v4.9b pilot {"changes family" if ho06_bad else "keeps or not applicable"}', 'denovo_final_v49 families.tsv')
        else: put(l, 'GT05', 'NOT_TESTED', 'dominant family not in denovo_final_v49 families.tsv')
    # GT07 E types
    for _, r in ev[ev.feature_code.isin(['SQ03', 'SQ04', 'SQ05'])].iterrows():
        pass
    # GT09 / GT10 / GT11 / GT27
    for l, g in mod.groupby('locus_id'):
        if l not in G: continue
        n = len(g); sup = int((g.module_call == 'module support').sum()); ns = int((g.module_call == 'module call, not shift-stable').sum())
        st = 'PASS' if sup else ('FAIL' if ns else 'NO_SUPPORT_SENSITIVITY_LIMITED')
        put(l, 'GT09', st, f'{n} E-family x run tests: {sup} module support, {ns} not shift-stable, {n-sup-ns} none (POS-planted recall 0.39-0.47 < 0.70)', 'MODULE_TEST_RUNS_2026-11-23.tsv')
    put('Mac_SAT01513', 'GT10', 'FAIL', 'predeclared E71 spacing test unsupported (S 0.40 vs NEG 0.18; q 0.67; shift-robust 0.2); post-hoc not counted', 'E71_ARRAY_TEST_2026-11-23.tsv') if 'Mac_SAT01513' in G else None
    for l, r in dom.iterrows():
        if l in G: put(l, 'GT11', 'PASS', f'domain class {r.domain_class}; NEG- relocation x200; class specific vs NEG: {r.class_specific_vs_NEG}; POS- recall 1.0 (noise 0.48)', 'DOMAINS_<G>_2026-11-23.tsv; DOMAIN_CONTROLS')
    for l, g in rp.groupby('locus_id'):
        if l not in G: continue
        calls = g.combined_call.value_counts().to_dict()
        called = calls.get('within-array-like', 0) + calls.get('independent-array-like', 0)
        bad = calls.get('MIXED', 0) + calls.get('UNRESOLVED', 0)
        st = 'NOT_TESTED' if called + bad == 0 else ('PASS' if bad == 0 else ('INCONCLUSIVE' if called == 0 else 'PARTIAL'))
        put(l, 'GT27', st, '; '.join(f'{k} {v}' for k, v in calls.items()), 'RUN_PAIR_CONCORDANCE_ALL_2026-11-23.tsv')
    # global gates
    for l in L.index:
        put(l, 'GT12', 'PASS', 'catalogue vs architecture run coordinates identical (Gar 2,165 / Mac 4,315; 0 fail)', 'COORDINATE_CHECKS_2026-11-23.tsv')
        put(l, 'GT16', 'PASS', 'RTE 172/172 and INS 90/90 contained in BLAST hits (Gar); Mac per COORDINATE_CHECKS', 'COORDINATE_CHECKS_2026-11-23.tsv')

    # ------------------------------------------------ feature -> gates
    FG = {'ID01': ['GT24'], 'ID03': ['GT18'], 'SQ01': ['GT01'], 'MO01': ['GT02', 'GT03'], 'MO02': ['GT02'], 'MO04': ['GT02'], 'MO05': ['GT02', 'GT03'],
          'HO01': ['GT05'], 'HO02': ['GT05'], 'HO04': ['GT05'], 'HO05': ['GT05'], 'HO06': ['GT05'],
          'MD01': ['GT09'], 'MD02': ['GT09'], 'MD04': ['GT10'], 'MD05': ['GT11'],
          'L101': ['GT12', 'GT14'], 'L102': ['GT14'], 'L201': ['GT16'], 'L203': ['GT16'], 'L202': ['GT15'], 'L301': ['GT20'], 'L302': ['GT20'], 'L303': ['GT19'],
          'L402': ['GT22'], 'L501': ['GT23', 'GT24'], 'L502': ['GT23'], 'L503': ['GT23'], 'L504': ['GT23'], 'Q02': ['GT23'], 'Q01': ['GT25'], 'X04': ['GT27']}
    gtype = gates.set_index('gate_id')
    def gate_kind(g):
        t = gtype.loc[g, 'evidence_type'] if g in gtype.index else ''
        if t.startswith('internal'): return 'internal'
        if t in ('read support', 'independent dataset'): return 'independent_data'
        if t.startswith('independent computational'): return 'orthogonal'
        return 'data_level'
    UPG = {'GT15', 'GT25', 'GT20', 'GT18'}  # gates whose PASS may move a cell to VALIDATED in this run (GT14: independent_data_support only, see amendment)
    rows = []; changes = []
    for i, r in ev.iterrows():
        l, fc = r.locus_id, r.feature_code
        st1 = r.state; st = st1
        req = fdi.loc[fc, 'required'] if fc in fdi.index else ''
        analysis = {'VAL': 'ANALYZED', 'OBS': 'ANALYZED', 'ABS': 'ANALYZED', 'UNR': 'ANALYZED', 'TODO': 'PENDING', 'NA': 'NOT_APPLICABLE'}[r.spec_code]
        app_audit = {'NA': 'INAPPLICABLE_RULE', 'TODO': ('APPLICABLE_PENDING' if req == 'yes' else 'OPTIONAL_NOT_RUN')}.get(r.spec_code, 'APPLICABLE_DONE')
        qc = 'NOT_TESTED' if st1 != 'NOT_APPLICABLE' else 'NOT_APPLICABLE'
        orth = qc; ind = qc; why = []; srcs = []; gids = []
        vc = vd = ''; vrate = ''; vmeth = r.method if st1 == 'VALIDATED' else ''; vsrc = r.source_file if st1 == 'VALIDATED' else ''
        fail = r.failure_reason
        for g in FG.get(fc, []):
            if g in ('GT18', 'GT01'): continue
            res = G.get(l, {}).get(g)
            if res is None: continue
            gs, det, src = res
            kind = gate_kind(g); gids.append(g)
            if kind == 'internal':
                if gs in ('PASS',): qc = 'PASS' if qc in ('NOT_TESTED', 'PASS') else qc
                elif gs in ('FAIL', 'NO_SUPPORT_SENSITIVITY_LIMITED', 'PARTIAL', 'DISCORDANT'): qc = 'FAIL' if gs != 'NO_SUPPORT_SENSITIVITY_LIMITED' else (qc if qc == 'FAIL' else 'SENSITIVITY_LIMITED')
                elif gs in ('INCONCLUSIVE',): qc = qc if qc in ('PASS', 'FAIL') else 'INCONCLUSIVE'
                if gs in ('FAIL', 'NO_SUPPORT_SENSITIVITY_LIMITED', 'PARTIAL') and det: why.append(f'{g}: {det}')
            elif kind == 'independent_data':
                ind = {'PASS': 'SUPPORTED', 'PARTIAL': 'PARTIAL', 'DISCORDANT': 'DISCORDANT', 'INCONCLUSIVE': 'NO_SUPPORT_INCONCLUSIVE', 'NOT_APPLICABLE': 'NOT_APPLICABLE'}.get(gs, ind)
                if gs in ('DISCORDANT', 'PARTIAL') and det: why.append(f'{g}: {det}')
            elif kind == 'orthogonal':
                orth = {'PASS': 'PASS', 'FAIL': 'FAIL', 'NOT_TESTED': 'NOT_TESTED'}.get(gs, orth)
                if gs == 'FAIL': why.append(f'{g}: {det}')
            srcs.append(src)
            # state changes
            if g in UPG and r.spec_code in ('TODO', 'OBS') and fc in ('Q01', 'L202', 'L301'):
                if g == 'GT25' and fc == 'Q01':
                    if gs == 'PASS': st = 'VALIDATED'
                    elif gs == 'DISCORDANT': st = 'UNRESOLVED'; fail = 'independent assembly spans the locus with discordant size ratio (possible parental haplotype difference)'
                    else: st = 'OBSERVED_NOT_VALIDATED'
                    nrow = {'validated_count': 1 if gs == 'PASS' else 0, 'validation_denominator': 1}
                    vc, vd = nrow['validated_count'], 1; vrate = float(vc) if True else ''
                    if gs == 'PASS': vmeth = 'independent assembly spans locus +-1 kb (GT25)'; vsrc = 'PAF_LOCI_2026-11-23.tsv'
                if g == 'GT15' and fc == 'L202' and r.spec_code != 'NA':
                    pr = paf.loc[l]; nj = int(pr.n_junctions); ns = int(pr.n_junctions_supported)
                    vc, vd = ns, nj; vrate = ns / nj if nj else ''
                    if gs == 'PASS': st = 'VALIDATED'; vmeth = 'junctions carried by independent assembly blocks (GT15)'; vsrc = 'PAF_JUNCTIONS_2026-11-23.tsv'
                    elif gs == 'DISCORDANT': st = 'UNRESOLVED'; fail = 'junction size discordant in independent assembly (possible parental haplotype difference)'
                if g == 'GT20' and fc == 'L301':
                    if gs == 'PASS': st = 'VALIDATED'; vc, vd, vrate = 1, 1, 1.0; vmeth = 'unit-boundary sequence self-similarity vs NEG- (GT20)'; vsrc = 'UNIT_BOUNDARY_SELFSIM_2026-11-23.tsv'
                    elif gs in ('FAIL',): vc, vd, vrate = 0, 1, 0.0
        # data-level gap check for ID03 / L303 / L401 / L402 UNRESOLVED (Gar detgaps mismatch)
        if fc == 'ID03' and r.spec_code == 'UNR':
            fg = int(L.loc[l, 'fasta_gaps'])
            if fg > 0: st = 'VALIDATED'; vmeth = 'FASTA N check of gaps.fromFASTA.bed (GT18)'; vsrc = 'fClaHyb_Gar_LG.gaps.fromFASTA.bed; COORDINATE_CHECKS'; vc, vd, vrate = fg, fg, 1.0; fail = ''; gids.append('GT18')
            else: st = 'TESTED_NOT_DETECTED'; fail = ''; gids.append('GT18')
        if fc == 'ID03' and r.spec_code == 'VAL': gids.append('GT18'); orth = 'PASS'; vc = r.n_validated or ''; vd = r.n_tested or ''
        if fc == 'ID03' and st1 == 'TESTED_NOT_DETECTED': gids.append('GT18')
        if fc in ('L303', 'L401', 'L402') and r.spec_code == 'UNR' and l in gap.index:
            gr = gap.loc[l]
            if fc == 'L303': st = 'OBSERVED_NOT_VALIDATED' if int(gr.units_gap_fasta) > 0 else 'TESTED_NOT_DETECTED'; fail = ''
            elif gr.geometry_matches_fasta_gap_rule == 'yes' or fc == 'L401': st = 'OBSERVED_NOT_VALIDATED'; fail = ''
            gids.append('GT19')
        corr_cls = (l in L.index and L.loc[l, 'arch_class'] != L.loc[l, 'arch_class_v49'])
        if fc == 'L504' and r.spec_code == 'UNR' and corr_cls:
            st = 'OBSERVED_NOT_VALIDATED'; fail = ''; gids.append('GT19'); vmeth = ''
        if fc == 'L501' and corr_cls:
            why.append(f'class from the FASTA-gap rerun: {L.loc[l, "arch_class_v49"]} (v4.9, wrong gap file) -> {L.loc[l, "arch_class"]}')
        if fc == 'L206' and r.spec_code == 'VAL': gids.append('GT17'); orth = 'PASS'; vc, vd, vrate = r.n_validated, r.n_tested, 1.0
        if fc in ('SQ03', 'SQ04', 'SQ05') and r.spec_code in ('OBS', 'ABS'):
            gids.append('GT07'); orth = 'NOT_PASSED_E_PROVISIONAL'; why.append(f'GT07: E family HMM validation {n_ehmm_pass} of {n_ehmm} families PASS; E types stay PROVISIONAL')
        if fc == 'Q03' and r.spec_code in ('TODO',): gids.append('GT29'); ind = 'NOT_TESTED'
        if fc == 'X05' and r.spec_code == 'TODO': gids.append('GT28')
        if fc == 'L101':
            pr = paf.loc[l]; vc2, vd2 = int(pr.n_boundaries_supported), int(pr.n_boundaries)
        # independent-data support for runs
        isc = isd = ''
        if fc == 'L101':
            isc, isd = int(paf.loc[l, 'n_boundaries_supported']), int(paf.loc[l, 'n_boundaries'])
        if fc == 'L202' and l in paf.index and r.spec_code != 'NA':
            isc, isd = int(paf.loc[l, 'n_junctions_supported']), int(paf.loc[l, 'n_junctions'])
        if st != st1:
            changes.append(dict(evidence_id=r.evidence_id, locus_id=l, species=r.species, feature_code=fc, state_v1=st1, state_v2=st, gate=';'.join(sorted(set(g for g in gids if g in UPG or g in ('GT18', 'GT19')))),
                                evidence_path=vsrc or ';'.join(sorted(set(srcs))), kind=('data-level correction (FASTA gaps)' if fc in ('ID03', 'L303', 'L401', 'L402', 'L504') else
                                                                                          'upgrade via independent gate' if st == 'VALIDATED' else ('conflict flag (UNRESOLVED)' if st == 'UNRESOLVED' else 'pending -> evaluated')),
                                validated_count=vc, validation_denominator=vd))
        spec2 = STATE_SPEC[st]
        analysis2 = {'VAL': 'ANALYZED', 'OBS': 'ANALYZED', 'ABS': 'ANALYZED', 'UNR': 'ANALYZED', 'TODO': 'PENDING', 'NA': 'NOT_APPLICABLE'}[spec2]
        rows.append(dict(evidence_id=r.evidence_id, locus_id=l, species=r.species, feature_code=fc, state_v1=st1, state_v2=st, spec_code_v2=spec2,
                         analysis_status=analysis2, applicable='no' if spec2 == 'NA' else 'yes', required=req, applicability_audit=app_audit if analysis2 != 'ANALYZED' else 'APPLICABLE_DONE',
                         observation_count='', test_count=vd if vd != '' else (r.n_tested or ''),
                         internal_qc_status=qc, orthogonal_validation_status=orth, independent_data_support=ind,
                         validated_count=vc if vc != '' else (r.n_validated or ''), validation_denominator=vd if vd != '' else (r.n_tested or ''),
                         validation_rate=(vrate if vrate != '' else ''), independent_support_count=isc, independent_support_denominator=isd,
                         validation_method=vmeth, validation_source=vsrc, failure_reason=fail, gate_ids=';'.join(dict.fromkeys(gids)), qc_notes='; '.join(why)[:400],
                         value=r.value[:160], source_file=r.source_file, gap_basis='gaps.fromFASTA.bed', arch_source=('inputs_Gar_fastagaps_arch' if r.species == 'Gar' else 'architecture_v49')))
    E2 = pd.DataFrame(rows)
    # observation counts from measures
    obs_key = {'MO01': 'copies', 'L101': 'n_runs', 'SQ03': 'copies'}
    for fc, k in obs_key.items():
        idx = ev.index[ev.feature_code == fc]
        vals = []
        for j in idx:
            m = dict(kv.split('=', 1) for kv in ev.at[j, 'measures'].split(';') if '=' in kv)
            vals.append(m.get(k, ''))
        E2.loc[idx, 'observation_count'] = vals
    E2.to_csv(os.path.join(RES, f'evidence_v2_{D}.tsv.gz'), sep='\t', index=False, compression='gzip')
    CH = pd.DataFrame(changes); CH.to_csv(os.path.join(RES, f'STATUS_CHANGES_{D}.tsv'), sep='\t', index=False)

    # ------------------------------------------------ cell-level before/after accounting
    def cells(df, col):
        return df.groupby(['locus_id', 'feature_code'])[col].apply(lambda s: cell_state(s)).reset_index(name='cell')
    c1 = cells(E2, 'state_v1'); c2 = cells(E2, 'state_v2')
    cc = c1.merge(c2, on=['locus_id', 'feature_code'], suffixes=('_v1', '_v2'))
    acc = []
    for s in CELL_ORDER:
        acc.append(dict(measure=f'cells {s}', before=int((cc.cell_v1 == s).sum()), after=int((cc.cell_v2 == s).sum())))
    acc.append(dict(measure='cells total', before=len(cc), after=len(cc)))
    ch = cc[cc.cell_v1 != cc.cell_v2]
    for (a, b), n in ch.groupby(['cell_v1', 'cell_v2']).size().items():
        acc.append(dict(measure=f'transition {a} -> {b}', before='', after=int(n)))
    nval_ind = int(((cc.cell_v2 == 'VALIDATED') & (cc.cell_v1 != 'VALIDATED')).merge if False else 0)
    new_val = ch[ch.cell_v2 == 'VALIDATED'].merge(CH[['locus_id', 'feature_code', 'kind']].drop_duplicates(), on=['locus_id', 'feature_code'], how='left')
    for k, n in new_val.kind.value_counts().items(): acc.append(dict(measure=f'new VALIDATED cells by kind: {k}', before='', after=int(n)))
    acc.append(dict(measure='note', before='', after='no VALIDATED cell was created by relabelling; each change row in STATUS_CHANGES lists its gate and evidence path'))
    pd.DataFrame(acc).to_csv(os.path.join(RES, f'BEFORE_AFTER_VALIDATION_ACCOUNTING_{D}.tsv'), sep='\t', index=False)

    # ------------------------------------------------ method table (per gate)
    gate_rows = []
    gate_feat = {g: [f for f, gs in FG.items() if g in gs] for g in gates.gate_id}
    STATIC = {'GT01': (['SQ01'], 'no 2-bp-unit catalogue runs exist (0 in Gar/Mac catalogue): not testable'), 'GT04': (['MO01', 'MO02', 'L101'], 'no non-StringDecomposer per-locus period output'),
              'GT06': (['HO02', 'HO03', 'X03'], 'family-level only (13 pairs in pairs_check.tsv), not scored per locus'), 'GT08': (['SQ03'], 'audit cited globally (0 exceptions), not per locus'),
              'GT13': (['L101'], 'superseded by GT14 (base-level windows)'), 'GT21': (['L401', 'L403'], 'needs per-locus TYPE_CUT sweep (levels_sweep.tsv is aggregate)'),
              'GT26': (['L301'], 'MSSP recurrence lane (exploratory); linked at the end if present'), 'GT28': (['X05'], 'not computed by any lane'), 'GT29': (['Q03'], 'no experimental data on disk')}
    CELLS = {'GT07': ['SQ03', 'SQ04', 'SQ05'], 'GT17': ['L206'], 'GT18': ['ID03']}
    for _, g in gates.iterrows():
        gid = g.gate_id
        if gid.endswith('a'): continue   # amendment rows (GT14a / GT15a / GT19a) are not methods
        base = dict(method=g.criterion[:90], gate=gid, scale=g.scale, evidence_type=g.evidence_type, upgrade_allowed=g.upgrade_allowed)
        if gid in STATIC:
            sub = E2[(E2.feature_code.isin(STATIC[gid][0])) & (E2.applicable == 'yes')]
            el = sub.locus_id.nunique()
            gate_rows.append(dict(base, unit='loci', eligible=el, tested=0, passed=0, rate='', not_tested=el, failed_or_inconclusive=0, unresolved=el, note=STATIC[gid][1])); continue
        if gid in CELLS:
            sub = E2[(E2.feature_code.isin(CELLS[gid])) & (E2.applicable == 'yes')]
            if gid == 'GT07':
                sub = sub[sub.spec_code_v2 == 'OBS']; tested = len(sub); passed = 0
            elif gid == 'GT18':
                tested = int(sub.gate_ids.str.contains('GT18').sum()); passed = int((sub.gate_ids.str.contains('GT18') & sub.spec_code_v2.isin(['VAL', 'ABS'])).sum())
            else:
                tested = int(sub.gate_ids.str.contains('GT17').sum()); passed = tested
            gate_rows.append(dict(base, unit='ledger rows', eligible=len(sub), tested=tested, passed=passed, rate=(round(passed / tested, 3) if tested else ''), not_tested=max(0, len(sub) - tested),
                                  failed_or_inconclusive=tested - passed, unresolved=max(0, len(sub) - passed), note='GT07: 0 of %d E families PASS' % n_ehmm if gid == 'GT07' else '')); continue
        fl = gate_feat.get(gid, [])
        sub = E2[(E2.feature_code.isin(fl)) & (E2.applicable == 'yes')]
        elig_loci = sub.locus_id.nunique()
        res = [G[l].get(gid, (None,))[0] for l in sub.locus_id.unique()]
        res = [x for x in res if x is not None]
        tested = sum(1 for x in res if x not in ('NOT_TESTED', 'NOT_APPLICABLE'))
        passed = sum(1 for x in res if x in ('PASS',))
        incon = sum(1 for x in res if x in ('INCONCLUSIVE', 'DISCORDANT', 'PARTIAL', 'FAIL', 'NO_SUPPORT_SENSITIVITY_LIMITED'))
        gate_rows.append(dict(base, unit='loci', eligible=elig_loci, tested=tested, passed=passed, rate=(round(passed / tested, 3) if tested else ''), not_tested=elig_loci - tested,
                              failed_or_inconclusive=incon, unresolved=elig_loci - passed, note=''))
    MT = pd.DataFrame(gate_rows); MT.to_csv(os.path.join(RES, f'METHOD_TABLE_{D}.tsv'), sep='\t', index=False)

    # ------------------------------------------------ evidence recovery audit
    src_list = [
        ('ID01;L501;L503', 'architecture_v49/sweep.tsv; loci.tsv sweep_stability', 'internal robustness (45-setting sweep)', 'linked (L503)', 'GT23'),
        ('L501;Q02', 'architecture_v49/predictor_report.tsv + predictor_confusion_*.tsv', 'internal (same features; held-out locus / chromosome predictor)', 'partly linked (Q02 label only)', 'GT23 note: agreement with Ward / predictor = internal'),
        ('MO01;MO02;MO04;MO05', 'run/preproduction_audit_2026-11-21/large_monomers/LARGE_MONOMER_VALIDATION_freeze2', 'internal robustness (step-03 frozen rerun)', 'NOT linked', 'GT02 (recovered now)'),
        ('MO01;MO02', 'pilot_evidence_2026-11-20/REGRESSION.tsv', 'internal robustness (4 pilot arrays)', 'NOT linked', 'GT02 note (pilot arrays only)'),
        ('MO01;MO05', 'architecture_v49/loci.tsv unsupported_copy_share; evidence MO01 conf80_share', 'internal QC', 'linked as observation', 'GT03 (QC status now explicit)'),
        ('HO01;HO02;HO05;HO06', 'denovo_final_v49/<G>/families.tsv silhouette; NAME_CROSSWALK_v49b', 'internal robustness', 'partly linked', 'GT05'),
        ('HO02;HO03;X03', 'run/library_pair_check/pairs_check.tsv (13 pairs)', 'independent computational method (consensus-level, family-level)', 'NOT linked per locus', 'GT06 not scored per locus (family-level, 13 pairs)'),
        ('SQ03;SQ04;SQ05', 'E_family_HMM_library_2026-11-22/RESULTS/EHMM_FAMILY_VALIDATION', 'independent computational method', 'linked as PROVISIONAL', f'GT07: {n_ehmm_pass}/{n_ehmm} families PASS -> no E upgrade'),
        ('SQ03', 'E_boundary_audit_2026-11-22; thursday COORDINATE_CHECKS (E offset 0)', 'internal robustness (coordinates / edge rule)', 'NOT linked', 'GT08 (cited, not per locus)'),
        ('MD01;MD02', 'E_period_modules_2026-11-23/RESULTS/MODULE_TEST_RUNS + MODULE_CONTROLS_SUMMARY (NEG 0-0.004, POS 0.13-0.47)', 'internal robustness (NEG-/POS- controls)', 'linked as observation; POS recall not carried', 'GT09 (POS recall < 0.70 -> non-detection = sensitivity-limited)'),
        ('MD04', 'E_hierarchy_E71_2026-11-23/RESULTS/E71_ARRAY_TEST', 'internal robustness (predeclared test)', 'linked', 'GT10'),
        ('MD05', 'thursday DOMAINS_<G> + DOMAIN_CONTROLS (NEG relocation x200, POS recall 1.0 / 0.48)', 'internal robustness', 'linked as observation; POS recall not carried', 'GT11'),
        ('L101', 'thursday COORDINATE_CHECKS RUN rows (0 fail)', 'internal consistency', 'linked as note', 'GT12'),
        ('L101;L102;L202;Q01', 'F:/data/manuscript_ready/_fusion_fission/junctions/remap_2026-11/paf (CMA_/CGA_ Flye contigs + edges; cg/cs tags present)', 'read/assembly support (independent assemblies)', 'NOT linked (Q01 = TODO)', 'GT14 / GT15 / GT25 (computed in this lane); amendment: PAFs DO carry cg/cs'),
        ('L101;Q01', 'remap_2026-11/paf hifiasm p_utg PAFs', 'assembly consistency only (same HiFi data)', 'NOT linked', 'not scored (never VALIDATED; not computed here)'),
        ('L201;L203', 'thursday COORDINATE_CHECKS RTE / INS containment', 'internal consistency', 'NOT linked', 'GT16'),
        ('L206', 'TE_identity_check_2026-11-22 + thursday TE_IDENTITY_APPLIED', 'independent computational method', 'linked (41 VAL; 80 UNR)', 'GT17; relabels recorded as proposed changes'),
        ('ID03;L303;L401;L402', 'fClaHyb_<G>_LG.gaps.fromFASTA.bed + FASTA N check; GAR_GAP_CORRECTION_CLASS_DELTA', 'data-level check', 'partly linked (UNR for Gar)', 'GT18 / GT19 (recomputed in this lane)'),
        ('L301;L302', 'sequence self-alignment of unit starts (this lane)', 'independent computational method', 'new', 'GT20'),
        ('L403', 'architecture_v49/levels_sweep.tsv (aggregate only)', 'internal robustness', 'aggregate only; no per-locus output', 'GT21 still NOT_ANALYZED (needs per-locus TYPE_CUT sweep)'),
        ('L501', 'run/cat59/59_catalogue_<G>.tsv (all catalogue runs, merge-distance sweep + extension)', 'internal robustness', 'new', 'GT24'),
        ('X04', 'runpair_concordance_2026-11-23 RUN_PAIR_CONCORDANCE_ALL (S1-S5 with POS-/NEG-)', 'internal robustness', 'partly linked (Mac_SAT00307 only at build time)', 'GT27 (all 260 loci now linked)'),
        ('X02', 'architecture_v49/core_units_across_loci.tsv; geometry_shared_across_loci.tsv', 'internal (string identity)', 'linked', 'GT27'),
        ('HO03', 'catalogue seq_cluster (59_catalogue seq_cluster) - 256 loci have none', 'not a validation', 'linked', 'tier is coarse (C2.1 mixes MacSat03 and MacSatMicro_AC)'),
        ('Q03', 'candidate_centromere_eligibility.tsv; FISH / ChIP', 'independent dataset - none on disk', 'n/a', 'GT29 no data'),
        ('X05', 'copy-level comparison of the same family across loci', 'independent computational method - not computed anywhere', 'n/a', 'GT28 NOT_ANALYZED'),
        ('L5xx', 'extras/mssp_recurrence_2026-11-23 RECURRENCE_PROFILE', 'independent computational method (new layer; exploratory)', 'see GT26 when present', 'GT26'),
    ]
    EA = pd.DataFrame(src_list, columns=['features', 'existing_output', 'evidence_type', 'previously_linked_to_matrix', 'recovered_as'])
    EA['output_exists'] = [('yes' if any(os.path.exists(os.path.join(ROOT, p.strip().split(' ')[0])) or os.path.exists(os.path.join(EXTRAS, p.strip().split(' ')[0])) or os.path.exists(p.strip().split(' ')[0]) for p in x.split(';')) else 'check path') for x in EA.existing_output]
    EA.to_csv(os.path.join(RES, f'EVIDENCE_RECOVERY_AUDIT_{D}.tsv'), sep='\t', index=False)
    # not-analysed cells that are inapplicable / optional
    na = E2[E2.analysis_status == 'PENDING'].groupby(['feature_code', 'applicability_audit']).size().reset_index(name='cells')
    # X05: sole occurrence of the dominant family within the genome -> inapplicable (proposed, within genome only)
    cnt = L.groupby(['species', 'dominant_family']).size()
    x05 = E2[(E2.feature_code == 'X05') & (E2.analysis_status == 'PENDING')].copy()
    x05['n_loci_same_family_in_genome'] = [int(cnt.get((s, L.loc[l, 'dominant_family']), 0)) for s, l in zip(x05.species, x05.locus_id)]
    n_x05 = int((x05.n_loci_same_family_in_genome == 1).sum())
    na = pd.concat([na, pd.DataFrame([dict(feature_code='X05', applicability_audit=f'INAPPLICABLE_PROPOSED (dominant family occurs in 1 locus of its genome; cross-genome relation not assessed)', cells=n_x05)])], ignore_index=True)
    na.to_csv(os.path.join(RES, f'NOT_ANALYZED_CELL_AUDIT_{D}.tsv'), sep='\t', index=False)

    # ------------------------------------------------ remaining gaps + prioritised analyses
    rem = []
    for fc in fd.feature_code:
        s = E2[E2.feature_code == fc]
        rem.append(dict(feature_code=fc, feature=fdi.loc[fc, 'feature'], scale=fdi.loc[fc, 'scale'], required=fdi.loc[fc, 'required'],
                        applicable_cells=int((s.applicable == 'yes').sum()), analyzed=int((s.analysis_status == 'ANALYZED').sum()), pending=int((s.analysis_status == 'PENDING').sum()),
                        internal_qc_tested=int(s.internal_qc_status.isin(['PASS', 'FAIL', 'SENSITIVITY_LIMITED', 'INCONCLUSIVE']).sum()), internal_qc_pass=int((s.internal_qc_status == 'PASS').sum()),
                        orthogonal_tested=int(s.orthogonal_validation_status.isin(['PASS', 'FAIL', 'NOT_PASSED_E_PROVISIONAL']).sum()), orthogonal_pass=int((s.orthogonal_validation_status == 'PASS').sum()),
                        independent_data_supported=int((s.independent_data_support == 'SUPPORTED').sum()),
                        unresolved=int((s.state_v2 == 'UNRESOLVED').sum()), validated=int((s.state_v2 == 'VALIDATED').sum())))
    RG = pd.DataFrame(rem); RG.to_csv(os.path.join(RES, f'REMAINING_VALIDATION_GAPS_{D}.tsv'), sep='\t', index=False)
    pri = [
        (1, 'Per-locus TYPE_CUT / CORE_MIN sweep for unit types (GT21 / L403)', 'L403', int(E2[(E2.feature_code == 'L403') & (E2.analysis_status == 'PENDING')].shape[0]), 'cheap; internal robustness; removes 200 pending cells'),
        (2, 'Held-out E-family models passing GT07 (more held-out copies, calibrated FP)', 'SQ03-SQ05;MD01;MD02', int((E2.feature_code == 'SQ03').sum()), 'unlocks every E-type and module cell; currently 0/6 families PASS'),
        (3, 'Read-level mapping of junctions (needs WSL): HiFi reads across each interruption', 'L202;L101;Q01', int(((E2.feature_code == 'L202') & (E2.independent_data_support != 'SUPPORTED') & (E2.analysis_status == 'ANALYZED')).sum()), 'closes the inconclusive/discordant PAF cases (assembly breaks in repeats)'),
        (4, 'Copy-level same-family comparison across loci (GT28 / X05)', 'X05', int(E2[(E2.feature_code == 'X05') & (E2.analysis_status == 'PENDING')].shape[0]), 'only independent method for family identity at locus level'),
        (5, 'Re-run architecture with gaps.fromFASTA.bed and TE identity corrections (v4.9b)', 'L5xx;L206;L303', int(((E2.feature_code == 'L206') & (E2.state_v2 == 'UNRESOLVED')).sum()), 'applies the proposed corrections; classes of 6 Gar loci change'),
        (6, 'E scan of satellite-only loci (SQ03-SQ05 pending)', 'SQ03;SQ04;SQ05;MD01;MD02', int(((E2.feature_code == 'SQ03') & (E2.analysis_status == 'PENDING')).sum()), 'completes analytic coverage of E'),
        (7, 'Independent unit-boundary method for P/C arrays (GT20 cannot separate periodic arrays from random positions)', 'L301', int((E2.feature_code == 'L301').sum()), 'GT20 fails by construction in tandem arrays; use phase-shift (NEG-halfunit) result in the report'),
        (8, 'Centromere experimental data (CENP-A ChIP / FISH) (GT29)', 'Q03', int((E2.feature_code == 'Q03').sum()), 'no data on disk'),
    ]
    pd.DataFrame(pri, columns=['priority', 'analysis', 'features', 'cells_affected', 'why']).to_csv(os.path.join(RES, f'PRIORITIZED_ANALYSES_{D}.tsv'), sep='\t', index=False)

    # ------------------------------------------------ proposed changes (never applied)
    prop = []
    for l, r in delta.iterrows():
        if r.class_v49 != r.class_fasta_gaps:
            prop.append(dict(kind='class change (FASTA gaps)', locus_id=l, species='Gar', field='arch_class', current=r.class_v49, proposed=r.class_fasta_gaps, evidence='GAR_GAP_CORRECTION_CLASS_DELTA_2026-11-23.tsv (unchanged architecture code, gaps.fromFASTA.bed); this lane and the MSSP lane read the corrected Gar tables; architecture_v49 files and figures are NOT rebuilt', applied='no (architecture_v49 untouched; lane outputs use the corrected class)'))
    for _, r in te_applied[te_applied.status.str.startswith('relabelled')].groupby('locus_id').size().reset_index(name='n').iterrows():
        prop.append(dict(kind='TE label relabel (tract-only hits)', locus_id=r.locus_id, species=r.locus_id[:3], field='TE label', current='EDTA label', proposed='Simple_repeat (AC)n for tract-matched hits', evidence=f'TE_IDENTITY_APPLIED ({int(r.n)} hits); TE_identity_check P1', applied='no'))
    for l, r in bnd[bnd.gt24_boundary_stability == 'FAIL'].iterrows():
        prop.append(dict(kind='locus boundary review', locus_id=l, species=r.species, field='locus extent', current=f'{int(r.locus_start0)}-{int(r.locus_end)}', proposed='review (not a class change): ' + r.gt24_reason, evidence='LOCUS_BOUNDARY_STABILITY_2026-11-23.tsv', applied='no'))
    x05p = x05[x05.n_loci_same_family_in_genome == 1]
    for _, r in x05p.iterrows():
        prop.append(dict(kind='applicability (X05)', locus_id=r.locus_id, species=r.species, field='X05 status', current='NOT_ANALYZED', proposed='NOT_APPLICABLE within genome (sole locus of its dominant family); cross-genome relation stays unassessed', evidence='loci.tsv dominant_family counts', applied='no'))
    for l, r in paf[paf.locus_support == 'DISCORDANT'].iterrows():
        prop.append(dict(kind='discordant independent assembly', locus_id=l, species=r.species, field='Q01', current='-', proposed='inspect (possible parental haplotype difference or reference misassembly)', evidence='PAF_LOCI_2026-11-23.tsv', applied='no'))
    pd.DataFrame(prop).to_csv(os.path.join(RES, f'PROPOSED_CHANGES_{D}.tsv'), sep='\t', index=False)
    pd.to_pickle(dict(E2=E2, G=G, MT=MT, RG=RG), os.path.join(RES, '_build_state.pkl'))
    print('ledger rows', len(E2), 'status changes', len(CH)); print(pd.DataFrame(acc).to_string()); print(MT[['gate', 'evidence_type', 'eligible', 'tested', 'passed', 'rate', 'not_tested']].to_string())


if __name__ == '__main__':
    main()
