"""n04_n06_results.py (2026-12-18, lane WL139): contract rows (results_n04_n06.tsv, analysis_registry, null contracts) and one figure per test from
the finished tables of n04, n05 and n06bc. Nothing is tested here: every number is read from a stage table.
usage: python -B -P -X utf8 code/n_series/n04_n06_results.py --dir <folder with n04, n05, n06bc> --inventory <n00_inventory> --results <results_n04_n06.tsv> [--dpi 600] [--no-figures]"""
import argparse, collections, json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from n_series import contract as CT, n04_n06_contract as K, n04_order as N4, n05_junctions as N5, n06bc_origin_properties as N6
from n_series.common import git_commit, input_manifest, read_tsv, write_tsv

BLUE, ORANGE, AQUA, INK, MUTED, GRID = '#257de0', '#f47230', '#00a383', '#191919', '#666666', '#e4e4e4'
plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'DejaVu Sans'], 'font.size': 11, 'axes.edgecolor': MUTED, 'axes.labelcolor': INK, 'xtick.color': INK, 'ytick.color': INK, 'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42})
A4, MX = 'N04A_BLOCK_PERMUTATION', 'N04MAX_SEARCH_REPLAY'
NAMES = {'iid': 'independent copies', 'block_pool': 'few block types, random order', 'cross_fitted': 'first-order structure of the real chains', 'local_block_amplification_0.5': 'neighbouring block copied (not a null)'}


def cell_name(c):
    if c in NAMES: return NAMES[c]
    scope, mode, q = c.split('_'); return f"{'same entry again' if mode == 'persist' else 'preferred next entry'}, {q}, {'inside blocks' if scope == 'within' else 'across block ends'}"


def save(fig, d, name, dpi):
    for ext in ('png', 'pdf'): fig.savefig(f'{d}/{name}.{ext}', dpi=dpi, bbox_inches='tight', pad_inches=0.08, facecolor='white')
    plt.close(fig)


def panel_power(b, P):
    rows = [(m, n) for m in (2, 3, 4) for n in (3, 4, 6)]; loss = ['0', '0.1', '0.25']; M = np.full((len(rows), 3), np.nan)
    for r in P:
        if r['analysis_id'] == A4 and r['rate'] != '': m, _, n, _, _, l = r['cell'].replace(',', '').split(); M[rows.index((int(m), int(n))), loss.index(l)] = float(r['rate'])
    b.imshow(np.ma.masked_invalid(M), cmap='Blues', vmin=0, vmax=1.25, aspect='auto')
    for i in range(len(rows)):
        for j in range(3): b.text(j, i, 'no test' if np.isnan(M[i, j]) else f'{100 * M[i, j]:.0f} %', ha='center', va='center', color=MUTED if np.isnan(M[i, j]) else 'white' if M[i, j] > 0.75 else INK)
    b.set_xticks(range(3), ['none', '10 %', '25 %']); b.set_xlabel('blocks lost'); b.set_yticks(range(len(rows)), [f'{m} blocks × {n}' for m, n in rows]); b.set_title('Planted modules called, N04-A', fontsize=12); b.tick_params(length=0); [x.set_visible(False) for x in b.spines.values()]


def panel_support(b, S):
    """units that could carry the test, per design (shown when the gate failed before any power cell was computed)"""
    des = [('chain', '50', 'chains, 50 bp (primary)'), ('chain', '30', 'chains, 30 bp'), ('chain', '100', 'chains, 100 bp'), ('locus', '50', 'loci, 50 bp')]; v = {(r['unit_level'], r['gap_bp'], r['haplotype']): r for r in S}; top = max(int(r['eligible_units']) for r in S if r['haplotype'] != 'all')
    for i, (l, g, _) in enumerate(des):
        for off, h, col in ((-.19, 'Gar', BLUE), (.19, 'Mac', AQUA)): r = v[(l, g, h)]; n = int(r['eligible_units']); b.barh(i + off, n, height=.34, color=col); b.text(n + top * .015, i + off, f"{h}  {n:,} of {int(r['units']):,}", va='center', color=col)
    b.set_yticks(range(len(des)), [x[2] for x in des]); b.set_ylim(len(des) - .5, -.6); b.set_xlim(0, top * 1.65); b.set_xlabel('units with enough block orders for a test'); b.set_title('Support in the real data (no P value computed)', fontsize=12); b.grid(axis='x', color=GRID); b.set_axisbelow(True)


def fig_n04(d, dpi):
    C = read_tsv(f'{d}/N04_calibration.tsv'); cells = list(dict.fromkeys(r['cell'] for r in C)); fig, ax = plt.subplots(1, 2, figsize=(12.5, 5.6), gridspec_kw=dict(width_ratios=[1.25, 1], wspace=0.42)); a = ax[0]; top = max(float(r['ci95_high']) for r in C if r['rate'])
    for off, t, col, lab in ((-0.16, A4, BLUE, 'N04-A'), (0.16, MX, ORANGE, 'N04-max')):
        R = {r['cell']: r for r in C if r['analysis_id'] == t and r['rate'] != ''}
        for i, c in enumerate(cells):
            if c in R: r = R[c]; y = i + off; a.plot([100 * float(r['ci95_low']), 100 * float(r['ci95_high'])], [y, y], color=col, lw=2); a.plot(100 * float(r['rate']), y, 'o', color=col, ms=6)
        i = max(range(len(cells)), key=lambda i: float(R[cells[i]]['rate']) if cells[i] in R else -1); a.annotate(lab, (100 * float(R[cells[i]]['ci95_high']), i + off), xytext=(6, 0), textcoords='offset points', color=col, va='center', fontweight='bold')
    a.axvline(5, color=INK, lw=1, ls='--'); a.text(5, -0.95, '5 %', ha='center', color=INK); a.set_yticks(range(len(cells)), [cell_name(c) for c in cells]); a.set_ylim(len(cells) - 0.5, -0.6); a.set_xlim(0, 100 * top * 1.14); a.set_xlabel('synthetic chains called at P ≤ 0.05 (%)'); a.grid(axis='x', color=GRID); a.set_axisbelow(True)
    P = read_tsv(f'{d}/N04_power.tsv'); b = ax[1]
    if P: panel_power(b, P)
    else: panel_support(b, read_tsv(f'{d}/N04_eligibility_summary.tsv'))
    save(fig, d, 'FIG_N04_calibration', dpi)


def fig_n05(d, dpi):
    S = read_tsv(f'{d}/N05_junction_sets.tsv'); r = np.random.default_rng(1); fig, ax = plt.subplots(1, 2, figsize=(12, 4.6), gridspec_kw=dict(width_ratios=[1.1, 1], wspace=0.85)); a = ax[0]
    v = [s for s in S if s['host_motif'] == 'AC' and s['focal'] == '0']; a.plot([min(int(s['junctions']), 12) + r.uniform(-.22, .22) for s in v], [float(s['min_pairwise_identity']) for s in v], 'o', color=BLUE, ms=5, alpha=.55, mew=0); f = next(s for s in S if s['focal'] == '1')
    a.plot(5, float(f['min_pairwise_identity']), 'D', mfc='none', mec=ORANGE, mew=2.4, ms=15); a.annotate('Mac_SAT01511', (5, 100), xytext=(26, 16), textcoords='offset points', color=ORANGE, fontweight='bold', va='center', arrowprops=dict(arrowstyle='-', color=ORANGE)); a.set_xticks(range(2, 13), [str(x) for x in range(2, 12)] + ['≥12'])
    a.set_xlabel('junctions in the set'); a.set_ylabel('lowest pairwise identity (%)'); a.set_title(f'{len(v)} natural junction sets in (AC)n', fontsize=12, pad=22); a.grid(axis='y', color=GRID); a.set_axisbelow(True); a.set_ylim(top=101.5)
    L = read_tsv(f'{d}/N05_caliper_counts.tsv'); b = ax[1]; y = range(len(L)); b.barh(y, [int(x['matched_sets']) for x in L], color=[ORANGE if x['used_for_the_gate'] == 'yes' else '#b9bec6' for x in L], height=.62)
    for i, x in enumerate(L): b.text(int(x['matched_sets']) + 1.2, i, x['matched_sets'], va='center', zorder=5, bbox=dict(fc='white', ec='none', pad=1))
    b.axvline(K.N05_MIN_SETS, color=INK, ls='--', lw=1); b.text(K.N05_MIN_SETS, -0.75, 'needed', ha='center'); b.set_yticks(y, ['committed rule'] + [x['calipers'].replace(', flank state free', ',\nflank state free').replace('length, GC and complexity', 'length, GC, complexity').replace('>=', '≥').replace('flank state', 'flanking entries') for x in L[1:]]); b.invert_yaxis(); b.set_xlabel('matched natural sets'); save(fig, d, 'FIG_N05_junction_sets', dpi)


def fig_n06(d, dpi):
    E = [r for r in read_tsv(f'{d}/N06b_emergence.tsv') if r['loci_observed'] and int(r['loci_observed']) >= 3]; fig, ax = plt.subplots(1, 2, figsize=(12.5, 4.9), gridspec_kw=dict(width_ratios=[1, 1.05], wspace=0.5)); a = ax[0]
    for cl, col in ((N6.CLASSES[1], BLUE), (N6.CLASSES[2], '#9aa1ab'), (N6.CLASSES[3], ORANGE)):
        v = [r for r in E if r['model_class'] == cl]; x = [max(float(r['expected_max']), 1e-12) for r in v]; y = [int(r['loci_observed']) for r in v]; a.plot(x, y, 'o', color=col, ms=5.5, alpha=.75, mew=0)
    n = collections.Counter(r['model_class'] for r in E); lim = (1e-12, 3e6); a.plot(lim, lim, color=MUTED, lw=1, ls='--'); a.set_xscale('log'); a.set_yscale('log'); a.set_xlim(*lim); a.set_ylim(2.6, 400); a.set_xlabel('loci expected from point changes,\nmost favourable rate'); a.set_ylabel('loci with the reading'); a.grid(color=GRID); a.set_axisbelow(True)
    a.text(.02, 1.10, f'not reached at any rate ({n[N6.CLASSES[3]]})', color=ORANGE, transform=a.transAxes, fontweight='bold'); a.text(.02, 1.03, f'reached only above a rate of 0.1 ({n[N6.CLASSES[2]]})', color='#7b828c', transform=a.transAxes, fontweight='bold'); a.text(.98, 1.10, f'reached ({n[N6.CLASSES[1]]})', color=BLUE, transform=a.transAxes, ha='right', fontweight='bold')
    R = read_tsv(f'{d}/N06c_properties.tsv'); b = ax[1]; lab = dict(gc='G + C', dyad='dyad symmetry', complexity='complexity', host_register='in host register'); yt = []
    for i, p in enumerate(K.N06C_PROPS):
        for off, h, col in ((-.15, 'Gar', BLUE), (.15, 'Mac', AQUA)):
            r = next(r for r in R if r['property'] == p and r['haplotype'] == h); y = i + off
            if r['P']: b.plot([float(r['ci95_low']), float(r['ci95_high'])], [y, y], color=col, lw=2.2); b.plot(float(r['effect']), y, 'o', color=col, ms=7); b.text(1.02, y, f"{h}  q = {float(r['q']):.2g}", transform=b.get_yaxis_transform(), va='center', color=col, fontsize=10)
            else: b.text(1.02, y, f'{h}  no test', transform=b.get_yaxis_transform(), va='center', color=MUTED, fontsize=10)
        yt.append(lab[p])
    b.axvline(0, color=INK, lw=1); b.set_yticks(range(len(yt)), yt); b.set_ylim(len(yt) - .5, -.5); b.set_xlabel('partial rank correlation with copy number\n(95 % interval)'); b.grid(axis='x', color=GRID); b.set_axisbelow(True); save(fig, d, 'FIG_N06_origins_properties', dpi)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); ap.add_argument('--dir', required=True); ap.add_argument('--inventory', required=True); ap.add_argument('--results', required=True); ap.add_argument('--dpi', type=int, default=600); ap.add_argument('--no-figures', action='store_true')
    ap.add_argument('--second', default='n06bc_length_constrained_v2.1', help='folder under --dir with n06bc on another annotation; used when it is there')
    a = ap.parse_args(argv); d = a.dir.replace('\\', '/').rstrip('/'); _, mh = input_manifest([f'{a.inventory}/{f}' for f in ('E_copies.tsv.gz', 'E_chains.tsv', 'E_entries.tsv', 'eligible_opportunities_by_block.tsv.gz')]); RR = []; REG = []; NUL = {}
    if not a.no_figures: fig_n04(f'{d}/n04', a.dpi); fig_n05(f'{d}/n05', a.dpi); [fig_n06(f'{d}/{x}', a.dpi) for x in ('n06bc', a.second) if os.path.exists(f'{d}/{x}/N06c_properties.tsv')]
    gate = json.load(open(f'{d}/n04/N04_GATE.json', encoding='utf-8')); lab = gate['annotation']; gate = gate['gate']; cal = read_tsv(f'{d}/n04/N04_calibration.tsv'); pw = read_tsv(f'{d}/n04/N04_power.tsv'); commit = git_commit(); seed = f'md5 of {K.SEED}|analysis|unit'
    LIM = {A4: K.C[A4]['cannot_show'] + '; one haplotype per species', MX: 'as N04-A; one family per haplotype', 'N05': 'one focal set chosen because its junctions are identical; the 47-bp junction and its longer shared interval are one observation; no statement on copying of whole modules',
           'N06B_OPPORTUNITY': 'assumptions: ' + '; '.join(K.C['N06B_OPPORTUNITY']['assumptions']), 'N06C_PROPERTIES': K.C['N06C_PROPERTIES']['cannot_show'] + '; copy number and reference length both depend on the nested merge (contract addendum 1)'}
    VER = {A4: N4.VERSION, MX: N4.VERSION, 'N05': N5.VERSION, 'N06B_OPPORTUNITY': N6.VERSION, 'N06C_PROPERTIES': N6.VERSION}
    def base(aid, qid, ann=None, **k): return dict(dict(analysis_id=aid, question_id=qid, method_version=VER[aid], commit=commit, input_manifest_hash=mh, conditioning=f'annotation: {ann or lab}', limitations=LIM[aid], status='COMPUTED', checker_status='NOT_CHECKED'), **k)
    def res(aid, qid, rid, **k): RR.append(CT.row(**base(aid, qid, result_id=f'{aid}|{rid}', **k)))
    def nul(aid, t, ty, unit, B): c = K.C[aid]; NUL.update(CT.null_contract(aid, aid, c['H0'], c['score'], ty, c.get('destroys', []), c.get('preserves', []), unit, n_replicates=B, min_p=1 / (B + 1) if B else None, tail=t, status='proposed', note=f"{c['question']} Contract {K.VERSION}"))
    nul(A4, 'upper', 'block_permutation', 'block of copies (gap <= 50 bp)', K.B); nul(MX, 'upper', 'block_permutation_with_search_replay', 'block of copies (gap <= 50 bp)', K.B); nul('N05A_MATCHED_BOUNDARIES', 'upper', 'matched_natural_controls', 'junction set', None); nul('N06C_PROPERTIES', 'two-sided', 'stratified_permutation', 'entry', K.N06C_B)
    for t in (A4, MX):
        g = gate[t]; w = max((r for r in cal if r['analysis_id'] == t and r['kind'] == 'null' and r['rate']), key=lambda r: float(r['rate'])); cf = next(r for r in cal if r['analysis_id'] == t and r['cell'] == 'cross_fitted'); txt = f"gate {g['state']}; highest null false-call rate {w['rate']} ({w['cell']}); fitted first-order chains {cf['rate']}"
        for r in cal + pw:
            if r['analysis_id'] == t: res(t, 'N04', f"calibration|{r['kind']}|{r['cell']}", estimand_id=f"{'false-call rate' if r['kind'] == 'null' else 'call rate'} at P <= {K.ALPHA}", null_id=t, null_version='1', object_id=r['cell'], grain='synthetic chain', eligibility='ELIGIBLE' if int(r['chains_eligible']) else 'NO_UNIT', denominator_id='eligible synthetic chains', denominator_value=r['chains_eligible'], observed=r['calls'], expected=K.ALPHA if r['kind'] == 'null' else None, effect=r['rate'], uncertainty=f"{r['ci95_low']}-{r['ci95_high']} (95 % exact)", exact_support_or_B=K.SIM_B, seed=seed, selection_replay='yes', power_calibration=r.get('power_label') or None, evidence_path=f'{d}/n04/' + ('N04_power.tsv' if r['kind'] == 'power' else 'N04_calibration.tsv'))
        for r in read_tsv(f'{d}/n04/N04_eligibility_summary.tsv'):
            el = g['state'] == 'ELIGIBLE'; tested = el; sig = r['units_q_0_05'] if t == A4 else r['units_family_wise_0_05']; k = f"{r['unit_level']}, gap {r['gap_bp']} bp, {r['haplotype']}"
            b4 = dict(null_id=t, null_version='1', object_id=k, grain=r['unit_level'], seed=seed, power_calibration=txt, test_family=K.C[t]['family'], selection_replay='yes: collapse and alignment' if t == A4 else 'yes: boundaries, filters, scale, score', evidence_path=f'{d}/n04/N04_units.tsv.gz')
            if t == A4: res(t, 'N04', f'eligible|{k}', estimand_id='units with enough distinct block orders and an attainable P <= 0.05', eligibility='ELIGIBLE' if int(r['eligible_units']) else 'NO_UNIT', eligibility_reason=r['not_eligible'], denominator_id=f"{r['unit_level']} units", denominator_value=r['units'], observed=r['eligible_units'], effect=f"{r['eligible_loci']} loci; median coverage {r['coverage_median']}; role {r['role']}", exact_support_or_B=f"smallest attainable P {r['smallest_attainable_P']}", **b4)
            res(t, 'N04', f'calls|{k}', estimand_id='units called', eligibility='ELIGIBLE' if tested else 'NOT_ELIGIBLE', eligibility_reason=f"role {r['role']}" if tested else 'calibration failed in: ' + ', '.join(g['failing_null_cells']) + '. No P value computed', denominator_id='eligible units', denominator_value=r['eligible_units'], observed=sig if tested else None, p=r['smallest_family_wise_P'] if tested and t == MX else None, exact_support_or_B=K.B if tested else None, score=K.C[t]['score'] if r['role'] == 'primary' else None, tail='upper', tie_policy='ties count against the call', exchangeability_unit='block', **dict(b4, test_family=f"{b4['test_family']}; {K.C[t]['multiplicity']}"))
        REG.append(CT.row(**base(t, 'N04', estimand_id=K.C[t]['question'], null_id=t, null_version='1', object_id='all chains', grain='chain', eligibility=g['state'], eligibility_reason=txt, denominator_id='chains', denominator_value=next(r['units'] for r in read_tsv(f'{d}/n04/N04_eligibility_summary.tsv') if r['role'] == 'primary' and r['haplotype'] == 'all'), score=K.C[t]['score'], tail='upper', test_family=K.C[t]['family'], evidence_path=f'{d}/n04')))
    s5 = json.load(open(f'{d}/n05/N05_SUMMARY.json', encoding='utf-8')); F = s5['focal']
    for r in read_tsv(f'{d}/n05/N05_caliper_counts.tsv'): res('N05', 'N05', f"matched|{r['calipers']}", estimand_id='natural junction sets that match the focal set', null_id='N05A_MATCHED_BOUNDARIES', null_version='1', object_id=F['set_id'], grain='junction set', eligibility='ELIGIBLE' if s5['P'] != '' else 'NOT_ELIGIBLE', eligibility_reason=f"used for the gate: {r['used_for_the_gate']}; {K.N05_MIN_SETS} needed", denominator_id='natural sets', denominator_value=s5['natural_sets'], observed=r['matched_sets'], expected=K.N05_MIN_SETS, evidence_path=f'{d}/n05/N05_caliper_counts.tsv')
    res('N05', 'N05', 'focal|minimum pairwise identity', estimand_id='lowest pairwise identity of the five junctions (%)', null_id='N05A_MATCHED_BOUNDARIES', null_version='1', object_id=F['set_id'], grain='junction set', eligibility='ELIGIBLE' if s5['P'] != '' else 'NOT_ELIGIBLE', eligibility_reason=s5['state'], denominator_id='junctions', denominator_value=F['junctions'], observed=F['min_pairwise_identity'], effect=f"identical interval {F['identical_interval_bp']} bp = {F['identical_left_bp']} + 47 + {F['identical_right_bp']}", p=s5['P'] or None, power_calibration='rank test: no call possible below 19 sets; ties at 100 % identity remove the power', evidence_path=f'{d}/n05/N05_junction_sets.tsv')
    for r in read_tsv(f'{d}/n05/N05_description.tsv'): res('N05', 'N05', f"description|{r['pool']}", estimand_id='natural sets whose junctions are all identical', object_id=r['pool'], grain='junction set', eligibility='ELIGIBLE', eligibility_reason='description, not a control of the focal set', denominator_id='natural sets', denominator_value=r['sets'], observed=r['fully_identical'], effect=f"median lowest identity {r['median_min_identity']} %", evidence_path=f'{d}/n05/N05_description.tsv')
    REG.append(CT.row(**base('N05', 'N05', estimand_id=K.C['N05A_MATCHED_BOUNDARIES']['question'], null_id='N05A_MATCHED_BOUNDARIES', null_version='1', object_id=F['set_id'], grain='junction set', eligibility='ELIGIBLE' if s5['P'] != '' else 'NOT_ELIGIBLE', eligibility_reason=s5['state'], denominator_id='natural sets', denominator_value=s5['natural_sets'], evidence_path=f'{d}/n05')))
    for sub, tag in (('n06bc', ''), (a.second, 'LEN2|')):
        if not os.path.exists(f'{d}/{sub}/N06c_properties.tsv'): continue
        g6 = json.load(open(f'{d}/{sub}/N06C_GATE.json', encoding='utf-8')); ann = g6['annotation'] + (f"; token table md5 {g6['copy_groups_md5']}" if g6['copy_groups_md5'] else '')
        EM = [r for r in read_tsv(f'{d}/{sub}/N06b_emergence.tsv') if r['loci_observed']]; cb = read_tsv(f'{d}/{sub}/N06b_calibration.tsv'); ct = f"origin-only simulation: {sum(int(r['called_not_reached']) for r in cb)} of {sum(int(r['sequences_with_3_origins']) for r in cb)} sequences called not reached"
        for h in ('Gar', 'Mac', 'all'):
            v = [r for r in EM if h in ('all', r['haplotype'])]; w = [r for r in v if int(r['loci_observed']) >= 3]; c = collections.Counter(r['model_class'] for r in w); kw = dict(null_id='opportunity model (no fitted rate)', object_id=f'{h} entries', grain='entry (most common reading)', eligibility='ELIGIBLE', eligibility_reason='>= 3 copies', power_calibration=ct, test_family='none (descriptive model, no P value)', evidence_path=f'{d}/{sub}/N06b_emergence.tsv')
            res('N06B_OPPORTUNITY', 'N06b', f'{tag}{h}|reading at one locus', estimand_id='entries whose most common reading is at one locus', denominator_id='entries', denominator_value=len(v), observed=sum(r['loci_observed'] == '1' for r in v), ann=ann, **kw)
            for x in N6.CLASSES: res('N06B_OPPORTUNITY', 'N06b', f'{tag}{h}|>= 3 loci|{x}', estimand_id=f'readings at >= 3 loci: {x}', denominator_id='entries with the reading at >= 3 loci', denominator_value=len(w), observed=c[x], effect=round(c[x] / len(w), 4) if w else None, ann=ann, **kw)
            res('N06B_OPPORTUNITY', 'N06b', f'{tag}{h}|>= 3 loci|fewer chromosomes', estimand_id='readings on fewer chromosomes than their loci would give by host opportunity (more than 0.5 below)', denominator_id='entries with the reading at >= 3 loci', denominator_value=len(w), observed=sum(float(r['chromosomes_observed']) < float(r['chromosomes_expected_by_opportunity']) - .5 for r in w), ann=ann, **kw)
        REG.append(CT.row(**base('N06B_OPPORTUNITY', 'N06b', estimand_id=K.C['N06B_OPPORTUNITY']['question'], object_id='all entries', grain='entry', eligibility='ELIGIBLE', eligibility_reason='>= 3 copies', denominator_id='entries', denominator_value=len(EM), score=K.C['N06B_OPPORTUNITY']['score'], test_family='none (descriptive model, no P value)', ann=ann, evidence_path=f'{d}/{sub}/N06b_emergence.tsv')))
        c6 = read_tsv(f'{d}/{sub}/N06c_calibration.tsv')
        for r in c6: res('N06C_PROPERTIES', 'N06c', f"{tag}calibration|{r['haplotype']}|{r['property']}|{r['cell']}", estimand_id=f"{'false-call rate' if r['kind'] == 'null' else 'power'} at P <= {K.ALPHA}", null_id='N06C_PROPERTIES', null_version='1', object_id=r['cell'], grain='synthetic abundance set', eligibility='ELIGIBLE', denominator_id='simulations', denominator_value=r['simulations'], observed=r['calls'], expected=K.ALPHA if r['kind'] == 'null' else None, effect=r['rate'], exact_support_or_B=K.SIM_B, seed=seed, power_calibration=r['power_label'] or None, ann=ann, evidence_path=f'{d}/{sub}/N06c_calibration.tsv')
        P6 = read_tsv(f'{d}/{sub}/N06c_properties.tsv')
        for r in P6: res('N06C_PROPERTIES', 'N06c', f"{tag}{r['haplotype']}|{r['property']}", estimand_id=f"partial rank correlation of {r['property']} with copies", null_id='N06C_PROPERTIES', null_version='1', object_id=f"{r['haplotype']} entries", grain='entry', eligibility=r['state'], eligibility_reason=f"{r['entries_small_strata']} entries in strata below {K.N06C_MIN_STRATUM}, {r['entries_no_variation']} in strata without variation", denominator_id='entries tested', denominator_value=r['entries_tested'], preserved_features='; '.join(K.C['N06C_PROPERTIES']['preserves']), destroyed_features='; '.join(K.C['N06C_PROPERTIES']['destroys']), exchangeability_unit='entry inside haplotype x motif x length bin', score='partial rank correlation', tail='two-sided', observed=r['effect'] or None, expected=0, effect=f"{r['reading']}; loci {r['effect_loci_sensitivity']}; length-constrained copies {r['effect_length_ok_sensitivity']}", uncertainty=f"{r['ci95_low']} to {r['ci95_high']} (bootstrap 95 %)", exact_support_or_B=K.N06C_B, seed=seed, tie_policy='mid-ranks; ties count against the call', p=r['P'] or None, q=r['q'] or None, test_family='N06c: 4 properties x 2 haplotypes, BH', selection_replay='none needed: properties declared before', power_calibration=f"power {r['power_at_effect']} at {r['effect_for_power']}: {r['power_label']}", ann=ann, evidence_path=f'{d}/{sub}/N06c_properties.tsv')
        for r in read_tsv(f'{d}/{sub}/N06c_length_confounded.tsv'): res('N06C_PROPERTIES', 'N06c', f"{tag}{r['haplotype']}|length {r['length_class']}", estimand_id='median copies of the length class', object_id=f"{r['haplotype']} entries of {r['length_class']} bp", grain='entry', eligibility='NOT_ELIGIBLE', eligibility_reason='CONFOUNDED: the detection threshold and the clustering radius depend on length', denominator_id='entries above chance', denominator_value=r['entries'], observed=r['median_copies'], effect=f"{r['copies_length_ok']} of {r['copies']} copies within a length ratio of 0.8", ann=ann, evidence_path=f'{d}/{sub}/N06c_length_confounded.tsv')
        REG.append(CT.row(**base('N06C_PROPERTIES', 'N06c', estimand_id=K.C['N06C_PROPERTIES']['question'], null_id='N06C_PROPERTIES', null_version='1', object_id='entries above chance', grain='entry', eligibility='ELIGIBLE' if any(r['P'] for r in P6) else 'NOT_ELIGIBLE', denominator_id='entries above chance', denominator_value=sum(int(h) for h in {r['haplotype']: r['entries_above_chance'] for r in P6 if r['property'] == 'gc'}.values()), score=K.C['N06C_PROPERTIES']['score'], tail='two-sided', test_family='4 properties x 2 haplotypes, BH', ann=ann, evidence_path=f'{d}/{sub}')))
    write_tsv(a.results, RR, CT.RFIELDS); write_tsv(f'{d}/analysis_registry_n04_n06.tsv', REG, CT.FIELDS)
    with open(f'{d}/null_contracts_n04_n06.json', 'w', encoding='utf-8', newline='\n') as fh: json.dump(NUL, fh, indent=1, sort_keys=True)
    ids = {r['result_id'] for r in RR}; back = len(read_tsv(a.results)); print('rows', len(RR), 'unique', len(ids), 'reopened', back, 'registry', len(REG)); return int(len(ids) != len(RR) or back != len(RR))


if __name__ == '__main__':
    sys.exit(main())
