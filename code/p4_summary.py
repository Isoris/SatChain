"""p4_summary.py (2026-11-17, pattern 4): DETECTOR TABLES, threshold sweeps, key numbers and the summary figure, from the tables of
p4_align_events.py, p4_lengths_stream.py and p4_relate_definitions.py (both genomes). No sequence work here.
Detector tables (common columns first: detector, genome, locus, chrom, start0, end, item, count, frequency, confidence, evidence):
  detector_indel_event.tsv                    called indel events per family (count = carrier copies of the sample, frequency = share of
                                              sampled copies; chrom / start0 / end = span of the carrier copies in the array with most carriers)
  detector_tandem_segment_inside_monomer.tsv  the called events that are a tandem segment or a multiple of a sub-unit
  detector_length_class.tsv                   length classes of ALL confident copies per family (count = copies, frequency = share)
  detector_length_variant_group.tsv           pairs of sibling groups (subfamily / letter / variant) separated by a fixed length event
  detector_indel_driven_position.tsv          linked positions of the definitions that are made by an indel
Sweeps: sweep_event_carriers.tsv, sweep_event_type_thresholds.tsv, sweep_window_W.tsv (+ length_sweep.tsv per genome).
summary_numbers.tsv (every number of the figure), P4_summary.png (450 dpi) / .pdf
usage: p4_summary.py <tag>"""
import sys, os, collections
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p4_common as C
from satutils import plot as SP
TAG = sys.argv[1]; O = f'{C.OUT}/{TAG}'; GS = ('Gar', 'Mac'); NUM = []
def num(g, k, v, note=''): NUM.append(dict(genome=g, quantity=k, value=v, note=note))
T = {g: {t: C.rd(f'{O}/{g}/{t}.tsv') for t in ('events', 'copies', 'families_events', 'null_features', 'length_families', 'length_sweep', 'diagnostic_positions_classified', 'position_event_distance', 'subfamily_recluster', 'variant_recluster', 'group_pairs')} for g in GS}
TYPES = ('tandem_segment', 'subunit_multiple', 'direct_repeat', 'slippage', 'other')
big = lambda e: int(e['length_bp']) >= max(3, 0.02 * int(e['unit_bp']))
# ---------------- detectors
DE = []; DT = []; DL = []; DG = []; DP = []
for g in GS:
    span = collections.defaultdict(lambda: collections.defaultdict(list))
    for c in T[g]['copies']:
        if c['called_events'] != '-':
            for e in c['called_events'].split(';'): span[(c['family'], e)][(c['array_id'], c['chrom'])].append((int(c['start0']), int(c['start0']) + int(c['copy_length_bp'])))
    for e in T[g]['events']:
        if e['called'] != '1': continue
        sp = span.get((e['family'], e['event']), {}); top = max(sp.items(), key=lambda kv: len(kv[1])) if sp else None
        nc = int(e['carriers']); strong = float(e['linked_r2']) >= 0.5 or (float(e['array_pairs_obs']) >= 2 * float(e['array_pairs_exp']) and int(e['arrays_sampled']) > 1)
        row = C.detector_row('indel_event', g, e['family'], e['event'], nc, e['carrier_share'], 'clear' if (nc >= 10 and strong) else 'weak',
                             dict(type=e['type'], length_bp=e['length_bp'], microhomology_bp=e['microhomology_bp'], tandem_identity=e['tandem_identity'], motif=e['motif'] or 'none', subunit=e['subunit'] or 'none', junction=e['at_unit_junction'],
                                  carrier_arrays=e['carrier_arrays'], linked_r2=e['linked_r2'], array_pairs_obs=e['array_pairs_obs'], array_pairs_exp=e['array_pairs_exp'], top_array=top[0][0] if top else 'NA', carriers_in_top_array=len(top[1]) if top else 0),
                             chrom=top[0][1] if top else 'NA', start0=min(s for s, _ in top[1]) if top else 'NA', end=max(t for _, t in top[1]) if top else 'NA',
                             kind=e['kind'], position=e['after_position'] or e['deleted_from'], length_bp=e['length_bp'], length_percent_of_unit=e['length_percent_of_unit'], unit_bp=e['unit_bp'], type=e['type'], length_event=int(big(e)),
                             copies_sampled=e['copies_sampled'], carrier_subfamilies=e['carrier_subfamilies'], carrier_letters=e['carrier_letters'], state_of_majority=e['state_of_majority'], sequence=e['sequence'])
        DE.append(row)
        if e['type'] in ('tandem_segment', 'subunit_multiple'): DT.append(dict(row, detector='tandem_segment_inside_monomer', confidence='clear' if (float(e['tandem_identity']) >= 0.9 and nc >= 10) else 'weak'))
    for r in T[g]['length_families']:
        md = r['class_modes'].split(';'); sh = r['class_shares'].split(';')
        for j, (m, s) in enumerate(zip(md, sh)):
            DL.append(C.detector_row('length_class', g, r['family'], f'{m} bp', int(round(float(s) * int(r['copies']))), s, 'clear' if (len(md) >= 2 and float(s) >= 0.10) else 'weak',
                                     dict(classes=len(md), difference_to_main_bp=int(m) - int(md[0]), adjacency_ratio_lag1=r['adjacency_ratio_lag1'], adjacency_ratio_lag2=r['adjacency_ratio_lag2'], purity_by_letter=r['purity_by_letter'], purity_by_array=r['purity_by_array'], simple_ratio=r['simple_ratio_to_main']),
                                     mode_bp=m, class_rank=j + 1, n_classes=len(md), copies_family=r['copies'], arrays=r['arrays'], in_gallery=r['in_gallery'], arrays_with_two_classes=r['arrays_with_two_classes'], arrays_20plus=r['arrays_20plus']))
    for r in T[g]['group_pairs']:
        if r['length_variant_pair'] != '1': continue
        DG.append(C.detector_row('length_variant_group', g, r['family'], f"{r['group_2']} vs {r['group_1']}", r['copies_2'], round(int(r['copies_2']) / (int(r['copies_1']) + int(r['copies_2'])), 4), 'clear' if abs(int(r['median_length_difference'])) >= max(3, 0.02 * int(r['unit_bp'])) else 'weak',
                                 dict(level=r['level'], category=r['category'], fixed_length_events=r['fixed_length_events'], net_length_bp=r['net_length_of_fixed_events_bp'], median_lengths=f"{r['median_length_1']}/{r['median_length_2']}", substitution_differences=r['substitution_differences']),
                                 **{k: r[k] for k in ('level', 'parent', 'group_1', 'group_2', 'copies_1', 'copies_2', 'median_length_1', 'median_length_2', 'fixed_length_events', 'substitution_differences', 'category')}))
    for r in T[g]['diagnostic_positions_classified']:
        if r['indel_driven'] != '1': continue
        DP.append(C.detector_row('indel_driven_position', g, r['group'], f"position {r['position']}", 1, 'NA', 'clear' if r['class'] in ('inside_deletion', 'shift_only') else 'weak',
                                 dict(**{'class': r['class']}, event=r['event'] or 'none', r2=r['r2_with_event'], distance_bp=r['distance_bp'] if r['distance_bp'] != '' else 'NA'), level=r['level'], family=r['family'], position=r['position'], position_class=r['class'], event=r['event']))
for name, rows in (('indel_event', DE), ('tandem_segment_inside_monomer', DT), ('length_class', DL), ('length_variant_group', DG), ('indel_driven_position', DP)):
    C.wr(f'{C.OUT}/detector_{name}.tsv', rows); print('detector', name, len(rows))
# ---------------- sweeps
SW1 = []; SW2 = []; SW3 = []
for g in GS:
    ev = T[g]['events']
    for t in (2, 3, 5, 8, 10, 20, 50):
        s = [e for e in ev if int(e['carriers']) >= t]
        if not s: continue
        multi = [e for e in s if int(e['arrays_sampled']) > 1]
        SW1.append(dict(genome=g, min_carriers=t, events=len(s), linked_share=round(np.mean([float(e['linked_r2']) >= 0.5 for e in s]), 4), linked_share_null=round(np.mean([float(e['linked_r2_null']) >= 0.5 for e in s]), 4),
                        array_pairs_obs_over_exp=round(sum(float(e['array_pairs_obs']) for e in multi) / max(1e-9, sum(float(e['array_pairs_exp']) for e in multi)), 3),
                        neighbour_obs=sum(int(e['neighbour_obs']) for e in s), neighbour_exp=round(sum(float(e['neighbour_exp']) for e in s), 1), neighbour_obs_over_exp=round(sum(int(e['neighbour_obs']) for e in s) / max(1e-9, sum(float(e['neighbour_exp']) for e in s)), 3),
                        touching_obs=sum(int(e['touching_obs']) for e in s), touching_exp=round(sum(float(e['touching_exp']) for e in s), 1), touching_obs_over_exp=round(sum(int(e['touching_obs']) for e in s) / max(1e-9, sum(float(e['touching_exp']) for e in s)), 3)))
    ca = [e for e in ev if e['called'] == '1']; nu = T[g]['null_features']
    for thr in (0.6, 0.7, 0.8, 0.9, 1.0):
        a = [e for e in ca if int(e['length_bp']) >= C.TDMIN]; b = [e for e in nu if int(e['length_bp']) >= C.TDMIN]
        SW2.append(dict(genome=g, feature='tandem_identity', threshold=thr, events_tested=len(a), events_passing=sum(float(e['tandem_identity']) >= thr for e in a), share_passing=round(np.mean([float(e['tandem_identity']) >= thr for e in a]), 4),
                        null_share_passing=round(np.mean([float(e['tandem_identity']) >= thr for e in b]), 4)))
    for thr in (1, 2, 3, 4, 5, 6, 8):
        a = [e for e in ca if int(e['length_bp']) > thr]; b = [e for e in nu if int(e['length_bp']) > thr]
        SW2.append(dict(genome=g, feature='microhomology_bp', threshold=thr, events_tested=len(a), events_passing=sum(int(e['microhomology_bp']) >= thr for e in a), share_passing=round(np.mean([int(e['microhomology_bp']) >= thr for e in a]), 4),
                        null_share_passing=round(np.mean([int(e['microhomology_bp']) >= thr for e in b]), 4)))
    dp = T[g]['diagnostic_positions_classified']
    for lev in ('family (subfamily positions)', 'letter (variant positions)'):
        x = [r for r in dp if r['level'] == lev]; lk = [r for r in x if r['event']]
        for w in (0, 2, 5, 10, 20, 50):
            near = [r for r in lk if int(r['distance_bp']) <= w]; expn = sum(min(1.0, (2 * w + 1) / int(r['unit_bp'])) for r in lk)
            SW3.append(dict(genome=g, level=lev, W=w, linked_positions=len(x), with_event_same_copies=len(lk), within_W=len(near), expected_within_W_if_uniform=round(expn, 1), enrichment=round(len(near) / expn, 2) if expn else 'NA',
                            shift_only=sum(r['class'] == 'shift_only' for r in x), indel_driven_at_this_W=len(near) + sum(r['class'] == 'shift_only' and not (r['event'] and int(r['distance_bp']) <= w) for r in x)))
C.wr(f'{C.OUT}/sweep_event_carriers.tsv', SW1); C.wr(f'{C.OUT}/sweep_event_type_thresholds.tsv', SW2); C.wr(f'{C.OUT}/sweep_window_W.tsv', SW3)
# ---------------- numbers
for g in GS:
    ev = T[g]['events']; ca = [e for e in ev if e['called'] == '1']; fa = T[g]['families_events']; lb = [e for e in ca if big(e)]
    num(g, 'families analysed (gallery families)', len(fa)); num(g, 'sampled copies aligned', sum(int(f['copies_sampled']) for f in fa))
    num(g, 'events shared by >= 2 copies', len(ev)); num(g, 'called events', len(ca), '>= 5 copies and >= 2 % of sampled copies')
    num(g, 'called insertions', sum(e['kind'] == 'insertion' for e in ca)); num(g, 'called deletions', sum(e['kind'] == 'deletion' for e in ca))
    for t in TYPES: num(g, f'called events, type {t}', sum(e['type'] == t for e in ca))
    num(g, 'called length events', len(lb), '>= max(3 bp, 2 % of unit)')
    for t in TYPES: num(g, f'called length events, type {t}', sum(e['type'] == t for e in lb))
    num(g, 'called length events at the unit junction', sum(e['at_unit_junction'] == '1' for e in lb))
    num(g, 'families with >= 1 called length event', len({e['family'] for e in lb}))
    num(g, 'equal insertion + deletion pairs within 3 aligned bases', sum(int(f['equal_indel_pairs_within_3bp']) for f in fa), 'the tie that unit-cost alignment reads as indels')
    lf = T[g]['length_families']; gl = [r for r in lf if r['in_gallery'] == '1']
    num(g, 'complex families with >= 30 confident copies', len(lf)); num(g, 'of these multimodal in unit length', sum(r['multimodal'] == '1' for r in lf))
    num(g, 'gallery families with length data', len(gl)); num(g, 'gallery families multimodal in unit length', sum(r['multimodal'] == '1' for r in gl))
    mm = [r for r in lf if r['multimodal'] == '1' and r['adjacency_ratio_lag1'] != 'NA' and float(r['adjacent_same_minor_exp']) >= 5]
    num(g, 'multimodal families testable for adjacency (expected same-class pairs >= 5)', len(mm))
    num(g, 'of these minority classes in blocks (lag-1 ratio >= 1.5)', sum(float(r['adjacency_ratio_lag1']) >= 1.5 for r in mm))
    num(g, 'of these alternating (lag-1 ratio <= 0.67 and lag-2 ratio >= 1.2)', sum(float(r['adjacency_ratio_lag1']) <= 0.67 and r['adjacency_ratio_lag2'] != 'NA' and float(r['adjacency_ratio_lag2']) >= 1.2 for r in mm))
    num(g, 'multimodal families with a class at a simple ratio of the main one', sum(r['simple_ratio_to_main'] != 'none' for r in lf if r['multimodal'] == '1'))
    sf = T[g]['subfamily_recluster']; had = [r for r in sf if int(r['subfamilies']) >= 2]
    num(g, 'families tested for the positional split', len(sf)); num(g, 'families with >= 2 subfamilies', len(had))
    for k in ('kept', 'changed', 'lost'): num(g, f'subfamily split without indel-driven columns: {k}', sum(r['subfamily_call'] == k for r in had))
    num(g, 'subfamily split: changed by the alignment alone', sum(r['subfamily_call'].startswith('changed by') for r in had)); num(g, 'subfamily split: not comparable', sum(r['subfamily_call'].startswith('not comp') for r in had))
    num(g, 'families without subfamilies where a copy-level split is present', sum(r['subfamily_call'].startswith('no subfamilies before;') for r in sf))
    dp = T[g]['diagnostic_positions_classified']
    for lev in ('family (subfamily positions)', 'letter (variant positions)'):
        x = [r for r in dp if r['level'] == lev]; num(g, f'linked positions, {lev}', len(x))
        for k in ('inside_deletion', 'next_to_indel', 'shift_only', 'with_indel_elsewhere', 'substitution'): num(g, f'linked positions, {lev}: {k}', sum(r['class'] == k for r in x))
    vr = T[g]['variant_recluster']; hv = [r for r in vr if not r['variant_call'].startswith('no variants')]
    num(g, 'letters with variants (tested here)', len(hv))
    for k in ('kept', 'changed', 'lost'): num(g, f'variants without indel-driven columns: {k}', sum(r['variant_call'] == k for r in hv))
    num(g, 'variants: changed by the alignment alone', sum(r['variant_call'].startswith('changed by') for r in hv)); num(g, 'variants: not comparable', sum(r['variant_call'].startswith('not comp') for r in hv))
    gp = T[g]['group_pairs']
    for lev in ('subfamily', 'letter', 'variant'):
        x = [r for r in gp if r['level'] == lev]; num(g, f'{lev} pairs compared', len(x))
        for k in ('length only', 'length + substitutions', 'substitutions only', 'no fixed difference'): num(g, f'{lev} pairs: {k}', sum(r['category'] == k for r in x))
        num(g, f'families with a length-variant {lev} pair', len({r['family'] for r in x if r['length_variant_pair'] == '1'}))
    num(g, 'families with a length-variant pair at any level', len({r['family'] for r in gp if r['length_variant_pair'] == '1'}))
C.wr(f'{C.OUT}/summary_numbers.tsv', NUM)
N = {(r['genome'], r['quantity']): r['value'] for r in NUM}
# ---------------- figure
plt = SP.setup(); fig = plt.figure(figsize=(11.69, 8.27)); GC = {'Gar': '#4E79A7', 'Mac': '#F28E2B'}; GN = {'Gar': 'C. gariepinus (Gar)', 'Mac': 'C. macrocephalus (Mac)'}
TC = {'tandem_segment': '#D1495B', 'subunit_multiple': '#7B2D8E', 'direct_repeat': '#EDAE49', 'slippage': '#66A182', 'other': '#5C6B7A'}
fig.text(0.03, 0.965, 'Pattern 4: unit-length variants of satellite monomers', fontsize=15, fontweight='bold', va='center')
fig.text(0.03, 0.937, 'Indel events called on the sampled copies of the gallery families (affine alignment, left-normalised gaps); unit length from all confident copies of step 03.', fontsize=8, va='center')
ax = fig.add_axes([0.06, 0.60, 0.25, 0.27]); x = np.arange(2); bot = np.zeros(2); bot2 = np.zeros(2)
for t in TYPES:
    v = np.array([N[(g, f'called events, type {t}')] for g in GS], float); v2 = np.array([N[(g, f'called length events, type {t}')] for g in GS], float)
    ax.bar(x - 0.2, v, 0.36, bottom=bot, color=TC[t], label=t.replace('_', ' ')); ax.bar(x + 0.2, v2, 0.36, bottom=bot2, color=TC[t]); bot += v; bot2 += v2
for i in range(2): ax.text(i - 0.2, bot[i] + 3, f'all{chr(10)}{int(bot[i])}', ha='center', fontsize=6); ax.text(i + 0.2, bot2[i] + 3, f'length{chr(10)}events{chr(10)}{int(bot2[i])}', ha='center', fontsize=6)
ax.set_xticks(x); ax.set_xticklabels(['Gar', 'Mac'], fontsize=8); ax.set_ylabel('called indel events'); ax.set_ylim(0, bot.max() * 1.6); ax.legend(fontsize=6, frameon=False, loc='upper center', ncol=3, title='event type', title_fontsize=6)
ax.set_title('a  Called events by type (left bar: all; right bar: >= max(3 bp, 2 % of unit))', fontsize=7.5, loc='left', fontweight='bold')
ax = fig.add_axes([0.385, 0.60, 0.25, 0.27])
for g in GS:
    l = np.array([int(e['length_bp']) for e in T[g]['events'] if e['called'] == '1']); bins = np.r_[1, 2, 3, 5, 9, 17, 33, 65, 129, 257, 2000]; h = np.histogram(l, bins)[0]
    ax.plot(range(len(h)), h, 'o-', color=GC[g], label=GN[g], ms=3, lw=1)
ax.set_xticks(range(10)); ax.set_xticklabels(['1', '2', '3-4', '5-8', '9-16', '17-32', '33-64', '65-128', '129-256', '> 256'], rotation=45, fontsize=6); ax.set_xlabel('event length (bp)'); ax.set_ylabel('called events'); ax.legend(fontsize=6, frameon=False)
ax.set_title('b  Length of the called events', fontsize=7.5, loc='left', fontweight='bold')
ax = fig.add_axes([0.71, 0.60, 0.26, 0.27])
for g in GS:
    s = [r for r in SW1 if r['genome'] == g]; ax.plot([r['min_carriers'] for r in s], [100 * r['linked_share'] for r in s], 'o-', color=GC[g], ms=3, lw=1, label=f'{g}: events linked to a distant substitution (r2 >= 0.5)')
    ax.plot([r['min_carriers'] for r in s], [100 * r['linked_share_null'] for r in s], 'x--', color=GC[g], ms=3, lw=0.8, label=f'{g}: same for random copy sets (null)')
ax.axvline(C.MINCAR, color='#888888', lw=0.6, ls=':'); ax.text(C.MINCAR * 1.05, 1, 'threshold used', fontsize=5.5, color='#555555')
ax.set_xscale('log'); ax.xaxis.set_minor_formatter(plt.NullFormatter()); ax.set_xticks([2, 3, 5, 8, 10, 20, 50]); ax.set_xticklabels(['2', '3', '5', '8', '10', '20', '50']); ax.set_xlabel('minimum number of carrier copies'); ax.set_ylabel('% of events'); ax.legend(fontsize=5.5, frameon=False)
ax.set_title('c  Sweep of the carrier threshold with its discriminator', fontsize=7.5, loc='left', fontweight='bold')
ax = fig.add_axes([0.06, 0.13, 0.25, 0.33])
for g in GS:
    s = [r for r in SW2 if r['genome'] == g and r['feature'] == 'tandem_identity']; ax.plot([r['threshold'] for r in s], [100 * r['share_passing'] for r in s], 'o-', color=GC[g], ms=3, lw=1, label=f'{g}: called events >= 4 bp'); ax.plot([r['threshold'] for r in s], [100 * r['null_share_passing'] for r in s], 'x--', color=GC[g], ms=3, lw=0.8, label=f'{g}: same events at random places (null)')
ax.axvline(C.TDID, color='#888888', lw=0.6, ls=':'); ax.set_xlabel('identity of the segment with its neighbouring segment (threshold)'); ax.set_ylabel('% of events passing'); ax.legend(fontsize=5.5, frameon=False)
ax.set_title('d  Tandem-segment threshold against its null', fontsize=7.5, loc='left', fontweight='bold')
ax = fig.add_axes([0.385, 0.13, 0.25, 0.33]); cl = ('inside_deletion', 'next_to_indel', 'shift_only', 'with_indel_elsewhere', 'substitution'); cc = ['#2B2B2B', '#D1495B', '#EDAE49', '#76B7B2', '#BAB0AC']
labs = []; k = 0
for lev, sl in (('family (subfamily positions)', 'subfamily'), ('letter (variant positions)', 'variant')):
    for g in GS:
        bot = 0; tot = max(1, N[(g, f'linked positions, {lev}')])
        for c_, co in zip(cl, cc):
            v = 100 * N[(g, f'linked positions, {lev}: {c_}')] / tot; ax.bar(k, v, 0.7, bottom=bot, color=co, label=c_.replace('_', ' ') if k == 0 else None); bot += v
        ax.text(k, 101, f'n = {tot}', ha='center', fontsize=5.5); labs.append(f'{g}{chr(10)}{sl}{chr(10)}positions'); k += 1
ax.set_xticks(range(4)); ax.set_xticklabels(labs, fontsize=6); ax.set_ylabel('% of linked positions of the definition'); ax.set_ylim(0, 135); ax.set_yticks([0, 25, 50, 75, 100]); ax.legend(fontsize=5.5, frameon=False, ncol=2, loc='upper center')
ax.set_title('e  What the linked positions are (first three classes = indel-driven)', fontsize=7.5, loc='left', fontweight='bold')
ax = fig.add_axes([0.71, 0.13, 0.26, 0.33]); k = 0; labs = []; kc = {'kept': '#59A14F', 'changed': '#EDC948', 'lost': '#E15759'}
for what, pre in (('subfamily split', 'subfamily split without indel-driven columns'), ('variants', 'variants without indel-driven columns')):
    for g in GS:
        bot = 0
        for c_ in ('kept', 'changed', 'lost'):
            v = N[(g, f'{pre}: {c_}')]; ax.bar(k, v, 0.7, bottom=bot, color=kc[c_], label=c_ if k == 0 else None)
            if v: ax.text(k, bot + v / 2, str(v), ha='center', va='center', fontsize=6)
            bot += v
        labs.append(f'{g}{chr(10)}{what}'); k += 1
ax.set_xticks(range(4)); ax.set_xticklabels(labs, fontsize=6); ax.set_ylabel('families (subfamily split) or letters (variants)'); ax.set_ylim(0, 52); ax.legend(fontsize=6, frameon=False, loc='upper left', ncol=3, title='groups after removing indel-driven columns (other outcomes: summary_numbers.tsv)', title_fontsize=5.5)
ax.set_title('f  Calls that change when indel-driven columns are removed', fontsize=7.5, loc='left', fontweight='bold')
SP.provenance(fig, f'Tables: patterns_2026-11-17/P4_length_variants/{TAG}/<G>/*.tsv, sweep_*.tsv, summary_numbers.tsv (every number drawn). Definitions denovo_final_2026-11-17. code/p4_summary.py, 2026-11-17.')
fig.savefig(f'{C.OUT}/P4_summary.png', dpi=450); fig.savefig(f'{C.OUT}/P4_summary.pdf'); print('written', C.OUT)
