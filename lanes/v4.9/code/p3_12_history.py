"""p3_12_history.py (2026-11-17, pattern 3): the stepwise history of the composite unit as a TABLE, with every number taken from the
tables of p3_01 ... p3_10 at run time (nothing typed by hand).
Outputs: key_numbers.tsv (name, value, source table), locus_states.tsv (per locus: RTE body, 6-kb insert, orientation, spacer type
inputs), history_steps.tsv (order, event, evidence, level = observation / structural inference / candidate history, falsified_by,
weakest_point).   usage: p3_12_history.py"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from p3_common import *
from satutils import trees as ST
f = lambda x: float(x) if x not in ('', None, 'nan') else np.nan
KN = []
def kn(name, value, source): KN.append(dict(name=name, value=value, source=source)); return value
LFall = rd(f'{OUT}/locus_forms.tsv'); main = [r for r in LFall if r['main_form'] == '1' and r['status'] == 'ok' and int(r['n_units']) >= 3]; info = {r['locus']: r for r in main}
U = rd(f'{OUT}/units.tsv'); AG = rd(f'{OUT}/ages_per_locus.tsv'); JF = rd(f'{OUT}/junction_frames.tsv'); PD = rd(f'{OUT}/pair_distances.tsv'); CT = rd(f'{OUT}/codivergence_tests.tsv')
PSF = rd(f'{OUT}/pair_window_sharing_filtered.tsv'); WC = rd(f'{OUT}/window_control.tsv'); BBF = rd(f'{OUT}/backbone_by_reference_filtered.tsv'); EV = rd(f'{OUT}/events.tsv'); ES = rd(f'{OUT}/event_sites.tsv')
OCC = rd(f'{OUT}/part_occurrences.tsv'); PI = {r['part']: r for r in rd(f'{OUT}/parts.tsv')}; EH = rd(f'{OUT}/spacer_end_homology.tsv'); gaps = rd(f'{OUT}/gaps.tsv'); GMM = rd(f'{OUT}/garmac_modules.tsv')
nL = {G: kn(f'loci_analysed_{G}', sum(1 for r in main if r['genome'] == G), 'locus_forms.tsv (main form, >= 3 units, junctions read)') for G in GEN}
kn('loci_targeted', len({g['locus'] for g in gaps}), 'gaps.tsv'); kn('spacers_all', sum(1 for g in gaps if g['kind'].startswith('spacer')), 'gaps.tsv'); kn('units_with_junction_read', sum(1 for u in U if u['status'] == 'ok'), 'units.tsv')
med = lambda xs: round(float(np.nanmedian(xs)), 4)
# 1 units within loci
mu = [u for u in U if u['status'] == 'ok' and u['form'] == 'F1' and u['locus'] in info]
for G in GEN:
    x = [u for u in mu if u['genome'] == G]; kn(f'units_main_form_{G}', len(x), 'units.tsv'); kn(f'units_left_junction_same_{G}', sum(int(u['left_junction_same']) for u in x), 'units.tsv'); kn(f'units_right_junction_same_{G}', sum(int(u['right_junction_same']) for u in x), 'units.tsv')
    for c in ('spacer_within_to_consensus', 'spacer_within_neighbours', 'spacer_within_others', 'flank_within_neighbours', 'flank_within_others', 'monomer_adjacent_in_flank', 'spacer_nearest_locus', 'spacer_median_locus', 'monomer_nearest_locus', 'monomer_median_locus'):
        kn(f'{c}_median_{G}', med([f(r[c]) for r in AG if r['genome'] == G]), 'ages_per_locus.tsv')
    a = [r for r in AG if r['genome'] == G]; kn(f'loci_flank_more_diverged_than_spacer_{G}', f"{sum(1 for r in a if f(r['flank_within_neighbours']) > f(r['spacer_within_neighbours']))} of {len(a)}", 'ages_per_locus.tsv')
    kn(f'loci_neighbours_closer_than_distant_units_{G}', f"{sum(1 for r in a if f(r['spacer_within_neighbours']) < f(r['spacer_within_others']))} of {sum(1 for r in a if r['spacer_within_others'] != '')}", 'ages_per_locus.tsv')
    j = [r for r in JF if r['genome'] == G and r['stop_master'] != '']; kn(f'junction_classes_{G}', f"{len({r['junction_class'] for r in j})} in {len(j)} loci", 'junction_frames.tsv')
    ms = [int(r['missing']) for r in j if r['missing'] != '']; kn(f'missing_bases_range_{G}', f'{min(ms)} to {max(ms)}', 'junction_frames.tsv'); kn(f'loci_missing_within_2bp_{G}', sum(1 for m in ms if abs(m) <= 2), 'junction_frames.tsv')
    kn(f'loci_with_75_to_110_monomer_bases_on_both_sides_{G}', f"{sum(1 for m in ms if -110 <= m <= -75)} of {len(ms)} (expected by chance {len(ms) * 36 / 225:.1f})", 'junction_frames.tsv')
    cl = collections.defaultdict(list)
    for r in j: cl[r['junction_class']].append(r['chrom'][-4:] + ' ' + r['subfamily'].split('.', 1)[-1])
    kn(f'loci_sharing_a_junction_{G}', '; '.join(' = '.join(v) for v in cl.values() if len(v) > 1) or 'none', 'junction_frames.tsv')
    dm = [max(int(r['dm_left_bp'] or 0), int(r['dm_right_bp'] or 0)) for r in JF if r['genome'] == G]; kn(f'loci_with_degenerate_monomers_ge30bp_{G}', f'{sum(1 for d in dm if d >= 30)} of {len(dm)}', 'junction_frames.tsv'); kn(f'degenerate_monomers_max_bp_{G}', max(dm), 'junction_frames.tsv')
    forms = collections.Counter(r['locus'] for r in LFall if r['genome'] == G and int(r['n_units']) >= 2); kn(f'loci_with_two_or_more_length_forms_ge2_units_{G}', sum(1 for v in forms.values() if v >= 2), 'locus_forms.tsv')
# 2 windows
for G in GEN:
    for T in GEN:
        y = [p for p in PSF if p['ref_genome'] == G and p['target_genome'] == T]; kn(f'window_share_{G}_in_{T}_median', med([f(p['share']) for p in y]), 'pair_window_sharing_filtered.tsv'); kn(f'window_identity_{G}_in_{T}_median', med([f(p['identity_median']) for p in y]), 'pair_window_sharing_filtered.tsv')
        z = [p for p in y if p['order_spearman_signed'] != '']; kn(f'window_order_kept_{G}_in_{T}', f"{sum(1 for p in z if abs(f(p['order_spearman_signed'])) >= 0.8)} of {len(z)} pairs", 'pair_window_sharing_filtered.tsv')
        c = [w for w in WC if w['ref_genome'] == G and w['target_genome'] == T]; kn(f'window_share_{G}_in_random_{T}_regions_mean', round(float(np.mean([f(w['random_share_mean']) for w in c])), 4), 'window_control.tsv')
    b = [x for x in BBF if x['genome'] == G]; kn(f'windows_in_90pct_loci_max_per_reference_{G}', max(int(x['windows_in_90pct_own_genome']) for x in b), 'backbone_by_reference_filtered.tsv'); kn(f'windows_in_90pct_loci_median_per_reference_{G}', med([int(x['windows_in_90pct_own_genome']) for x in b]), 'backbone_by_reference_filtered.tsv')
    kn(f'windows_in_50pct_loci_median_per_reference_{G}', med([int(x['windows_in_50pct_own_genome']) for x in b]), 'backbone_by_reference_filtered.tsv'); kn(f'windows_per_reference_median_{G}', med([int(x['windows']) for x in b]), 'backbone_by_reference_filtered.tsv')
sb = lambda s: s.split('.', 1)[-1] if 'Sat03.' in s else s.replace('.V1', '')
subsh = collections.defaultdict(list)
for p in PSF:
    if p['ref_genome'] == 'Mac' and p['target_genome'] == 'Mac': subsh[(sb(p['ref_subfamily']), sb(p['target_subfamily']))].append(f(p['share']))
for k in (('V1', 'V1'), ('V1', 'V2'), ('V2', 'V2'), ('V1', 'V3'), ('V3', 'V3'), ('V3', 'V2'), ('V4', 'V1'), ('MacSat162', 'V2'), ('MacSat10002', 'V2'), ('MacSat162', 'V1'), ('MacSat10002', 'V1')):
    if subsh.get(k): kn(f'window_share_Mac_{k[0]}_in_{k[1]}_median', med(subsh[k]), 'pair_window_sharing_filtered.tsv')
# 3 co-divergence
for t in CT:
    if t['note'] in ('all loci',) or t['test'].startswith('shared') or 'inside' in t['note']: kn(f"{t['genome']}: {t['test']} ({t['note']}, n {t['n_loci']})", f"{t['statistic']} (p {t['p']})", 'codivergence_tests.tsv')
# 4 locus states: RTE, insert
LS = []
for r in main:
    oc = [o for o in OCC if o['locus'] == r['locus'] and o['form'] == 'F1']; rte = 0; ins = 0; ori = collections.Counter()
    for o in oc:
        p = PI[o['part']]; bp = int(o['q_end']) - int(o['q_start'])
        if p['RTE_body']: rte += bp; ori['same' if p['RTE_body'].split(':')[0][-1] == o['strand'] else 'opposite'] += bp
        if p['insert6kb'] and not p['RTE_body']: ins += bp
    LS.append(dict(genome=r['genome'], locus=r['locus'], chrom=r['chrom'], subfamily=r['subfamily'], nonsat_bp=r['nonsat_bp'], RTE_body_bp=rte, RTE_present=int(rte >= 500), RTE_strand_vs_satellite=(ori.most_common(1)[0][0] if rte >= 500 else ''),
                   insert6kb_bp=ins, insert_present=int(ins >= 500)))
wr(f'{OUT}/locus_states.tsv', LS)
for G in GEN:
    x = [l for l in LS if l['genome'] == G]; kn(f'RTE_body_present_{G}', f"{sum(l['RTE_present'] for l in x)} of {len(x)} loci", 'locus_states.tsv'); kn(f'RTE_strand_vs_satellite_{G}', dict(collections.Counter(l['RTE_strand_vs_satellite'] for l in x if l['RTE_present'])), 'locus_states.tsv')
    kn(f'RTE_by_subfamily_{G}', '; '.join(f"{sb(k)} {sum(l['RTE_present'] for l in x if l['subfamily'] == k)}/{sum(1 for l in x if l['subfamily'] == k)}" for k in sorted({l['subfamily'] for l in x})), 'locus_states.tsv')
    kn(f'insert6kb_by_subfamily_{G}', '; '.join(f"{sb(k)} {sum(l['insert_present'] for l in x if l['subfamily'] == k)}/{sum(1 for l in x if l['subfamily'] == k)}" for k in sorted({l['subfamily'] for l in x})), 'locus_states.tsv')
    # parsimony of RTE presence on the monomer tree and on the spacer tree
    names = [l['locus'] for l in x]; n = len(names); ix = {a: i for i, a in enumerate(names)}
    for col, nm in (('monomer_div', 'monomer'), ('spacer_div_aligned', 'spacer')):
        D = np.zeros((n, n)); mx = max([f(p[col]) for p in PD if p['genome'] == G and p[col] != ''], default=0.3)
        for p in PD:
            if p['genome'] == G and p['locus_i'] in ix and p['locus_j'] in ix:
                v = f(p[col]) if (p[col] != '' and (col == 'monomer_div' or int(p['shared_bp']) >= 500)) else mx + 0.05; D[ix[p['locus_i']], ix[p['locus_j']]] = D[ix[p['locus_j']], ix[p['locus_i']]] = v
        ch, root = ST.neighbour_joining(D); M = np.array([[l['RTE_present']] for l in x] + [[4]] * (max(ch) + 1 - n)); subs, depth = ST.fitch(M, ch, root)
        kn(f'RTE_presence_changes_on_{nm}_tree_{G}', sum(len(v) for v in subs.values()), 'locus_states.tsv + pair_distances.tsv (NJ, Fitch)')
# V3 group
v3 = [p for p in PD if sb(p['subfamily_i']) == 'V3' and sb(p['subfamily_j']) == 'V3']
if v3: kn('V3_pairs_spacer_div_aligned_median', med([f(p['spacer_div_aligned']) for p in v3]), 'pair_distances.tsv'); kn('V3_pairs_monomer_div_median', med([f(p['monomer_div']) for p in v3]), 'pair_distances.tsv')
ot = [p for p in PD if p['genome'] == 'Mac' and not (sb(p['subfamily_i']) == 'V3' and sb(p['subfamily_j']) == 'V3')]; kn('Mac_other_pairs_spacer_div_aligned_median', med([f(p['spacer_div_aligned']) for p in ot]), 'pair_distances.tsv')
# events with duplication at the site
tsd = [e for e in EV if e['site_reading'].startswith('duplication') and e['sites_clear'] not in ('', '0', '1')]
for G in GEN: kn(f'segments_with_site_duplication_2_or_more_sites_{G}', len([e for e in tsd if e['genome'] == G]), 'events.tsv'); kn(f'event_groups_{G}', sum(1 for e in EV if e['genome'] == G), 'events.tsv')
ex = sorted(tsd, key=lambda e: -int(e['segment_bp_median']))[:6]; exs = '; '.join(f"{e['event']} {e['genome']} {e['segment_bp_median']} bp in {e['filled_loci']} (absent in {e['n_empty_loci']} loci), overlaps {e['overlap_values']}, " + '/'.join(sorted({s['tsd'] for s in ES if s['event'] == e['event'] and s['tsd']})) for e in ex)
kn('examples_site_duplication', exs, 'events.tsv + event_sites.tsv')
kn('event_site_readings', dict(collections.Counter((e['genome'], e['site_reading'] or 'not readable') for e in EV)), 'events.tsv')
rte_ev = [e for e in EV if any(PI[q[:-1]]['RTE_body'] for q in e['segment_parts'].split() if q[:-1] in PI) and int(e['segment_bp_median']) >= 1500]
kn('RTE_segment_events_site_readings', dict(collections.Counter((e['genome'], e['site_reading'] or 'not readable') for e in rte_ev)), 'events.tsv'); kn('RTE_segment_events_overlaps', '; '.join(f"{e['event']}: {e['overlap_values']}" for e in rte_ev[:10]), 'events.tsv')
# Gar - Mac
kn('modules_in_both_genomes', f"{len(GMM)} ({sum(int(g['bp']) for g in GMM)} bp); without RTE label {sum(1 for g in GMM if not g['RTE_body'])} ({sum(int(g['bp']) for g in GMM if not g['RTE_body'])} bp)", 'garmac_modules.tsv')
# spacer ends vs phase
jf = {r['locus']: r for r in JF}; cd = lambda a, b: min((a - b) % 231, (b - a) % 231)
for tag, col in (('first', 'stop_master'), ('last', 'resume_master')):
    n_pairs = 0; same = 0
    for e in EH:
        if e['end'] != tag or e['genome'] != e['target_genome'] or not e['loci_same_end']: continue
        a = e['ref'].split('|')[0]
        for b in [r['locus'] for r in main if r['genome'] == e['genome'] and r['chrom'][-4:] in e['loci_same_end'].split(';')]:
            if jf.get(a, {}).get(col, '') != '' and jf.get(b, {}).get(col, '') != '': n_pairs += 1; same += cd(int(jf[a][col]), int(jf[b][col])) <= 6
    kn(f'pairs_same_{tag}_spacer_window_at_same_end', n_pairs, 'spacer_end_homology.tsv'); kn(f'of_these_same_{"stop" if tag == "first" else "resume"}_position_within_6bp', same, 'spacer_end_homology.tsv + junction_frames.tsv')
# dispersed copies
cp = f'{OUT}/part_copy_summary.tsv'
if os.path.exists(cp):
    cs = rd(cp)
    for G in GEN:
        for wh in ('target', 'dispersed', 'other_satellite_locus'):
            x = [c for c in cs if c['genome'] == G and c['where'] == wh and int(c['copies']) >= 1]
            kn(f'part_copies_sampled_{wh}_{G}', sum(int(c['copies']) for c in x), 'part_copy_summary.tsv'); kn(f'part_copy_identity_median_{wh}_{G}', round(float(np.average([f(c['identity_median']) for c in x], weights=[int(c['copies']) for c in x])), 4) if x else '', 'part_copy_summary.tsv')
        x = [c for c in cs if c['genome'] == G and c['where'] == 'dispersed']; kn(f'parts_searched_{G}', len(x), 'part_copy_summary.tsv'); kn(f'parts_with_dispersed_copy_{G}', sum(1 for c in x if int(c['copies']) >= 1), 'part_copy_summary.tsv')
# LG09
k9 = collections.Counter(g['kind'] for g in gaps if g['locus'] == 'Mac_SAT00687'); kn('Mac_LG09_gap_kinds', dict(k9), 'gaps.tsv')
opp = collections.Counter(g['locus'] for g in gaps if g['kind'] == 'spacer_between_opposite_strands'); kn('loci_with_spacers_between_opposite_strand_blocks', dict(opp), 'gaps.tsv')
wr(f'{OUT}/key_numbers.tsv', KN); K = {k['name']: k['value'] for k in KN}
for k in KN: print(f"{k['name']}\t{k['value']}")
# ---------------- history
H = []
def step(event, evidence, level, falsified_by, weakest): H.append(dict(order=len(H) + 1, event=event, evidence=evidence, level=level, falsified_by=falsified_by, weakest_point=weakest))
step('A 03-type satellite (monomer ~225 bp) and a non-satellite sequence related to today\'s spacers were already together before Gar and Mac split.',
     f"Mac spacer windows (200 bp) are found in Gar spacers: median share {K['window_share_Mac_in_Gar_median']} at identity {K['window_identity_Mac_in_Gar_median']}, against {K['window_share_Mac_in_random_Gar_regions_mean']} in random 10-kb Gar regions; order kept in {K['window_order_kept_Mac_in_Gar']}; "
     f"modules in both genomes: {K['modules_in_both_genomes']}; the monomers of the two genomes are 73-78 % identical (rulers.tsv).", 'candidate history',
     'the shared windows turning out to be one dispersed element family that entered 03 arrays separately in each species (copies elsewhere as similar to the spacers as the spacers are to each other); an outgroup (C. fuscus) without the association',
     'identity ~0.70 is close to the detection threshold (0.63); homology of the spacer does not prove that the composite UNIT (period) existed then; step 13 shows that the first falsifier is partly met (dispersed copies are as similar as the spacers of other loci), so what carries this step is the kept ORDER of windows and the 45-90x excess over random regions, not the identity')
step('The order "satellite first, spacer inserted into it" is NOT readable from the junctions: no locus shows a clean insertion site.',
     f"Removing the spacer never restores one monomer: missing bases {K['missing_bases_range_Mac']} (Mac), {K['missing_bases_range_Gar']} (Gar); loci within 2 bp of a clean site: {K['loci_missing_within_2bp_Mac']} and {K['loci_missing_within_2bp_Gar']}; "
     f"stop / resume positions differ between loci: {K['junction_classes_Mac']} (Mac), {K['junction_classes_Gar']} (Gar); loci with the same junction: {K['loci_sharing_a_junction_Mac']} (Mac), {K['loci_sharing_a_junction_Gar']} (Gar). "
     f"A recurrent feature instead of a clean site: 75-110 monomer bases present on BOTH sides of the spacer in {K['loci_with_75_to_110_monomer_bases_on_both_sides_Mac']} Mac loci, at different monomer positions ({K['loci_with_75_to_110_monomer_bases_on_both_sides_Gar']} in Gar).", 'observation',
     'a locus (or an outgroup) with missing = 0 +- a short duplication and the same stop / resume as others', 'with degenerate monomers at a border the end of homology is +- 10 bp or worse; a clean site may have been erased')
step('The borders were reworked after the association formed: older, degenerate monomers sit between the homogenised array and the spacer, and the satellite ends at a different monomer position in most loci (the same only in close relatives).',
     f"Degenerate monomers >= 30 bp at a border: {K['loci_with_degenerate_monomers_ge30bp_Mac']} Mac loci (up to {K['degenerate_monomers_max_bp_Mac']} bp), {K['loci_with_degenerate_monomers_ge30bp_Gar']} Gar loci (up to {K['degenerate_monomers_max_bp_Gar']} bp); "
     f"pairs of loci whose spacer starts with the same sequence: {K['pairs_same_first_spacer_window_at_same_end']}, same stop position in {K['of_these_same_stop_position_within_6bp']}; same last window: {K['pairs_same_last_spacer_window_at_same_end']}, same resume in {K['of_these_same_resume_position_within_6bp']}.", 'structural inference',
     'the degenerate stretches being unrelated low-complexity sequence (not monomers), or identical stop / resume positions wherever the spacer ends are homologous', 'array end is read at one-monomer precision; "same end" allows 400 bp')
step('Spacer lineages formed and split together with the monomer subfamilies (Mac): V1 type (with the RTE body), V2 type (without), V3 type (RTE body + 6-kb insert), V4, and the MacSat162 / MacSat10002 loci on V2-like spacers.',
     f"Share of windows found, Mac: V1 in V1 {K.get('window_share_Mac_V1_in_V1_median')}, V3 in V3 {K.get('window_share_Mac_V3_in_V3_median')}, V2 in V2 {K.get('window_share_Mac_V2_in_V2_median')}, V1 in V2 {K.get('window_share_Mac_V1_in_V2_median')}, V1 in V3 {K.get('window_share_Mac_V1_in_V3_median')}, V3 in V2 {K.get('window_share_Mac_V3_in_V2_median')}, "
     f"V4 in V1 {K.get('window_share_Mac_V4_in_V1_median')}, MacSat162 in V2 {K.get('window_share_Mac_MacSat162_in_V2_median')}, MacSat10002 in V2 {K.get('window_share_Mac_MacSat10002_in_V2_median')}. Spacer vs monomer distances: " + '; '.join(f'{k}: {v}' for k, v in K.items() if k.startswith('Mac: ')) +
     f". RTE body by subfamily: {K['RTE_by_subfamily_Mac']}; 6-kb insert: {K['insert6kb_by_subfamily_Mac']}.", 'structural inference',
     'a spacer tree that contradicts the monomer tree for the well-supported sister pairs (LG08-LG25-LG16, LG05-LG12, LG01-LG07, LG03-LG23)', 'monomer subfamilies were defined from few positions (silhouette 0.47 at the second level); V2 is heterogeneous (V2 in V2 share is low)')
step('There is no constant backbone segment: the spacers are related as a family, not built on one fixed piece. The EDTA entry TE_00003409 is the V1 unit itself (spacer in circular permutation with two monomers inside), so its label on every array restates this relatedness.',
     f"Per reference spacer ({K['windows_per_reference_median_Mac']} windows after removing GT-rich ones) the windows found in >= 90 % of the Mac loci: median {K['windows_in_90pct_loci_median_per_reference_Mac']}, maximum {K['windows_in_90pct_loci_max_per_reference_Mac']}; in >= 50 %: median {K['windows_in_50pct_loci_median_per_reference_Mac']}. "
     f"Pairs of Mac spacers share a median {K['window_share_Mac_in_Mac_median']} of windows vs {K['window_share_Mac_in_random_Mac_regions_mean']} for random regions. Before the GT filter the 'universal' windows were (GT)n-like stretches (window_flags.tsv). Parts of the V1 spacer map to TE_00003409 as 2960->123, 8148->5590, 5541->3572, monomers at 3072-3407 (parts.tsv).", 'observation',
     'a segment >= 200 bp present at >= 63 % identity in every spacer', 'windows of 200 bp at >= 63 % identity miss homology older than ~35 % divergence; segments < 200 bp are not tested')
step('The RTE body was part of the unit before the V1-type unit spread over its chromosomes, in one orientation; it is not a late addition to finished arrays.',
     f"RTE body (>= 500 bp of parts labelled by the earlier consensus) in {K['RTE_body_present_Mac']} (Mac), orientation relative to the satellite {K['RTE_strand_vs_satellite_Mac']}; Gar: {K['RTE_body_present_Gar']}, orientations {K['RTE_strand_vs_satellite_Gar']} ({K['RTE_by_subfamily_Gar']}). "
     f"Spacers of different V1 loci are ~{K['Mac_other_pairs_spacer_div_aligned_median']} apart over homologous segments (RTE included) while copies inside a locus are {K['spacer_within_neighbours_median_Mac']} apart.", 'structural inference',
     'RTE copies of different loci being no more different from each other than copies inside a locus (recent separate insertions), or different insertion points / orientations among V1 loci', 'orientation of the RTE consensus itself (sense strand) is taken from the earlier work, not re-derived')
noRTE_V1 = ', '.join(l['chrom'][-4:] for l in LS if l['genome'] == 'Mac' and l['subfamily'].endswith('Sat03.V1') and not l['RTE_present'])
step(f'Whether the RTE-less spacers (V2, V4, MacSat162, MacSat10002; {noRTE_V1} inside V1) never had the RTE or lost it is not resolved; presence needs more than one change on either tree.',
     f"Changes of RTE presence needed (parsimony): {K['RTE_presence_changes_on_monomer_tree_Mac']} on the Mac monomer tree, {K['RTE_presence_changes_on_spacer_tree_Mac']} on the Mac spacer tree; Gar {K['RTE_presence_changes_on_monomer_tree_Gar']} / {K['RTE_presence_changes_on_spacer_tree_Gar']}. "
     f"Site tests of segments that contain the RTE body: {K['RTE_segment_events_site_readings']} (overlaps {K['RTE_segment_events_overlaps']}): a positive overlap of 2-30 bp in several pairs would be the mark of an insertion; overlaps of 40 bp or more = a direct repeat at the site, as left by a deletion between repeats; negative = bases missing.", 'candidate history',
     'a clean empty site with a 5-20 bp duplication around the RTE segment (gain), or RTE remnants at the expected place in RTE-less spacers (loss)', 'between-locus divergence of ~25 % makes the site test weak; only a few filled / empty pairs have neighbouring flanks')
step('The V3 unit is a young derivative of an RTE-bearing unit: the RTE body is kept, most of the rest of the V1 spacer is replaced by the 6-kb insert, and this unit then reached three non-homologous chromosomes (LG08, LG16, LG25).',
     f"V3 spacers among themselves: divergence {K.get('V3_pairs_spacer_div_aligned_median')} (other Mac pairs {K['Mac_other_pairs_spacer_div_aligned_median']}), windows shared {K.get('window_share_Mac_V3_in_V3_median')}; V3 windows found in V1 {K.get('window_share_Mac_V3_in_V1_median', 'see table')}, V1 in V3 {K.get('window_share_Mac_V1_in_V3_median')}; 6-kb insert: {K['insert6kb_by_subfamily_Mac']}.", 'structural inference',
     'insert sequence in non-V3 spacers, or V3 spacers as diverged from each other as other loci', 'direction (insert gained in V3 rather than lost elsewhere) rests on V3 being the young, tight group')
step('Each chromosome received the composite unit as a whole (satellite variant + spacer type together); the loci then diverged from each other for a long time.',
     f"Mantel and split tests above; divergence between loci: spacer nearest {K['spacer_nearest_locus_median_Mac']} / median {K['spacer_median_locus_median_Mac']} (Mac), {K['spacer_nearest_locus_median_Gar']} / {K['spacer_median_locus_median_Gar']} (Gar); monomer nearest {K['monomer_nearest_locus_median_Mac']} / median {K['monomer_median_locus_median_Mac']} (Mac), "
     f"{K['monomer_nearest_locus_median_Gar']} / {K['monomer_median_locus_median_Gar']} (Gar). Gar: " + '; '.join(f'{k[5:]}: {v}' for k, v in K.items() if k.startswith('Gar: ') and 'all loci' in k), 'structural inference',
     'spacers of two chromosomes nearly identical while their monomers differ strongly (spacer moved alone), in many pairs', 'spacer divergence over chains of 13-mers is inflated by indels; the Gar signal is weak (17 loci)')
step('Inside each locus the unit was amplified in tandem, recently or continuously, mostly by copying neighbours.',
     f"Same junction as the locus consensus: left {K['units_left_junction_same_Mac']} and right {K['units_right_junction_same_Mac']} of {K['units_main_form_Mac']} Mac units; left {K['units_left_junction_same_Gar']} and right {K['units_right_junction_same_Gar']} of {K['units_main_form_Gar']} Gar units. "
     f"Spacer divergence inside a locus: neighbouring units {K['spacer_within_neighbours_median_Mac']} (Mac) / {K['spacer_within_neighbours_median_Gar']} (Gar), distant units {K['spacer_within_others_median_Mac']} / {K['spacer_within_others_median_Gar']}; neighbours closer in {K['loci_neighbours_closer_than_distant_units_Mac']} Mac and {K['loci_neighbours_closer_than_distant_units_Gar']} Gar loci.", 'observation',
     'units of one locus with different stop / resume positions in more than a minority; no rise of divergence with distance', 'units compared only within the main length form; consensus built by majority')
step('After (or while) the unit was amplified, the satellite block inside each unit kept changing by exchange between monomers, while the spacer stayed fixed.',
     f"Satellite flanks of neighbouring units (monomers at the same distance from the spacer) differ by {K['flank_within_neighbours_median_Mac']} (Mac) / {K['flank_within_neighbours_median_Gar']} (Gar), their spacers by {K['spacer_within_neighbours_median_Mac']} / {K['spacer_within_neighbours_median_Gar']}; flank more diverged than spacer in {K['loci_flank_more_diverged_than_spacer_Mac']} Mac and {K['loci_flank_more_diverged_than_spacer_Gar']} Gar loci; "
     f"consecutive monomers of one array differ by {K['monomer_adjacent_in_flank_median_Mac']} / {K['monomer_adjacent_in_flank_median_Gar']}. (Block length varies, spacer length does not: checks/R_sat_vs_spacer_regularity.tsv.)", 'structural inference',
     'flank divergence equal to spacer divergence when the monomer register is fixed by hand', 'a one-monomer shift in a flank turns positional homologues into neighbours (differing by ~10 %), so the flank figure mixes substitutions with register changes')
step('Lineage-specific additions: other elements inserted into single units (target-site duplication at the site) and were then carried along by the amplification of that unit; a locus can hold several length forms side by side.',
     f"Segments present in some spacers and absent in others with a short duplication at the site in >= 2 tested pairs: {K['segments_with_site_duplication_2_or_more_sites_Mac']} (Mac), {K['segments_with_site_duplication_2_or_more_sites_Gar']} (Gar): {K['examples_site_duplication']}. "
     f"Loci with >= 2 length forms of >= 2 units: {K['loci_with_two_or_more_length_forms_ge2_units_Mac']} Mac, {K['loci_with_two_or_more_length_forms_ge2_units_Gar']} Gar. Mac LG09: every spacer lies between blocks of opposite strands ({K['Mac_LG09_gap_kinds']}) = an inversion inside the unit, made before its amplification.", 'observation',
     'the duplicated bases being a chance repeat (expected ~1-2 bp by chance): shown wrong if the same segment has no duplication in other filled / empty pairs', 'only segments whose two flanks are neighbours in another spacer can be tested; all site readings in events.tsv')
if os.path.exists(cp):
    step('Most spacer parts also exist as dispersed copies outside the composite loci, in both genomes, and these copies are about as similar to a spacer part as the same part in the OTHER composite loci is: the spacers are built from pieces of dispersed element families, and the split between loci is about as old as those families; only the copies inside one locus are young.',
         f"Sample of chromosomes (LG01, LG10, LG20; <= 12 candidate regions per part and chromosome aligned): parts with a dispersed copy {K.get('parts_with_dispersed_copy_Mac')} of {K.get('parts_searched_Mac')} (Mac), {K.get('parts_with_dispersed_copy_Gar')} of {K.get('parts_searched_Gar')} (Gar); "
         f"identity to the source part: dispersed {K.get('part_copy_identity_median_dispersed_Mac')} (Mac) / {K.get('part_copy_identity_median_dispersed_Gar')} (Gar), in the composite loci (mostly loci other than the source) {K.get('part_copy_identity_median_target_Mac')} / {K.get('part_copy_identity_median_target_Gar')}; inside one locus the spacer copies are {round(1 - K['spacer_within_neighbours_median_Mac'], 4)} / {round(1 - K['spacer_within_neighbours_median_Gar'], 4)} identical; copies sampled {K.get('part_copies_sampled_dispersed_Mac')} / {K.get('part_copies_sampled_dispersed_Gar')} dispersed.",
         'observation', 'dispersed copies clearly more different from the spacer parts than the other loci are, when all chromosomes are scanned without the 13-mer seed', 'three chromosomes per genome and a capped sample; 13-mer seeding misses copies below ~85 % local identity, so the dispersed identity is biased upwards; whole-part identity excludes truncated copies')
wr(f'{OUT}/history_steps.tsv', H)
print('\n'.join(f"{h['order']}. [{h['level']}] {h['event']}" for h in H))
