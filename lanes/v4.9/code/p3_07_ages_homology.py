"""p3_07_ages_homology.py (2026-11-17, pattern 3): relative ages, junction frames across loci, Gar vs Mac homology of the spacers.
Input: outputs of p3_02 ... p3_06 (and p3_05 when present).
1. ages_per_locus.tsv: per locus (main form), all as divergence = 1 - identity:
   spacer_within_to_consensus   median over units of the spacer vs the locus consensus
   spacer_within_neighbours / _others   pairs of units next to each other / further apart (unit_pairs.tsv)
   flank_within_neighbours / _others    the satellite flanks (600 bp beyond the degenerate monomers) of the same pairs of units:
                                        monomers at the same distance from the spacer = positional homologues
   monomer_adjacent_in_flank    consecutive monomers inside the consensus flanks (how different neighbouring monomers of the array are)
   spacer_nearest_locus / spacer_median_locus   homologous segments against the other loci of the genome (pair_distances.tsv)
   monomer_nearest_locus / monomer_median_locus  the locus monomer against the other loci
2. module_copies.tsv: per module and genome, copies of its parts inside the composite loci, in other satellite loci and dispersed,
   with identity to the source sequence (part_copy_summary.tsv of p3_05).
3. junction_frames.tsv: per locus stop / resume in the master frame, the modules at the two ends of the spacer, degenerate monomers;
   junction_classes.tsv: loci grouped when stop and resume both agree within 6 bp (circular).
4. garmac_pairs.tsv: for every Mac x Gar pair of main forms: shared single-copy parts and whether they keep their ORDER (longest
   chain of shared parts in the same order and relative orientation, either direction, vs 500 shuffles of the order);
   garmac_modules.tsv: modules found in both genomes with identities.
usage: p3_07_ages_homology.py"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from p3_common import *
rng = random.Random(5)
LFall = rd(f'{OUT}/locus_forms.tsv'); LF = {f"{r['locus']}|{r['form']}": r for r in LFall}; main = [r for r in LFall if r['main_form'] == '1' and r['status'] == 'ok' and int(r['n_units']) >= 3]
units = rd(f'{OUT}/units.tsv'); pairs = rd(f'{OUT}/unit_pairs.tsv'); ext = read_fa(f'{OUT}/extended_consensus.fa'); RUL = {}
for r in rd(f'{OUT}/rulers.tsv'): RUL.setdefault(r['locus'], r['ruler'])
PD = rd(f'{OUT}/pair_distances.tsv') if os.path.exists(f'{OUT}/pair_distances.tsv') else []
f = lambda x: float(x) if x not in ('', None) else np.nan
med = lambda xs: round(float(np.nanmedian(xs)), 5) if len(xs) and not np.all(np.isnan(xs)) else ''
AG = []
for r in main:
    a = r['locus']; us = [u for u in units if u['locus'] == a and u['form'] == 'F1' and u['status'] == 'ok']; ps = [p for p in pairs if p['locus'] == a and p['form'] == 'F1']
    nb = [p for p in ps if p['separation'] == '1']; ot = [p for p in ps if p['separation'] != '1']; C = ext[f'{a}|F1']; L = int(r['ruler_bp']); al = int(r['cons_arr_left']); ar = int(r['cons_arr_right']); adj = []
    for S in (C[max(0, al - 5 * L):al], C[ar:ar + 5 * L]):
        for i in range(0, len(S) - 2 * L + 1, L): adj.append(1 - ident_nw(S[i:i + L], S[i + L:i + 2 * L]))
    oth = [p for p in PD if a in (p['locus_i'], p['locus_j'])]; sd = [f(p['spacer_div_aligned']) for p in oth if int(p['shared_bp']) >= 500]; md = [f(p['monomer_div']) for p in oth]
    fl = lambda xs: [1 - (np.nanmean([f(p['left_flank_identity']), f(p['right_flank_identity'])])) for p in xs if p['left_flank_identity'] or p['right_flank_identity']]
    AG.append(dict(genome=r['genome'], locus=a, chrom=r['chrom'], subfamily=r['subfamily'], n_units=len(us), nonsat_bp=r['nonsat_bp'],
                   spacer_within_to_consensus=med([1 - f(u['spacer_identity_to_consensus']) for u in us]), spacer_within_neighbours=med([1 - f(p['spacer_identity']) for p in nb]), spacer_within_others=med([1 - f(p['spacer_identity']) for p in ot]),
                   flank_within_neighbours=med(fl(nb)), flank_within_others=med(fl(ot)), monomer_adjacent_in_flank=med(adj), n_pairs_neighbours=len(nb), n_pairs_others=len(ot),
                   spacer_nearest_locus=round(float(np.nanmin(sd)), 5) if len(sd) else '', spacer_median_locus=med(sd), n_loci_with_shared_spacer=len(sd), monomer_nearest_locus=round(float(np.nanmin(md)), 5) if len(md) else '', monomer_median_locus=med(md)))
wr(f'{OUT}/ages_per_locus.tsv', AG)
for G in GEN:
    x = [r for r in AG if r['genome'] == G]; g = lambda k: np.nanmedian([f(r[k]) for r in x])
    print(G, 'loci', len(x), '| spacer within: to consensus %.4f, neighbours %.4f, others %.4f | flank within: neighbours %.4f, others %.4f | adjacent monomers %.4f | spacer between loci: nearest %.4f median %.4f | monomer between loci: nearest %.4f median %.4f'
          % (g('spacer_within_to_consensus'), g('spacer_within_neighbours'), g('spacer_within_others'), g('flank_within_neighbours'), g('flank_within_others'), g('monomer_adjacent_in_flank'), g('spacer_nearest_locus'), g('spacer_median_locus'), g('monomer_nearest_locus'), g('monomer_median_locus')), flush=True)
# 2. module copies
MOD = rd(f'{OUT}/modules.tsv'); pm = {p: m['module'] for m in MOD for p in m['parts'].split(',')}
if os.path.exists(f'{OUT}/part_copy_summary.tsv'):
    cs = rd(f'{OUT}/part_copy_summary.tsv'); MC = []
    for m in MOD:
        ps = set(m['parts'].split(','))
        for G in GEN:
            row = dict(module=m['module'], bp=m['bp'], genome=G, source_locus=m['source_locus'], RTE_body=m['RTE_body'], TE_00003409=m['TE_00003409'], insert6kb=m['insert6kb'], parts_searched=len({c['part'] for c in cs if c['part'] in ps and c['genome'] == G}))
            if not row['parts_searched']: continue
            for wh in ('target', 'other_satellite_locus', 'dispersed'):
                x = [c for c in cs if c['part'] in ps and c['genome'] == G and c['where'] == wh and int(c['copies'])]
                row[f'copies_per_part_{wh}'] = round(sum(int(c['copies']) for c in x) / row['parts_searched'], 1); row[f'identity_median_{wh}'] = round(float(np.average([f(c['identity_median']) for c in x], weights=[int(c['copies']) for c in x])), 4) if x else ''
                row[f'chromosomes_max_{wh}'] = max([int(c['chromosomes']) for c in x], default=0)
            MC.append(row)
    wr(f'{OUT}/module_copies.tsv', MC)
# 3. junction frames
MS = {f"{r['locus']}|{r['form']}": r['module_string'].split() for r in rd(f'{OUT}/module_strings.tsv')}; JF = []; LM = 231
for r in main:
    s = [x for x in MS.get(f"{r['locus']}|F1", [])]; mods = [x for x in s if not x.startswith('[')]
    JF.append(dict(genome=r['genome'], locus=r['locus'], chrom=r['chrom'], subfamily=r['subfamily'], n_units=r['n_units'], ruler_bp=r['ruler_bp'], stop=r['stop'], resume=r['resume'], missing=r['missing'], stop_master=r['stop_master'], resume_master=r['resume_master'],
                   missing_master_frame=r['missing_master_frame'], dm_left_bp=r['dm_left_bp'], dm_right_bp=r['dm_right_bp'], dm_left_div=r['dm_left_div'], dm_right_div=r['dm_right_div'], first_modules=' '.join(s[:3]), last_modules=' '.join(s[-3:]),
                   first_module=mods[0] if mods else '', last_module=mods[-1] if mods else '', sat_before=r['sat_before'][-20:], spacer_first20=r['spacer_first40'][:20], spacer_last20=r['spacer_last40'][-20:], sat_after=r['sat_after'][:20]))
cd = lambda a, b: min((a - b) % LM, (b - a) % LM)
for G in GEN:
    x = [j for j in JF if j['genome'] == G and j['stop_master'] != '']; cl = []
    for j in x:
        for c in cl:
            if cd(int(j['stop_master']), int(c[0]['stop_master'])) <= 6 and cd(int(j['resume_master']), int(c[0]['resume_master'])) <= 6: c.append(j); break
        else: cl.append([j])
    cl.sort(key=lambda c: -len(c))
    for i, c in enumerate(cl):
        for j in c: j['junction_class'] = f'{G}-J{i + 1:02d}'; j['junction_class_size'] = len(c)
    print(G, 'junction classes (stop and resume within 6 bp):', len(cl), 'for', len(x), 'loci; sizes', [len(c) for c in cl][:12], flush=True)
    st = sorted(int(j['stop_master']) for j in x); rs = sorted(int(j['resume_master']) for j in x); print('   stops', st); print('   resumes', rs)
wr(f'{OUT}/junction_frames.tsv', JF)
# 4. Gar vs Mac
occ = collections.defaultdict(list)
for o in rd(f'{OUT}/part_occurrences.tsv'): occ[o['locus_form']].append((int(o['q_start']), o['part'], o['strand'], float(o['identity'])))
for n in occ: occ[n].sort()
def lis(seq):
    """longest increasing subsequence length"""
    import bisect
    t = []
    for v in seq:
        i = bisect.bisect_left(t, v)
        if i == len(t): t.append(v)
        else: t[i] = v
    return len(t)
def collinear(a, b):
    ca = collections.Counter(p for _, p, _, _ in a); cb = collections.Counter(p for _, p, _, _ in b); sh = [p for p in ca if ca[p] == 1 and cb.get(p) == 1]
    if len(sh) < 4: return len(sh), '', '', ''
    ia = {p: (i, s) for i, (_, p, s, _) in enumerate(a) if p in sh}; ib = {p: (i, s) for i, (_, p, s, _) in enumerate(b) if p in sh}; order = sorted(sh, key=lambda p: ia[p][0])
    fw = [ib[p][0] for p in order if ia[p][1] == ib[p][1]]; rv = [-ib[p][0] for p in order if ia[p][1] != ib[p][1]]; obs = max(lis(fw), lis(rv)); nul = []
    for _ in range(500):
        perm = [ib[p][0] for p in order]; rng.shuffle(perm); sg = [ia[p][1] == ib[p][1] for p in order]; rng.shuffle(sg)
        nul.append(max(lis([v for v, s in zip(perm, sg) if s]), lis([-v for v, s in zip(perm, sg) if not s])))
    return len(sh), obs, round(float(np.mean(nul)), 2), round((sum(1 for v in nul if v >= obs) + 1) / 501, 4)
GM = []
for a in [r for r in main if r['genome'] == 'Mac']:
    for b in [r for r in main if r['genome'] == 'Gar']:
        oa, ob = occ[f"{a['locus']}|F1"], occ[f"{b['locus']}|F1"]; n, obs, nul, p = collinear(oa, ob); pa = {x[1] for x in oa}; pb = {x[1] for x in ob}
        shp = pa & pb
        GM.append(dict(locus_Mac=a['locus'], chrom_Mac=a['chrom'], subfamily_Mac=a['subfamily'], locus_Gar=b['locus'], chrom_Gar=b['chrom'], subfamily_Gar=b['subfamily'], shared_parts=len(shp), shared_single_copy_parts=n, longest_ordered_chain=obs, shuffled_mean=nul, p_order=p))
wr(f'{OUT}/garmac_pairs.tsv', GM)
t = [g for g in GM if g['p_order'] != '']; print('Gar x Mac pairs', len(GM), 'with >= 4 shared single-copy parts', len(t), 'order kept (p <= 0.01)', sum(1 for g in t if g['p_order'] <= 0.01), 'median shared parts', np.median([g['shared_parts'] for g in GM]), flush=True)
PI = {r['part']: r for r in rd(f'{OUT}/parts.tsv')}; GMM = []
for m in MOD:
    if int(m['loci_Mac']) and int(m['loci_Gar']):
        ps = m['parts'].split(','); src = m['source_locus'][:3]; oth = 'Gar' if src == 'Mac' else 'Mac'
        ids = [x[3] for n, L in occ.items() if n in LF and LF[n]['genome'] == oth for x in L if x[1] in ps]
        GMM.append(dict(module=m['module'], bp=m['bp'], source_genome=src, loci_Mac=m['loci_Mac'], loci_Gar=m['loci_Gar'], class_Mac=m['class_Mac'], class_Gar=m['class_Gar'], identity_in_other_genome_median=round(float(np.median(ids)), 4) if ids else '',
                        RTE_body=m['RTE_body'], TE_00003409=m['TE_00003409'], insert6kb=m['insert6kb'], satellite_like=m['satellite_like'], parts=m['parts']))
wr(f'{OUT}/garmac_modules.tsv', GMM)
print('modules in both genomes', len(GMM), 'bp', sum(int(g['bp']) for g in GMM), '; with RTE label', sum(1 for g in GMM if g['RTE_body']), '; without RTE label', sum(1 for g in GMM if not g['RTE_body']), 'bp', sum(int(g['bp']) for g in GMM if not g['RTE_body']), flush=True)
