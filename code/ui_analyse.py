#!/usr/bin/env python3
"""ui_analyse.py (2026-11-21): classes, sequence groups, dominant-edge audit and background comparison for the incompletely
characterised interruption nodes (input: work/ui_seqs_2026-11-21.tsv + work/ui_links_2026-11-21.tsv from ui_measure.py).
Read-only audit; SatChain v4.9 results provisional pending v4.9b; no biological family is assigned.

Per-sequence class (first rule that applies; thresholds stated in the SUMMARY):
  E_element         provisional E-element copies cover >= 0.5 of the interruption
  missed_tandem     1-6 bp primitive tandem share >= 0.6, OR period scan match >= 0.75 with >= 3 copies (>= 12 bp),
                    OR identity to the adjacent satellite run >= 0.8 (>= 50 bp), OR catalogue runs of another family cover >= 0.5,
                    OR independent-detector stretches (>= 300 bp) that lie >= 50 % inside the interruption ('own' stretches; stretches
                    spanning the whole array are not evidence) cover >= 0.5 with a period that is not the flanking unit (+-10 %)
  TE_derived_cand   TE cover >= 0.2 (FOCUS / BG-int: the graph's intrinsic-label-filtered TE_frac; BG-local: raw EDTA cover),
                    OR a 'TEsim' link (>= 80 % identity contained in a TE_insertion / missed_TE_54 interruption)
  compound_junction >= 100 bp and (E-element copies cover 0.05-0.5, i.e. an E copy joined to other sequence, OR >= 2 partial layers:
                    E cover >= 0.1, tandem (primitive / own detector / catalogue) >= 0.2, TE >= 0.05)
  TE evidence is discounted when the TE family is microsatellite-like (work/ui_te_profile_2026-11-21.tsv: median 1-6 bp primitive share
  of its genome-wide copies >= 0.5; e.g. Mac TE_00002102, Gar TE_00001588 = EDTA 'LTR/unknown' calls on AC repeats).
  unresolved        none of these (split short < 50 bp / longer)
Groups: centroid clusters (NW identity >= 0.8 over the longer sequence, longest sequence = centroid; < 20 bp: identical sequence only)
of REAL sequences (FOCUS + BG-int; TEsim links excluded); independent loci = member
positions on different chromosomes or > 10 kb apart. Backgrounds: BG-local (same-length windows 5-50 kb outside the locus), BG-int
(other interruption categories; composition-matched subset: length within x0.67-1.5, dinucleotide entropy +-0.3, GC +-0.08),
NEG-shuf (dinucleotide-shuffled FOCUS sequences).
Outputs: GROUPS_unknown_interruptions_2026-11-21.tsv (compact), INTERRUPTIONS_unknown_interruptions_2026-11-21.tsv,
EDGES_unknown_interruptions_2026-11-21.tsv, BACKGROUND_unknown_interruptions_2026-11-21.tsv, SUMMARY_unknown_interruptions_2026-11-21.txt
usage: python -E -P ui_analyse.py
"""
import os, sys, csv, gzip, collections, math, statistics as st
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from ui_measure import IV, cov
import edlib
from satutils.seq import rc
from scipy.stats import binomtest, fisher_exact
csv.field_size_limit(1 << 30)
OUT = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18/extras/unknown_interruptions_2026-11-21'; DATE = '2026-11-21'; TAG = f'unknown_interruptions_{DATE}'
EXT = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18/extras'
ARCH = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18/architecture_v49'
def rd(p): return list(csv.DictReader(open(p, newline=''), delimiter='\t'))
def f(x, d=0.0):
    try: return float(x)
    except (TypeError, ValueError): return d
def fam(label): return label.split('.')[0] if label else ''
def famclass(label):
    F = fam(label)
    if not F: return 'none'
    if 'Micro_AC' in F: return 'Micro_AC'
    if 'LowC_AC' in F: return 'LowC_AC'
    return 'other satellite / array'


MSLIKE = set()
def classify(x, tesim):
    L = int(x['bp']); te = f(x['EDTA_cover']) if x['set'] == 'BG-local' else f(x['TE_frac_graph']) if x['set'] != 'NEG-shuf' else 0.0
    if (x['te_id'] if x['set'] != 'BG-local' else x['EDTA_top_family']) in MSLIKE: te = 0.0   # EDTA family that is itself an AC/AG microsatellite
    unit = f(x['left_unit_bp']) or f(x['right_unit_bp'])
    det_other = f(x.get('detector_own_cover')) >= 0.5 and not any(unit and abs(f(p) - unit) <= 0.1 * unit for p in x['detector_own_period'].split(',') if p)
    if f(x['E_cover']) >= 0.5: return 'E_element', 'E cover %.2f' % f(x['E_cover'])
    why = []
    if f(x['prim1_6_share']) >= 0.6: why.append(f"primitive {x['prim_motif']} {f(x['prim1_6_share']):.2f}")
    if f(x['period_match']) >= 0.75 and f(x['period_copies']) >= 3 and L >= 12: why.append(f"period {x['period_bp']} bp match {f(x['period_match']):.2f}")
    if x['flank_identity'] != '' and f(x['flank_identity']) >= 0.8: why.append(f"flank identity {f(x['flank_identity']):.2f}")
    if f(x['catalogue_cover']) >= 0.5: why.append(f"catalogue run {x['catalogue_families']}")
    if det_other: why.append(f"detector period {x['detector_period']}")
    if why: return 'missed_tandem', '; '.join(why)
    if te >= 0.2: return 'TE_derived_cand', f'TE cover {te:.2f}'
    if x['uid'] in tesim: return 'TE_derived_cand', f"similar to TE interruption {tesim[x['uid']]}"
    parts = (f(x['E_cover']) >= 0.1) + (max(f(x['prim1_6_share']), f(x.get('detector_own_cover')), f(x['catalogue_cover'])) >= 0.2) + (te >= 0.05)
    if L >= 100 and (parts >= 2 or 0.05 <= f(x['E_cover']) < 0.5): return 'compound_junction', f"E {f(x['E_cover']):.2f} / tandem {max(f(x['prim1_6_share']), f(x.get('detector_own_cover')), f(x['catalogue_cover'])):.2f} / TE {te:.2f}"
    return ('unresolved_short' if L < 50 else 'unresolved'), ''


def indep(pos):
    n = 0; last = None
    for c, p in sorted(pos):
        if last is None or c != last[0] or p - last[1] > 10000: n += 1
        last = (c, p)
    return n


def main():
    for r in rd(f'{OUT}/work/ui_te_profile_{DATE}.tsv'):
        if f(r['prim1_6_share_median']) >= 0.5: MSLIKE.add(r['te_family'])
    S = rd(f'{OUT}/work/ui_seqs_{DATE}.tsv'); LK = rd(f'{OUT}/work/ui_links_{DATE}.tsv'); U = {x['uid']: x for x in S}
    det = {}
    for G in ('Gar', 'Mac'):
        iv = IV()
        for r in csv.DictReader(gzip.open(f'{EXT}/underdetected_2026-11-20/detector_scan_{G}.tsv.gz', 'rt'), delimiter=chr(9)):
            iv.add(r['chrom'], int(r['start']), int(r['end']), r['period_bp'])
        det[G] = iv.build()
    for x in S:
        x['detector_own_cover'] = ''; x['detector_own_period'] = ''
        if x['set'] == 'NEG-shuf': continue
        a, b = int(x['start0']), int(x['end'])
        h = [y for y in det[x['genome']].q(x['chrom'], a, b) if min(b, y[1]) - max(a, y[0]) >= 0.5 * (y[1] - y[0])]
        x['detector_own_cover'] = round(cov(h, a, b) / max(1, b - a), 3); x['detector_own_period'] = ','.join(sorted({y[2] for y in h}))
    tesim = {l['uid_a']: U[l['uid_b']]['int_label'] + '|' + U[l['uid_b']]['te_id'] for l in LK if l['how'] == 'TEsim'}
    for x in S:
        x['class'], x['class_evidence'] = classify(x, tesim); x['te_label_microsatellite_like'] = int(x['te_id'] in MSLIKE)
    # groups per set
    # centroid clustering (no single-linkage chaining): longest first; a sequence joins the best centroid among its ui_measure link
    # partners with edlib NW identity >= 0.8 over the LONGER sequence (both strands); > 5 kb pairs keep the k-mer containment link;
    # sequences < 20 bp group only by identical sequence (either strand).
    adj = collections.defaultdict(set)
    for l in LK:
        if l['how'] != 'TEsim': adj[l['uid_a']].add(l['uid_b']); adj[l['uid_b']].add(l['uid_a'])
    cent = {}; par = {}
    def nw(a, b):
        k = int(0.2 * max(len(a), len(b))); best = -1
        for x in (a, rc(a)):
            r = edlib.align(x, b, mode='NW', task='distance', k=k)
            if r['editDistance'] >= 0 and (best < 0 or r['editDistance'] < best): best = r['editDistance']
        return 1 - best / max(len(a), len(b)) if best >= 0 else 0.0
    exact = {}
    for x in sorted(S, key=lambda y: (-len(y['seq']), y['uid'])):
        u = x['uid']; sq_ = x['seq']
        if len(sq_) < 20:
            key = (x['genome'], x['set'] if x['set'] in ('NEG-shuf', 'BG-local') else 'REAL', min(sq_, rc(sq_)))
            par[u] = exact.setdefault(key, u); continue
        best = (0.0, None)
        for v in adj.get(u, ()):
            if v not in cent: continue
            sv = U[v]['seq']
            idt = 1.0 if (len(sq_) > 5000 and len(sv) > 5000) else nw(sq_, sv)
            if idt >= 0.8 and idt > best[0]: best = (idt, v)
        if best[1]: par[u] = best[1]
        else: par[u] = u; cent[u] = True
    def find(a): return par.get(a, a)
    comp = collections.defaultdict(list)
    for x in S: comp[find(x['uid'])].append(x)
    pos = lambda x: (x['chrom'], int(x['start0'])) if x['set'] != 'NEG-shuf' else (x['chrom'], int(x['source'].split(':')[-1]))
    gid = {}; groups = []
    for G in ('Gar', 'Mac'):
        cs = [m for m in comp.values() if m[0]['genome'] == G and any(y['set'] == 'FOCUS' for y in m) and len(m) >= 2]
        cs.sort(key=lambda m: (-indep([pos(y) for y in m]), -len(m)))
        for k, m in enumerate(cs, 1):
            g = f'{G}_UG{k:03d}'
            for y in m: gid[y['uid']] = g
            groups.append((g, m))
    for x in S: x['group'] = gid.get(x['uid'], '')
    # recurrence stats per set: share of sequences in components with >= 2 independent loci (same set only)
    rec = {}
    for G in ('Gar', 'Mac'):
        for sname, keep in (('FOCUS', {'FOCUS'}), ('BG-int', {'BG-int'}), ('BG-local', {'BG-local'}), ('NEG-shuf', {'NEG-shuf'})):
            xs = [x for x in S if x['genome'] == G and x['set'] in keep and 50 <= int(x['bp']) <= 5000]
            c2 = collections.defaultdict(list)
            for x in xs: c2[find(x['uid'])].append(x)
            n2 = sum(len(m) for m in c2.values() if indep([pos(y) for y in m]) >= 2)
            n3 = sum(len(m) for m in c2.values() if indep([pos(y) for y in m]) >= 3)
            big = max((indep([pos(y) for y in m]) for m in c2.values()), default=0)
            rec[(G, sname)] = (len(xs), n2, n3, big)
    # ---- group table
    GR = []
    for g, m in groups:
        fo = [y for y in m if y['set'] == 'FOCUS']; G = m[0]['genome']
        fl = collections.Counter(); flc = collections.Counter()
        for y in m:
            for side in ('left', 'right'):
                if y[f'{side}_run_label']: fl[fam(y[f'{side}_run_label'])] += 1; flc[famclass(y[f'{side}_run_label'])] += 1
        cls = collections.Counter(y['class'] for y in fo); lens = sorted(int(y['bp']) for y in m)
        rep = sorted(fo, key=lambda y: abs(int(y['bp']) - st.median(lens)))[0]
        same_array = sum(1 for y in m if y['left_array'] and y['left_array'] == y['right_array'])
        loci = {y['locus_id'] for y in m}
        GR.append(dict(group=g, genome=G, members=len(m), focus_members=len(fo), focus_categories=';'.join(f'{k}:{v}' for k, v in collections.Counter(y['category'] for y in fo).most_common()),
                       bg_members=';'.join(f'{k}:{v}' for k, v in collections.Counter(y['category'] for y in m if y['set'] == 'BG-int').most_common(4)),
                       n_loci=len(loci), n_chrom=len({y['chrom'] for y in m}), independent_loci_10kb=indep([pos(y) for y in m]),
                       len_median=int(st.median(lens)), len_range=f'{lens[0]}-{lens[-1]}', class_focus=cls.most_common(1)[0][0], class_focus_counts=';'.join(f'{k}:{v}' for k, v in cls.most_common()),
                       primitive_motif=collections.Counter(y['prim_motif'] for y in m).most_common(1)[0][0], prim1_6_share_median=round(st.median(f(y['prim1_6_share']) for y in m), 2),
                       dient_mean_median=round(st.median(f(y['dient_mean']) for y in m), 2), GC_median=round(st.median(f(y['GC']) for y in m), 2),
                       E_cover_median=round(st.median(f(y['E_cover']) for y in m), 2), E_top=collections.Counter(y['E_top'] for y in m if y['E_top']).most_common(1)[0][0] if any(y['E_top'] for y in m) else '',
                       TE_frac_median=round(st.median(f(y['TE_frac_graph']) for y in m), 2), EDTA_top=collections.Counter(y['EDTA_top_family'] for y in m if y['EDTA_top_family']).most_common(1)[0][0] if any(y['EDTA_top_family'] for y in m) else '',
                       flank_classes=';'.join(f'{k}:{v}' for k, v in flc.most_common()), flank_families_top=';'.join(f'{k}:{v}' for k, v in fl.most_common(3)),
                       both_sides_same_array=same_array, representative=rep['uid'], representative_locus=f"{rep['chrom']}:{rep['start0']}-{rep['end']}",
                       representative_seq=rep['seq'][:120] + ('...' if len(rep['seq']) > 120 else '')))
    # ---- background tests for the dominant groups (>= 3 independent loci)
    BG = []
    allint = [x for x in S if x['set'] in ('FOCUS', 'BG-int')]
    for gr in GR:
        if gr['independent_loci_10kb'] < 3: continue
        G = gr['genome']; m = [x for x in S if x['group'] == gr['group'] and x['set'] in ('FOCUS', 'BG-int')]
        topF = gr['flank_classes'].split(';')[0].split(':')[0]
        obs = sum(1 for y in m if topF in (famclass(y['left_run_label']), famclass(y['right_run_label'])))
        base = [x for x in allint if x['genome'] == G and x['group'] != gr['group']]
        p_adj = sum(1 for y in base if topF in (famclass(y['left_run_label']), famclass(y['right_run_label']))) / len(base)
        Lm = st.median(int(y['bp']) for y in m); Em = st.median(f(y['dient_mean']) for y in m); Gm = st.median(f(y['GC']) for y in m)
        mat = [y for y in base if 0.67 * Lm <= int(y['bp']) <= 1.5 * Lm and abs(f(y['dient_mean']) - Em) <= 0.3 and abs(f(y['GC']) - Gm) <= 0.08]
        p_mat = sum(1 for y in mat if topF in (famclass(y['left_run_label']), famclass(y['right_run_label']))) / len(mat) if mat else float('nan')
        # recurrence of composition-matched background: share of matched sequences in components with >= 3 independent loci
        mrec = [indep([pos(z) for z in comp[find(y['uid'])]]) >= 3 for y in mat]
        neg = [x for x in S if x['set'] == 'NEG-shuf' and x['genome'] == G and 0.67 * Lm <= int(x['bp']) <= 1.5 * Lm and abs(f(x['dient_mean']) - Em) <= 0.3]
        nrec = [indep([pos(z) for z in comp[find(y['uid'])]]) >= 3 for y in neg]
        BG.append(dict(group=gr['group'], genome=G, members=len(m), independent_loci_10kb=gr['independent_loci_10kb'], top_flank_class=topF,
                       observed_share_flank=round(obs / len(m), 3), adjacency_baseline_share=round(p_adj, 3),
                       p_vs_adjacency=f'{binomtest(obs, len(m), max(min(p_adj, 1 - 1e-9), 1e-9), alternative="greater").pvalue:.2g}',
                       matched_n=len(mat), matched_share_flank=round(p_mat, 3) if mat else '',
                       p_vs_matched=f'{binomtest(obs, len(m), max(min(p_mat, 1 - 1e-9), 1e-9), alternative="greater").pvalue:.2g}' if mat else '',
                       matched_share_in_recurring_3loci=round(sum(mrec) / len(mrec), 3) if mrec else '',
                       NEG_shuf_matched_n=len(neg), NEG_shuf_share_in_recurring_3loci=round(sum(nrec) / len(nrec), 3) if nrec else ''))
    # ---- recurrence of E elements (E_element class, grouped by the top E element)
    ER = []
    for G in ('Gar', 'Mac'):
        byE = collections.defaultdict(list)
        for x in S:
            if x['genome'] == G and x['set'] == 'FOCUS' and x['class'] in ('E_element', 'compound_junction') and x['E_top']: byE[(x['E_top'], x['class'])].append(x)
        for (e, c), xs in sorted(byE.items(), key=lambda kv: -len(kv[1])):
            fl = collections.Counter(famclass(y[f'{sd}_run_label']) for y in xs for sd in ('left', 'right') if y[f'{sd}_run_label'])
            ER.append(dict(genome=G, E_element=e, class_=c, interruptions=len(xs), loci=len({y['locus_id'] for y in xs}), chromosomes=len({y['chrom'] for y in xs}),
                           independent_loci_10kb=indep([pos(y) for y in xs]), len_median=st.median(int(y['bp']) for y in xs),
                           categories=';'.join(f'{k}:{v}' for k, v in collections.Counter(y['category'] for y in xs).most_common()),
                           flank_classes=';'.join(f'{k}:{v}' for k, v in fl.most_common())))
    W0 = open(f'{OUT}/work/ui_E_recurrence_{DATE}.tsv', 'w'); W0.write(chr(9).join(ER[0]) + chr(10)); [W0.write(chr(9).join(str(v) for v in r.values()) + chr(10)) for r in ER]; W0.close()
    # ---- dominant edges (graph genome-wide scope) touching the focus nodes
    E = [r for r in rd(f'{ARCH}/assoc_edges_coarse.tsv') if r['scope'] == 'all']
    isf = lambda n: n.startswith('unannotated|') or n in ('other:intron|none', 'other:exon_CDS|none')
    ED = []
    for G in ('Gar', 'Mac'):
        es = sorted([r for r in E if r['genome'] == G and (isf(r['from_feature']) or isf(r['to_feature']))], key=lambda r: -int(r['observed']))[:8]
        for r in es:
            fwd = isf(r['to_feature']); node = (r['to_feature'] + r['to_strand']) if fwd else (r['from_feature'] + r['from_strand'])
            other = (r['from_feature'] + r['from_strand']) if fwd else (r['to_feature'] + r['to_strand'])
            occ = [x for x in S if x['genome'] == G and x['set'] in ('FOCUS', 'BG-int') and x['node_oriented'] == node and (x['prev_token'] if fwd else x['next_token']) == other]
            far = [x['next_token'] if fwd else x['prev_token'] for x in occ]
            loc = collections.Counter(x['locus_id'] for x in occ); cls = collections.Counter(x['class'] for x in occ)
            ED.append(dict(genome=G, edge=r['edge'], observed_graph=r['observed'], recovered=len(occ), z_order=r['z_order'], z_strand=r['z_strand'], over_represented=r['over_represented'],
                           n_loci=len(loc), top_locus_share=round(loc.most_common(1)[0][1] / len(occ), 2) if occ else '', independent_loci_10kb=indep([pos(x) for x in occ]),
                           other_side_same_token=sum(1 for x, y in zip(occ, far) if y == other), other_side_flipped=sum(1 for x, y in zip(occ, far) if y[:-1] == other[:-1] and y[-1] != other[-1]),
                           both_sides_same_array=sum(1 for x in occ if x['left_array'] and x['left_array'] == x['right_array']),
                           distance_bp_median=int(st.median(int(x['bp']) for x in occ)) if occ else '', distance_bp_IQR=(lambda v: f'{v[len(v) // 4]}-{v[3 * len(v) // 4]}')(sorted(int(x['bp']) for x in occ)) if occ else '',
                           classes=';'.join(f'{k}:{v}' for k, v in cls.most_common()), groups_top=';'.join(f'{k}:{v}' for k, v in collections.Counter(x['group'] or 'singleton' for x in occ).most_common(3))))
    # ---- class shares per category and set
    CS = collections.Counter((x['genome'], x['set'] if x['set'] != 'FOCUS' else x['category'], x['class']) for x in S if x['set'] != 'BG-int' or True)
    W = lambda name, rows, cols: (lambda fh: (fh.write('\t'.join(cols) + '\n'), [fh.write('\t'.join(str(r.get(c, '')) for c in cols) + '\n') for r in rows], fh.close()))(open(f'{OUT}/{name}_{TAG}.tsv', 'w', newline=''))
    W('GROUPS', GR, list(GR[0].keys()))
    icol = ['uid', 'set', 'category', 'te_id', 'genome', 'locus_id', 'chrom', 'start0', 'end', 'bp', 'source', 'arch_class', 'node_oriented', 'prev_token', 'next_token', 'left_run_label', 'left_run_strand',
            'right_run_label', 'right_run_strand', 'left_array', 'right_array', 'class', 'class_evidence', 'te_label_microsatellite_like', 'group', 'GC', 'dient_mean', 'dient_min', 'prim1_6_share', 'prim_motif', 'period_bp',
            'period_match', 'flank_identity', 'TE_frac_graph', 'EDTA_cover', 'EDTA_top_family', 'E_cover', 'E_copies', 'E_top', 'detector_cover', 'detector_period', 'detector_own_cover', 'detector_own_period', 'catalogue_cover', 'seq']
    W('INTERRUPTIONS', [x for x in S if x['set'] in ('FOCUS', 'BG-local', 'NEG-shuf')], icol)
    W('EDGES', ED, list(ED[0].keys()))
    W('BACKGROUND', BG, list(BG[0].keys()) if BG else ['group'])
    cats = ['unannotated|none', 'unannotated|TE', 'other:intron|none', 'other:exon_CDS|none', 'BG-local', 'NEG-shuf', 'BG-int']
    classes = ['E_element', 'missed_tandem', 'TE_derived_cand', 'compound_junction', 'unresolved', 'unresolved_short']
    with open(f'{OUT}/work/ui_class_shares_{DATE}.tsv', 'w') as fh:
        fh.write('genome\tset_or_category\tn\t' + '\t'.join(classes) + '\n')
        for G in ('Gar', 'Mac'):
            for c in cats:
                n = sum(CS[(G, c, k)] for k in classes)
                fh.write(f'{G}\t{c}\t{n}\t' + '\t'.join(str(CS[(G, c, k)]) for k in classes) + '\n')
    with open(f'{OUT}/work/ui_recurrence_{DATE}.tsv', 'w') as fh:
        fh.write('genome\tset\tn_50bp_to_5kb\tin_groups_2plus_loci\tin_groups_3plus_loci\tlargest_group_loci\n')
        for k, v in rec.items(): fh.write('\t'.join(map(str, k + v)) + '\n')
    print(open(f'{OUT}/work/ui_class_shares_{DATE}.tsv').read()); print(open(f'{OUT}/work/ui_recurrence_{DATE}.tsv').read())


if __name__ == '__main__':
    main()
