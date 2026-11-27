#!/usr/bin/env python3
"""array_axes.py (2026-11-17, round 2): every locus described on SEPARATE AXES, each class with a POSITIVE definition and a membership
score; the legacy letter (P C V I S R G) is derived from the combination only as a label for slides and the paper.

ANNOTATION LAYER; reads <dir>/loci.tsv, features.tsv, composite_units.tsv (array_architecture.py) and level5_loci.tsv (array_levels.py);
optionally <defs>/<G>/copy_variants.tsv (sampled copies only). Writes into <dir>. No class is 'the rest': a locus that meets no
definition of an axis is 'unclassified' on that axis; a locus whose best and second-best class are closer than AMBIG is 'ambiguous'.

AXIS A  satellite organisation (how the satellite runs fill the locus)
  single run      one run (an assembly gap does not split a run)
  continuous      >= 2 runs and run bp / span >= R_COLINEAR
  periodic units  >= P_MIN_UNITS composite units, >= P_MIN_REG of the unit lengths within +-P_TOL of the median, run bp / span < R_COLINEAR
  blocks          >= 2 runs, S_MAX <= run bp / span < R_COLINEAR, no regular period (fewer units or regularity below P_MIN_REG)
  scattered       >= S_MIN_RUNS runs, run bp / span < S_MAX, no regular period
AXIS B  interruptions (what lies between the runs)
  none                         no interruption (assembly gaps aside)
  insertive                    1..INS_MAX_N interruptions, each between two runs of the same family and strand that are both
                               >= INS_MIN_FLANK bp, and the interruptions do not recur as a unit
  recurrent spacer, regular    >= P_MIN_UNITS units, >= P_MIN_SAME of the interruptions hold the same oriented sequence, unit lengths regular
  recurrent spacer, uneven     same, but unit lengths not regular (block lengths vary around a constant spacer)
  heterogeneous                >= HET_MIN_N interruptions and fewer than P_MIN_SAME of them hold the same oriented sequence
AXIS C  content
  gene array                   gene-array runs >= G_MIN_SHARE of the run bp
  several families in one unit  multi-block unit (array_levels subtype mb), long-unit tandem (lu), or >= HOR_MIN_SHARE of the run bp in
                               runs of a higher-order unit (a repeated string of copies of different families; multi_family_units.py gives the
                               families, the motif and the strand relation of each family to the dominant one)
  one subfamily                one family >= ONE_FAM_MIN of the run bp and second subfamily < V_MIN_SHARE of the copy bp
  several subfamilies          one family >= ONE_FAM_MIN of the run bp and second subfamily >= V_MIN_SHARE
  mixed families               no family reaches ONE_FAM_MIN of the run bp
AXIS D  orientation
  one strand / strand switches (count; what lies at each switch: assembly gap, TE, unannotated)
MEMBERSHIP SCORE of a class = the smallest signed distance of the locus to the conditions of that class (shares in absolute units,
counts as a fraction of the threshold); positive = inside the definition. best, second best and their gap are written per axis.
LEGACY LETTER from the axes: G gene array; R single run; C continuous + one subfamily; V continuous + several subfamilies or families;
P recurrent spacer, regular; I insertive, recurrent spacer uneven, heterogeneous or blocks; S scattered.
NEW CLASS (replaces 'interrupted irregular'): single run; continuous; continuous multi-variant; composite, regular units; composite,
uneven blocks; interrupted insertive; interrupted heterogeneous; mixed families; scattered; gene array; unclassified.
MISMATCH CHECKS: (i) ambiguous loci (gap < AMBIG on any axis); (ii) class changes under the threshold sweep of array_architecture.py;
(iii) label-free grouping of the loci on the standardised measured quantities (Ward clustering, k = number of new classes; k-means
seeds for stability) against the rule classes: confusion table and adjusted Rand index; (iv) scattered loci re-tested for a
recurrent spacer or a period.
CANDIDATE CENTROMERE ELIGIBILITY (author rule 2026-11-17): a gene-array locus (content axis 'gene array': 5S rDNA, tRNA, snRNA, 45S,
miR-430) is not eligible. Per chromosome the eligible satellite locus with the most run bp inside the candidate centromere interval
(runs_of_record/<G>/centromere_check.tsv of the run, read only) is taken; the choice before and after the rule is written, with flags
for (a) no eligible locus in the interval and (b) a larger eligible satellite locus within NEAR_BP outside the interval.
MECHANISM OBSERVATIONS (no interpretation): block and spacer length dispersion, blocks counted in monomers, double / half units,
concentration of the block length modulo the monomer (insertions at the same monomer phase), order of the per-run letters and of the
sampled copy variants (in blocks or interleaved, against shuffled order).
usage: python -E -P array_axes.py <dir> [--defs V/denovo_final_2026-11-17]
"""
import os as _os5, sys as _sys5; _sys5.path.insert(0, _os5.path.dirname(_os5.path.abspath(__file__))); import sc5   # v5.0: genomes and paths from config
import sys, os, csv, argparse, collections, math, random, datetime
import numpy as np
csv.field_size_limit(1 << 30)
TH = dict(R_COLINEAR=0.80, S_MAX=0.30, P_MIN_UNITS=4, P_MIN_REG=0.70, P_MIN_SAME=0.50, S_MIN_RUNS=3, INS_MAX_N=3, INS_MIN_FLANK=5000, HET_MIN_N=4, G_MIN_SHARE=0.5, V_MIN_SHARE=0.10, ONE_FAM_MIN=0.90, AMBIG=0.05, NEAR_BP=2000000, HOR_MIN_SHARE=0.5)
def rd(p): return list(csv.DictReader(open(p, newline=''), delimiter='\t'))
def wr(path, rows, cols=None):
    if cols is None:                                                    # union of the keys, in order of first appearance (rows may differ)
        cols = []
        for r in rows:
            for k in r:
                if k not in cols: cols.append(k)
        cols = cols or ['empty']
    with open(path, 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(cols)
        for r in rows: w.writerow([r.get(c, '') for c in cols])
def f(x, d=0.0):
    try: return float(x)
    except (TypeError, ValueError): return d
def best2(sc):
    o = sorted(sc.items(), key=lambda z: -z[1]); b = o[0]; s2 = o[1] if len(o) > 1 else ('', -9.0)
    return (b[0] if b[1] >= 0 else 'unclassified'), round(b[1], 3), s2[0], round(s2[1], 3), round(b[1] - s2[1], 3)


def axes(m, l5, runs, ints, T):
    nre = int(m['n_runs_eff']); nr = int(m['n_runs']); rel = f(m['rel_span']); nu = int(m['n_units']); ureg = f(m['unit_regularity']); same = f(m['same_sequence_share']); gs = f(m['gene_share']); v2 = f(m['variant2_share']); dom = f(m['dominant_family_share'])
    cu = lambda n, t: (n - t) / t; reg = min(cu(nu, T['P_MIN_UNITS']), ureg - T['P_MIN_REG']); noreg = -reg - 1e-9
    A = {'single run': 0.5 if nre == 1 else -0.5 * (nre - 1),
         'continuous': min(rel - T['R_COLINEAR'], 0.5 if nre >= 2 else -0.5),
         'periodic units': min(reg, T['R_COLINEAR'] - rel, 0.5 if nre >= 2 else -0.5),
         'blocks': min(rel - T['S_MAX'], T['R_COLINEAR'] - rel, noreg, 0.5 if nre >= 2 else -0.5),
         'scattered': min(T['S_MAX'] - rel, noreg, cu(nre, T['S_MIN_RUNS']) if nre < T['S_MIN_RUNS'] else 0.5)}
    real = [d for d in ints if d['class'] != 'assembly_gap']; ni = len(real)
    flank_ok = [min(d['left_bp'], d['right_bp']) >= T['INS_MIN_FLANK'] and d['same_family'] and d['same_strand'] for d in real]
    rec = min(cu(nu, T['P_MIN_UNITS']), same - T['P_MIN_SAME'])
    B = {'none': 0.5 if ni == 0 else -0.5 * ni,
         'insertive': min(0.5 if 1 <= ni <= T['INS_MAX_N'] else (-0.5 if ni == 0 else -cu(ni, T['INS_MAX_N'])), (min((min(d['left_bp'], d['right_bp']) - T['INS_MIN_FLANK']) / T['INS_MIN_FLANK'] for d in real) if real else -0.5),
                          0.5 if (real and all(d['same_family'] and d['same_strand'] for d in real)) else -0.5, -rec - 1e-9),
         'recurrent spacer, regular': min(rec, ureg - T['P_MIN_REG']),
         'recurrent spacer, uneven': min(rec, T['P_MIN_REG'] - ureg - 1e-9),
         'heterogeneous': min(cu(ni, T['HET_MIN_N']) if ni < T['HET_MIN_N'] else 0.5, T['P_MIN_SAME'] - same - 1e-9)}
    st = l5.get('subtype', '')
    C = {'gene array': gs - T['G_MIN_SHARE'],
         'several families in one unit': 0.5 if st in ('mb', 'lu') else -0.5,
         'one subfamily': min(dom - T['ONE_FAM_MIN'], T['V_MIN_SHARE'] - v2 - 1e-9, T['G_MIN_SHARE'] - gs - 1e-9, 0.5 if st not in ('mb', 'lu') else -0.5),
         'several subfamilies': min(dom - T['ONE_FAM_MIN'], v2 - T['V_MIN_SHARE'], T['G_MIN_SHARE'] - gs - 1e-9, 0.5 if st not in ('mb', 'lu') else -0.5),
         'mixed families': min(T['ONE_FAM_MIN'] - dom - 1e-9, T['G_MIN_SHARE'] - gs - 1e-9, 0.5 if st not in ('mb', 'lu') else -0.5)}
    return A, B, C


def legacy(a, b, c):
    if c == 'gene array': return 'G'
    if a == 'single run': return 'R'
    if b == 'recurrent spacer, regular' and a != 'continuous': return 'P'
    if a == 'continuous': return 'C' if c == 'one subfamily' else 'V'
    if a == 'scattered' and not b.startswith('recurrent'): return 'S'
    if a in ('blocks', 'periodic units', 'scattered') or b in ('insertive', 'heterogeneous', 'recurrent spacer, uneven'): return 'I'
    return '?'


def newclass(a, b, c):
    if c == 'gene array': return 'gene array'
    if a == 'single run': return 'single run'
    if b == 'recurrent spacer, regular' and a != 'continuous': return 'composite, regular units'
    if b == 'recurrent spacer, uneven' and a != 'continuous': return 'composite, uneven blocks'
    if a == 'continuous': return 'continuous' if c == 'one subfamily' else 'continuous multi-variant'
    if b == 'insertive': return 'interrupted insertive'
    if a == 'scattered': return 'scattered'
    if c == 'mixed families': return 'mixed families'
    if b == 'heterogeneous': return 'interrupted heterogeneous'
    return 'unclassified'


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); ap.add_argument('dir'); here = os.path.dirname(os.path.abspath(__file__)); V = os.path.dirname(here)
    ap.add_argument('--defs', default=sc5.path('defs_final', '')); ap.add_argument('--func', default=sc5.path('func_root', '')); a = ap.parse_args(); D = a.dir; rng = random.Random(1)
    LOC = rd(os.path.join(D, 'loci.tsv')); L5 = {(r['genome'], r['locus_id']): r for r in rd(os.path.join(D, 'level5_loci.tsv'))} if os.path.exists(os.path.join(D, 'level5_loci.tsv')) else {}
    FE = collections.defaultdict(list)
    for x in rd(os.path.join(D, 'features.tsv')): FE[(x['genome'], x['locus_id'])].append(x)
    UN = collections.defaultdict(list)
    for u in rd(os.path.join(D, 'composite_units.tsv')): UN[(u['genome'], u['locus_id'])].append(u)
    CV = collections.defaultdict(list)
    for G in sorted({m['genome'] for m in LOC}):
        p = os.path.join(a.defs, G, 'copy_variants.tsv')
        if os.path.exists(p):
            for r in rd(p): CV[(G, r['array_id'])].append((int(r['start0']), r['variant']))
    OUT, INSR, MECH = [], [], []; CL = {}; HOR = collections.Counter(); MF = collections.defaultdict(list)
    for r in (rd(os.path.join(D, 'level1_runs.tsv')) if os.path.exists(os.path.join(D, 'level1_runs.tsv')) else []):
        if 'higher-order' in r['level1_call']: HOR[(r['genome'], r['locus_id'])] += int(r['bp'])
    for r in (rd(os.path.join(D, 'multi_family_units.tsv')) if os.path.exists(os.path.join(D, 'multi_family_units.tsv')) else []): MF[(r['genome'], r['locus_id'])].append(r)
    for G in sorted({m['genome'] for m in LOC}):
        p = __import__('satpaths').genome_fai(a.func, G)
        if os.path.exists(p): CL.update({(G, l.split('\t')[0]): int(l.split('\t')[1]) for l in open(p)})
    for m in LOC:
        k = (m['genome'], m['locus_id']); fe = sorted(FE[k], key=lambda x: int(x['order'])); co = [x for x in fe if x['level'] == 'coarse']; runs = [x for x in co if x['kind'].startswith('RUN')]; ints = []
        for i, x in enumerate(co):
            if x['kind'] != 'INT': continue
            L = co[i - 1] if i > 0 else None; R_ = co[i + 1] if i + 1 < len(co) else None
            if not (L and R_): continue
            j = fe.index(x) + 1; parts = []
            while j < len(fe) and fe[j]['level'] == 'fine': parts.append(fe[j]); j += 1
            d = dict(start0=int(x['start0']), end=int(x['end']), bp=int(x['bp']), **{'class': x['label']}, top=x['sublabel'], left_bp=int(L['bp']), right_bp=int(R_['bp']), same_family=L['sublabel'] == R_['sublabel'], same_subfamily=L['label'] == R_['label'],
                     same_strand=L['strand'] == R_['strand'], left=L, right=R_, parts=parts)
            dl = dict(q.split('=', 1) for q in L['detail'].split(';') if '=' in q); dr = dict(q.split('=', 1) for q in R_['detail'].split(';') if '=' in q); d['same_letter'] = dl.get('letter') == dr.get('letter'); d['letters'] = (dl.get('letter', ''), dr.get('letter', ''))
            d['identity'] = (dl.get('identity', ''), dr.get('identity', '')); ints.append(d)
        l5 = dict(L5.get(k, {})); hsh = HOR[k] / max(1, int(m['run_bp']))
        if hsh >= TH['HOR_MIN_SHARE'] and l5.get('subtype', '') not in ('mb', 'lu') and float(m['gene_share'] or 0) < TH['G_MIN_SHARE']: l5['subtype'] = 'mb'; l5['_hor'] = 1
        A, B, C = axes(m, l5, runs, ints, TH); mf = max(MF.get(k, []), key=lambda r: int(r['run_bp']), default=None); a_, as_, a2, a2s, ag = best2(A); b_, bs_, b2, b2s, bg = best2(B); c_, cs_, c2, c2s, cg = best2(C)
        sw = [(runs[i]['strand'], runs[i + 1]['strand'], i) for i in range(len(runs) - 1) if '.' not in (runs[i]['strand'], runs[i + 1]['strand']) and runs[i]['strand'] != runs[i + 1]['strand']]
        at = collections.Counter()
        for _, _, i in sw:
            mid = [d for d in ints if d['start0'] >= int(runs[i]['end']) and d['end'] <= int(runs[i + 1]['start0'])]; at[mid[0]['class'] if mid else 'adjacent runs'] += 1
        d_ = 'one strand' if not sw else 'strand switches'
        leg = legacy(a_, b_, c_); nc = newclass(a_, b_, c_); amb = [ax for ax, g, bcls in (('A', ag, a_), ('B', bg, b_), ('C', cg, c_)) if g < TH['AMBIG'] and bcls != 'unclassified']
        row = dict(genome=m['genome'], chrom=m['chrom'], locus_id=m['locus_id'], candidate_centromere_array=m['candidate_centromere_array'], span_bp=m['span_bp'], dominant_family=m['dominant_family'],
                   axis_A_organisation=a_, A_score=as_, A_second=a2, A_second_score=a2s, A_gap=ag, axis_B_interruptions=b_, B_score=bs_, B_second=b2, B_second_score=b2s, B_gap=bg,
                   axis_C_content=c_, C_score=cs_, C_second=c2, C_second_score=c2s, C_gap=cg, axis_D_orientation=d_, D_strand_switches=len(sw), D_at_switch=';'.join(f'{x}:{n}' for x, n in at.most_common()),
                   C_unit_run_sequence=(l5.get('modal_run_sequence', '') if (l5.get('subtype') == 'mb' and not l5.get('_hor')) else ''), C_unit_run_sequence_share=(l5.get('modal_run_sequence_share', '') if (l5.get('subtype') == 'mb' and not l5.get('_hor')) else ''),
                   C_higher_order_run_share=round(hsh, 3), C_higher_order_families=(mf['families'] if mf else ''), C_higher_order_motif=(mf['motif'] if mf else ''), C_higher_order_motif_bp=(mf['motif_bp'] if mf else ''),
                   C_families_on_opposite_strand=(mf['families_on_opposite_strand'] if mf else ''),
                   distance_to_chromosome_end_bp=(min(int(m['start0']), CL[(m['genome'], m['chrom'])] - int(m['end'])) if (m['genome'], m['chrom']) in CL else ''), unit_bp_mode=m['unit_bp_mode'],
                   new_class=nc, legacy_letter_from_axes=leg, letter_round1=m['arch_class'], letter_agrees=int(leg == m['arch_class']), subtype_levels=l5.get('subtype', ''),
                   ambiguous_axes=';'.join(amb), ambiguous=int(bool(amb)), unclassified_axes=';'.join(ax for ax, v in (('A', a_), ('B', b_), ('C', c_)) if v == 'unclassified'), sweep_stability_round1=m.get('sweep_stability', ''),
                   n_runs=m['n_runs'], n_runs_eff=m['n_runs_eff'], rel_span=m['rel_span'], n_interruptions_not_gap=sum(1 for d in ints if d['class'] != 'assembly_gap'), n_units=m['n_units'], unit_regularity=m['unit_regularity'],
                   interruption_regularity=m['interruption_regularity'], same_sequence_share=m['same_sequence_share'], gene_share=m['gene_share'], dominant_family_share=m['dominant_family_share'], variant2_share=m['variant2_share'],
                   **{'A:' + q: round(v, 3) for q, v in A.items()}, **{'B:' + q: round(v, 3) for q, v in B.items()}, **{'C:' + q: round(v, 3) for q, v in C.items()})
        OUT.append(row)
        if b_ == 'insertive':
            for d in ints:
                if d['class'] == 'assembly_gap': continue
                pc = collections.Counter()
                for q in d['parts']: pc[(q['sublabel'] or q['label']) + q['rel_strand']] += int(q['bp'])
                INSR.append(dict(genome=m['genome'], chrom=m['chrom'], locus_id=m['locus_id'], insertion_start0=d['start0'], insertion_end=d['end'], insertion_bp=d['bp'], interruption_class=d['class'], top_TE=d['top'],
                                 parts=';'.join(f'{q}:{n}' for q, n in pc.most_common(8)) or 'no annotated part', annotated_bp=sum(pc.values()), left_run_bp=d['left_bp'], right_run_bp=d['right_bp'], same_family=int(d['same_family']),
                                 same_subfamily=int(d['same_subfamily']), same_strand=int(d['same_strand']), same_main_letter=int(d['same_letter']), left_letter=d['letters'][0], right_letter=d['letters'][1], left_identity=d['identity'][0],
                                 right_identity=d['identity'][1], flanks_are_one_array=int(d['same_family'] and d['same_subfamily'] and d['same_strand'] and d['same_letter']), phase_continuity='not tested'))
        # mechanism observations
        us = [u for u in UN.get(k, []) if u['has_gap'] == '0' and int(u['interruption_bp']) > 0]; mon = max(1, int(float(m['unit_bp_mode'])))
        mo = dict(genome=m['genome'], chrom=m['chrom'], locus_id=m['locus_id'], new_class=nc, legacy_letter=leg, candidate_centromere_array=m['candidate_centromere_array'], monomer_bp=mon, n_units=len(us))
        if len(us) >= 3:
            sb = np.array([int(u['sat_bp']) for u in us], dtype=float); ib = np.array([int(u['interruption_bp']) for u in us], dtype=float); ub = np.array([int(u['unit_bp']) for u in us], dtype=float); med = float(np.median(ub))
            ph = 2 * np.pi * (sb % mon) / mon; R = float(np.abs(np.exp(1j * ph).mean())); nullR = float(np.mean([np.abs(np.exp(1j * np.array([rng.uniform(0, 2 * np.pi) for _ in sb])).mean()) for _ in range(200)]))
            mo.update(block_bp_median=int(np.median(sb)), block_bp_CV=round(float(sb.std() / sb.mean()), 3), spacer_bp_median=int(np.median(ib)), spacer_bp_CV=round(float(ib.std() / ib.mean()), 3),
                      block_CV_over_spacer_CV=round(float((sb.std() / sb.mean()) / max(1e-6, ib.std() / ib.mean())), 1), block_monomers_median=round(float(np.median(sb / mon)), 1), block_monomers_min=round(float(sb.min() / mon), 1),
                      block_monomers_max=round(float(sb.max() / mon), 1), units_about_double_modal=int(np.sum(ub >= 1.75 * med)), units_about_half_modal=int(np.sum(ub <= 0.6 * med)),
                      block_length_mod_monomer_concentration_R=round(R, 3), R_random_expectation=round(nullR, 3))
        let = [dict(q.split('=', 1) for q in x['detail'].split(';') if '=' in q).get('letter', '') for x in runs]; let = [x for x in let if x]
        def order_stat(seq):
            if len(seq) < 4 or len(set(seq)) < 2: return '', '', ''
            obs = float(np.mean([x == y for x, y in zip(seq, seq[1:])])); nul = []
            for _ in range(200): s = seq[:]; rng.shuffle(s); nul.append(np.mean([x == y for x, y in zip(s, s[1:])]))
            z = (obs - float(np.mean(nul))) / (float(np.std(nul)) or 1.0); return round(obs, 3), round(float(np.mean(nul)), 3), round(z, 2)
        o, nl, z = order_stat(let); mo.update(run_letters=len(set(let)), run_letter_same_as_next=o, run_letter_shuffled=nl, run_letter_z=z, run_letter_order=('' if o == '' else ('in blocks' if z >= 3 else ('alternating' if z <= -3 else 'no order detected'))))
        cv = [v for _, v in sorted(CV.get(k, []))]; o, nl, z = order_stat(cv)
        mo.update(sampled_copies_with_variant=len(cv), copy_variants=len(set(cv)), copy_variant_same_as_next=o, copy_variant_shuffled=nl, copy_variant_z=z, copy_variant_order=('' if o == '' else ('in blocks' if z >= 3 else ('alternating' if z <= -3 else 'interleaved, no order detected'))))
        MECH.append(mo)
    wr(os.path.join(D, 'axes_loci.tsv'), OUT); wr(os.path.join(D, 'insertive_insertions.tsv'), INSR); wr(os.path.join(D, 'mechanism_observations.tsv'), MECH)
    # counts
    CN = []
    for G in sorted({r['genome'] for r in OUT}):
        for scope, sel in (('all classified loci', [r for r in OUT if r['genome'] == G]), ('candidate centromere arrays', [r for r in OUT if r['genome'] == G and r['candidate_centromere_array'] == '1'])):
            for key in ('new_class', 'axis_A_organisation', 'axis_B_interruptions', 'axis_C_content', 'axis_D_orientation', 'legacy_letter_from_axes'):
                for v, n in collections.Counter(r[key] for r in sel).most_common(): CN.append(dict(genome=G, scope=scope, table=key, value=v, n=n))
            for v, n in collections.Counter((r['axis_A_organisation'], r['axis_B_interruptions'], r['axis_C_content'], r['axis_D_orientation'], r['new_class'], r['legacy_letter_from_axes']) for r in sel).most_common():
                CN.append(dict(genome=G, scope=scope, table='combination A | B | C | D -> new class -> legacy letter', value=' | '.join(v[:4]) + ' -> ' + v[4] + ' -> ' + v[5], n=n))
            for v, n in collections.Counter((r['letter_round1'], r['new_class']) for r in sel).most_common(): CN.append(dict(genome=G, scope=scope, table='old letter (round 1) -> new class', value=f'{v[0]} -> {v[1]}', n=n))
    wr(os.path.join(D, 'axes_counts.tsv'), CN)
    # mismatch checks
    MM = []
    for r in OUT:
        why = []
        if r['ambiguous']: why.append('best and second-best class closer than %.2f on axis %s' % (TH['AMBIG'], r['ambiguous_axes']))
        if r['unclassified_axes']: why.append('meets no definition on axis ' + r['unclassified_axes'])
        if r['sweep_stability_round1'] not in ('', '1.0'): why.append('letter changes under the threshold sweep (stability %s)' % r['sweep_stability_round1'])
        if not r['letter_agrees']: why.append('legacy letter from the axes (%s) differs from the first-rule letter (%s)' % (r['legacy_letter_from_axes'], r['letter_round1']))
        if why: MM.append(dict(genome=r['genome'], chrom=r['chrom'], locus_id=r['locus_id'], candidate_centromere_array=r['candidate_centromere_array'], new_class=r['new_class'], legacy_letter=r['legacy_letter_from_axes'], letter_round1=r['letter_round1'],
                               A=r['axis_A_organisation'], A_gap=r['A_gap'], A_second=r['A_second'], B=r['axis_B_interruptions'], B_gap=r['B_gap'], B_second=r['B_second'], C=r['axis_C_content'], C_gap=r['C_gap'], C_second=r['C_second'], reasons='; '.join(why)))
    wr(os.path.join(D, 'mismatch_check.tsv'), MM)
    from sklearn.cluster import AgglomerativeClustering, KMeans
    from sklearn.metrics import adjusted_rand_score
    X = np.array([[f(r['rel_span']), math.log10(1 + int(r['n_runs_eff'])), f(r['unit_regularity']), f(r['interruption_regularity']), f(r['same_sequence_share']), f(r['gene_share']), f(r['variant2_share']), f(r['dominant_family_share']),
                   math.log10(1 + int(r['n_units']))] for r in OUT]); X = (X - X.mean(axis=0)) / (X.std(axis=0) + 1e-9); lab = [r['new_class'] for r in OUT]; kk = len(set(lab))
    hc = AgglomerativeClustering(n_clusters=kk, linkage='ward').fit_predict(X); ari = adjusted_rand_score(lab, hc); kms = [KMeans(n_clusters=kk, n_init=10, random_state=s).fit_predict(X) for s in range(8)]
    ari_k = [adjusted_rand_score(lab, q) for q in kms]; stab = [adjusted_rand_score(kms[0], q) for q in kms[1:]]
    nul = []
    for _ in range(200): s = lab[:]; rng.shuffle(s); nul.append(adjusted_rand_score(s, hc))
    cm = collections.Counter(zip(lab, hc)); CM = [dict(new_class=c, n=sum(cm[(c, j)] for j in range(kk)), **{f'cluster_{j + 1}': cm[(c, j)] for j in range(kk)}) for c in sorted(set(lab))]
    CM.append(dict(new_class=f'ARI rule classes vs Ward clusters = {ari:.3f}; shuffled-label null {np.mean(nul):.3f} (max {np.max(nul):.3f}); ARI vs k-means (8 seeds) {np.mean(ari_k):.3f}; k-means seed stability ARI {np.mean(stab):.3f}; ARI on axis A alone {adjusted_rand_score([r["axis_A_organisation"] for r in OUT], hc):.3f}, axis B alone {adjusted_rand_score([r["axis_B_interruptions"] for r in OUT], hc):.3f}'))
    wr(os.path.join(D, 'mismatch_clusters_confusion.tsv'), CM, ['new_class', 'n'] + [f'cluster_{j + 1}' for j in range(kk)])
    Sx = [r for r in OUT if r['axis_A_organisation'] == 'scattered']; Sl = [r for r in OUT if r['letter_round1'] == 'S']
    ST = [dict(test='loci with letter S in round 1', n=len(Sl)), dict(test='of these: recurrent spacer (>= 4 units and same oriented sequence in >= 50 % of interruptions)', n=sum(1 for r in Sl if r['axis_B_interruptions'].startswith('recurrent'))),
          dict(test='of these: regular period (>= 4 units, regularity >= 0.70)', n=sum(1 for r in Sl if int(r['n_units']) >= 4 and f(r['unit_regularity']) >= 0.7)),
          dict(test='of these: fewer than 3 runs (two distant runs, not scattered: unclassified on axis A)', n=sum(1 for r in Sl if int(r['n_runs_eff']) < 3)),
          dict(test='of these: within 0.05 of the 30 % cut (ambiguous with blocks)', n=sum(1 for r in Sl if abs(f(r['rel_span']) - TH['S_MAX']) < 0.05)),
          dict(test='of these: interruptions insertive', n=sum(1 for r in Sl if r['axis_B_interruptions'] == 'insertive')),
          dict(test='scattered on axis A after the redesign', n=len(Sx)), dict(test='new class scattered', n=sum(1 for r in OUT if r['new_class'] == 'scattered'))]
    wr(os.path.join(D, 'mismatch_scattered_test.tsv'), ST)
    eligibility(D, LOC, OUT, FE); pattern_checks(D, LOC, OUT)
    wr(os.path.join(D, 'axes_thresholds.tsv'), [dict(threshold=k, value=v) for k, v in TH.items()])
    methods(D, OUT, MM, ari, float(np.mean(nul)), ST)
    print('new classes:', dict(collections.Counter((r['genome'], r['new_class']) for r in OUT if r['candidate_centromere_array'] == '1'))); print('letter agreement axes vs round 1:', sum(r['letter_agrees'] for r in OUT), 'of', len(OUT))
    print('ambiguous', sum(r['ambiguous'] for r in OUT), 'unclassified on an axis', sum(1 for r in OUT if r['unclassified_axes']), 'ARI', round(ari, 3), 'null', round(float(np.mean(nul)), 3))


def pattern_checks(D, LOC, OUT):
    """the cases of plot-inspection pattern 10: 45S rDNA loci, GarSat05 loci, S / I against the distance to the chromosome end"""
    pv = open(os.path.join(D, 'PROVENANCE.txt')).read().split('\n') if os.path.exists(os.path.join(D, 'PROVENANCE.txt')) else []
    run = next((l.split('run dir:', 1)[1].strip() for l in pv if l.startswith('run dir:')), None); R = []; M = {(m['genome'], m['locus_id']): m for m in LOC}
    cols = ['axis_A_organisation', 'axis_B_interruptions', 'axis_C_content', 'axis_D_orientation', 'new_class', 'legacy_letter_from_axes', 'letter_round1', 'n_runs_eff', 'rel_span', 'n_units', 'unit_regularity', 'same_sequence_share', 'distance_to_chromosome_end_bp', 'ambiguous_axes', 'unclassified_axes']
    for G in sorted({r['genome'] for r in OUT}):
        rd45 = []
        p = os.path.join(run, 'cat59', f'59_rDNA45S_{G}.tsv') if run else ''
        if p and os.path.exists(p): rd45 = [(x['chrom'], int(x['start0']), int(x['end'])) for x in rd(p)]
        for r in OUT:
            if r['genome'] != G: continue
            m = M[(G, r['locus_id'])]; n45 = sum(1 for c, a_, b_ in rd45 if c == r['chrom'] and a_ < int(m['end']) and b_ > int(m['start0']))
            if n45 >= 2: R.append(dict(case='45S rDNA locus (>= 2 annotated rRNA subunits inside)', genome=G, chrom=r['chrom'], locus_id=r['locus_id'], dominant_family=r['dominant_family'], **{c: r[c] for c in cols}))
            if r['dominant_family'].startswith(('GarSat05', 'MacSat05')) and r['dominant_family'].rstrip('0123456789') in ('GarSat', 'MacSat') and r['dominant_family'][6:] == '05':
                R.append(dict(case='GarSat05 / MacSat05 locus', genome=G, chrom=r['chrom'], locus_id=r['locus_id'], dominant_family=r['dominant_family'], **{c: r[c] for c in cols}))
    wr(os.path.join(D, 'pattern10_cases.tsv'), R, ['case', 'genome', 'chrom', 'locus_id', 'dominant_family'] + cols)
    E = []
    for G in sorted({r['genome'] for r in OUT}):
        for key in ('new_class', 'legacy_letter_from_axes', 'axis_A_organisation'):
            for v in sorted({r[key] for r in OUT if r['genome'] == G}):
                s_ = [r for r in OUT if r['genome'] == G and r[key] == v and r['distance_to_chromosome_end_bp'] != '']; d_ = [int(r['distance_to_chromosome_end_bp']) for r in s_]
                if s_: E.append(dict(genome=G, table=key, value=v, n_loci=len(s_), within_2Mb_of_a_chromosome_end=sum(x <= 2e6 for x in d_), share_within_2Mb=round(sum(x <= 2e6 for x in d_) / len(s_), 3), distance_median_Mb=round(float(np.median(d_)) / 1e6, 2),
                                     micro_or_mini_unit_le_60bp=sum(1 for r in s_ if int(float(r['unit_bp_mode'])) <= 60)))
    wr(os.path.join(D, 'distance_to_chromosome_end_by_class.tsv'), E)


def eligibility(D, LOC, OUT, FE):
    pv = open(os.path.join(D, 'PROVENANCE.txt')).read().split('\n') if os.path.exists(os.path.join(D, 'PROVENANCE.txt')) else []
    run = next((l.split('run dir:', 1)[1].strip() for l in pv if l.startswith('run dir:')), None)
    if not run: print('eligibility: run dir unknown, skipped'); return
    AX = {(r['genome'], r['locus_id']): r for r in OUT}; M = {(m['genome'], m['locus_id']): m for m in LOC}; E = []
    for G in sorted({m['genome'] for m in LOC}):
        p = os.path.join(run, 'runs_of_record', G, 'centromere_check.tsv')
        if not os.path.exists(p): continue
        for c in rd(p):
            lo, hi = int(c['cen_start0']), int(c['cen_end']); ch = c['chrom']; cand = []
            for k, m in M.items():
                if k[0] != G or m['chrom'] != ch: continue
                ins = sum(max(0, min(hi, int(x['end'])) - max(lo, int(x['start0']))) for x in FE[k] if x['level'] == 'coarse' and x['kind'].startswith('RUN'))
                a_, b_ = int(m['start0']), int(m['end']); dist = 0 if (a_ < hi and b_ > lo) else (lo - b_ if b_ <= lo else a_ - hi)
                cand.append(dict(k=k, m=m, ax=AX[k], inside=ins, dist=dist, elig=AX[k]['axis_C_content'] != 'gene array' and float(m['gene_share'] or 0) < TH['G_MIN_SHARE']))
            before = max((x for x in cand if x['inside'] >= 1000), key=lambda x: x['inside'], default=None); after = max((x for x in cand if x['inside'] >= 1000 and x['elig']), key=lambda x: x['inside'], default=None)
            ref = int(after['m']['run_bp']) if after else 0
            near = [x for x in cand if x['elig'] and 0 < x['dist'] <= TH['NEAR_BP'] and int(x['m']['run_bp']) > ref]; near.sort(key=lambda x: -int(x['m']['run_bp'])); big = max((x for x in cand if x['elig']), key=lambda x: int(x['m']['run_bp']), default=None)
            def d(x, pre):
                if x is None: return {pre + q: '' for q in ('locus', 'run_bp', 'run_bp_inside_interval', 'family', 'new_class', 'letter')}
                return {pre + 'locus': x['k'][1], pre + 'run_bp': x['m']['run_bp'], pre + 'run_bp_inside_interval': x['inside'], pre + 'family': x['m']['dominant_family'], pre + 'new_class': x['ax']['new_class'], pre + 'letter': x['ax']['legacy_letter_from_axes']}
            n0 = near[0] if near else None
            E.append(dict(genome=G, chrom=ch, candidate_centromere_interval=f'{lo}-{hi}', interval_bp=hi - lo, **d(before, 'before_'), **d(after, 'after_'), changed=int((before['k'] if before else None) != (after['k'] if after else None)),
                          flag_no_eligible_satellite_locus_in_interval=int(after is None), flag_larger_eligible_locus_outside=int(bool(near)), outside_locus=n0['k'][1] if n0 else '', outside_distance_bp=n0['dist'] if n0 else '',
                          outside_run_bp=n0['m']['run_bp'] if n0 else '', outside_family=n0['m']['dominant_family'] if n0 else '', outside_new_class=n0['ax']['new_class'] if n0 else '', outside_letter=n0['ax']['legacy_letter_from_axes'] if n0 else '',
                          largest_eligible_locus_on_chromosome=big['k'][1] if big else '', largest_eligible_run_bp=big['m']['run_bp'] if big else '', largest_eligible_distance_to_interval_bp=big['dist'] if big else '',
                          largest_eligible_family=big['m']['dominant_family'] if big else '', largest_is_the_candidate=int(bool(big) and bool(after) and big['k'] == after['k'])))
    wr(os.path.join(D, 'candidate_centromere_eligibility.tsv'), E)
    for G in sorted({e['genome'] for e in E}):
        v = [e for e in E if e['genome'] == G]; print('eligibility', G, 'changed', sum(e['changed'] for e in v), 'no eligible locus', [e['chrom'].split('_')[-1] for e in v if e['flag_no_eligible_satellite_locus_in_interval']],
                                                      'larger eligible locus outside', [e['chrom'].split('_')[-1] for e in v if e['flag_larger_eligible_locus_outside']], 'after-classes', dict(collections.Counter(e['after_letter'] or '-' for e in v)))


def methods(D, OUT, MM, ari, nul, ST):
    def cnt(key, val, G, cen=False): return sum(1 for r in OUT if r['genome'] == G and r[key] == val and (not cen or r['candidate_centromere_array'] == '1'))
    T = TH; L = []
    L.append('# Architecture of satellite loci: definitions (Methods text)\n')
    L.append(f'Generated {datetime.date.today()} by `array_axes.py` from the tables in `{os.path.abspath(D)}`. Counts are those of this run.\n')
    L.append('## Text\n')
    L.append('**Locus.** A satellite locus was defined as the set of catalogue runs of one candidate interval (tandem-repeat interval detected before monomer decomposition); a run is a stretch of consecutive monomer copies of one satellite family. '
             f'Loci with at least 10 kb of runs were described, together with, for each chromosome, the locus holding the most run sequence inside the candidate centromere interval (the candidate centromere array). '
             'Each locus was read along the strand of its dominant satellite family, so that the orientation of every element is given relative to the satellite.\n')
    L.append('**Composite unit.** Within a locus, a composite unit runs from the start of one run of the dominant family to the start of the next; it consists of a satellite block and of the sequence that separates it from the next block (the interruption). '
             'Two interruptions were considered to hold the same sequence when at least 10 % of the distinct 13-nucleotide words of one occurred in the reference interruption of the locus (the one of median length) in the same orientation relative to the satellite.\n')
    L.append('**Axes.** Each locus was described on four independent axes, each class being defined by measured quantities; a locus meeting no definition on an axis was left unclassified on that axis.\n')
    L.append(f'*Satellite organisation.* A locus was a **single run** when it consisted of one run (an assembly gap was not counted as a break); **continuous** when it had at least two runs that together covered at least {T["R_COLINEAR"]:.0%} of its span; '
             f'made of **periodic units** when it had at least {T["P_MIN_UNITS"]} composite units of which at least {T["P_MIN_REG"]:.0%} had a length within 25 % of the median unit length, the runs covering less than {T["R_COLINEAR"]:.0%} of the span; '
             f'made of **blocks** when its runs covered {T["S_MAX"]:.0%} to {T["R_COLINEAR"]:.0%} of the span without such a period; and **scattered** when it had at least {T["S_MIN_RUNS"]} runs covering less than {T["S_MAX"]:.0%} of the span without such a period.\n')
    L.append(f'*Interruptions.* A locus had **no interruption** when its runs were separated by assembly gaps only; **insertive** interruptions when it carried one to {T["INS_MAX_N"]} interruptions, each lying between two runs of the same family and strand of at least '
             f'{T["INS_MIN_FLANK"] / 1000:.0f} kb, that did not recur as a unit; a **recurrent spacer** when it had at least {T["P_MIN_UNITS"]} composite units and at least {T["P_MIN_SAME"]:.0%} of its interruptions held the same sequence in the same orientation '
             f'(with **regular** units when at least {T["P_MIN_REG"]:.0%} of the unit lengths lay within 25 % of the median, and **uneven** blocks otherwise); and **heterogeneous** interruptions when it had at least {T["HET_MIN_N"]} interruptions of which fewer than '
             f'{T["P_MIN_SAME"]:.0%} held the same sequence.\n')
    L.append(f'*Content.* A locus was a **gene array** when runs of tandemly repeated RNA genes (5S rRNA, tRNA, snRNA) made up at least {T["G_MIN_SHARE"]:.0%} of its run sequence; it held **several families in one unit** when its repeated unit contained blocks of two or more satellite families in a fixed order; '
             f'**one subfamily** when one family made up at least {T["ONE_FAM_MIN"]:.0%} of the run sequence and no second subfamily reached {T["V_MIN_SHARE"]:.0%} of the monomer copies; **several subfamilies** when a second subfamily of that family reached {T["V_MIN_SHARE"]:.0%}; '
             f'and **mixed families** when no family reached {T["ONE_FAM_MIN"]:.0%} of the run sequence.\n')
    L.append('*Orientation.* A locus was on **one strand** when all its runs had the same orientation and showed **strand switches** otherwise; the sequence lying at each switch was recorded.\n')
    L.append('**Architecture classes.** The classes used in the figures are combinations of the axes. **Gene array (G):** content is a gene array. **Single run (R):** organisation is a single run. **Continuous (C)** and **continuous multi-variant (V):** continuous organisation with one subfamily, or with several subfamilies or families. '
             '**Composite with regular units (P):** recurrent spacer with regular units. **Composite with uneven blocks:** recurrent spacer with uneven blocks. **Interrupted insertive:** insertive interruptions in an otherwise continuous array. '
             '**Interrupted heterogeneous:** blocks separated by interruptions that do not share a sequence. **Mixed families:** several families without a repeated unit. **Scattered (S):** scattered organisation without a recurrent spacer. '
             'The earlier class "interrupted irregular" (I) corresponds to the composite with uneven blocks, interrupted insertive, interrupted heterogeneous and mixed-family classes.\n')
    L.append(f'**Borderline and ambiguous loci.** For every class of every axis a membership score was computed as the smallest signed distance of the locus to the conditions of the class (proportions in absolute units, counts as a fraction of the threshold); '
             f'a locus was assigned the class with the highest non-negative score. Loci whose best and second-best scores on an axis differed by less than {T["AMBIG"]} were reported as ambiguous with both classes, and are flagged in the tables and figures rather than forced into one class. '
             f'Class assignments were compared with a grouping of the loci obtained without the rules (Ward clustering of the standardised measured quantities; adjusted Rand index {ari:.2f}, against {nul:.2f} for shuffled labels), and every threshold was varied one at a time to identify loci whose class depends on a single cut. '
             'Candidate centromere arrays are satellite-based candidates; none has been confirmed experimentally.\n')
    L.append('## Table\n')
    L.append('| Legacy letter | Class | Definition (axes) | Thresholds | Gar loci | Mac loci | Gar candidate centromere arrays | Mac candidate centromere arrays |')
    L.append('|---|---|---|---|---|---|---|---|')
    defs = [('R', 'single run', 'organisation: single run', 'one run'), ('C', 'continuous', 'organisation: continuous; content: one subfamily', f'runs >= {T["R_COLINEAR"]:.0%} of span; second subfamily < {T["V_MIN_SHARE"]:.0%}'),
            ('V', 'continuous multi-variant', 'organisation: continuous; content: several subfamilies or families', f'runs >= {T["R_COLINEAR"]:.0%} of span; second subfamily >= {T["V_MIN_SHARE"]:.0%} or no family >= {T["ONE_FAM_MIN"]:.0%}'),
            ('P', 'composite, regular units', 'interruptions: recurrent spacer, regular units', f'>= {T["P_MIN_UNITS"]} units; >= {T["P_MIN_SAME"]:.0%} same oriented spacer; >= {T["P_MIN_REG"]:.0%} of unit lengths within 25 % of median'),
            ('I', 'composite, uneven blocks', 'interruptions: recurrent spacer, uneven blocks', f'as P but < {T["P_MIN_REG"]:.0%} of unit lengths within 25 % of median'),
            ('I', 'interrupted insertive', 'interruptions: insertive', f'1-{T["INS_MAX_N"]} interruptions; flanking runs of one family and strand, each >= {T["INS_MIN_FLANK"] / 1000:.0f} kb; not recurrent'),
            ('I', 'interrupted heterogeneous', 'organisation: blocks; interruptions: heterogeneous', f'>= {T["HET_MIN_N"]} interruptions; < {T["P_MIN_SAME"]:.0%} same sequence; runs {T["S_MAX"]:.0%}-{T["R_COLINEAR"]:.0%} of span'),
            ('I', 'mixed families', 'content: mixed families, no repeated unit', f'no family >= {T["ONE_FAM_MIN"]:.0%} of run sequence'),
            ('S', 'scattered', 'organisation: scattered; no recurrent spacer', f'>= {T["S_MIN_RUNS"]} runs; runs < {T["S_MAX"]:.0%} of span'), ('G', 'gene array', 'content: gene array', f'gene-array runs >= {T["G_MIN_SHARE"]:.0%} of run sequence'),
            ('-', 'unclassified', 'meets no definition on at least one axis and none of the classes above', '')]
    for let, c, d, t in defs: L.append(f"| {let} | {c} | {d} | {t} | {cnt('new_class', c, 'Gar')} | {cnt('new_class', c, 'Mac')} | {cnt('new_class', c, 'Gar', True)} | {cnt('new_class', c, 'Mac', True)} |")
    L.append(f"\nAmbiguous on at least one axis: {sum(r['ambiguous'] for r in OUT)} of {len(OUT)} loci ({sum(1 for r in OUT if r['ambiguous'] and r['candidate_centromere_array'] == '1')} candidate centromere arrays). "
             f"Loci listed in `mismatch_check.tsv`: {len(MM)}.\n")
    open(os.path.join(D, 'METHODS_architecture_classes.md'), 'w', encoding='utf-8').write('\n'.join(L) + '\n')


if __name__ == '__main__':
    main()
