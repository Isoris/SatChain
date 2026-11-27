"""c4_catalogue.py (2026-11-21, compounds_v4 step 8): calibrated compound-architecture catalogue, Gar and Mac.
Describes architecture only ("short-motif-dominated tandem arrays contain recurring, distinguishable sequence elements organised into
variable-length modules; the module architecture can be conserved even when element counts and intervening microsatellite tracts
differ"); no mechanism is inferred.
Rows = every v4 block of class 'compound'. Inputs: compounds_v4 tables, calibration/real_calibrated.tsv, sweep/block_stability.tsv,
guided/summary.tsv. Criteria (written to README.txt and to the header of every table):
 order_pass    = raw P of the order test <= the calibrated cut of the genome (joint order test, else the per-element order test);
                 calibrated cut = largest P (<= 0.05) with <= 5 % of NEG- tests positive, RECOMPUTED on every run by c4_calib_summary.py
                 (values of this run: calibration/calibration.tsv, column calibrated_cut_rawP); the pass flag of each block is read
                 from calibration/real_calibrated.tsv (column order_pass)
 variant_pass  = raw P of the variant-position test <= its calibrated cut of this run (calibration.tsv; column variant_pass of
                 real_calibrated.tsv); joint, else per-element. NEG- rates of the combined order AND variant rule: calibration.tsv.
                 The stricter BH version of the calibrated P is in the q_*_calibrated columns, not used for the class
 stable        = sweep stability score >= 0.8 (no split and modules kept in >= 8 of 10 junction-rule settings)
 guided_agree  = guided method: boundary recall >= 0.8 AND precision >= 0.8 (+- 10 bp) when the block has module boundaries, and
                 element-copy recall >= 0.8
 CONFIRMED  = order_pass AND variant_pass AND stable AND guided_agree
 CANDIDATE  = not CONFIRMED, and (order_pass OR variant_pass, or >= 2 recurring-junction boundaries that are stable and guided-agreeing)
 UNRESOLVED = the rest (no passing calibrated test and no stable, guided-confirmed junction modules; includes untested blocks)
Modules: junction modules (recurring junctions) when the block has them, else the joint-anchor cut, else the per-element anchor cut
(tests table), else one module.
Element order = tokens (consecutive copies of one element collapsed, xN) per module, modules separated by ' | ' (first 12 modules).
Tract lengths = (motif)n bp between consecutive element copies, in motif units (min-median-max).
Outputs extras/compounds_v4/catalogue/{Gar,Mac,combined}_{CONFIRMED,CANDIDATE,UNRESOLVED}.tsv, catalogue_all.tsv, counts.tsv,
README.txt. usage: c4_catalogue.py (no arguments)"""
import os as _os5, sys as _sys5; _sys5.path.insert(0, _os5.path.dirname(_os5.path.abspath(__file__))); import sc5   # v5.0: genomes and paths from config
import sys, os, collections, statistics as st
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import c4_common as C
OUT = f'{C.C4}/catalogue'; os.makedirs(OUT, exist_ok=True)
CRIT = __doc__[__doc__.index(' order_pass'):__doc__.index('Modules:')].rstrip()
fl = lambda x: float(x) if x not in ('', None) else float('nan')
cal = {(r['genome'], r['motif'], r['block']): r for r in C.io.rows(f'{C.C4}/calibration/real_calibrated.tsv')} if os.path.exists(f'{C.C4}/calibration/real_calibrated.tsv') else {}
stb = {(r['genome'], r['motif'], r['block']): r for r in C.io.rows(f'{C.C4}/sweep/block_stability.tsv')} if os.path.exists(f'{C.C4}/sweep/block_stability.tsv') else {}
gsum = C.io.rows(f'{C.C4}/guided/summary.tsv') if os.path.exists(f'{C.C4}/guided/summary.tsv') else []
H = ['genome', 'motif', 'block', 'chrom', 'start0', 'end', 'length_bp', 'primitive_motif', 'module_source', 'modules', 'module_boundaries', 'module_lengths_bp', 'elements_v4', 'element_order', 'copy_number_range_per_element_across_modules',
     'tract_length_units_min_median_max', 'order_test', 'P_order', 'q_order_calibrated', 'variant_test', 'P_variant', 'q_variant_calibrated', 'stability_score', 'guided_locus', 'guided_boundary_recall', 'guided_boundary_precision', 'guided_element_recall',
     'order_pass', 'variant_pass', 'stable', 'guided_agree', 'class', 'reasons']
ALL = []
for G in sc5.genomes():
    if not os.path.exists(f'{C.C4}/{G}_compounds.tsv'): continue
    T = C.load(G, C.C4)
    cop = collections.defaultdict(list)
    for r in T['element_copies']: cop[(r['motif'], r['block'])].append(r)
    jun = collections.defaultdict(list)
    for r in T['module_boundaries']: jun[(r['motif'], r['block'])].append(int(r['start0']))
    tst = {(t['motif'], t['block']): t for t in T['tests']}
    gl = [g for g in gsum if g['genome'] == G]
    for b in T['compounds']:
        if b['class'] != 'compound': continue
        key = (b['motif'], b['block']); a0, a1 = int(b['start0']), int(b['end']); p = len(b['motif'])
        cs = sorted(cop.get(key, []), key=lambda r: int(r['start0'])); n = collections.Counter(r['element'] for r in cs); cs = [r for r in cs if n[r['element']] >= 2]
        t = tst.get(key, {}); js = sorted(jun.get(key, []))
        if js: src, cutpos = 'junction', js
        elif t.get('joint_anchor'):
            anc = f"{G}_{b['motif']}_{t['joint_anchor']}"; cutpos = []; prev = None
            cand = {f"{G}_{b['motif']}_{c.split(':')[0]}" for c in t['joint_candidates_element:copies_in_block:genome_wide_status'].split(';')}
            for r in cs:
                if r['element'] not in cand: continue
                if r['element'] == anc and prev != anc: cutpos.append(int(r['start0']))
                prev = r['element']
            src = 'joint anchor cut'
        elif t.get('anchor'):                                           # per-element order test only: its anchor cut (elements above chance)
            anc = f"{G}_{b['motif']}_{t['anchor']}"; cutpos = []; prev = None
            for r in cs:
                if T['el'].get(r['element'], {}).get('status') != 'element': continue
                if r['element'] == anc and prev != anc: cutpos.append(int(r['start0']))
                prev = r['element']
            src = 'per-element anchor cut'
        else: src, cutpos = 'none', []
        edges = sorted(set([a0] + cutpos + [a1]))                       # junction starts or anchor-token starts; a piece before the first cut = leading module
        mods = [[r for r in cs if edges[k] <= int(r['start0']) < edges[k + 1]] for k in range(len(edges) - 1)]
        mods = [m for m in mods if m] or [cs]
        def toks(m):
            out = []
            for r in m:
                e = r['element'].split('_')[-1]
                if out and out[-1][0] == e: out[-1][1] += 1
                else: out.append([e, 1])
            return ' '.join(f'{e}x{k}' if k > 1 else e for e, k in out)
        order = ' | '.join(toks(m) for m in mods[:12]) + (' | ...' if len(mods) > 12 else '')
        els = sorted(n, key=lambda e: -n[e]); els = [e for e in els if n[e] >= 2]
        cnr = '; '.join(f"{e.split('_')[-1]}:{min(sum(1 for r in m if r['element'] == e) for m in mods)}-{max(sum(1 for r in m if r['element'] == e) for m in mods)}" for e in els) if len(mods) > 1 else '; '.join(f"{e.split('_')[-1]}:{n[e]}" for e in els)
        gaps = [(int(y['start0']) - int(x['end'])) / p for x, y in zip(cs, cs[1:]) if int(y['start0']) >= int(x['end'])]
        tr = f'{min(gaps):.0f}-{st.median(gaps):.0f}-{max(gaps):.0f}' if gaps else ''
        c = cal.get((G, b['motif'], b['block']), {}); s_ = stb.get((G, b['motif'], b['block']), {})
        g = next((x for x in gl if x['motif'] == b['motif'] and x['chrom'] == b['chrom'] and int(x['start0']) <= a0 + 5 and int(x['end']) >= a1 - 5), None) or \
            next((x for x in gl if x['motif'] == b['motif'] and x['chrom'] == b['chrom'] and int(x['start0']) < a1 and int(x['end']) > a0 and x['role'].startswith('priority')), None)
        qo, qv = fl(c.get('q_order_calibrated')), fl(c.get('q_variant_calibrated')); sc = fl(s_.get('stability_score'))
        op, vp, sb = c.get('order_pass') == 'yes', c.get('variant_pass') == 'yes', sc == sc and sc >= 0.8
        if g:
            br, bp, er = fl(g['boundary_recall']), fl(g['boundary_precision']), fl(g['element_recall'])
            ga = (g['boundary_source'] == 'none' or (br == br and br >= 0.8 and bp == bp and bp >= 0.8)) and (er != er or er >= 0.8)
            if g['boundary_source'] != 'none' and int(g['de_novo_boundaries']) == 0 and int(g['guided_boundaries']) == 0: ga = er != er or er >= 0.8
        else: br = bp = er = float('nan'); ga = False
        jmod = len(js) >= 2 and sb and ga
        cls = 'CONFIRMED' if op and vp and sb and ga else ('CANDIDATE' if op or vp or jmod else 'UNRESOLVED')
        why = []
        why.append('order test passes the calibrated cut' if op else ('order test fails calibrated cut' if qo == qo else 'no order test (too few tokens)'))
        why.append('variant test passes' if vp else ('variant test fails calibrated cut' if qv == qv else 'no variant test'))
        why.append('stable in sweep' if sb else (f'unstable in sweep (score {sc:.2f})' if sc == sc else 'not in sweep'))
        why.append('guided method agrees' if ga else ('guided method disagrees' if g else 'guided method not run'))
        if jmod and cls == 'CANDIDATE' and not (op or vp): why.append(f'{len(js) + 1} junction-defined modules (recurring junction)')
        ALL.append((G, b['motif'], b['block'], b['chrom'], a0, a1, a1 - a0, b['motif'], src, len(mods), ' / '.join(map(str, cutpos)), ', '.join(str(edges[k + 1] - edges[k]) for k in range(len(edges) - 1)),
                    '; '.join(f"{e.split('_')[-1]}={T['el'].get(e, {}).get('reference_sequence', '')} x{n[e]}" for e in els), order, cnr, tr,
                    c.get('order_test', ''), c.get('P_order', ''), c.get('q_order_calibrated', ''), c.get('variant_test', ''), c.get('P_variant', ''), c.get('q_variant_calibrated', ''), s_.get('stability_score', ''),
                    g['locus'] if g else '', g['boundary_recall'] if g else '', g['boundary_precision'] if g else '', g['element_recall'] if g else '', 'yes' if op else 'no', 'yes' if vp else 'no', 'yes' if sb else 'no', 'yes' if ga else 'no', cls, '; '.join(why)))
hdr = '# ' + CRIT.replace('\n', '\n# ') + '\n' + C.TAB.join(H)
def write(p, rows):
    with open(p, 'w', encoding='utf-8') as fh:
        fh.write(hdr + '\n')
        for r in rows: fh.write(C.TAB.join(str(x) for x in r) + '\n')
CNT = []
for G in (*sc5.genomes(), 'combined'):
    for cls in ('CONFIRMED', 'CANDIDATE', 'UNRESOLVED'):
        rs = [r for r in ALL if (G == 'combined' or r[0] == G) and r[-2] == cls]; write(f'{OUT}/{G}_{cls}.tsv', rs)
        CNT.append((G, cls, len(rs), sum(1 for r in rs if r[8] == 'junction'), sum(1 for r in rs if r[9] >= 3)))
write(f'{OUT}/catalogue_all.tsv', ALL)
C.io.write_table(f'{OUT}/counts.tsv', CNT, C.TAB.join(['genome', 'class', 'blocks', 'with_junction_modules', 'with_3plus_modules']))
open(f'{OUT}/README.txt', 'w', encoding='utf-8').write('compounds_v4 catalogue (2026-11-21; code/c4_catalogue.py)\n\n' + __doc__.split('\n', 1)[1].split('Outputs')[0] + '\nCounts (genome, class, blocks, with junction modules, with >= 3 modules):\n' + '\n'.join('  ' + '  '.join(map(str, r)) for r in CNT) + '\n')
for r in CNT: print(r)
