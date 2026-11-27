#!/usr/bin/env python3
"""ppa_arch_classify.py (pre-production audit G3, 2026-11-21): ARCHITECTURE CLASSES of every v4.9 catalogue run (and of the components of
heterogeneous runs) from the features of ppa_arch_features.py, the independent-detector layer, the class distribution, scatter figures and
the step-03 expectation table. READ-ONLY on pipeline inputs; writes into run/preproduction_audit_2026-11-21/architecture/.

RULES (applied in this order to every item = run, component or detector stretch; thresholds are the constants below)
  unit-gain test (needs the genome): for a primitive-dominated item with unit >= 10 bp, the adjacent-copy identity at the unit u is compared
     with the mean at u - p and u + p (p = length of the best motif, same 30 positions); gain = id(u) - mean(id(u-p), id(u+p)).
  PRIM  (primitive-dominated)   prim_frac >= 0.50 (03c tract share)  OR  prim_lag_med >= LAG_PRIM (0.70; lenient lag identity, 100-bp
                                windows; valley of the bimodal distribution, Gar 0.65-0.70)  OR  (unit 7-9 bp and unit_tract_frac >= 0.50: the unit itself is a microsatellite motif)
  HOM   (full-unit homology)    hom = adj_id_med (genome adjacent-copy identity; copy_id_med only when no adjacent value) [detector
                                items: max(adj_id_med, detector adj_copy_identity)]. The step-03 copy identity to the class consensus is
                                reported but not used: runs are built from confident copies, so it is >= ~80 % by construction (circular);
                                flag copy_vs_adjacent_discordant when copy identity exceeds adjacent identity by >= 20 points
                                rescue (runs >= 10 bp failing 65 %): adjacent identity with the neighbour on either strand, or at 2-4 x unit;
                                used when >= 65 % and >= 10 points above the unit value (flag strand_switch / period_<k>xunit)
                                HOM when hom >= 80; weak 65-80 (class kept, flag low_homology); none < 65 or no value
  EREC  (recurring E)           compound-v3 element with >= 3 copies in the item (E_max >= 3)  OR  03c recurring interruption cluster
                                >= 3 members (recur_max >= 3)  OR  >= 30 % of the item in v3 'compound' blocks
  INTR  (interrupted)           03c interruptions >= 1 per kb of block  OR  >= 30 % in v3 'interrupted (motif)n' blocks  OR  PRIM only by
                                the lenient lag rule (prim_frac < 0.5: degenerate motif, point changes)
  Classes (primary):
    LowC_compound_E             PRIM and EREC
    interrupted_LowC            PRIM and INTR (no EREC)
    simple_LowC                 PRIM, neither EREC nor INTR
    complex_homologous_monomer  not PRIM, unit >= 100 bp, hom >= 65
    short_distinctive_unit      not PRIM, unit 10-99 bp, hom >= 65  ("other distinctive short tandem unit")
    mixed_heterogeneous         heterogeneous run (features: >= 2 window labels each >= max(300 bp, 20 %)) whose largest component class
                                holds < 60 % of the run bp; otherwise the run takes the class of that component, the second class as secondary
    interrupted_LowC (also)     not PRIM, unit 7-9 bp, hom >= 65: a degenerate microsatellite (the unit has no exact >= 4-copy tracts)
    unresolved                  everything else (not PRIM and hom < 65 or missing; unit < 10 bp without PRIM and without homology)
  Secondary class (non-exclusive): PRIM with unit >= 10 and gain >= GAIN (10 points) -> short_distinctive_unit / complex_homologous_monomer
     (a real unit inside low-complexity sequence); not PRIM with 0.2 <= prim_frac < 0.5 or H2_100 < 2.5 -> LowC_partial; heterogeneous runs ->
     the second component class.
  Flags (non-exclusive): gene_array (catalogue gene_flag gene_array:* / gene_related:*, unit_content_rule gene_array / gene_derived_satellite,
     or sequence_origin *-derived); TE: TE_embedded (one EDTA TE feature extends >= 200 bp beyond both ends), TE_overlap (EDTA TE bp >= 50 %),
     TE_unit (catalogue unit_te_frac >= 0.5); TE_associated = TE_embedded or (TE_overlap and TE_unit). EDTA marks many satellite arrays as
     TIR/helitron, so TE_overlap alone is a descriptor, not evidence of TE origin.
usage: python -E -P ppa_arch_classify.py"""
import sys, os, csv, collections, math, re
import numpy as np
import edlib
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import plot
csv.field_size_limit(1 << 30)
V = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'
A = V + '/run/preproduction_audit_2026-11-21/architecture'
W = A + '/work'
GEN = 'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa'
PRIM_FRAC, LAG_PRIM, HOM, HOM_WEAK, EREC_N, EREC_SHARE, INT_KB, INT_SHARE, GAIN, HET_MAJ = 0.50, 0.70, 80.0, 65.0, 3, 0.30, 1.0, 0.30, 10.0, 0.60
CLASSES = ['complex_homologous_monomer', 'LowC_compound_E', 'simple_LowC', 'interrupted_LowC', 'short_distinctive_unit', 'mixed_heterogeneous',
           'unresolved']
LABEL = {'complex_homologous_monomer': 'complex homologous monomer', 'LowC_compound_E': 'LowC compound with recurring E',
         'simple_LowC': 'simple LowC', 'interrupted_LowC': 'interrupted LowC', 'short_distinctive_unit': 'other distinctive short unit (10-99 bp)',
         'mixed_heterogeneous': 'mixed / heterogeneous', 'unresolved': 'unresolved'}
COL = {'complex_homologous_monomer': '#4E79A7', 'LowC_compound_E': '#E15759', 'simple_LowC': '#F28E2B', 'interrupted_LowC': '#EDC948',
       'short_distinctive_unit': '#59A14F', 'mixed_heterogeneous': '#B07AA1', 'unresolved': '#7F7F7F'}


def num(x):
    try:
        v = float(x); return v if v == v else None
    except (TypeError, ValueError): return None


def gain_test(fa, r):
    """adjacent identity at u vs u-p and u+p (p = motif length)"""
    u = int(round(num(r['unit_bp']) or 0)); p = len(r['prim_motif']) if r['prim_motif'] not in ('none', 'NA') else 0
    if u < 10 or p == 0: return None
    s = fa.get(r['chrom'], int(r['start0']), int(r['end'])); L = len(s)
    if L < 2 * (u + p) + 2: return None
    xs = np.linspace(0, L - 2 * (u + p) - 1, num=min(30, max(1, (L - 2 * u) // u))).astype(int)
    def idn(q):
        d = max(3, q // 10); v = []
        for x in xs.tolist():
            a = s[x:x + q]; b = s[max(0, x + q - d): x + 2 * q + d]
            if 'N' in a or len(a) < q: continue
            v.append(100.0 * (1 - edlib.align(a, b, mode='HW')['editDistance'] / q))
        return float(np.median(v)) if v else None
    iu, il, ih = idn(u), idn(u - p) if u - p >= 2 else None, idn(u + p)
    ref = [x for x in (il, ih) if x is not None]
    if iu is None or not ref: return None
    return round(iu - float(np.mean(ref)), 1)


def rescue(fa, r):
    """for runs failing homology at their unit: best adjacent identity with the next window on either strand (strand switches) and at
    2-4 x unit (unresolved higher-order period). -> (label, identity) or None"""
    u = int(round(num(r['unit_bp']) or 0)); s = fa.get(r['chrom'], int(r['start0']), int(r['end'])); L = len(s)
    rcs = lambda q: q[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))
    best = None
    for k in (1, 2, 3, 4):
        q = k * u
        if L < 2 * q + 2: break
        d = max(3, q // 10); xs = np.linspace(0, L - 2 * q - 1, num=min(20, max(1, (L - 2 * q) // q))).astype(int)
        for strand in (('+', '-') if k == 1 else ('+',)):
            v = []
            for x in xs.tolist():
                a = s[x:x + q]; b = s[max(0, x + q - d): x + 2 * q + d]
                if 'N' in a: continue
                if strand == '-':     # either orientation of the neighbour (strand switch)
                    v.append(100.0 * (1 - min(edlib.align(a, b, mode='HW')['editDistance'], edlib.align(rcs(a), b, mode='HW')['editDistance']) / q))
                else: v.append(100.0 * (1 - edlib.align(a, b, mode='HW')['editDistance'] / q))
            if v:
                m = float(np.median(v)); lab = 'either strand' if strand == '-' else '%d x unit' % k
                if k > 1 or strand == '-':
                    if best is None or m > best[1]: best = (lab, round(m, 1))
    return best


def classify(r, fa=None):
    """-> primary, secondary, reasons(list), flags dict"""
    rs = []; unit = num(r['unit_bp']) or 0
    pf = num(r['prim_frac']) or 0.0; lag = num(r['prim_lag_med']) or 0.0; utf = num(r['unit_tract_frac'])
    cid, aid, did = num(r['copy_id_med']), num(r['adj_id_med']), num(r.get('detector_adj_id'))
    if r['scope'] == 'detector':
        hv = [x for x in (aid, did) if x is not None]; hom = max(hv) if hv else None
    else:
        hom = aid if aid is not None else cid      # genome adjacent-copy identity; step-03 copy identity is circular (runs are built from confident copies)
    resc = None
    if r['scope'] != 'detector' and unit >= 10 and hom is not None and hom < HOM_WEAK:
        if 'adj_rescue' not in r and fa is not None: r['adj_rescue'] = rescue(fa, r)
        resc = r.get('adj_rescue')
        if resc and resc[1] >= HOM_WEAK and resc[1] - hom >= 10:
            rs.append('adjacent identity at the run unit %.1f; rescued %.1f by %s' % (hom, resc[1], resc[0])); hom = resc[1]
        else: resc = None
    prim =pf >= PRIM_FRAC or lag >= LAG_PRIM or (7 <= round(unit) <= 9 and utf is not None and utf >= 0.5)
    if pf >= PRIM_FRAC: rs.append('PRIM: %s tracts %.2f >= %.2f' % (r['prim_motif'], pf, PRIM_FRAC))
    elif lag >= LAG_PRIM: rs.append('PRIM (lenient): lag identity %.2f >= %.2f, tracts %.2f' % (lag, LAG_PRIM, pf))
    elif prim: rs.append('PRIM: %d-bp unit tracts %.2f' % (round(unit), utf))
    else: rs.append('not PRIM: tracts %.2f, lag %.2f' % (pf, lag))
    emax, rmax, v3c, v3i, ipk = (num(r[k]) or 0 for k in ('E_max', 'recur_max', 'v3_compound', 'v3_interrupted', 'int_per_kb'))
    erec = emax >= EREC_N or rmax >= EREC_N or v3c >= EREC_SHARE
    intr = ipk >= INT_KB or v3i >= INT_SHARE or (prim and pf < PRIM_FRAC)
    sec = 'none'; gain = None
    if prim:
        if erec:
            prim_c = 'LowC_compound_E'; rs.append('EREC: E_max %d, interruption cluster %d, v3 compound %.2f' % (emax, rmax, v3c))
        elif intr:
            prim_c = 'interrupted_LowC'; rs.append('INTR: %.1f interruptions/kb, v3 interrupted %.2f%s' % (ipk, v3i, ', degenerate motif' if pf < PRIM_FRAC else ''))
        else:
            prim_c = 'simple_LowC'; rs.append('no recurring E, < %.0f interruption/kb' % INT_KB)
        if fa is not None and unit >= 10:
            gain = gain_test(fa, r)
            if gain is not None and gain >= GAIN:
                sec = 'complex_homologous_monomer' if unit >= 100 else 'short_distinctive_unit'
                rs.append('unit gain %.1f >= %.0f: the %d-bp unit is more than the motif' % (gain, GAIN, round(unit)))
    else:
        if hom is not None and hom >= HOM_WEAK and unit >= 10:
            prim_c = 'complex_homologous_monomer' if unit >= 100 else 'short_distinctive_unit'
            rs.append('HOM %.1f (copy %s, adjacent %s), unit %d bp' % (hom, cid, aid if aid is not None else did, round(unit)))
            if hom < HOM: rs.append('low_homology (65-80)')
        elif hom is not None and hom >= HOM_WEAK and 7 <= round(unit) <= 9:
            prim_c = 'interrupted_LowC'; rs.append('micro unit %d bp, HOM %.1f, no exact unit tracts (point changes): degenerate microsatellite' % (round(unit), hom))
        else:
            prim_c = 'unresolved'
            rs.append('no full-unit homology (%s)' % ('%.1f' % hom if hom is not None else 'no value') if unit >= 10 else 'unit < 10 bp without primitive dominance')
        if 0.2 <= pf < PRIM_FRAC or (num(r['H2_100']) is not None and num(r['H2_100']) < 2.5):
            if prim_c != 'unresolved': sec = 'LowC_partial'
            rs.append('partial LowC: tracts %.2f, H2_100 %s' % (pf, r['H2_100']))
    fl = []
    if r.get('gene_flag', 'NA') not in ('none', 'NA') or r.get('unit_content_rule') in ('gene_array', 'gene_derived_satellite') or \
            r.get('sequence_origin', 'NA').endswith('-derived'): fl.append('gene_array')
    te_e = r['te_embedded'] == 'yes'; te_o = (num(r['te_frac']) or 0) >= 0.5; te_u = (num(r.get('unit_te_frac')) or 0) >= 0.5
    if te_e: fl.append('TE_embedded')
    if te_o: fl.append('TE_overlap')
    if te_u: fl.append('TE_unit')
    if te_e or (te_o and te_u): fl.append('TE_associated')
    if hom is not None and HOM_WEAK <= hom < HOM and not prim: fl.append('low_homology')
    if cid is not None and aid is not None and cid - aid >= 20: fl.append('copy_vs_adjacent_discordant')
    if resc: fl.append('strand_switch' if resc[0] == 'either strand' else 'period_' + resc[0].replace(' ', ''))
    return prim_c, sec, rs, fl, hom, gain, prim, erec, intr


def main():
    sys.path.insert(0, V + '/code'); import importlib.util
    spec = importlib.util.spec_from_file_location('c03', 'F:/data/SatChain_classify/satchain/03c_architecture.py'); C = importlib.util.module_from_spec(spec); spec.loader.exec_module(C)
    allrows = {}; det = {}
    for G in ('Gar', 'Mac'):
        fa = C.Fai(GEN.format(G=G))
        rows = list(csv.DictReader(open(W + '/features_%s.tsv' % G), delimiter='\t'))
        # unit-reduction decisions (v4.9) + evidence rule (frozen) per (array, parent class)
        aud = {}
        for r in csv.DictReader(open(V + '/run/subunit_floor_2026-11-20/unit_decision_audit.tsv'), delimiter='\t'):
            if r['genome'] == G: aud[(r['array_id'], r['parent_class'])] = r
        cat = {r['run_id']: r for r in csv.DictReader(open(V + '/run/cat59/59_catalogue_%s.tsv' % G), delimiter='\t')}
        comp = collections.defaultdict(list)
        for r in rows:
            c = classify(r, fa if r['scope'] in ('run', 'component') else None)
            r['primary'], r['secondary'], rs, fl, hom, gain, prim, erec, intr = c
            r['hom'] = '' if hom is None else round(hom, 1); r['unit_gain'] = '' if gain is None else gain
            r['flags'] = ','.join(fl) or 'none'; r['reasons'] = '; '.join(rs)
            r['PRIM'], r['EREC'], r['INTR'] = ('yes' if x else 'no' for x in (prim, erec, intr))
            if r['scope'] == 'component': comp[r['run_id']].append(r)
        for r in rows:
            if r['scope'] != 'run': continue
            cr = cat[r['run_id']]; pc = cr.get('parent_class') or re.sub(r's\d+$', '', r['dominant_class'])
            pc = pc or re.sub(r's\d+$', '', r['dominant_class'])
            a = aud.get((r['array_id'].split('~')[0], pc)) or aud.get((r['array_id'].split('~')[0], re.sub(r's\d+$', '', r['dominant_class'])))
            r['v49_unit_decision'] = a['v49_decision'] if a else 'none'; r['frozen_evidence_decision'] = a['evidence_decision'] if a else 'none'
            r['subunit_run'] = 'yes' if re.search(r's\d+$', r['dominant_class']) else 'no'
            if r['heterogeneous'] == 'yes' and comp[r['run_id']]:
                bp = collections.Counter()
                for c in comp[r['run_id']]: bp[c['primary']] += int(c['bp'])
                tot = sum(bp.values()); top = bp.most_common()
                share = top[0][1] / tot
                if len(top) == 1:
                    r['primary'] = top[0][0]; r['reasons'] = 'heterogeneous windows, all components %s (motif switch); ' % top[0][0] + r['reasons']
                    r['flags'] = (r['flags'] + ',motif_switch').replace('none,', '')
                elif share < HET_MAJ:
                    r['primary'], r['secondary'] = 'mixed_heterogeneous', top[0][0]
                    r['reasons'] = 'components: ' + ', '.join('%s %.0f%%' % (k, 100 * v / tot) for k, v in top) + ' (largest < %.0f%%)' % (100 * HET_MAJ)
                else:
                    r['primary'], r['secondary'] = top[0][0], top[1][0]
                    r['reasons'] = 'components: ' + ', '.join('%s %.0f%%' % (k, 100 * v / tot) for k, v in top) + '; ' + r['reasons']
            for c in comp[r['run_id']]: c['v49_unit_decision'] = r['v49_unit_decision']; c['frozen_evidence_decision'] = r['frozen_evidence_decision']; c['subunit_run'] = r['subunit_run']
        allrows[G] = rows
        dr = list(csv.DictReader(open(W + '/features_missed_%s.tsv' % G), delimiter='\t'))
        for r in dr:
            c = classify(r, None)
            r['primary'], r['secondary'], rs, fl, hom, gain, prim, erec, intr = c
            r['hom'] = '' if hom is None else round(hom, 1); r['unit_gain'] = ''; r['flags'] = ','.join(fl) or 'none'; r['reasons'] = '; '.join(rs)
            r['PRIM'], r['EREC'], r['INTR'] = ('yes' if x else 'no' for x in (prim, erec, intr))
        det[G] = dr
        print(G, 'classified', len(rows), 'items,', len(dr), 'detector stretches', flush=True)
    write_tables(allrows, det); sensitivity(allrows); figures(allrows, det)


def sensitivity(allrows):
    """one threshold at a time: share of runs whose primary class (whole-run features, no component aggregation) changes"""
    g = globals(); base = {}
    for G in ('Gar', 'Mac'):
        for r in allrows[G]:
            if r['scope'] == 'run': base[(G, r['item_id'])] = classify(r, None)[0]
    var = [('PRIM_FRAC', 0.4), ('PRIM_FRAC', 0.6), ('LAG_PRIM', 0.65), ('LAG_PRIM', 0.75), ('HOM_WEAK', 60.0), ('HOM_WEAK', 70.0),
           ('EREC_N', 2), ('EREC_N', 5), ('EREC_SHARE', 0.2), ('EREC_SHARE', 0.5), ('INT_KB', 0.5), ('INT_KB', 2.0), ('INT_SHARE', 0.2), ('INT_SHARE', 0.5)]
    with open(A + '/SENSITIVITY.tsv', 'w', newline='') as fh:
        fh.write('# one threshold changed at a time; runs (whole-run features) whose primary class changes vs the rule of record\n')
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(['parameter', 'value_of_record', 'value_tested', 'genome', 'runs', 'runs_changed', 'share_changed', 'Mb_changed', 'main_transitions'])
        for k, v in var:
            old = g[k]; g[k] = v
            for G in ('Gar', 'Mac'):
                rr = [r for r in allrows[G] if r['scope'] == 'run']; ch = collections.Counter(); n = 0; bp = 0
                for r in rr:
                    c = classify(r, None)[0]; b0 = base[(G, r['item_id'])]
                    if c != b0: n += 1; bp += int(r['bp']); ch[(b0, c)] += 1
                w.writerow([k, old, v, G, len(rr), n, round(n / len(rr), 4), round(bp / 1e6, 3), '; '.join('%s->%s %d' % (a, b, x) for (a, b), x in ch.most_common(3))])
            g[k] = old


OUTC = ['genome', 'scope', 'item_id', 'run_id', 'array_id', 'chrom', 'start0', 'end', 'bp', 'source', 'family', 'tier', 'unit_bp', 'dominant_class',
        'hor_label', 'primary', 'secondary', 'flags', 'reasons', 'PRIM', 'EREC', 'INTR', 'prim_motif', 'prim_frac', 'prim_lag_med', 'prim_lag_p',
        'prim_win_med', 'prim_win_dom', 'unit_tract_frac', 'hom', 'copy_id_med', 'copy_n', 'copy_class_match', 'adj_id_med', 'unit_gain', 'H2_100',
        'H2_500', 'blocks', 'block_bp', 'int_per_kb', 'recur_clusters', 'recur_max', 'E_copies', 'E_max', 'E_n', 'E_top', 'v3_compound',
        'v3_interrupted', 'v3_plain', 'te_frac', 'te_embedded', 'te_top', 'unit_te_frac', 'gene_flag', 'heterogeneous', 'n_components',
        'component_labels', 'seeds_short', 'seeds_short_bp', 'v49_unit_decision', 'frozen_evidence_decision', 'subunit_run']


def header_lines():
    d = __doc__.split('RULES', 1)[1].split('usage:')[0]
    return ['# ARCHITECTURE AUDIT of the SatChain v4.9 catalogue runs (ppa_arch_features.py + ppa_arch_classify.py, 2026-11-21)',
            '# scope: run = catalogue run (run/cat59); component = local segment of a heterogeneous run (classified on its own, the run row',
            '#        carries primary + secondary); classes are a classification layer, they do not change the catalogue.',
            '# RULES' + d.rstrip().replace('\n', '\n#')]


def write_tables(allrows, det):
    def wr(path, rows, cols, hdr=True):
        with open(path, 'w', newline='') as fh:
            if hdr:
                for l in header_lines(): fh.write(l + '\n')
            w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(cols)
            for r in rows: w.writerow([r.get(c, 'NA') for c in cols])
    rows = [r for G in ('Gar', 'Mac') for r in allrows[G]]
    wr(A + '/ARCHITECTURE_AUDIT.tsv', rows, OUTC)
    un = [r for r in rows if r['scope'] == 'run' and (r['primary'] in ('unresolved', 'mixed_heterogeneous') or r['secondary'] == 'unresolved')]
    wr(A + '/UNRESOLVED_RUNS.tsv', un, OUTC)
    dcols = ['genome', 'item_id', 'chrom', 'start0', 'end', 'bp', 'array_id', 'detector_class', 'unit_bp', 'detector_adj_id', 'primary',
             'secondary', 'flags', 'reasons', 'PRIM', 'EREC', 'INTR', 'prim_motif', 'prim_frac', 'prim_lag_med', 'hom', 'adj_id_med', 'H2_100',
             'int_per_kb', 'recur_max', 'E_max', 'v3_compound', 'te_frac', 'te_embedded', 'te_top']
    wr(A + '/DETECTOR_LAYER.tsv', [r for G in ('Gar', 'Mac') for r in det[G]], dcols)
    # distributions
    with open(A + '/CLASS_DISTRIBUTION.tsv', 'w', newline='') as fh:
        fh.write('# runs (scope=run) by primary class; Mb = run bp; secondary = runs carrying the class as secondary; flags counted on the same runs\n')
        fh.write('# detector rows: independent-detector stretches with < 10 % catalogue-run cover (missed_stretches.tsv), NOT merged with runs\n')
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(['layer', 'genome', 'class', 'items', 'share_items', 'Mb', 'share_bp', 'as_secondary', 'gene_array_flag', 'TE_associated_flag', 'heterogeneous_runs'])
        for layer, src in (('catalogue_runs', allrows), ('detector_missed', det)):
            for G in ('Gar', 'Mac'):
                rr = [r for r in src[G] if r['scope'] in ('run', 'detector')]; N = len(rr); B = sum(int(r['bp']) for r in rr)
                for c in CLASSES:
                    x = [r for r in rr if r['primary'] == c]
                    w.writerow([layer, G, c, len(x), round(len(x) / N, 4) if N else 0, round(sum(int(r['bp']) for r in x) / 1e6, 3),
                                round(sum(int(r['bp']) for r in x) / B, 4) if B else 0, sum(1 for r in rr if r['secondary'] == c),
                                sum(1 for r in x if 'gene_array' in r['flags']), sum(1 for r in x if 'TE_associated' in r['flags']),
                                sum(1 for r in x if r.get('heterogeneous') == 'yes')])
        # detector by detector unit class
        w.writerow([]); w.writerow(['detector_by_unit_class', 'genome', 'detector_class', 'class', 'items', 'Mb'])
        for G in ('Gar', 'Mac'):
            cc = collections.Counter(); bb = collections.Counter()
            for r in det[G]: cc[(r['detector_class'], r['primary'])] += 1; bb[(r['detector_class'], r['primary'])] += int(r['bp'])
            for k in sorted(cc): w.writerow(['detector_by_unit_class', G, k[0], k[1], cc[k], round(bb[k] / 1e6, 3)])
    # step-03 expectations
    with open(A + '/STEP03_EXPECTATIONS.tsv', 'w', newline='') as fh:
        fh.write('# per genome x architecture class (runs): v4.9 unit-reduction decision and frozen evidence decision of the run\'s parent class\n'
                 '# (unit_decision_audit.tsv), sub-unit runs, short detector seeds (seeds_<G>.tsv, unit < 0.9 x run unit) overlapping the run\n')
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(['genome', 'class', 'runs', 'Mb', 'subunit_runs', 'v49_applied', 'v49_applied_and_frozen_rejects_primitive', 'frozen_promote',
                    'frozen_promote_on_PRIM_run', 'frozen_reject_on_nonPRIM_run', 'runs_with_short_seeds', 'short_seed_bp_Mb', 'heterogeneous_runs',
                    'unit_gain_secondary'])
        for G in ('Gar', 'Mac'):
            rr = [r for r in allrows[G] if r['scope'] == 'run']
            for c in CLASSES:
                x = [r for r in rr if r['primary'] == c]
                w.writerow([G, c, len(x), round(sum(int(r['bp']) for r in x) / 1e6, 3), sum(r['subunit_run'] == 'yes' for r in x),
                            sum(r['v49_unit_decision'] == 'applied' for r in x),
                            sum(r['v49_unit_decision'] == 'applied' and r['frozen_evidence_decision'].startswith('reject') for r in x),
                            sum(r['frozen_evidence_decision'] == 'promote' for r in x),
                            sum(r['frozen_evidence_decision'] == 'promote' and r['PRIM'] == 'yes' for r in x),
                            sum(r['frozen_evidence_decision'].startswith('reject') and r['PRIM'] == 'no' for r in x),
                            sum(int(r['seeds_short']) > 0 for r in x), round(sum(int(r['seeds_short_bp']) for r in x) / 1e6, 3),
                            sum(r['heterogeneous'] == 'yes' for r in x),
                            sum(r['secondary'] in ('short_distinctive_unit', 'complex_homologous_monomer') and r['PRIM'] == 'yes' for r in x)])


def figures(allrows, det):
    plt = plot.setup(); plt.rcParams.update({'font.size': 10})
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    # 1. class distribution: runs and Mb per species
    fig, axs = plt.subplots(1, 2, figsize=(10, 6.2))
    for ax, what in zip(axs, ('runs', 'Mb')):
        y = np.arange(len(CLASSES)); h = 0.38
        for k, (G, hatch) in enumerate((('Gar', ''), ('Mac', '//'))):
            rr = [r for r in allrows[G] if r['scope'] == 'run']
            v = [sum(1 if what == 'runs' else int(r['bp']) / 1e6 for r in rr if r['primary'] == c) for c in CLASSES]
            ax.barh(y + (k - 0.5) * h, v, height=h, color=[COL[c] for c in CLASSES], hatch=hatch, edgecolor='#333333', linewidth=0.5)
            for yi, vi in zip(y + (k - 0.5) * h, v):
                ax.text(vi, yi, ' %s' % (('%d' % vi) if what == 'runs' else ('%.2f' % vi)), va='center', fontsize=9)
        ax.set_yticks(y); ax.set_yticklabels([LABEL[c] for c in CLASSES] if what == 'runs' else [], fontsize=10); ax.invert_yaxis()
        ax.set_xlabel('catalogue runs' if what == 'runs' else 'run sequence (Mb)', fontsize=11); ax.tick_params(labelsize=10)
        ax.set_title('Runs per class' if what == 'runs' else 'Megabases per class', fontsize=12)
        ax.set_xlim(0, ax.get_xlim()[1] * 1.18)
    leg = [Patch(facecolor='white', edgecolor='#333333', label='C. gariepinus (Gar), upper bar'),
           Patch(facecolor='white', edgecolor='#333333', hatch='//', label='C. macrocephalus (Mac), lower bar, hatched')]
    leg[0].set_label(r'$\it{C.\ gariepinus}$ (Gar): upper bar, plain'); leg[1].set_label(r'$\it{C.\ macrocephalus}$ (Mac): lower bar, hatched')
    fig.legend(handles=leg, loc='lower center', ncol=2, fontsize=10, frameon=False, bbox_to_anchor=(0.5, 0.0))
    fig.suptitle('Architecture classes of the v4.9 catalogue runs', fontsize=14)
    fig.text(0.5, 0.075, 'Bar colour = architecture class (named on the left). Heterogeneous runs take the class of their main component, '
             'or "mixed / heterogeneous" when it holds < 60 % of the run.', ha='center', fontsize=9, wrap=True)
    fig.tight_layout(rect=(0, 0.11, 1, 0.95)); fig.savefig(A + '/fig_class_distribution.png', dpi=plot.DPI); fig.savefig(A + '/fig_class_distribution.pdf'); plt.close(fig)
    # 2. scatter: primitive dominance vs full-unit homology
    for G in ('Gar', 'Mac'):
        rr = [r for r in allrows[G] if r['scope'] == 'run']
        fig, axs = plt.subplots(1, 2, figsize=(10, 6.0))
        for ax, mode in zip(axs, ('entropy', 'E')):
            for c in CLASSES:
                x = [r for r in rr if r['primary'] == c]
                if not x: continue
                px = [max(num(r['prim_frac']) or 0, num(r['prim_lag_med']) or 0) for r in x]
                py = [num(r['hom']) if num(r['hom']) is not None else 30 for r in x]
                if mode == 'entropy':
                    sz = [6 + 30 * max(0, 4 - (num(r['H2_100']) or 4)) for r in x]
                else:
                    sz = [6 + 6 * min(15, (num(r['E_max']) or 0) + (num(r['recur_max']) or 0)) for r in x]
                ax.scatter(px, py, s=sz, c=COL[c], alpha=0.45, linewidths=0, label=LABEL[c])
            ax.axvline(PRIM_FRAC, color='#333333', lw=0.7, ls='--'); ax.axvline(LAG_PRIM, color='#333333', lw=0.7, ls=':')
            ax.axhline(HOM_WEAK, color='#333333', lw=0.7, ls='--'); ax.axhline(HOM, color='#333333', lw=0.7, ls=':')
            ax.set_xlabel('primitive dominance\n(max of tract share and lag identity, 1-6 bp motif)', fontsize=11)
            ax.set_ylabel('full-unit homology\n(adjacent-copy % identity, genome)', fontsize=11); ax.tick_params(labelsize=10)
            ax.set_title('Point size = low entropy (4 - H2 100 bp)' if mode == 'entropy' else 'Point size = E recurrence (E copies + cluster)', fontsize=12)
            ax.set_ylim(25, 102)
        h = [Line2D([], [], marker='o', ls='', color=COL[c], label=LABEL[c]) for c in CLASSES]
        h += [Line2D([], [], color='#333333', ls='--', label='tract share 0.50 / homology 65 %'), Line2D([], [], color='#333333', ls=':', label='lag identity 0.70 / homology 80 %')]
        fig.legend(handles=h, loc='lower center', ncol=3, fontsize=9, frameon=False)
        sp = 'C. gariepinus' if G == 'Gar' else 'C. macrocephalus'
        fig.suptitle(r'Run architecture, $\it{%s}$ (%s), %d runs' % (sp.replace(' ', r'\ '), G, len(rr)), fontsize=14)
        fig.text(0.5, 0.135, 'Each point is a catalogue run. Runs without a homology value are drawn at 30 %. Heterogeneous runs are placed by whole-run features.',
                 ha='center', fontsize=9)
        fig.tight_layout(rect=(0, 0.16, 1, 0.95)); fig.savefig(A + '/fig_scatter_%s.png' % G, dpi=plot.DPI); fig.savefig(A + '/fig_scatter_%s.pdf' % G); plt.close(fig)
    # 3. detector layer
    fig, axs = plt.subplots(1, 2, figsize=(10, 6.0))
    for ax, what in zip(axs, ('stretches', 'Mb')):
        y = np.arange(len(CLASSES)); h = 0.38
        for k, (G, hatch) in enumerate((('Gar', ''), ('Mac', '//'))):
            v = [sum(1 if what == 'stretches' else int(r['bp']) / 1e6 for r in det[G] if r['primary'] == c) for c in CLASSES]
            ax.barh(y + (k - 0.5) * h, v, height=h, color=[COL[c] for c in CLASSES], hatch=hatch, edgecolor='#333333', linewidth=0.5)
            for yi, vi in zip(y + (k - 0.5) * h, v): ax.text(vi, yi, ' %s' % (('%d' % vi) if what == 'stretches' else ('%.2f' % vi)), va='center', fontsize=9)
        ax.set_yticks(y); ax.set_yticklabels([LABEL[c] for c in CLASSES] if what == 'stretches' else [], fontsize=10); ax.invert_yaxis()
        ax.set_xlabel('detector stretches without a run' if what == 'stretches' else 'stretch sequence (Mb)', fontsize=11); ax.tick_params(labelsize=10)
        ax.set_title('Stretches per class' if what == 'stretches' else 'Megabases per class', fontsize=12); ax.set_xlim(0, ax.get_xlim()[1] * 1.2)
    fig.legend(handles=[Patch(facecolor='white', edgecolor='#333333', label=r'$\it{C.\ gariepinus}$ (Gar): upper bar, plain'),
                        Patch(facecolor='white', edgecolor='#333333', hatch='//', label=r'$\it{C.\ macrocephalus}$ (Mac): lower bar, hatched')],
               loc='lower center', ncol=2, fontsize=10, frameon=False)
    fig.suptitle('Independent-detector stretches absent from the catalogue', fontsize=14)
    fig.text(0.5, 0.075, 'Separate layer: stretches with < 10 % run cover (missed_stretches.tsv), classified with the same rules; '
             'homology = adjacent-copy identity. Not merged with runs.', ha='center', fontsize=9)
    fig.tight_layout(rect=(0, 0.11, 1, 0.95)); fig.savefig(A + '/fig_detector_layer.png', dpi=plot.DPI); fig.savefig(A + '/fig_detector_layer.pdf'); plt.close(fig)


if __name__ == '__main__': main()
