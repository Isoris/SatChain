"""lm_select.py (2026-11-21, preproduction audit G2): stratified selection of 30-50 existing (sat) arrays of Gar and Mac for the validation of
the FROZEN step 03 (large monomers, hidden multiples, controls). Inputs (only read): v4.9 tree out/fClaHyb_<G>_satellites/ (02, 03_unit_reduction,
03_array_consensus, 03_array_status), run/cat59/59_catalogue_<G>.tsv (family, element class), RTE_LINE_2026-11-18/results/copy_integrity.tsv
(RTE copies), large_monomers/CONTAINMENT_AUDIT.tsv (seeds suppressed by the containment rule).
Strata (first stratum that picks an array keeps it; order S04, S05, S01, S02, S03, S06-S10; sizes 15-250 kb unless stated; deterministic draw, seed 50):
  S01 correct ~200-bp monomer: 2 of family <G>Sat03 + 1 with dominant unit 150-260 bp, no applied reduction
  S02 hidden multiple: applied reduction with parent >= 150 bp, chosen by hand (2x, 3x, 8x; plain multiple and higher-order unit)
  S03 unsplit control: dominant unit >= 300 bp, no applied reduction (never split, weak or guard decision)
  S04 RTE-associated: array span overlaps an RTE LINE copy
  S05 5S-associated: catalogue element class / gene flag / sequence origin 5S
  S06 heterogeneous: 02 qc_flag WARN_heterogeneous_period_windows
  S07 indel / length variants: >= 2 classes of the main length family (length within 20 %, differing by >= 3 bp), each >= 10 % of copies
  S08 boundary copies: v4.9 edge fix changed >= 2 batch-edge zones
  S09 low complexity (AC)n / (AG)n: family <G>SatLowC_AC/AG or Micro_AC/AG (5-120 kb)
  S10 detector seeds suppressed by the containment rule (audit class b first, then c)
Outputs large_monomers/SELECTION.tsv and pilot_evidence_2026-11-20/validation50/inputs/02_arrays_<G>.tsv. usage: lm_select.py"""
import csv, collections, os, random
V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'; OUT = f'{V9}/run/preproduction_audit_2026-11-21/large_monomers'
VAL = f'{V9}/pilot_evidence_2026-11-20/validation50'; TAB = chr(9); NL = chr(10)
csv.field_size_limit(10 ** 9)
PILOT = {'Mac_SAT01513', 'Mac_SAT01280', 'Mac_SAT01422', 'Gar_SAT01022'}
QUOTA = {'S01': 3, 'S02': 4, 'S03': 3, 'S04': 2, 'S05': 2, 'S06': 2, 'S07': 2, 'S08': 2, 'S09': 2, 'S10': 2}   # per genome
DESC = {'S01': 'correct ~200-bp monomer', 'S02': 'hidden multiple (applied reduction)', 'S03': 'unsplit control (unit >= 300 bp)', 'S04': 'RTE-associated',
        'S05': '5S-associated', 'S06': 'heterogeneous period windows', 'S07': 'indel / length variants', 'S08': 'boundary copies (edge fix)',
        'S09': 'low complexity (AC)n / (AG)n', 'S10': 'seeds suppressed by containment'}


def main():
    aud = collections.defaultdict(list)
    for r in csv.DictReader(open(f'{OUT}/CONTAINMENT_AUDIT.tsv'), delimiter=TAB):
        if r['outcome'] == 'suppressed_by_containment': aud[r['array_id']].append(r['audit_class'])
    rte = collections.defaultdict(list)
    for r in csv.DictReader(open('F:/data/satellite_FISH/RTE_LINE_2026-11-18/results/copy_integrity.tsv'), delimiter=TAB):
        rte[(r['genome'], r['chrom'])].append((int(r['start0']), int(r['end'])))
    sel = []; os.makedirs(f'{VAL}/inputs', exist_ok=True)
    for G in ('Gar', 'Mac'):
        d = f'{V9}/out/fClaHyb_{G}_satellites'
        A = {r['array_id']: r for r in csv.DictReader(open(f'{d}/02_satellite_arrays.tsv'), delimiter=TAB)}
        hdr = open(f'{d}/02_satellite_arrays.tsv').readline()
        red = collections.defaultdict(list)
        for r in csv.DictReader(open(f'{d}/03_unit_reduction.tsv'), delimiter=TAB): red[r['array_id']].append(r)
        cons = collections.defaultdict(list)
        for r in csv.DictReader(open(f'{d}/03_array_consensus.tsv'), delimiter=TAB):
            cons[r['array_id']].append((r['monomer_class'], int(r['consensus_length_bp']), float(r['pct_of_array_copies'] or 0)))
        stt = {r['array_id']: r for r in csv.DictReader(open(f'{d}/03_array_status.tsv'), delimiter=TAB)}
        fam = collections.defaultdict(collections.Counter); unit = collections.defaultdict(collections.Counter); fivs = set()
        for r in csv.DictReader(open(f'{V9}/run/cat59/59_catalogue_{G}.tsv'), delimiter=TAB):
            if r['source'] != 'existing': continue
            a = r['array_id']; fam[a][r['family']] += int(r['bp']); unit[a][r['unit_bp']] += int(r['bp'])
            if '5S' in r['element_class'] + r['gene_flag'] + r['sequence_origin']: fivs.add(a)
        feat = {}
        for a, r in A.items():
            if a in PILOT or stt.get(a, {}).get('status') != 'DECOMPOSED': continue
            L = int(r['end']) - int(r['start_0based']); f = fam[a].most_common(1)[0][0] if fam[a] else 'none'
            u = int(unit[a].most_common(1)[0][0]) if unit[a] else int(r['period_mode_bp'])
            rr = red.get(a, []); app = [x for x in rr if x['decision'] == 'applied']
            ratio = max((float(x['parent_unit_bp']) / float(x['subunit_bp']) for x in app), default=0)
            cc = sorted(cons[a], key=lambda x: -x[2]); lv = False
            if cc:
                m = cc[0]; lv = any(abs(x[1] - m[1]) >= 3 and abs(x[1] - m[1]) <= 0.2 * m[1] and x[2] >= 10 and m[2] >= 10 for x in cc[1:])
            ov = sum(max(0, min(e, int(r['end'])) - max(s, int(r['start_0based']))) for s, e in rte[(G, r['chrom'])])
            try: edge = int(stt[a]['edge_changed'])
            except (KeyError, ValueError): edge = 0
            feat[a] = dict(L=L, fam=f, unit=u, app=app, rr=rr, ratio=ratio, lv=lv, rte=ov, edge=edge, het='heterogeneous' in r['qc_flag'],
                           five=a in fivs, aud=aud.get(a, []), lowc=any(k in f for k in ('LowC_AC', 'LowC_AG', 'Micro_AC', 'Micro_AG')) and f.split('_')[-1] in ('AC', 'AG'))
        rng = random.Random(50); taken = set()
        def pick(stratum, cands, n, key=None):
            cands = [a for a in cands if a not in taken]
            if key: cands.sort(key=key)
            else: rng.shuffle(cands)
            for a in cands[:n]:
                taken.add(a); fe = feat[a]
                sel.append(dict(genome=G, array_id=a, stratum=stratum, stratum_label=DESC[stratum], array_bp=fe['L'], period_mode_bp=A[a]['period_mode_bp'],
                                family_v49=fe['fam'], unit_bp_v49=fe['unit'], v49_reductions='; '.join(f"{x['parent_class']} {x['parent_unit_bp']}->{x['n_subunits']}x{x['subunit_bp']} {x['unit_label']} {x['decision']}" for x in fe['rr']) or 'none',
                                rte_overlap_bp=fe['rte'], five_S=fe['five'], heterogeneous=fe['het'], length_variants=fe['lv'], edge_changed=fe['edge'],
                                containment_suppressed=','.join(fe['aud']) or 'none'))
        ok = lambda a, lo=15000, hi=250000: lo <= feat[a]['L'] <= hi
        F = feat
        pick('S04', [a for a in F if ok(a, 10000) and F[a]['rte'] > 0 and F[a]['unit'] >= 100], QUOTA['S04'])
        pick('S05', [a for a in F if ok(a, 5000, 150000) and F[a]['five']], QUOTA['S05'])
        pick('S01', [a for a in F if ok(a, 15000, 150000) and F[a]['fam'] == f'{G}Sat03' and not F[a]['app']], 2)
        pick('S01', [a for a in F if ok(a) and 150 <= F[a]['unit'] <= 260 and not F[a]['app'] and not F[a]['lowc']], 1)
        # S02 by hand from the applied reductions with a parent >= 150 bp (the large-monomer cases; 2x, 3x, 8x, plain and higher-order)
        HM = {'Gar': ['Gar_SAT00830', 'Gar_SAT00326', 'Gar_SAT00427', 'Gar_SAT00478', 'Gar_SAT01105'],
              'Mac': ['Mac_SAT01848', 'Mac_SAT01699', 'Mac_SAT00934', 'Mac_SAT01606', 'Mac_SAT01920']}[G]
        pick('S02', [a for a in HM if a in F], 5, key=HM.index)
        pick('S03', [a for a in F if ok(a) and F[a]['unit'] >= 300 and not F[a]['app'] and not F[a]['lowc']], QUOTA['S03'])
        pick('S06', [a for a in F if ok(a) and F[a]['het'] and not F[a]['lowc']], QUOTA['S06'])
        pick('S07', [a for a in F if ok(a) and F[a]['lv'] and F[a]['unit'] >= 100], QUOTA['S07'])
        pick('S08', [a for a in F if ok(a) and F[a]['edge'] >= 2], QUOTA['S08'], key=lambda a: -F[a]['edge'] / F[a]['L'])
        pick('S09', [a for a in F if ok(a, 5000, 120000) and F[a]['lowc']], QUOTA['S09'])
        pick('S10', [a for a in F if ok(a, 5000) and any(c.startswith('b') for c in F[a]['aud'])], 1)
        pick('S10', [a for a in F if ok(a, 5000) and 'c' in F[a]['aud']], 1)
        with open(f'{VAL}/inputs/02_arrays_{G}.tsv', 'w', newline='') as fh:
            fh.write(hdr)
            for a, r in A.items():
                if a in taken: fh.write(TAB.join(r[k] for k in hdr.rstrip(NL).split(TAB)) + NL)
    cols = list(sel[0])
    with open(f'{OUT}/SELECTION.tsv', 'w', newline='') as fh:
        fh.write(TAB.join(cols) + NL + NL.join(TAB.join(str(r[c]) for c in cols) for r in sel) + NL)
    for r in sel: print(r['genome'], r['array_id'], r['stratum'], r['array_bp'], r['family_v49'], r['unit_bp_v49'], r['v49_reductions'][:80], r['containment_suppressed'])
    for G in ('Gar', 'Mac'): print(G, sum(1 for r in sel if r['genome'] == G), 'arrays', sum(r['array_bp'] for r in sel if r['genome'] == G), 'bp')


if __name__ == '__main__':
    main()
