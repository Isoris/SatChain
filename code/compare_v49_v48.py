#!/usr/bin/env python3
"""compare_v49_v48.py (2026-11-18): SatChain v4.9 against the v4.8 run of record, after run_all_v49.sh has finished the chain.
Reads only; writes <out>/ (default <v4.9 root>/run/compare/v49_vs_v48/). Run with no arguments: every input is found and printed.
Tables:
  counts.tsv           per genome, v4.8 / v4.9 / change: step 03 (classes, sub-unit classes = names ending in s<n>, reduced classes, copies,
                       confident copies and bp = complete and >= 80 %), definitions (supported classes, families, subfamilies, letters,
                       families with >= 2 subfamilies), catalogue (runs, satellite Mb, satellite Mb unit >= 100 bp, satellite families,
                       gene-array Mb)
  family_map.tsv       every v4.8 family -> the v4.9 family holding most of the confident bp of its classes. A v4.8 class that step 03
                       of v4.9 reduced is followed to its sub-unit classes (03_unit_reduction.tsv: subunit_classes, '0>C01s1' = merged into
                       C01s1); otherwise the same (array, class). Columns: share of the bp found, same name or renamed, split over families.
  known_pairs.tsv      the six known subfamily pairs of v4.8 (monomer_levels_2026-11-17/subfamily_check.tsv: GarSat10012, GarSat10038 length
                       forms, GarSat273 shifted reading, GarSat49 no fixed difference, MacSat10005, MacSat169 length forms) plus the
                       hand-decision family MacSat06 and the higher-order unit MacSat168: v4.8 subfamilies, the expected outcome (the
                       length-first test build denovo_final_lengthfirst_test2 = SATCHAIN_LENGTHFIRST=2 on the v4.8 tables), the v4.9
                       family and its subfamilies, pair labels, length forms and shifted readings of v4.9
  candidate_regions.tsv  per chromosome: the synteny-inferred interval of runs_of_record (centromere_check.tsv: verdict, dominant family,
                       satellite share) and, when the architecture layer exists, the largest satellite DNA region in it (locus, class,
                       dominant family), v4.8 next to v4.9; dominant family compared by name and through family_map
  pilot_arrays.tsv     the 9 arrays of the step-03 pilot (v49_pilot_2026-11-17): classes, sub-unit classes, copies, confident copies / bp,
                       top families (by the definitions of each version), catalogue runs and bp; reduction rows of v4.9
  summary.txt          the main lines of all tables
usage: python -E -P compare_v49_v48.py [--v48 DIR] [--v49 DIR] [--defs48 DIR] [--defs49 DIR] [--arch48 DIR] [--arch49 DIR] [--out DIR]"""
import os as _os5, sys as _sys5; _sys5.path.insert(0, _os5.path.dirname(_os5.path.abspath(__file__))); import sc5   # v5.0: genomes and paths from config
import sys, os, csv, glob, re, argparse, collections
csv.field_size_limit(1 << 30)
HERE = os.path.dirname(os.path.abspath(__file__))
GEN = tuple(sc5.genomes())
SIX = [('Gar', 'GarSat10012', 'length form'), ('Gar', 'GarSat10038', 'length form'), ('Gar', 'GarSat273', 'same sequence, shifted'),
       ('Gar', 'GarSat49', 'no fixed difference'), ('Mac', 'MacSat10005', 'length form'), ('Mac', 'MacSat169', 'length form'),
       ('Mac', 'MacSat06', 'hand decision gene_array (keyed by name)'), ('Mac', 'MacSat168', 'higher-order unit (3-mer)')]
PILOT = ['Gar_SAT00063', 'Gar_SAT01022', 'Gar_SAT00365', 'Gar_SAT00048', 'Mac_SAT01422', 'Mac_SAT00353', 'Mac_SAT00485', 'Mac_SAT01957', 'Mac_SAT00059']
SUB = re.compile(r's\d+$')


def rd(p): return list(csv.DictReader(open(p, newline='', encoding='utf-8'), delimiter='\t')) if p and os.path.exists(p) else []
def say(*a):
    m = ' '.join(str(x) for x in a); print(m, flush=True); LOG.append(m)
def newest_defs(root):
    h = [d for d in glob.glob(os.path.join(root, 'denovo_final_*')) if os.path.exists(os.path.join(d, GEN[0], 'families.tsv'))]
    return max(h, key=lambda d: os.path.getmtime(os.path.join(d, GEN[0], 'families.tsv'))) if h else ''
def sets(root, G): return (('existing', os.path.join(root, 'out', f'fClaHyb_{G}_satellites')), ('new', os.path.join(root, f'new03_{G}')))
def fnum(x):
    try: return float(x)
    except (TypeError, ValueError): return None
def change(a, b):
    x, y = fnum(a), fnum(b)
    if x is not None and y is not None: return f'{y - x:+.4g}'
    return 'same' if str(a) == str(b) else 'changed'


def step03(root, G, famof):
    """class / copy numbers of step 03 and the per-array numbers of the pilot arrays (one pass over each copy table)"""
    s = collections.Counter(); arr = collections.defaultdict(lambda: dict(classes=set(), copies=0, conf=0, conf_bp=0, fam=collections.Counter()))
    red = []
    for st, d in sets(root, G):
        for r in rd(os.path.join(d, '03_array_consensus.tsv')):
            s['classes'] += 1; s['sub-unit classes (name ends in s<n>)'] += bool(SUB.search(r['monomer_class']))
            if r['array_id'] in PILOT: arr[r['array_id']]['classes'].add(r['monomer_class'])
        for r in rd(os.path.join(d, '03_unit_reduction.tsv')):
            red.append(dict(r, set=st)); s['reduced classes (03_unit_reduction, applied)'] += r.get('decision') == 'applied'
        p = os.path.join(d, '03_monomer_copies.tsv')
        if not os.path.exists(p): continue
        with open(p, newline='', encoding='utf-8') as fh:
            it = csv.reader(fh, delimiter='\t'); h = next(it); ia, ic, ii, il, ik = (h.index(x) for x in ('array_id', 'monomer_class', 'best_alignment_identity', 'observed_length_bp', 'complete_or_truncated'))
            for r in it:
                s['copies'] += 1
                try: v = float(r[ii]); L = int(r[il])
                except ValueError: continue
                ok = v >= 80 and r[ik] == 'complete'
                if ok: s['confident copies (complete, >= 80 %)'] += 1; s['confident bp'] += L
                if r[ia] in PILOT:
                    a = arr[r[ia]]; a['copies'] += 1
                    if ok: a['conf'] += 1; a['conf_bp'] += L; a['fam'][famof.get((r[ia], r[ic]), 'no family')] += L
    return s, arr, red


def defs(D, G):
    cf = rd(os.path.join(D, G, 'classes_families.tsv'))
    out = dict(cf=cf, fam={(r['array_id'], r['monomer_class']): r['family'] for r in cf},
               families=rd(os.path.join(D, G, 'families.tsv')), subfamilies=rd(os.path.join(D, G, 'subfamilies.tsv')), letters=rd(os.path.join(D, G, 'letters.tsv')),
               pairs=rd(os.path.join(D, G, 'subfamily_pairs.tsv')), forms=rd(os.path.join(D, G, 'length_forms.tsv')), shifted=rd(os.path.join(D, G, 'shifted_readings.tsv')))
    out['subs_of'] = collections.defaultdict(list)
    for r in out['subfamilies']: out['subs_of'][r['family']].append(r['subfamily'])
    return out


def catalogue(run, G):
    cat = rd(os.path.join(run, 'cat59', f'59_catalogue_{G}.tsv')); c = collections.OrderedDict()
    sat = [r for r in cat if r['element_class'].split(':')[0] == 'satellite']
    c['catalogue runs'] = len(cat); c['satellite Mb'] = f"{sum(int(r['bp']) for r in sat) / 1e6:.3f}"
    c['satellite Mb, unit >= 100 bp'] = f"{sum(int(r['bp']) for r in sat if r['unit_class'] == 'satellite') / 1e6:.3f}"
    c['satellite families (family_v46)'] = len({r['family_v46'] for r in sat}); c['satellite families (family)'] = len({r['family'] for r in sat})
    c['gene-array Mb'] = f"{sum(int(r['bp']) for r in cat if r['element_class'].startswith('gene_array')) / 1e6:.3f}"
    return cat, c


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--v48', default=sc5.path('old_tree', '')); ap.add_argument('--v49', default=os.path.dirname(HERE))
    ap.add_argument('--defs48', default=''); ap.add_argument('--defs49', default=''); ap.add_argument('--arch48', default=''); ap.add_argument('--arch49', default='')
    ap.add_argument('--test2', default='', help='expected outcome build (default <v48>/denovo_final_lengthfirst_test2)'); ap.add_argument('--out', default='')
    a = ap.parse_args()
    V8, V9 = os.path.abspath(a.v48), os.path.abspath(a.v49)
    D8 = a.defs48 or os.path.join(V8, 'denovo_final_2026-11-17'); D9 = a.defs49 or (os.path.join(V9, 'denovo_final_v49') if os.path.isdir(os.path.join(V9, 'denovo_final_v49')) else newest_defs(V9))
    A8 = a.arch48 or os.path.join(V8, 'architecture_run_2026-11-17'); A9 = a.arch49 or os.path.join(V9, 'architecture_v49')
    T2 = a.test2 or os.path.join(V8, 'denovo_final_lengthfirst_test2'); OUT = a.out or os.path.join(V9, 'run', 'compare', 'v49_vs_v48')
    os.makedirs(OUT, exist_ok=True)
    say('compare_v49_v48.py PICKED: v4.8 root', V8, '| v4.9 root', V9); say('  definitions v4.8', D8, '| v4.9', D9 or 'NOT FOUND'); say('  architecture v4.8', A8, '| v4.9', A9)
    say('  expected-outcome build', T2, '| out', OUT)
    if not D9: raise SystemExit('no v4.9 definitions folder (denovo_final_*) found: run the definitions first')
    counts, fmap, known, regions, pilot = [], [], [], [], []
    for G in GEN:
        d8, d9, t2 = defs(D8, G), defs(D9, G), defs(T2, G)
        s8, p8, _ = step03(V8, G, d8['fam']); s9, p9, red9 = step03(V9, G, d9['fam'])
        for k in list(s9) + [k for k in s8 if k not in s9]: counts.append(dict(genome=G, level='step 03', item=k, v48=s8.get(k, 0), v49=s9.get(k, 0)))
        for nm, x8, x9 in (('supported classes', [r for r in d8['cf'] if r['family'] != 'unsupported'], [r for r in d9['cf'] if r['family'] != 'unsupported']),
                           ('families', d8['families'], d9['families']), ('subfamilies', d8['subfamilies'], d9['subfamilies']), ('letters', d8['letters'], d9['letters'])):
            counts.append(dict(genome=G, level='definitions', item=nm, v48=len(x8), v49=len(x9)))
        counts.append(dict(genome=G, level='definitions', item='families with >= 2 subfamilies', v48=sum(len(v) > 1 for v in d8['subs_of'].values()), v49=sum(len(v) > 1 for v in d9['subs_of'].values())))
        cat8, c8 = catalogue(os.path.join(V8, 'run'), G); cat9, c9 = catalogue(os.path.join(V9, 'run'), G)
        for k in c9: counts.append(dict(genome=G, level='catalogue', item=k, v48=c8[k], v49=c9[k]))
        # ---- family map v4.8 -> v4.9
        redmap = collections.defaultdict(set)
        for r in red9:
            if r.get('decision') != 'applied': continue
            for t in r['subunit_classes'].split(','):
                if t: redmap[(r['array_id'], r['parent_class'])].add(t.split('>')[-1])
        gb9 = {(r['array_id'], r['monomer_class']): int(r['good_bp']) for r in d9['cf']}
        tot = collections.Counter(); hit = collections.defaultdict(collections.Counter); followed = collections.Counter()
        for r in d8['cf']:
            if r['family'] == 'unsupported': continue
            k = (r['array_id'], r['monomer_class']); f = r['family']; b = int(r['good_bp']); tot[f] += b
            tg = [k] if k in d9['fam'] else [(k[0], t) for t in redmap.get(k, ())]
            if tg != [k] and tg: followed[f] += b
            tg = [t for t in tg if t in d9['fam']]
            if not tg: hit[f]['(class not in v4.9 definitions)'] += b; continue
            w = sum(gb9.get(t, 0) for t in tg) or len(tg)
            for t in tg: hit[f][d9['fam'][t]] += b * (gb9.get(t, 0) or 1) / w
        M = {}
        for f in sorted(tot, key=lambda f: -tot[f]):
            top = hit[f].most_common(3); best, bb = top[0] if top else ('none', 0); M[f] = best
            fmap.append(dict(genome=G, family_v48=f, confident_bp_v48=tot[f], family_v49=best, share=round(bb / max(1, tot[f]), 3), same_name=int(best == f),
                             bp_through_reduced_classes=int(followed[f]), other_v49_families=';'.join(f'{x}:{v / max(1, tot[f]):.2f}' for x, v in top[1:])))
        nfam = [r for r in fmap if r['genome'] == G]
        say(f'{G}: v4.8 families {len(nfam)}; same name in v4.9 {sum(r["same_name"] for r in nfam)}; renamed {sum(1 for r in nfam if not r["same_name"] and r["family_v49"] not in ("none", "unsupported", "(class not in v4.9 definitions)"))};'
            f' bp of v4.8 families reaching v4.9 through reduced classes {sum(r["bp_through_reduced_classes"] for r in nfam):,}')
        # ---- known pairs
        for g, f, what in SIX:
            if g != G: continue
            f9 = M.get(f, 'none'); fr = next((r for r in fmap if r['genome'] == G and r['family_v48'] == f), {})
            known.append(dict(genome=G, family_v48=f, known_as=what, subfamilies_v48=';'.join(sorted(d8['subs_of'].get(f, []))) or 'none',
                              expected_subfamilies_test2=';'.join(sorted(t2['subs_of'].get(f, []))) or 'none',
                              expected_pair_labels_test2=';'.join(f"{r['separated_by']}:{r['action']}" for r in t2['pairs'] if r['family'] == f) or 'none',
                              family_v49=f9, share_of_v48_bp=fr.get('share', ''), subfamilies_v49=';'.join(sorted(d9['subs_of'].get(f9, []))) or 'none',
                              pair_labels_v49=';'.join(f"{r['separated_by']}:{r['action']}" for r in d9['pairs'] if r['family'] == f9) or 'none',
                              length_forms_v49=sum(1 for r in d9['forms'] if r['family'] == f9), shifted_readings_v49=';'.join(f"{r['n_sub_units']}x{r['sub_unit_bp']}bp:{r['action']}" for r in d9['shifted'] if r['family'] == f9) or 'none',
                              same_count_as_expected=int(len(d9['subs_of'].get(f9, [])) == len(t2['subs_of'].get(f, [])))))
        # ---- candidate regions
        K8 = {r['chrom']: r for r in rd(os.path.join(V8, 'run', 'runs_of_record', G, 'centromere_check.tsv'))}
        K9 = {r['chrom']: r for r in rd(os.path.join(V9, 'run', 'runs_of_record', G, 'centromere_check.tsv'))}
        R8 = {r['chrom']: r for r in rd(os.path.join(A8, 'candidate_centromere_arrays.tsv')) if r['genome'] == G}
        R9 = {r['chrom']: r for r in rd(os.path.join(A9, 'candidate_centromere_arrays.tsv')) if r['genome'] == G}
        for ch in sorted(set(K8) | set(K9), key=lambda c: int(re.search(r'(\d+)$', c).group(1)) if re.search(r'(\d+)$', c) else 0):
            k8, k9, r8, r9 = K8.get(ch, {}), K9.get(ch, {}), R8.get(ch, {}), R9.get(ch, {})
            f8, f9 = k8.get('dominant_family', 'NA'), k9.get('dominant_family', 'NA')
            regions.append(dict(genome=G, chrom=ch, interval_v48=f"{k8.get('cen_start0', 'NA')}-{k8.get('cen_end', 'NA')}", interval_v49=f"{k9.get('cen_start0', 'NA')}-{k9.get('cen_end', 'NA')}",
                                verdict_v48=k8.get('verdict', 'NA'), verdict_v49=k9.get('verdict', 'NA'), dominant_family_v48=f8, dominant_family_v49=f9,
                                same_family_by_name=int(f8 == f9), same_family_through_map=int(M.get(f8, f8) == f9), satellite_share_v48=k8.get('support', 'NA'), satellite_share_v49=k9.get('support', 'NA'),
                                largest_region_locus_v48=r8.get('locus_id', 'NA'), largest_region_locus_v49=r9.get('locus_id', 'NA'), class_v48=r8.get('arch_class', 'NA'), class_v49=r9.get('arch_class', 'NA'),
                                region_family_v48=r8.get('dominant_family', 'NA'), region_family_v49=r9.get('dominant_family', 'NA')))
        rg = [r for r in regions if r['genome'] == G]
        say(f'{G}: synteny-inferred intervals {len(rg)}; dominant family same by name {sum(r["same_family_by_name"] for r in rg)}, through the family map {sum(r["same_family_through_map"] for r in rg)};'
            f' verdict changed {sum(r["verdict_v48"] != r["verdict_v49"] for r in rg)}')
        # ---- pilot arrays
        runs = {v: collections.defaultdict(list) for v in ('v48', 'v49')}
        for v, cat in (('v48', cat8), ('v49', cat9)):
            for r in cat: runs[v][r['array_id_v46']].append(r)
        for aid in PILOT:
            if not aid.startswith(G): continue
            row = dict(genome=G, array_id=aid)
            for v, p in (('v48', p8), ('v49', p9)):
                x = p.get(aid, dict(classes=set(), copies=0, conf=0, conf_bp=0, fam=collections.Counter())); rr = runs[v].get(aid, [])
                row.update({f'classes_{v}': len(x['classes']), f'subunit_classes_{v}': sum(bool(SUB.search(c)) for c in x['classes']), f'copies_{v}': x['copies'],
                            f'confident_copies_{v}': x['conf'], f'confident_bp_{v}': x['conf_bp'], f'top_families_{v}': ';'.join(f'{f}:{b}' for f, b in x['fam'].most_common(3)),
                            f'runs_{v}': len(rr), f'run_bp_{v}': sum(int(r['bp']) for r in rr), f'run_families_{v}': ';'.join(sorted({r['family_v46'] for r in rr}))})
            row['reductions_v49'] = ';'.join(f"{r['parent_class']}:{r['n_subunits']}x{r['subunit_bp']}:{r['unit_label']}:{r['decision']}" for r in red9 if r['array_id'] == aid) or 'none'
            pilot.append(row)
    for r in counts: r['change'] = change(r['v48'], r['v49'])
    def wr(name, rows):
        if not rows: say('  (no rows)', name); return
        with open(os.path.join(OUT, name), 'w', newline='', encoding='utf-8') as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(rows)
    for n, rows in (('counts.tsv', counts), ('family_map.tsv', fmap), ('known_pairs.tsv', known), ('candidate_regions.tsv', regions), ('pilot_arrays.tsv', pilot)): wr(n, rows)
    say('--- counts'); [say(f"  {r['genome']} {r['level']:11s} {r['item']:45s} {r['v48']} -> {r['v49']} ({r['change']})") for r in counts]
    say('--- known pairs'); [say(f"  {r['family_v48']} ({r['known_as']}): v4.8 {r['subfamilies_v48']} | expected {r['expected_subfamilies_test2']} | v4.9 {r['family_v49']} {r['subfamilies_v49']} | pairs {r['pair_labels_v49']} | shifted {r['shifted_readings_v49']}") for r in known]
    say('--- pilot arrays'); [say(f"  {r['array_id']}: classes {r['classes_v48']} -> {r['classes_v49']} (sub-unit {r['subunit_classes_v49']}), confident bp {r['confident_bp_v48']} -> {r['confident_bp_v49']}, runs {r['runs_v48']} -> {r['runs_v49']} | {r['reductions_v49']}") for r in pilot]
    open(os.path.join(OUT, 'summary.txt'), 'w', encoding='utf-8', newline='\n').write('\n'.join(LOG) + '\n')
    say('written', OUT)


LOG = []
if __name__ == '__main__':
    main()
