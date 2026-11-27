"""subfamily_check.py (2026-11-17): what separates the subfamilies of each family. One row per pair of sibling subfamilies, with a call:
  substitutions            the pair differs by linked base changes (a subfamily in the sense of the definition)
  length + substitutions   both
  length form              the pair differs by one insertion / deletion only (the linked positions are that indel counted many times)
  same sequence, shifted   the unit is n x a shorter period and one group is the other read k sub-units later (phase artefact)
  no fixed difference      nothing separates the consensuses
Inputs (found in the project folder): the length-variant tables (group_pairs.tsv, subfamily_recluster.tsv) and the hidden-multiple
phase table (phase_artefacts.tsv). Nothing is applied to the definitions. Output: monomer_levels_*/subfamily_check.tsv
usage: subfamily_check.py [out folder]"""
import sys, os, csv, glob, collections
R = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); OUT = sys.argv[1] if len(sys.argv) > 1 else f'{R}/monomer_levels_2026-11-17'; os.makedirs(OUT, exist_ok=True)
def newest(pat):
    h = glob.glob(f'{R}/{pat}'); return max(h, key=os.path.getmtime) if h else None
rd = lambda f: list(csv.DictReader(open(f), delimiter='\t')) if f and os.path.exists(f) else []
P4 = os.path.dirname(os.path.dirname(os.path.dirname(newest('patterns_*/P4_length_variants/defs17/*/group_pairs.tsv')))); ph = rd(newest('patterns_*/P1_hidden_multiples/phase_artefacts.tsv'))
shift = {frozenset(v for v in r.values() if v and '.V' in v and v.count('.') == 1) for r in ph}; rows = []
for G in ('Gar', 'Mac'):
    rc = {r['family']: r for r in rd(f'{P4}/defs17/{G}/subfamily_recluster.tsv')}
    for r in rd(f'{P4}/defs17/{G}/group_pairs.tsv'):
        if r['level'] != 'subfamily': continue
        c = rc.get(r['family'], {}); cat = r['category']
        call = 'same sequence, shifted' if frozenset((r['group_1'], r['group_2'])) in shift else {'length only': 'length form', 'substitutions only': 'substitutions'}.get(cat, cat)
        rows.append(dict(genome=G, family=r['family'], subfamily_1=r['group_1'], subfamily_2=r['group_2'], call=call, copies_1=r['copies_1'], copies_2=r['copies_2'], unit_bp=r['unit_bp'], median_length_1=r['median_length_1'],
                         median_length_2=r['median_length_2'], fixed_length_events=r['fixed_length_events'], substitution_differences=r['substitution_differences'], indel_driven_share_of_linked_positions=c.get('indel_driven_share', 'NA'),
                         split_without_indel_columns=c.get('subfamily_call', 'NA')))
rows.sort(key=lambda r: (r['call'] == 'substitutions', r['call'] == 'length + substitutions', r['genome'], r['family']))
with open(f'{OUT}/subfamily_check.tsv', 'w', newline='\n') as fh:
    w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(list(rows[0])); [w.writerow(list(r.values())) for r in rows]
for G in ('Gar', 'Mac'): print(G, dict(collections.Counter(r['call'] for r in rows if r['genome'] == G)))
for r in rows:
    if r['call'] not in ('substitutions', 'length + substitutions'): print(f"  {r['call']:24s} {r['subfamily_1']} / {r['subfamily_2']}  copies {r['copies_1']} / {r['copies_2']}  length {r['median_length_1']} / {r['median_length_2']} bp  {r['fixed_length_events']}")
print('written', f'{OUT}/subfamily_check.tsv')
