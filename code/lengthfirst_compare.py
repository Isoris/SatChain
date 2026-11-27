"""lengthfirst_compare.py (2026-11-17): a 'length first' build of denovo_final.py against an earlier build, family by family.
Reads both folders (classes_families.tsv, families.tsv, subfamilies.tsv, letters.tsv; of the new build also subfamily_pairs.tsv,
length_forms.tsv, shifted_readings.tsv) and the read-only prediction of pattern 4 (subfamily_recluster.tsv). Nothing is changed.
Outputs in <out>/:
  counts.tsv             families / subfamilies / letters per genome, before and after
  family_changes.tsv     one row per family that has >= 2 subfamilies in either build or whose class -> subfamily / letter grouping
                         changed: what happened, and whether pattern 4 predicted it
      outcome            same subfamilies | one subfamily now | fewer subfamilies | more subfamilies | regrouped | new split
      predicted          yes | no | no prediction   (pattern-4 call: kept -> same; lost -> one subfamily; changed -> any change;
                         'not comparable' and families without a row -> no prediction)
usage: lengthfirst_compare.py <old build dir (holds Gar/ Mac/)> <new build dir> <P4 defs dir (holds Gar/ Mac/ subfamily_recluster.tsv)> <out dir>"""
import sys, os, csv, collections
csv.field_size_limit(1 << 30)
OLD, NEW, P4, OUT = sys.argv[1:5]; os.makedirs(OUT, exist_ok=True)
rd = lambda p: list(csv.DictReader(open(p), delimiter='\t')) if os.path.exists(p) else []
def part(rows, col):
    """classes grouped by col -> set of frozensets (the grouping without its names)"""
    g = collections.defaultdict(set)
    for r in rows: g[r[col]].add((r['array_id'], r['monomer_class']))
    return {frozenset(v) for v in g.values()}
counts = []; ch = []
for G in ('Gar', 'Mac'):
    o = {k: rd(f'{OLD}/{G}/{k}.tsv') for k in ('classes_families', 'families', 'subfamilies', 'letters')}
    n = {k: rd(f'{NEW}/{G}/{k}.tsv') for k in ('classes_families', 'families', 'subfamilies', 'letters', 'subfamily_pairs', 'length_forms', 'shifted_readings')}
    for k in ('families', 'subfamilies', 'letters'): counts.append(dict(genome=G, level=k, before=len(o[k]), after=len(n[k]), difference=len(n[k]) - len(o[k])))
    pred = {r['family']: r for r in rd(f'{P4}/{G}/subfamily_recluster.tsv')}
    of = {r['family']: r for r in o['families']}; nf = {r['family']: r for r in n['families']}
    oc = collections.defaultdict(list); nc = collections.defaultdict(list)
    for r in o['classes_families']:
        if r['family'] != 'unsupported': oc[r['family']].append(r)
    for r in n['classes_families']:
        if r['family'] != 'unsupported': nc[r['family']].append(r)
    fam_same = {f: {(r['array_id'], r['monomer_class']) for r in v} for f, v in oc.items()} == {f: {(r['array_id'], r['monomer_class']) for r in v} for f, v in nc.items()}
    counts.append(dict(genome=G, level='class -> family assignment identical', before='', after='yes' if fam_same else 'NO', difference=''))
    pj = collections.defaultdict(list); lfm = collections.defaultdict(list); sh = collections.defaultdict(list)
    for r in n['subfamily_pairs']: pj[r['family']].append(r)
    for r in n['length_forms']: lfm[r['family']].append(r)
    for r in n['shifted_readings']: sh[r['family']].append(r)
    for f in sorted(set(of) | set(nf), key=lambda f: -int((of.get(f) or nf[f])['confident_bp'])):
        if f not in of or f not in nf: ch.append(dict(genome=G, family=f, outcome='family only in one build')); continue
        a, b = int(of[f]['n_subfamilies']), int(nf[f]['n_subfamilies']); ps_o, ps_n = part(oc[f], 'subfamily'), part(nc[f], 'subfamily'); pl_o, pl_n = part(oc[f], 'letter'), part(nc[f], 'letter')
        if a < 2 and b < 2 and pl_o == pl_n: continue
        out = 'same subfamilies' if ps_o == ps_n else 'new split' if a < 2 else 'one subfamily now' if b < 2 else 'fewer subfamilies' if b < a else 'more subfamilies' if b > a else 'regrouped'
        p = pred.get(f); call = p['subfamily_call'] if p else 'no row'
        if call == 'kept': pr = 'yes' if out == 'same subfamilies' else 'no'
        elif call == 'lost': pr = 'yes' if out == 'one subfamily now' else 'no'
        elif call == 'changed': pr = 'yes' if out != 'same subfamilies' else 'no'
        elif call.startswith('no subfamilies before; copy-level split present'): pr = 'no prediction (copy-level split was seen)' if out == 'new split' else ('yes' if out == 'same subfamilies' else 'no')
        elif call == 'no subfamilies before': pr = 'yes' if out == 'same subfamilies' else 'no'
        else: pr = 'no prediction'
        jn = [r for r in pj[f] if r['action'] != 'two subfamilies']; kp = [r for r in pj[f] if r['action'] == 'two subfamilies']
        ch.append(dict(genome=G, family=f, confident_bp=of[f]['confident_bp'], unit_bp=of[f]['rep_length_bp'], classes=of[f]['n_classes'], subfamilies_before=a, subfamilies_after=b, letters_before=of[f]['n_letters'], letters_after=nf[f]['n_letters'],
                       letters_grouping_same='yes' if pl_o == pl_n else 'no', status_before=of[f]['positional_status'], status_after=nf[f]['positional_status'], linked_before=of[f]['diagnostic_positions'], linked_after=nf[f]['diagnostic_positions'],
                       length_events_called=nf[f].get('length_events_called', 'NA'), event_characters_linked=nf[f].get('length_event_characters_linked', 'NA'), columns_masked=nf[f].get('columns_masked', 'NA'),
                       outcome=out, pattern4_call=call, predicted=pr, groups_joined='; '.join(f"{r['separated_by']} ({r['copies_1']} / {r['copies_2']} copies)" for r in jn) or 'none',
                       pairs_kept='; '.join(sorted(collections.Counter(r['separated_by'] for r in kp).elements())) and '; '.join(f'{k} x{v}' for k, v in collections.Counter(r['separated_by'] for r in kp).most_common()) or 'none',
                       length_forms='; '.join(f"{r['subfamily'].split('.')[-1]}: {r['form_length_bp']} bp x{r['copies']} [{r['event_name']}]" for r in lfm[f]) or 'none',
                       shifted_readings='; '.join(f"{r['found_in']}: shift {r['shift_sub_units']} of {r['n_sub_units']} sub-units, {r['copies_1']} / {r['copies_2']} copies" for r in sh[f]) or 'none'))
def wr(p, rows):
    cols = []
    for r in rows:
        for c in r:
            if c not in cols: cols.append(c)
    with open(p, 'w', newline='\n') as fh:
        fh.write('\t'.join(cols) + '\n')
        for r in rows: fh.write('\t'.join(str(r.get(c, '')) for c in cols) + '\n')
wr(f'{OUT}/counts.tsv', counts); wr(f'{OUT}/family_changes.tsv', ch)
for r in counts: print(r['genome'], r['level'], r['before'], '->', r['after'])
print('families listed', len(ch), dict(collections.Counter((r.get('outcome'), r.get('predicted')) for r in ch)))
for r in ch:
    if 'subfamilies_before' in r: print(f"{r['family']:13s} {r['subfamilies_before']}->{r['subfamilies_after']} V, {r['letters_before']}->{r['letters_after']} L | {r['outcome']} | P4: {r['pattern4_call'][:40]} | predicted {r['predicted']} | joined: {r['groups_joined']} | kept: {r['pairs_kept']} | {r['status_after']}")
