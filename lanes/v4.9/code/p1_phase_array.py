"""p1_phase_array.py (2026-11-17, pattern 1, check of a phase artefact at the monomer level): the arrays of one multiple family
read as a string of sub-unit STATES in genome order, from the post-hoc table subunit_copies_<G>.tsv.gz.
States = the sub-units of the family's class whose slots are most distinct in the copies (slot_pairs_<G>.tsv); every sub-unit copy
of every class of the family goes to the nearest state (edits; tie = '?'). Reported per array: the state string, the share of
neighbouring sub-unit copies (touching in the genome) that follow the cyclic order (state s then s + 1), the breaks, and for every
class / subfamily the state of the first sub-unit of its units (= the phase in which the unit is read).
Output: phase_array_<family>.tsv (one row per array and class), phase_array_<family>_strings.txt
usage: p1_phase_array.py <G> <family>"""
import sys, os, csv, gzip, collections
import edlib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p1_common as c
G, F = sys.argv[1:3]
cls = {r['key']: r for r in c.load_classes(G) if r['family'] == F}
calls = {r['class']: r for r in csv.DictReader(open(f'{c.OUT}/calls_{G}.tsv'), delimiter='\t') if r['class'] in cls and int(r['n']) > 1}
spec = collections.defaultdict(list)
for r in csv.DictReader(open(f'{c.OUT}/slot_pairs_{G}.tsv'), delimiter='\t'):
    if r['class'] in calls: spec[r['class']].append(float(r['share_i_nearer_own']) + float(r['share_j_nearer_own']) - 1)
ref = max(spec, key=lambda k: min(spec[k])); R = calls[ref]; b = [int(x) for x in R['boundaries'].split(',')]; n = len(b) - 1
st = [cls[ref]['sequence'][b[i]:b[i + 1]] for i in range(n)]; ABC = 'XYZWVUTS'
seqof = {}
rows = collections.defaultdict(list)
import io
with gzip.open(f'{c.OUT}/subunit_copies_{G}.tsv.gz', 'rt') as fh:
    for r in csv.DictReader(fh, delimiter='\t'):
        if r['family'] == F: rows[r['array_id']].append(r)
# sub-unit sequences are not stored in the table: read them back from the unit copies
want = {(r['array_id'], r['unit_start0']): None for a in rows.values() for r in a}
for d in (f'{c.V}/out/fClaHyb_{G}_satellites', f'{c.V}/new03_{G}'):
    with open(d + '/03_monomer_copies.tsv', newline='') as fh:
        rd = csv.reader(fh, delimiter='\t'); h = next(rd); ia, ist, isq = h.index('array_id'), h.index('genomic_start_0based'), h.index('sequence')
        for r in rd:
            if (r[ia], r[ist]) in want: want[(r[ia], r[ist])] = r[isq].upper()
out = open(f'{c.OUT}/phase_array_{F}.tsv', 'w', newline='\n'); txt = open(f'{c.OUT}/phase_array_{F}_strings.txt', 'w', newline='\n')
out.write('family\tarray_id\tchrom\tstate_reference_class\tn_states\tsubunit_copies\ttouching_neighbour_pairs\tpairs_in_cyclic_order\tshare_cyclic\tsame_state_twice\tmonomer_class\tsubfamily\tunits\tunits_by_first_state\n')
for a, rs in rows.items():
    rs.sort(key=lambda r: int(r['subunit_start0'])); lab = []
    for r in rs:
        u = want[(a, r['unit_start0'])]; gs, ge = int(r['unit_start0']), int(r['unit_end']); s0, s1 = int(r['subunit_start0']), int(r['subunit_end'])
        sq = u[s0 - gs:s1 - gs] if r['strand'] == '+' else u[ge - s1:ge - s0]
        d = [edlib.align(sq, x, mode='NW', task='distance')['editDistance'] for x in st]; m = min(d)
        lab.append(ABC[d.index(m)] if d.count(m) == 1 else '?')
    step = +1 if rs[0]['strand'] == '+' else -1; tp = cyc = same = 0
    for i in range(1, len(rs)):
        if int(rs[i]['subunit_start0']) != int(rs[i - 1]['subunit_end']) or '?' in (lab[i], lab[i - 1]): continue
        tp += 1; x, y = ABC.index(lab[i - 1]), ABC.index(lab[i]); cyc += (y - x) % n == step % n; same += x == y
    first = collections.defaultdict(collections.Counter)
    for r, l in zip(rs, lab):
        if r['slot'] == '1': first[r['monomer_class']][l] += 1
    for k, cnt in sorted(first.items()):
        out.write(f"{F}\t{a}\t{rs[0]['chrom']}\t{ref}\t{n}\t{len(rs)}\t{tp}\t{cyc}\t{cyc / max(1, tp):.3f}\t{same}\t{k}\t{cls[a + '|' + k]['subfamily']}\t{sum(cnt.values())}\t{';'.join(f'{x}:{v}' for x, v in cnt.most_common())}\n")
    s = ''.join(lab if step == 1 else lab[::-1]); txt.write(f'>{a} {rs[0]["chrom"]} states of {len(rs)} sub-unit copies in unit orientation (X.. = sub-units 1.. of {ref}; ? = tie)\n{s}\n')
    print(a, len(rs), 'sub-unit copies; cyclic', cyc, 'of', tp, 'touching pairs; same state twice', same, '|', {k: dict(v) for k, v in first.items()})
out.close(); txt.close()
