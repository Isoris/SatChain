#!/usr/bin/env python3
"""locus_table.py (SatChain v5.0, 2026-11-25; rewritten 2026-11-26 for the non-exclusive fork): THE MERGE. One coordinate-linked locus
table in which the two ways of the chain (monomer way -> satDNA library; E way -> E library) meet, so that run, chromosome and genome
views hold both. It reads ONE input per genome: rejoin/feature_layers_<G>.tsv (rejoin_layers.py), the table of feature layers.

2026-11-26 changes (author: the fork has no lanes; unit length decides nothing):
  - the four separate inputs (catalogue, route_segments.tsv, <G>_compounds.tsv, catalogue_all.tsv) are replaced by the feature layers;
  - there is NO 'path' any more (it was the 100-bp lane of sizerule.route). Column 'way' says which way produced an object
    (monomer_way = satDNA library layers; E_way = E library layers; annotation);
  - report columns, none of them a selection: n_<layer> (row counts) and <layer>_union_bp per layer; run and class-segment bp per
    evidence label and per size bin under BOTH rule sets. EVERY bp value is the UNION of the intervals clipped to the locus and is
    named *_union_bp (review finding 9: overlapping class segments were added twice); two labels can still cover the same bp;
  - new per locus: layers_present, E_families (E library id : copies), n_E_copies, compound modules with module support, motifs
    (union bp of EXACT tracts: the layer motif_tract no longer holds seeds);
  - 'composition' rests on E ELEMENTS (an E_element copy or a block of class compound), not on tracts or seeds, which are almost
    everywhere (review finding 16): monomer way + E elements | monomer way + motif tracts | monomer way only | E elements only | ...
  - assembly gaps come from the gap layer; a gap that OVERLAPS the space between two objects splits (also one that starts earlier).
Key = coordinates, never a family name and never an old id (old ids are crosswalk columns).

LOCUS = objects of the FORMING layers of one chromosome whose gaps are <= --gap bp, never joined across an assembly gap.
  --forming (default monomer_run,compound_block,class_segment): the layers that form loci. Every other layer (motif_tract,
  E_element, compound_module, interruption, gap, and the architecture loci) is ATTACHED to the ONE locus it overlaps most; it never
  forms or extends a locus (arch_layers.py counts by overlap instead: a feature that spans two architecture loci is counted in both;
  the two rules are stated in both scripts). The forming set is a parameter, not a finding (locus_table_params.tsv records it).
  --gap is a parameter too: locus_distance_sweep.tsv gives the number of loci and the share with monomer way + E elements for
  0 / 2 / 5 / 10 / 20 / 50 kb (default 20 kb = the regrouping distance of the architecture layer; DECISION D9).
Nothing is dropped: every object is in locus_objects.tsv with a locus id, or with locus 'none' and the reason.
A layer whose source was absent in the rejoin (rejoin/sources.tsv, state absent) gets BLANK counts in every locus, never 0; a missing
optional input (global ids, architecture loci) is a line of INPUTS_MISSING.txt.
MEMORY: one chromosome of the feature table is held at a time (the table is written chromosome by chromosome by the rejoin).
Also writes architecture_x_family.tsv: architecture class x local family (and the cross-species state of the family), loci per genome.
2026-12-02 (lane L23; author: the cross-species classification is a downstream layer): the LOCAL family is always written; the merge needs no
global id. Without --xsp (the core stage) every cross-species cell says NOT_RUN, an object without a local family says NOT_APPLICABLE; with
--xsp <library> the cells hold the state of the family (layer_states.FAMILY) and, where the state carries one, the provisional id.
usage: locus_table.py --run <run root> --out <dir> [--genomes G ...] [--gap 20000] [--arch <dir>] [--xsp <library dir>] [--rejoin <dir>]
                      [--forming monomer_run,compound_block,class_segment]"""
import argparse, bisect, collections, csv, itertools, os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sc5, sizerule
import layers_common as LC
import layer_states as LS
csv.field_size_limit(1 << 30); TAB = '\t'
LAYERS = ['monomer_run', 'class_segment', 'motif_tract', 'E_element', 'compound_block', 'compound_module', 'interruption', 'gap']
WAY = {'monomer_run': 'monomer_way', 'class_segment': 'monomer_way', 'interruption': 'monomer_way', 'motif_tract': 'E_way', 'E_element': 'E_way', 'compound_block': 'E_way', 'compound_module': 'E_way',
       'gap': 'annotation', 'arch': 'annotation'}
SWEEP = (0, 2000, 5000, 10000, 20000, 50000)
OC = ['genome', 'locus_id', 'layer', 'object_id', 'chrom', 'start0', 'end', 'way', 'forming', 'family', 'global_family', 'unit_bp', 'unit_class', 'element_class', 'old_id', 'evidence_label', 'library', 'library_id',
      'size_bin_legacy_v49', 'size_bin_design', 'motif', 'detail', 'cross_species_state']
BYCOLS = [f'{nm}_union_bp_by_{c}' for nm in ('run', 'segment') for c in ('evidence_label', 'size_bin_legacy_v49', 'size_bin_design')]
# 2026-12-01 (contract v1, row C9: REVISE): the column was named n_compound_modules_supported until 2026-11-30. It counts the compound modules
# whose module test PASSED (status test=module_support...), a raw test result: 'supported' read as the evidence status SUPPORTED, which it is
# not (the promoted count is n_compound_modules_promoted). Same values, same position in the table; only the header changed. A table written
# before this date carries the old header (MODULES_TEST_PASSED_OLD): no script of the tree reads the column by name.
MODULES_TEST_PASSED = 'n_compound_modules_test_passed'; MODULES_TEST_PASSED_OLD = 'n_compound_modules_supported'
LCOLS = (['genome', 'locus_id', 'chrom', 'start0', 'end', 'span_bp', 'coord_version', 'composition', 'layers_present', 'n_layers', 'forming_layers', 'n_runs'] + [c for l in LAYERS for c in (f'n_{l}', f'{l}_union_bp')] + BYCOLS +
         ['families', 'global_families', 'cross_species_states', 'n_compound_blocks', 'compound_block_classes', 'E_classes', 'E_families', 'n_E_families', 'n_E_copies', MODULES_TEST_PASSED, 'motifs_union_bp', 'architecture_loci',
          'architecture_classes', 'old_array_ids', 'n_compound_modules_promoted'])     # 2026-11-29: added at the end; n_compound_modules_test_passed = the module test passed (raw result, kept), _promoted = entries of the library of record (gate gpromote)


def rd(p):
    if not os.path.exists(p): return []
    with open(p, encoding='utf-8') as fh: return list(csv.DictReader((l for l in fh if not l.startswith('#')), delimiter=TAB))


def wr(p, cols, rows):
    with open(p, 'w', encoding='utf-8', newline='\n') as fh:
        fh.write(TAB.join(cols) + '\n')
        for r in rows: fh.write(TAB.join(str(r.get(c, '')) for c in cols) + '\n')


def gap_between(gaps, lo, hi):
    """is there an assembly gap in the space between two objects (first ends at lo, second starts at hi)? gaps = sorted, non-overlapping
    (start, end). CHANGED 2026-11-29 (decision HOR10, F0 inventory): the test is CLOSED at both ends, so a zero-length contig join
    lying exactly at lo or at hi, and a join between two abutting objects (lo == hi), is seen; before, such a join was missed."""
    if hi < lo or not gaps: return False
    i = bisect.bisect_right(gaps, (hi, float('inf')))          # gaps[:i] start at or before hi; the last of them has the largest end
    if i == 0: return False
    s, e = gaps[i - 1]
    return e > lo or (s == e and s >= lo)


def cluster(objs, gap, gaps):
    """objs sorted by (chrom, start): yield lists; a join needs distance <= gap and no assembly gap in the space between the two objects"""
    cur, end, chrom = [], -1, None
    for o in objs:
        split = chrom != o['chrom'] or o['start0'] - end > gap
        if not split and o['start0'] >= end and gap_between(gaps.get(o['chrom'], []), end, o['start0']): split = True
        if split and cur: yield cur; cur = []
        if split: end = -1
        cur.append(o); end = max(end, o['end']); chrom = o['chrom']
    if cur: yield cur


def top(c, k=None): return ';'.join(f'{a}:{b}' for a, b in sorted(c.items(), key=lambda kv: (-kv[1], str(kv[0])))[:k])


class CrossSpecies(dict):
    """(genome, local family) -> provisional global id, and the state of every family. layer = NOT_RUN without a library. Never a blank cell."""
    def __init__(self, lib=''):
        super().__init__(); self.layer = 'NOT_RUN'; self.states = {}; self.src = ''
        p, q = (os.path.join(lib, 'family_states.tsv'), os.path.join(lib, 'global_ids.tsv')) if lib else ('', '')
        if lib and os.path.exists(p):
            self.layer = 'RUN'; self.src = p
            for r in rd(p):
                self.states[(r['genome'], r['local_family'])] = r['family_state']
                if r['global_id']: self[(r['genome'], r['local_family'])] = r['global_id']
        elif lib and os.path.exists(q):      # a library of another reading: its ids as they stand, the library status as the state
            self.layer = 'RUN'; self.src = q
            for r in rd(q):
                if r['level'] == 'family' and not r['successor']:
                    self.states[(r['genome'], r['local_id'])] = f"{r.get('id_edge_reading') or 'standard'} reading: {r['status']}"
                    if r['global_id']: self[(r['genome'], r['local_id'])] = r['global_id']


def xs_state(gid, G, f):
    if not f: return 'NOT_APPLICABLE'
    return 'NOT_RUN' if getattr(gid, 'layer', 'NOT_RUN') == 'NOT_RUN' else gid.states.get((G, f), 'NOT_CLASSIFIED')


def xs_id(gid, G, f): return gid.get((G, f), '') or xs_state(gid, G, f)      # the id, or the reason there is none


def is_E(o): return o['layer'] == 'E_element' or (o['layer'] == 'compound_block' and o['element_class'] == 'compound')


def composition(c):
    mono = any(o['way'] == 'monomer_way' for o in c); E = any(is_E(o) for o in c); tr = any(o['layer'] == 'motif_tract' for o in c)
    if mono: return 'monomer way + E elements' if E else 'monomer way + motif tracts' if tr else 'monomer way only'
    return 'E elements only' if E else 'motif tracts only' if tr else 'E-way blocks only' if any(o['way'] == 'E_way' for o in c) else 'annotation only'


def locus_row(G, lid, ch, lo, hi, c, FORM, absent, gid, coord):
    by = collections.defaultdict(list)
    for o in c: by[o['layer']].append(o)
    runs = by['monomer_run']; segs = by['class_segment']
    cl = lambda L: [(max(lo, o['start0']), min(hi, o['end'])) for o in L if min(hi, o['end']) > max(lo, o['start0'])]
    row = dict(genome=G, locus_id=lid, chrom=ch, start0=lo, end=hi, span_bp=hi - lo, coord_version=coord, composition=composition(c), layers_present=';'.join(l for l in LAYERS if by[l]),
               n_layers=sum(1 for l in LAYERS if by[l]), forming_layers=';'.join(l for l in LAYERS if l in FORM and by[l]), n_runs='' if 'monomer_run' in absent else len(runs))
    for l in LAYERS:
        if l in absent: row[f'n_{l}'] = row[f'{l}_union_bp'] = ''; continue
        row[f'n_{l}'] = len(by[l]); row[f'{l}_union_bp'] = LC.union_bp(cl(by[l]))
    for nm, L, ly in (('run', runs, 'monomer_run'), ('segment', segs, 'class_segment')):
        for col in ('evidence_label', 'size_bin_legacy_v49', 'size_bin_design'):
            k = collections.defaultdict(list)
            for o in L: k[o[col] or 'none'].append(o)
            row[f'{nm}_union_bp_by_{col}'] = '' if ly in absent else top({a: LC.union_bp(cl(v)) for a, v in k.items()})
    fams = collections.defaultdict(list)
    for o in runs:
        if o['family']: fams[o['family']].append(o)
    fams = collections.Counter({f: LC.union_bp(cl(v)) for f, v in fams.items()})
    ec = collections.Counter(o['library_id'] or 'no_library_id' for o in by['E_element']); mot = collections.defaultdict(list)
    for o in by['motif_tract']: mot[o['motif']].append(o)
    A = lambda l, v: '' if l in absent else v
    row.update(families=';'.join(f for f, _ in fams.most_common(6)), global_families=';'.join(dict.fromkeys(xs_id(gid, G, f) for f, _ in fams.most_common(6))) or 'NOT_APPLICABLE',
               cross_species_states=';'.join(f'{f}:{xs_state(gid, G, f)}' for f, _ in fams.most_common(6)) or 'NOT_APPLICABLE',
               n_compound_blocks=A('compound_block', len(by['compound_block'])), compound_block_classes=A('compound_block', top(collections.Counter(o['element_class'] for o in by['compound_block']))),
               E_classes=A('compound_block', top(collections.Counter(o['status'].replace('calibrated=', '') for o in by['compound_block'] if o['element_class'] == 'compound'))),
               E_families=A('E_element', top(ec)), n_E_families=A('E_element', len(ec)), n_E_copies=A('E_element', sum(ec.values())),
               n_compound_modules_promoted=A('compound_module', sum(1 for o in by['compound_module'] if o.get('promotion_state') == 'PROMOTED')),
               motifs_union_bp=A('motif_tract', top({m: LC.union_bp(cl(v)) for m, v in mot.items()}, 6)), architecture_loci=';'.join(o['object_id'] for o in by['arch']),
               architecture_classes=';'.join(o['element_class'] for o in by['arch']),
               old_array_ids=';'.join(list(dict.fromkeys(x for o in c if o['layer'] in FORM for x in str(o['old_id']).split(';') if x and not x.startswith('...')))[:8]))
    row[MODULES_TEST_PASSED] = A('compound_module', sum(1 for o in by['compound_module'] if o['status'].startswith('test=module_support')))      # contract C9: test passed, not an evidence status
    return row


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--run', default=None); ap.add_argument('--out', required=True); ap.add_argument('--genomes', nargs='*'); ap.add_argument('--gap', type=int, default=20000)
    ap.add_argument('--arch', default=''); ap.add_argument('--xsp', default=''); ap.add_argument('--rejoin', default='')
    ap.add_argument('--forming', default='monomer_run,compound_block,class_segment', help='layers that form loci (comma list); every other layer is attached')
    a = ap.parse_args(); R = a.run or sc5.run_root(); os.makedirs(a.out, exist_ok=True); GEN = a.genomes or sc5.genomes(); RJ = a.rejoin or f'{R}/rejoin'; t0 = time.time()
    FORM = [x for x in a.forming.split(',') if x]; bad = [x for x in FORM if x not in LAYERS]
    if bad: sys.exit(f'!! --forming: unknown layer(s) {bad}; layers: {LAYERS}')
    act = sizerule.active(); missing = []
    gid = CrossSpecies(a.xsp)      # only when --xsp is given: the merge belongs to the annotation core
    if gid.layer == 'NOT_RUN': missing.append(f'all: cross-species layer ({a.xsp or "no --xsp"}): global_family, global_families and the cross-species states say NOT_RUN; local families are written')
    arch_all = rd(os.path.join(a.arch, 'loci.tsv')) if a.arch else []
    if not arch_all: missing.append(f'all: architecture loci ({os.path.join(a.arch, "loci.tsv") if a.arch else "no --arch"}): architecture_loci / architecture_classes BLANK, architecture_x_family.tsv empty')
    srcrows = rd(os.path.join(RJ, 'sources.tsv')); loci = []; sweep = []; nobj = collections.Counter()
    fo = open(os.path.join(a.out, 'locus_objects.tsv'), 'w', encoding='utf-8', newline='\n'); fo.write(TAB.join(OC) + '\n')
    for G in GEN:
        pf = os.path.join(RJ, f'feature_layers_{G}.tsv')
        if not os.path.exists(pf): missing.append(f'{G}: {pf} (stage rejoin): no locus for this genome'); continue
        absent = {r['layer'] for r in srcrows if r['genome'] == G and r['layer'] and r['state'] == 'absent'} - {r['layer'] for r in srcrows if r['genome'] == G and r['layer'] and r['state'] != 'absent'}
        for l in sorted(absent): missing.append(f'{G}: layer {l}: source absent in the rejoin (counts BLANK, not zero)' + ('; loci may join across assembly gaps' if l == 'gap' else ''))
        try: coord = sc5.g(G, 'assembly', '')
        except KeyError: coord = ''
        archG = collections.defaultdict(list)
        for r in arch_all:
            if r['genome'] == G: archG[r['chrom']].append(r)
        SW = {d: [0, 0] for d in SWEEP}; nloc = 0
        def do_chrom(ch, rows):
            nonlocal nloc
            gaps = []; objs = []
            for r in rows:
                ly = r['layer']; s, e = int(r['start0']), int(r['end'])
                if ly == 'gap': gaps.append((s, e))
                fam = r['library_id'] if r['library'] == 'satDNA' else ''
                objs.append(dict(genome=G, layer=ly, object_id=r['feature_id'], chrom=ch, start0=s, end=e, way=WAY.get(ly, 'annotation'), forming=ly in FORM, family=fam, global_family=xs_id(gid, G, fam), cross_species_state=xs_state(gid, G, fam),
                                 unit_bp=r['unit_bp'], unit_class=r.get('size_bin_' + act, ''), element_class=r['feature_class'], old_id=r['array_id'], evidence_label=r['evidence_label'], library=r['library'],
                                 library_id=r['library_id'], promotion_state=r.get('promotion_state', ''), size_bin_legacy_v49=r['size_bin_legacy_v49'], size_bin_design=r['size_bin_design'], motif=r['motif'], status=r['status'],
                                 detail=(r['status'] + ';' if r['status'] else '') + r['detail']))
            gaps.sort(); G_ = {ch: gaps}
            for r in archG.pop(ch, []):
                objs.append(dict(genome=G, layer='arch', object_id=r['locus_id'], chrom=ch, start0=int(r['start0']), end=int(r['end']), way='annotation', forming=False, family=r.get('dominant_family', ''),
                                 global_family=xs_id(gid, G, r.get('dominant_family', '')), cross_species_state=xs_state(gid, G, r.get('dominant_family', '')), unit_bp=r.get('unit_bp_mode', ''), unit_class='', element_class=r.get('arch_class', ''), old_id=r['locus_id'],
                                 evidence_label='', library='', library_id='', size_bin_legacy_v49='', size_bin_design='', motif='', status='',
                                 detail=f"class {r.get('arch_class', '')} margin {r.get('margin', '')} borderline {r.get('borderline', '')}"))
            form = sorted((o for o in objs if o['forming']), key=lambda o: (o['start0'], o['end']))
            eidx = LC.Index()
            for o in objs:
                if is_E(o): eidx.add(ch, o['start0'], o['end'])
            eidx.finish()
            for d in SWEEP:
                for c in cluster(form, d, G_):
                    SW[d][0] += 1
                    if any(o['way'] == 'monomer_way' for o in c) and (any(is_E(o) for o in c) or eidx.q(ch, min(o['start0'] for o in c), max(o['end'] for o in c))): SW[d][1] += 1
            spans = []; members = {}
            for c in cluster(form, a.gap, G_):
                nloc += 1; lid = f'{G}_LOC{nloc:06d}'; lo = min(o['start0'] for o in c); hi = max(o['end'] for o in c)
                for o in c: o['locus_id'] = lid
                spans.append((lo, hi, lid)); members[lid] = list(c)
            spans.sort()
            for o in objs:      # non-forming objects: attached to the ONE locus they overlap most
                if o['forming']: continue
                best, bov = 'none', 0; i = max(0, bisect.bisect_left(spans, (o['start0'], -1, '')) - 1)
                for lo, hi, lid in spans[i:]:
                    if lo >= o['end']: break
                    ov = min(hi, o['end']) - max(lo, o['start0'])
                    if ov > bov: best, bov = lid, ov
                o['locus_id'] = best
                if best == 'none': o['detail'] = 'no forming object overlaps' + ('; ' + o['detail'] if o['detail'] else '')
                else: members[best].append(o)
            for lo, hi, lid in spans: loci.append(locus_row(G, lid, ch, lo, hi, members[lid], FORM, absent, gid, coord))
            for o in sorted(objs, key=lambda o: (o['start0'], o['end'], o['layer'], o['object_id'])):
                o['forming'] = 'yes' if o['forming'] else 'no'; fo.write(TAB.join(str(o.get(c, '')) for c in OC) + '\n'); nobj[G] += 1
        with open(pf, encoding='utf-8', newline='') as fh:
            for ch, rows in itertools.groupby(csv.DictReader((l for l in fh if not l.startswith('#')), delimiter=TAB), key=lambda r: r['chrom']): do_chrom(ch, rows)
        for ch in sorted(archG): do_chrom(ch, [])      # architecture loci on a chromosome without a feature row: kept, locus 'none'
        for d in SWEEP: sweep.append(dict(genome=G, gap_bp=d, loci=SW[d][0], loci_with_both_ways=SW[d][1], share_with_both_ways=round(SW[d][1] / SW[d][0], 3) if SW[d][0] else '', forming_layers=','.join(FORM),
                                          used='yes' if d == a.gap else ''))
    fo.close()
    wr(os.path.join(a.out, 'locus_table.tsv'), LCOLS, loci)
    wr(os.path.join(a.out, 'locus_distance_sweep.tsv'), ['genome', 'gap_bp', 'loci', 'loci_with_both_ways', 'share_with_both_ways', 'forming_layers', 'used'], sweep)
    wr(os.path.join(a.out, 'locus_table_params.tsv'), ['parameter', 'value', 'note'], [
        dict(parameter='forming_layers', value=','.join(FORM), note='layers that form loci; all other layers are attached to the ONE locus they overlap most (a parameter, not a finding)'),
        dict(parameter='gap_bp', value=a.gap, note='objects of the forming layers closer than this are one locus, never across an assembly gap; see locus_distance_sweep.tsv'),
        dict(parameter='both_ways', value='monomer-way object + E element', note='loci_with_both_ways and composition count an E_element copy or a block of class compound, not tracts'),
        dict(parameter='size_rule_active', value=act, note='only for the column unit_class of locus_objects.tsv; both size bins are columns, none selects'),
        dict(parameter='cross_species_columns', value=gid.layer, note=f'global_family, global_families, cross_species_state(s): {LC.norm(gid.src) if gid.src else LS.CELL["NOT_RUN"]}; ids are provisional assignments of the library'),
        dict(parameter='rejoin', value=LC.norm(RJ), note='feature_layers_<G>.tsv read from here'),
        dict(parameter='peak_memory_mb', value=LC.peak_mb(), note=f'{round(time.time() - t0)} s')])
    m = collections.Counter()
    for r in arch_all:
        if r['genome'] in GEN: m[(r['genome'], r.get('arch_class', ''), xs_id(gid, r['genome'], r.get('dominant_family', '')), r.get('dominant_family', ''))] += 1
    wr(os.path.join(a.out, 'architecture_x_family.tsv'), ['genome', 'architecture_class', 'global_family', 'local_family', 'loci'],
       [dict(genome=k[0], architecture_class=k[1], global_family=k[2], local_family=k[3], loci=v) for k, v in sorted(m.items())])
    open(os.path.join(a.out, 'INPUTS_MISSING.txt'), 'w', encoding='utf-8').write('\n'.join(missing) + ('\n' if missing else 'none\n'))
    for G in GEN:
        n = collections.Counter(l['composition'] for l in loci if l['genome'] == G)
        print(f'{G}: {sum(n.values())} loci at gap {a.gap} bp (forming: {",".join(FORM)}): ' + ', '.join(f'{k} {v}' for k, v in n.most_common()) + f'; objects {nobj[G]}')
    print(f'{round(time.time() - t0)} s; peak memory {LC.peak_mb()} MB')
    if missing: print('inputs missing or layers absent (listed in INPUTS_MISSING.txt): ' + '; '.join(missing))


if __name__ == '__main__':
    main()
