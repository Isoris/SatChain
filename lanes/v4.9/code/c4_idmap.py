"""c4_idmap.py (2026-11-21, compounds_v4 step 1): old-to-new element ID map, v3 id -> v4 id, per genome.
Copies are matched by coordinate (genome, motif, chrom, start0): v3 = extras/compounds_v3/<G>_element_copies.tsv (elements >= 3 copies
and listed 2-copy joint candidates); v4 = extras/compounds_v4/<G>_cluster_members.tsv (every interruption in a cluster >= 2 copies).
Per v3 element: the v4 element(s) holding its copies, share of copies, reference v3 / v4, and the reason:
 same element (renumbered or not) / reference changed (v4 reference = consensus of the largest member cluster or the full-length nested
 member) / merged with other v3 element(s) (nested merge recalculated on the v4 references) / split / copies not clustered in v4.
Also writes the nested-element relationships of every v4 element with >= 2 member clusters (from <G>_element_members.tsv).
Outputs extras/compounds_v4/<G>_idmap_v3_to_v4.tsv, <G>_nested_v4.tsv, idmap_summary.tsv (test span: test_Mac_SAT01513/ as well).
usage: c4_idmap.py (no arguments; runs every genome / test span whose v4 tables exist)"""
import sys, os, csv, collections
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import io
csv.field_size_limit(1 << 30)
V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'; TAB = '\t'
PAIRS = [(f'{V9}/extras/compounds_v3/test_Mac_SAT01513', f'{V9}/extras/compounds_v4/test_Mac_SAT01513', 'Mac', 'test_Mac_SAT01513')] + \
        [(f'{V9}/extras/compounds_v3', f'{V9}/extras/compounds_v4', g, 'genome') for g in ('Gar', 'Mac')]


def run(d3, d4, G, scope):
    if not os.path.exists(f'{d4}/{G}_cluster_members.tsv') or not os.path.exists(f'{d4}/{G}_elements.tsv'): return None
    e3 = {r['element']: r for r in io.rows(f'{d3}/{G}_elements.tsv')}; e4 = {r['element']: r for r in io.rows(f'{d4}/{G}_elements.tsv')}
    mem4 = {}; n4 = collections.Counter()
    for r in io.rows(f'{d4}/{G}_cluster_members.tsv'): mem4[(r['motif'], r['chrom'], r['start0'])] = r['element']; n4[r['element']] += 1
    cop3 = collections.defaultdict(list)
    for r in io.rows(f'{d3}/{G}_element_copies.tsv'): cop3[r['element']].append((r['motif'], r['chrom'], r['start0']))
    inv = collections.defaultdict(set)                                    # v4 element -> v3 elements contributing
    for e, cs in cop3.items():
        for c in cs:
            if c in mem4: inv[mem4[c]].add(e)
    ref4 = {}
    for r in io.rows(f'{d4}/{G}_element_members.tsv'): ref4[r['element']] = r['reference_sequence']
    out = []
    for e, cs in sorted(cop3.items(), key=lambda kv: (kv[0].split('_E')[0], int(kv[0].split('_E')[-1]))):
        to = collections.Counter(mem4.get(c, 'not clustered') for c in cs); main, k = to.most_common(1)[0]
        r3 = e3.get(e, {}).get('reference_sequence', ''); r4 = ref4.get(main, '')
        others = sorted(inv.get(main, set()) - {e}, key=lambda x: int(x.split('_E')[-1]))
        if main == 'not clustered': why = 'copies not in a v4 cluster'
        elif len(to) > 1: why = 'split: ' + ', '.join(f'{a} x{b}' for a, b in to.most_common())
        elif others: why = 'merged with ' + ','.join(o.split('_')[-1] for o in others) + (' (reference changed)' if r3 != r4 else '')
        elif r3 != r4: why = f'reference changed ({len(r3)} -> {len(r4)} bp)'
        elif n4[main] != len(cs): why = f'same element, copies {len(cs)} -> {n4[main]}'
        else: why = 'same element' + (' (renumbered)' if e.split('_')[-1] != main.split('_')[-1] else '')
        out.append((G, e.split('_')[1], e, len(cs), e3.get(e, {}).get('status', ''), r3, main, k, round(k / len(cs), 3), n4.get(main, 0), e4.get(main, {}).get('status', 'two copies genome-wide' if main in n4 else ''), r4, why))
    pre = '' if scope == 'genome' else ''
    io.write_table(f'{d4}/{G}_idmap_v3_to_v4.tsv', out, TAB.join(['genome', 'motif', 'v3_element', 'v3_copies', 'v3_status', 'v3_reference', 'v4_element', 'copies_in_v4_element', 'share', 'v4_copies', 'v4_status', 'v4_reference', 'reason']))
    nest = [(G, r['motif'], r['element'], r['copies'], r['reference_sequence'], r['member_cluster'], r['member_copies'], r['member_consensus'], r['role'], r['nested_offset_in_reference'], r['nested_identity_pct'])
            for r in io.rows(f'{d4}/{G}_element_members.tsv')]
    multi = collections.Counter(x[2] for x in nest); nest = [x for x in nest if multi[x[2]] >= 2]
    io.write_table(f'{d4}/{G}_nested_v4.tsv', nest, TAB.join(['genome', 'motif', 'element', 'copies', 'reference', 'member_cluster', 'member_copies', 'member_consensus', 'role', 'offset_in_reference_at_merge', 'identity_pct']))
    rs = collections.Counter(x[-1].split(':')[0].split(' (')[0].split(' with')[0].split(',')[0] for x in out)
    return (scope, G, len(out), sum(1 for x in out if x[-1].startswith('same element')), sum(1 for x in out if 'reference changed' in x[-1]), sum(1 for x in out if x[-1].startswith('merged')),
            sum(1 for x in out if x[-1].startswith('split')), sum(1 for x in out if x[-1].startswith('copies not')), len({x[6] for x in out}), sum(1 for x in out if x[4] != x[10] and x[10]), '; '.join(f'{a}:{b}' for a, b in rs.most_common()))


S = [x for x in (run(*p) for p in PAIRS) if x]
for x in S: print(x)
io.write_table(f'{V9}/extras/compounds_v4/idmap_summary.tsv', S, TAB.join(['scope', 'genome', 'v3_elements', 'same', 'reference_changed', 'merged', 'split', 'not_clustered', 'v4_elements_receiving', 'status_changed', 'reasons']))
