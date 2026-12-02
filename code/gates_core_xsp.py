#!/usr/bin/env python3
"""gates_core_xsp.py (SatChain v5.0; NEW 2026-12-02, lane L23): the two completeness gates, kept apart (author, 2 Dec 2026).

  gannot  ANNOTATION COMPLETENESS (core; gate gfinal depends on it): every local family, subfamily and letter of the definitions of every
          genome is in the units, in the combined library (table and FASTA) and, families, in the per-genome satDNA library; nothing lost,
          added, renamed or twice; combined library = sum of its inputs, sequences recomputed, no column of shared ids; the merge says the
          state of its cross-species columns. It reads NO file of the cross-species layer.
  gxsp    CROSS-SPECIES COMPLETENESS (layer): every local family has exactly ONE state of layer_states.FAMILY; a family has an id if and only
          if its state carries one; no id is required. Ids are PROVISIONAL, no short unit and no pair without tau gives one (recomputed from
          the relations). Counts per state. Layer absent = NOT_RUN (exit 0, result NOT_RUN); layer partly written = FAIL of the layer.
usage: gates_core_xsp.py gannot|gxsp --tree <run root> [--genome G]"""
import argparse, collections, hashlib, json, os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sc5
import layer_states as LS
from gates_v50 import Gate, layout, P
SHARED = ('global_id', 'global_family', 'joint_id', 'shared_family_id', 'global_subfamily_id')


def fasta(p):
    d = {}; k = None; dup = 0
    if not os.path.exists(p): return d, 0
    for l in open(p, encoding='utf-8'):
        l = l.rstrip('\n')
        if l.startswith('>'): k = l[1:].split()[0]; dup += k in d; d[k] = ''
        elif k is not None: d[k] += l.strip()
    return d, dup


def finish(g, result):
    """like Gate.done, for a result that is neither PASS nor FAIL"""
    g.say('INFO', 'gate', f'{g.name}: {result} {time.strftime("%Y-%m-%d %H:%M:%S")}'); b = os.path.join(g.logdir, f'gate_{g.name}')
    open(b + '.txt', 'w', encoding='utf-8').write('\n'.join(g.lines) + '\n'); g.data.update(gate=g.name, result=result, fails=[]); json.dump(g.data, open(b + '.json', 'w'), indent=1); sys.exit(0)


def show(x, n=5): x = sorted(x); return f'{len(x)}' + (f' ({", ".join(map(str, x[:n]))}{" ..." if len(x) > n else ""})' if x else '')


def gannot(a):
    g = Gate(a.tree, 'gannot'); T = a.tree; DF = layout(T, 'defs_final', 'denovo_final_v50'); C = os.path.join(T, 'combined_library'); tot = collections.Counter(); ok_all = True
    cl = LS.rd(os.path.join(C, 'COMBINED_LIBRARY.tsv')); man = LS.rd(os.path.join(C, 'COMBINED_MANIFEST.tsv')); fa, dup = fasta(os.path.join(C, 'COMBINED_LIBRARY.fa'))
    g.check(bool(cl) and bool(man) and bool(fa), 'gannot_combined_present', f'combined library: {len(cl)} rows, {len(man)} manifest rows, {len(fa)} FASTA records ({C})')
    if cl: g.check(not [c for c in SHARED if c in cl[0]], 'gannot_combined_no_shared_id', f'columns of shared ids in the combined library: {[c for c in SHARED if c in cl[0]] or "none"}')
    ids = collections.Counter(r['record_id'] for r in cl); g.check(all(v == 1 for v in ids.values()), 'gannot_combined_unique', f'record ids {len(ids)}, occurring more than once {show(k for k, v in ids.items() if v > 1)}')
    want = {r['record_id'] for r in cl if r['sequence_state'] == 'present'}
    bad = [r['record_id'] for r in cl if r['sequence_state'] == 'present' and (hashlib.md5(fa.get(r['record_id'], '').encode()).hexdigest() != r['sequence_md5_as_defined'] or len(fa.get(r['record_id'], '')) != int(r['length_bp']))]
    g.check(set(fa) == want and not dup and not bad, 'gannot_combined_fasta', f'FASTA records {len(fa)} of {len(want)} units with a sequence; missing {show(want - set(fa))}, unknown {show(set(fa) - want)}, twice {dup}, sequence or length differs {show(bad)}')
    import xsp_library as X      # export reads only the definitions; the units are recomputed in memory
    for G in a.genomes:
        D = os.path.join(DF, G); U = LS.rd(os.path.join(T, 'xsp', 'genomes', G, 'units.tsv')); N = LS.rd(os.path.join(T, 'xsp', 'genomes', G, 'units_without_sequence.tsv'))
        defs = {}
        for lv, f, col in (('family', 'families.tsv', 'family'), ('subfamily', 'subfamilies.tsv', 'subfamily'), ('letter', 'letters.tsv', 'letter')):
            rows = LS.rd(os.path.join(D, f)); defs[lv] = collections.Counter(r[col] for r in rows)
            if lv == 'family' and not rows: g.check(False, f'gannot_defs_{G}', f'{D}/{f} missing or empty'); ok_all = False
            u = collections.Counter(r['local_id'] for r in U + N if r['level'] == lv); c = collections.Counter(r['local_id'] for r in cl if r['genome'] == G and r['level'] == lv); w = defs[lv]
            ok = w == u == c and all(v == 1 for v in w.values()); ok_all &= ok; tot[lv] += len(w); tot[lv + '_in'] += len(set(w) & set(c))
            g.check(ok, f'gannot_{lv}_{G}', f'{len(w)} in the definitions, {len(u)} exported, {len(c)} in the combined library; lost {show(set(w) - set(c))}, not in the definitions {show(set(c) - set(w))}, lost before the combined library {show(set(w) - set(u))}')
        rep, _ = fasta(os.path.join(D, 'family_representatives.fa')); fr = {r['local_id']: r for r in cl if r['genome'] == G and r['level'] == 'family'}
        df = [f for f, s in rep.items() if f in fr and fr[f].get('sequence_as_defined', '') != s.upper()]
        g.check(not df, f'gannot_sequences_{G}', f'{len(rep)} family representatives of the definitions, sequence in the combined library differs: {show(df)}')
        lib = collections.Counter(r['library_id'] for r in LS.rd(os.path.join(T, 'satlib_labels', 'satDNA_library.tsv')) if r['genome'] == G); w = defs['family']
        ok = set(lib) == set(w) and all(v == 1 for v in lib.values()); ok_all &= ok
        g.check(ok, f'gannot_library_{G}', f'{len(lib)} families in satlib_labels/satDNA_library.tsv, {len(w)} in the definitions; lost {show(set(w) - set(lib))}, unknown {show(set(lib) - set(w))}')
        p = os.path.join(T, 'xsp', 'genomes', G, 'units.tsv'); m = hashlib.md5(open(p, 'rb').read()).hexdigest() if os.path.exists(p) else 'absent'; mm = {r['source_table_md5'] for r in man if r['genome'] == G}
        g.check(mm == {m} and all(r['equal'] == 'yes' for r in man if r['genome'] == G), f'gannot_combined_source_{G}', f'units.tsv md5 {m[:12]}, in the manifest {sorted(x[:12] for x in mm)}; counts and bp equal: {sorted({r["equal"] for r in man if r["genome"] == G})}')
    n_in = sum(int(r['units_in']) for r in man if r['genome'] != 'ALL'); g.check(n_in == len(cl), 'gannot_combined_sum', f'sum of the inputs {n_in} = rows of the combined library {len(cl)}')
    pr = {r['parameter']: r for r in LS.rd(os.path.join(T, 'merge', 'locus_table_params.tsv'))}; v = pr.get('cross_species_columns', {}).get('value', '(row absent)')
    g.check(v in ('NOT_RUN', 'RUN'), 'gannot_merge_state', f'merge/locus_table_params.tsv cross_species_columns = {v} (the merge names the state of its cross-species columns)')
    rec, conf = LS.selected_configuration()
    if rec: g.say('INFO', 'gannot_configuration', conf)
    else: g.warn('gannot_configuration', conf + ' (config/selected_configuration.toml): the step-03 configuration of this run is not stated by this tree; a warning of the annotation completeness')
    g.data['annotation_completeness'] = dict(configuration=conf, configuration_recorded=rec, warnings=[] if rec else ['configuration NOT RECORDED'], value='COMPLETE' if not g.fails else 'INCOMPLETE', families=tot['family'], families_in_combined_library=tot['family_in'], subfamilies=tot['subfamily'], letters=tot['letter'], genomes=list(a.genomes))
    g.say('INFO', 'gannot_completeness', f'annotation completeness {g.data["annotation_completeness"]["value"]}: {tot["family_in"]} of {tot["family"]} local families in the combined library ({len(a.genomes)} genomes). The cross-species layer is not read here')
    g.done()


def gxsp(a):
    g = Gate(a.tree, 'gxsp'); T = a.tree; lib = os.path.join(T, 'xsp', 'library'); DF = layout(T, 'defs_final', 'denovo_final_v50'); ps, pg = os.path.join(lib, 'family_states.tsv'), os.path.join(lib, 'global_ids.tsv')
    if not os.path.isdir(lib) or not os.listdir(lib):
        g.data['layer_state'] = 'NOT_RUN'; g.say('NOT_RUN', 'gxsp_layer', f'{lib} absent or empty: the cross-species layer was not run. No statement about shared or absent families; the annotation core does not depend on it'); finish(g, 'NOT_RUN')
    if not os.path.exists(pg) or not os.path.exists(os.path.join(lib, 'state.json')):
        g.data['layer_state'] = 'FAILED'; g.check(False, 'gxsp_layer', f'{lib} is partly written (global_ids.tsv or state.json missing): the layer FAILED; its tables are not read'); g.done()
    gids = [r for r in LS.rd(pg) if r['level'] == 'family' and not r['successor']]; D13 = bool(gids) and any(r.get('id_reading') for r in gids)
    if not D13 or not os.path.exists(ps):
        # a library of another reading (xsp_id_reading = "none"): no pinned states exist; no id is required, two ids are refused
        for G in a.genomes:
            loc = {r['family'] for r in LS.rd(os.path.join(DF, G, 'families.tsv'))}; c = collections.defaultdict(set)
            for r in gids:
                if r['genome'] == G: c[r['local_id']].add(r['global_id'])
            g.check(set(c) <= loc and all(len(v) == 1 for v in c.values()), f'gxsp_ids_{G}', f'{len(loc)} local families, {len(c)} with a row; unknown {show(set(c) - loc)}; more than one id {show(k for k, v in c.items() if len(v) > 1)}')
        g.check(not any(r.get('id_reading') for r in gids), 'gxsp_states_file', f'family_states.tsv {"present" if os.path.exists(ps) else "absent"}; rows of global_ids.tsv under decision 13: {sum(1 for r in gids if r.get("id_reading"))}')
        g.data['layer_state'] = 'RUN'; g.say('INFO', 'gxsp_states', 'library of a reading without pinned states (standard / collinear): every id is an assignment of that reading, not validated; cross-species completeness is NOT_RUN for it'); g.data['cross_species_completeness'] = dict(value='NOT_RUN', reason='no reading with pinned states'); g.done()
    st = LS.rd(ps); rel = LS.rd(os.path.join(lib, 'family_relations.tsv')); cut = int(sc5.settings().get('xsp', {}).get('short_unit_bp', 50)); cnt = collections.Counter(); nfam = 0; nst = 0
    unk = [f'{r["genome"]}:{r["local_family"]}={r["family_state"]}' for r in st if r['family_state'] not in LS.FAMILY]; g.check(not unk, 'gxsp_vocabulary', f'{len(st)} family states; outside layer_states.FAMILY {show(unk)}')
    nr = [r['local_family'] for r in st if not r['state_reason'].strip()]; g.check(not nr, 'gxsp_reasons', f'family states without a reason {show(nr)}')
    for G in a.genomes:
        loc = [r['family'] for r in LS.rd(os.path.join(DF, G, 'families.tsv'))]; c = collections.Counter(r['local_family'] for r in st if r['genome'] == G); nfam += len(set(loc)); nst += len(set(loc) & set(c))
        g.check(bool(loc) and set(loc) == set(c) and all(v == 1 for v in c.values()), f'gxsp_one_state_{G}', f'{len(loc)} local families, {len(c)} with a state; without {show(set(loc) - set(c))}, unknown {show(set(c) - set(loc))}, more than one {show(k for k, v in c.items() if v > 1)}')
        gi = collections.defaultdict(list)
        for r in gids:
            if r['genome'] == G: gi[r['local_id']].append(r['global_id'])
        two = [k for k, v in gi.items() if len(v) > 1]; diff = [r['local_family'] for r in st if r['genome'] == G and r['local_family'] in gi and gi[r['local_family']][0] != r['global_id']]
        g.check(not two and not diff, f'gxsp_one_id_{G}', f'families with two live rows in global_ids.tsv {show(two)}; id different in family_states.tsv and global_ids.tsv {show(diff)}')
        for k, v in sorted(collections.Counter(r['family_state'] for r in st if r['genome'] == G).items()): cnt[k] += v
        g.say('INFO', f'gxsp_states_{G}', ' | '.join(f'{k} {v}' for k, v in sorted(collections.Counter(r['family_state'] for r in st if r['genome'] == G).items())))
    b1 = [r['local_family'] for r in st if bool(r['global_id']) != (r['family_state'] in LS.ID_STATES)]; g.check(not b1, 'gxsp_id_iff_state', f'families whose id and state do not agree {show(b1)}')
    b2 = [r['local_family'] for r in st if r['global_id'] and (r['id_status'] != 'PROVISIONAL' or r['hard_negatives'] != 'NOT_TESTED' or r['leave_one_species_out'] != 'NOT_TESTED' or not r['planted_set'] or not r['held_out'])]
    g.check(not b2, 'gxsp_provisional', f'ids not written PROVISIONAL with their validation columns (hard negatives and leave one species out NOT_TESTED) {show(b2)}')
    b3 = [r['local_family'] for r in st if r['global_id'] and (not r['length_bp'] or int(r['length_bp']) < cut)]; g.check(not b3, 'gxsp_short_units', f'units shorter than {cut} bp with an id {show(b3)}')
    b4 = [f'{r["family_a"]}~{r["family_b"]}' for r in rel if r['relation_class'] not in LS.RELATION or (r['relation_class'] == 'ID_GIVING_PROVISIONAL' and (r['kendall_tau'].strip() == '' or min(int(r['length_a']), int(r['length_b'])) < cut or r['ambiguous'] == 'yes' or r['edge_type'] == 'same_motif'))]
    g.check(not b4, 'gxsp_relations', f'{len(rel)} family-family relations; id-giving without a measured tau, with a short unit, ambiguous or on a motif alone, or class outside the vocabulary: {show(b4)}')
    mem = collections.defaultdict(set)
    for r in st:
        if r['global_id']: mem[r['global_id']].add((r['genome'], r['local_family']))
    link = collections.defaultdict(set)
    for r in rel:
        if r['relation_class'] == 'ID_GIVING_PROVISIONAL': x, y = (r['genome_a'], r['family_a']), (r['genome_b'], r['family_b']); link[x].add(y); link[y].add(x)
    b5 = [f'{k[0]}:{k[1]}' for s in mem.values() for k in s if not (link[k] & s)] + [i for i, s in mem.items() if len({k[0] for k in s}) < 2]
    g.check(not b5, 'gxsp_ids_supported_by_edges', f'{len(mem)} global ids; members without an id-giving link inside their id, or ids of one genome only: {show(b5)}')
    g.say('INFO', 'gxsp_bridges', f"{len(LS.rd(os.path.join(lib, 'bridges.tsv')))} families link several global families of the standard grouping closely (bridges.tsv): not merged; {len(LS.rd(os.path.join(lib, 'family_review.tsv')))} rows in family_review.tsv")
    g.data.update(layer_state='RUN' if not g.fails else 'FAILED', cross_species_completeness=dict(value='COMPLETE' if nst == nfam and not g.fails else 'INCOMPLETE', families=nfam, families_with_a_state=nst, assigned_provisional=cnt['ASSIGNED_PROVISIONAL'], states=dict(sorted(cnt.items())), reading='decision13 (provisional)'))
    g.say('INFO', 'gxsp_completeness', f'cross-species classification completeness {g.data["cross_species_completeness"]["value"]}: {nst} of {nfam} local families have a state; {cnt["ASSIGNED_PROVISIONAL"]} carry a provisional id; an id is not required')
    g.done()


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); ap.add_argument('gate', choices=['gannot', 'gxsp']); ap.add_argument('--tree', default=None); ap.add_argument('--genome'); a = ap.parse_args(argv)
    a.tree = P(a.tree or sc5.run_root()); a.genomes = [a.genome] if a.genome else sc5.genomes(); {'gannot': gannot, 'gxsp': gxsp}[a.gate](a)


if __name__ == '__main__':
    main()
