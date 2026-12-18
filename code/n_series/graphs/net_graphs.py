"""net_graphs.py (stage n_net_graphs; 2026-12-18): the E-element network layers L2-L5 (spec v0.7, 03_E_ELEMENT_NETWORK_SPEC) as typed
tables + one GraphML per layer. A layer is an INDEX into the tables of n01 / n02, not an inference engine: edges carry the observed values,
their weight definition and denominator, and a null expectation, P and q ONLY where n01_inference / n02_context estimated one (empty otherwise).
No clustering, community or module claim is made from these graphs (no test was run for it); network metrics in graph_inventory.tsv are descriptive.
READS  <out>/n_series/n01 (descriptors + inference), <out>/n_series/n02, the run root READ ONLY (epath/library/E_units.tsv, E_modules_tested.tsv,
       genome/<G>.sizes.tsv) and the inventory (E_runs.tsv).
WRITES <out>/n_series/graphs/ :
  nodes.tsv                    every node: entry, composition, module, host motif, chromosome, TE class, host satellite family (typed, prefixed ids)
  edges_cooccurrence.tsv       L2: unordered entry pair (source < target), weight = blocks holding both; denominator D_blocks_E;
                               analytic hypergeometric expectation (margins only); curveball null expectation / P / q where tested
  edges_transition.tsv         L3: directed A -> B along oriented segments, self-transitions kept (is_self); spacing and strand per edge;
                               analytic N01B expectation; P / q of n01_inference where tested
  composition_incidence.tsv    L4: entry -> composition (multiset signature of a block, multiplicity on the edge) and entry -> compound_module
                               unit of the E library (E_units.tsv) with the module tests of E_modules_tested.tsv
  module_membership.tsv        compound_module unit x entry x tested blocks (statuses as e_measures wrote them)
  edges_context.tsv            L5: entry -> host motif, chromosome, TE class (joint TE run, context only), host satellite family
  L2_cooccurrence.graphml  L3_transition.graphml  L4_composition.graphml  L5_context.graphml
  graph_inventory.tsv, layout_manifest.json, figures/L2..L5 + chromosome maps (PNG, 600 dpi)
usage: python -B -P -X utf8 code/n_series/graphs/net_graphs.py --inv <inventory> --run <run root> --out <root> [--genomes Gar Mac] [--seed 20261217] [--no-figures]"""
import argparse, collections, hashlib, json, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE]
from net_common import read_tsv, write_tsv, write_json, fnum, manifest_hash, inventory_paths, load_inventory, entry_set_label

SUB = 'n_series/graphs'
METHOD = 'net_graphs.py 2026-12-18 (branch n-series-net-2026-12-17)'
EDGE_COLS = ['layer', 'edge_id', 'source', 'target', 'haplotype', 'host_motif', 'weight', 'denominator_value', 'expected', 'null_id', 'p', 'q', 'test_family', 'call']
CONST = ('directed', 'weight_definition', 'denominator_id', 'expected_definition', 'method_version', 'input_hash')     # one value per layer: edge_definitions.tsv + GraphML graph attributes


def lift(edges, defs):
    """take the attributes that are constant in a layer off its edges (file size) and keep them once in defs[layer]"""
    for e in edges:
        for c in CONST:
            v = e.pop(c, '')
            if v != '': assert defs[e['layer']].setdefault(c, v) == v, (e['layer'], c)


def sig_id(G, m, sig): return f'comp:{G}:{m}:' + hashlib.sha1(sig.encode()).hexdigest()[:12]


def build(inv, run, out, genomes, seed=20261217, figures=True, log=print, tokens=''):
    n1 = f'{out}/n_series/n01'; n2 = f'{out}/n_series/n02'; o = f'{out}/{SUB}'
    ins = [f'{n1}/n01_singles.tsv', f'{n1}/n01_pairs.tsv', f'{n1}/n01_transitions.tsv', f'{n1}/n01_compositions.tsv', f'{n2}/n02_entry_context.tsv', f'{n2}/n02_copy_context.tsv.gz']
    ins += [x for x in (f'{n1}/inference/n01_pair_association.tsv.gz', f'{n1}/inference/n01_transition_tests.tsv') if os.path.exists(x)]
    h, _ = manifest_hash(ins + inventory_paths(inv, tokens)); eset = entry_set_label(inv, tokens); nodes = {}; inv_rows = []; defs = collections.defaultdict(dict)

    def node(nid, ntype, **kw):
        if nid not in nodes: nodes[nid] = dict(node_id=nid, node_type=ntype, **kw)
        return nid

    singles = read_tsv(f'{n1}/n01_singles.tsv'); ectx = {r['entry_id']: r for r in read_tsv(f'{n2}/n02_entry_context.tsv')}
    for r in singles:
        c = ectx.get(r['entry_id'], {})
        node(r['entry_id'], 'entry', label=r['entry_id'], haplotype=r['haplotype'], host_motif=r['host_motif'], entry_state=r['entry_state'], reference_bp=r['reference_bp'],
             copies=r['copies'], blocks=r['blocks_occupied'], loci=r['loci'], chromosomes=r['chromosomes'], multiplicity_mean=r['multiplicity_mean'],
             terminal_copy_share=c.get('terminal_copy_share', ''), top_host_run_family=c.get('top_host_run_family', ''), share_inside_te=c.get('share_inside_te', ''),
             size_definition='copies (abundance)')

    # ------------------------------------------------------------------ L2 co-occurrence
    test = {}
    pa = f'{n1}/inference/n01_pair_association.tsv.gz'
    if os.path.exists(pa):
        for r in read_tsv(pa): test[(r['entry_a'], r['entry_b'])] = r
    e2 = []
    for r in read_tsv(f'{n1}/n01_pairs.tsv'):
        a, b = sorted((r['entry_a'], r['entry_b'])); t = test.get((r['entry_a'], r['entry_b'])) or test.get((b, a)) or {}
        e2.append(dict(layer='L2_cooccurrence', edge_id=f'L2|{a}|{b}', source=a, target=b, directed='no', haplotype=r['haplotype'], host_motif=r['host_motif'],
                       weight=int(r['blocks_both']), weight_definition='blocks holding both entries (binary presence per block; copy multiplicity separate)',
                       denominator_id='D_blocks_E (blocks of the stratum with >= 1 E copy)', denominator_value=r['denominator_blocks'],
                       expected=t.get('expected_null', ''), expected_definition='mean of the curveball null (N01A_CURVEBALL_v1, fixed block sizes and occupancies); empty = pair not tested',
                       null_id='N01A_CURVEBALL_v1' if t else '', p=t.get('p_upper', ''), q=t.get('q_upper', ''), test_family=f'{r["haplotype"]}|{r["host_motif"]}|block|pair' if t else '',
                       call=t.get('call', 'not in a test family (rare or below-chance entry)'), method_version=METHOD, input_hash=h,
                       blocks_a=r['blocks_a'], blocks_b=r['blocks_b'], expected_hg_marginal=r['expected_hg'], obs_over_exp_hg=r['obs_over_exp'], hg_p_upper_unadjusted=r['hg_p_upper'],
                       p_lower=t.get('p_lower', ''), q_lower=t.get('q_lower', ''), p_maxT_search_replay=t.get('p_maxT_search_replay', ''), power_half_shared=t.get('power_half_shared', ''),
                       jaccard=r['jaccard'], loci_both=r['loci_both'], denominator_loci=r['denominator_loci'], chains_both=r['chains_both'],
                       copy_pairs_multiplicity=r['copy_pairs_multiplicity'], example_blocks=r['example_blocks']))
    e2.sort(key=lambda x: x['edge_id']); lift(e2, defs)
    write_tsv(f'{o}/edges_cooccurrence.tsv', e2, list(e2[0]), [f'{METHOD}; L2; input manifest {h}; one row per unordered pair with >= 1 shared block; pairs never together are counted in n01_denominators (D_pairs_zero), not listed'])

    # ------------------------------------------------------------------ L3 transitions
    tt = {}
    tp = f'{n1}/inference/n01_transition_tests.tsv'
    if os.path.exists(tp):
        for r in read_tsv(tp): tt[(r['from_entry'], r['to_entry'])] = r
    e3 = []
    for r in read_tsv(f'{n1}/n01_transitions.tsv'):
        t = tt.get((r['from_entry'], r['to_entry']), {})
        e3.append(dict(layer='L3_transition', edge_id=f'L3|{r["from_entry"]}>{r["to_entry"]}', source=r['from_entry'], target=r['to_entry'], directed='yes', haplotype=r['haplotype'],
                       host_motif=r['host_motif'], weight=int(r['n_transitions']), weight_definition='immediate transitions source -> target in reading order inside oriented segments',
                       denominator_id='D_links_oriented (transitions of the stratum)', denominator_value=r['denominator_transitions'],
                       expected=r['expected_multiset_permutation'], expected_definition='analytic mean under N01B_SEGMENT_MULTISET_PERM_v1 (segment multisets fixed)',
                       null_id='N01B_SEGMENT_MULTISET_PERM_v1', p=t.get('p_upper', ''), q=t.get('q_upper', ''),
                       test_family=f'{r["haplotype"]}|{r["host_motif"]}|{t["family"]}' if t else '', call=t.get('call', 'not in a test family'), method_version=METHOD, input_hash=h,
                       is_self=r['is_self'], n_reverse_direction=r['n_reverse_direction'], direction_share=r['direction_share'], conditional_frequency=r['conditional_frequency'],
                       obs_over_exp=r['obs_over_exp'], chains=r['chains'], blocks=r['blocks'], loci=r['loci'], gap_bp_median=r['gap_bp_median'], gap_bp_q1=r['gap_bp_q1'],
                       gap_bp_q3=r['gap_bp_q3'], gap_bp_min=r['gap_bp_min'], gap_bp_max=r['gap_bp_max'], strand_plus=r['strand_plus'], strand_minus=r['strand_minus'],
                       p_lower=t.get('p_lower', ''), q_lower=t.get('q_lower', ''), p_maxT_search_replay=t.get('p_maxT_search_replay', '')))
    e3.sort(key=lambda x: x['edge_id']); lift(e3, defs)
    write_tsv(f'{o}/edges_transition.tsv', e3, list(e3[0]), [f'{METHOD}; L3; mixed-orientation copies and strand switches are not transitions (n01_transition_links.tsv)'])

    # ------------------------------------------------------------------ L4 compositions + modules
    e4 = []; comp_n = 0
    for r in read_tsv(f'{n1}/n01_compositions.tsv'):
        if r['grain'] != 'block': continue
        cid = node(sig_id(r['haplotype'], r['host_motif'], r['multiset_signature']), 'composition', label=r['multiset_signature'], haplotype=r['haplotype'], host_motif=r['host_motif'],
                   n_entries=r['n_entries'], copies=r['n_copies'], blocks=r['units'], loci=r['loci'], chromosomes=r['chromosomes'], size_definition='blocks with exactly this multiset')
        comp_n += 1
        for tok in r['multiset_signature'].split(';'):
            e, m = tok.rsplit('x', 1)
            e4.append(dict(layer='L4_composition', edge_id=f'L4|{e}|{cid}', source=e, target=cid, directed='yes', haplotype=r['haplotype'], host_motif=r['host_motif'], weight=int(m),
                           weight_definition='copies of the entry in the composition (multiplicity)', denominator_id='blocks with this composition', denominator_value=r['units'],
                           null_id='', expected='', call='descriptive (composition recurrence test: n01_composition_recurrence.tsv, stratum level)', method_version=METHOD, input_hash=h))
    mods = collections.defaultdict(lambda: collections.Counter()); unit_of = {}
    up = f'{run}/epath/library/E_units.tsv'
    if tokens: log('  copy-to-token table: compound modules of the E library are units of library entries and are left out of L4')
    elif os.path.exists(up):
        for r in read_tsv(up):
            if r['rank'] == 'compound_module' and r['scan_name'] in nodes: unit_of[r['parent']] = (r['original_id'], r['scan_name'], r['status'])
        for r in read_tsv(f'{run}/epath/library/E_modules_tested.tsv', keep=('E_library_id', 'block', 'motif', 'genome', 'module_recurrence_status', 'test_result', 'copies')):
            if r['E_library_id'] in unit_of:
                k = mods[r['E_library_id']]; k['blocks_listed'] += 1; k['rec_' + (r['module_recurrence_status'] or 'empty')] += 1; k['test_' + (r['test_result'] or 'empty')] += 1
    mm = []
    for lib, (uid, ent, st) in sorted(unit_of.items(), key=lambda x: x[1][0]):
        k = mods[lib]; e = nodes[ent]
        mid = node('module:' + uid, 'compound_module', label=uid, haplotype=e['haplotype'], host_motif=e['host_motif'], library_status=st, blocks_listed=k['blocks_listed'],
                   module_recurrence_supported=k['rec_SUPPORTED'], size_definition='blocks x element rows of E_modules_tested')
        mm.append(dict(module_unit=uid, entry_id=ent, E_library_id=lib, haplotype=e['haplotype'], host_motif=e['host_motif'], library_status=st, blocks_listed=k['blocks_listed'],
                       **{x: v for x, v in sorted(k.items()) if x != 'blocks_listed'}))
        e4.append(dict(layer='L4_module', edge_id=f'L4M|{ent}|{mid}', source=ent, target=mid, directed='yes', haplotype=e['haplotype'], host_motif=e['host_motif'], weight=k['blocks_listed'],
                       weight_definition='blocks x element rows of E_modules_tested (the module unit of this element)', denominator_id='', denominator_value='', null_id='', expected='',
                       call=f'module recurrence SUPPORTED in {k["rec_SUPPORTED"]} blocks (e_measures E_MODREC_v1, as written by the run; not retested here)', method_version=METHOD, input_hash=h))
    mcols = sorted({c for r in mm for c in r}, key=lambda c: (c not in ('module_unit', 'entry_id', 'E_library_id', 'haplotype', 'host_motif', 'library_status', 'blocks_listed'), c))
    if mm: write_tsv(f'{o}/module_membership.tsv', mm, mcols, [f'{METHOD}; source {up}; statuses copied from the run (e_library / e_measures), not recomputed'])
    e4.sort(key=lambda x: (x['layer'], x['edge_id'])); lift(e4, defs)
    write_tsv(f'{o}/composition_incidence.tsv', e4, EDGE_COLS, [f'{METHOD}; L4; bipartite incidence (hyperedges): a composition node is NOT a physical module; projected cliques are not drawn'])

    # ------------------------------------------------------------------ L5 context
    agg = collections.defaultdict(collections.Counter); blocks = collections.defaultdict(set); tot = collections.Counter(); st_of = {}
    for r in read_tsv(f'{n2}/n02_copy_context.tsv.gz', keep=('entry_id', 'haplotype', 'host_motif', 'chrom', 'run_id', 'te_class_at_copy', 'host_run_family', 'host_repeat_class')):
        e = r['entry_id']; G = r['haplotype']; tot[e] += 1; st_of[e] = (G, r['host_motif'])
        agg[e][('L5_host', node(f'host:{G}:{r["host_motif"]}', 'host_motif', label=r['host_motif'], haplotype=G, host_repeat_class=r['host_repeat_class']))] += 1
        agg[e][('L5_chromosome', node(f'chrom:{r["chrom"]}', 'chromosome', label=r['chrom'], haplotype=G))] += 1; blocks[(e, r['chrom'])].add(r['run_id'])
        if r['te_class_at_copy'] != 'none': agg[e][('L5_te', node(f'te:{G}:{r["te_class_at_copy"]}', 'te_class', label=r['te_class_at_copy'], haplotype=G))] += 1
        if r['host_run_family']: agg[e][('L5_host_family', node(f'fam:{G}:{r["host_run_family"]}', 'host_satellite_family', label=r['host_run_family'], haplotype=G))] += 1
    e5 = []
    for e in sorted(agg):
        G, m = st_of[e]
        for (lay, t), n in sorted(agg[e].items()):
            ex = dict(blocks=len(blocks[(e, nodes[t]['label'])])) if lay == 'L5_chromosome' else {}
            e5.append(dict(layer=lay, edge_id=f'{lay}|{e}|{t}', source=e, target=t, directed='yes', haplotype=G, host_motif=m, weight=n, weight_definition='copies of the entry in this context',
                           denominator_id='copies of the entry', denominator_value=tot[e], null_id='', expected='',
                           call='context only (TE: joint TE run, never used to call a copy)' if lay == 'L5_te' else 'descriptive (placement tests: n02_entry_context.tsv)',
                           method_version=METHOD, input_hash=h, **ex))
    lift(e5, defs)
    write_tsv(f'{o}/edge_definitions.tsv', [dict(layer=k, **v) for k, v in sorted(defs.items())], ['layer'] + list(CONST), ['attributes that hold for every edge of a layer'])
    write_tsv(f'{o}/edges_context.tsv', e5, EDGE_COLS + ['blocks'], [f'{METHOD}; L5; no bp distance across chromosomes; label and position redraws are in n02_entry_context.tsv'])

    # ------------------------------------------------------------------ nodes, GraphML, inventory
    ncols = ['node_id', 'node_type'] + sorted({c for v in nodes.values() for c in v} - {'node_id', 'node_type'})
    write_tsv(f'{o}/nodes.tsv', sorted(nodes.values(), key=lambda x: (x['node_type'], x['node_id'])), ncols, [f'{METHOD}; node ids: entries bare, other types prefixed'])
    import networkx as nx
    for name, edges, directed in (('L2_cooccurrence', e2, False), ('L3_transition', e3, True), ('L4_composition', e4, True), ('L5_context', e5, True)):
        g = nx.DiGraph() if directed else nx.Graph(); g.graph.update(layer=name, entry_set=eset)
        for k, v in defs.items():
            if k == name or (name[:2] in ('L4', 'L5') and k[:2] == name[:2]): g.graph.update({f'{k}.{a}': b for a, b in v.items()})
        used = {x for ed in edges for x in (ed['source'], ed['target'])}
        if name in ('L2_cooccurrence', 'L3_transition'): used |= {k for k, v in nodes.items() if v['node_type'] == 'entry'}     # isolates stay explicit
        for k in sorted(used): g.add_node(k, **{a: str(v) for a, v in nodes[k].items() if a != 'node_id'})
        for ed in edges:
            g.add_edge(ed['source'], ed['target'], **{a: (float(v) if a == 'weight' else str(v)) for a, v in ed.items() if a not in ('source', 'target', 'edge_id')})
        nx.write_graphml(g, f'{o}/{name}.graphml')
        for G in genomes:
            sub = g.subgraph([k for k in g.nodes if nodes[k].get('haplotype') == G]); und = sub.to_undirected() if directed else sub
            comps = sorted((len(c) for c in nx.connected_components(und)), reverse=True)
            inv_rows.append(dict(layer=name, haplotype=G, nodes=sub.number_of_nodes(), edges=sub.number_of_edges(), entry_nodes=sum(1 for k in sub if nodes[k]['node_type'] == 'entry'),
                                 isolated_nodes=sum(1 for k in sub if sub.degree(k) == 0), components=len(comps), largest_component=comps[0] if comps else 0,
                                 self_loops=nx.number_of_selfloops(sub), metric_status='descriptive only (no community / clustering test run)'))
    write_tsv(f'{o}/graph_inventory.tsv', inv_rows, list(inv_rows[0]), [f'{METHOD}; entry nodes = {eset}; input manifest {h}'])
    man = dict(method=METHOD, entry_set=eset, input_manifest_hash=h, seed=seed, layout='networkx spring_layout, seed above, k = 1 / sqrt(n)',
               display_filters={'L2': 'stratum AC of each genome; edges called associated (max-T P <= 0.05); if none, the 60 heaviest edges; nodes = their endpoints',
                                'L3': 'stratum AC; non-self edges called enriched, else the 60 heaviest; self-transitions listed in the table only',
                                'L4': 'the 25 most frequent compositions with >= 2 entries per genome (bar chart, not a network)',
                                'L5': 'the 40 entries with most copies per genome x chromosomes (copy share), the chromosome-sharing map',
                                'chromosome maps': 'every E-bearing block, coloured by its number of distinct entries; terminal tenths shaded'},
               analytical_eligibility='the tables hold every eligible edge; figures show filtered subsets only')
    write_json(f'{o}/layout_manifest.json', man)
    if figures: draw(o, run, inv, genomes, e2, e3, nodes, seed, log, tokens)
    log(f'net_graphs: {len(nodes)} nodes; L2 {len(e2)}, L3 {len(e3)}, L4 {len(e4)} ({comp_n} compositions, {len(mm)} modules), L5 {len(e5)} edges')


# ---------------------------------------------------------------------------------------------------------------------- figures
COL = dict(blue='#257de0', orange='#f47230', aqua='#00b894', grey='#9c9c9c', text='#191919', text2='#666666', seq=['#cce3fd', '#84b9f3', '#257de0', '#0f4a96'])


def draw(o, run, inv, genomes, e2, e3, nodes, seed, log, tokens=''):
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt, networkx as nx, numpy as np
    plt.rcParams.update({'font.size': 7, 'axes.edgecolor': COL['text2'], 'axes.labelcolor': COL['text'], 'xtick.color': COL['text2'], 'ytick.color': COL['text2']})
    fd = f'{o}/figures'; os.makedirs(fd, exist_ok=True); prov = f'net_graphs.py 2026-12-18; inputs n_series/n01, n02; {entry_set_label(inv, tokens)}; COMPUTED, not VERIFIED'

    def netpanel(ax, edges, directed, title, called_word):
        sel = [e for e in edges if e['host_motif'] == 'AC' and e['source'] != e['target'] and called_word in e['call']]
        how = f'{len(sel)} edges called {called_word.split(" ")[0]}'
        if not sel:
            sel = sorted([e for e in edges if e['host_motif'] == 'AC' and e['source'] != e['target']], key=lambda e: -e['weight'])[:60]; how = 'none called: the 60 heaviest edges (counts, no test)'
        nall = len(sel); sel = sorted(sel, key=lambda e: (-e['weight'], e['edge_id']))[:120]
        if nall > 120: how += ', the 120 heaviest drawn'
        g = nx.DiGraph() if directed else nx.Graph()
        for e in sel: g.add_edge(e['source'], e['target'], w=e['weight'])
        if not g.number_of_nodes(): ax.set_axis_off(); ax.set_title(title + '\n(no edge)'); return
        pos = nx.spring_layout(g, seed=seed, k=1 / np.sqrt(g.number_of_nodes()))
        sz = [12 + 3 * np.sqrt(float(nodes[n]['copies'])) for n in g.nodes]; ws = np.array([g.edges[e]['w'] for e in g.edges], dtype=float)
        nx.draw_networkx_edges(g, pos, ax=ax, width=0.3 + 1.7 * ws / ws.max(), edge_color=COL['grey'], alpha=0.8, node_size=sz, **(dict(arrows=True, arrowsize=4) if directed else {}))
        nx.draw_networkx_nodes(g, pos, ax=ax, node_size=sz, node_color=COL['blue'], edgecolors='white', linewidths=0.4)
        top = sorted(g.nodes, key=lambda n: -float(nodes[n]['copies']))[:8]
        nx.draw_networkx_labels(g, pos, {n: n.split('_')[-1] for n in top}, ax=ax, font_size=5, font_color=COL['text'])
        ax.set_title(f'{title}\n{how}\nnode area = copies, edge width = count; labels = 8 entries with most copies', fontsize=6); ax.set_axis_off()

    for lay, edges, directed, word, title in (('L2', e2, False, 'associated (called)', 'co-occurrence in blocks'), ('L3', e3, True, 'enriched (called)', 'directed transitions')):
        fig, axs = plt.subplots(1, len(genomes), figsize=(7.2, 3.8))
        for ax, G in zip(np.atleast_1d(axs), genomes): netpanel(ax, [e for e in edges if e['haplotype'] == G], directed, f'{G} AC host: {title}', word)
        fig.text(0.01, 0.01, prov + '; layout seed ' + str(seed), fontsize=5, color=COL['text2']); fig.tight_layout(rect=(0, 0.03, 1, 1))
        fig.savefig(f'{fd}/{lay}_{"cooccurrence" if lay == "L2" else "transition"}.png', dpi=600); plt.close(fig)
    # L4 compositions
    comp = [v for v in nodes.values() if v['node_type'] == 'composition' and int(v['n_entries']) >= 2]
    fig, axs = plt.subplots(1, len(genomes), figsize=(7.2, 4.6))
    for ax, G in zip(np.atleast_1d(axs), genomes):
        c = sorted([v for v in comp if v['haplotype'] == G], key=lambda v: (-int(v['blocks']), v['label']))[:25][::-1]
        lab = [f'{v["host_motif"]}: ' + ' '.join(t.split('_')[-1] for t in v['label'].split(';')) for v in c]
        ax.barh(range(len(c)), [int(v['blocks']) for v in c], color=COL['blue'], height=0.7)
        ax.set_yticks(range(len(c))); ax.set_yticklabels(lab, fontsize=4.5); ax.set_xlabel('blocks with exactly this multiset')
        for i, v in enumerate(c): ax.text(int(v['blocks']), i, f' {v["loci"]} loci', va='center', fontsize=4, color=COL['text2'])
        ax.set_title(f'{G}: most frequent compositions (>= 2 entries)\nentry x multiplicity; descriptive', fontsize=7); ax.spines[['top', 'right']].set_visible(False)
    fig.text(0.01, 0.01, prov, fontsize=5, color=COL['text2']); fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(f'{fd}/L4_composition.png', dpi=600); plt.close(fig)
    # L5 chromosome-sharing map
    share = read_tsv(f'{o}/../n02/n02_chromosome_sharing.tsv')
    fig, axs = plt.subplots(len(genomes), 1, figsize=(7.2, 7.5))
    for ax, G in zip(np.atleast_1d(axs), genomes):
        rows = [r for r in share if r['haplotype'] == G]; tot = collections.Counter()
        for r in rows: tot[r['entry_id']] += int(r['copies'])
        ents = [e for e, _ in sorted(tot.items(), key=lambda x: (-x[1], x[0]))[:40]]; chs = sorted({r['chrom'] for r in rows})
        M = np.zeros((len(ents), len(chs))); ie = {e: i for i, e in enumerate(ents)}; ic = {c: i for i, c in enumerate(chs)}
        for r in rows:
            if r['entry_id'] in ie: M[ie[r['entry_id']], ic[r['chrom']]] = float(r['copy_share'])
        im = ax.imshow(M, aspect='auto', cmap=matplotlib.colors.LinearSegmentedColormap.from_list('b', ['#ffffff'] + COL['seq']), vmin=0, vmax=1, interpolation='nearest')
        ax.set_yticks(range(len(ents))); ax.set_yticklabels([f'{e} ({tot[e]})' for e in ents], fontsize=3.5)
        ax.set_xticks(range(len(chs))); ax.set_xticklabels([c.split('_')[-1] for c in chs], rotation=90, fontsize=4)
        ax.set_title(f'{G}: chromosome-sharing map, 40 entries with most copies (share of the entry copies per chromosome)', fontsize=7)
        fig.colorbar(im, ax=ax, fraction=0.02, pad=0.01, label='copy share')
    fig.text(0.01, 0.005, prov, fontsize=5, color=COL['text2']); fig.tight_layout(rect=(0, 0.02, 1, 1)); fig.savefig(f'{fd}/L5_context_chromosome_sharing.png', dpi=600); plt.close(fig)
    # chromosome maps
    runs = load_inventory(inv, need=('copies', 'runs') if tokens else ('runs',), tokens=tokens)['runs']
    for G in genomes:
        size = {}
        for l in open(f'{run}/genome/{G}.sizes.tsv', encoding='utf-8'):
            f = l.split()
            if len(f) >= 2 and f[1].isdigit(): size[f[0]] = int(f[1])
        chs = sorted(size); fig, ax = plt.subplots(figsize=(7.2, 0.22 * len(chs) + 0.8))
        cls = [(1, 1, COL['grey'], '1 entry'), (2, 3, COL['blue'], '2-3 entries'), (4, 10 ** 6, COL['orange'], '>= 4 entries')]
        for i, c in enumerate(chs):
            L = size[c] / 1e6; y = len(chs) - 1 - i
            ax.add_patch(matplotlib.patches.Rectangle((0, y - 0.3), L, 0.6, facecolor='#f2f2f2', edgecolor='none'))
            for a, b in ((0, 0.1 * L), (0.9 * L, L)): ax.add_patch(matplotlib.patches.Rectangle((a, y - 0.3), b - a, 0.6, facecolor='#e0e0e0', edgecolor='none'))
            rr = [r for r in runs if r['haplotype'] == G and r['chrom'] == c]
            for lo, hi, col, _ in cls:
                xs = [(int(r['start0']) + int(r['end'])) / 2e6 for r in rr if lo <= int(r['entries']) <= hi]
                ax.vlines(xs, y - 0.28 + (0.18 if lo > 1 else 0), y + 0.28, color=col, linewidth=0.25 if lo == 1 else 0.4)
        ax.set_yticks(range(len(chs))); ax.set_yticklabels([c.split('_')[-1] for c in chs][::-1], fontsize=5); ax.set_xlabel('Mb'); ax.set_ylim(-0.7, len(chs) - 0.3)
        ax.spines[['top', 'right', 'left']].set_visible(False)
        ax.legend(handles=[matplotlib.lines.Line2D([], [], color=c, lw=1.5, label=l) for _, _, c, l in cls] + [matplotlib.patches.Patch(color='#e0e0e0', label='terminal tenths')],
                  fontsize=5, ncol=4, loc='lower right', bbox_to_anchor=(1, 1), frameon=False)
        ax.set_title(f'{G}: E-bearing compound blocks ({sum(1 for r in runs if r["haplotype"] == G)}) by number of distinct entries', fontsize=7, loc='left')
        fig.text(0.01, 0.005, prov, fontsize=5, color=COL['text2']); fig.tight_layout(rect=(0, 0.02, 1, 1)); fig.savefig(f'{fd}/chromosome_map_{G}.png', dpi=600); plt.close(fig)
    log(f'  figures written to {fd}')


if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('--inv', required=True); ap.add_argument('--run', required=True); ap.add_argument('--out', required=True)
    ap.add_argument('--genomes', nargs='+', default=['Gar', 'Mac']); ap.add_argument('--seed', type=int, default=20261217); ap.add_argument('--no-figures', action='store_true')
    ap.add_argument('--token-label', default='', help='name of the copy groups, written in the outputs')
    ap.add_argument('--copy-tokens', default='', help='TSV copy_id, token_id, token_state, token_reference_bp: groups used in place of the library entries (empty token_id = copy left out)')
    A = ap.parse_args(); t0 = time.time()
    import net_common; net_common.TOKEN_LABEL = A.token_label
    build(A.inv, A.run.replace('\\', '/'), A.out.replace('\\', '/'), A.genomes, A.seed, not A.no_figures, log=lambda *a: print(*a, flush=True), tokens=A.copy_tokens); print(f'done in {time.time() - t0:.0f} s')
