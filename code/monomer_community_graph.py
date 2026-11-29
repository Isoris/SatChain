#!/usr/bin/env python3
"""monomer_community_graph.py (2026-11-17, utility): strand-aware transition graph of monomers, one level above the single monomer.

ANNOTATION / utility layer: reads the monomer copies and the de novo definitions, changes nothing.
Nodes = letters (default), subfamilies, families or raw monomer classes. Edges = transitions between CONSECUTIVE confident copies of
one array (next copy starts <= --max-gap bp after the previous one; identity >= --min-id; a copy without a label breaks the chain).
Strand: copy strand x orientation of its class against the family representative (same rule as array_architecture.py), so the
transition is read in the orientation of the monomer, not of the chromosome:
  HT    head-to-tail, both copies on the same strand; direction a -> b follows the monomer orientation (on '-' the pair is reversed)
  CONV  + then - (the two copies point towards each other; an inversion junction)
  DIV   - then + (they point away from each other)
  UNK   a strand is undetermined
Communities: undirected graph of the off-diagonal transitions with count >= --min-count (all types summed), networkx Louvain with
--seeds fixed seeds; reference partition = the seed with the highest modularity; stability = mean pairwise adjusted Rand index over
the seeds, and per node the mean Jaccard overlap of its community with the reference. Greedy modularity is reported as a second
method (ARI against the reference).

usage: python -E -P monomer_community_graph.py <out dir> --genome Mac [--level letter|subfamily|family|class] [--min-count 5]
       [--min-id 80] [--max-gap 10] [--seeds 20] [--top 70] [--root V] [--defs <definitions>]
"""
import os as _os5, sys as _sys5; _sys5.path.insert(0, _os5.path.dirname(_os5.path.abspath(__file__))); import sc5   # v5.0: genomes and paths from config
import sys, os, csv, argparse, collections, math, datetime, itertools
import numpy as np
csv.field_size_limit(1 << 30)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import array_architecture as AA


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); ap.add_argument('out'); ap.add_argument('--genome', required=True)
    here = os.path.dirname(os.path.abspath(__file__)); V = os.path.dirname(here)
    ap.add_argument('--level', default='letter', choices=['letter', 'subfamily', 'family', 'class']); ap.add_argument('--min-count', type=int, default=5)
    ap.add_argument('--min-id', type=float, default=80.0); ap.add_argument('--max-gap', type=int, default=10); ap.add_argument('--seeds', type=int, default=20)
    ap.add_argument('--top', type=int, default=70, help='nodes drawn (largest off-diagonal weight)'); ap.add_argument('--root', default=V)
    ap.add_argument('--defs', default=sc5.path('defs_final', ''))
    a = ap.parse_args(); G = a.genome; os.makedirs(a.out, exist_ok=True)
    ORI = AA.class_orientation(G, a)
    E = collections.Counter(); N = collections.Counter(); NB = collections.Counter(); NA = collections.defaultdict(set); nread = 0
    RT = a.root.replace(chr(92), '/')      # 2026-11-29: the step-03 folders from the genome config (prefix), not a fixed 'fClaHyb_<G>'
    for p in (os.path.join(sc5.out_dir(G, RT), '03_monomer_copies.tsv'), os.path.join(sc5.new_dir(G, RT), '03_monomer_copies.tsv')):
        if not os.path.exists(p): continue
        with open(p, newline='') as fh:
            h = fh.readline().rstrip('\n').split('\t'); ix = {k: i for i, k in enumerate(h)}
            iA, iS, iE, iT, iM, iI = (ix[k] for k in ('array_id', 'genomic_start_0based', 'genomic_end', 'strand', 'monomer_class', 'best_alignment_identity'))
            mxs = max(iA, iS, iE, iT, iM, iI) + 1; prev = None
            for l in fh:
                f = l.split('\t', mxs); nread += 1
                try: idt = float(f[iI])
                except ValueError: prev = None; continue
                o = ORI.get((f[iA], f[iM]))
                if idt < a.min_id: prev = None; continue
                if a.level == 'class': lab = f[iA] + '|' + f[iM]; st = f[iT]
                else:
                    lab = o[a.level] if o else ''
                    if not lab or lab.startswith('new:') or lab in ('unsupported', 'unassigned'): prev = None; continue
                    st = AA.mul(f[iT], o['orient']) if o['orient'] != '.' else '.'
                s, e = int(f[iS]), int(f[iE]); N[lab] += 1; NB[lab] += e - s; NA[lab].add(f[iA])
                if prev and prev[0] == f[iA] and 0 <= s - prev[2] <= a.max_gap:
                    pl, ps = prev[3], prev[4]
                    if '.' in (ps, st): E[('UNK', pl, lab)] += 1
                    elif ps == st: E[('HT', pl, lab) if st == '+' else ('HT', lab, pl)] += 1
                    elif ps == '+': E[('CONV',) + tuple(sorted((pl, lab)))] += 1
                    else: E[('DIV',) + tuple(sorted((pl, lab)))] += 1
                prev = (f[iA], s, e, lab, st)
    print(G, a.level, f'{nread} copies read, {sum(N.values())} labelled confident copies, {len(N)} nodes, {sum(E.values())} transitions', flush=True)
    import networkx as nx
    from sklearn.metrics import adjusted_rand_score
    W = collections.Counter()
    for (t, x, y), n in E.items():
        if x != y: W[tuple(sorted((x, y)))] += n
    g = nx.Graph()
    for (x, y), n in W.items():
        if n >= a.min_count: g.add_edge(x, y, weight=n)
    tag = f'{G}_{a.level}'; nodes = sorted(g.nodes())
    parts = []; mods = []
    for sd in range(a.seeds):
        cm = nx.community.louvain_communities(g, weight='weight', seed=sd) if g.number_of_edges() else []
        lab = {}
        for i, c in enumerate(cm):
            for v in c: lab[v] = i
        parts.append(lab); mods.append(nx.community.modularity(g, cm, weight='weight') if cm else 0.0)
    ref_i = int(np.argmax(mods)) if mods else 0; ref = parts[ref_i] if parts else {}
    aris = [adjusted_rand_score([parts[i][v] for v in nodes], [parts[j][v] for v in nodes]) for i, j in itertools.combinations(range(len(parts)), 2)] if nodes else []
    gm = nx.community.greedy_modularity_communities(g, weight='weight') if g.number_of_edges() else []
    gl = {v: i for i, c in enumerate(gm) for v in c}
    # communities renumbered by size; per-node stability
    members = collections.defaultdict(set)
    for v, c in ref.items(): members[c].add(v)
    order = sorted(members, key=lambda c: (-sum(NB[v] for v in members[c]), sorted(members[c])[0])); cid = {c: i + 1 for i, c in enumerate(order)}
    stab = {}
    for v in nodes:
        js = []
        for pt in parts:
            mine = {u for u in nodes if pt[u] == pt[v]}; js.append(len(mine & members[ref[v]]) / len(mine | members[ref[v]]))
        stab[v] = float(np.mean(js))
    selfc = {x: n for (t, x, y), n in E.items() if x == y and t == 'HT'}
    inv = collections.Counter()
    for (t, x, y), n in E.items():
        if t in ('CONV', 'DIV'): inv[x] += n; inv[y] += n if y != x else 0
    outc = collections.Counter()
    for (t, x, y), n in E.items(): outc[x] += n; outc[y] += n if y != x else 0
    with open(os.path.join(a.out, f'monomer_graph_{tag}_nodes.tsv'), 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(['genome', 'level', 'node', 'copies', 'bp', 'n_arrays', 'self_head_to_tail_transitions', 'transitions_total', 'self_share', 'strand_switch_transitions', 'in_graph', 'community',
                    'community_size', 'community_stability_jaccard', 'greedy_modularity_community'])
        for v in sorted(N, key=lambda v: -NB[v]):
            w.writerow([G, a.level, v, N[v], NB[v], len(NA[v]), selfc.get(v, 0), outc[v], round(selfc.get(v, 0) / outc[v], 4) if outc[v] else '', inv[v], int(v in g),
                        cid[ref[v]] if v in ref else '', len(members[ref[v]]) if v in ref else '', round(stab[v], 3) if v in stab else '', gl.get(v, '')])
    with open(os.path.join(a.out, f'monomer_graph_{tag}_edges.tsv'), 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(['genome', 'level', 'type', 'from', 'to', 'count', 'share_of_from_transitions', 'same_community', 'kept_in_graph'])
        for (t, x, y), n in sorted(E.items(), key=lambda z: -z[1]):
            if x == y and t == 'HT': continue
            if n < max(2, a.min_count // 2): continue
            w.writerow([G, a.level, t, x, y, n, round(n / outc[x], 4) if outc[x] else '', int(x in ref and y in ref and ref[x] == ref[y]), int(W.get(tuple(sorted((x, y))), 0) >= a.min_count)])
    with open(os.path.join(a.out, f'monomer_graph_{tag}_communities.tsv'), 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(['genome', 'level', 'community', 'n_nodes', 'bp', 'families', 'mean_stability_jaccard', 'internal_weight', 'external_weight', 'members'])
        for c in order:
            mem = sorted(members[c], key=lambda v: -NB[v]); iw = sum(d['weight'] for u, v, d in g.edges(data=True) if u in members[c] and v in members[c])
            ew = sum(d['weight'] for u, v, d in g.edges(data=True) if (u in members[c]) != (v in members[c]))
            fams = sorted({v.split('.V')[0].split('|')[0] for v in mem})
            w.writerow([G, a.level, cid[c], len(mem), sum(NB[v] for v in mem), ';'.join(fams[:12]), round(float(np.mean([stab[v] for v in mem])), 3), iw, ew, ';'.join(mem)])
    summ = dict(genome=G, level=a.level, copies_read=nread, labelled_confident_copies=sum(N.values()), nodes_total=len(N), transitions=sum(E.values()),
                self_head_to_tail_share=round(sum(selfc.values()) / max(1, sum(E.values())), 4), strand_switch_transitions=sum(n for (t, x, y), n in E.items() if t in ('CONV', 'DIV')),
                graph_nodes=g.number_of_nodes(), graph_edges=g.number_of_edges(), min_count=a.min_count, connected_components=nx.number_connected_components(g) if g.number_of_nodes() else 0,
                louvain_communities_reference=len(members), communities_min_max_over_seeds=f"{min(len(set(p.values())) for p in parts)}-{max(len(set(p.values())) for p in parts)}" if parts and nodes else '',
                modularity_reference=round(mods[ref_i], 4) if mods else '', modularity_min=round(min(mods), 4) if mods else '', seeds=a.seeds, reference_seed=ref_i,
                mean_pairwise_ARI=round(float(np.mean(aris)), 4) if aris else '', min_pairwise_ARI=round(float(np.min(aris)), 4) if aris else '',
                greedy_modularity_communities=len(gm), ARI_greedy_vs_reference=round(adjusted_rand_score([ref[v] for v in nodes], [gl[v] for v in nodes]), 4) if nodes else '',
                multi_family_communities=sum(1 for c in members if len({v.split('.V')[0].split('|')[0] for v in members[c]}) > 1))
    with open(os.path.join(a.out, f'monomer_graph_{tag}_summary.tsv'), 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(['quantity', 'value'])
        for k, v in summ.items(): w.writerow([k, v])
    for k, v in summ.items(): print(f'  {k}\t{v}')
    draw(a, G, g, E, ref, cid, members, NB, stab, summ, tag)


def draw(a, G, g, E, ref, cid, members, NB, stab, summ, tag):
    if g.number_of_nodes() < 2: return
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    plt.rcParams['pdf.fonttype'] = 42; plt.rcParams['ps.fonttype'] = 42; plt.rcParams['font.family'] = 'DejaVu Sans'
    wdeg = dict(g.degree(weight='weight')); keep = set(sorted(g.nodes(), key=lambda v: -wdeg[v])[:a.top])
    comm = sorted({ref[v] for v in keep}, key=lambda c: cid[c]); pal = list(plt.get_cmap('tab20').colors) + list(plt.get_cmap('tab20b').colors)
    col = {c: pal[i % len(pal)] for i, c in enumerate(comm)}
    pos = {}; cen = {}; x0 = 0.0; y0 = 0.0; rowh = 0.0; Wd = 30.0
    for c in comm:
        mem = sorted([v for v in members[c] if v in keep], key=lambda v: -NB[v]); n = len(mem); rad = 0.3 + 0.17 * n; wc = 2 * rad + 6.0
        if x0 + wc > Wd and x0 > 0: x0 = 0.0; y0 -= rowh + 1.3; rowh = 0.0
        cx, cy = x0 + wc / 2, y0 - rad
        for i, v in enumerate(mem):
            ang = math.pi / 2 - 2 * math.pi * i / max(1, n); pos[v] = (cx + rad * math.cos(ang), cy + rad * math.sin(ang)) if n > 1 else (cx, cy); cen[v] = (cx, cy - (0.2 if n == 1 else 0))
        x0 += wc; rowh = max(rowh, 2 * rad)
    fig, ax = plt.subplots(figsize=(16.5, 11.7)); fig.patch.set_facecolor('white'); ax.axis('off')
    mx = max(n for (t, x, y), n in E.items() if x != y) if any(x != y for (t, x, y) in E) else 1
    for (t, x, y), n in sorted(E.items(), key=lambda z: z[1]):
        if x == y or x not in pos or y not in pos or n < a.min_count: continue
        inside = ref[x] == ref[y]; lw = 0.4 + 3.2 * math.log1p(n) / math.log1p(mx)
        if t == 'HT': ax.annotate('', xy=pos[y], xytext=pos[x], arrowprops=dict(arrowstyle='-|>', color='#333333' if inside else '#9aa5b1', lw=lw, shrinkA=6, shrinkB=6, mutation_scale=7 + 2 * lw, connectionstyle='arc3,rad=0.15', alpha=0.9 if inside else 0.55), zorder=2)
        else: ax.plot([pos[x][0], pos[y][0]], [pos[x][1], pos[y][1]], color='#c0392b' if t in ('CONV', 'DIV') else '#b08a2e', lw=lw, ls=(0, (3, 2)), alpha=0.8, zorder=1)
    for v in pos:
        ax.scatter(*pos[v], s=40 + 22 * math.log10(max(10, NB[v])), color=col[ref[v]], edgecolor='white', linewidth=0.7, zorder=3)
        dx, dy = pos[v][0] - cen[v][0], pos[v][1] - cen[v][1]; nr = math.hypot(dx, dy) or 1.0; dx, dy = dx / nr, dy / nr
        ax.text(pos[v][0] + 0.14 * dx, pos[v][1] + 0.14 * dy, v, fontsize=6, ha='left' if dx > 0.3 else ('right' if dx < -0.3 else 'center'), va='bottom' if dy > 0.3 else ('top' if dy < -0.3 else 'center'), zorder=5, color='#1c2733')
    for c in comm:
        mem = [v for v in members[c] if v in pos]; cx = np.mean([cen[v][0] for v in mem]); top = max(pos[v][1] for v in mem)
        ax.text(cx, top + 0.42, f'community {cid[c]}  (n = {len(members[c])}, stability {np.mean([stab[v] for v in members[c]]):.2f})', fontsize=6.5, fontweight='bold', ha='center', va='bottom', color=col[c])
    xs = [p[0] for p in pos.values()]; ys = [p[1] for p in pos.values()]; ax.set_xlim(min(xs) - 2.0, max(xs) + 2.0); ax.set_ylim(min(ys) - 1.2, max(ys) + 1.0); ax.set_aspect('equal', adjustable='datalim')
    h = [Line2D([], [], color='#333333', lw=2, marker='>', markersize=5, label='head-to-tail transition inside a community (arrow = monomer orientation)'),
         Line2D([], [], color='#9aa5b1', lw=2, label='head-to-tail transition between communities'),
         Line2D([], [], color='#c0392b', lw=2, ls=(0, (3, 2)), label='strand switch (convergent or divergent pair = inversion junction)'),
         Line2D([], [], color='#b08a2e', lw=2, ls=(0, (3, 2)), label='transition with an undetermined strand'),
         Line2D([], [], marker='o', ls='', color='#777777', markersize=7, label='node = ' + a.level + '; one colour per community (named above each circle); size ~ log bp')]
    ax.legend(handles=h, loc='lower left', fontsize=7.5, frameon=False, bbox_to_anchor=(0.0, -0.05), ncol=2)
    fig.text(0.02, 0.98, f"{sc5.short_label(G)}: monomer community graph, level = {a.level}", fontsize=13, fontweight='bold', ha='left', va='top')
    fig.text(0.02, 0.957, f"transitions between consecutive confident copies (identity >= {a.min_id:g} %), strand-aware; edges with >= {a.min_count} transitions; {summ['graph_nodes']} nodes, {summ['graph_edges']} edges, "
             f"{summ['louvain_communities_reference']} Louvain communities (modularity {summ['modularity_reference']}); stability over {a.seeds} seeds: mean pairwise ARI {summ['mean_pairwise_ARI']}; "
             f"self head-to-tail share of all transitions {summ['self_head_to_tail_share']}; drawn: the {len(pos)} nodes with the largest off-diagonal weight", fontsize=7.5, ha='left', va='top', wrap=True)
    fig.text(0.02, 0.006, f'copies: {a.root}\\out, new03_{G} | definitions: {a.defs} | monomer_community_graph.py --genome {G} --level {a.level} --min-count {a.min_count} --min-id {a.min_id:g} --max-gap {a.max_gap} --seeds {a.seeds} | {datetime.date.today()}',
             fontsize=5.5, ha='left', va='bottom', color='#555')
    fig.savefig(os.path.join(a.out, f'monomer_graph_{tag}.pdf')); fig.savefig(os.path.join(a.out, f'monomer_graph_{tag}.png'), dpi=450); plt.close(fig)


if __name__ == '__main__':
    main()
