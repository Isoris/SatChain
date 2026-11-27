#!/usr/bin/env python3
"""feature_association_graph.py (2026-11-17): strand-aware graph of feature associations above the monomers.

Reads the feature table of array_architecture.py (annotation layer; changes nothing). Every locus is one ordered string of oriented
features. Nodes = oriented features: satellite subfamily (+ / -), gene-array type (+ / -), TE family (+ / -), the RTE LINE and the
~6-kb insert (BLAST hits, + / -), ncRNA genes inside interruptions (+ / -), nested runs of other arrays, assembly gap, and, when an
interruption has no annotated feature, its interruption class. Directed edge A -> B = B is the next feature after A.

ORIENTATION CONVENTION. Each locus is read along the + strand of its dominant satellite family (a locus whose runs are mostly '-'
is reverse-complemented first: order reversed, strands flipped), so "MacSat03.V1+ -> RTE_LINE-" means the same thing on every
chromosome. A+ -> B+ and A+ -> B- are different edges.

LEVELS. fine = runs + the ordered sub-features of every interruption; coarse = runs + one token per interruption
(class | top TE family, with the TE strand).

NULLS (per locus, N permutations, fixed seed), both keep what each locus contains:
  order   run tokens are shuffled among the run positions and the other tokens among the other positions (the run / interruption
          alternation is kept, so the null asks which satellite sits next to which element, not whether runs alternate with
          interruptions);
  strand  the strand of every non-run token is flipped with probability 0.5 (asks whether the orientation is coupled).
An edge is called over-represented when observed >= MIN_COUNT and z >= Z_MIN under a null; z = (observed - null mean) / null sd.

Scopes: genome-wide per genome, per architecture class per genome, and per locus (observed counts only).
usage: python -E -P feature_association_graph.py <architecture out dir> [--level fine coarse] [--perm 300] [--min-count 5] [--z 3]
"""
import os as _os5, sys as _sys5; _sys5.path.insert(0, _os5.path.dirname(_os5.path.abspath(__file__))); import sc5   # v5.0: genomes and paths from config
import sys, os, csv, argparse, collections, random, math, datetime
import numpy as np
csv.field_size_limit(1 << 30)
KCOL = {'sat': '#1b8a8f', 'array': '#e6a100', 'TE': '#7b6fb0', 'RTE': '#c8502a', 'INS': '#8c2d6b', 'gene': '#4f8f3a', 'gap': '#8a949c', 'int': '#b9b3a3'}
KNAME = {'sat': 'satellite run (subfamily)', 'array': 'gene-array run', 'TE': 'TE family (EDTA)', 'RTE': 'RTE LINE (BLAST hit)', 'INS': '~6-kb insert (BLAST hit)',
         'gene': 'ncRNA gene inside an interruption', 'gap': 'assembly gap', 'int': 'interruption without annotated feature'}
def flip(s): return {'+': '-', '-': '+'}.get(s, s)
def rd(p): return csv.DictReader(open(p, newline=''), delimiter='\t')


def tokens(rows, level):
    """rows of one locus in order -> [(kind, name, strand, is_run)]"""
    out = []; i = 0
    while i < len(rows):
        r = rows[i]
        if r['kind'] == 'RUN_SAT': out.append(('sat', r['label'], r['strand'], True))
        elif r['kind'] == 'RUN_GENE': out.append(('array', r['label'], r['strand'], True))
        elif r['kind'] == 'INT':
            j = i + 1; sub = []
            while j < len(rows) and rows[j]['level'] == 'fine': sub.append(rows[j]); j += 1
            if level == 'coarse':
                te = r['sublabel'].split('|')[-1]; out.append(('int', f"{r['label']}|{te}", r['strand'] if te != 'none' else '.', False))
            elif not sub: out.append(('int', r['label'], '.', False))
            else:
                for x in sub:
                    k = {'TE': 'TE', 'RTE': 'RTE', 'INS': 'INS', 'NCRNA': 'gene', 'GAP': 'gap', 'SATN': 'sat'}[x['kind']]
                    nm = x['sublabel'] if k == 'TE' and x['sublabel'] else x['label']
                    out.append((k, nm, '.' if k == 'gap' else x['strand'], False))
            i = j; continue
        i += 1
    return out


def orient(tok, major):
    return [(k, n, flip(s), r) for k, n, s, r in reversed(tok)] if major == '-' else tok


def edges(tok):
    c = collections.Counter()
    for a, b in zip(tok, tok[1:]): c[(a[0], a[1], a[2], b[0], b[1], b[2])] += 1
    return c


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); ap.add_argument('dir'); ap.add_argument('--level', nargs='+', default=['fine', 'coarse'])
    ap.add_argument('--perm', type=int, default=300); ap.add_argument('--min-count', type=int, default=5); ap.add_argument('--z', type=float, default=3.0)
    ap.add_argument('--seed', type=int, default=1); ap.add_argument('--top', type=int, default=36, help='edges drawn per genome')
    a = ap.parse_args(); D = a.dir
    LOC = {(r['genome'], r['locus_id']): r for r in rd(os.path.join(D, 'loci.tsv'))}
    F = collections.defaultdict(list)
    for r in rd(os.path.join(D, 'features.tsv')): F[(r['genome'], r['locus_id'])].append(r)
    prov = open(os.path.join(D, 'PROVENANCE.txt')).read().split('\n')[1] if os.path.exists(os.path.join(D, 'PROVENANCE.txt')) else ''
    for level in a.level:
        rng = random.Random(a.seed); T = {}
        for k, rows in F.items():
            rows.sort(key=lambda r: int(r['order'])); t = orient(tokens(rows, level), LOC[k]['strand_major'])
            if len(t) >= 2: T[k] = t
        scopes = collections.defaultdict(list)
        for k in T:
            scopes[(k[0], 'all')].append(k); scopes[(k[0], LOC[k]['arch_class'])].append(k)
        obs = {k: edges(t) for k, t in T.items()}
        # observed edges per scope get an id; null counts are kept only for them, as (edge, permutation) arrays (small memory)
        SO = {}; SN = {}; EID = {}; NO_ = {}; NS_ = {}
        for sk, ks in scopes.items():
            O = collections.Counter(); nl = collections.Counter()
            for k in ks:
                O.update(obs[k])
                for e in obs[k]: nl[e] += 1
            SO[sk] = O; SN[sk] = nl; EID[sk] = {e: i for i, e in enumerate(O)}
            NO_[sk] = np.zeros((len(O), a.perm), dtype=np.int32); NS_[sk] = np.zeros((len(O), a.perm), dtype=np.int32)
        for k, t in T.items():
            ri = [i for i, x in enumerate(t) if x[3]]; oi = [i for i, x in enumerate(t) if not x[3]]; sks = [(k[0], 'all'), (k[0], LOC[k]['arch_class'])]
            for j in range(a.perm):
                p = list(t); rr = [t[i] for i in ri]; oo = [t[i] for i in oi]; rng.shuffle(rr); rng.shuffle(oo)
                for i, x in zip(ri, rr): p[i] = x
                for i, x in zip(oi, oo): p[i] = x
                q = [x if x[3] or x[2] == '.' or rng.random() < 0.5 else (x[0], x[1], flip(x[2]), x[3]) for x in t]
                for arr, seq in ((NO_, p), (NS_, q)):
                    for e, n in edges(seq).items():
                        for sk in sks:
                            i = EID[sk].get(e)
                            if i is not None: arr[sk][i, j] += n
        rows = []; nodes = []
        for (G, sc), ks in sorted(scopes.items()):
            O = SO[(G, sc)]; nl = SN[(G, sc)]; eid = EID[(G, sc)]
            tot = sum(O.values())
            for e, n in O.most_common():
                vo = NO_[(G, sc)][eid[e]].astype(float); vs = NS_[(G, sc)][eid[e]].astype(float)
                zo = (n - vo.mean()) / vo.std() if vo.std() > 0 else (0.0 if n == vo.mean() else float('inf'))
                zs = (n - vs.mean()) / vs.std() if vs.std() > 0 else (0.0 if n == vs.mean() else float('inf'))
                po = (1 + (vo >= n).sum()) / (a.perm + 1); ps = (1 + (vs >= n).sum()) / (a.perm + 1)
                over = [x for x, z in (('order', zo), ('strand', zs)) if n >= a.min_count and z >= a.z]
                rows.append(dict(level=level, genome=G, scope=sc, from_kind=e[0], from_feature=e[1], from_strand=e[2], to_kind=e[3], to_feature=e[4], to_strand=e[5],
                                 edge=f'{e[1]}{e[2]} -> {e[4]}{e[5]}', observed=n, share_of_edges=round(n / tot, 4), n_loci=nl[e],
                                 null_order_mean=round(float(vo.mean()), 2), null_order_sd=round(float(vo.std()), 2), z_order=round(zo, 2) if math.isfinite(zo) else 'inf', p_order=round(float(po), 4),
                                 null_strand_mean=round(float(vs.mean()), 2), null_strand_sd=round(float(vs.std()), 2), z_strand=round(zs, 2) if math.isfinite(zs) else 'inf', p_strand=round(float(ps), 4),
                                 obs_over_order_null=round(n / vo.mean(), 2) if vo.mean() > 0 else 'inf', obs_over_strand_null=round(n / vs.mean(), 2) if vs.mean() > 0 else 'inf',
                                 over_represented=';'.join(over)))
            nc = collections.Counter(); nlc = collections.defaultdict(set)
            for k in ks:
                for x in T[k]: nc[(x[0], x[1], x[2])] += 1; nlc[(x[0], x[1], x[2])].add(k)
            for (kd, nm, s), n in nc.most_common():
                nodes.append(dict(level=level, genome=G, scope=sc, kind=kd, feature=nm, strand=s, node=f'{nm}{s}', occurrences=n, n_loci=len(nlc[(kd, nm, s)])))
        cols = list(rows[0].keys())
        with open(os.path.join(D, f'assoc_edges_{level}.tsv'), 'w', newline='') as fh:
            w = csv.DictWriter(fh, cols, delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(rows)
        with open(os.path.join(D, f'assoc_nodes_{level}.tsv'), 'w', newline='') as fh:
            w = csv.DictWriter(fh, list(nodes[0].keys()), delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(nodes)
        with open(os.path.join(D, f'assoc_edges_per_locus_{level}.tsv'), 'w', newline='') as fh:
            w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(['level', 'genome', 'locus_id', 'chrom', 'arch_class', 'read_orientation', 'edge', 'observed'])
            for k in sorted(T):
                for e, n in obs[k].most_common(): w.writerow([level, k[0], k[1], LOC[k]['chrom'], LOC[k]['arch_class'], 'reverse-complemented' if LOC[k]['strand_major'] == '-' else 'as on the chromosome', f'{e[1]}{e[2]} -> {e[4]}{e[5]}', n])
        print(level, 'edges', len(rows), 'over-represented', sum(1 for r in rows if r['over_represented']), flush=True)
        draw(D, level, rows, a, prov)


def draw(D, level, rows, a, prov):
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, networkx as nx
    from matplotlib.lines import Line2D
    plt.rcParams['pdf.fonttype'] = 42; plt.rcParams['ps.fonttype'] = 42; plt.rcParams['font.family'] = 'DejaVu Sans'
    from matplotlib.backends.backend_pdf import PdfPages
    pdf = PdfPages(os.path.join(D, f'assoc_graph_{level}.pdf'))
    for G in sorted({r['genome'] for r in rows}):
        for sc in ['all'] + [c for c in 'PCVISRG' if any(r['genome'] == G and r['scope'] == c for r in rows)]:
            E = [r for r in rows if r['genome'] == G and r['scope'] == sc and r['observed'] >= (a.min_count if sc == 'all' else 3)]
            E = sorted(E, key=lambda r: -r['observed'])[:a.top]
            if len(E) < 2: continue
            g = nx.DiGraph()
            for r in E:
                u = r['from_feature'] + r['from_strand']; v = r['to_feature'] + r['to_strand']
                g.add_node(u, kind=r['from_kind']); g.add_node(v, kind=r['to_kind']); g.add_edge(u, v, n=r['observed'], over=r['over_represented'])
            # layout: every connected component on its own circle, components packed in rows (largest first); deterministic
            comps = sorted(nx.weakly_connected_components(g), key=lambda c: (-len(c), sorted(c)[0])); pos = {}; cen = {}
            x0 = 0.0; y0 = 0.0; rowh = 0.0; W = 9.0
            for cset in comps:
                n = len(cset); rad = 0.35 + 0.16 * n; wcell = 2 * rad + 2.6
                if x0 + wcell > W and x0 > 0: x0 = 0.0; y0 -= rowh + 0.9; rowh = 0.0
                cx, cy = x0 + wcell / 2, y0 - rad; order = sorted(cset, key=lambda v: (g.nodes[v]['kind'], v))
                # put neighbours next to each other: greedy walk along the strongest edges
                und = g.to_undirected(); walk = [max(order, key=lambda v: und.degree(v))]; left = set(order) - set(walk)
                while left:
                    nb = [(und[walk[-1]][v].get('n', 0), v) for v in und[walk[-1]] if v in left and v != walk[-1]]
                    nxt = max(nb)[1] if nb else sorted(left)[0]; walk.append(nxt); left.discard(nxt)
                for i, v in enumerate(walk):
                    ang = math.pi / 2 - 2 * math.pi * i / max(1, n); pos[v] = (cx + rad * math.cos(ang), cy + rad * math.sin(ang)); cen[v] = (cx, cy)
                x0 += wcell; rowh = max(rowh, 2 * rad)
            fig, ax = plt.subplots(figsize=(11.69, 8.27)); fig.patch.set_facecolor('white'); ax.axis('off')
            mx = max(d['n'] for _, _, d in g.edges(data=True))
            for u, v, d in g.edges(data=True):
                col = '#c0392b' if 'strand' in d['over'] else ('#1f4e9c' if 'order' in d['over'] else '#b5b5b5')
                w = 0.6 + 4.0 * math.log1p(d['n']) / math.log1p(mx)
                if u == v:
                    x, y = pos[u]; dx, dy = x - cen[u][0], y - cen[u][1]; nrm = math.hypot(dx, dy) or 1.0; dx, dy = dx / nrm, dy / nrm
                    ax.add_patch(plt.Circle((x - 0.13 * dx, y - 0.13 * dy), 0.13, fill=False, color=col, lw=w, zorder=1))
                    ax.text(x - 0.33 * dx, y - 0.33 * dy, str(d['n']), fontsize=6, color=col, ha='center', va='center', zorder=4)
                else:
                    ax.annotate('', xy=pos[v], xytext=pos[u], arrowprops=dict(arrowstyle='-|>', color=col, lw=w, shrinkA=9, shrinkB=9, mutation_scale=9 + 2 * w,
                                                                             connectionstyle='arc3,rad=0.14'), zorder=2)
                    mxp = (pos[u][0] * 0.55 + pos[v][0] * 0.45, pos[u][1] * 0.55 + pos[v][1] * 0.45); ax.text(mxp[0], mxp[1], str(d['n']), fontsize=6, color=col, ha='center', va='center', zorder=4,
                                                                                                         bbox=dict(boxstyle='round,pad=0.1', fc='white', ec='none', alpha=0.8))
            for n_, d in g.nodes(data=True):
                ax.scatter(*pos[n_], s=110, color=KCOL[d['kind']], edgecolor='white', linewidth=0.8, zorder=3)
                dx, dy = pos[n_][0] - cen[n_][0], pos[n_][1] - cen[n_][1]; nrm = math.hypot(dx, dy) or 1.0; dx, dy = dx / nrm, dy / nrm
                ax.text(pos[n_][0] + 0.12 * dx, pos[n_][1] + 0.12 * dy, n_, fontsize=6.5, ha='left' if dx > 0.3 else ('right' if dx < -0.3 else 'center'),
                        va='bottom' if dy > 0.3 else ('top' if dy < -0.3 else 'center'), color='#1c2733', zorder=5)
            xs = [p[0] for p in pos.values()]; ys = [p[1] for p in pos.values()]; ax.set_xlim(min(xs) - 1.5, max(xs) + 1.5); ax.set_ylim(min(ys) - 0.9, max(ys) + 0.6); ax.set_aspect('equal', adjustable='datalim')
            kinds = sorted({d['kind'] for _, d in g.nodes(data=True)})
            h = [Line2D([], [], marker='o', ls='', color=KCOL[k], label=('interruption: class | top TE family, TE strand' if (k == 'int' and level == 'coarse') else KNAME[k]), markersize=8) for k in kinds]
            h += [Line2D([], [], color='#c0392b', lw=2.5, label=f'edge over-represented against the strand null (z >= {a.z:g})'),
                  Line2D([], [], color='#1f4e9c', lw=2.5, label=f'edge over-represented against the order null only (z >= {a.z:g})'),
                  Line2D([], [], color='#b5b5b5', lw=2.5, label='edge not over-represented; number = adjacency count, width ~ log count')]
            ax.legend(handles=h, loc='lower left', fontsize=7.5, frameon=False, ncol=2, bbox_to_anchor=(0.0, -0.06))
            title = f"{sc5.short_label(G)}: feature associations, {level} level, " + ('all classified loci' if sc == 'all' else f'class {sc} loci')
            fig.text(0.02, 0.975, title, fontsize=12, fontweight='bold', ha='left', va='top')
            fig.text(0.02, 0.945, f'top {len(E)} adjacencies; every locus read along the + strand of its dominant satellite; + / - = feature strand in that reading', fontsize=8, ha='left', va='top')
            fig.text(0.02, 0.008, f'{prov} | features.tsv of array_architecture.py | feature_association_graph.py --perm {a.perm} --min-count {a.min_count} | {datetime.date.today()}', fontsize=5.5, ha='left', va='bottom', color='#555')
            pdf.savefig(fig)
            if sc == 'all': fig.savefig(os.path.join(D, f'assoc_graph_{level}_{G}.png'), dpi=450)
            plt.close(fig)
    pdf.close()


if __name__ == '__main__':
    main()
