"""letter_trees.py (2026-11-17, exploratory annotation; reads the definitions, changes nothing): a tree of the letters of each family,
rooted with the other species, to give the DIRECTION of change (author: which letter came from which, and how far apart).
Per complex family with >= MINLET letters:
  sequences   the representative consensus of every letter (letters_book.fa) + an OUTGROUP = the family representative of the other
              genome most identical to this family's representative (circular identity, both strands; >= OUTMIN %, else no outgroup and
              the tree is rooted at its midpoint and marked 'unrooted: direction unknown').
  alignment   every sequence projected onto the family representative (one column per position; denovo_final.project).
  tree        neighbour joining on the share of differing positions; rooted on the outgroup.
  direction   Fitch parsimony per position, the root taking the outgroup base where it is among the possible ones; every substitution is
              placed on a branch as ancestral > derived. Root-to-tip number of substitutions = relative age of a letter's lineage
              (not years: homogenisation and amplification do not tick like a clock).
Outputs letter_trees_2026-11-17/<G>/: <family>.nwk, branches.tsv (one row per branch), substitutions.tsv (one row per change),
tips.tsv (letter, subfamily, bp, substitutions from the root), spectrum_polarised.tsv; letter_trees_<G>.pdf (one page per family,
names as selectable text) and png/<family>.png for the 12 largest.
usage: letter_trees.py <G> <denovo_final dir (holds Gar/ and Mac/)>"""
import sys, os, csv, collections
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import famtest as ft, denovo_final as df
csv.field_size_limit(1 << 30)
G, DD = sys.argv[1:3]; O = 'Mac' if G == 'Gar' else 'Gar'; MINLET = 4; OUTMIN = 60.0; BS = 'ACGT'
R = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); OUT = f'{R}/letter_trees_2026-11-17/{G}'; os.makedirs(OUT + '/png', exist_ok=True)
def fa(p):
    d = {}; n = None
    for l in open(p):
        l = l.strip()
        if l.startswith('>'): n = l[1:].split()[0]; d[n] = ''
        elif l: d[n] += l.upper()
    return d
fams = {r['family']: r for r in csv.DictReader(open(f'{DD}/{G}/families.tsv'), delimiter='\t')}
lets = collections.defaultdict(list)
for r in csv.DictReader(open(f'{DD}/{G}/letters.tsv'), delimiter='\t'): lets[r['family']].append(r)
book = fa(f'{DD}/{G}/letters_book.fa'); reps = fa(f'{DD}/{G}/family_representatives.fa'); oreps = fa(f'{DD}/{O}/family_representatives.fa')
ofam = {r['family']: r for r in csv.DictReader(open(f'{DD}/{O}/families.tsv'), delimiter='\t')}
ocand = [(f, s) for f, s in oreps.items() if ofam[f]['sequence_type'] == 'complex' and int(ofam[f]['confident_bp']) >= 5000]
def nj(D, names):
    """neighbour joining; returns children dict {node: (a, b)}, branch length dict, last node id"""
    D = D.astype(float).copy(); ids = list(range(len(names))); ch = {}; bl = {}; nxt = len(names)
    while len(ids) > 2:
        n = len(ids); r = D.sum(1); Q = (n - 2) * D - r[:, None] - r[None, :]; np.fill_diagonal(Q, np.inf)
        i, j = divmod(int(Q.argmin()), n); i, j = min(i, j), max(i, j)
        li = 0.5 * D[i, j] + (r[i] - r[j]) / (2 * (n - 2)); lj = D[i, j] - li
        ch[nxt] = (ids[i], ids[j]); bl[ids[i]] = max(li, 0); bl[ids[j]] = max(lj, 0)
        d = 0.5 * (D[i] + D[j] - D[i, j]); D = np.vstack([D, d]); d2 = np.append(d, 0); D = np.column_stack([D, d2])
        keep = [k for k in range(n + 1) if k not in (i, j)]; D = D[np.ix_(keep, keep)]; ids = [ids[k] for k in range(n) if k not in (i, j)] + [nxt]; nxt += 1
    ch[nxt] = (ids[0], ids[1]); bl[ids[0]] = D[0, 1] / 2; bl[ids[1]] = D[0, 1] / 2
    return ch, bl, nxt
def reroot(ch, root, og):
    """re-root the unrooted NJ tree on the branch leading to tip og; returns children dict with a new root"""
    adj = collections.defaultdict(set)
    for p, (a, b) in ch.items(): adj[p] |= {a, b}; adj[a].add(p); adj[b].add(p)
    a, b = ch[root]; adj[a].discard(root); adj[b].discard(root); adj[a].add(b); adj[b].add(a); del adj[root]      # remove the arbitrary NJ root
    nb = next(iter(adj[og])); new = max(adj) + 1; adj[og] = {new}; adj[nb].discard(og); adj[nb].add(new); adj[new] = {og, nb}
    out = {}; stack = [(new, None)]
    while stack:
        x, par = stack.pop(); kids = [k for k in adj[x] if k != par]
        if kids: out[x] = tuple(kids); stack += [(k, x) for k in kids]
    return out, new
spec = collections.Counter(); oppb = collections.Counter(); TIP = []; BR = []; SUB = []; pages = []
order = sorted([f for f in lets if fams[f]['sequence_type'] == 'complex' and len(lets[f]) >= MINLET], key=lambda f: -int(fams[f]['confident_bp']))
for f in order:
    ref = reps[f]; L = len(ref); og = max(((ft.pair_id(ref, s, 0), of) for of, s in ocand if 0.7 <= len(s) / L <= 1 / 0.7), default=(0, None))
    names = [r['letter'] for r in lets[f]]; seqs = [book[n] for n in names]; rooted = og[0] >= OUTMIN
    if rooted: names.append('OUT:' + og[1]); seqs.append(oreps[og[1]])
    M = np.array([df.project(ref, s) for s in seqs]); n = len(names); D = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            ok = (M[i] < 4) & (M[j] < 4); D[i, j] = D[j, i] = (M[i][ok] != M[j][ok]).mean() if ok.sum() else 1.0
    ch, bl, root = nj(D, names)
    if rooted: ch, root = reroot(ch, root, n - 1)
    # Fitch per column
    post = []; stack = [root]
    while stack:
        x = stack.pop(); post.append(x); stack += list(ch.get(x, ()))
    post = post[::-1]; par = {k: p for p, ks in ch.items() for k in ks}; nsub = collections.Counter(); subs = collections.defaultdict(list)
    for c in range(L):
        st = {}
        for x in post:
            if x not in ch: st[x] = {int(M[x, c])} if M[x, c] < 4 else set(range(4))
            else:
                sets = [st[k] for k in ch[x]]; inter = set.intersection(*sets); st[x] = inter if inter else set.union(*sets)
        fin = {}; ogb = int(M[n - 1, c]) if rooted and M[n - 1, c] < 4 else None
        for x in post[::-1]:
            if x == root: fin[x] = ogb if ogb in st[x] else min(st[x])
            else: fin[x] = fin[par[x]] if fin[par[x]] in st[x] else min(st[x])
            if x != root and fin[x] != fin[par[x]] and not (x not in ch and M[x, c] >= 4):
                nsub[x] += 1; subs[x].append((c + 1, BS[fin[par[x]]], BS[fin[x]]))
        oppb[BS[fin[root]]] += 1
    depth = {root: 0}
    for x in post[::-1]:
        if x != root: depth[x] = depth[par[x]] + nsub[x]
    lr = {r['letter']: r for r in lets[f]}
    for i, nm in enumerate(names):
        if nm.startswith('OUT:'): continue
        TIP.append((f, nm, lr[nm]['subfamily'], lr[nm]['confident_bp'], depth[i], nsub[i], 'yes' if rooted else 'no'))
    for x in post:
        if x == root: continue
        lab = names[x] if x not in ch else f'node{x}'
        BR.append((f, lab, f'node{par[x]}' if par[x] != root else 'root', nsub[x], 'yes' if rooted else 'no'))
        for (p_, a, b) in subs[x]:
            SUB.append((f, lab, p_, a, b, 'yes' if rooted else 'no'))
            if rooted and not lab.startswith('OUT:'): spec[(a, b)] += 1
    def nwk(x): return (names[x].replace(':', '_') if x not in ch else '(' + ','.join(nwk(k) for k in ch[x]) + ')') + (f':{nsub[x]}' if x != root else '')
    open(f'{OUT}/{f}.nwk', 'w').write(nwk(root) + ';\n')
    pages.append((f, names, ch, root, nsub, depth, rooted, og, lr))
def wr(p, head, rows):
    with open(p, 'w', newline='\n') as fh:
        fh.write(head + '\n'); [fh.write('\t'.join(map(str, r)) + '\n') for r in rows]
wr(f'{OUT}/tips.tsv', 'family\tletter\tsubfamily\tconfident_bp\tsubstitutions_from_root\tsubstitutions_on_own_branch\trooted', TIP)
wr(f'{OUT}/branches.tsv', 'family\tbranch_to\tfrom\tsubstitutions\trooted', BR)
wr(f'{OUT}/substitutions.tsv', 'family\tbranch_to\tposition_1based\tancestral\tderived\trooted', SUB)
TS = {('A', 'G'), ('G', 'A'), ('C', 'T'), ('T', 'C')}; tot = sum(spec.values()); ts = sum(v for k, v in spec.items() if k in TS)
wr(f'{OUT}/spectrum_polarised.tsv', 'ancestral\tderived\tkind\tsubstitutions\troot_positions_with_that_base\trate', [(a, b, 'transition' if (a, b) in TS else 'transversion', spec[(a, b)], oppb[a], f'{spec[(a, b)] / max(1, oppb[a]):.4f}') for a in BS for b in BS if a != b])
gc2at = sum(v for (a, b), v in spec.items() if a in 'GC' and b in 'AT') / max(1, oppb['G'] + oppb['C']); at2gc = sum(v for (a, b), v in spec.items() if a in 'AT' and b in 'GC') / max(1, oppb['A'] + oppb['T'])
nr = sum(1 for p in pages if p[6]); print(f'== {G}: {len(pages)} families with >= {MINLET} letters; rooted with an outgroup from {O}: {nr}; substitutions placed with direction: {tot}')
print(f'   transitions / transversions {ts / max(1, tot - ts):.2f}; GC>AT {gc2at:.3f} vs AT>GC {at2gc:.3f} per root position (ratio {gc2at / max(1e-9, at2gc):.2f}); most frequent: ' + ', '.join(f'{a}>{b} {v}' for (a, b), v in spec.most_common(5)))
for f, names, ch, root, nsub, depth, rooted, og, lr in pages[:8]:
    d = sorted(((depth[i], names[i]) for i in range(len(names)) if not names[i].startswith('OUT:')))
    print(f'   {f}: {len(d)} letters; outgroup {og[1]} ({og[0]:.0f} %)' + ('' if rooted else ' NOT USED') + f'; substitutions from the root: closest {d[0][1].split(".", 1)[1]} {d[0][0]}, farthest {d[-1][1].split(".", 1)[1]} {d[-1][0]}')
# ---------------- gallery
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Patch
plt.rcParams.update({'font.family': 'Arial', 'font.size': 7, 'pdf.fonttype': 42})
PAL = ['#4E79A7', '#F28E2B', '#59A14F', '#E15759', '#B07AA1', '#76B7B2', '#EDC948', '#9C755F', '#3B3B3B', '#FF9DA7', '#8CD17D', '#BAB0AC', '#86BCB6', '#D37295']
with PdfPages(f'{OUT}/letter_trees_{G}.pdf') as pdf:
    for pn, (f, names, ch, root, nsub, depth, rooted, og, lr) in enumerate(pages, 1):
        tips = []; ypos = {}
        def lay(x):
            if x not in ch: ypos[x] = len(tips); tips.append(x); return ypos[x]
            ys = [lay(k) for k in sorted(ch[x], key=lambda k: -max(depth[t] for t in [k]))]; ypos[x] = sum(ys) / len(ys); return ypos[x]
        lay(root); nt = len(tips); fig = plt.figure(figsize=(11.69, 8.27)); ax = fig.add_axes([0.05, 0.09, 0.50, 0.76])
        subf = sorted({lr[names[t]]['subfamily'] for t in tips if not names[t].startswith('OUT:')}, key=lambda s: (len(s), s)); sc = {s: PAL[i % len(PAL)] for i, s in enumerate(subf)}
        par = {k: p for p, ks in ch.items() for k in ks}; mx = max(depth.values()) or 1
        for x in ypos:
            if x == root: continue
            ax.plot([depth[par[x]], depth[x]], [ypos[x], ypos[x]], color='#333333', lw=1.1); ax.plot([depth[par[x]], depth[par[x]]], [ypos[par[x]], ypos[x]], color='#333333', lw=1.1)
            if nsub[x]: ax.text((depth[par[x]] + depth[x]) / 2, ypos[x] - 0.12, str(nsub[x]), ha='center', va='bottom', fontsize=5.5, color='#8E2C48')
        for t in tips:
            nm = names[t]
            if nm.startswith('OUT:'): ax.text(depth[t] + mx * 0.012, ypos[t], f'outgroup: {nm[4:]} ({O})', va='center', fontsize=7, style='italic', color='#555555'); continue
            ax.plot(depth[t], ypos[t], 'o', ms=5, color=sc[lr[nm]['subfamily']]); ax.text(depth[t] + mx * 0.012, ypos[t], f"{nm}   {int(lr[nm]['confident_bp']) / 1e6:.3f} Mb", va='center', fontsize=max(4.5, min(7.5, 300 / nt)))
        ax.set_ylim(nt - 0.5, -0.5); ax.set_yticks([]); ax.set_xlim(-mx * 0.02, mx * 1.45); ax.set_xlabel('X AXIS = substitutions from the root (older <- -> more changed)', fontsize=8, fontweight='bold')
        for s_ in ('top', 'right', 'left'): ax.spines[s_].set_visible(False)
        fig.text(0.04, 0.955, f'{f}: tree of its letters', fontsize=18, fontweight='bold', va='center')
        fig.text(0.04, 0.915, f"{len(lr)} letters; unit {fams[f]['rep_length_bp']} bp; " + (f'rooted with {og[1]} of {O} ({og[0]:.0f} % identical to the family representative): direction of change is read from the root outwards' if rooted else f'NO outgroup (best match in {O}: {og[1]} at {og[0]:.0f} %): rooted at an arbitrary point, direction unknown'), fontsize=8.5, va='center')
        fig.text(0.04, 0.885, 'Red numbers = substitutions on that branch. A letter far to the right has changed more since the common ancestor. Colours = subfamily.', fontsize=7.5, va='center', color='#333333')
        fig.legend(handles=[Patch(color=sc[s], label=s) for s in subf][:14], loc='upper left', bbox_to_anchor=(0.60, 0.86), frameon=False, fontsize=7, title='subfamily', title_fontsize=8, alignment='left')
        y = 0.86 - 0.024 * (min(14, len(subf)) + 2); fig.text(0.60, y, 'Changes with direction, largest branches', fontsize=9, fontweight='bold'); y -= 0.022
        big = sorted([x for x in ypos if x != root and nsub[x]], key=lambda x: -nsub[x])[:14]
        mysub = collections.defaultdict(list)
        for r_ in SUB:
            if r_[0] == f: mysub[r_[1]].append(f'{r_[2]}{r_[3]}>{r_[4]}')
        for x in big:
            lab = names[x] if x not in ch else f'node{x}'; txt = ' '.join(mysub[lab][:9]) + (' ...' if len(mysub[lab]) > 9 else '')
            fig.text(0.60, y, f"{(lab.split('.', 1)[1] if '.' in lab and not lab.startswith('OUT') else lab):<12s} {nsub[x]:>3d}  {txt}", fontsize=5.8, family='monospace'); y -= 0.017
            if y < 0.08: break
        fig.text(0.97, 0.02, f'{G} family {pn} of {len(pages)}. Neighbour joining on the share of differing positions; Fitch parsimony; code/letter_trees.py, 2026-11-17; definitions {os.path.basename(DD)}.', fontsize=5.5, color='#555555', ha='right')
        pdf.savefig(fig)
        if pn <= 12: fig.savefig(f'{OUT}/png/{f}.png', dpi=450 if pn <= 4 else 200)
        plt.close(fig)
print('written', f'{OUT}/letter_trees_{G}.pdf', len(pages), 'pages')
