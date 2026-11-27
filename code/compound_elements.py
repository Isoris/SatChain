"""compound_elements.py (2026-11-20, prototype of the author's idea): a COMPOUND = a simple-sequence repeat ((GT)n here) broken again and
again by the same short sequence, the ELEMENT. Compounds of one (GT)n are classified by their elements; each element gets a mutation
profile: how many copies, and how far the copies are from the element consensus (many copies + little divergence = recent or
homogenised spread; many copies + high divergence = old).
Note on the word: in the microsatellite literature (Weber 1990) 'compound' = two different microsatellite motifs side by side and a
repeat broken by other sequence = 'interrupted'; here 'compound' is used as defined above (define it once in Methods).

Input: <array>_seqint_interruptions.tsv and _blocks.tsv (sequence_interruptions.py: short interruptions 5-40 bp read from the sequence,
GT orientation). Steps:
 1. ELEMENTS: greedy centroid clustering, then clusters with consensuses >= MATCH % alike merged (replaces the single-linkage motifs of sequence_interruptions.py, which chained different
    AT-rich pieces into one 300-copy motif): sequences sorted by how often they occur exactly, then by length; a sequence joins the first
    centroid with global identity >= MATCH % over the longer of the two (so lengths must agree); otherwise it starts a new centroid.
    Element = cluster of >= MINCOPY copies; consensus = column majority of the copies aligned to the centroid (edlib).
 2. MUTATION PROFILE per element: divergence of each copy from the consensus (edit distance / consensus length, %), median and
    10-90 % range, share of copies identical to the consensus, copies per kb of the compounds that carry it, compounds carrying it.
 3. COMPOUND TYPES: each block (sequence_interruptions.py) with >= 2 copies of an element is a compound; its type = its elements with
    >= 2 copies, dominant first.
 Controls (author rule: NEG- and POS- in exploratory figures):
   NEG- random genome pieces with the same lengths as the interruptions, from outside the blocks, through the same clustering;
   POS- young element: 60 copies of a random 25-bp element with 2 % substitutions; POS- old element: 60 copies with 15 %;
   POS- mixed: two different random 25-bp elements, 40 copies each, 5 % (must come out as two elements).
Outputs extras/ACn_split_check/<array>_elements.tsv, _element_copies.tsv, _compound_types.tsv, _elements.png
usage: compound_elements.py [array=Mac_SAT01513]   (run sequence_interruptions.py on the array first)"""
import sys, csv, random, collections
import numpy as np, edlib
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import io, plot
A = sys.argv[1] if len(sys.argv) > 1 else 'Mac_SAT01513'; G = A.split('_')[0]; TAB = chr(9)
V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'; OUT = f'{V9}/extras/ACn_split_check'
MATCH, MINCOPY = 80.0, 3
rng = random.Random(5)


def gid(a, b):
    """global identity over the longer sequence, %"""
    if not a or not b: return 0.0
    if min(len(a), len(b)) / max(len(a), len(b)) < MATCH / 100: return 0.0
    return 100 * (1 - edlib.align(a, b, mode='NW')['editDistance'] / max(len(a), len(b)))


def cluster(seqs):
    """greedy centroid clustering; returns list of (centroid, [indices])"""
    cnt = collections.Counter(seqs); order = sorted(range(len(seqs)), key=lambda i: (-cnt[seqs[i]], -len(seqs[i]), seqs[i]))
    cents = []
    for i in order:
        q = seqs[i]
        for c in cents:
            if gid(q, c[0]) >= MATCH: c[1].append(i); break
        else: cents.append((q, [i]))
    return sorted(cents, key=lambda c: -len(c[1]))


def consensus(cent, members):
    """column majority of the members aligned to the centroid (insertions ignored, deletions count as gap votes)"""
    votes = [collections.Counter() for _ in cent]
    for q in members:
        cg = edlib.align(q, cent, mode='NW', task='path')['cigar']; i = j = 0
        import re
        for n, op in re.findall(r'(\d+)([=XID])', cg):
            n = int(n)
            if op in '=X':
                for _ in range(n): votes[j][q[i]] += 1; i += 1; j += 1
            elif op == 'I': i += n
            else:
                for _ in range(n): votes[j]['-'] += 1; j += 1
    return ''.join(v.most_common(1)[0][0] for v in votes).replace('-', '')


def merged(seqs):
    """centroid clusters, then clusters whose consensuses are >= MATCH % alike are merged (copies of an old element are ~2x the
    consensus divergence apart, so they split at the centroid step; POS- old element tests this), repeated until stable"""
    cl = [[c, idx] for c, idx in cluster(seqs)]
    while True:
        cons = [consensus(c, [seqs[i] for i in idx]) for c, idx in cl]; done = True
        for i in range(len(cl)):
            for j in range(i + 1, len(cl)):
                if cl[i][1] and cl[j][1] and gid(cons[i], cons[j]) >= MATCH:
                    cl[i][1] += cl[j][1]; cl[j][1] = []; done = False
        cl = sorted([x for x in cl if x[1]], key=lambda x: -len(x[1]))
        if done: return [(c, idx) for c, idx in cl]


def profile(seqs, label):
    """elements + per-copy divergence for one set of sequences"""
    out = []
    for cent, idx in merged(seqs):
        if len(idx) < MINCOPY: continue
        mem = [seqs[i] for i in idx]; cons = consensus(cent, mem)
        div = [100 * edlib.align(q, cons, mode='NW')['editDistance'] / len(cons) for q in mem]
        out.append(dict(set=label, consensus=cons, idx=idx, div=div))
    return out


def mutate(s, r): return ''.join(rng.choice('ACGT'.replace(c, '')) if rng.random() < r else c for c in s)


rnd = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))
ints = [r for r in csv.DictReader(open(f'{OUT}/{A}_seqint_interruptions.tsv'), delimiter=TAB) if r['kind'] == 'short interruption']
blocks = {int(r['block']): r for r in csv.DictReader(open(f'{OUT}/{A}_seqint_blocks.tsv'), delimiter=TAB)}
seqs = [r['sequence_GT_orientation'] for r in ints]
real = profile(seqs, A)
# NEG-: random genome pieces, same lengths, outside blocks
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
fa = io.Fasta(f'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa')
CH = next(iter(csv.DictReader(open(f'{V9}/run/cat59/59_catalogue_{G}.tsv'), delimiter=TAB)))['chrom']
CH = [r for r in csv.DictReader(open(f'{V9}/run/cat59/59_catalogue_{G}.tsv'), delimiter=TAB) if r['array_id'] == A][0]['chrom']
spans = sorted((int(b['start0']), int(b['end'])) for b in blocks.values())
lo, hi = spans[0][0] - 5000, spans[-1][1] + 5000
def outside(p, n): return not any(p < e and p + n > s for s, e in spans)
neg = []
while len(neg) < len(seqs):
    n = len(seqs[len(neg)]); p = rng.randint(lo, hi - n)
    if outside(p, n): neg.append(fa.get(CH, p, p + n).upper())
negp = profile(neg, 'NEG- random genome pieces')
E1, E2, E3 = rnd(25), rnd(25), rnd(25)
posy = profile([mutate(E1, 0.02) for _ in range(60)], 'POS- young element (2 %)')
poso = profile([mutate(E1, 0.15) for _ in range(60)], 'POS- old element (15 %)')
posm = profile([mutate(E2, 0.05) for _ in range(40)] + [mutate(E3, 0.05) for _ in range(40)], 'POS- two elements (5 %)')
# tables
erows, crows = [], []
for k, e in enumerate(real, 1):
    name = f'E{k}'; e['name'] = name; bl = collections.Counter(int(ints[i]['block']) for i in e['idx'])
    comp = [b for b, c in bl.items() if c >= 2]; kb = sum(int(blocks[b]['length_bp']) for b in comp) / 1e3
    d = np.array(e['div'])
    erows.append((name, len(d), len(e['consensus']), e['consensus'], round(float(np.median(d)), 1), round(float(np.percentile(d, 10)), 1), round(float(np.percentile(d, 90)), 1),
                  round(float((d == 0).mean()), 2), len(comp), round(sum(bl[b] for b in comp) / kb, 2) if kb else '', sum(1 for i in e['idx'] if ints[i]['flank_strand'] == '+'), sum(1 for i in e['idx'] if ints[i]['flank_strand'] == '-')))
    for i, dv in zip(e['idx'], e['div']): crows.append((name, ints[i]['block'], ints[i]['start0'], ints[i]['end'], ints[i]['flank_strand'], round(dv, 1), ints[i]['sequence_GT_orientation']))
io.write_table(f'{OUT}/{A}_elements.tsv', erows, TAB.join(['element', 'copies', 'consensus_bp', 'consensus_GT_orientation', 'median_divergence_pct', 'p10_divergence_pct', 'p90_divergence_pct', 'share_identical', 'compounds', 'copies_per_kb_of_compound', 'on_GT_strand', 'on_AC_strand']))
io.write_table(f'{OUT}/{A}_element_copies.tsv', crows, TAB.join(['element', 'block', 'start0', 'end', 'flank_strand', 'divergence_pct', 'sequence_GT_orientation']))
el_of = {}
for e in real:
    for i in e['idx']: el_of[i] = e['name']
per_block = collections.defaultdict(collections.Counter)
for i, r in enumerate(ints):
    if i in el_of: per_block[int(r['block'])][el_of[i]] += 1
trows = []
for b, c in sorted(per_block.items()):
    els = [f'{k}x{v}' for k, v in c.most_common() if v >= 2]
    if els: trows.append((b, blocks[b]['start0'], blocks[b]['end'], blocks[b]['length_bp'], '+'.join(k.split('x')[0] for k in els), ' '.join(els)))
io.write_table(f'{OUT}/{A}_compound_types.tsv', trows, TAB.join(['block', 'start0', 'end', 'length_bp', 'compound_type', 'element_copies']))
types = collections.Counter(t[4] for t in trows)
print(f'{A}: {len(seqs)} short interruptions -> {len(real)} elements (>= {MINCOPY} copies); {len(trows)} compounds; types: {dict(types.most_common(8))}')
for r in erows[:12]: print('  ', r)
for P in (negp, posy, poso, posm): print(f'  {P[0]["set"] if P else "control"}: {len(P)} elements', [(len(e["div"]), round(float(np.median(e["div"])), 1)) for e in P[:4]])
# figure: A mutation profile (copies vs median divergence), B per-copy divergence of the top elements and the controls
plt = plot.setup(); fig, (ax, bx) = plt.subplots(1, 2, figsize=(11.69, 5.6), gridspec_kw=dict(width_ratios=[1, 1.25]))
groups = [(real, '#C2410C', f'{A} elements'), (negp, '#1F4E79', 'NEG- random genome pieces (same lengths)'), (posy, '#2E8B57', 'POS- young element (2 % mutated)'), (poso, '#7B2D8B', 'POS- old element (15 % mutated)'), (posm, '#B8860B', 'POS- two different elements (5 %)')]
for P, c, lab in groups:
    if not P: continue
    ax.scatter([len(e['div']) for e in P], [np.median(e['div']) for e in P], s=28, color=c, edgecolor='black', lw=0.4, label=f'{lab} ({len(P)} found)', alpha=0.85)
for e in real[:6]: ax.annotate(e['name'], (len(e['div']), np.median(e['div'])), fontsize=7, xytext=(4, 2), textcoords='offset points')
ax.set_xscale('log'); ax.set_xlabel('X AXIS = COPIES OF THE ELEMENT (log)', fontsize=8, fontweight='bold'); ax.set_ylabel('median divergence of the copies from the element consensus (%)', fontsize=8)
ax.legend(fontsize=6.8, frameon=False, loc='upper right'); ax.set_title('A  Mutation profile: one point per element', loc='left', fontsize=9, fontweight='bold')
rows = [(f"{e['name']}: {e['consensus']} ({len(e['div'])} copies)", e['div'], '#C2410C') for e in real[:6]]
rows += [(f"{P[0]['set']}" if P else '', P[0]['div'], c) for P, c, _ in groups[1:] if P]
for y, (lab, d, c) in enumerate(rows):
    v = bx.violinplot([d], positions=[y], orientation='horizontal', widths=0.8, showmedians=True)
    for b_ in v['bodies']: b_.set_facecolor(c); b_.set_alpha(0.75)
    for p in ('cmedians', 'cmins', 'cmaxes', 'cbars'): v[p].set_color('black'); v[p].set_linewidth(0.6)
bx.set_yticks(range(len(rows))); bx.set_yticklabels([r[0] for r in rows], fontsize=6.8); bx.invert_yaxis()
for t, r in zip(bx.get_yticklabels(), rows):
    if r[0].startswith(('NEG-', 'POS-')): t.set_fontweight('bold')
bx.set_xlabel('X AXIS = DIVERGENCE OF EACH COPY FROM THE ELEMENT CONSENSUS (%)', fontsize=8, fontweight='bold')
bx.set_title('B  Divergence of the copies, largest elements and controls', loc='left', fontsize=9, fontweight='bold')
fig.suptitle(f'Compound elements of {A}: the short sequences that recur inside the (GT)n, and how mutated their copies are', fontsize=10.5, fontweight='bold', x=0.02, ha='left')
plot.provenance(fig, f'short interruptions 5-40 bp read from the sequence (sequence_interruptions.py); elements = greedy centroid clusters, >= {MATCH:.0f} % identity over the longer sequence, >= {MINCOPY} copies; code/compound_elements.py, 2026-11-20. Prototype.')
fig.tight_layout(rect=(0, 0.03, 1, 0.95)); fig.savefig(f'{OUT}/{A}_elements.png', dpi=plot.DPI); print('written', f'{OUT}/{A}_elements.png')

# figure 2: one profile per compound: where each element sits along the compound, shade = divergence of that copy
crows_by_block = collections.defaultdict(list)
for name, b, s0, e0, fs, dv, q in crows: crows_by_block[int(b)].append((int(s0), int(e0), name, dv))
comps = sorted(trows, key=lambda t: -int(t[3]))
top = [e['name'] for e in real[:8]]; pal = ['#C2410C', '#1F4E79', '#2E8B57', '#7B2D8B', '#B8860B', '#E377C2', '#17BECF', '#8C564B']
EC = {n: pal[k] for k, n in enumerate(top)}
fig2, AX2 = plt.subplots(len(comps), 1, figsize=(11.69, 0.62 * len(comps) + 1.6), squeeze=False); AX2 = AX2[:, 0]
cons_of = {e['name']: e['consensus'] for e in real}
for ax2, t in zip(AX2, comps):
    b, s0, e0, Lb = int(t[0]), int(t[1]), int(t[2]), int(t[3])
    ax2.add_patch(plt.Rectangle((0, 0.35), Lb, 0.3, color='#DDDDDD', lw=0))
    for a0, a1, name, dv in crows_by_block[b]:
        c = EC.get(name, '#888888'); al = max(0.25, 1 - dv / 25)
        ax2.add_patch(plt.Rectangle((a0 - s0, 0.1), max(a1 - a0, 3), 0.8, color=c, alpha=al, lw=0))
    ax2.set_xlim(0, max(int(x[3]) for x in comps)); ax2.set_ylim(0, 1); ax2.set_yticks([])
    for sp in ('left', 'right', 'top'): ax2.spines[sp].set_visible(False)
    ax2.tick_params(axis='x', labelsize=6.5)
    ax2.text(-0.005, 0.5, f"LG22 {s0 / 1e3:.1f}-{e0 / 1e3:.1f} kb ({Lb} bp)  type {t[4]}", transform=ax2.transAxes, ha='right', va='center', fontsize=7)
AX2[-1].set_xlabel('X AXIS = POSITION INSIDE THE COMPOUND (bp from its start)', fontsize=8, fontweight='bold')
hs = [plt.matplotlib.patches.Patch(color=EC[n], label=f'{n} {cons_of[n]}') for n in top] + [plt.matplotlib.patches.Patch(color='#888888', label='other element'), plt.matplotlib.patches.Patch(color='#DDDDDD', label='(GT)n / (AC)n tracts and unclustered interruptions')]
fig2.legend(handles=hs, loc='lower center', ncol=3, fontsize=6.8, frameon=False)
fig2.suptitle(f'Profiles of the compounds of {A}: where each element sits (pale = copy diverged from its element consensus, dark = identical)', fontsize=10, fontweight='bold', x=0.02, ha='left')
plot.provenance(fig2, 'compounds = blocks with >= 2 copies of one element; elements and divergence as in _elements.png; code/compound_elements.py, 2026-11-20. Prototype.')
fig2.subplots_adjust(left=0.27, right=0.98, top=1 - 0.6 / (0.62 * len(comps) + 1.6), bottom=1.2 / (0.62 * len(comps) + 1.6), hspace=0.9)
fig2.savefig(f'{OUT}/{A}_compound_profiles.png', dpi=plot.DPI); print('written', f'{OUT}/{A}_compound_profiles.png')
