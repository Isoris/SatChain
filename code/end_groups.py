"""end_groups.py (2026-11-17, exploratory): are the ends of the runs of one array independent, or copies of one another?
(author, on the end_view figure: "some positions are red across many runs: this run was probably copied; the rows are not independent")
For every run of one family in one array, the sequence just AFTER the catalogue end (one unit long) and just BEFORE the catalogue start
is compared between runs directly (global alignment, identity = 100 x (1 - edits / longer)). Runs whose after-end sequences are
>= 90 % identical are one END TYPE (single linkage), the same for the starts. For comparison: the identity between the last monomers
inside the same runs. Output: end_view/<array>_<family>_end_types.tsv, _end_types.png (rows sorted by end type).
usage: end_groups.py <G> <array_id> <family> [min tiles per run=4] [same type at >= 90]"""
import sys, os, csv, re, itertools
import numpy as np, edlib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from satutils import seq, io, plot
G, A, F = sys.argv[1:4]; MINT = int(sys.argv[4]) if len(sys.argv) > 4 else 4; SAME = float(sys.argv[5]) if len(sys.argv) > 5 else 90.0; TAB = chr(9)
R = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); OUT = f'{R}/exploratory_context_2026-11-17/end_view'
paths = dict(l.rstrip().split(TAB)[:2] for l in open(f'{R}/satchain_paths.tsv') if TAB in l and not l.startswith('#'))
fa = io.Fasta(os.path.dirname(paths['gaps.' + G]) + f'/fClaHyb_{G}_LG.fa')
sup = {(r['array_id'], r['monomer_class']): r['sequence'] for r in csv.DictReader(open(f'{R}/denovo_final_2026-11-17/{G}/support.tsv'), delimiter=TAB) if r['array_id'] == A}
segs = {}
for r in csv.DictReader(open(f'{R}/patterns_2026-11-17/P5_run_end_copies/p5_segments_{G}.tsv'), delimiter=TAB):
    if r['array_id'] == A and r['family'] == F and int(r['seg_n']) >= MINT: segs[r['segment_id']] = r
segs = sorted(segs.values(), key=lambda r: int(r['start0'])); ref = sup[(A, segs[0]['ref_class'])]; U = len(ref); tandem = ref * 6
def parts(r):
    a, b, c = int(r['start0']), int(r['end']), r['chrom']; g = lambda x, y: fa.get(c, x, y)
    d = dict(before=g(a - U, a), first=g(a, a + U), last=g(b - U, b), after=g(b, b + U))
    return dict(before=seq.rc(d['after']), first=seq.rc(d['last']), last=seq.rc(d['first']), after=seq.rc(d['before'])) if r['orientation'] == '-' else d
P = [parts(r) for r in segs]; n = len(P)
ident = lambda x, y: 100 * (1 - edlib.align(x, y, mode='NW')['editDistance'] / max(len(x), len(y)))
tomono = lambda s: 100 * (1 - edlib.align(s, tandem, mode='HW')['editDistance'] / len(s))
def types(key):
    M = np.array([[ident(P[i][key], P[j][key]) for j in range(n)] for i in range(n)]); par = list(range(n))
    def f(x):
        while par[x] != x: x = par[x]
        return x
    for i, j in itertools.combinations(range(n), 2):
        if M[i, j] >= SAME: par[f(i)] = f(j)
    gs = {}
    for i in range(n): gs.setdefault(f(i), []).append(i)
    order = sorted(gs.values(), key=lambda g: (-len(g), g)); lab = {i: k + 1 for k, g in enumerate(order) for i in g}; return M, lab, order
out = {}
for key in ('after', 'before', 'last', 'first'): out[key] = types(key)
rows = []
for i, r in enumerate(segs):
    rows.append((r['segment_id'], r['chrom'], r['start0'], r['end'], r['seg_n'], r['orientation'], f"E{out['after'][1][i]}", f"{tomono(P[i]['after']):.1f}", f"S{out['before'][1][i]}", f"{tomono(P[i]['before']):.1f}", f"{tomono(P[i]['last']):.1f}"))
io.write_table(f'{OUT}/{A}_{F}_end_types.tsv', rows, TAB.join(['run', 'chrom', 'start0', 'end', 'copies', 'strand', 'end_type', 'after_end_identity_to_monomer', 'start_type', 'before_start_identity_to_monomer', 'last_monomer_identity_to_monomer']))
for key, name in (('after', 'AFTER THE END'), ('before', 'BEFORE THE START')):
    M, lab, order = out[key]; print(name + f': {len(order)} types among {n} runs; sizes', [len(g) for g in order])
    for k, g in enumerate(order):
        w = [M[i, j] for i, j in itertools.combinations(g, 2)]; m = np.mean([tomono(P[i][key]) for i in g])
        print(f"   type {k + 1}: {len(g)} runs; identity between them {np.median(w):.1f} % (min {min(w):.1f})" if w else f"   type {k + 1}: 1 run", f"; identity to the monomer {m:.1f} %; runs (genome order) {[i + 1 for i in g]}")
ML = out['last'][0]; iu = np.triu_indices(n, 1); print(f"for comparison, last monomer inside the runs: identity between runs median {np.median(ML[iu]):.1f} % (5th-95th percentile {np.percentile(ML[iu], 5):.1f}-{np.percentile(ML[iu], 95):.1f})")
ma, mb = out['after'][0], out['before'][0]; same_e = np.array([[out['after'][1][i] == out['after'][1][j] for j in range(n)] for i in range(n)])[iu]; same_s = np.array([[out['before'][1][i] == out['before'][1][j] for j in range(n)] for i in range(n)])[iu]
print(f'pairs of runs with the same end type: {int(same_e.sum())}; of these with the same start type: {int((same_e & same_s).sum())}; pairs with the same start type overall: {int(same_s.sum())} of {len(same_e)}')
plt = plot.setup(); fig, ax = plt.subplots(1, 2, figsize=(11.69, 5.6))
for a, key, name in ((ax[0], 'before', 'BEFORE THE START'), (ax[1], 'after', 'AFTER THE END')):
    M, lab, order = out[key]; o = [i for g in order for i in g]; im = a.imshow(M[np.ix_(o, o)], cmap='viridis', vmin=40, vmax=100, interpolation='nearest'); pos = 0
    for g in order: a.plot([pos - .5, pos + len(g) - .5, pos + len(g) - .5, pos - .5, pos - .5], [pos - .5, pos - .5, pos + len(g) - .5, pos + len(g) - .5, pos - .5], color='white', lw=1.2); pos += len(g)
    a.set_xticks(range(n)); a.set_yticks(range(n)); a.set_xticklabels([i + 1 for i in o], fontsize=5.5); a.set_yticklabels([i + 1 for i in o], fontsize=5.5)
    a.set_title(f'{U} bp {name}: {len(order)} types among {n} runs', loc='left', fontsize=9, fontweight='bold'); a.set_xlabel('X AXIS = RUNS (number = genome order), sorted by type', fontsize=7.5, fontweight='bold'); a.set_ylabel('Y AXIS = THE SAME RUNS', fontsize=7.5, fontweight='bold')
    fig.colorbar(im, ax=a, shrink=0.7, label='identity between the two runs, % (white box = one type)')
fig.suptitle(f'{F} in array {A}: are the run ends copies of one another? Sequence next to each run compared between runs', fontsize=10.5, fontweight='bold', x=0.02, ha='left')
plot.provenance(fig, f'{G}; runs with >= {MINT} copies; one type = >= {SAME:.0f} % identical (single linkage); code/end_groups.py, 2026-11-17. Exploratory.'); fig.tight_layout(rect=(0, 0.03, 1, 0.94)); fig.savefig(f'{OUT}/{A}_{F}_end_types.png', dpi=plot.DPI); fig.savefig(f'{OUT}/{A}_{F}_end_types.pdf')
