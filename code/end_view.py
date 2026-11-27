"""end_view.py (2026-11-17, exploratory): what the sequence looks like at the two ends of every run of one family in one array.
Each row is one run. The genome is read from 1.5 units inside the run to 1.5 units beyond its end and compared, base by base, with the
monomer repeated head to tail (what the sequence would be if the satellite simply went on). Grey = same base as the monomer,
red = different base or a gap. X = distance from the place where the catalogue says the run ends (0). Top panel: share of the runs that
match the monomer at that distance (mean over 25 bp), with the level reached by shuffled sequence.
usage: end_view.py <G> <array_id> <family> [min tiles per run=4]"""
import sys, os, csv, re, random
import numpy as np, edlib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from satutils import seq, io, plot
G, A, F = sys.argv[1:4]; MINT = int(sys.argv[4]) if len(sys.argv) > 4 else 4; TAB = chr(9)
R = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); OUT = f'{R}/exploratory_context_2026-11-17/end_view'; os.makedirs(OUT, exist_ok=True)
paths = dict(l.rstrip().split(TAB)[:2] for l in open(f'{R}/satchain_paths.tsv') if TAB in l and not l.startswith('#'))
fa = io.Fasta(os.path.dirname(paths['gaps.' + G]) + f'/fClaHyb_{G}_LG.fa')
sup = {(r['array_id'], r['monomer_class']): r['sequence'] for r in csv.DictReader(open(f'{R}/denovo_final_2026-11-17/{G}/support.tsv'), delimiter=TAB) if r['array_id'] == A}
segs = {}
for r in csv.DictReader(open(f'{R}/patterns_2026-11-17/P5_run_end_copies/p5_segments_{G}.tsv'), delimiter=TAB):
    if r['array_id'] == A and r['family'] == F and int(r['seg_n']) >= MINT: segs[r['segment_id']] = r
segs = sorted(segs.values(), key=lambda r: int(r['start0'])); ref = sup[(A, segs[0]['ref_class'])]; U = len(ref); W = int(1.5 * U); tandem = ref * 8
def matches(s):
    """per base of s: 1 = same base as the repeated monomer, 0 = different or gap"""
    a = edlib.align(s, tandem, mode='HW', task='path'); out = []
    for n, op in re.findall('([0-9]+)([=XID])', a['cigar']):
        n = int(n)
        if op == '=': out += [1] * n
        elif op in 'XI': out += [0] * n
    return np.array(out[:len(s)] + [0] * (len(s) - len(out)), float)
L, Rr, who = [], [], []
for r in segs:
    a, b, minus = int(r['start0']), int(r['end']), r['orientation'] == '-'
    first = fa.get(r['chrom'], a - W, a + W); last = fa.get(r['chrom'], b - W, b + W)
    if minus: first, last = seq.rc(last), seq.rc(first)          # read in the direction of the monomer
    if len(first) != 2 * W or len(last) != 2 * W: continue
    L.append(matches(first)); Rr.append(matches(last)); who.append(f"{int(r['start0']):,} ({r['seg_n']} copies)")
L, Rr = np.array(L), np.array(Rr); random.seed(1); x = np.arange(-W, W)
null = float(np.mean([matches(''.join(random.sample(s, len(s)))).mean() for s in [fa.get(segs[0]['chrom'], int(r['end']), int(r['end']) + 2 * W) for r in segs[:8]]]))
sm = lambda v: np.convolve(v, np.ones(25) / 25, mode='same')
plt = plot.setup(); fig, ax = plt.subplots(2, 2, figsize=(11.69, 7.4), gridspec_kw=dict(height_ratios=[1, 3]), sharex='col')
for j, (M, name, inside) in enumerate(((L, 'START OF THE RUN (run is on the right of 0)', 'right'), (Rr, 'END OF THE RUN (run is on the left of 0)', 'left'))):
    ax[0, j].plot(x, sm(M.mean(0)), color='#1F4E79', lw=1.2, label='share of runs with the same base as the monomer'); ax[0, j].axhline(null, color='#C2410C', lw=0.9, ls='--', label=f'shuffled sequence ({null:.2f})')
    ax[0, j].axvline(0, color='black', lw=0.8); ax[0, j].set_ylim(0.3, 1.02); ax[0, j].set_title(name, loc='left', fontsize=9, fontweight='bold'); ax[0, j].set_ylabel('share of runs matching')
    ax[1, j].imshow(M, aspect='auto', cmap=plt.matplotlib.colors.ListedColormap(['#B91C1C', '#D9DEE4']), extent=(-W, W, len(M), 0), interpolation='nearest'); ax[1, j].axvline(0, color='black', lw=0.8)
    for k in range(-1, 2): ax[1, j].axvline(k * U, color='black', lw=0.3, ls=':')
    ax[1, j].set_xlabel(f'X AXIS = BASES FROM THE CATALOGUE END OF THE RUN (0); dotted lines = one monomer ({U} bp)', fontsize=7.5, fontweight='bold'); ax[1, j].set_ylabel('Y AXIS = RUNS, IN GENOME ORDER (one row = one run)', fontsize=7.5, fontweight='bold')
ax[0, 0].legend(frameon=False, fontsize=6.5, loc='lower right')
fig.suptitle(f'{F} in array {A} ({segs[0]["chrom"]}): the two ends of {len(L)} runs. Grey = same base as the monomer, red = different', fontsize=10.5, fontweight='bold', x=0.02, ha='left')
plot.provenance(fig, f'{G}; runs = segments of the run-end tables (>= {MINT} copies); reference class {segs[0]["ref_class"]}; code/end_view.py, 2026-11-17. Exploratory.'); fig.tight_layout(rect=(0, 0.02, 1, 0.95))
fig.savefig(f'{OUT}/{A}_{F}_ends_v2.png', dpi=plot.DPI); fig.savefig(f'{OUT}/{A}_{F}_ends_v2.pdf')
io.write_table(f'{OUT}/{A}_{F}_ends.tsv', [(i,) + tuple(f'{v:.3f}' for v in (L.mean(0)[k], Rr.mean(0)[k])) for k, i in enumerate(x)], 'bases_from_run_end' + TAB + 'share_matching_at_start' + TAB + 'share_matching_at_end')
for nm, M in (('start', L), ('end', Rr)):
    s = sm(M.mean(0)); print(nm, 'share matching, by 100 bp from -600 to +600:', ' '.join(f'{s[W + d]:.2f}' for d in range(-600, 601, 100)))
print('runs', len(L), 'unit', U, 'null', round(null, 2), 'written', OUT)
