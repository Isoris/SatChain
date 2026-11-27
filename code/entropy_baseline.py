"""entropy_baseline.py (2026-11-20, diagnostic): is the dinucleotide entropy scale right? Same window sizes (20, 100, 500 bp) on
  1. random genome windows on C. macrocephalus outside every v4.9 run (background)
  2. the (GT)n blocks of Mac_SAT01513 (sequence_interruptions.py blocks >= 300 bp)
  3. two established satellites (MacSat03, MacSat168; v4.9 runs)
plus, for every window, the same bases shuffled (keeps base composition = GC-matched control) and an ideal random sequence (25 % each).
Shows the small-window bias: with 19 dinucleotides in a 20-bp window, even ideal random DNA cannot score near 4 bits.
usage: entropy_baseline.py   (no arguments)"""
import sys, csv, math, random, collections
import numpy as np
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import io, plot
V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'; OUT = f'{V9}/extras/ACn_split_check'; TAB = chr(9)
WS = (20, 100, 500); N = 1500; random.seed(11); rng = np.random.default_rng(11)
fa = io.Fasta('F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Mac/fClaHyb_Mac_genome/fClaHyb_Mac_LG.fa')
cat = list(csv.DictReader(open(f'{V9}/run/cat59/59_catalogue_Mac.tsv'), delimiter=TAB))


def H2(q):
    c = collections.Counter(q[i:i + 2] for i in range(len(q) - 1)); n = sum(c.values())
    return -sum(v / n * math.log2(v / n) for v in c.values()) if n else float('nan')


runs = collections.defaultdict(list)
for r in cat: runs[r['chrom']].append((int(r['start0']), int(r['end'])))
chroms = [c for c in fa.names() if c in runs] if hasattr(fa, 'names') else sorted(runs)
clen = {c: max(e for _, e in runs[c]) for c in chroms}


def inside(c, a, b): return any(a < e and b > s for s, e in runs[c])


def sample_background(w):
    out = []
    while len(out) < N:
        c = random.choice(chroms); a = random.randint(0, clen[c] - w)
        if inside(c, a, a + w): continue
        s = fa.get(c, a, a + w).upper()
        if 'N' in s: continue
        out.append(s)
    return out


def sample_from(spans, w):
    spans = [x for x in spans if x[2] - x[1] >= w]; out = []
    if not spans: return out
    tot = sum(x[2] - x[1] - w for x in spans) or 1
    for _ in range(N):
        c, a, b = random.choices(spans, weights=[x[2] - x[1] - w + 1 for x in spans])[0]
        p = random.randint(a, b - w); out.append(fa.get(c, p, p + w).upper())
    return out


blocks = [('C_mac_LG22', int(r['start0']), int(r['end'])) for r in csv.DictReader(open(f'{OUT}/Mac_SAT01513_seqint_blocks.tsv'), delimiter=TAB) if int(r['length_bp']) >= 300]
sat = lambda f: [(r['chrom'], int(r['start0']), int(r['end'])) for r in cat if r['family'] == f]
SETS = {'NEG- random genome (outside all runs)': None, '(GT)n blocks, Mac_SAT01513': blocks, '21-bp tandem, LG22 491-493 kb (no run)': [('C_mac_LG22', 490990, 493040)], '26-bp tandem, LG22 497-500 kb (no run)': [('C_mac_LG22', 497210, 500320)], 'MacSat03 runs': sat('MacSat03'), 'MacSat168 runs': sat('MacSat168')}
def mutate(s, r):
    return ''.join(rng.choice(list('ACGT')) if rng.random() < r else c for c in s)
U26 = ''.join(rng.choice(list('ACGT'), 26))
def tandem26(w):
    o = int(rng.integers(26)); return mutate((U26 * (w // 26 + 2))[o:o + w], 0.05)
POS = {'POS- perfect (GT)n': lambda w: ('GT' * w)[:w], 'POS- (GT)n, 10 % bases mutated': lambda w: mutate(('GT' * w)[:w], 0.10), 'POS- tandem copies of a random 26-bp unit, 5 % mutated': tandem26}
shuf = lambda s: ''.join(random.sample(s, len(s)))
ideal = lambda w: ''.join(rng.choice(list('ACGT'), w))
res = {}; rows = []
for w in WS:
    res[w] = {'NEG- ideal random DNA (25 % each base)': [H2(ideal(w)) for _ in range(N)]}
    for k, f in POS.items(): res[w][k] = [H2(f(w)) for _ in range(N)]
    for k, sp in SETS.items():
        ss = sample_background(w) if sp is None else sample_from(sp, w)
        if not ss: continue
        res[w][k] = [H2(s) for s in ss]; res[w][k + ', bases shuffled'] = [H2(shuf(s)) for s in ss]
    for k, v in res[w].items():
        q = np.percentile(v, [10, 50, 90]); rows.append((w, k, len(v), *[round(x, 2) for x in q])); print(f'{w:4d} bp  {k:45s} n={len(v)}  10/50/90 % = {q[0]:.2f} / {q[1]:.2f} / {q[2]:.2f}')
io.write_table(f'{OUT}/entropy_baseline.tsv', rows, TAB.join(['window_bp', 'set', 'n', 'p10', 'median', 'p90']))
plt = plot.setup(); fig, AX = plt.subplots(1, 3, figsize=(11.69, 6.6), sharey=True)
order = ['NEG- ideal random DNA (25 % each base)', 'NEG- random genome (outside all runs)', 'POS- perfect (GT)n', 'POS- (GT)n, 10 % bases mutated', 'POS- tandem copies of a random 26-bp unit, 5 % mutated', '(GT)n blocks, Mac_SAT01513', '21-bp tandem, LG22 491-493 kb (no run)', '26-bp tandem, LG22 497-500 kb (no run)', 'MacSat03 runs', 'MacSat168 runs']
COL = {'NEG- ideal random DNA (25 % each base)': '#999999', 'NEG- random genome (outside all runs)': '#1F4E79', 'POS- perfect (GT)n': '#000000', 'POS- (GT)n, 10 % bases mutated': '#555555', 'POS- tandem copies of a random 26-bp unit, 5 % mutated': '#B8860B', '21-bp tandem, LG22 491-493 kb (no run)': '#E377C2', '26-bp tandem, LG22 497-500 kb (no run)': '#17BECF', '(GT)n blocks, Mac_SAT01513': '#C2410C', 'MacSat03 runs': '#2E8B57', 'MacSat168 runs': '#7B2D8B'}
for ax, w in zip(AX, WS):
    for i, k in enumerate(order):
        if k not in res[w]: continue
        v = ax.violinplot([res[w][k]], positions=[i], widths=0.8, showmedians=True, vert=False)
        for b in v['bodies']: b.set_facecolor(COL[k]); b.set_alpha(0.75)
        for p in ('cmedians', 'cmins', 'cmaxes', 'cbars'): v[p].set_color('black'); v[p].set_linewidth(0.6)
        if k + ', bases shuffled' in res[w]: ax.scatter(np.median(res[w][k + ', bases shuffled']), i - 0.3, marker='D', s=20, color='white', edgecolor='black', zorder=3)
        ax.text(4.08, i, f'{np.median(res[w][k]):.2f}', va='center', fontsize=7)
    ax.axvline(4, color='#555', lw=0.6, ls=':'); ax.set_xlim(0.8, 4.45); ax.set_xlabel('dinucleotide entropy (bits; 4 = all 16 equally frequent)', fontsize=7.5)
    ax.set_title(f'{w}-bp windows ({w - 1} dinucleotides counted)', fontsize=9, fontweight='bold', loc='left')
AX[0].set_yticks(range(len(order))); AX[0].set_yticklabels(order, fontsize=7.5); AX[0].invert_yaxis()
for t, k in zip(AX[0].get_yticklabels(), order):
    if k.startswith(('NEG-', 'POS-')): t.set_fontweight('bold')
fig.legend(handles=[plt.matplotlib.lines.Line2D([], [], marker='D', ls='', mfc='white', mec='black', label='median after shuffling the bases of each window (same composition, GC-matched control)'), plt.matplotlib.lines.Line2D([], [], color='black', lw=0.8, label='violin line = median; number at right = median')], loc='lower left', bbox_to_anchor=(0.02, 0.025), ncol=2, fontsize=7.5, frameon=False)
fig.suptitle('Dinucleotide entropy in 20-, 100- and 500-bp windows, with NEG- (negative) and POS- (positive) controls', fontsize=10.5, fontweight='bold', x=0.02, ha='left')
plot.provenance(fig, f'C. macrocephalus genome fClaHyb_Mac_LG.fa; {N} windows per set; runs = v4.9 run/cat59; (GT)n blocks = sequence_interruptions.py; code/entropy_baseline.py, 2026-11-20. Diagnostic.')
fig.tight_layout(rect=(0, 0.08, 1, 0.95)); fig.savefig(f'{OUT}/entropy_baseline_v2.png', dpi=plot.DPI); print('written', f'{OUT}/entropy_baseline_v2.png')
