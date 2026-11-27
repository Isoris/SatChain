"""entropy_recurrence_prototype.py (2026-11-20, prototype of the author's idea): combine sequence complexity (dinucleotide entropy) with a
prior on RECURRING non-microsatellite interruptions, to tell apart
  satellite DNA            complex sequence (high entropy) repeated in tandem
  compound repeat          simple-sequence stretches separated by the SAME interruption again and again (a seeded, structured array)
  microsatellite cluster   simple-sequence stretches separated by unrelated sequence (no recurrence)
Per block (here: the low-entropy blocks and the scattered stretches of one array):
  interruptions = the sequence between consecutive simple-sequence stretches (v4.9 MacSatMicro / LowC runs) closer than MAXGAP;
  recurrence    = share of interruptions that match another interruption of the block at >= MATCH % (shorter inside longer);
  prior / null  = the same share for random genome pieces of the same lengths (sampled from the flanks), Beta(1,1) prior updated with the
                  observed matches; P(recurrence above the null) from the Beta posterior;
  entropy       = median dinucleotide entropy of 20-bp windows of the block.
Adaptive rule (proposal): satellite if entropy >= H_SAT; else compound repeat if P(recurrence > null) >= 0.95; else microsatellite.
usage: entropy_recurrence_prototype.py [array=Mac_SAT01513]"""
import sys, csv, math, random, collections
import numpy as np, edlib
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import io, plot
A = sys.argv[1] if len(sys.argv) > 1 else 'Mac_SAT01513'; G = A.split('_')[0]; TAB = chr(9)
V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'; MAXGAP = 300; MATCH = 80.0; H_SAT = 2.8; NNULL = 400
R = sorted([r for r in csv.DictReader(open(f'{V9}/run/cat59/59_catalogue_{G}.tsv'), delimiter=TAB) if r['array_id'] == A], key=lambda r: int(r['start0']))
CH = R[0]['chrom']; fa = io.Fasta(f'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa')
simple = [r for r in R if 'Micro' in r['family'] or 'LowC' in r['family']]
def H2(q):
    c = collections.Counter(q[i:i + 2] for i in range(len(q) - 1)); n = sum(c.values()); return -sum(v / n * math.log2(v / n) for v in c.values()) if n else 0.0
def med_entropy(a, b):
    s = fa.get(CH, a, b); v = [H2(s[i:i + 20]) for i in range(0, max(1, len(s) - 20), 10)]; return float(np.median(v))
def recur(seqs):
    hit = 0
    for i, x in enumerate(seqs):
        for j, y in enumerate(seqs):
            if i == j or not x or not y: continue
            s, l = (x, y) if len(x) <= len(y) else (y, x)
            if 100 * (1 - edlib.align(s, l, mode='HW')['editDistance'] / len(s)) >= MATCH: hit += 1; break
    return hit
# blocks = groups of simple-sequence runs closer than MAXGAP
blocks, cur = [], [simple[0]]
for r in simple[1:]:
    if int(r['start0']) - int(cur[-1]['end']) <= MAXGAP: cur.append(r)
    else: blocks.append(cur); cur = [r]
blocks.append(cur)
random.seed(7); lo = int(R[0]['start0']) - 50000; hi = int(R[-1]['end']) + 50000
rows = []
for bl in blocks:
    a, b = int(bl[0]['start0']), int(bl[-1]['end'])
    gaps = [fa.get(CH, int(x['end']), int(y['start0'])) for x, y in zip(bl, bl[1:]) if 10 <= int(y['start0']) - int(x['end'])]
    gaps = [g[:300] for g in gaps]
    k = recur(gaps) if len(gaps) >= 3 else 0; n = len(gaps)
    nullk = nulln = 0
    if n >= 3:                                            # null: random genome pieces with the same lengths, same test
        for _ in range(max(1, NNULL // n)):
            ctrl = []
            for g in gaps:
                p = random.randint(lo, hi - len(g)); ctrl.append(fa.get(CH, p, p + len(g)))
            nullk += recur(ctrl); nulln += n
    p0 = (nullk + 1) / (nulln + 2) if nulln else float('nan')
    # posterior of the block's recurrence rate (Beta(1 + k, 1 + n - k)); probability it exceeds the null rate
    if n >= 3:
        post = np.random.default_rng(1).beta(1 + k, 1 + n - k, 20000); pgt = float((post > p0).mean())
    else: pgt = float('nan')
    H = med_entropy(a, b)
    cov = sum(int(x['end']) - int(x['start0']) for x in bl) / max(1, b - a)            # share of the block covered by simple-sequence runs
    # 2026-11-20 v2: blocks are built only from simple-sequence runs, so they are never satellite DNA; the question is how the
    # simple stretches are organised. Recurrence needs >= 2 recurring interruptions AND P(above the null) >= 0.95 (a small block
    # cannot pass on the prior alone).
    cls = ('compound repeat (recurring interruptions)' if n >= 3 and k >= 2 and pgt >= 0.95 else
           'microsatellite block (interruptions do not recur)' if n >= 3 else 'single simple-sequence run')
    rows.append(dict(start=a, end=b, kb=round((b - a) / 1e3, 1), runs=len(bl), interruptions=n, recurring=k, share=round(k / n, 2) if n else float('nan'), null_share=round(p0, 3), P_above_null=round(pgt, 3), entropy=round(H, 2), simple_cover=round(cov, 2), call=cls))
io.write_table(f'{V9}/extras/ACn_split_check/{A}_entropy_recurrence.tsv', [tuple(r.values()) for r in rows], TAB.join(rows[0]))
for r in rows: print(f"{r['start']:>9,}-{r['end']:<9,} {r['kb']:6.1f} kb runs {r['runs']:3d} interr {r['interruptions']:3d} recurring {r['recurring']:3d} ({r['share']}) null {r['null_share']} P>null {r['P_above_null']} entropy {r['entropy']} cover {r['simple_cover']} -> {r['call']}")
plt = plot.setup(); fig, ax = plt.subplots(figsize=(8.3, 5.8)); C = {'compound repeat (recurring interruptions)': '#C2410C', 'microsatellite block (interruptions do not recur)': '#7A8B99', 'single simple-sequence run': '#BBBBBB'}
for r in rows:
    y = r['share'] if r['interruptions'] >= 3 else -0.05
    ax.scatter(r['entropy'], y, s=20 + 8 * r['kb'], color=C[r['call']], alpha=0.8, edgecolor='black', lw=0.4)
    ax.annotate(f"{r['start'] / 1e3:.0f} kb", (r['entropy'], y), fontsize=6.5, xytext=(4, 3), textcoords='offset points')
ax.axhline(np.nanmean([r['null_share'] for r in rows]), color='#555', ls=':', lw=0.8)
ax.set_xlabel('X AXIS = SEQUENCE COMPLEXITY: median dinucleotide entropy of the block (bits, max 4)', fontsize=8, fontweight='bold')
ax.set_ylabel('Y AXIS = share of interruptions that recur in the block\n(below 0 = fewer than 3 interruptions)', fontsize=8)
ax.legend(handles=[plt.matplotlib.patches.Patch(color=v, label=k) for k, v in C.items()] + [plt.matplotlib.lines.Line2D([], [], color='#555', ls=':', label='null: random genome pieces')], fontsize=7, frameon=False, loc='upper left')
ax.set_title(f'Entropy x recurring interruptions, blocks of array {A} ({CH}); point size = block length', loc='left', fontsize=9, fontweight='bold')
plot.provenance(fig, 'v4.9 runs (simple-sequence families) define the stretches; interruptions = sequence between them; null = random genome pieces of the same lengths; code/entropy_recurrence_prototype.py, 2026-11-20. Prototype.')
fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(f'{V9}/extras/ACn_split_check/{A}_entropy_recurrence.png', dpi=plot.DPI)
