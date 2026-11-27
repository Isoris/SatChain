"""region_entropy_overview.py (2026-11-20, diagnostic): zoomed-out view of one array: runs of v4.8 and v4.9, dinucleotide entropy and
(GT/AC) share in sliding windows, and the density of the recurring 25-bp motif, along the whole array plus flanks.
usage: region_entropy_overview.py [array=Mac_SAT01513] [flank bp=5000] [window bp=100]"""
import sys, csv, re, math, collections
import numpy as np
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import io, plot
A = sys.argv[1] if len(sys.argv) > 1 else 'Mac_SAT01513'; FL = int(sys.argv[2]) if len(sys.argv) > 2 else 5000; W = int(sys.argv[3]) if len(sys.argv) > 3 else 100
G = A.split('_')[0]; TAB = chr(9)
V8 = 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15'; V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'
rows = lambda root: [r for r in csv.DictReader(open(f'{root}/run/cat59/59_catalogue_{G}.tsv'), delimiter=TAB) if r['array_id'] == A]
r8, r9 = rows(V8), rows(V9); CH = (r9 or r8)[0]['chrom']
X0 = min(int(r['start0']) for r in r8 + r9) - FL; X1 = max(int(r['end']) for r in r8 + r9) + FL
fa = io.Fasta(f'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa'); s = fa.get(CH, X0, X1)
def H2(q):
    c = collections.Counter(q[i:i + 2] for i in range(len(q) - 1)); n = sum(c.values()); return -sum(v / n * math.log2(v / n) for v in c.values()) if n else 0.0
step = W // 2; xs = np.arange(0, len(s) - W, step)
ent = np.array([H2(s[i:i + W]) for i in xs]); gt = np.array([sum(1 for j in range(i, i + W - 1) if s[j:j + 2] in ('GT', 'TG', 'AC', 'CA')) / (W - 1) for i in xs])
MOT = re.compile(r'GA[CG][AG]?[CG]?GTGTGTACTGTATGTG[CT]GTAAC|GTTAC[AG]CACATACAGTACACAC[AG]?[CG]?[CG]TC')     # motif, both strands
mpos = [m.start() for m in MOT.finditer(s)]
plt = plot.setup(); fig, ax = plt.subplots(4, 1, figsize=(11.69, 7.6), sharex=True, gridspec_kw=dict(height_ratios=[1.1, 1.3, 1.3, 0.8]))
kb = lambda v: (X0 + v) / 1e3
fams = sorted({r['family'] for r in r8 + r9}); pal = plt.cm.tab10.colors; col = {f: pal[i % 10] for i, f in enumerate(fams)}
for y, R in ((1, r8), (0, r9)):
    for r in R: ax[0].add_patch(plt.Rectangle((int(r['start0']) / 1e3, y - 0.35), (int(r['end']) - int(r['start0'])) / 1e3, 0.7, color=col[r['family']], lw=0))
ax[0].set_ylim(-0.6, 1.6); ax[0].set_yticks([1, 0]); ax[0].set_yticklabels([f'v4.8 ({len(r8)} runs)', f'v4.9 ({len(r9)} runs)'], fontsize=8)
ax[0].legend(handles=[plt.matplotlib.patches.Patch(color=col[f], label=f) for f in fams], fontsize=7, frameon=False, ncol=min(5, len(fams)), loc='upper right', bbox_to_anchor=(1, 1.5))
ax[0].set_title(f'A  Runs of record, array {A} ({CH}), whole array plus {FL // 1000} kb each side', loc='left', fontsize=9, fontweight='bold')
ax[1].plot(kb(xs + W / 2), ent, color='#C2410C', lw=0.8); ax[1].axhline(3.0, color='#555', lw=0.6, ls='--'); ax[1].set_ylim(0, 4)
ax[1].set_ylabel('bits (max 4)'); ax[1].set_title(f'B  Dinucleotide entropy, {W}-bp windows (dashed 3 bits: a complex satellite such as MacSat03 has a median of about 3.2)', loc='left', fontsize=9, fontweight='bold')
ax[2].plot(kb(xs + W / 2), gt, color='#1F4E79', lw=0.8); ax[2].set_ylim(0, 1); ax[2].set_ylabel('share')
ax[2].set_title(f'C  Share of the window in GT / AC dinucleotides ((GT)n = (AC)n on the other strand)', loc='left', fontsize=9, fontweight='bold')
hb = np.arange(0, len(s) + 1000, 1000); h, _ = np.histogram(mpos, bins=hb)
ax[3].bar(kb(hb[:-1] + 500), h, width=0.9, color='#555'); ax[3].set_ylabel('copies per kb')
ax[3].set_title(f'D  The recurring 25-bp motif (GACGTGTGTACTGTATGTG(T/C)GTAAC, either strand): {len(mpos)} copies', loc='left', fontsize=9, fontweight='bold')
ax[3].set_xlabel(f'X AXIS = POSITION ON {CH} (kb)', fontsize=8, fontweight='bold'); ax[3].set_xlim(X0 / 1e3, X1 / 1e3)
fig.suptitle(f'Array {A}: where the simple (GT)n / (AC)n sequence is, and how v4.8 and v4.9 cut it into runs', fontsize=11, fontweight='bold', x=0.02, ha='left')
plot.provenance(fig, f'genome fClaHyb_{G}_LG.fa; runs run/cat59 of v4.8 and v4.9; code/region_entropy_overview.py, 2026-11-20. Diagnostic.')
fig.tight_layout(rect=(0, 0.02, 1, 0.95)); out = f'{V9}/extras/ACn_split_check/{A}_overview_entropy.png'; fig.savefig(out, dpi=plot.DPI); print('written', out, '| span', CH, X0, X1, '| motif copies', len(mpos))
