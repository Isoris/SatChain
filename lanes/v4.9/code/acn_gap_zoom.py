"""acn_gap_zoom.py (2026-11-20, diagnostic): zoom into the (AC)n array Mac_SAT01513 (Mac LG22): the genome sequence base by base, the
v4.9 runs above it, and the recurring non-AC motif that fills the white gaps between the runs. usage: acn_gap_zoom.py [start0] [bp]"""
import sys, csv, re
import numpy as np
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import io, plot
W0 = int(sys.argv[1]) if len(sys.argv) > 1 else 369100; WL = int(sys.argv[2]) if len(sys.argv) > 2 else 600; W1 = W0 + WL; CH = 'C_mac_LG22'
V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'; V8 = 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15'
fa = io.Fasta('F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Mac/fClaHyb_Mac_genome/fClaHyb_Mac_LG.fa'); s = fa.get(CH, W0, W1)
runs = lambda root: [(int(r['start0']), int(r['end']), r['family']) for r in csv.DictReader(open(f'{root}/run/cat59/59_catalogue_Mac.tsv'), delimiter=chr(9)) if r['array_id'] == 'Mac_SAT01513' and int(r['end']) > W0 and int(r['start0']) < W1]
MOT = re.compile(r'GA[CG]GTGTGTACTGTATGTG[CT]GTAAC')                     # the recurring motif read from the gaps
gt = np.array([1 if s[i:i + 2] in ('GT', 'TG') else 0 for i in range(len(s))])   # inside a (GT)n stretch (same as (AC)n on the other strand)
WIN = 20                                                                   # 2026-11-20 (author): nucleotide entropy score, sliding 20-bp window
def entropy(seq, k):
    from collections import Counter
    c = Counter(seq[i:i + k] for i in range(len(seq) - k + 1)); n = sum(c.values())
    return -sum(v / n * np.log2(v / n) for v in c.values()) if n else 0.0
ext = fa.get(CH, W0 - WIN // 2, W1 + WIN // 2)
H1 = np.array([entropy(ext[i:i + WIN], 1) for i in range(WL)]); H2 = np.array([entropy(ext[i:i + WIN], 2) for i in range(WL)])
COL = {'A': '#2E8B57', 'C': '#3B5BDB', 'G': '#D9895B', 'T': '#C0392B', 'N': '#999999'}
import os
_t = f'{V9}/extras/ACn_split_check/Mac_SAT01513_seqint_interruptions.tsv'
SEQINT = [(int(r['start0']), int(r['end']), r['kind']) for r in csv.DictReader(open(_t), delimiter=chr(9))] if os.path.exists(_t) else []
ROW = 150; nrow = (WL + ROW - 1) // ROW
plt = plot.setup(); fig, axes = plt.subplots(nrow, 1, figsize=(11.69, 2.0 * nrow + 1.2))
for k, ax in enumerate(np.atleast_1d(axes)):
    a = k * ROW; b = min(WL, a + ROW)
    for i in range(a, b):
        ax.add_patch(plt.Rectangle((i - a, 0), 1, 1, color=COL.get(s[i], '#999'), lw=0)); ax.text(i - a + 0.5, 0.5, s[i], ha='center', va='center', fontsize=4.2, color='white')
    for x0, x1, f in runs(V9):
        u, v = max(x0 - W0, a), min(x1 - W0, b)
        if v > u: ax.add_patch(plt.Rectangle((u - a, 1.25), v - u, 0.45, color='#B91C1C', lw=0))
    for x0, x1, f in runs(V8):
        u, v = max(x0 - W0, a), min(x1 - W0, b)
        if v > u: ax.add_patch(plt.Rectangle((u - a, 1.85), v - u, 0.45, color='#4D9A3E', lw=0))
    for r in SEQINT:                                                       # 2026-11-20: interruptions read from the sequence (sequence_interruptions.py)
        u, v = max(r[0] - W0, a), min(r[1] - W0, b)
        if v > u: ax.add_patch(plt.Rectangle((u - a, -0.32), v - u, 0.2, color='#7B2D8B' if r[2] == 'short interruption' else '#E0A100', lw=0))
    for m in MOT.finditer(s):
        u, v = max(m.start(), a), min(m.end(), b)
        if v > u: ax.add_patch(plt.Rectangle((u - a, -0.08), v - u, 1.16, fill=False, ec='black', lw=1.4))
    xs = np.arange(a, b) - a + 0.5
    ax.axhspan(-1.45, -0.25, color='#F4F4F4', lw=0)
    ax.plot(xs, -1.45 + 1.2 * H1[a:b] / 2.0, color='#1F4E79', lw=1.0); ax.plot(xs, -1.45 + 1.2 * H2[a:b] / 4.0, color='#C2410C', lw=1.0)
    ax.axhline(-1.45 + 1.2 * 0.5, color='#999', lw=0.4, ls=':')
    ax.set_xlim(0, ROW); ax.set_ylim(-1.55, 2.4); ax.set_yticks([-0.85, 0.5, 1.47, 2.07]); ax.set_yticklabels(['entropy', 'genome', 'v4.9 runs', 'v4.8 run'], fontsize=6.5)
    ax.set_xticks(range(0, ROW + 1, 25)); ax.set_xticklabels([f'{W0 + a + t:,}' for t in range(0, ROW + 1, 25)], fontsize=6)
    for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
n = len(MOT.findall(fa.get(CH, 365000, 380000)))
fig.suptitle(f'Mac LG22 {W0:,}-{W1:,}: what fills the white gaps between the v4.9 (AC)n runs. Black boxes = the recurring motif GACGTGTGTACTGTATGTG(T/C)GTAAC ({n} copies in 365-380 kb)', fontsize=9.5, fontweight='bold', x=0.02, ha='left')
fig.legend(handles=[plt.matplotlib.patches.Patch(color=v, label=k) for k, v in COL.items() if k != 'N'] + [plt.matplotlib.patches.Patch(color='#B91C1C', label='v4.9 run (MacSatMicro_AC)'), plt.matplotlib.patches.Patch(color='#4D9A3E', label='v4.8 run (MacSatLowC_AC)'), plt.matplotlib.patches.Patch(color='#7B2D8B', label='short interruption read from the sequence (5-40 bp)'), plt.matplotlib.patches.Patch(color='#E0A100', label='point change (1-4 bp)'), plt.matplotlib.lines.Line2D([], [], color='#1F4E79', label='base entropy, 20-bp window (0-2 bits)'), plt.matplotlib.lines.Line2D([], [], color='#C2410C', label='dinucleotide entropy (0-4 bits); dotted = half of the maximum')], loc='lower center', ncol=4, fontsize=7, frameon=False)
plot.provenance(fig, f'genome fClaHyb_Mac_LG.fa; runs run/cat59 of v4.8 and v4.9; code/acn_gap_zoom.py, 2026-11-20. Diagnostic. X axis = position on {CH}; the forward strand is shown ((GT)n here = (AC)n on the other strand).')
fig.tight_layout(rect=(0, 0.07, 1, 0.95)); fig.savefig(f'{V9}/extras/ACn_split_check/Mac_SAT01513_zoom_{W0}_interruptions.png', dpi=plot.DPI); print('motif copies in 365-380 kb:', n)
