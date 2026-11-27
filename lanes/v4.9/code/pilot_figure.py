"""pilot_figure.py (2026-11-21, v2 readable: author asked for larger text and shorter bars): step-03 / step-56 pilot on Mac_SAT01513.
Rows = versions, solid bar = run (step 56, same HMM of record, posterior 0.95), pale strip = confident tiles (>= 80 %).
Right: runs and confidently explained bp per window (pilot_evidence_2026-11-20/WINDOWS.tsv). usage: pilot_figure.py (no arguments)"""
import sys, csv
import numpy as np
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import plot
V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'; P = f'{V9}/pilot_evidence_2026-11-20'; TAB = chr(9); NL = chr(10); csv.field_size_limit(10 ** 9)
VERS = [('v4.8', 'v48_subset', 'hmm_v48', '#2E8B57', 'v4.8'), ('v4.9', 'v49_subset', 'hmm_v49', '#B22222', 'v4.9'),
        ('pilot', 'pilot', 'hmm_pilot_ev', '#1F4E79', 'pilot (03 rule + 56 continuity)'), ('pilot + F1/F3', 'pilot_f13', 'hmm_pilot_f13_ev', '#B8860B', 'pilot + F1')]
WIN = [('E1 modules', 368900, 373600), ('424-kb compound', 423900, 426700), ('449-kb compound', 448900, 452700)]
CH = 'C_mac_LG22'; FS = dict(title=13, label=12, tick=11, text=11)


def tiles(folder):
    out = []
    with open(f'{P}/{folder}/Mac/03_monomer_copies.tsv') as fh:
        h = next(fh).rstrip(NL).split(TAB); ix = {k: i for i, k in enumerate(h)}
        for l in fh:
            f = l.rstrip(NL).split(TAB)
            if f[ix['array_id']] != 'Mac_SAT01513': continue
            try:
                if float(f[ix['best_alignment_identity']]) >= 80: out.append((int(f[ix['genomic_start_0based']]), int(f[ix['genomic_end']])))
            except ValueError: pass
    return out


T = {v[0]: tiles(v[1]) for v in VERS}
R = {v[0]: [(int(l.split(TAB)[1]), int(l.split(TAB)[2])) for l in open(f'{P}/{v[2]}_Mac/56_runs_post0.95.bed') if l.split(TAB)[0] == CH] for v in VERS}
W = list(csv.DictReader(open(f'{P}/WINDOWS.tsv'), delimiter=TAB))
plt = plot.setup(); fig = plt.figure(figsize=(10, 9.5))
gs = fig.add_gridspec(3, 2, width_ratios=[1.7, 1], hspace=0.6, wspace=0.35, left=0.13, right=0.97, top=0.9, bottom=0.08)
for k, (wn, a, b) in enumerate(WIN):
    ax = fig.add_subplot(gs[k, 0])
    for y, (v, f, h, c, _) in enumerate(VERS):
        for s, e in R[v]:
            if e > a and s < b: ax.add_patch(plt.Rectangle((max(s, a) / 1e3, y + 0.05), (min(e, b) - max(s, a)) / 1e3, 0.5, color=c, lw=0))
        for s, e in T[v]:
            if e > a and s < b: ax.add_patch(plt.Rectangle((max(s, a) / 1e3, y + 0.6), (min(e, b) - max(s, a)) / 1e3, 0.28, color=c, alpha=0.45, lw=0))
        nr = sum(1 for s, e in R[v] if e > a and s < b)
        ax.text(b / 1e3 + 0.03 * (b - a) / 1e3, y + 0.35, str(nr), fontsize=FS['text'], va='center', fontweight='bold', color=c)
    ax.set_xlim(a / 1e3, b / 1e3 + 0.1 * (b - a) / 1e3); ax.set_ylim(len(VERS), 0)
    ax.set_yticks([y + 0.45 for y in range(len(VERS))]); ax.set_yticklabels([v[0] for v in VERS], fontsize=FS['tick'])
    ax.tick_params(axis='x', labelsize=FS['tick']); ax.set_title(f'{"ABC"[k]}  {wn}', loc='left', fontsize=FS['title'], fontweight='bold')
ax.set_xlabel('position on Mac LG22 (kb)', fontsize=FS['label'])
for k, (col, lab) in enumerate((('runs', 'D  runs per window'), ('confident_bp', 'E  confident bp per window'))):
    bx = fig.add_subplot(gs[k, 1]); x = np.arange(len(WIN)); wdt = 0.2
    for j, (v, f, h, c, wv) in enumerate(VERS):
        vals = [int(next(r[col] for r in W if r['array'] == 'Mac_SAT01513' and r['window'] == wn and r['version'].startswith(wv))) for wn, a, b in WIN]
        bx.bar(x + (j - 1.5) * wdt, vals, wdt, color=c)
    bx.set_xticks(x); bx.set_xticklabels(['E1', '424 kb', '449 kb'], fontsize=FS['tick']); bx.tick_params(axis='y', labelsize=FS['tick'])
    bx.set_title(lab, loc='left', fontsize=FS['title'], fontweight='bold')
lx = fig.add_subplot(gs[2, 1]); lx.axis('off')
lx.legend(handles=[plt.matplotlib.patches.Patch(color=v[3], label=v[0]) for v in VERS], fontsize=FS['text'], frameon=False, loc='upper left')
lx.text(0, 0.38, 'solid bar = run\npale strip = tiles >= 80 %\nnumber = runs in the window\npilot = step-03 evidence rule\n            + step-56 relabelling', fontsize=FS['text'] - 1, va='top')
fig.suptitle('Pilot: one run per compound again', fontsize=15, fontweight='bold', x=0.02, ha='left')
plot.provenance(fig, 'pilot_evidence_2026-11-20; same step-56 HMM for all versions; code/pilot_figure.py')
fig.savefig(f'{P}/PILOT_runs.png', dpi=plot.DPI); print('written')
