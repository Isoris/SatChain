"""region_representation_compare.py (2026-11-20; author: test the representations in the same regions, directly): for windows of one array,
how much of the actual sequence each representation explains, and in how many pieces.
  v4.8 tiles / v4.9 tiles   step-03 copies of the array at >= 80 % identity (what the run builder can use); bases covered
  v4.8 runs / v4.9 runs     runs of record (run/cat59); bases covered and number of runs touching the window
  compound                  read from the sequence (sequence_interruptions.py + compound_elements.py): (AC)n tracts (block span minus
                            short interruptions), E-element copies (recurring interruptions), other short interruptions; blocks = pieces
  detector                  independent tandem detector (extras/underdetected_2026-11-20/detector_stretches_<array>.tsv): any unit length
Explained by the compound representation = tracts + element copies (+ point changes inside tracts). Residual = window minus all layers.
Outputs extras/ACn_split_check/<array>_representation_compare.{tsv,png}. usage: region_representation_compare.py (no arguments: Mac_SAT01513)"""
import sys, csv, collections
import numpy as np
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import io, plot
A, G, CH = 'Mac_SAT01513', 'Mac', 'C_mac_LG22'; TAB = chr(9); NL = chr(10)
V8 = 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15'; V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'; OUT = f'{V9}/extras/ACn_split_check'
X0, X1 = 360000, 530000; L = X1 - X0
WIN = [('whole array 365-525 kb', 365000, 525000), ('E1 modules 368.9-373.6 kb', 368900, 373600), ('module compound 423.9-426.7 kb', 423900, 426700),
       ('(AC)n + ATAGTATATA 449.0-452.7 kb', 449000, 452700), ('21-bp tandem 490.9-493.1 kb', 490900, 493100), ('26-bp tandem 497.2-500.4 kb', 497200, 500400)]
csv.field_size_limit(10 ** 9)


def mask_from(iv):
    m = np.zeros(L, bool)
    for s, e in iv:
        s, e = max(s, X0), min(e, X1)
        if e > s: m[s - X0:e - X0] = True
    return m


def tiles(root):
    iv = []
    with open(f'{root}/out/fClaHyb_{G}_satellites/03_monomer_copies.tsv') as fh:
        h = next(fh).rstrip(NL).split(TAB); ia, is_, ie, iid = h.index('array_id'), h.index('genomic_start_0based'), h.index('genomic_end'), h.index('best_alignment_identity')
        for l in fh:
            if A not in l: continue
            f = l.rstrip(NL).split(TAB)
            if f[ia] != A: continue
            try:
                if float(f[iid]) >= 80: iv.append((int(f[is_]), int(f[ie])))
            except ValueError: pass
    return iv


def runs(root): return [(int(r['start0']), int(r['end'])) for r in csv.DictReader(open(f'{root}/run/cat59/59_catalogue_{G}.tsv'), delimiter=TAB) if r['chrom'] == CH and int(r['end']) > X0 and int(r['start0']) < X1]


layers = {}
layers['v4.8 tiles >= 80 %'] = mask_from(tiles(V8)); r8 = runs(V8); layers['v4.8 runs'] = mask_from(r8)
layers['v4.9 tiles >= 80 %'] = mask_from(tiles(V9)); r9 = runs(V9); layers['v4.9 runs'] = mask_from(r9)
blk = [(int(r['start0']), int(r['end'])) for r in csv.DictReader(open(f'{OUT}/{A}_seqint_blocks.tsv'), delimiter=TAB)]
ints = [(int(r['start0']), int(r['end'])) for r in csv.DictReader(open(f'{OUT}/{A}_seqint_interruptions.tsv'), delimiter=TAB) if r['kind'] == 'short interruption']
elc = [(int(r['start0']), int(r['end'])) for r in csv.DictReader(open(f'{OUT}/{A}_element_copies.tsv'), delimiter=TAB)]
mb, mi, me = mask_from(blk), mask_from(ints), mask_from(elc)
layers['compound: (AC)n tracts'] = mb & ~mi; layers['compound: E-element copies'] = me; layers['compound: other short interruptions'] = mi & ~me
det = [(int(r['start']), int(r['end']), r) for r in csv.DictReader(open(f'{V9}/extras/underdetected_2026-11-20/detector_stretches_{A}.tsv'), delimiter=TAB)]
layers['detector: tandem stretches (any unit)'] = mask_from([(s, e) for s, e, _ in det])
cmp_expl = layers['compound: (AC)n tracts'] | layers['compound: E-element copies']
rows = []
for nm, a, b in WIN:
    sl = slice(a - X0, b - X0); n = b - a
    def pieces(iv): return sum(1 for s, e in iv if e > a and s < b)
    vals = {k: round(100 * m[sl].mean(), 1) for k, m in layers.items()}
    allm = np.zeros(n, bool)
    for m in layers.values(): allm |= m[sl]
    rows.append((nm, n, vals['v4.8 tiles >= 80 %'], vals['v4.8 runs'], pieces(r8), vals['v4.9 tiles >= 80 %'], vals['v4.9 runs'], pieces(r9),
                 vals['compound: (AC)n tracts'], vals['compound: E-element copies'], vals['compound: other short interruptions'], round(100 * cmp_expl[sl].mean(), 1), pieces(blk),
                 vals['detector: tandem stretches (any unit)'], ';'.join(sorted({f"{r['primitive_bp']}bp" for s, e, r in det if e > a and s < b}, key=lambda x: int(x[:-2]))), round(100 * (1 - allm.mean()), 1)))
H = ['window', 'bp', 'v48_tiles_pct', 'v48_runs_pct', 'v48_runs_n', 'v49_tiles_pct', 'v49_runs_pct', 'v49_runs_n', 'compound_ACn_tracts_pct', 'compound_E_copies_pct',
     'compound_other_interruptions_pct', 'compound_explained_pct', 'compound_blocks_n', 'detector_pct', 'detector_units', 'residual_pct_no_layer']
io.write_table(f'{OUT}/{A}_representation_compare.tsv', rows, TAB.join(H))
for r in rows: print(' | '.join(f'{h}={v}' for h, v in zip(H, r)))
plt = plot.setup(); panels = [WIN[1], WIN[2], ('21-bp and 26-bp tandems 490.5-500.9 kb', 490500, 500900)]
fig, AX = plt.subplots(len(panels), 1, figsize=(11.69, 8.27))
order = list(layers); col = {'v4.8 tiles >= 80 %': '#9BC59D', 'v4.8 runs': '#2E8B57', 'v4.9 tiles >= 80 %': '#E8A0A0', 'v4.9 runs': '#B22222', 'compound: (AC)n tracts': '#1F4E79',
       'compound: E-element copies': '#7B2D8B', 'compound: other short interruptions': '#B8A0C8', 'detector: tandem stretches (any unit)': '#B8860B'}
for ax, (nm, a, b) in zip(AX, panels):
    for y, k in enumerate(order):
        m = layers[k][a - X0:b - X0]; d = np.diff(np.r_[0, m.astype(int), 0]); st, en = np.flatnonzero(d == 1), np.flatnonzero(d == -1)
        for s, e in zip(st, en): ax.add_patch(plt.Rectangle(((a + s) / 1e3, y + 0.15), (e - s) / 1e3, 0.7, color=col[k], lw=0))
    ax.set_xlim(a / 1e3, b / 1e3); ax.set_ylim(len(order), 0); ax.set_yticks([y + 0.5 for y in range(len(order))]); ax.set_yticklabels(order, fontsize=7)
    ax.set_title(nm, loc='left', fontsize=9, fontweight='bold'); ax.tick_params(axis='x', labelsize=7)
AX[-1].set_xlabel(f'X AXIS = POSITION ON {CH} (kb)', fontsize=8, fontweight='bold')
fig.suptitle(f'{A}: the same regions under each representation (filled = bases that the representation explains)', fontsize=10.5, fontweight='bold', x=0.02, ha='left')
plot.provenance(fig, 'v4.8 / v4.9 step-03 copies >= 80 % and runs of record; compound layer = sequence_interruptions.py + compound_elements.py; detector = underdetected_detector.py; code/region_representation_compare.py, 2026-11-20.')
fig.tight_layout(rect=(0, 0.03, 1, 0.95)); fig.savefig(f'{OUT}/{A}_representation_compare.png', dpi=plot.DPI); print('written')
