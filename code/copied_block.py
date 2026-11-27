"""copied_block.py (2026-11-17, exploratory): how far does the sequence shared by several runs go?
Every run of one family in one array is anchored at its catalogue END (panel right, reading away from the run) and at its START (panel
left, reading away from the run). One run is the reference. Its sequence is cut into 200-bp pieces; each piece is searched in the other
runs at the same distance from the anchor (the place may drift with insertions and deletions; the drift is followed). Identity of the
piece = 100 x (1 - edits / 200). The copied block ends where the pieces stop being found.
Outputs end_view/<array>_<family>_copied_block.tsv / .png
usage: copied_block.py <G> <array_id> <family> <reference run number for the end> <reference run number for the start> [reach bp=16000]"""
import sys, os, csv
import numpy as np, edlib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from satutils import seq, io, plot
G, A, F = sys.argv[1:4]; RE, RS = int(sys.argv[4]) - 1, int(sys.argv[5]) - 1; REACH = int(sys.argv[6]) if len(sys.argv) > 6 else 16000; TAB = chr(9); PIECE = 200; SLACK = 1500
R = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); OUT = f'{R}/exploratory_context_2026-11-17/end_view'
paths = dict(l.rstrip().split(TAB)[:2] for l in open(f'{R}/satchain_paths.tsv') if TAB in l and not l.startswith('#'))
fa = io.Fasta(os.path.dirname(paths['gaps.' + G]) + f'/fClaHyb_{G}_LG.fa')
segs = {}
for r in csv.DictReader(open(f'{R}/patterns_2026-11-17/P5_run_end_copies/p5_segments_{G}.tsv'), delimiter=TAB):
    if r['array_id'] == A and r['family'] == F and int(r['seg_n']) >= 4: segs[r['segment_id']] = r
segs = sorted(segs.values(), key=lambda r: int(r['start0'])); n = len(segs); typ = {r['run']: r for r in csv.DictReader(open(f'{OUT}/{A}_{F}_end_types.tsv'), delimiter=TAB)}
def away(r, side):
    """sequence leaving the run, first base = the base next to the run; side 'end' or 'start' in the direction of the monomer"""
    a, b, c, minus = int(r['start0']), int(r['end']), r['chrom'], r['orientation'] == '-'; pad = REACH + SLACK
    right = (side == 'end') != minus
    return fa.get(c, b, b + pad) if right and not minus else seq.rc(fa.get(c, a - pad, a)) if (not right) and not minus else seq.rc(fa.get(c, a - pad, a)) if right is False else fa.get(c, b, b + pad)
def nxt(i, side):
    """distance from the anchor to the nearest other run of the family on that side (genome coordinates; all runs, also short ones)"""
    r = segs[i]; a, b = int(r['start0']), int(r['end']); right = (side == 'end') != (r['orientation'] == '-')
    d = [int(s['start0']) - b for s in segs if int(s['start0']) >= b] if right else [a - int(s['end']) for s in segs if int(s['end']) <= a]
    return min(d) if d else None
def scan(side, ref):
    S = [away(r, side) for r in segs]; offs = list(range(0, REACH, PIECE)); M = np.full((n, len(offs)), np.nan)
    for i in range(n):
        drift = 0
        for k, d in enumerate(offs):
            p = S[ref][d:d + PIECE]; lo = max(0, d + drift - SLACK); t = S[i][lo:d + drift + PIECE + SLACK]
            if len(p) < PIECE or len(t) < PIECE: break
            a = edlib.align(p, t, mode='HW', task='locations'); M[i, k] = 100 * (1 - a['editDistance'] / PIECE)
            if M[i, k] >= 90:
                cand = [lo + s - d for s, e in a['locations']]; drift = min(cand, key=lambda x: abs(x - drift))
    return np.array(offs), M
res = {}; rows = []
for side, ref in (('start', RS), ('end', RE)):
    offs, M = scan(side, ref); res[side] = (offs, M)
    for i in range(n):
        ok = M[i] >= 90; run = 0
        while run < len(ok) and (ok[run] or (run + 1 < len(ok) and ok[run + 1])): run += 1          # one failed piece is allowed
        rows.append((side, i + 1, segs[i]['segment_id'], typ[segs[i]['segment_id']]['end_type' if side == 'end' else 'start_type'], ref + 1, run * PIECE, f'{np.nanmedian(M[i][:max(run, 1)]):.1f}', nxt(i, side) if nxt(i, side) is not None else 'NA'))
io.write_table(f'{OUT}/{A}_{F}_copied_block.tsv', rows, TAB.join(['side', 'run_number', 'run', 'type', 'reference_run', 'shared_with_reference_bp', 'median_identity_over_that_stretch', 'distance_to_next_run_of_the_family_bp']))
for side in ('end', 'start'):
    print(side.upper(), 'reference run', (RE if side == 'end' else RS) + 1)
    for r in rows:
        if r[0] == side: print(f'   run {r[1]:2d} type {r[3]:3s} shared {r[5]:6d} bp at {r[6]} %; next run of the family at {r[7]} bp')
plt = plot.setup(); fig, ax = plt.subplots(1, 2, figsize=(11.69, 6.2))
for a, side, ref, name in ((ax[0], 'start', RS, 'READING AWAY FROM THE START OF THE RUN'), (ax[1], 'end', RE, 'READING AWAY FROM THE END OF THE RUN')):
    offs, M = res[side]; key = 'end_type' if side == 'end' else 'start_type'; o = sorted(range(n), key=lambda i: (typ[segs[i]['segment_id']][key] != typ[segs[ref]['segment_id']][key], typ[segs[i]['segment_id']][key], i))
    im = a.imshow(M[o], aspect='auto', cmap='viridis', vmin=40, vmax=100, extent=(0, REACH / 1e3, n, 0), interpolation='nearest')
    for y, i in enumerate(o):
        d = nxt(i, side)
        if d is not None and d < REACH: a.plot([d / 1e3] * 2, [y, y + 1], color='white', lw=1.6)
    a.set_yticks(np.arange(n) + .5); a.set_yticklabels([f"{i + 1} ({typ[segs[i]['segment_id']][key]})" + (' ref' if i == ref else '') for i in o], fontsize=5.5)
    a.set_title(name, loc='left', fontsize=9, fontweight='bold'); a.set_xlabel('X AXIS = DISTANCE FROM THE RUN, kb (white tick = next run of the family begins)', fontsize=7.5, fontweight='bold')
    if side == 'start': a.invert_xaxis()
    fig.colorbar(im, ax=a, shrink=0.6, label='identity of the 200-bp piece to the reference run, %')
ax[0].set_ylabel('Y AXIS = RUNS (number = genome order, type in brackets), reference type first', fontsize=7.5, fontweight='bold')
fig.suptitle(f'{F} in array {A}: how far the sequence next to a run is shared with the other runs', fontsize=10.5, fontweight='bold', x=0.02, ha='left')
plot.provenance(fig, f'{G}; pieces of {PIECE} bp of the reference run searched in every run at the same distance (drift followed); code/copied_block.py, 2026-11-17. Exploratory.'); fig.tight_layout(rect=(0, 0.03, 1, 0.94)); fig.savefig(f'{OUT}/{A}_{F}_copied_block_v2.png', dpi=plot.DPI)
