"""c4_sweep.py (2026-11-21, compounds_v4 step 5): parameter sweep of the module-boundary (junction) rule of compound_scan_v4 (de novo QC).
Swept: MAXJ (longest break that can be a junction) 150 / 200 / 250 bp; junction identity JID 85 / 90 / 95 %; search radius WIN
3 / 5 / 8 kb; periodicity filter SIMPLE 0.6 / 0.7 / 0.8. One at a time around the reference (200 bp, 90 %, 5 kb, 0.70) + 3 joint
corners (loose 250/85/8 kb/0.8, strict 150/95/3 kb/0.6, long+wide 250/90/8 kb/0.70).
Per region of the v4 run (<G>_regions.tsv) the (motif)n tracts are computed once with the scanner's code (tracts_of); per setting the
scanner's long_breaks / recur / build_blocks rules give blocks and module boundaries. Clustering is not rerun (it does not depend on
these parameters; element copies stay where they are).
Stability vs the reference setting:
 boundary recovery = share of reference boundaries (block edges + junction starts) with a boundary of the setting within +- 10 bp
   (and the reverse share);
 per v4 compound block (class 'compound'): SPLIT = covered by > 1 block of the setting; MERGED = its setting block also covers another
   reference block; modules kept = every reference junction start of the block recovered +- 10 bp and no extra junction inside it.
 stability score of a block = share of the 10 non-reference settings with no split and modules kept (merges with neighbours are
   reported apart: they extend a block, they do not change its modules).
Priority loci: modules and junction starts per setting.
Outputs extras/compounds_v4/sweep/{settings,block_stability,priority}.tsv and SWEEP.png. usage: c4_sweep.py (no arguments)"""
import sys, os, collections, time, pickle, bisect
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import c4_common as C
S = C.scanner(); t0 = time.time(); OUT = f'{C.C4}/sweep'; os.makedirs(OUT, exist_ok=True); TOL = 10
REF = (200, 90.0, 5000, 0.70)
SET = [('reference', REF), ('MAXJ 150', (150, 90.0, 5000, 0.70)), ('MAXJ 250', (250, 90.0, 5000, 0.70)), ('JID 85', (200, 85.0, 5000, 0.70)), ('JID 95', (200, 95.0, 5000, 0.70)),
       ('WIN 3 kb', (200, 90.0, 3000, 0.70)), ('WIN 8 kb', (200, 90.0, 8000, 0.70)), ('SIMPLE 0.6', (200, 90.0, 5000, 0.60)), ('SIMPLE 0.8', (200, 90.0, 5000, 0.80)),
       ('loose corner', (250, 85.0, 8000, 0.80)), ('strict corner', (150, 95.0, 3000, 0.60)), ('long + wide', (250, 90.0, 8000, 0.70))]


def cache(G):
    pk = f'{OUT}/cache_{G}.pkl'
    if os.path.exists(pk): return pickle.load(open(pk, 'rb'))
    fa = C.io.Fasta(C.FASTA.format(G=G)); R = []
    rp = f'{C.C4}/{G}_regions.tsv' if os.path.exists(f'{C.C4}/{G}_regions.tsv') else f'{C.V9}/extras/compounds_v3/{G}_regions.tsv'   # regions do not depend on the v4 change
    for r in C.io.rows(rp):
        motif = r['motif']; p, rots, rrots, mt = C.motif_sets(motif); X0 = int(r['start0']); s = fa.get(r['chrom'], X0, int(r['end'])).upper()
        tr = S['tracts_of'](s, p, rots, rrots, mt)
        br = [(k, tr[k][1], tr[k + 1][0], s[tr[k][1]:tr[k + 1][0]]) for k in range(len(tr) - 1) if S['LONG'] < tr[k + 1][0] - tr[k][1] <= 250]
        br = [(k, a, b, q, S['periodicity'](q)) for k, a, b, q in br]
        R.append((motif, r['chrom'], X0, [tuple(t) for t in tr], br))
    pickle.dump(R, open(pk, 'wb')); print(G, 'cache', len(R), f'{time.time() - t0:.0f}s', flush=True)
    return R


def blocks(R, st):
    S['MAXJ'], S['JID'], S['WIN'], S['SIMPLE'] = st
    out = []                                                            # (motif, chrom, start, end, [junction starts])
    for motif, ch, X0, tr, br in R:
        cand = [(k, a, q) for k, a, b, q, per in br if b - a <= st[0] and per < st[3]]
        jx = S['recur'](cand); bl = S['build_blocks']([list(t) for t in tr], jx)
        for blk, bnd in bl: out.append((motif, ch, X0 + blk[0][0], X0 + blk[-1][1], [X0 + tr[k][1] for k in bnd]))
    return out


def near(sorted_list, x):
    i = bisect.bisect_left(sorted_list, x - TOL); return i < len(sorted_list) and sorted_list[i] <= x + TOL


SROWS, BROWS, PROWS = [], [], []
for G in ('Gar', 'Mac'):
    if not os.path.exists(f'{C.C4}/{G}_compounds.tsv'):
        if os.environ.get('C4_CACHE_ONLY'): cache(G)
        continue
    R = cache(G); T = C.load(G, C.C4)
    comp = [r for r in T['compounds'] if r['class'] == 'compound']
    res = {nm: blocks(R, st) for nm, st in SET}; ref = res['reference']
    # sanity: the reference setting reproduces the v4 blocks
    v4 = {(r['motif'], r['chrom'], int(r['start0']), int(r['end'])) for r in T['compounds']}; same = sum(1 for b in ref if (b[0], b[1], b[2], b[3]) in v4)
    print(G, 'reference blocks', len(ref), 'identical to v4', same, 'of', len(v4), flush=True)
    def bset(bl):
        d = collections.defaultdict(list)
        for m, ch, a, b, j in bl: d[(m, ch)] += [a, b] + j
        return {k: sorted(v) for k, v in d.items()}
    def jset(bl):
        d = collections.defaultdict(list)
        for m, ch, a, b, j in bl: d[(m, ch)] += j
        return {k: sorted(v) for k, v in d.items()}
    def index(bl):
        d = collections.defaultdict(list)
        for x in bl: d[(x[0], x[1])].append(x)
        for v in d.values(): v.sort(key=lambda x: x[2])
        return d
    rb, rj, ri = bset(ref), jset(ref), index(ref)
    stab = collections.Counter(); merged_n = collections.Counter(); kept_n = collections.Counter()
    for nm, st in SET:
        bl = res[nm]; sb, sj, si = bset(bl), jset(bl), index(bl)
        nref = sum(len(v) for v in rb.values()); rec = sum(1 for k, v in rb.items() for x in v if near(sb.get(k, []), x))
        nset = sum(len(v) for v in sb.values()); rev = sum(1 for k, v in sb.items() for x in v if near(rb.get(k, []), x))
        splits = merges = mods_kept = 0
        for r in comp:
            key = (r['motif'], r['chrom']); a, b = int(r['start0']), int(r['end'])
            cov = [x for x in si.get(key, []) if x[3] > a and x[2] < b]
            jr = [x for x in rj.get(key, []) if a <= x < b]; js = [x for x in sj.get(key, []) if a <= x < b]
            sp = len(cov) > 1
            mg = len(cov) == 1 and sum(1 for y in ri.get(key, []) if y[3] > cov[0][2] and y[2] < cov[0][3]) > 1
            kept = all(near(js, x) for x in jr) and all(near(jr, x) for x in js)
            splits += sp; merges += mg; mods_kept += kept
            if nm != 'reference':
                bk = (G, r['motif'], r['block']); stab[bk] += (not sp) and kept; merged_n[bk] += mg; kept_n[bk] += kept
        SROWS.append((G, nm, *st, len(bl), sum(len(x[4]) for x in bl), sum(1 for x in bl if x[4]), nref, rec, round(rec / nref, 4), nset, rev, round(rev / max(1, nset), 4), len(comp), splits, merges, mods_kept, round(mods_kept / len(comp), 4)))
        print(G, nm, f'recovery {rec / nref:.4f} reverse {rev / max(1, nset):.4f} splits {splits} merges {merges} modules kept {mods_kept}/{len(comp)}', f'{time.time() - t0:.0f}s', flush=True)
        for L in C.PRIORITY:
            if L[1] != G: continue
            name, _, motif, ch, lo, hi, role = L
            cov = [x for x in si.get((motif, ch), []) if x[3] > lo and x[2] < hi and x[3] - x[2] >= 250]
            PROWS.append((name, G, nm, *st, len(cov), ' | '.join(f'{x[2]}-{x[3]}: {len(x[4]) + 1} modules' for x in cov), ' / '.join(str(j) for x in cov for j in x[4]),
                          max((len(x[4]) + 1 for x in cov), default=0)))
    nset_ = len(SET) - 1
    for r in comp:
        bk = (G, r['motif'], r['block'])
        BROWS.append((G, r['motif'], r['block'], r['chrom'], r['start0'], r['end'], r['modules'], round(stab[bk] / nset_, 3), kept_n[bk], merged_n[bk], nset_))
H = ['genome', 'setting', 'MAXJ_bp', 'JID_pct', 'WIN_bp', 'SIMPLE', 'blocks', 'junctions', 'blocks_with_junctions', 'reference_boundaries', 'recovered_10bp', 'recovery', 'setting_boundaries', 'matched_10bp', 'reverse_recovery',
     'compound_blocks_ref', 'compounds_split', 'compounds_merged', 'compounds_modules_kept', 'share_modules_kept']
C.io.write_table(f'{OUT}/settings.tsv', SROWS, C.TAB.join(H))
C.io.write_table(f'{OUT}/block_stability.tsv', BROWS, C.TAB.join(['genome', 'motif', 'block', 'chrom', 'start0', 'end', 'modules', 'stability_score', 'settings_modules_kept', 'settings_merged_with_neighbour', 'settings']))
C.io.write_table(f'{OUT}/priority.tsv', PROWS, C.TAB.join(['locus', 'genome', 'setting', 'MAXJ_bp', 'JID_pct', 'WIN_bp', 'SIMPLE', 'blocks_250bp_plus', 'blocks_and_modules', 'junction_starts', 'max_modules']))

# ---- figure ----
from satutils import plot
from matplotlib.patches import Patch
plt = plot.setup(); FS = C.FS
fig = plt.figure(figsize=(10, 9.5)); gs = fig.add_gridspec(2, 2, height_ratios=[1, 1], width_ratios=[1.25, 1], hspace=0.62, wspace=0.45, left=0.24, right=0.93, top=0.9, bottom=0.17)
names = [nm for nm, st in SET]; GC = {'Gar': '#4E79A7', 'Mac': '#F28E2B'}; y = np.arange(len(names))
ax = fig.add_subplot(gs[0, 0])
for k, G in enumerate(('Gar', 'Mac')):
    v = [next((100 * r[11] for r in SROWS if r[0] == G and r[1] == nm), np.nan) for nm in names]
    ax.barh(y + (k - 0.5) * 0.38, v, 0.38, color=GC[G], label=f'{G} (C. {"gariepinus" if G == "Gar" else "macrocephalus"})')
ax.set_yticks(y); ax.set_yticklabels(names, fontsize=FS['tick']); ax.invert_yaxis(); ax.set_xlim(90, 100.5); ax.tick_params(axis='x', labelsize=FS['tick'])
ax.set_xlabel('reference boundaries recovered (%)', fontsize=FS['label']); ax.set_title('A  Boundary recovery (+- 10 bp)', loc='left', fontsize=FS['title'], fontweight='bold')
bx = fig.add_subplot(gs[0, 1])
for k, (col, lab, c) in enumerate(((16, 'split', '#E15759'), (17, 'merged', '#59A14F'))):
    v = [sum(r[col] for r in SROWS if r[1] == nm) for nm in names]
    bx.barh(y + (k - 0.5) * 0.38, v, 0.38, color=c, label=f'compound blocks {lab}')
bx.set_yticks(y); bx.set_yticklabels([]); bx.invert_yaxis(); bx.tick_params(axis='x', labelsize=FS['tick'])
bx.set_xlabel('compound blocks (both genomes)', fontsize=FS['label']); bx.set_title('B  Splits and merges', loc='left', fontsize=FS['title'], fontweight='bold')
cx = fig.add_subplot(gs[1, :]); loc_names = [p[0] for p in C.PRIORITY]
M = np.array([[next((r[10] for r in PROWS if r[0] == ln and r[2] == nm), 0) for nm in names] for ln in loc_names], float)
im = cx.imshow(M, aspect='auto', cmap='Blues', vmin=0, vmax=max(1, M.max()))
for i in range(M.shape[0]):
    for j in range(M.shape[1]): cx.text(j, i, f'{int(M[i, j])}', ha='center', va='center', fontsize=FS['text'], color='white' if M[i, j] > 0.6 * M.max() else 'black')
cx.set_xticks(range(len(names))); cx.set_xticklabels(names, rotation=35, ha='right', fontsize=FS['tick'])
pretty = {'GT15': 'GT15 E1 array (Mac)', 'GT72': 'GT72 424-kb module (Mac)', 'Gar_AG258': 'AG:258 (Gar LG12)', 'Mac_LG24_AC11090_11091': 'AC 11090/11091 (Mac LG24)'}
cx.set_yticks(range(len(loc_names))); cx.set_yticklabels([pretty.get(x, x) for x in loc_names], fontsize=FS['tick'])
cx.set_title('C  Priority loci: most modules in one block per setting', loc='left', fontsize=FS['title'], fontweight='bold')
cb = fig.colorbar(im, ax=cx, fraction=0.03, pad=0.01); cb.set_label('modules', fontsize=FS['label']); cb.ax.tick_params(labelsize=FS['tick'])
ax.legend(handles=[Patch(color=GC['Gar'], label=r'Gar = $\it{C.\ gariepinus}$'), Patch(color=GC['Mac'], label=r'Mac = $\it{C.\ macrocephalus}$')], fontsize=FS['text'], frameon=False, loc='upper left', bbox_to_anchor=(-0.05, -0.17), ncol=1)
bx.legend(fontsize=FS['text'], frameon=False, loc='upper left', bbox_to_anchor=(-0.05, -0.17), ncol=1)
fig.text(0.02, 0.02, 'Key: reference = MAXJ 200 bp, junction identity 90 %, radius 5 kb, periodicity filter 0.70. One parameter changed per row; corners change all four.\n'
         'Split = a v4 compound block cut into several blocks; merged = joined with a neighbouring block. Modules = junction-defined modules.', fontsize=FS['text'] - 1, va='bottom')
fig.suptitle('Junction-rule sweep: boundary stability', fontsize=FS['suptitle'], fontweight='bold', x=0.02, ha='left')
plot.provenance(fig, 'c4_sweep.py 2026-11-21; compound_scan_v4 block rule; tracts from v4 regions')
fig.savefig(f'{OUT}/SWEEP.png', dpi=max(450, plot.DPI)); print('figure', f'{time.time() - t0:.0f}s')
