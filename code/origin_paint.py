"""origin_paint.py (2026-11-17, exploratory): where does each FRAGMENT of each monomer come from? (author: "we had the monomer fragments
and the Vs, we should use that; positional mutations are the key"; order: local -> pool -> global -> back to local).
Global side = the SOURCES: the consensus of every subfamily (V) of the family, from the sampled copies of the definitions folder.
Informative positions = positions of the monomer where the source consensuses differ.
Local side = every complete copy (step-03 identity >= 80) of the largest arrays, in genome order, projected onto the family
representative. Each copy is PAINTED along its informative positions with a hidden Markov model (Viterbi): state = source, a matching base
costs log(1 - ERR), a mismatch log(ERR / 3), changing source between two informative positions costs log(SWITCH). A fragment = a stretch
of one source; fragments resting on fewer than MINSUP positions that tell the source from its neighbours are merged into the neighbour.
Then every base of the copy that differs from the source painted there is LOCAL: 'shared local' when >= 2 copies of the same array carry
the same base at that position (amplified in the array), 'single' when only one copy does (a tip mutation).
Per array: share of the monomer positions painted by each source, copies made of one source vs several (mosaics), where the switches
fall along the monomer, blocks of consecutive copies with the same painting, local shared and single changes per copy.
Outputs exploratory_context_2026-11-17/origin/<family>_arrays.tsv, _copies.tsv, _switch_positions.tsv, <family>_origin.pdf (one page
per array, names as selectable text) and _p1.png
usage: origin_paint.py <G> <family> [definitions folder=denovo_final_2026-11-17b] [n arrays=6]"""
import sys, os, csv, collections, math
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import denovo_final as df
csv.field_size_limit(1 << 30)
G, F = sys.argv[1:3]; DEFS = sys.argv[3] if len(sys.argv) > 3 else 'denovo_final_2026-11-17b'; NA = int(sys.argv[4]) if len(sys.argv) > 4 else 6; LEVEL = sys.argv[5] if len(sys.argv) > 5 else 'subfamily'      # 'letter': sources = letters (finer; most letters live in one array)
ERR = 0.03; SWITCH = 0.02; MINSUP = 2; CAPN = 1500; MINSRC = 15
R = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); D = f'{R}/{DEFS}/{G}'; OUT = f'{R}/exploratory_context_2026-11-17/origin'; os.makedirs(OUT, exist_ok=True); TAG = '' if len(sys.argv) <= 5 or sys.argv[5] == 'subfamily' else '_letters'
fam = next(r for r in csv.DictReader(open(f'{D}/families.tsv'), delimiter='\t') if r['family'] == F)
ref = next(r['sequence'] for r in csv.DictReader(open(f'{D}/support.tsv'), delimiter='\t') if r['array_id'] + '|' + r['monomer_class'] == fam['representative']); L = len(ref)
# ---- sources
by = collections.defaultdict(list); home = collections.defaultdict(collections.Counter)
for r in csv.DictReader(open(f'{D}/sampled_copies.tsv'), delimiter='\t'):
    if r['family'] == F:
        k_ = r['class_subfamily'] if LEVEL == 'subfamily' else r['class_subfamily'] + '.' + r['letter']; by[k_].append(df.project(ref, r['sequence'])); home[k_][r['array_id']] += 1
src = sorted([v for v in by if len(by[v]) >= MINSRC], key=lambda v: (int(v.split('.')[0][1:]), v)); S = len(src)
if S < 2: sys.exit(f'{F}: fewer than two subfamilies with >= {MINSRC} sampled copies; nothing to paint')
C = np.array([[np.bincount(c[c < 4], minlength=4).argmax() if (c < 4).any() else 4 for c in np.array(by[v]).T] for v in src])
info = np.array([j for j in range(L) if (C[:, j] < 4).all() and len(set(C[:, j].tolist())) > 1]); P = len(info); Ci = C[:, info]
lm, lx, ls, lst = math.log(1 - ERR), math.log(ERR / 3), math.log(SWITCH), math.log(1 - SWITCH)
def paint(row):
    r = row[info]; em = np.where(r[None, :] >= 4, 0.0, np.where(Ci == r[None, :], lm, lx)); sc = em[:, 0].copy(); bp = np.zeros((S, P), np.int16)
    for t in range(1, P):
        b = int(sc.argmax()); stay = sc + lst; jump = sc[b] + ls; bp[:, t] = np.where(stay >= jump, np.arange(S), b); sc = np.maximum(stay, jump) + em[:, t]
    st = np.zeros(P, np.int16); st[-1] = int(sc.argmax())
    for t in range(P - 1, 0, -1): st[t - 1] = bp[st[t], t]
    # merge fragments with too little support: positions inside the fragment where its source differs from the neighbouring source and matches the copy
    while True:
        cuts = [0] + [t for t in range(1, P) if st[t] != st[t - 1]] + [P]
        if len(cuts) <= 2: break
        weak = None
        for a, b in zip(cuts, cuts[1:]):
            s = st[a]; nbrs = {st[a - 1] if a > 0 else s, st[b] if b < P else s} - {s}
            sup = min(int(((Ci[s, a:b] != Ci[o, a:b]) & (r[a:b] == Ci[s, a:b])).sum()) for o in nbrs) if nbrs else MINSUP
            if sup < MINSUP and (weak is None or sup < weak[0]): weak = (sup, a, b)
        if weak is None: break
        _, a, b = weak; st[a:b] = st[a - 1] if a > 0 else st[b]
    return st
# ---- copies of the largest arrays
cls = {(r['array_id'], r['monomer_class']) for r in csv.DictReader(open(f'{D}/classes_families.tsv'), delimiter='\t') if r['family'] == F}; arrs = {a for a, _ in cls}
cop = collections.defaultdict(list)
for d in (f'{R}/out/fClaHyb_{G}_satellites', f'{R}/new03_{G}'):
    with open(d + '/03_monomer_copies.tsv', newline='') as fh:
        rd = csv.reader(fh, delimiter='\t'); h = next(rd); I = {x: h.index(x) for x in ('array_id', 'monomer_class', 'chrom', 'genomic_start_0based', 'best_alignment_identity', 'complete_or_truncated', 'sequence')}
        for r in rd:
            if r[I['array_id']] not in arrs or (r[I['array_id']], r[I['monomer_class']]) not in cls or r[I['complete_or_truncated']] != 'complete': continue
            try:
                if float(r[I['best_alignment_identity']]) < 80: continue
            except ValueError: continue
            cop[r[I['array_id']]].append((int(r[I['genomic_start_0based']]), r[I['chrom']], r[I['sequence']].upper()))
top = sorted(cop, key=lambda a: -len(cop[a]))[:NA]
sys.path.insert(0, r'F:\data\SatChain\figures\paper_figures\code')
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
from matplotlib.backends.backend_pdf import PdfPages
plt.rcParams.update({'font.family': 'Arial', 'font.size': 7, 'pdf.fonttype': 42})
PAL = ['#4E79A7', '#F28E2B', '#59A14F', '#E15759', '#B07AA1', '#76B7B2', '#EDC948', '#9C755F', '#FF9DA7', '#8CD17D', '#86BCB6', '#D37295', '#BAB0AC', '#3B3B3B']
AR = []; CP = []; SW = collections.Counter(); pdf = PdfPages(f'{OUT}/{F}{TAG}_origin.pdf')
print(f'{F}: {S} sources ({", ".join(src)}), {P} informative positions of {L}')
for pn, a in enumerate(top, 1):
    c = sorted(cop[a])[:CAPN]; n = len(c); M = np.array([df.project(ref, x[2]) for x in c]); ST = np.array([paint(m) for m in M])
    # full-length painting: every position takes the source of the nearest informative position
    near = np.abs(np.arange(L)[:, None] - info[None, :]).argmin(1); FULL = ST[:, near]; EXP = C[FULL, np.arange(L)[None, :]]
    diff = (M != EXP) & (M < 4) & (EXP < 4); shared = np.zeros_like(diff)
    for j in np.where(diff.any(0))[0]:
        col = M[:, j]
        for b in range(4):
            w = diff[:, j] & (col == b)
            if w.sum() >= 2: shared[w, j] = True
    single = diff & ~shared; nsw = (ST[:, 1:] != ST[:, :-1]).sum(1); share = np.array([(FULL == s).mean() for s in range(S)])
    for i in range(n):
        for t in np.where(ST[i, 1:] != ST[i, :-1])[0]: SW[(int(info[t]) + 1, int(info[t + 1]) + 1)] += 1
    sig = [tuple(x) for x in ST]; blocks = 1 + sum(1 for i in range(1, n) if sig[i] != sig[i - 1]); dom = int(share.argmax())
    own = np.array([home[v].most_common(1)[0][0] == a for v in src]); foreign = float(share[~own].sum())
    AR.append(dict(family=F, array=a, chrom=c[0][1], start0=c[0][0], end=c[-1][0], copies=n, main_source=src[dom], main_source_share=round(float(share[dom]), 3), share_painted_by_sources_at_home_in_another_array=round(foreign, 3), source_shares=';'.join(f'{src[s]}:{share[s]:.3f}' for s in np.argsort(-share) if share[s] > 0.001),
                   copies_one_source=int((nsw == 0).sum()), copies_mosaic=int((nsw > 0).sum()), mosaic_share=round(float((nsw > 0).mean()), 3), switches_per_copy=round(float(nsw.mean()), 3), painting_blocks=blocks, copies_per_block=round(n / blocks, 1),
                   local_shared_changes_per_copy=round(float(shared.sum(1).mean()), 2), single_changes_per_copy=round(float(single.sum(1).mean()), 3), distinct_local_shared_positions=int(shared.any(0).sum())))
    for i in range(n):
        fr = []; s0 = 0
        for t in range(1, P + 1):
            if t == P or ST[i, t] != ST[i, s0]: fr.append(f'{src[ST[i, s0]]}:{info[s0] + 1}-{info[t - 1] + 1}'); s0 = t
        CP.append((F, a, c[i][1], c[i][0], i + 1, ';'.join(fr), int(nsw[i]), int(shared[i].sum()), int(single[i].sum())))
    r_ = AR[-1]; print(f"  {a} {r_['chrom']} {n} copies: {r_['source_shares']}; from sources at home in another array {foreign:.1%}; mosaic copies {r_['mosaic_share']:.1%}; blocks {blocks} ({r_['copies_per_block']} copies each); local shared {r_['local_shared_changes_per_copy']} and single {r_['single_changes_per_copy']} changes per copy", flush=True)
    # page
    fig = plt.figure(figsize=(11.69, 8.27)); fig.text(0.03, 0.96, f'{F}: origin of the monomer fragments, array on {c[0][1]}', fontsize=16, fontweight='bold', va='center')
    fig.text(0.03, 0.925, f"{a}  {c[0][1]}:{c[0][0]:,}-{c[-1][0]:,}  {n} copies in genome order; main source {src[dom]} ({share[dom]:.0%} of positions); copies made of several sources {r_['mosaic_share']:.1%}; "
             f"{blocks} blocks of consecutive copies with the same painting; per copy: {r_['local_shared_changes_per_copy']} local shared changes, {r_['single_changes_per_copy']} single changes", fontsize=7.8, va='center')
    ax = fig.add_axes([0.07, 0.30, 0.90, 0.56]); ax.imshow(FULL, aspect='auto', interpolation='nearest', cmap=ListedColormap((PAL * 4)[:S]), vmin=-0.5, vmax=S - 0.5, extent=(0.5, L + 0.5, n + 0.5, 0.5), alpha=0.85)
    ys, xs = np.where(shared); ax.plot(xs + 1, ys + 1, ',', color='#111111', alpha=0.9, ms=1)
    ys, xs = np.where(single); ax.plot(xs + 1, ys + 1, '.', color='#FFFFFF', mec='#111111', mew=0.3, ms=2.2)
    ax.set_ylabel('Y AXIS = COPIES in genome order', fontsize=8, fontweight='bold'); ax.tick_params(axis='x', labelbottom=False)
    for j in info: ax.plot([j + 1, j + 1], [n + 0.5, n + 0.5 + n * 0.012], color='#333333', lw=0.5, clip_on=False)
    bt = fig.add_axes([0.07, 0.11, 0.90, 0.15], sharex=ax); bt.bar(np.arange(1, L + 1), shared.mean(0), width=1.0, color='#333333', label='local shared change (>= 2 copies of this array)'); bt.bar(np.arange(1, L + 1), -single.mean(0) * 10, width=1.0, color='#C0392B', label='single change (x 10, drawn downwards)')
    bt.set_xlim(0.5, L + 0.5); bt.set_ylabel('share of copies'); bt.set_xlabel(f'X AXIS = POSITION IN THE MONOMER (1 to {L}); small ticks under the map = the {P} positions that tell the sources apart', fontsize=8, fontweight='bold'); bt.legend(frameon=False, fontsize=6.5, ncol=2, loc='upper right')
    for s_ in ('top', 'right'): bt.spines[s_].set_visible(False)
    fig.legend(handles=[Patch(color=(PAL * 4)[s], label=f'{F}.{src[s]}') for s in range(min(S, 16))] + [Patch(facecolor='#111111', label='black dot: local shared change'), Patch(facecolor='#FFFFFF', edgecolor='#111111', label='white dot: single change')], loc='upper left', bbox_to_anchor=(0.07, 0.905), ncol=min(S + 2, 9), frameon=False, fontsize=7, handlelength=1)
    fig.text(0.97, 0.01, f'{G}; sources = subfamily consensuses of {DEFS}; painting by HMM (error {ERR}, switch {SWITCH}, fragments need >= {MINSUP} supporting positions); code/origin_paint.py, 2026-11-17.', fontsize=5.5, color='#555555', ha='right')
    pdf.savefig(fig)
    if pn == 1: fig.savefig(f'{OUT}/{F}{TAG}_origin_p1.png', dpi=450)
    plt.close(fig)
pdf.close()
def wr(p, rows, head=None):
    with open(p, 'w', newline='\n') as fh:
        fh.write((head or '\t'.join(rows[0])) + '\n'); [fh.write('\t'.join(str(v) for v in (r.values() if isinstance(r, dict) else r)) + '\n') for r in rows]
wr(f'{OUT}/{F}{TAG}_arrays.tsv', AR); wr(f'{OUT}/{F}{TAG}_copies.tsv', CP, 'family\tarray\tchrom\tstart0\torder\tfragments\tswitches\tlocal_shared_changes\tsingle_changes')
wr(f'{OUT}/{F}{TAG}_switch_positions.tsv', [(a, b, v) for (a, b), v in sorted(SW.items())], 'between_position\tand_position\tswitches')
tot = sum(SW.values()); print(f'  switches between sources: {tot}; most frequent intervals: ' + ', '.join(f'{a}-{b}: {v}' for (a, b), v in SW.most_common(6)))
