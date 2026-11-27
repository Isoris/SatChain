"""module_order.py (2026-11-20, prototype of the author's idea): find larger copied blocks (MODULES) inside a compound from
  (a) the duplication trace: DNA self-dotplot (k-mer matches, both strands; k-mers that are mostly GT/AC are skipped so the (GT)n
      background does not fill the plot), and
  (b) the relative ORDER of the elements: the compound is written as its ordered element string, consecutive copies of the same
      element collapsed into one token (E3 E3 E3 -> E3, a nested small tandem); the string is aligned to itself (Smith-Waterman,
      main diagonal excluded) with gaps allowed, so a module that lost some members in later copies still aligns.
Decisive test (copied block versus the same interruptions forming again and again): slot = element + the (GT)n tract after it;
a slot must be more like its partner at the same module position than like copies of the same element elsewhere (shared variants
and tract lengths travel with the copied block). Note: consecutive copies of one element are collapsed, so a pure E1-(GT)n tandem
has ~1 token and is a nested minisatellite, not tested here.
Controls (author rule): NEG- the same tokens in shuffled order (200 shuffles) -> empirical P of the order score; NEG- DNA pieces at
random offsets of the same compound; POS- synthetic: a module of 8 tokens copied 4 times with 25 % of members lost per copy.
Input: compound_elements.py outputs. Outputs extras/ACn_split_check/<array>_modules.tsv and <array>_module_<start>.png per compound
with >= MINEL element copies. usage: module_order.py [array=Mac_SAT01513] [min element copies=15]"""
import sys, csv, random, collections
import numpy as np, edlib
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import io, plot, seq as sq
A = sys.argv[1] if len(sys.argv) > 1 else 'Mac_SAT01513'; MINEL = int(sys.argv[2]) if len(sys.argv) > 2 else 15
G = A.split('_')[0]; TAB = chr(9); V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'; OUT = f'{V9}/extras/ACn_split_check'
K = 14; MA, MI, GP = 2, -2, -1; NSHUF = 200; rng = random.Random(3)
CH = [r for r in csv.DictReader(open(f'{V9}/run/cat59/59_catalogue_{G}.tsv'), delimiter=TAB) if r['array_id'] == A][0]['chrom']
fa = io.Fasta(f'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa')
cop = collections.defaultdict(list)
for r in csv.DictReader(open(f'{OUT}/{A}_element_copies.tsv'), delimiter=TAB): cop[int(r['block'])].append((int(r['start0']), int(r['end']), r['element']))
comp = {int(r['block']): r for r in csv.DictReader(open(f'{OUT}/{A}_compound_types.tsv'), delimiter=TAB)}


def collapse(c):
    """ordered element copies -> tokens (consecutive same element merged); keeps start/end and member count"""
    t = []
    for s0, e0, n in sorted(c):
        if t and t[-1][2] == n: t[-1][1] = e0; t[-1][3] += 1
        else: t.append([s0, e0, n, 1])
    return t


def sw(x):
    """best local self-alignment of token list x off the main diagonal; returns score and aligned index pairs"""
    n = len(x); H = np.zeros((n + 1, n + 1)); P = np.zeros((n + 1, n + 1), np.int8)
    for i in range(1, n + 1):
        for j in range(i + 1, n + 1):                                   # upper triangle only (j > i): copy 1 before copy 2
            d = H[i - 1, j - 1] + (MA if x[i - 1] == x[j - 1] else MI); u = H[i - 1, j] + GP; l = H[i, j - 1] + GP
            m = max(0, d, u, l); H[i, j] = m; P[i, j] = 0 if m == 0 else 1 if m == d else 2 if m == u else 3
    i, j = np.unravel_index(np.argmax(H), H.shape); best = H[i, j]; pairs = []
    while i > 0 and j > 0 and P[i, j]:
        if P[i, j] == 1: pairs.append((i - 1, j - 1)); i -= 1; j -= 1
        elif P[i, j] == 2: i -= 1
        else: j -= 1
    return float(best), pairs[::-1]


def gtrich(k): return sum(1 for a in range(len(k) - 1) if k[a:a + 2] in ('GT', 'TG', 'AC', 'CA')) / (len(k) - 1) >= 0.7


def dotplot(s):
    idx = collections.defaultdict(list)
    for i in range(len(s) - K + 1):
        k = s[i:i + K]
        if not gtrich(k): idx[k].append(i)
    fw, rv = [], []
    for k, v in idx.items():
        if len(v) > 1:
            for a in v:
                for b in v:
                    if a != b: fw.append((a, b))
    rc = sq.rc(s); L = len(s)
    for i in range(len(rc) - K + 1):
        k = rc[i:i + K]
        if k in idx:
            for a in idx[k]: rv.append((a, L - K - i))
    return fw, rv


def ident(a, b): return 100 * (1 - edlib.align(a, b, mode='NW')['editDistance'] / max(len(a), len(b)))


rows = []; plt = plot.setup()
# POS- synthetic order control
mod = ['P1', 'P2', 'P3', 'P4', 'P5', 'P6', 'P7', 'P8']; syn = []
for _ in range(4): syn += [m for m in mod if rng.random() > 0.25]
syn_score = sw(syn)[0]; syn_null = [sw(rng.sample(syn, len(syn)))[0] for _ in range(NSHUF)]
print(f'POS- synthetic module (8 tokens x4, 25 % lost): score {syn_score}, shuffled median {np.median(syn_null)}, P {np.mean([x >= syn_score for x in syn_null]):.3f}')
for b, c in sorted(cop.items()):
    if len(c) < MINEL or b not in comp: continue
    t = collapse(c); x = [z[2] for z in t]; s0, e0 = int(comp[b]['start0']), int(comp[b]['end']); s = fa.get(CH, s0, e0).upper()
    score, pairs = sw(x); null = [sw(rng.sample(x, len(x)))[0] for _ in range(NSHUF)]; P = (1 + sum(v >= score for v in null)) / (NSHUF + 1)
    # module copies = the two aligned token ranges; DNA test
    i0, i1 = pairs[0][0], pairs[-1][0]; j0, j1 = pairs[0][1], pairs[-1][1]
    m1 = (t[i0][0] - s0, t[i1][1] - s0); m2 = (t[j0][0] - s0, t[j1][1] - s0)
    # slot test: slot = a token plus the (GT)n tract after it (up to the next token). Aligned partners (same module position) versus
    # NEG- copies of the same element at a non-aligned position. Overlapping module ranges (a tandem aligns copies 1-3 with 2-4) do not
    # matter here: each comparison is between two different slots.
    slot = lambda k: s[t[k][0] - s0:(t[k + 1][0] - s0) if k + 1 < len(t) else (t[k][1] - s0)]
    al = {i: j for i, j in pairs}; same = [(i, j) for i, j in pairs if x[i] == x[j]]
    obs = [ident(slot(i), slot(j)) for i, j in same]; mid = float(np.median(obs)) if obs else float('nan')
    off = []; diffs = []
    for _ in range(200):
        cur = []
        for i, j in same:
            cand = [m for m in range(len(x)) if x[m] == x[i] and m not in (i, j) and al.get(m) != j and al.get(i) != m]
            if cand: cur.append(ident(slot(i), slot(rng.choice(cand))))
        if cur: off.extend(cur); diffs.append(np.median(cur))
    Pdna = (1 + sum(v >= mid for v in diffs)) / (len(diffs) + 1) if diffs else float('nan')
    lost1 = len(range(i0, i1 + 1)) - len(pairs); lost2 = len(range(j0, j1 + 1)) - len(pairs)
    rows.append((b, s0, e0, len(c), len(x), score, round(float(np.median(null)), 1), round(P, 4), ' '.join(x[i0:i1 + 1]), ' '.join(x[j0:j1 + 1]), len(pairs), lost1, lost2,
                 f'{s0 + m1[0]}-{s0 + m1[1]}', f'{s0 + m2[0]}-{s0 + m2[1]}', round(mid, 1), round(float(np.median(off)), 1) if off else '', round(Pdna, 4), len(same)))
    offm = float(np.median(off)) if off else float('nan')
    print(f'compound {s0:,}-{e0:,}: {len(c)} copies, {len(x)} tokens; order score {score} vs shuffled {np.median(null):.1f} (P {P:.3f}); module copies {m1} / {m2}; slot identity aligned {mid:.1f} vs same element elsewhere {offm:.1f} (P {Pdna:.3f}, {len(same)} pairs)')
    # figure
    fw, rv = dotplot(s); els = sorted({z[2] for z in c}, key=lambda e: int(e[1:])); pal = plt.cm.tab10.colors; EC = {e: pal[k % 10] for k, e in enumerate(els)}
    fig = plt.figure(figsize=(11.69, 8.27)); gs = fig.add_gridspec(3, 2, width_ratios=[1, 1.2], height_ratios=[0.12, 1, 0.55], hspace=0.35, wspace=0.25)
    ax = fig.add_subplot(gs[1, 0]); tr = fig.add_subplot(gs[0, 0], sharex=ax)
    if fw: ax.scatter(*zip(*fw), s=0.3, color='#1F4E79', lw=0, label='same strand')
    if rv: ax.scatter(*zip(*rv), s=0.3, color='#C2410C', lw=0, label='opposite strand')
    ax.plot([0, len(s)], [0, len(s)], color='#999', lw=0.5); ax.set_xlim(0, len(s)); ax.set_ylim(len(s), 0)
    for (a, b_) in (m1, m2): ax.axvspan(a, b_, color='#E0A100', alpha=0.12, lw=0)
    ax.set_xlabel('position in the compound (bp)', fontsize=8); ax.set_ylabel('position in the compound (bp)', fontsize=8)
    ax.legend(markerscale=12, fontsize=7, frameon=False, loc='lower left', title=f'shared {K}-mers (mostly-GT k-mers skipped)', title_fontsize=7)
    ax.set_title('A  Duplication trace: DNA self-dotplot\n(lines off the diagonal = copied blocks; yellow = the two aligned module copies)', loc='left', fontsize=8.5, fontweight='bold')
    for s_, e_, n in c: tr.add_patch(plt.Rectangle((s_ - s0, 0), max(3, e_ - s_), 1, color=EC[n], lw=0))
    tr.set_ylim(0, 1); tr.axis('off')
    bx = fig.add_subplot(gs[1, 1]); slots = pairs
    for r_, (rng_, lab) in enumerate((((i0, i1), 'module copy 1'), ((j0, j1), 'module copy 2'))):
        col = 0; pi = 0; seq_ = list(range(rng_[0], rng_[1] + 1)); al = [p[r_] for p in pairs]
        # draw aligned layout: walk the alignment, gaps where a token has no partner
        x1 = list(range(i0, i1 + 1)); x2 = list(range(j0, j1 + 1)); cols = []; a_ = b_ = 0; P1 = [p[0] for p in pairs]; P2 = [p[1] for p in pairs]
        ia, ib = 0, 0; lay1, lay2 = [], []
        while ia < len(x1) or ib < len(x2):
            if ia < len(x1) and ib < len(x2) and (x1[ia], x2[ib]) in pairs: lay1.append(x1[ia]); lay2.append(x2[ib]); ia += 1; ib += 1
            elif ia < len(x1) and x1[ia] not in P1: lay1.append(x1[ia]); lay2.append(None); ia += 1
            elif ib < len(x2) and x2[ib] not in P2: lay1.append(None); lay2.append(x2[ib]); ib += 1
            else:
                if ia < len(x1): lay1.append(x1[ia]); lay2.append(None); ia += 1
                if ib < len(x2): lay1.append(None); lay2.append(x2[ib]); ib += 1
        break
    for row, lay in enumerate((lay1, lay2)):
        for k_, ti in enumerate(lay):
            if ti is None: bx.add_patch(plt.Rectangle((k_ + 0.05, row + 0.1), 0.9, 0.8, fill=False, ec='#999', ls='--', lw=0.6)); continue
            n = t[ti][2]; bx.add_patch(plt.Rectangle((k_ + 0.05, row + 0.1), 0.9, 0.8, color=EC[n], lw=0))
            bx.text(k_ + 0.5, row + 0.5, n + (f'\nx{t[ti][3]}' if t[ti][3] > 1 else ''), ha='center', va='center', fontsize=6.5, color='white')
    bx.set_xlim(0, max(len(lay1), 1)); bx.set_ylim(2, 0); bx.set_yticks([0.5, 1.5]); bx.set_yticklabels([f'module copy 1\n{s0 + m1[0]:,}-{s0 + m1[1]:,}', f'module copy 2\n{s0 + m2[0]:,}-{s0 + m2[1]:,}'], fontsize=7); bx.set_xticks([])
    bx.set_title(f'B  Relative order: the element string aligned to itself\n(dashed box = member lost in that copy; xN = N consecutive copies)', loc='left', fontsize=8.5, fontweight='bold')
    cx = fig.add_subplot(gs[2, 0]); cx.hist(null, bins=20, color='#1F4E79', alpha=0.8, label='NEG- same elements, shuffled order')
    cx.axvline(score, color='#C2410C', lw=1.5, label=f'this compound ({score:.0f}; P = {P:.3f})'); cx.axvline(syn_score, color='#2E8B57', lw=1.2, ls='--', label=f'POS- synthetic module, 25 % lost ({syn_score:.0f})')
    cx.set_xlabel('order score (best self-alignment of the element string)', fontsize=7.5); cx.legend(fontsize=6.5, frameon=False); cx.set_title('C  Order test with controls', loc='left', fontsize=8.5, fontweight='bold')
    dx = fig.add_subplot(gs[2, 1]); dx.hist(off, bins=20, color='#1F4E79', alpha=0.8, label='NEG- slot vs a copy of the same element at another position')
    dx.hist(obs, bins=20, color='#C2410C', alpha=0.6, label='slot vs its partner at the same module position')
    dx.axvline(mid, color='#C2410C', lw=1.5, label=f'median, same module position ({mid:.1f} %; P = {Pdna:.3f})')
    dx.set_xlabel('DNA identity of slots (element + following (GT)n tract), %', fontsize=7.5); dx.legend(fontsize=6.5, frameon=False); dx.set_title('D  Decisive test: is a member more like its partner in the other copy?', loc='left', fontsize=8.5, fontweight='bold')
    fig.legend(handles=[plt.matplotlib.patches.Patch(color=EC[e], label=e) for e in els], loc='upper right', ncol=min(len(els), 9), fontsize=7, frameon=False, title='elements (top strip of A; boxes of B)', title_fontsize=7)
    fig.suptitle(f'{A}, compound {CH} {s0:,}-{e0:,} ({e0 - s0} bp): is a larger block copied?', fontsize=10.5, fontweight='bold', x=0.02, ha='left')
    plot.provenance(fig, f'elements = compound_elements.py; order = Smith-Waterman on collapsed element tokens (match +{MA}, mismatch {MI}, gap {GP}), {NSHUF} shuffles; code/module_order.py, 2026-11-20. Prototype.')
    fig.savefig(f'{OUT}/{A}_module_{s0}.png', dpi=plot.DPI); plt.close(fig)
io.write_table(f'{OUT}/{A}_modules.tsv', rows, TAB.join(['block', 'start0', 'end', 'element_copies', 'tokens', 'order_score', 'shuffled_median', 'P_order', 'module_copy1_tokens', 'module_copy2_tokens', 'aligned_tokens', 'lost_in_copy1', 'lost_in_copy2', 'copy1', 'copy2', 'slot_identity_aligned_median_pct', 'slot_identity_nonaligned_median_pct', 'P_slot', 'aligned_same_element_pairs']))
