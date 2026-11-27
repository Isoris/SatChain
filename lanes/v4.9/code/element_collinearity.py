"""element_collinearity.py (2026-11-20, E-element collinearity and divergence analysis; author idea + reviewer text): reconstruct the
relationships between the E elements of a compound first, ignoring the (GT)n tracts between them, then add divergence.
 1. Tokens: ordered element copies, consecutive copies of the same element collapsed into one token with a count (E5 E5 -> E5 x2).
 2. NON-OVERLAPPING module copies: the token string is cut before every occurrence of an ANCHOR element; every element with >= 3
    tokens is tried as anchor and the one giving the most collinear copies (mean pairwise global token-alignment score per token) wins.
    Text before the first anchor = leading fragment (kept as a row, flagged).
 3. Multiple alignment of the copies' token strings: progressive (each copy aligned to the growing profile; match +2 same element,
    mismatch -2, gap -1). Columns = corresponding positions; a gap = element absent in that copy (absent can be a true loss, a copy
    too diverged to join its element, or a missed short copy).
 4. Copy-number table: per module copy, the count of each element (sum of the x N of its tokens).
 5. Divergence between CORRESPONDING copies (same column, two module copies): edit distance of the element DNA (FIRST copy of each
    token, so copy-number differences are not counted as mutations) / length; per pair of module copies the median over shared columns. NEG-: the same element taken from a
    non-corresponding position (other column / other copy).
 Controls: NEG- same tokens in shuffled order (200 shuffles) through the same anchor search -> P of the collinearity score;
 POS- synthetic: 8-token module copied 4 times, 25 % members lost, 30 % copy-number changes.
Inputs compound_elements.py outputs. Outputs extras/ACn_split_check/<array>_collinearity_<start>.png and <array>_collinearity.tsv
usage: element_collinearity.py [array=Mac_SAT01513] [min element copies per compound=15]"""
import sys, csv, random, collections
import numpy as np, edlib
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import io, plot
A = sys.argv[1] if len(sys.argv) > 1 else 'Mac_SAT01513'; MINEL = int(sys.argv[2]) if len(sys.argv) > 2 else 15
TAB = chr(9); V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'; OUT = f'{V9}/extras/ACn_split_check'
MA, MI, GP, NSHUF = 2, -2, -1, 200; rng = random.Random(9)
cop = collections.defaultdict(list)
for r in csv.DictReader(open(f'{OUT}/{A}_element_copies.tsv'), delimiter=TAB): cop[int(r['block'])].append((int(r['start0']), int(r['end']), r['element'], r['sequence_GT_orientation']))
comp = {int(r['block']): r for r in csv.DictReader(open(f'{OUT}/{A}_compound_types.tsv'), delimiter=TAB)}


def tokens(c):
    t = []
    for s0, e0, n, q in sorted(c):
        if t and t[-1]['el'] == n: t[-1]['n'] += 1; t[-1]['seq'] += q; t[-1]['end'] = e0
        else: t.append(dict(el=n, n=1, seq=q, first=q, start=s0, end=e0))
    return t


def nw(a, b):
    """global alignment of two element strings; returns score and aligned index pairs (None = gap)"""
    n, m = len(a), len(b); H = np.zeros((n + 1, m + 1)); H[:, 0] = np.arange(n + 1) * GP; H[0, :] = np.arange(m + 1) * GP
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            H[i, j] = max(H[i - 1, j - 1] + (MA if a[i - 1] == b[j - 1] else MI), H[i - 1, j] + GP, H[i, j - 1] + GP)
    i, j, al = n, m, []
    while i > 0 or j > 0:
        if i > 0 and j > 0 and H[i, j] == H[i - 1, j - 1] + (MA if a[i - 1] == b[j - 1] else MI): al.append((i - 1, j - 1)); i -= 1; j -= 1
        elif i > 0 and H[i, j] == H[i - 1, j] + GP: al.append((i - 1, None)); i -= 1
        else: al.append((None, j - 1)); j -= 1
    return H[n, m], al[::-1]


def cut(x, anchor):
    idx = [k for k, e in enumerate(x) if e == anchor]; parts = []
    if idx[0] > 0: parts.append((0, idx[0], True))
    for a, b in zip(idx, idx[1:] + [len(x)]): parts.append((a, b, False))
    return parts


def collinearity(x):
    """best anchor; score = mean pairwise NW score per token over full module copies (leading fragment excluded)"""
    best = (-1e9, None, None)
    for anc, k in collections.Counter(x).items():
        if k < 3: continue
        parts = [p for p in cut(x, anc) if not p[2]]
        if len(parts) < 3: continue
        sc = [nw(x[a:b], x[c:d])[0] / ((b - a + d - c) / 2) for i, (a, b, _) in enumerate(parts) for (c, d, _) in parts[i + 1:]]
        if np.mean(sc) > best[0]: best = (float(np.mean(sc)), anc, cut(x, anc))
    return best


def msa(seqs):
    """progressive alignment to a profile (column = list of element names seen); returns rows of column indices"""
    order = sorted(range(len(seqs)), key=lambda i: -len(seqs[i])); cols = [[e] for e in seqs[order[0]]]; rows = {order[0]: list(range(len(cols)))}
    for i in order[1:]:
        prof = [collections.Counter(c).most_common(1)[0][0] for c in cols]; _, al = nw(prof, seqs[i]); new = []; ins = 0; mapping = {}
        newcols = []; colmap = {}
        for p, q in al:
            if p is not None: colmap[p] = len(newcols); newcols.append(cols[p] + ([seqs[i][q]] if q is not None else []))
            else: newcols.append([seqs[i][q]])
            if q is not None: mapping[q] = len(newcols) - 1
        for r in rows: rows[r] = [colmap[c] for c in rows[r]]
        cols = newcols; rows[i] = [mapping[q] for q in range(len(seqs[i]))]
    return rows, len(cols)


def div(a, b): return 100 * edlib.align(a, b, mode='NW')['editDistance'] / max(len(a), len(b))


# POS- synthetic
mod = [f'P{k}' for k in range(1, 9)]; syn = []
for _ in range(4):
    for m in mod:
        if rng.random() > 0.25: syn += [m] * (2 if rng.random() < 0.3 else 1)
syn_t = [e for k, e in enumerate(syn) if k == 0 or syn[k - 1] != e]; syn_s = collinearity(syn_t)[0]
syn_null = [collinearity(rng.sample(syn_t, len(syn_t)))[0] for _ in range(NSHUF)]
print(f'POS- synthetic: collinearity {syn_s:.2f} vs shuffled median {np.median(syn_null):.2f}, P {(1 + sum(v >= syn_s for v in syn_null)) / (NSHUF + 1):.3f}')
plt = plot.setup(); summ = []
for b, c in sorted(cop.items()):
    if len(c) < MINEL or b not in comp: continue
    t = tokens(c); x = [z['el'] for z in t]; s0, e0 = int(comp[b]['start0']), int(comp[b]['end'])
    score, anc, parts = collinearity(x)
    if anc is None: print(f'compound {s0:,}: fewer than 3 module copies under any anchor (tokens {len(x)})'); continue
    null = [collinearity(rng.sample(x, len(x)))[0] for _ in range(NSHUF)]; P = (1 + sum(v >= score for v in null)) / (NSHUF + 1)
    seqs = [x[a:b2] for a, b2, _ in parts]; rows, ncol = msa(seqs)
    els = sorted(set(x), key=lambda e: int(e[1:])); cn = np.array([[sum(t[a + k]['n'] for k in range(b2 - a) if t[a + k]['el'] == e) for e in els] for a, b2, _ in parts])
    # divergence between corresponding copies
    R = len(parts); D = np.full((R, R), np.nan); corr, noncorr = [], []
    cell = {}
    for r, (a, b2, _) in enumerate(parts):
        for k, col in enumerate(rows[r]): cell[(r, col)] = t[a + k]
    for r1 in range(R):
        for r2 in range(r1 + 1, R):
            v = [div(cell[(r1, cc)]['first'], cell[(r2, cc)]['first']) for cc in range(ncol) if (r1, cc) in cell and (r2, cc) in cell and cell[(r1, cc)]['el'] == cell[(r2, cc)]['el']]
            if v: D[r1, r2] = D[r2, r1] = np.median(v); corr += v
    for (r1, c1), z1 in cell.items():
        for (r2, c2), z2 in cell.items():
            if (r1, c1) < (r2, c2) and z1['el'] == z2['el'] and c1 != c2: noncorr.append(div(z1['first'], z2['first']))
    print(f'compound {s0:,}-{e0:,}: anchor {anc}, {R} module copies ({sum(p[2] for p in parts)} leading fragment); collinearity {score:.2f} vs shuffled {np.median(null):.2f} (P {P:.3f}); corresponding-copy divergence median {np.median(corr) if corr else float("nan"):.1f} % (n {len(corr)}) vs non-corresponding {np.median(noncorr) if noncorr else float("nan"):.1f} % (n {len(noncorr)})')
    summ.append((b, s0, e0, anc, R, round(score, 2), round(float(np.median(null)), 2), round(P, 4), round(float(np.median(corr)), 1) if corr else '', len(corr), round(float(np.median(noncorr)), 1) if noncorr else '', len(noncorr)))
    # figure
    pal = plt.cm.tab10.colors; EC = {e: pal[k % 10] for k, e in enumerate(els)}
    fig = plt.figure(figsize=(11.69, 8.27)); gs = fig.add_gridspec(2, 3, left=0.15, width_ratios=[2.4, 1, 1], height_ratios=[1.2, 1], hspace=0.45, wspace=0.35)
    ax = fig.add_subplot(gs[0, :])
    for r, (a, b2, lead) in enumerate(parts):
        for k, col in enumerate(rows[r]):
            z = t[a + k]; ax.add_patch(plt.Rectangle((col + 0.04, r + 0.08), 0.92, 0.84, color=EC[z['el']], lw=0))
            ax.text(col + 0.5, r + 0.5, z['el'] + (f"\nx{z['n']}" if z['n'] > 1 else ''), ha='center', va='center', fontsize=6.5, color='white')
        for col in set(range(ncol)) - set(rows[r]): ax.add_patch(plt.Rectangle((col + 0.04, r + 0.08), 0.92, 0.84, fill=False, ec='#AAA', ls='--', lw=0.5))
    ax.set_xlim(0, ncol); ax.set_ylim(R, 0); ax.set_xticks([])
    ax.set_yticks([r + 0.5 for r in range(R)]); ax.set_yticklabels([('leading fragment ' if lead else 'module copy ') + f"{t[a]['start'] / 1e3:.2f}-{t[b2 - 1]['end'] / 1e3:.2f} kb" for a, b2, lead in parts], fontsize=7)
    ax.set_title(f'A  Multiple alignment of the module copies by element order (cut before each {anc}; (GT)n tracts ignored; dashed = absent in that copy; xN = N consecutive copies)', loc='left', fontsize=8.5, fontweight='bold')
    bx = fig.add_subplot(gs[1, 0]); bx.imshow(cn, cmap='Greys', aspect='auto', vmin=0, vmax=max(1, cn.max()) * 1.6)
    for i in range(cn.shape[0]):
        for j in range(cn.shape[1]): bx.text(j, i, str(cn[i, j]), ha='center', va='center', fontsize=7)
    bx.set_xticks(range(len(els))); bx.set_xticklabels(els, fontsize=7); bx.set_yticks(range(R)); bx.set_yticklabels([f"{t[a]['start'] / 1e3:.2f} kb" for a, b2, _ in parts], fontsize=7)
    bx.set_title('B  Copies of each element per module copy', loc='left', fontsize=8.5, fontweight='bold')
    cx = fig.add_subplot(gs[1, 1]); im = cx.imshow(D, cmap='viridis_r', vmin=0, vmax=max(10, np.nanmax(D) if np.isfinite(D).any() else 10))
    for i in range(R):
        for j in range(R):
            if np.isfinite(D[i, j]): cx.text(j, i, f'{D[i, j]:.0f}', ha='center', va='center', fontsize=6.5, color='white' if D[i, j] > 5 else 'black')
    lab = [f"{t[a]['start'] / 1e3:.1f}" for a, b2, _ in parts]; cx.set_xticks(range(R)); cx.set_yticks(range(R)); cx.set_xticklabels(lab, fontsize=6, rotation=90); cx.set_yticklabels(lab, fontsize=6)
    cx.set_title('C  Divergence between corresponding\nelement copies (% , median)', loc='left', fontsize=8.5, fontweight='bold')
    dx = fig.add_subplot(gs[1, 2]); dx.hist(null, bins=15, color='#1F4E79', alpha=0.8, label='NEG- shuffled order')
    dx.axvline(score, color='#C2410C', lw=1.5, label=f'this compound (P = {P:.3f})'); dx.axvline(syn_s, color='#2E8B57', ls='--', lw=1.2, label='POS- synthetic module')
    dx.legend(fontsize=6.3, frameon=False); dx.set_xlabel('collinearity of module copies', fontsize=7); dx.set_title('D  Order test, controls', loc='left', fontsize=8.5, fontweight='bold')
    fig.text(0.02, 0.015, f'Corresponding copies differ by {np.median(corr) if corr else float("nan"):.1f} % (median, n {len(corr)}); NEG- same element at non-corresponding positions: {np.median(noncorr) if noncorr else float("nan"):.1f} % (n {len(noncorr)}).', fontsize=7.5)
    fig.suptitle(f'{A}, compound {s0:,}-{e0:,}: E-element collinearity and divergence', fontsize=10.5, fontweight='bold', x=0.02, ha='left')
    plot.provenance(fig, f'elements = compound_elements.py; anchor search over elements with >= 3 tokens; progressive token alignment (match +{MA}, mismatch {MI}, gap {GP}); {NSHUF} shuffles; code/element_collinearity.py, 2026-11-20. Prototype.')
    fig.savefig(f'{OUT}/{A}_collinearity_{s0}.png', dpi=plot.DPI); plt.close(fig)
io.write_table(f'{OUT}/{A}_collinearity.tsv', summ, TAB.join(['block', 'start0', 'end', 'anchor', 'module_copies', 'collinearity', 'shuffled_median', 'P', 'corresponding_divergence_median_pct', 'n_corresponding', 'noncorresponding_divergence_median_pct', 'n_noncorresponding']))
