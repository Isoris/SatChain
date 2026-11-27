"""array_versions.py (2026-11-17, exploratory): the level above the monomer, read from positions.
For the largest arrays of a family:
  1. VERSIONS of the monomer, defined inside the array from its own copies (no outside reference list): the copies (complete, step-03
     identity >= 80, genome order) are projected onto the family representative; the array's variable positions = second base in
     >= MINF of its copies and gaps < 20 %; a copy's haplotype = its bases at those positions. Haplotypes carried by >= MINV of the
     copies are versions (A, B, C ... by size); every other copy joins the version it differs least from when that is <= MAXD of the
     compared positions, else it is 'x' (unplaced).
  2. The array as a STRING of versions in genome order.
  3. MOTIFS = higher-order units: (a) for every lag k, how often the copy k places further on is the same version, against chance
     (sum of squared version shares) and against the shuffled string; the period = the lag with the highest excess; (b) tandem motifs: a
     word of 2..MAXM versions (not a single repeated letter) repeated head to tail >= 3 times; share of the array covered by them.
  4. Versions compared BETWEEN arrays through their full-length consensus (share of identical positions); versions >= SAME identical
     are the same version in two arrays, and motifs are then written in a common alphabet to see whether whole units are shared.
Outputs exploratory_context_2026-11-17/versions/<family>_{arrays,versions,motifs,shared_versions}.tsv, <family>_versions.pdf (one page
per array; strings and names as selectable text), <family>_versions_p1.png
usage: array_versions.py <G> <family> [n arrays=8] [definitions folder=denovo_final_2026-11-17b]"""
import sys, os, csv, collections
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import denovo_final as df
csv.field_size_limit(1 << 30)
G, F = sys.argv[1:3]; NA = int(sys.argv[3]) if len(sys.argv) > 3 else 8; DEFS = sys.argv[4] if len(sys.argv) > 4 else 'denovo_final_2026-11-17b'
MINF = 0.05; MINV = 0.02; MAXD = 0.15; MAXM = 14; SAME = 0.985; CAPN = 2500; MINCOP = 60; ABC = 'ABCDEFGHIJKLMNOPQRSTUVW'
R = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); D = f'{R}/{DEFS}/{G}'; OUT = f'{R}/exploratory_context_2026-11-17/versions'; os.makedirs(OUT, exist_ok=True)
fam = next(r for r in csv.DictReader(open(f'{D}/families.tsv'), delimiter='\t') if r['family'] == F)
ref = next(r['sequence'] for r in csv.DictReader(open(f'{D}/support.tsv'), delimiter='\t') if r['array_id'] + '|' + r['monomer_class'] == fam['representative']); L = len(ref)
cls = {(r['array_id'], r['monomer_class']): r['letter'] for r in csv.DictReader(open(f'{D}/classes_families.tsv'), delimiter='\t') if r['family'] == F}; arrs = {a for a, _ in cls}
cop = collections.defaultdict(list)
for d in (f'{R}/out/fClaHyb_{G}_satellites', f'{R}/new03_{G}'):
    with open(d + '/03_monomer_copies.tsv', newline='') as fh:
        rd = csv.reader(fh, delimiter='\t'); h = next(rd); I = {x: h.index(x) for x in ('array_id', 'monomer_class', 'chrom', 'genomic_start_0based', 'best_alignment_identity', 'complete_or_truncated', 'sequence')}
        for r in rd:
            if r[I['array_id']] not in arrs or (r[I['array_id']], r[I['monomer_class']]) not in cls or r[I['complete_or_truncated']] != 'complete': continue
            try:
                if float(r[I['best_alignment_identity']]) < 80: continue
            except ValueError: continue
            cop[r[I['array_id']]].append((int(r[I['genomic_start_0based']]), r[I['chrom']], r[I['sequence']].upper(), cls[(r[I['array_id']], r[I['monomer_class']])]))
top = [a for a in sorted(cop, key=lambda a: -len(cop[a])) if len(cop[a]) >= MINCOP][:NA]; rng = np.random.default_rng(2)
def tandem(s):
    """tandem motifs: word of 2..MAXM letters, not one repeated letter, no 'x', repeated >= 3 times head to tail; greedy, longest cover first"""
    n = len(s); hits = []
    for m in range(2, MAXM + 1):
        i = 0
        while i + 3 * m <= n:
            w = s[i:i + m]
            if 'x' in w or len(set(w)) == 1 or any(w == w[:d] * (m // d) for d in range(1, m) if m % d == 0): i += 1; continue
            r_ = 1
            while s[i + r_ * m:i + (r_ + 1) * m] == w: r_ += 1
            if r_ >= 3: hits.append((i, m, r_, w)); i += r_ * m
            else: i += 1
    hits.sort(key=lambda h_: -h_[1] * h_[2]); cov = np.zeros(n, bool); keep = []
    for i, m, r_, w in hits:
        if not cov[i:i + m * r_].any(): cov[i:i + m * r_] = True; keep.append((i, m, r_, w))
    return keep, float(cov.mean())
AR = []; VR = []; MO = []; CONS = {}; STR = {}; pages = []
for a in top:
    c = sorted(cop[a])[:CAPN]; n = len(c); M = np.array([df.project(ref, x[2]) for x in c]); pos = []
    for j in range(L):
        col = M[:, j]; ok = col < 4
        if ok.mean() < 0.8: continue
        cnt = np.sort(np.bincount(col[ok], minlength=4))
        if cnt[-2] >= MINF * ok.sum(): pos.append(j)
    pos = np.array(pos, int)
    if len(pos) == 0: lab = np.zeros(n, int); vers = [np.zeros(0, np.int8)]
    else:
        H = M[:, pos]; hc = collections.Counter(tuple(x) for x in H if (x < 4).all()); vers = [np.array(k, np.int8) for k, v in hc.most_common() if v >= MINV * n][:len(ABC)]
        if not vers: vers = [np.array(hc.most_common(1)[0][0], np.int8)]
        V = np.array(vers); lab = np.full(n, -1)
        for i in range(n):
            ok = H[i] < 4
            if ok.sum() < 0.5 * len(pos): continue
            d = ((V != H[i]) & ok).sum(1) / ok.sum(); b = int(d.argmin())
            if d[b] <= MAXD: lab[i] = b
    s = ''.join(ABC[x] if x >= 0 else 'x' for x in lab); STR[a] = s; sh = collections.Counter(s); chance = sum((v / n) ** 2 for v in sh.values())
    lagr = {}
    for k in range(1, min(61, n // 4)):
        x = np.frombuffer(s.encode(), dtype='S1'); o = float((x[:-k] == x[k:]).mean()); lagr[k] = o
    per = max((k for k in lagr if k >= 2), key=lambda k: lagr[k], default=0)
    shuf = []
    for _ in range(100):
        x = rng.permutation(np.frombuffer(s.encode(), dtype='S1')); shuf.append(max(float((x[:-k] == x[k:]).mean()) for k in range(2, min(61, n // 4))))
    mot, cov = tandem(s); wc = collections.Counter(); wbp = collections.Counter()
    for i, m, r_, w in mot:
        rot = min(w[j:] + w[:j] for j in range(m)); wc[rot] += 1; wbp[rot] += m * r_
    for i, lbl in enumerate(vers):
        Cv = np.array([np.bincount(col[col < 4], minlength=4).argmax() if (col < 4).any() else 4 for col in M[lab == i].T]) if (lab == i).any() else np.full(L, 4)
        CONS[(a, ABC[i])] = Cv; letters = collections.Counter(c[j][3] for j in np.where(lab == i)[0])
        VR.append(dict(family=F, array=a, chrom=c[0][1], version=ABC[i], copies=int((lab == i).sum()), share=round(float((lab == i).mean()), 3), differs_from_A_at=int(((CONS[(a, 'A')] != Cv) & (Cv < 4) & (CONS[(a, 'A')] < 4)).sum()) if i else 0,
                       positions_differing_from_A=';'.join(str(int(p) + 1) for p in np.where((CONS[(a, 'A')] != Cv) & (Cv < 4) & (CONS[(a, 'A')] < 4))[0][:40]) if i else '', letters_of_the_copies=';'.join(f'{k.split(".", 1)[1]}:{v}' for k, v in letters.most_common(3))))
    for w, v in wc.most_common(8): MO.append(dict(family=F, array=a, chrom=c[0][1], motif=w, motif_length=len(w), tandem_stretches=v, copies_covered=wbp[w], share_of_array=round(wbp[w] / n, 3)))
    AR.append(dict(family=F, array=a, chrom=c[0][1], start0=c[0][0], end=c[-1][0], copies=n, variable_positions=len(pos), versions=len(vers), unplaced_share=round(sh.get('x', 0) / n, 3), largest_version_share=round(max(v for k, v in sh.items() if k != 'x') / n if any(k != 'x' for k in sh) else 0, 3),
                   same_version_next_copy=round(lagr.get(1, float('nan')), 3), chance=round(chance, 3), period=per, same_version_at_period=round(lagr.get(per, float('nan')), 3), shuffled_best_95pct=round(float(np.percentile(shuf, 95)), 3),
                   periodic='yes' if per and lagr[per] > np.percentile(shuf, 95) + 0.05 else 'no', share_in_tandem_motifs=round(cov, 3), top_motifs=';'.join(f'{w}x{wbp[w] // len(w)}' for w, _ in wc.most_common(4)) or 'none'))
    r_ = AR[-1]; print(f"{a} {r_['chrom']} {n} copies: {len(vers)} versions (largest {r_['largest_version_share']:.0%}, unplaced {r_['unplaced_share']:.0%}); same version {per} copies on: {r_['same_version_at_period']} (next copy {r_['same_version_next_copy']}, chance {r_['chance']}, shuffled 95 % {r_['shuffled_best_95pct']}) periodic {r_['periodic']}; in tandem motifs {cov:.0%}: {r_['top_motifs']}", flush=True)
    pages.append((a, c, s, lagr, per, mot, pos, vers, lab, r_))
# versions shared between arrays
keys = list(CONS); SH = []; link = {k: k for k in keys}
for i, k1 in enumerate(keys):
    for k2 in keys[i + 1:]:
        if k1[0] == k2[0]: continue
        ok = (CONS[k1] < 4) & (CONS[k2] < 4); idn = float((CONS[k1][ok] == CONS[k2][ok]).mean()) if ok.sum() > 0.8 * L else 0
        if idn >= SAME: SH.append(dict(family=F, array_1=k1[0], version_1=k1[1], array_2=k2[0], version_2=k2[1], identity=round(idn, 4), differing_positions=int((CONS[k1][ok] != CONS[k2][ok]).sum())))
def wr(p, rows, head):
    with open(p, 'w', newline='\n') as fh:
        fh.write('\t'.join(rows[0]) + '\n' if rows else head + '\n'); [fh.write('\t'.join(str(v) for v in r.values()) + '\n') for r in rows]
wr(f'{OUT}/{F}_arrays.tsv', AR, 'family'); wr(f'{OUT}/{F}_versions.tsv', VR, 'family'); wr(f'{OUT}/{F}_motifs.tsv', MO, 'family\tarray\tchrom\tmotif'); wr(f'{OUT}/{F}_shared_versions.tsv', SH, 'family\tarray_1\tversion_1\tarray_2\tversion_2\tidentity\tdiffering_positions')
with open(f'{OUT}/{F}_strings.tsv', 'w', newline='\n') as fh:
    fh.write('array\tstring_in_genome_order\n'); [fh.write(f'{a}\t{s}\n') for a, s in STR.items()]
pa = collections.Counter((x['array_1'], x['array_2']) for x in SH); print(f'versions shared between arrays (consensus >= {SAME:.1%} identical): {len(SH)} pairs; array pairs sharing most: ' + ', '.join(f'{a}-{b}: {v}' for (a, b), v in pa.most_common(5)))
# ---------------- gallery
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Patch
plt.rcParams.update({'font.family': 'Arial', 'font.size': 7, 'pdf.fonttype': 42, 'axes.spines.top': False, 'axes.spines.right': False})
PAL = ['#4E79A7', '#F28E2B', '#59A14F', '#E15759', '#B07AA1', '#76B7B2', '#EDC948', '#9C755F', '#FF9DA7', '#8CD17D', '#86BCB6', '#D37295', '#3B3B3B', '#A0CBE8', '#FFBE7D', '#8C6D31', '#BAB0AC'] * 2
sys.path.insert(0, r'F:\data\SatChain\figures\paper_figures\code'); import satellite_style as ST; NUC = [ST.NUC[x] for x in 'ACGT'] + ['#E9EBEE']
with PdfPages(f'{OUT}/{F}_versions.pdf') as pdf:
    for pn, (a, c, s, lagr, per, mot, pos, vers, lab, r_) in enumerate(pages, 1):
        n = len(s); nv = len(vers); fig = plt.figure(figsize=(11.69, 8.27)); fig.text(0.03, 0.96, f'{F}: versions of the monomer and their order, array on {c[0][1]}', fontsize=16, fontweight='bold', va='center')
        fig.text(0.03, 0.925, f"{a}  {c[0][1]}:{c[0][0]:,}-{c[-1][0]:,}  {n} copies; {nv} versions from {len(pos)} variable positions; unplaced {r_['unplaced_share']:.0%}; same version again {per} copies further on: {r_['same_version_at_period']} (chance {r_['chance']}); "
                 f"{r_['share_in_tandem_motifs']:.0%} of the array in repeated motifs", fontsize=8, va='center')
        ax = fig.add_axes([0.05, 0.80, 0.92, 0.07]); idx = np.array([ABC.index(x) if x != 'x' else nv for x in s]); ax.imshow(idx[None, :], aspect='auto', interpolation='nearest', cmap=ListedColormap(PAL[:nv] + ['#FFFFFF']), vmin=-0.5, vmax=nv + 0.5, extent=(0.5, n + 0.5, 0, 1))
        ax.set_yticks([]); ax.set_xlabel('X AXIS = COPIES in genome order (copy 1 = start of the array); colour = version of the copy', fontsize=7.5, fontweight='bold', labelpad=1)
        for i, m, rr, w in mot: ax.plot([i + 0.5, i + m * rr + 0.5], [1.08, 1.08], color='#111111', lw=2, clip_on=False)
        fig.text(0.05, 0.875, 'black bars = stretches where one motif is repeated head to tail', fontsize=6.5, color='#333333')
        fig.legend(handles=[Patch(color=PAL[i], label=f'version {ABC[i]} ({(lab == i).mean():.0%})') for i in range(nv)] + [Patch(facecolor='#FFFFFF', edgecolor='#999999', label='x = unplaced')], loc='upper left', bbox_to_anchor=(0.05, 0.745), ncol=min(nv + 1, 10), frameon=False, fontsize=7, handlelength=1)
        b = fig.add_axes([0.05, 0.42, 0.42, 0.24])
        if len(pos):
            b.imshow(np.array(vers), aspect='auto', interpolation='nearest', cmap=ListedColormap(NUC), vmin=0, vmax=4); b.set_yticks(range(nv)); b.set_yticklabels([ABC[i] for i in range(nv)]); b.set_xticks(range(len(pos))); b.set_xticklabels([str(p + 1) for p in pos], rotation=90, fontsize=max(3, min(6, 200 / len(pos))))
        b.set_title('What makes the versions different: their bases at the variable positions of this array', loc='left', fontsize=7.5, fontweight='bold'); b.set_xlabel('position in the monomer', fontsize=7)
        fig.legend(handles=[Patch(color=NUC[i], label=l) for i, l in enumerate('ACGT')], loc='upper left', bbox_to_anchor=(0.05, 0.375), ncol=4, frameon=False, fontsize=7, handlelength=1)
        d = fig.add_axes([0.55, 0.42, 0.42, 0.24]); ks = sorted(lagr); d.bar(ks, [lagr[k] for k in ks], color=['#8E2C48' if k == per else '#2C6E9B' for k in ks]); d.axhline(r_['chance'], color='#555555', ls='--', lw=1); d.text(ks[-1], r_['chance'], ' chance', va='bottom', ha='right', fontsize=6.5, color='#555555')
        d.set_xlabel('k = number of copies further on', fontsize=7); d.set_ylabel('share with the same version'); d.set_title(f'Does the order repeat? (red = strongest, k = {per})', loc='left', fontsize=7.5, fontweight='bold')
        fig.text(0.05, 0.325, 'Repeated motifs (word of versions, times repeated head to tail in one stretch, first copy)', fontsize=9, fontweight='bold'); y = 0.30
        for i, m, rr, w in sorted(mot, key=lambda h_: -h_[1] * h_[2])[:9]: fig.text(0.05, y, f'{w:<16s} x {rr:<3d} copies {i + 1}-{i + m * rr}', fontsize=7, family='monospace'); y -= 0.019
        if not mot: fig.text(0.05, y, 'none', fontsize=7)
        fig.text(0.42, 0.325, 'The array as a string (first 600 copies)', fontsize=9, fontweight='bold'); y = 0.30
        for k in range(0, min(n, 600), 100): fig.text(0.42, y, f'{k + 1:>5d}  {s[k:k + 100]}', fontsize=6, family='monospace'); y -= 0.019
        fig.text(0.97, 0.012, f'{G}; versions = haplotypes at the array\'s variable positions (second base >= {MINF:.0%}), kept when >= {MINV:.0%} of the copies; other copies join the nearest version (<= {MAXD:.0%} different) or stay x. code/array_versions.py, 2026-11-17.', fontsize=5.5, color='#555555', ha='right')
        pdf.savefig(fig)
        if pn == 1: fig.savefig(f'{OUT}/{F}_versions_p1.png', dpi=450)
        plt.close(fig)
print('written', f'{OUT}/{F}_versions.pdf')
