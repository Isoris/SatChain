"""icons.py: the small schematic picture of each step of the method diagram (2026-11-27; author: "visual learners need visual,
write text + image"). Every icon is DRAWN (schematic, seeded synthetic data in the house colours of the real panels: nucleotide colours
of the MSA panels, class colours of the k-mer panels), never a crop of a real figure, so it stays sharp and consistent at 10-25 mm.
draw(ax, key, x, y, w, h): ax = the diagram axes in mm with y pointing DOWN; (x, y) = top-left of the icon box."""
import numpy as np
from matplotlib.patches import Rectangle, Circle

NUC = ['#2E8B57', '#3B5BDB', '#D08C6E', '#C0392B']                 # A C G T (satellite_style.NUC)
CLS = ['#3a5fa8', '#2bb3a0', '#d0503c', '#8a5bb0', '#4aa05a', '#9cb04a', '#c05a9a', '#5a9ad8']   # class colours of the k-mer panels
NAVY, MUTED, LINE = '#17252D', '#8A949C', '#B7C0C7'
TE = '#e6a817'


def R(ax, x, y, w, h, fc, ec='none', lw=0, z=3, a=1.0):
    ax.add_patch(Rectangle((x, y), w, h, fc=fc, ec=ec, lw=lw, zorder=z, alpha=a))


def T(ax, x, y, s, fs=4.6, c=MUTED, **kw):
    ax.text(x, y, s, fontsize=fs, color=c, zorder=5, va='center', **kw)


def msa(ax, x, y, w, h, rng, rows=12, cols=52, var=0.012, groups=None):
    """consensus row + rows of copies; variant cells; groups = list of (row share, set of diagnostic columns)"""
    cons = rng.integers(0, 4, cols); cw = w / cols; rh = (h - 1.2) / (rows + 1)
    for j in range(cols): R(ax, x + j * cw, y, cw, rh, NUC[cons[j]])
    diag = {}
    if groups:
        r0 = 0
        for share, cset in groups:
            n = int(round(share * rows)); alt = {c: (cons[c] + 1 + rng.integers(0, 3)) % 4 for c in cset}
            for i in range(r0, min(rows, r0 + n)): diag[i] = alt
            r0 += n
    for i in range(rows):
        yy = y + rh + 1.2 + i * rh
        for j in range(cols):
            b = diag.get(i, {}).get(j, cons[j])
            if rng.random() < var: b = (b + 1 + rng.integers(0, 3)) % 4
            R(ax, x + j * cw, yy, cw, rh, NUC[b])


def draw(ax, key, x, y, w, h):
    rng = np.random.default_rng(abs(hash(key)) % (2 ** 32) if False else sum(map(ord, key)))
    cy = y + h / 2
    if key == 'Genome':
        R(ax, x, cy - 1.2, w * 0.45, 2.4, '#C9CED3'); R(ax, x + w * 0.47, cy - 1.2, w * 0.53, 2.4, '#C9CED3')
        T(ax, x + w * 0.46, cy + 2.6, 'gap', ha='center')
        for f in (0.12, 0.3, 0.62, 0.85): R(ax, x + w * f, cy - 1.2, w * 0.05, 2.4, '#83251D')
    elif key == 'Candidate arrays':
        ax.plot([x, x + w], [cy, cy], color=LINE, lw=0.6, zorder=3)
        for f, ww in ((0.05, 0.18), (0.4, 0.1), (0.62, 0.3)):
            R(ax, x + w * f, cy - 1.6, w * ww, 3.2, '#7C8B97')
        T(ax, x + w * 0.62, cy + 3.2, 'array')
    elif key == 'Monomer copies':
        n = 9; cw = w / n
        for i in range(n):
            last = i == n - 1
            R(ax, x + i * cw + 0.25, cy - 1.6, (cw - 0.5) * (0.45 if last else 1), 3.2, '#83251D' if not last else '#C9A39A', ec='white', lw=0.3)
        T(ax, x + w - cw * 0.5, cy + 3.0, 'U', ha='center', c='#83251D', fontweight='bold')
    elif key == 'Unit reduction':
        R(ax, x, y + 1, w, 2.6, '#7C8B97'); T(ax, x + w / 2, y + 2.3, '675 bp', ha='center', c='white', fs=4.4)
        for i in range(3): R(ax, x + i * w / 3 + 0.3, y + h - 3.6, w / 3 - 0.6, 2.6, '#83251D')
        T(ax, x + w / 2, y + h - 5.2, '3 x 225', ha='center')
    elif key == 'Evidence label':
        labs = [('motif', '#4F6D8F'), ('module', '#7FB79E'), ('monomer', '#83251D'), ('?', '#A7AEB3')]
        cw = w / 4
        for i, (s, c) in enumerate(labs):
            R(ax, x + i * cw + 0.3, cy - 1.8, cw - 0.6, 3.6, c); T(ax, x + i * cw + cw / 2, cy, s, ha='center', c='white', fs=4.0)
    elif key == 'Classes':
        n = 5; s = min(w, h) / n; M = rng.uniform(0.2, 0.45, (n, n)); M = (M + M.T) / 2
        for i in range(n):
            for j in range(n):
                c = CLS[i] if i == j else (1 - M[i, j], 1 - M[i, j] * 0.9, 1 - M[i, j] * 0.55)
                R(ax, x + j * s, y + i * s, s * 0.95, s * 0.95, c)
        T(ax, x + n * s + 1, y + s * 0.5, 'C01', fs=4.2, c=CLS[0]); T(ax, x + n * s + 1, y + s * 1.5, 'C02', fs=4.2, c=CLS[1])
        T(ax, x + n * s + 1, y + s * 3.5, '4-mer JSD', fs=4.2)
    elif key == 'Families':
        msa(ax, x, y, w, h, rng)
    elif key == 'Subfamilies (V)':
        msa(ax, x, y, w, h, rng, var=0.008, groups=[(0.58, {6, 17, 29, 41}), (0.42, {10, 22, 35, 47})])
    elif key == 'Letters (L), variants':
        rows = [('family', [(0, 1, '#4b4b4b')]), ('V', [(0, 0.62, '#4E79A7'), (0.62, 0.38, '#F28E2B')]),
                ('L', [(0, 0.3, '#A0B7D3'), (0.3, 0.32, '#C5D3E6'), (0.62, 0.22, '#F7C08A'), (0.84, 0.16, '#FAD9B5')]),
                ('variant', [(0.05, 0.08, '#A0B7D3'), (0.15, 0.06, '#A0B7D3'), (0.34, 0.1, '#C5D3E6'), (0.66, 0.07, '#F7C08A'), (0.76, 0.05, '#F7C08A')])]
        rh = h / 4.4; lw_ = 7.5
        for i, (lab, segs) in enumerate(rows):
            yy = y + i * (rh + 0.35); T(ax, x, yy + rh / 2, lab, fs=4.0)
            for a, b, c in segs: R(ax, x + lw_ + a * (w - lw_), yy, b * (w - lw_) - 0.2, rh, c)
    elif key in ('satDNA library', 'E library'):
        for i in range(4):
            yy = y + 1 + i * (h - 2) / 4
            T(ax, x, yy + 0.9, '>', fs=4.4, c=NAVY)
            cols = rng.integers(0, 4, 22); cw = (w - 3) / 22
            for j, b in enumerate(cols): R(ax, x + 2.2 + j * cw, yy + 0.2, cw, 1.4, NUC[b] if key == 'satDNA library' else (NUC[1] if j % 2 == 0 else NUC[0]) if j < 16 else '#283B7C')
    elif key == '(motif)n tracts':
        # both strands: (AC)n on the top strand is (GT)n on the bottom strand; one name per strand pair
        n = 30; cw = (w - 7) / n; x0 = x + 7
        flank = [rng.integers(0, 4) for _ in range(n)]
        for j in range(n):
            inside = 4 <= j < 26
            top = (0 if j % 2 == 0 else 1) if inside else flank[j]                    # A C A C ...
            R(ax, x0 + j * cw, cy - 3.0, cw, 2.2, NUC[top], a=1.0 if inside else 0.45)
            R(ax, x0 + j * cw, cy + 0.4, cw, 2.2, NUC[3 - top], a=1.0 if inside else 0.45)   # complement: T G T G ...
        T(ax, x, cy - 1.9, "5' AC", fs=4.0, c=NAVY); T(ax, x, cy + 1.5, "3' TG", fs=4.0, c=NAVY)
        T(ax, x0 + (w - 7) / 2, cy + 4.4, '(AC)n = (GT)n', ha='center', c=NAVY)
    elif key == 'Interruptions':
        # REAL cut: consecutive Mac_AC_E71 modules of Mac_SAT01513 (LG22:370,706-371,305); E coloured by variant, host (GT)n grey
        mods = [('AGACACGTGTGTACTGTATGTGTGTAAC', '#2f6fa8', 'GTGTGTGTGTGTGTGTGTGTGTG'), ('ACGTGTGTACTGTATGTGTGTAAC', '#c0392b', 'GTGTGTGTGTGTGTGTGTGTGTGTGTG'),
                ('AGACACGTGTGTACTGTATGTGTGTAAC', '#2f6fa8', 'GTGTGTGTGTGTGTGTGTG')]
        cwid = w / 52.0; fs = max(2.6, min(3.6, cwid / 0.205))
        for r, (e, c, t) in enumerate(mods):
            yy = y + 1.4 + r * (h - 2.2) / 3
            ax.text(x, yy, e, fontsize=fs, family='monospace', color=c, fontweight='bold', va='center', zorder=5)
            ax.text(x + len(e) * cwid, yy, t, fontsize=fs, family='monospace', color='#9AA3AA', va='center', zorder=5)
        T(ax, x, y + h - 0.3, 'E (colour) in the (GT)n tract (grey); Mac_AC_E71', fs=3.6)
    elif key == 'E elements':
        # REAL cut style of the compound profiles (Mac_SAT01513): grey (GT)n compound, E1 copies dark = identical, pale = diverged
        rows = [[(0.05, 1), (0.11, 0), (0.18, 0), (0.24, 1), (0.32, 0), (0.39, 0), (0.47, 1), (0.55, 0), (0.62, 1), (0.71, 0), (0.79, 0), (0.88, 1)],
                [(0.08, 0), (0.15, 1), (0.21, 0), (0.29, 0), (0.36, 1), (0.45, 0), (0.52, 0), (0.60, 1), (0.68, 0)]]
        for r, cps in enumerate(rows):
            yy = y + 1.2 + r * (h - 2.6) / 2; R(ax, x, yy + 0.8, w * (0.95 if r == 0 else 0.74), 1.4, '#DCDCDC')
            for f, dark in cps: R(ax, x + f * w, yy, w * 0.035, 3.0, '#C0390B' if dark else '#E2A58E')
        T(ax, x, y + h - 0.3, 'E1 copies; dark = identical, pale = diverged', fs=3.6)
    elif key == 'Compound modules':
        # REAL cut style of the Mac_AC_E90 track (LG22:424,079-426,512): clusters of E copies at a regular 31-bp module period
        R(ax, x, cy - 2.2, w, 3.6, '#E6E6E6')
        clusters = [(0.02, ['#d4a017', '#2f6fa8', '#2f6fa8'] + ['#c0392b'] * 6 + ['#d4a017']), (0.40, ['#2f6fa8'] * 3 + ['#c0392b'] * 7 + ['#d4a017']),
                    (0.78, ['#2f6fa8'] * 2 + ['#c0392b'] * 7 + ['#d4a017'])]
        for f, cols in clusters:
            for k, c in enumerate(cols): ax.plot([x + (f + k * 0.0125) * w] * 2, [cy - 2.0, cy + 1.2], color=c, lw=0.6, zorder=5)
        T(ax, x, cy + 3.4, 'E90 every ~31 bp: module supported', fs=3.6)
    elif key == 'Rejoin':
        tracks = [('#83251D', [(0.05, 0.9)]), ('#C9A39A', [(0.05, 0.3), (0.4, 0.25), (0.7, 0.25)]), ('#95BADD', [(0.32, 0.12), (0.62, 0.1)]),
                  ('#283B7C', [(0.35, 0.03), (0.64, 0.03)]), ('#3F7F74', [(0.3, 0.4)])]
        th = (h - 1) / len(tracks)
        for i, (c, segs) in enumerate(tracks):
            for a, b in segs: R(ax, x + a * w, y + i * th, b * w, th * 0.7, c)
        ax.plot([x + 0.36 * w] * 2, [y - 0.3, y + h], color=NAVY, lw=0.4, ls=(0, (1, 1)), zorder=5)
    elif key == 'Runs':
        n = 14; cw = w / n; st = rng.random(n)
        for j in range(n):
            c = '#3F7F74' if st[j] > 0.25 else '#A9CFC6'
            if j in (6, 7): c = 'white'
            R(ax, x + j * cw + 0.2, cy - 1.4, cw - 0.4, 2.8, c, ec='#3F7F74' if c == 'white' else 'none', lw=0.3)
        T(ax, x + 6.9 * cw, cy + 3.0, 'gap', ha='center', fs=4.0)
        ax.plot([x, x + 5.9 * cw], [cy - 2.6] * 2, color=NAVY, lw=0.6); ax.plot([x + 8.1 * cw, x + w], [cy - 2.6] * 2, color=NAVY, lw=0.6)
    elif key == 'Higher-order units':
        slots = CLS[:6]; n = 18; cw = w / n
        for j in range(n): R(ax, x + j * cw + 0.15, cy - 1.4, cw - 0.3, 2.8, slots[j % 6])
        ax.annotate('', xy=(x + 6 * cw, cy + 2.6), xytext=(x, cy + 2.6), arrowprops=dict(arrowstyle='<->', lw=0.4, color=MUTED, shrinkA=0, shrinkB=0), zorder=5)
        T(ax, x + 3 * cw, cy + 4.0, 'order 6', ha='center', fs=4.0)
    elif key == 'Composite units, unit types':
        # REAL cut style of the block-structure panel (MacSat03 blocks, classes C01-C09): each row = one satellite block, first and last
        # monomers coloured by class, then the type of the spacer that follows (A = spacer with 245-bp insertion, B = remainder, C = own variants)
        rows = [([4, 6, 2, 3], [0, 1, 6, 7], 'A', '#D08C6E'), ([4, 6, 2, 3], [0, 1, 6, 7], 'B', '#B8A9CC'), ([4, 6, 2, 3], [1, 0, 1, 7], 'C', '#71A29C'),
                ([4, 6, 2, 3], [0, 1, 6, 7], 'A', '#D08C6E')]
        ccol = CLS + ['#BDB8B0']; rh = (h - 1.0) / len(rows); cw = (w - 4.0) / 9.0
        for i, (st, en, sp, sc) in enumerate(rows):
            yy = y + i * rh
            for j, k in enumerate(st): R(ax, x + j * cw, yy, cw * 0.95, rh * 0.85, ccol[k if k < 8 else 8])
            T(ax, x + 4.25 * cw, yy + rh * 0.42, '...', fs=4.0, ha='center')
            for j, k in enumerate(en): R(ax, x + (4.6 + j) * cw, yy, cw * 0.95, rh * 0.85, ccol[k])
            R(ax, x + 8.8 * cw, yy, 3.6, rh * 0.85, sc); T(ax, x + 8.8 * cw + 1.8, yy + rh * 0.42, sp, fs=4.0, ha='center', c='white', fontweight='bold')
    elif key == 'Recurrence':
        s = min(w, h); ax.add_patch(Rectangle((x, y), s, s, fc='white', ec=LINE, lw=0.4, zorder=3))
        for d in (0, 0.22, 0.44, 0.66):
            ax.plot([x + d * s, x + s], [y, y + s - d * s], color='#3F7F74', lw=0.5, zorder=4)
            if d: ax.plot([x, x + s - d * s], [y + d * s, y + s], color='#3F7F74', lw=0.5, zorder=4)
        ax.plot([x + 0.2 * s, x + 0.45 * s], [y + 0.8 * s, y + 0.55 * s], color='#d0503c', lw=0.7, zorder=4)
        T(ax, x + s + 1, y + s * 0.3, 'local', fs=4.0); T(ax, x + s + 1, y + s * 0.75, 'dispersed', fs=4.0, c='#d0503c')
    elif key == 'Locus architecture':
        cl = ['P', 'C', 'V', 'I', 'S', 'R', 'G']; cw = w / 7
        for i, c in enumerate(cl):
            R(ax, x + i * cw + 0.25, cy - 1.8, cw - 0.5, 3.6, '#3F7F74' if c == 'P' else '#A9CFC6'); T(ax, x + i * cw + cw / 2, cy, c, ha='center', c='white', fs=4.6, fontweight='bold')
    elif key == 'Profiles':
        xs = np.linspace(0, 1, 60); d = 0.12 + 0.08 * np.sin(xs * 9) ** 2 + 0.04 * rng.random(60); d[38:42] += 0.45
        ax.plot(x + xs * w, y + h - d * h * 1.2, color='#9A7B12', lw=0.6, zorder=4); ax.plot([x, x + w], [y + h, y + h], color=LINE, lw=0.4)
        T(ax, x + 0.66 * w, y + h * 0.2, 'stretch', fs=4.0, ha='center', c='#9A7B12')
    elif key == 'Cross-species library':
        R(ax, x, y + 1, w * 0.92, 2.4, '#83251D'); R(ax, x, y + h - 3.4, w, 2.4, '#9b5f9b')
        T(ax, x - 0.2, y + 2.2, 'Mac', fs=4.0, c='white'); T(ax, x - 0.2, y + h - 2.2, 'Gar', fs=4.0, c='white')
        for f in (0.1, 0.25, 0.4): ax.plot([x + f * w, x + f * w], [y + 3.4, y + h - 3.4], color=MUTED, lw=0.4, zorder=4)
        for f in (0.6, 0.75, 0.88): ax.plot([x + f * w * 0.92, x + f * w], [y + 3.4, y + h - 3.4], color=MUTED, lw=0.4, zorder=4)
    elif key == 'Composition':
        parts = [(0.33, '#9A7B12'), (0.18, '#C9B45A'), (0.1, '#E4D79A'), (0.05, '#83251D'), (0.34, '#EEF1F4')]
        xx = x
        for f, c in parts: R(ax, xx, cy - 1.8, f * w, 3.6, c, ec='white', lw=0.3); xx += f * w
        T(ax, x, cy + 3.2, '% of genome', fs=4.0)
    else:
        return False
    return True


KEYS = ['Genome', 'Candidate arrays', 'Monomer copies', 'Unit reduction', 'Evidence label', 'Classes', 'Families', 'Subfamilies (V)',
        'Letters (L), variants', 'satDNA library', '(motif)n tracts', 'Interruptions', 'E elements', 'Compound modules', 'E library', 'Rejoin',
        'Runs', 'Higher-order units', 'Composite units, unit types', 'Recurrence', 'Locus architecture', 'Profiles', 'Cross-species library', 'Composition']
