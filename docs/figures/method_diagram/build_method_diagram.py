"""build_method_diagram.py (SatChain v5.0, 2026-11-27): the methodological diagram of the satellite DNA pipeline for the manuscript.

Two levels from ONE content table (CONTENT below), so they never disagree:
  level 1  main-text overview: every box = KEY STEP (bold) + KEY METHOD (one line)
  level 2  Extended Data version: the same boxes + method details, the control that validates the step, and the ED figure it points to
House style: satellite_style.py (Arial 7 pt, navy text, hairlines), numbered-story banners (one conclusion per row), 183 mm wide,
A4-friendly height; PNG 500 dpi + PDF + SVG. Notes and sources go to the caption file, not into the picture.
usage: python -B -P -X utf8 build_method_diagram.py   (writes method_diagram_level1.* / _level2.* and the caption stub next to this script)"""
import os, sys, textwrap, pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / 'code'))
import satellite_style as ST
from matplotlib.patches import FancyBboxPatch
sys.path.insert(0, str(HERE))
import icons as IC

ST.house_style()
NAVY, MUTED = ST.NAVY, ST.MUTED
# one hue family per section (house palette); fill = light tone, edge = darker
SECT = {
    'find':  dict(fill='#EEF1F4', edge='#7C8B97', name='Find the copies'),
    'mono':  dict(fill='#F6E3DC', edge='#83251D', name='Monomer way'),
    'eway':  dict(fill='#E1EBF5', edge='#283B7C', name='E way'),
    'arch':  dict(fill='#E3EFEC', edge='#3F7F74', name='Rejoin and architecture'),
    'out':   dict(fill='#FBF3D5', edge='#9A7B12', name='Comparison and report'),
    'valid': dict(fill='#EFEAF5', edge='#6B5B95', name='Validation of every step'),
}
# ---------------------------------------------------------------------------------------------------- CONTENT (single source)
# box: (key step, key method, details (level 2), control (level 2), ED pointer (level 2))
ROW1 = ('1', 'Every repeat copy is found in the assembly and labelled by evidence, not by unit length', 'find', [
    ('Genome', 'assembly + assembly-gap map', 'chromosome-level FASTA; no feature is joined across an assembly gap', '', 'genome QC'),
    ('Candidate arrays', 'TRF + k-mer lag detector', 'main set and new set of tandem intervals', 'recall of known arrays', 'array detection'),
    ('Monomer copies', 'seed library + StringDecomposer tiling', 'k-mer rescue, batch-edge repair; strand of each copy', 'POS- planted arrays', 'copy recovery'),
    ('Unit reduction', 'multiple unit -> n sub-units', 'e.g. 675 bp = 3 x 225 bp; ordered slots kept', 'planted multiples', 'unit reduction'),
    ('Evidence label', 'periodicity tests R1-R4, motif and module tests', 'unit length is only a report column; strand-aware reading',
     'POS- 600 of 600, NEG- 4 of 936', 'evidence labels'),
])
LANE_MONO = ('mono', [
    ('Classes', 'consensus per array class', 'per-class 4-mer profiles; Jensen-Shannon distance between classes', 'leakage of copies between classes', 'class separation'),
    ('Families', 'identity over chance (Markov decoys), >= 75 %', 'simple repeats named by motif first; length-stratified thresholds', 'decoy chance level per length', 'family definition'),
    ('Subfamilies (V)', 'diagnostic positions, silhouette-chosen split', 'a finer split only with a second, independent evidence', 'permuted-column null', 'family hierarchy'),
    ('Letters (L), variants', 'identity >= 90 %; variants per copy', 'letters inside a subfamily; variant states at diagnostic positions', 'chance threshold per length', 'family hierarchy'),
    ('satDNA library', 'representatives + labels + size bins', 'every family, with evidence label and both size-rule bins as columns', '', 'library'),
])
LANE_EWAY = ('eway', [
    ('(motif)n tracts', 'exact tract scan of every array, both strands', 'motifs 1-6 bp, read as the motif or its reverse complement ((GT)n = (AC)n on the other strand); also inside large arrays', 'independent re-scan', 'E-way seeds'),
    ('Interruptions', 'breaks between tracts', 'module guard: a recurring break bounds a module only if tract >= break', 'NEG- synthetic monomer arrays', 'module guard'),
    ('E elements', 'clustering above shuffled chance', '>= 3 homologous copies; variant fingerprints', 'NEG- shuffled interruptions', 'E elements'),
    ('Compound modules', 'order, variant and spacing tests', '(motif)n-E units; regular-spacing (module) test', 'NEG- shuffles, POS- planted modules', 'E modules'),
    ('E library', 'motifs, E elements, modules + status', 'same form and manifest as the satDNA library', '', 'library'),
])
ROW2 = ('2', 'Two library builders read the same copies in parallel', None, None)
ROW3 = ('3', 'Both rejoin in one coordinate map that the architecture reads', 'arch', [
    ('Rejoin', 'coordinate map of all feature layers', 'one interval can carry several descriptions; overlap kept', 'row and source checks', 'feature layers'),
    ('Runs', 'copy-chain HMM', 'confident / weak / gap observations; split at assembly gaps', 'background tandem signal', 'runs of record'),
    ('Higher-order units', 'lag test by support + k-mer spectrum', 'order, unit bp from genomic distance; strand pattern', 'POS- planted HORs, NEG- two domains', 'HOR'),
    ('Composite units, unit types', 'block + spacer; period; orientation', 'unit period given interruption lengths; spacer orientation', 'POS- / NEG- planted loci', 'block structure'),
    ('Recurrence', 'local, global, dispersed tests', 'own-shuffle null; dispersed conditioned on the tandem unit', 'POS- 421 of 424 local', 'recurrence'),
    ('Locus architecture', 'classes P C V I S R G', 'classes unchanged; evidence statuses as added columns', 'confusion class x status', 'architecture'),
])
ROW4 = ('4', 'Profiles, species comparison and composition come from the same map', 'out', [
    ('Profiles', 'per-position variability + per-copy divergence', 'every level (family, V, L, kind); between vs within groups', 'POS- planted blocks and hotspots', 'profiles'),
    ('Cross-species library', 'identity + rank-order collinearity, founder rule', 'rotation and strand removed; indel events counted once; anchors keep their order (Kendall tau)', 'planted divergence and stretch series', 'cross-species'),
    ('Composition', '.out / .gff3 / .sum (EDTA style)', 'union and exclusive tables; TE overlap reported, never subtracted', 'exclusive = union check', 'composition'),
])
# the labels each step creates (shown in every box, both levels): how the classifications relate
LABELS = {
    'Monomer copies': 'copy = one tile; U = partial copy',
    'Classes': 'C01, C02 ... (per array; array-local names)',
    'Families': 'GarSat03, MacSat03; <G>SatMicro_AC, <G>SatLowC_AG',
    'Subfamilies (V)': 'MacSat03.V1, .V2; level 2: V1.1',
    'Letters (L), variants': 'MacSat03.V1.L02; variants a, b, c per copy',
    'satDNA library': 'family + global id (SATF000013)',
    '(motif)n tracts': '(AC)n = (GT)n, (AG)n = (CT)n, (AAT)n = (ATT)n ... (one name per strand pair)',
    'Interruptions': 'break, recurring junction (module boundary)',
    'E elements': 'Mac_AC_E71, Mac_AC_E90; library id Mac_E_AC_<hash>',
    'Compound modules': '(AC)n-E units; module period',
    'E library': 'motif / E element / module entries',
    'Runs': 'run of record (Mac_E04770)',
    'Higher-order units': 'order 6, unit 1,455 bp (Mac LG20); strand: single / two domains / flips',
    'Profiles': 'conserved / variable columns, insertion hotspots; family, V, L, kind',
    'Composition': 'Satellite/<kind> per feature; % of genome',
    'Composite units, unit types': 'unit = block + spacer; spacer types A, B, C',
    'Locus architecture': 'locus (Mac_SAT00626) -> class P',
    'Evidence label': 'motif_tract | compound_module | monomer_satellite | unresolved',
    'Cross-species library': 'global id SATF... per family, edge types',
}
# one copy followed through all its labels (ILLUSTRATIVE composition of real label forms; the caption says so)
LADDER = [('copy', 'one monomer tile in an array', 'find'), ('class C03', 'array-local class (step 03)', 'mono'), ('MacSat03', 'family (identity over chance)', 'mono'),
          ('V1', 'subfamily (diagnostic positions)', 'mono'), ('V1.L02', 'letter (>= 90 %)', 'mono'), ('variant a', 'state at diagnostic positions', 'mono'),
          ('SATF000013', 'global id across species', 'out')]
LADDER_E = [('(AC)n tract', 'in the spacer of the same array', 'eway'), ('E element', 'recurrent interruption', 'eway'), ('(AC)n-E module', 'spacing / order tests', 'eway'),
            ('unit type B', 'block + spacer unit', 'arch'), ('locus class P', 'architecture', 'arch')]
VALID = ('Every analysis', 'planted POS- / NEG- controls -> method validated or not -> a status per object -> only SUPPORTED results enter the catalogue and the classes',
         ['SUPPORTED', 'SUPPORTED, provisional', 'not detected (validated power)', 'unresolved', 'not tested'])


# ---------------------------------------------------------------------------------------------------- drawing
def wrap(s, w_mm, fs):
    per = max(8, int(w_mm / (fs * 0.185)))     # ~ characters per mm at Arial fs pt
    return textwrap.wrap(s, per) or ['']


def box_lines(b, w, level):
    step, meth, det, ctl, ed = b
    L = [(t, 6.8, 'bold', NAVY, 'normal') for t in wrap(step, w - 3, 6.8)]
    L += [(t, 6.0, 'normal', NAVY, 'normal') for t in wrap(meth, w - 3, 6.0)]
    if step in LABELS: L += [(t, 5.6, 'normal', '#8A3B12', 'normal') for t in wrap('labels: ' + LABELS[step], w - 3, 5.6)]
    if level == 2:
        L += [(t, 5.6, 'normal', MUTED, 'normal') for t in wrap(det, w - 3, 5.6)]
        if ctl: L += [(t, 5.6, 'normal', '#5B4E86', 'normal') for t in wrap('control: ' + ctl, w - 3, 5.6)]
        if ed: L += [(t, 5.6, 'normal', MUTED, 'italic') for t in wrap('ED: ' + ed, w - 3, 5.6)]
    return L


LH = {6.8: 2.75, 6.0: 2.45, 5.6: 2.25}


def height_of(lines): return 2.4 + sum(LH[l[1]] for l in lines)


ICON_SIDE_MIN_W = 55.0      # boxes at least this wide get the picture on the right; narrower boxes get it under the text
ICON_H = 10.0               # picture height beside the text
ICON_H_BELOW = 7.5          # picture height under the text (narrow boxes)


def icon_plan(step, w):
    """('side', icon width) | ('below', icon height) | None"""
    if step not in IC.KEYS: return None
    return ('side', min(34.0, 0.36 * w)) if w >= ICON_SIDE_MIN_W else ('below', ICON_H)


def text_width(step, w):
    p = icon_plan(step, w)
    return w - p[1] - 3.0 if p and p[0] == 'side' else w


def box_height(step, w, lines):
    h = height_of(lines); p = icon_plan(step, w)
    if not p: return h
    return max(h, ICON_H + 3.4) if p[0] == 'side' else h + ICON_H_BELOW + 1.2


def draw_box(ax, x, y, w, h, lines, sec, step=None):
    c = SECT[sec]
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0,rounding_size=1.1', fc=c['fill'], ec=c['edge'], lw=0.5))
    ax.add_patch(FancyBboxPatch((x, y), 1.1, h, boxstyle='square,pad=0', fc=c['edge'], ec='none', lw=0))   # coloured spine on the left
    ty = y + 1.5
    for t, fs, fw, col, st in lines:
        ax.text(x + 2.4, ty, t, fontsize=fs, fontweight=fw, color=col, style=st, va='top', ha='left')
        ty += LH[fs]
    p = icon_plan(step, w) if step else None
    if p and p[0] == 'side':
        iw = p[1] - 2.0; IC.draw(ax, step, x + w - p[1], y + (h - ICON_H) / 2, iw, ICON_H)
    elif p:
        IC.draw(ax, step, x + 3.0, y + h - ICON_H_BELOW - 1.2, w - 6.0, ICON_H_BELOW)


def arrow(ax, x0, y0, x1, y1):
    ax.annotate('', xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle='-|>,head_length=0.35,head_width=0.18', lw=0.6, color=MUTED, shrinkA=0, shrinkB=0))


def ladder(ax, W, y, level):
    """one copy followed through all its labels: the relationships between the classifications, with the method on each step"""
    ax.text(0, y, 'One copy, all its labels', fontsize=7.0, fontweight='bold', va='top'); y += 3.6
    ax.text(42, y - 3.6, '(illustrative: real label forms, one example locus)', fontsize=5.6, color=MUTED, style='italic', va='top')
    hh = 9.0 if level == 1 else 10.0
    for items, yy in ((LADDER, y), (LADDER_E, y + hh + 3.0)):
        n = len(items); gap = 3.2; w = (W - gap * (n - 1)) / n
        for i, (lab, meth, sec) in enumerate(items):
            x = i * (w + gap); c = SECT[sec]
            ax.add_patch(FancyBboxPatch((x, yy), w, hh, boxstyle='round,pad=0,rounding_size=1.0', fc='white', ec=c['edge'], lw=0.6))
            ax.text(x + w / 2, yy + 2.0, lab, fontsize=6.6, fontweight='bold', color=c['edge'], ha='center', va='top')
            for k, t in enumerate(wrap(meth, w - 2, 5.4)[:2]): ax.text(x + w / 2, yy + 4.8 + 2.2 * k, t, fontsize=5.4, color=MUTED, ha='center', va='top')
            if i: arrow(ax, x - gap + 0.3, yy + hh / 2, x - 0.3, yy + hh / 2)
    ax.text(W, y + hh + 1.5, 'the same copy also lies in an E-way chain read from the same coordinates', fontsize=5.4, color=MUTED, style='italic', ha='right', va='center')
    return 3.6 + 2 * hh + 3.0


def banner(ax, W, y, num, text):
    ax.plot([0, W], [y, y], color=NAVY, lw=0.5)
    ax.text(0.5, y + 1.0, num, fontsize=8, fontweight='bold', va='top')
    ax.text(5.0, y + 1.0, text, fontsize=7.4, fontweight='bold', va='top')


def row(ax, W, y, boxes, sec, level, gap=3.0):
    n = len(boxes); w = (W - gap * (n - 1)) / n
    L = [box_lines(b, text_width(b[0], w), level) for b in boxes]; h = max(box_height(b[0], w, l) for b, l in zip(boxes, L))
    for i, (b, l) in enumerate(zip(boxes, L)):
        x = i * (w + gap); draw_box(ax, x, y, w, h, l, sec, b[0])
        if i: arrow(ax, x - gap + 0.2, y + h / 2, x - 0.2, y + h / 2)
    return h, [(i * (w + gap), w) for i in range(n)]


def lane(ax, x, y, w, lane_def, level, gap=3.4):
    sec, boxes = lane_def; L = [box_lines(b, text_width(b[0], w), level) for b in boxes]; ty = y
    c = SECT[sec]; ax.text(x, ty, c['name'], fontsize=7.0, fontweight='bold', color=c['edge'], va='top'); ty += 3.6
    for i, (b, l) in enumerate(zip(boxes, L)):
        h = box_height(b[0], w, l); draw_box(ax, x, ty, w, h, l, sec, b[0])
        if i: arrow(ax, x + w / 2, ty - gap + 0.2, x + w / 2, ty - 0.2)
        ty += h + gap
    return ty - gap - y


def validation(ax, W, y, level):
    c = SECT['valid']; step, text, chips = VALID
    h = 13.0 if level == 2 else 11.5
    ax.add_patch(FancyBboxPatch((0, y), W, h, boxstyle='round,pad=0,rounding_size=1.1', fc=c['fill'], ec=c['edge'], lw=0.5))
    ax.add_patch(FancyBboxPatch((0, y), 1.1, h, boxstyle='square,pad=0', fc=c['edge'], ec='none'))
    ax.text(2.4, y + 1.5, step, fontsize=6.8, fontweight='bold', va='top')
    ax.text(22.0, y + 1.5, text, fontsize=6.0, va='top')
    cx = 2.4; cols = ['#2E7D5B', '#7FB79E', '#4F6D8F', '#B9A25A', '#A7AEB3']
    for t, col in zip(chips, cols):
        wch = len(t) * 1.18 + 4.0
        ax.add_patch(FancyBboxPatch((cx, y + h - 5.2), wch, 3.6, boxstyle='round,pad=0,rounding_size=0.9', fc=col, ec='none'))
        ax.text(cx + wch / 2, y + h - 3.4, t, fontsize=5.6, color='white', fontweight='bold', ha='center', va='center')
        cx += wch + 1.6
    ax.text(cx + 1.0, y + h - 3.4, 'a failed or untested method never erases an observation', fontsize=5.6, color=MUTED, va='center', style='italic')
    return h


def build(level, part=None):
    """part None = the whole diagram on one page; 'a' = rows 1-2 + label ladder; 'b' = rows 3-4 + validation (level 2 is two ED pages)"""
    W = 183.0
    # pass 1: measure height on a scratch figure, pass 2: draw
    for passno in (1, 2):
        H = 400.0 if passno == 1 else Htot
        fig = ST.new_figure(W, H); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(-1, W + 1); ax.set_ylim(H, 0); ax.axis('off')
        y = 1.0
        title = {None: 'SatChain v5.0: from assembly to satellite DNA libraries, architecture and composition',
                 'a': 'SatChain v5.0, methods in detail (1 of 2): finding the copies and the two library builders',
                 'b': 'SatChain v5.0, methods in detail (2 of 2): rejoin, architecture, comparisons and validation'}[part]
        ax.text(0, y, title, fontsize=8.4, fontweight='bold', va='top')
        y += 6.0
        if part in (None, 'a'):
            num, txt, sec, boxes = ROW1; banner(ax, W, y, num, txt); y += 5.6
            h1, pos1 = row(ax, W, y, boxes, sec, level); y += h1
            y += 3.0; num, txt, _, _ = ROW2; banner(ax, W, y, num, txt); y += 5.6
            lw_ = (W - 8.0) / 2
            hl = lane(ax, 0, y, lw_, LANE_MONO, level); hr = lane(ax, lw_ + 8.0, y, lw_, LANE_EWAY, level)
            ax.text(lw_ + 4.0, y + 2.0, 'same\ncopies', fontsize=5.6, color=MUTED, ha='center', va='top')
            y += max(hl, hr)
            y += 3.0; y += ladder(ax, W, y, level)
        if part in (None, 'b'):
            y += 3.0 if part is None else 0; num, txt, sec, boxes = ROW3; banner(ax, W, y, num, txt); y += 5.6
            h3, _ = row(ax, W, y, boxes, sec, level, gap=2.4); y += h3
            y += 3.0; num, txt, sec, boxes = ROW4; banner(ax, W, y, num, txt); y += 5.6
            h4, _ = row(ax, W, y, boxes, sec, level); y += h4
            y += 3.5; hv = validation(ax, W, y, level); y += hv + 1.5
        Htot = y
        if passno == 1:
            import matplotlib.pyplot as plt; plt.close(fig)
    base = str(HERE / f'method_diagram_level{level}{part or ""}')
    ST.save(fig, base, dpi=500)
    import matplotlib.pyplot as plt; plt.close(fig)
    return base, Htot


CAPTION = """# Caption stub: SatChain v5.0 methodological diagram (2026-11-27)

Written for: manuscript readers (Methods overview); level 2 for the Extended Data.

**Level 1 (main text).** Every box gives the key step (bold) and its key method. (1) Candidate tandem arrays are detected in the
assembly, monomer copies are recovered and oriented, multiple units are reduced to their sub-units, and each class is labelled from
periodicity and motif evidence (unit length is reported, not used to route). (2) Two library builders read the same copies: the
monomer way defines classes, families, subfamilies (V), letters (L) and variants; the E way scans every (motif)n tract, its
interruptions, recurrent E elements and compound modules. (3) Both rejoin in one coordinate map of feature layers that the runs,
higher-order units, composite units, recurrence tests and locus architecture read. (4) Profiles, the cross-species library and the
composition report are computed from the same map. Every analysis is validated with planted POS- / NEG- controls; only results
with status SUPPORTED enter the catalogue and the classes.

**Level 2 (Extended Data, two pages: level2a = rows 1-2 and the label strip; level2b = rows 3-4 and validation).** As level 1, with the
method details, the control that validates each step, and the Extended Data figure it refers to. The small pictures in every box are
schematics (drawn, not data).

ED pointers to number (placeholders in the figure, by topic):
- class separation (per-class 4-mer profiles, Jensen-Shannon distance, leakage matrix): [COLLABORATOR: ED figure number?]
- family hierarchy (family > subfamily V > level 2 > letter L > variant; e.g. MacSat03, contrast GarSat03 / GarSat04): [COLLABORATOR: ED figure number?]
- block structure (composite units: block start / end classes, spacer types, class transitions): [COLLABORATOR: ED figure number?]
- evidence labels, copy recovery, unit reduction, E-way seeds, module guard, E elements, E modules, HOR, recurrence, architecture,
  profiles, cross-species, composition: [COLLABORATOR: ED figure numbers?]

Numbers shown in the level-2 controls are test-tree values of 2026-11-26 / 27 (not a production run): evidence labels POS- 600 / 600,
NEG- 4 / 936; recurrence local POS- 421 / 424. Update them from the run of record before submission.
Code: F:/data/satellite_FISH/satchain_v5.0/docs/figures/method_diagram/build_method_diagram.py (content table CONTENT at the top).
"""

if __name__ == '__main__':
    for lv, part in ((1, None), (2, 'a'), (2, 'b')):
        b, h = build(lv, part); print(f'level {lv}{part or ""}: {b}.png / .pdf / .svg  ({183} x {h:.0f} mm)')
    for old in ('method_diagram_level2.png', 'method_diagram_level2.pdf', 'method_diagram_level2.svg'):   # the one-page level 2 of earlier renders of this script
        if (HERE / old).exists(): (HERE / old).unlink()
    open(HERE / 'method_diagram_caption.md', 'w', encoding='utf-8').write(CAPTION)
