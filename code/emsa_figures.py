"""emsa_figures.py (2026-11-22) - before/after alignment pages of the READ-ONLY local-MSA refinement pilot (emsa_refine.py).
Page 1 = summary across the six families; then one page per family: A before (v4 calls, rows aligned on the called left edge),
B after (anchored local MSA, refined core boxed, ambiguous terminal columns marked), C column conservation by column class,
D shares >= 80 % (copies, held-out half, NEG- controls). Canvas 10 x 9.5 in; ticks 10 pt, labels 11, panel titles 12, title 14.
Gar = C. gariepinus, Mac = C. macrocephalus (italic). Provisional pending catalogue v4.9b.
Writes extras/E_msa_refinement_2026-11-22/ALIGNMENTS_E_msa_refinement_2026-11-22.pdf
usage: python -E -P emsa_figures.py   (no arguments)"""
import sys, pickle, collections, random
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import plot as P
import numpy as np
plt = P.setup()
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Patch, Rectangle
from matplotlib.colors import to_rgb
plt.rcParams.update({'mathtext.fontset': 'custom', 'mathtext.it': 'Arial:italic', 'mathtext.rm': 'Arial', 'xtick.labelsize': 10, 'ytick.labelsize': 10})
OUT = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18/extras/E_msa_refinement_2026-11-22'
S = pickle.load(open(f'{OUT}/RESULTS/emsa_state.pkl', 'rb'))
SP = {'Gar': r'$\it{C.\ gariepinus}$', 'Mac': r'$\it{C.\ macrocephalus}$'}
NUC = P.nucleotide_colours(); BC = {b: to_rgb(c) for b, c in zip('ACGT', NUC[:4])}
WHITE = (1, 1, 1); NOB = to_rgb('#FFFFFF'); GAP = to_rgb('#BBBBBB')
def fade(c, a=0.30): return tuple(1 - a * (1 - x) for x in c)
CLS = {'core: unique base': '#2F3E9E', 'core: tract-compatible base': '#8C9BD9', 'ambiguous terminal base': '#E8902E', 'outside core': '#C8C8C8'}
PROV = 'extras/compounds_v4 (v4 ids, coordinates kept) + genome FASTA; code/emsa_refine.py, emsa_figures.py; 2026-11-22; provisional pending v4.9b'


def pick_rows(rows, nmax=44):
    cp = [r for r in rows if r['kind'] == 'copy']; jr = [r for r in rows if r['kind'] == 'junction']
    g = collections.defaultdict(list)
    for r in cp: g[r['member']].append(r)
    out = []; budget = nmax - min(4, len(jr))
    for m, rs in sorted(g.items(), key=lambda kv: -len(kv[1])):
        k = max(2, round(budget * len(rs) / len(cp)))
        rs = sorted(rs, key=lambda r: (r['e1'] - r['e0'], r['rid']))
        out += [rs[int(i * len(rs) / k)] for i in range(min(k, len(rs)))]
    out = out[:budget] + jr[:min(4, len(jr))]
    return out


def groups(rows):
    lab = []
    for r in rows: lab.append('junction hits (flagged)' if r['kind'] == 'junction' else r['member'])
    ticks = []; s = 0
    for i in range(1, len(lab) + 1):
        if i == len(lab) or lab[i] != lab[s]: ticks.append(((s + i - 1) / 2, lab[s], i)); s = i
    return lab, ticks


def ylab(ax, rows, nfull):
    lab, ticks = groups(rows); cnt = collections.Counter(r['member'] for r in nfull)
    ax.set_yticks([t[0] for t in ticks]); ax.set_yticklabels([f'{l} (n={cnt[l]})' if 'junction' not in l else l for _, l, _ in ticks], fontsize=10)
    for _, _, e in ticks[:-1]: ax.axhline(e - 0.5, color='black', lw=0.6)


def page_family(pdf, fam, st):
    R = st['R']; G = st['G']; rows_all = st['rows']; rows = pick_rows(rows_all); row = st['row']
    fig = plt.figure(figsize=(10, 9.5))
    fig.text(0.02, 0.975, f'{fam}: local-MSA refinement, before and after ({G} = ' + SP[G] + ')', fontsize=14, fontweight='bold', va='center')
    fig.text(0.02, 0.958, f'{st["role"]}.\nv4 reference {st["ref"]} ({len(st["ref"])} bp); {row["copies_v4"]} v4 copies, {row["junction_E_like_flagged"]} E-like hits in junctions (flagged). '
             f'Rows shown: {len(rows)} (sampled per member cluster).', fontsize=9, va='top')
    # ---------------- A before
    axA = fig.add_axes([0.13, 0.64, 0.44, 0.26]); L = 18; W = max(r['e1'] - r['e0'] for r in rows) + 2 * L
    img = np.ones((len(rows), W, 3))
    for i, r in enumerate(rows):
        for x in range(W):
            wi = r['e0'] - L + x
            if 0 <= wi < len(r['w']):
                b = r['w'][wi]; c = BC.get(b, GAP); img[i, x] = c if r['e0'] <= wi < r['e1'] else fade(c)
    axA.imshow(img, aspect='auto', interpolation='nearest', extent=(-L - 0.5, W - L - 0.5, len(rows) - 0.5, -0.5))
    axA.axvline(-0.5, color='black', lw=1)
    axA.set_xlabel('Position from the called left edge of the v4 copy (bp)', fontsize=11); ylab(axA, rows, rows_all)
    axA.set_title('A  Before: v4 copies as called (rows aligned on the called left edge)', fontsize=12, loc='left')
    # ---------------- B after
    axB = fig.add_axes([0.13, 0.29, 0.44, 0.28]); main = R.get('main', [])
    if R.get('core'):
        c0, c1 = main[max(0, R['cL'] - 14)], main[min(len(main) - 1, R['cR'] + 14)]
    else:
        c0, c1 = main[max(0, R.get('mL', 0) - 14)], main[min(len(main) - 1, R.get('mR', len(main) - 1) + 14)]
    # display = main columns only (occupancy >= 0.5); minor insertion columns hidden here, kept in the fingerprints
    cols = [c for c in main if c0 <= c <= c1]; mpos = {c: k for k, c in enumerate(main)}; k0 = R['cL'] if R.get('core') else R.get('mL', 0)
    xof = lambda c: mpos[c] - k0; xref = 0
    img = np.ones((len(rows), len(cols), 3))
    for i, r in enumerate(rows):
        inv = {c: wi for wi, c in r['wcol'].items()}
        for x, c in enumerate(cols):
            b = r['line'][c]
            if b == '.': img[i, x] = NOB; continue
            if b == '-': img[i, x] = GAP; continue
            wi = inv.get(c); inE = wi is not None and r['e0'] <= wi < r['e1']
            img[i, x] = BC[b] if inE else fade(BC[b])
    xs = [xof(c) for c in cols]
    axB.imshow(img, aspect='auto', interpolation='nearest', extent=(xs[0] - 0.5, xs[-1] + 0.5, len(rows) - 0.5, -0.5))
    if R.get('core'):
        a, b = 0, R['cR'] - R['cL']
        axB.add_patch(Rectangle((a - 0.5, -0.5), b - a + 1, len(rows), fill=False, ec='black', lw=2))
        for side, n in (('L', R['ambL']), ('R', R['ambR'])):
            if n:
                ks = range(R['cL'] - n, R['cL']) if side == 'L' else range(R['cR'] + 1, R['cR'] + 1 + n)
                for k in ks:
                    if 0 <= k < len(main): axB.add_patch(Rectangle((k - k0 - 0.5, -0.5), 1, len(rows), fill=False, ec=CLS['ambiguous terminal base'], lw=1.2, hatch='//'))
    ylab(axB, rows, rows_all)
    axB.set_xlabel('MSA column from the refined core start (columns with occupancy >= 0.5)', fontsize=11)
    axB.set_title('B  After: anchored local MSA' + ('' if R.get('anchor') else ' (NO informative anchor)'), fontsize=12, loc='left')
    # ---------------- C conservation
    axC = fig.add_axes([0.13, 0.115, 0.44, 0.11]); stx = R['stats']; mset = {c: k for k, c in enumerate(main)}
    for c in cols:
        k = mset.get(c); cl = 'outside core'
        if k is not None and R.get('core'):
            if R['cL'] <= k <= R['cR']:
                cl = 'core: tract-compatible base' if (R['predL'].get(k) == R['cons'][k] or R['predR'].get(k) == R['cons'][k]) else 'core: unique base'
            elif R['cL'] - R['ambL'] <= k < R['cL'] or R['cR'] < k <= R['cR'] + R['ambR']: cl = 'ambiguous terminal base'
        axC.bar(xof(c), stx[c]['cfreq'] * stx[c]['occ'], width=0.85, color=CLS[cl])
    axC.axhline(0.7, color='black', lw=0.8, ls='--'); axC.set_xlim(xs[0] - 0.5, xs[-1] + 0.5); axC.set_ylim(0, 1.02)
    axC.set_ylabel('Majority-base\nshare x occupancy', fontsize=11); axC.set_xlabel('MSA column from the refined core start', fontsize=11)
    axC.set_title('C  Column conservation (dashed = 0.7 cut)', fontsize=12, loc='left')
    # ---------------- D shares
    axD = fig.add_axes([0.83, 0.47, 0.15, 0.43]); ho = st['ho']
    def f(v):
        try: return float(v)
        except Exception: return np.nan
    bars = [('Copies: pipeline rule vs v4 reference', f(row['share80_pipeline_copy_vs_reference']), '#9C755F'),
            ('Copies: window vs v4 reference', f(row['share80_window_vs_reference']), '#BAB0AC'),
            ('Copies: refined core', f(row['share80_refined_core']), '#2F3E9E'),
            ('Copies: best refined profile', f(row['share80_refined_best_profile']), '#8C9BD9'),
            ('Held-out half: v4 reference', f(row['heldout_share80_reference']), '#BAB0AC'),
            ('Held-out half: refined (other half)', f(row['heldout_share80_refined_from_half_A']), '#2F3E9E'),
            ('NEG-motif windows: v4 reference', f(row['NEG_false_share80_reference'].split('motif ')[1].split(' ')[0]), '#E15759'),
            ('NEG-motif windows: refined core', f(row['NEG_false_share80_refined_core'].split('motif ')[1].split(' ')[0]), '#F4A3A4'),
            ('NEG-shuffle: v4 reference', f(row['NEG_false_share80_reference'].split('shuffle ')[1].split(' ')[0]), '#E15759'),
            ('NEG-shuffle: refined core', f(row['NEG_false_share80_refined_core'].split('shuffle ')[1].split(' ')[0]), '#F4A3A4')]
    y = np.arange(len(bars))[::-1]
    axD.barh(y, [b[1] for b in bars], color=[b[2] for b in bars])
    for yy, b in zip(y, bars): axD.text(min(b[1], 1) + 0.02 if b[1] == b[1] else 0.02, yy, f'{b[1]:.2f}' if b[1] == b[1] else 'n/a', va='center', fontsize=9)
    axD.set_yticks(y); axD.set_yticklabels([b[0] for b in bars], fontsize=9); axD.set_xlim(0, 1.25); axD.set_xticks([0, 0.5, 1])
    axD.set_xlabel('Share >= 80 % identical', fontsize=11); axD.set_title('D  Shares >= 80 %', fontsize=12, loc='left')
    # legend + text
    hl = [Patch(color=BC[b], label=f'{b} (inside the called v4 copy)') for b in 'ACGT'] + [Patch(color=fade(BC['A']), label='paler = flank / outside the called copy'),
          Patch(color=GAP, label='gap (indel)'), Patch(facecolor='white', ec='#999999', label='not in window'),
          Patch(facecolor='white', ec='black', lw=2, label='refined core (box)'), Patch(facecolor='white', ec=CLS['ambiguous terminal base'], hatch='//', label='ambiguous terminal column')]
    hl += [Patch(color=v, label=f'C: {k}') for k, v in CLS.items()]
    fig.legend(handles=hl, loc='lower left', bbox_to_anchor=(0.60, 0.07), fontsize=8.5, frameon=False, ncol=1)
    txt = ((f'Anchor {R["anchor"]} (in {R["anchor_share"]:.0%} of copies).  ' if R.get('anchor') else 'No informative anchor: star alignment on the medoid only; no core proposed.  ') + f'Refined core: {R.get("profile") or "none"} ({R.get("core_len", 0)} bp; {row["core_unique_bases"]} unique, {row["core_tract_compatible_bases"]} tract-compatible)\n'
           f'{row["refined_boundary_vs_reference"]};  extended (lower case = ambiguous): {R.get("ext_profile") or "-"}\n'
           f'Alternative called edges vs core  L: {row["alternative_boundary_placements_L"] or "-"}   R: {row["alternative_boundary_placements_R"] or "-"}')
    fig.text(0.02, 0.012, txt, fontsize=8.5, va='bottom')
    P.provenance(fig, PROV)
    pdf.savefig(fig); plt.close(fig)


def page_summary(pdf):
    fams = list(S); fig = plt.figure(figsize=(10, 9.5))
    fig.text(0.02, 0.975, 'Local-MSA refinement pilot of six compounds_v4 E families (READ-ONLY, provisional)', fontsize=14, fontweight='bold', va='center')
    fig.text(0.02, 0.950, 'Gar = ' + SP['Gar'] + ', Mac = ' + SP['Mac'] + '.  Proposals only; v4 ids and coordinates kept as provenance.', fontsize=10, va='center')
    def f(v):
        try: return float(v)
        except Exception: return np.nan
    names = [f'{k} ({S[k]["G"]})' for k in fams]; y = np.arange(len(fams))[::-1]
    specs = [('A  Copies >= 80 % identical', [('pipeline rule vs v4 reference', 'share80_pipeline_copy_vs_reference', '#9C755F'), ('window vs v4 reference', 'share80_window_vs_reference', '#BAB0AC'),
                                              ('refined core', 'share80_refined_core', '#2F3E9E'), ('best refined profile (length variants)', 'share80_refined_best_profile', '#8C9BD9')], [0.20, 0.61, 0.34, 0.31]),
             ('B  Held-out half >= 80 %', [('v4 reference', 'heldout_share80_reference', '#BAB0AC'), ('refined on the other half', 'heldout_share80_refined_from_half_A', '#2F3E9E')], [0.62, 0.61, 0.34, 0.31]),
             ('C  NEG-motif windows >= 80 % (false)', [('v4 reference', ('NEG_false_share80_reference', 'motif'), '#E15759'), ('refined core', ('NEG_false_share80_refined_core', 'motif'), '#F4A3A4'),
                                                       ('all refined profiles', ('NEG_false_share80_refined_all_profiles', 'motif'), '#B07AA1')], [0.20, 0.17, 0.34, 0.31]),
             ('D  NEG-shuffle windows >= 80 % (false)', [('v4 reference', ('NEG_false_share80_reference', 'shuffle'), '#E15759'), ('refined core', ('NEG_false_share80_refined_core', 'shuffle'), '#F4A3A4'),
                                                         ('all refined profiles', ('NEG_false_share80_refined_all_profiles', 'shuffle'), '#B07AA1')], [0.62, 0.17, 0.34, 0.31])]
    for title, ser, rect in specs:
        ax = fig.add_axes(rect); h = 0.8 / len(ser)
        for i, (lab, key, col) in enumerate(ser):
            vals = []
            for k in fams:
                row = S[k]['row']
                if isinstance(key, tuple): vals.append(f(row[key[0]].split(key[1] + ' ')[1].split(' ')[0]))
                else: vals.append(f(row[key]))
            if not S[k]['R'].get('core'): pass
            ax.barh(y + 0.4 - h * (i + 0.5), vals, height=h, color=col, label=lab)
        ax.set_yticks(y); ax.set_yticklabels(names if rect[0] < 0.5 else [''] * len(names), fontsize=10); ax.set_xlim(0, 1.05)
        ax.set_xlabel('Share of windows >= 80 % identical', fontsize=11); ax.set_title(title, fontsize=12, loc='left')
        ax.legend(fontsize=8.5, loc='upper center', bbox_to_anchor=(0.5, -0.16), ncol=2, frameon=False)
    fig.text(0.02, 0.03, 'Mac_AC_E5 has no informative core (G-bounded (AC)n): refined shares are not applicable there (v4 kept).\nWindow = best placement within +-10 bp of the called copy, pipeline identity rule (length ratio >= 0.8).', fontsize=9)
    P.provenance(fig, PROV); pdf.savefig(fig); plt.close(fig)


with PdfPages(f'{OUT}/ALIGNMENTS_E_msa_refinement_2026-11-22.pdf') as pdf:
    page_summary(pdf)
    for fam, st in S.items(): page_family(pdf, fam, st)
print('pdf written')
