#!/usr/bin/env python3
"""ui_gallery.py (2026-11-21): GALLERY_unknown_interruptions_2026-11-21.pdf = one overview page (class shares of the incompletely
characterised interruption categories vs backgrounds) + five sequence / architecture examples chosen from the tables of ui_analyse.py:
  1 Gar_AC_E13 compound array (recurring E element, one locus)      2 Mac SAT01513_E12 compound junctions (recurrence across loci)
  3 Mac unannotated|TE_00002102 next to Micro_AC (microsatellite-like EDTA label)   4 Gar_UG001 (511-bp segment repeated in one array)
  5 Mac other:intron|none between Micro_AC runs (dominant edge, unresolved, high complexity)
Each example: architecture strip (catalogue runs by family class with strand, interruptions by class, E copies, EDTA TE features,
own detector stretches) + a sequence panel (dot plot of left flank 300 bp + interruption + right flank 300 bp, exact 10-mers, forward
and reverse complement; or E-copy positions across loci) + the sequence. Read-only; v4.9 provisional pending v4.9b.
usage: python -E -P ui_gallery.py"""
import sys, os, csv, gzip, collections, statistics as st
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ui_measure import Fa, IV, FUNC, V49, EX
from satutils.seq import rc
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
OUT = f'{EX}/unknown_interruptions_2026-11-21'; DATE = '2026-11-21'; TAG = f'unknown_interruptions_{DATE}'
plt.rcParams.update({'font.size': 10, 'axes.titlesize': 12, 'axes.labelsize': 11, 'xtick.labelsize': 10, 'ytick.labelsize': 10, 'legend.fontsize': 9, 'pdf.fonttype': 42})
CLS = {'E_element': ('#0072B2', 'recurring E element'), 'missed_tandem': ('#009E73', 'missed tandem segment'), 'TE_derived_cand': ('#D55E00', 'TE-derived candidate'),
       'compound_junction': ('#CC79A7', 'compound junction (E + other)'), 'unresolved': ('#7f7f7f', 'unresolved (>= 50 bp)'), 'unresolved_short': ('#c7c7c7', 'unresolved (< 50 bp)')}
RUNC = {'Micro_AC': '#1b8a8f', 'LowC_AC': '#e6a100', 'other': '#7b6fb0'}
SP = {'Gar': 'C. gariepinus', 'Mac': 'C. macrocephalus'}
def rd(p): return list(csv.DictReader(open(p, newline=''), delimiter='\t'))
def fc(F): return 'Micro_AC' if 'Micro_AC' in F else 'LowC_AC' if 'LowC_AC' in F else 'other'
def f(x):
    try: return float(x)
    except ValueError: return 0.0


def overview(pdf):
    R = rd(f'{OUT}/work/ui_class_shares_{DATE}.tsv'); ks = list(CLS)
    fig, axs = plt.subplots(2, 1, figsize=(10, 8.5)); fig.subplots_adjust(left=0.27, right=0.88, top=0.86, bottom=0.12, hspace=0.5)
    names = {'unannotated|none': 'unannotated | no TE', 'unannotated|TE': 'unannotated | TE id (< 0.5 cover)', 'other:intron|none': 'intron | no TE',
             'other:exon_CDS|none': 'exon / CDS | no TE', 'BG-local': 'BG-local windows 5-50 kb out', 'NEG-shuf': 'NEG-shuffled focus sequences', 'BG-int': 'other interruption classes'}
    for ax, G in zip(axs, ('Gar', 'Mac')):
        rows = [r for r in R if r['genome'] == G]
        for i, r in enumerate(rows):
            n = int(r['n']); left = 0
            for k in ks:
                v = int(r[k]) / n; ax.barh(i, v, left=left, color=CLS[k][0], edgecolor='white', linewidth=1.5, height=0.7); left += v
            ax.text(1.01, i, f'n = {n}', va='center', fontsize=10)
        ax.set_yticks(range(len(rows))); ax.set_yticklabels([names[r['set_or_category']] for r in rows]); ax.invert_yaxis(); ax.set_xlim(0, 1)
        ax.axhline(3.5, color='black', lw=0.8, ls='--'); ax.set_xlabel('share of interruptions'); ax.set_title(SP[G] + ' (' + G + ')', style='italic', loc='left')
        for s in ('top', 'right'): ax.spines[s].set_visible(False)
    fig.legend(handles=[Patch(color=CLS[k][0], label=CLS[k][1]) for k in ks], loc='upper center', ncol=3, bbox_to_anchor=(0.6, 0.955), frameon=False)
    fig.suptitle('What the incompletely characterised interruption nodes contain', fontsize=14, x=0.02, ha='left', y=0.995)
    fig.text(0.02, 0.01, 'above dashed line: focus graph nodes; below: backgrounds (BG-local / BG-int: E, detector and TE by coordinates; NEG-shuffled: sequence rules only). '
             'TE ids of microsatellite-like EDTA families are not TE evidence. SatChain v4.9, provisional pending v4.9b.', fontsize=8, wrap=True)
    pdf.savefig(fig); plt.close(fig)


class Layers:
    def __init__(s):
        s.fa = {G: Fa(f'{FUNC}/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa') for G in ('Gar', 'Mac')}
        s.cat = {}; s.E = {}; s.det = {}
        for G in ('Gar', 'Mac'):
            iv = IV()
            for r in rd(f'{V49}/run/cat59/59_catalogue_{G}.tsv'):
                iv.add(r['chrom'], int(r['start0']), int(r['end']), (r.get('family_v46') or r['family'], r['reverse_fraction']))
            s.cat[G] = iv.build()
            iv = IV(); stat = {r['element']: r['status'] for r in rd(f'{EX}/compounds_v4/{G}_elements.tsv')}
            for r in rd(f'{EX}/compounds_v4/{G}_element_copies.tsv'):
                if stat.get(r['element']) == 'element': iv.add(r['chrom'], int(r['start0']), int(r['end']), r['element'])
            s.E[G] = iv
            iv = IV()
            for r in csv.DictReader(gzip.open(f'{EX}/underdetected_2026-11-20/detector_scan_{G}.tsv.gz', 'rt'), delimiter='\t'):
                iv.add(r['chrom'], int(r['start']), int(r['end']), r['period_bp'])
            s.det[G] = iv.build()
        real = {r['element'] for r in rd(f'{EX}/e_survey_2026-11-20/elements_scanned.tsv') if r['kind'] == 'real'}
        for r in csv.DictReader(gzip.open(f'{EX}/e_survey_2026-11-20/occurrences.tsv.gz', 'rt'), delimiter='\t'):
            if r['element'] in real and r['genome'] in s.E: s.E[r['genome']].add(r['chrom'], int(r['start0']), int(r['end']), 'S:' + r['element'])
        for v in s.E.values(): v.build()
        s.mslike = {r['te_family'] for r in rd(f'{OUT}/work/ui_te_profile_{DATE}.tsv') if f(r['prim1_6_share_median']) >= 0.5}
        s.te = {}
    def load_te(s, wins):
        for G in ('Gar', 'Mac'):
            iv = IV(); W = [w for w in wins if w[0] == G]
            for l in gzip.open(f'{FUNC}/fClaHyb_{G}/fClaHyb_{G}_repeats_EDTA/fClaHyb_{G}.TEanno.sorted.gff3.gz', 'rt'):
                if l[0] == '#': continue
                x = l.split('\t')
                if len(x) < 9 or x[2] in ('repeat_region', 'target_site_duplication', 'long_terminal_repeat'): continue
                a, b = int(x[3]) - 1, int(x[4])
                if any(x[0] == c and a < e and b > st_ for _, c, st_, e in W):
                    i = x[8].find('Name='); nm = '_'.join(x[8][i + 5:].split(';')[0].split('_')[:2]) if i >= 0 else ''
                    iv.add(x[0], a, b, nm)
            s.te[G] = iv.build() if iv.d else iv


def strip(ax, L, G, c, a, b, INT, title, highlight=None):
    tracks = ['catalogue runs', 'interruptions', 'E copies', 'EDTA TE', 'detector stretches']
    for i, t in enumerate(tracks): ax.axhline(i, color='#eeeeee', lw=8, zorder=0)
    mw = (b - a) * 0.0015
    for s_, e_, (F, rf) in L.cat[G].q(c, a, b):
        col = RUNC[fc(F)]; ax.barh(0, max(e_ - s_, mw), left=s_, height=0.6, color=col, edgecolor='none')
        if e_ - s_ > (b - a) * 0.03: ax.text((max(s_, a) + min(e_, b)) / 2, -0.45, F.replace('MacSat', '').replace('GarSat', '') + ('  (-)' if f(rf) > 0.5 else '  (+)'), ha='center', va='bottom', fontsize=8)
    for x in INT:
        if x['genome'] != G or x['chrom'] != c or int(x['end']) < a or int(x['start0']) > b: continue
        col = CLS[x['class']][0] if x.get('class') in CLS else '#8c564b'
        ax.barh(1, max(int(x['end']) - int(x['start0']), mw), left=int(x['start0']), height=0.6, color=col, edgecolor='black' if highlight == x['uid'] else 'none', linewidth=1.5)
    for s_, e_, nm in L.E[G].q(c, a, b): ax.plot([s_, s_], [1.7, 2.3], color='black', lw=0.8)
    if L.te.get(G) and hasattr(L.te[G], 'st'):
        for s_, e_, nm in L.te[G].q(c, a, b): ax.barh(3, max(e_ - s_, mw), left=s_, height=0.5, color='#E69F00' if nm in L.mslike else '#7b3f00', edgecolor='none')
    for s_, e_, p in L.det[G].q(c, a, b): ax.barh(4, max(min(e_, b) - max(s_, a), mw), left=max(s_, a), height=0.4, color='#56B4E9', edgecolor='white', lw=0.5)
    ax.set_xlim(a, b); ax.set_ylim(4.6, -0.8); ax.set_yticks(range(len(tracks))); ax.set_yticklabels(tracks)
    ax.set_xlabel(f'{c} position (kb)'); ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, p: f'{v / 1000:,.1f}'))
    ax.set_title(title, loc='left')
    for s in ('top', 'right', 'left'): ax.spines[s].set_visible(False)


def dotplot(ax, s, i0, i1, title):
    k = 10; idx = collections.defaultdict(list)
    for i in range(len(s) - k + 1): idx[s[i:i + k]].append(i)
    fx, fy, rx, ry = [], [], [], []
    for j in range(len(s) - k + 1):
        w = s[j:j + k]
        for i in idx.get(w, ()): fx.append(i); fy.append(j)
        for i in idx.get(rc(w), ()): rx.append(i); ry.append(j)
    ax.axvspan(i0, i1, color='#fde0dd', zorder=0); ax.axhspan(i0, i1, color='#fde0dd', zorder=0)
    ax.scatter(fx, fy, s=0.6, color='black', lw=0, rasterized=True); ax.scatter(rx, ry, s=0.6, color='#D55E00', lw=0, rasterized=True)
    ax.set_xlim(0, len(s)); ax.set_ylim(len(s), 0); ax.set_aspect('equal', adjustable='box')
    ax.set_xlabel('position in flank + interruption + flank (bp)'); ax.set_ylabel('same sequence (bp)'); ax.set_title(title, loc='left')
    ax.legend(handles=[Line2D([], [], marker='s', ls='', color='black', label='identical 10-mer, same strand'), Line2D([], [], marker='s', ls='', color='#D55E00', label='identical 10-mer, reverse complement'),
                       Patch(color='#fde0dd', label='interruption')], loc='upper center', bbox_to_anchor=(0.5, -0.2), fontsize=8, frameon=False)


def seqtext(ax, x, lines):
    ax.axis('off'); s = x['seq']; w = 60; shown = s[:420]
    txt = '\n'.join(shown[i:i + w] for i in range(0, len(shown), w)) + ('\n...' if len(s) > 420 else '')
    ax.text(0, 1, '\n'.join(lines), va='top', fontsize=9.5, transform=ax.transAxes)
    ax.text(0, 0.52, f'sequence ({len(s)} bp, + strand of the genome):\n' + txt, va='top', fontsize=8, family='monospace', transform=ax.transAxes)


def legend_page(fig):
    h = [Patch(color=RUNC[k], label=f'run: {k.replace("other", "other satellite / gene array")}') for k in RUNC] + [Patch(color=CLS[k][0], label=CLS[k][1]) for k in CLS] + \
        [Patch(color='#8c564b', label='other interruption class (TE_insertion etc.)'), Line2D([], [], color='black', lw=1, label='E copy (provisional library)'),
         Patch(color='#E69F00', label='EDTA: microsatellite-like family'), Patch(color='#7b3f00', label='EDTA: other TE family'), Patch(color='#56B4E9', label='detector stretch (>= 300 bp)')]
    fig.legend(handles=h, loc='upper center', ncol=4, bbox_to_anchor=(0.5, 0.925), frameon=False, fontsize=8)


def page(pdf, L, ex, INT):
    G = ex['x']['genome']; x = ex['x']
    fig = plt.figure(figsize=(10, 9.5)); fig.suptitle(ex['title'], fontsize=14, x=0.02, ha='left', y=0.985)
    fig.text(0.02, 0.948, f"{SP[G]}", style='italic', fontsize=11); fig.text(0.16, 0.948, ex['sub'], fontsize=10)
    legend_page(fig)
    ax = fig.add_axes([0.2, 0.62, 0.77, 0.17]); strip(ax, L, G, x['chrom'], ex['win'][0], ex['win'][1], INT, ex['strip_title'], highlight=x['uid'])
    ax2 = fig.add_axes([0.08, 0.17, 0.4, 0.36])
    if ex.get('multi'):
        ex['multi'](ax2)
    else:
        fl = 300; s = L.fa[G].get(x['chrom'], int(x['start0']) - fl, int(x['end']) + fl); dotplot(ax2, s, fl, fl + int(x['bp']), ex['dot_title'])
    ax3 = fig.add_axes([0.54, 0.05, 0.44, 0.5]); seqtext(ax3, x, ex['lines'])
    fig.text(0.02, 0.01, 'SatChain v4.9 architecture_v49, provisional pending v4.9b; read-only audit ' + DATE, fontsize=8)
    pdf.savefig(fig); plt.close(fig)


def main():
    I = rd(f'{OUT}/INTERRUPTIONS_{TAG}.tsv'); S = rd(f'{OUT}/work/ui_seqs_{DATE}.tsv')
    F = [x for x in I if x['set'] == 'FOCUS']; cls = {x['uid']: x for x in I}
    INT = [dict(x, **({'class': cls[x['uid']]['class']} if x['uid'] in cls else {})) for x in S if x['set'] in ('FOCUS', 'BG-int')]
    ER = rd(f'{OUT}/work/ui_E_recurrence_{DATE}.tsv'); GR = rd(f'{OUT}/GROUPS_{TAG}.tsv')
    exs = []
    # 1 Gar_AC_E13
    xs = sorted([x for x in F if x['genome'] == 'Gar' and x['E_top'] == 'Gar_AC_E13' and x['class'] == 'E_element'], key=lambda y: int(y['start0']))
    x = xs[len(xs) // 2]; c0 = int(x['start0'])
    exs.append(dict(x=x, win=(c0 - 2500, c0 + 2500), title='1  Recurring E element: Gar_AC_E13 between LowC_AC and Micro_AC runs',
                    sub=f"{len(xs)} interruptions = Gar_AC_E13 copies, all in locus {x['locus_id']} ({x['chrom']}); none elsewhere (1 independent locus)",
                    strip_title=f"{x['locus_id']}: 5-kb window (outlined = example)", dot_title='flanks + interruption dot plot',
                    lines=[f"example {x['uid']}  {x['category']}", f"{x['chrom']}:{x['start0']}-{x['end']}", f"left {x['left_run_label']}{x['left_run_strand']}   right {x['right_run_label']}{x['right_run_strand']}",
                           f"class: {x['class']} ({x['class_evidence']})", 'graph nodes affected: unannotated|none and intron|none', 'next to LowC_AC / Micro_AC (one compound array)']))
    # 2 SAT01513_E12 compound junctions in Mac
    xs = [x for x in F if x['genome'] == 'Mac' and x['E_top'] == 'S:SAT01513_E12' and x['class'] == 'compound_junction']
    er = next(r for r in ER if r['genome'] == 'Mac' and r['E_element'] == 'S:SAT01513_E12' and r['class_'] == 'compound_junction')
    x = sorted(xs, key=lambda y: abs(int(y['bp']) - 742))[0]; c0, c1 = int(x['start0']), int(x['end'])
    def multi(ax, xs=xs):
        L_ = LAY; seen = set(); rows = []
        for y in sorted(xs, key=lambda y: (y['chrom'], int(y['start0']))):
            if y['locus_id'] in seen or int(y['bp']) > 1500: continue
            seen.add(y['locus_id']); rows.append(y)
        rows = rows[:14]
        for i, y in enumerate(rows):
            a, b = int(y['start0']), int(y['end']); ax.plot([0, b - a], [i, i], color='#7f7f7f', lw=4, solid_capstyle='butt')
            for s_, e_, nm in L_.E['Mac'].q(y['chrom'], a, b):
                ax.plot([max(0, s_ - a), min(b, e_) - a], [i, i], color='#0072B2' if nm == 'S:SAT01513_E12' else 'black', lw=8, solid_capstyle='butt')
        ax.set_yticks(range(len(rows))); ax.set_yticklabels([f"{y['chrom'].replace('C_mac_', '')} {int(y['start0']) / 1e6:.2f} Mb" for y in rows], fontsize=8)
        ax.invert_yaxis(); ax.set_xlabel('position in the interruption (bp, + strand)'); ax.set_title('E copies in junctions <= 1.5 kb, one per locus', loc='left')
        ax.legend(handles=[Patch(color='#7f7f7f', label='interruption'), Patch(color='#0072B2', label='SAT01513_E12 copy'), Patch(color='black', label='other E copy')],
                  loc='upper center', bbox_to_anchor=(0.5, -0.15), ncol=3, fontsize=8, frameon=False)
        for s in ('top', 'right'): ax.spines[s].set_visible(False)
    exs.append(dict(x=x, win=(c0 - 3000, c1 + 3000), multi=multi, title='2  Compound junction: E element SAT01513_E12 + unique sequence, many loci',
                    sub=f"{er['interruptions']} interruptions, {er['loci']} loci, {er['chromosomes']} chromosomes; flanks {er['flank_classes']}",
                    strip_title=f"{x['locus_id']}: example junction (outlined)",
                    lines=[f"example {x['uid']}  {x['category']}", f"{x['chrom']}:{x['start0']}-{x['end']}", f"left {x['left_run_label']}{x['left_run_strand']}   right {x['right_run_label']}{x['right_run_strand']}",
                           f"class: {x['class']} ({x['class_evidence']})", 'the E copy recurs; the rest of the junction does not', '(no two junctions share >= 80 % NW identity)']))
    # 3 TE_00002102
    xs = [x for x in F if x['genome'] == 'Mac' and x['te_id'] == 'TE_00002102' and x['category'] == 'unannotated|TE' and 'Micro_AC' in x['left_run_label'] and 'Micro_AC' in x['right_run_label'] and 150 <= int(x['bp']) <= 400]
    x = xs[len(xs) // 2]; c0, c1 = int(x['start0']), int(x['end'])
    exs.append(dict(x=x, win=(c0 - 1500, c1 + 1500), title='3  unannotated|TE_00002102 next to Micro_AC: the "TE" is an AC repeat',
                    sub='EDTA LTR/unknown TE_00002102: 45,168 Mac copies, median 1-6 bp primitive share 0.84, AC/GT dinucleotides 0.88',
                    strip_title=f"{x['locus_id']}: 3 kb around the example (outlined)", dot_title='flanks + interruption dot plot',
                    lines=[f"example {x['uid']}  {x['category']} (TE_00002102)", f"{x['chrom']}:{x['start0']}-{x['end']}", f"left {x['left_run_label']}{x['left_run_strand']}   right {x['right_run_label']}{x['right_run_strand']}",
                           f"TE cover (graph) {x['TE_frac_graph']}; class: {x['class']}", 'graph edge MacSatMicro_AC+ -> unannotated|TE_00002102+ (z_order 7.9):', 'TE_00002102 copies lie within 1 kb of Micro/LowC_AC 9.8 % vs 0.9 % random']))
    # 4 Gar_UG001
    g = next(r for r in GR if r['group'] == 'Gar_UG001'); mem = sorted([x for x in F if x['group'] == 'Gar_UG001'], key=lambda y: int(y['start0'])); x = mem[0]
    exs.append(dict(x=x, win=(int(mem[0]['start0']) - 2000, int(mem[-1]['end']) + 2000), title='4  A 511-bp segment repeated 9 times inside one array (Gar_UG001)',
                    sub=f"{g['members']} members, locus {mem[0]['locus_id']}, {g['independent_loci_10kb']} positions > 10 kb apart; flanks {g['flank_families_top']}",
                    strip_title=f"{mem[0]['locus_id']}: all 9 members", dot_title='flanks + first member dot plot',
                    lines=[f"example {x['uid']}  {x['category']}", f"{x['chrom']}:{x['start0']}-{x['end']}", f"left {x['left_run_label']}{x['left_run_strand']}   right {x['right_run_label']}{x['right_run_strand']}",
                           f"class: {x['class']} ({x['class_evidence'][:60]})", 'same-array recurrence: a long unit of the array,', 'not a sequence shared between arrays']))
    # 5 Mac intron|none unresolved between Micro_AC
    xs = [x for x in F if x['genome'] == 'Mac' and x['category'] == 'other:intron|none' and x['class'] == 'unresolved' and 'Micro_AC' in x['left_run_label'] and 'Micro_AC' in x['right_run_label']]
    xs.sort(key=lambda y: int(y['bp'])); x = xs[len(xs) // 2]; c0, c1 = int(x['start0']), int(x['end'])
    exs.append(dict(x=x, win=(c0 - 1500, c1 + 1500), title='5  Dominant edge Micro_AC <-> intron|none: unique, high-complexity spacer',
                    sub=f"{len(xs)} such Mac interruptions (median {int(st.median(int(y['bp']) for y in xs))} bp); no recurrence across loci; z_order of the edges -1.2 to 1.8",
                    strip_title=f"{x['locus_id']}: 3 kb around the example (outlined)", dot_title='flanks + interruption dot plot',
                    lines=[f"example {x['uid']}  {x['category']}", f"{x['chrom']}:{x['start0']}-{x['end']}", f"left {x['left_run_label']}{x['left_run_strand']}   right {x['right_run_label']}{x['right_run_strand']}",
                           f"dinucleotide entropy {x['dient_mean']} bits (max 4); GC {x['GC']}", f"class: {x['class']}", 'the interruption lies in a gene intron (LiftOn)']))
    global LAY
    LAY = Layers(); LAY.load_te([(e['x']['genome'], e['x']['chrom'], e['win'][0], e['win'][1]) for e in exs])
    with PdfPages(f'{OUT}/GALLERY_{TAG}.pdf') as pdf:
        overview(pdf)
        for e in exs: page(pdf, LAY, e, INT)
    print('written', f'{OUT}/GALLERY_{TAG}.pdf')


if __name__ == '__main__':
    main()
