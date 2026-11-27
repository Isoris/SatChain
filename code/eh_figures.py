"""eh_figures.py (2026-11-23) - figures for the E hierarchy / E71 lane: FIGURES_E_hierarchy_E71_2026-11-23.pdf + 450-dpi PNGs in png/.
Needs the outputs of eh_periodic_units.py and eh_e71_test.py. usage: python -I -B code/eh_figures.py"""
import os, sys, collections
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from eh_e71_core import *
plt = setup_plot()
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Rectangle, Patch
from matplotlib.lines import Line2D

plt.rcParams.update({'font.size': 11, 'axes.titlesize': 13, 'axes.labelsize': 12, 'xtick.labelsize': 11, 'ytick.labelsize': 11, 'legend.fontsize': 10.5})
MAC = r'$\it{C.\ macrocephalus}$'; GAR = r'$\it{C.\ gariepinus}$'
SPN = {'Mac': MAC, 'Gar': GAR}
COL = {'PROVISIONAL': '#3b75af', 'NOT SUPPORTED': '#b5b5b5', 'priority': '#c0504d'}
PRIORITY = ('Mac_AG_E2', 'Mac_AC_E6', 'Mac_AC_E12')
DIAG = {'Mac_AG_E2': 'C', 'Mac_AC_E6': 'G', 'Mac_AC_E12': 'T'}
FOOT = 'exploratory, v4 E catalogue (pending v4.9b + validated models); lane E_hierarchy_E71_2026-11-23'


def save(fig, pdf, name):
    fig.text(0.01, 0.005, FOOT, fontsize=8.5, color='#666666')
    fig.savefig(f'{PNG}/{name}.png', dpi=450); pdf.savefig(fig); plt.close(fig)


def page_periodic_support(pdf):
    lay = read_tsv(f'{RES}/PERIODIC_UNIT_LAYER_2026-11-23.tsv')
    sel = [r for r in lay if r['old_E_id_alias'] in PRIORITY] + [r for r in lay if r['status'] == 'PROVISIONAL'] + \
          sorted([r for r in lay if r['status'] != 'PROVISIONAL' and r['old_E_id_alias'] not in PRIORITY and r['copies_tested'] not in ('', '0')
                  and int(r['copies_tested']) >= 30], key=lambda r: -int(r['copies_tested']))[:6]
    fig = plt.figure(figsize=(10, 11.5))
    ax = fig.add_axes([0.35, 0.45, 0.40, 0.46])
    y = np.arange(len(sel))[::-1]
    for yy, r in zip(y, sel):
        nt = int(r['copies_tested'] or 0); sh = float(r['copy_support_share'] or 0)
        s2 = int(r['copies_supporting_any_period_pm2_sensitivity'] or 0) / nt if nt else 0
        c = COL['priority'] if r['old_E_id_alias'] in PRIORITY else COL[r['status']]
        ax.barh(yy, sh, color=c, height=0.62)
        ax.plot([s2], [yy], marker='o', mfc='white', mec='black', ms=7, zorder=3)
        lab = 'PROVISIONAL' if r['status'] == 'PROVISIONAL' else 'not supported'
        ax.text(1.03, yy, f"{lab}: {r['arrays_supporting']} of {r['arrays_with_ge2_tested']}", va='center', fontsize=9.5, transform=ax.get_yaxis_transform())
    ax.set_yticks(y)
    ax.set_yticklabels([f"{r['old_E_id_alias']}  {r['period_bp']} bp {r['unit_consensus'] or '-'}  n {r['copies_tested']}" for r in sel], fontsize=10)
    ax.axvline(0.5, color='black', ls='--', lw=1); ax.text(0.5, len(sel) - 0.3, 'PROVISIONAL needs >= 0.50', ha='center', fontsize=10)
    ax.text(1.03, len(sel) - 0.3, 'status: arrays >= 50 %\nof arrays with >= 2 copies', fontsize=9, transform=ax.get_yaxis_transform(), va='bottom')
    ax.set_xlim(0, 1); ax.set_xlabel('share of tested copies with the period\n(lag identity >= 0.8 and above the host period)')
    ax.set_title('A  Copy-level support for the periodic unit (old E id kept as alias)', loc='left', x=-0.78, fontsize=12)
    ax.legend(handles=[Patch(color=COL['priority'], label='priority family (AG_E2 / AC_E6 / AC_E12)'), Patch(color=COL['PROVISIONAL'], label='PROVISIONAL periodic unit'),
                       Patch(color=COL['NOT SUPPORTED'], label='NOT SUPPORTED'),
                       Line2D([], [], marker='o', mfc='white', mec='black', ls='', label='sensitivity: any period p-2..p+2 (not used for status)')],
              loc='upper center', bbox_to_anchor=(0.1, -0.16), ncol=2, fontsize=9.5, frameon=False)
    # B: per-array support, priority families
    arr = read_tsv(f'{RES}/PERIODIC_UNIT_ARRAYS_2026-11-23.tsv')
    ax2 = fig.add_axes([0.11, 0.06, 0.36, 0.22])
    data = []
    for f in PRIORITY:
        v = [float(a['support_share']) for a in arr if a['old_E_id_alias'] == f and a['copies_tested'] not in ('', '0') and int(a['copies_tested']) >= 2]
        data.append(v)
    parts = ax2.violinplot(data, positions=range(len(PRIORITY)), showmedians=True, widths=0.8)
    for b in parts['bodies']: b.set_facecolor(COL['priority']); b.set_alpha(0.45)
    rng = np.random.default_rng(11)
    for i, v in enumerate(data): ax2.scatter(i + rng.uniform(-0.12, 0.12, len(v)), v, s=6, color='black', alpha=0.4)
    ax2.axhline(0.5, color='black', ls='--', lw=1)
    ax2.set_xticks(range(len(PRIORITY))); ax2.set_xticklabels([f'{f}\n{len(d)} arrays' for f, d in zip(PRIORITY, data)], fontsize=10)
    ax2.set_ylabel('per-array share of copies\nwith the period'); ax2.set_ylim(-0.03, 1.03)
    ax2.set_title('B  Per SAT array (>= 2 tested copies)', loc='left')
    # C: diagnostic-base spacing inside copies
    ax3 = fig.add_axes([0.60, 0.06, 0.37, 0.22])
    sp = spacing_data()
    cols = {'Mac_AG_E2': '#c0504d', 'Mac_AC_E6': '#d1803a', 'Mac_AC_E12': '#7f5fa8'}
    xs = np.arange(4, 17)
    for k, f in enumerate(PRIORITY):
        c = collections.Counter(sp[f]); tot = max(1, sum(c.values()))
        ax3.plot(xs, [c[x] / tot for x in xs], marker='o', color=cols[f], label=f"{f}: '{DIAG[f]}' (n = {tot})")
    ax3.axvline(10, color='#888888', ls=':', lw=1); ax3.axvline(12, color='#888888', ls=':', lw=1)
    ax3.text(9.8, 0.385, 'reference 10', ha='right', fontsize=9, color='#555555'); ax3.text(12.2, 0.385, 'reference 12', ha='left', fontsize=9, color='#555555')
    ax3.set_ylim(0, 0.40)
    ax3.set_xlabel('bp between consecutive non-host bases'); ax3.set_ylabel('share of spacings')
    ax3.set_title('C  Non-host base spacing in copies', loc='left'); ax3.legend(fontsize=9, loc='upper left', bbox_to_anchor=(0.0, 0.95), frameon=False)
    fig.suptitle(f'Periodic / minisatellite-like unit layer\n{MAC} and {GAR} E families with the nested verdict "periodic variant"', fontsize=13, y=0.99)
    save(fig, pdf, 'P1_periodic_unit_layer')


def spacing_data():
    rows = [r for r in read_tsv(f'{RES}/_periodic_copies.tsv.gz') if r['E_family'] in PRIORITY]
    fa = Fai('Mac'); out = collections.defaultdict(list); bylg = collections.defaultdict(list)
    for r in rows: bylg[r['LG']].append(r)
    for lg, lst in bylg.items():
        ch = fa.chrom(lg).decode()
        for r in lst:
            s = ch[int(r['E_start']):int(r['E_end'])]
            if r['strand'] == '-': s = rc(s)
            pos = [i for i, b in enumerate(s) if b == DIAG[r['E_family']]]
            out[r['E_family']] += [b - a for a, b in zip(pos, pos[1:])]
    return out


def page_periodic_examples(pdf):
    rows = [r for r in read_tsv(f'{RES}/_periodic_copies.tsv.gz') if r['E_family'] in PRIORITY and r['testable'] == '1']
    fa = Fai('Mac'); rng = np.random.default_rng(11)
    fig = plt.figure(figsize=(10, 12.5)); ax = fig.add_axes([0.02, 0.06, 0.96, 0.87]); ax.axis('off')
    y = 0.98; chs = {}
    for f in PRIORITY:
        ref = next(r for r in read_tsv(f'{EPM}/E_NESTED_PERIODICITY_2026-11-23.tsv') if r['E_family'] == f)['reference']
        ax.text(0, y, f'{f}  reference {ref}  (diagnostic base {DIAG[f]} coloured)', fontsize=12, weight='bold', transform=ax.transAxes); y -= 0.035
        for lab, val in (('copies WITH the period', '1'), ('copies WITHOUT the period', '0')):
            pick = [r for r in rows if r['E_family'] == f and r['supports'] == val]
            pick = [pick[i] for i in rng.choice(len(pick), size=min(4, len(pick)), replace=False)]
            ax.text(0.01, y, lab, fontsize=11, style='italic', transform=ax.transAxes); y -= 0.03
            for r in pick:
                if r['LG'] not in chs: chs[r['LG']] = fa.chrom(r['LG']).decode()
                s = chs[r['LG']][int(r['E_start']):int(r['E_end'])]
                if r['strand'] == '-': s = rc(s)
                x0 = 0.03
                for i, b in enumerate(s):
                    ax.text(x0 + i * 0.0135, y, b, family='monospace', fontsize=11, color='#c0504d' if b == DIAG[f] else '#333333',
                            weight='bold' if b == DIAG[f] else 'normal', transform=ax.transAxes)
                ax.text(0.63, y, f"{r['SAT_array']}  lag-{r['period_bp']} id {r['lagid_p']} / host {r['host_div_max']}", fontsize=9.5, transform=ax.transAxes)
                y -= 0.028
            y -= 0.01
        y -= 0.02
    fig.suptitle(f'{MAC} periodic E families: real copies (strand-corrected), period present vs absent', fontsize=13, y=0.985)
    save(fig, pdf, 'P2_periodic_copy_examples')


def load_units():
    U = read_tsv(f'{RES}/E71_ARRAY_UNITS_2026-11-23.tsv')
    for u in U:
        d = u['downstream20_AC']; up = u['unit24_AC']
        if u['token'].startswith('J'): u['cls'] = 'J47 junction unit'
        elif up.startswith('CACACACACA'): u['cls'] = 'E320 (3\' half of E71)'
        elif d.startswith('GTCT'): u['cls'] = 'E71 + GTCT'
        elif d.startswith('GTCA'): u['cls'] = 'E71 + GTCA'
        elif d.startswith('CTCA'): u['cls'] = 'E71 + CTCA'
        elif d.startswith('CACA'): u['cls'] = 'E71 + CACA'
        else: u['cls'] = 'E71 other 3\' end'
    return U


UCOL = {'E71 + GTCT': '#3b75af', 'E71 + CTCA': '#5b9e4d', 'E71 + CACA': '#d1803a', 'E71 + GTCA': '#7f5fa8', "E71 other 3' end": '#8c8c8c',
        "E320 (3' half of E71)": '#e3b505', 'J47 junction unit': '#c0504d'}


def page_array_map(pdf):
    U = load_units(); B = read_tsv(f'{RES}/E71_ARRAY_BEST_BLOCK_2026-11-23.tsv')
    fig = plt.figure(figsize=(10, 8.5))
    ax = fig.add_axes([0.10, 0.42, 0.87, 0.47])
    for k, (s, e) in enumerate(MODULES_G):
        ax.add_patch(Rectangle((s / 1e3, 0.6), (e - s) / 1e3, 0.25, color='#e6e6e6'))
        ax.text((s + e) / 2e3, 0.95 if e - s < 300 else 0.73, f'module {6 - k}\n{e - s} bp', ha='center', va='center', fontsize=9.5)
    for b in JUNCTIONS_G:
        ax.add_patch(Rectangle((b / 1e3, 0.55), JLEN / 1e3, 0.35, color=UCOL['J47 junction unit']))
    for u in U:
        x = int(u['genome_start0']) / 1e3
        ax.plot([x, x], [0.0, 0.45], color=UCOL[u['cls']], lw=2.2)
    ga = [int(b['unit_a_genome_start0']) / 1e3 for b in B]; gb = [int(b['unit_b_genome_start0']) / 1e3 for b in B]
    if B:
        ax.add_patch(Rectangle((min(ga), -0.32), max(ga) - min(ga) + 0.024, 0.18, color='#3b75af', alpha=0.25))
        ax.add_patch(Rectangle((min(gb), -0.32), max(gb) - min(gb) + 0.024, 0.18, color='#3b75af', alpha=0.25))
        for xa, xb in zip(ga, gb):
            mid = (xa + xb) / 2; h = 0.35 + 0.0
            t = np.linspace(0, 1, 30)
            ax.plot(xa + (xb - xa) * t, -0.34 - 0.5 * np.sin(np.pi * t) * (abs(xb - xa) / max(1e-9, max(abs(np.array(gb) - np.array(ga))))), color='#3b75af', lw=0.7, alpha=0.8)
        ax.text(min(ga), -0.2, f'best block copy A ({len(B)} aligned units)', fontsize=9.5, va='center')
        ax.text(min(gb), -0.2, 'best block copy B', fontsize=9.5, va='center')
    ax.set_xlim(368.95, 373.6); ax.set_ylim(-0.95, 1.08); ax.set_yticks([])
    ax.set_xlabel('C_mac_LG22 position (kb; genome + strand; E71 is read on the - strand as (AC)n)')
    ax.set_title('A  E71 units, 47-bp junctions (J47) and the best recurring block', loc='left', fontsize=12)
    fig.suptitle(f'{MAC} Mac_SAT01513, C_mac_LG22 368.996-373.543 kb (compounds_v4 block 9607)', fontsize=13, y=0.975)
    ax.legend(handles=[Patch(color=c, label=l) for l, c in UCOL.items()] + [Patch(color='#e6e6e6', label='module (between junctions)'),
                       Line2D([], [], color='#3b75af', lw=1, label='aligned unit pair (best block)')], ncol=3, fontsize=9.5, loc='upper center',
              bbox_to_anchor=(0.5, -0.13), frameon=False)
    # B: tract lengths along the array (AC order)
    ax2 = fig.add_axes([0.10, 0.09, 0.87, 0.16])
    xs = [int(u['genome_start0']) / 1e3 for u in U if u['tract_to_next_bp'] != '']
    ts = [int(u['tract_to_next_bp']) / 2 for u in U if u['tract_to_next_bp'] != '']
    cs = [UCOL[u['cls']] for u in U if u['tract_to_next_bp'] != '']
    ax2.scatter(xs, ts, c=cs, s=22)
    ax2.set_xlim(368.95, 373.6); ax2.set_ylabel('(AC)n to next\nunit (AC units)'); ax2.set_xlabel('C_mac_LG22 position (kb)')
    ax2.set_title('B  Intervening (AC)n tract length after each unit (colour = unit class above)', loc='left', fontsize=12)
    save(fig, pdf, 'P3_E71_array_map')


def page_test(pdf):
    d = np.load(f'{RES}/_e71_figdata.npz'); T = float(d['T'])
    trows = read_tsv(f'{RES}/E71_ARRAY_TEST_2026-11-23.tsv'); cs = read_tsv(f'{RES}/E71_ARRAY_CONTROLS_SUMMARY_2026-11-23.tsv')
    ctrl = read_tsv(f'{RES}/E71_ARRAY_CONTROLS_2026-11-23.tsv')
    fig = plt.figure(figsize=(10, 12))
    ax = fig.add_axes([0.09, 0.62, 0.86, 0.30])
    nul = [('NEG-shuffle (within module, primary)', d['Tsh'], '#3b75af'), ('NEG-shuffle-global (secondary)', d['Tglob'], '#7f5fa8'),
           ('NEG-phase-insert (post-hoc)', d['Tin'], '#5b9e4d'), ('NEG-phase re-read (predeclared, primary)', d['Tph'], '#d1803a')]
    allv = np.concatenate([v for _, v, _ in nul] + [d['Tshift'], [T]]); bins = np.linspace(0, np.percentile(allv, 99.5) * 1.05, 70)
    for lab, v, c in nul:
        ax.hist(v, bins=bins, histtype='stepfilled', alpha=0.35, color=c, label=f'{lab}: median {np.median(v):.0f}')
    ax.hist(d['Tshift'], bins=bins, histtype='step', color='black', lw=1.4, label=f'observed under +-2 bp boundary / phase shifts (200)')
    ax.axvline(T, color='#c0504d', lw=2.5); ax.text(T, ax.get_ylim()[1] * 0.92, f'  observed T = {T:.1f}', color='#c0504d', fontsize=11)
    ax.set_xlabel('T = best non-overlapping local alignment score of the unit string'); ax.set_ylabel('draws')
    ax.set_title('A  array_architecture_test: observed vs NEG- nulls (1000 draws each)', loc='left'); ax.legend(fontsize=9.5, loc='upper right')
    # B: controls
    ax2 = fig.add_axes([0.09, 0.33, 0.40, 0.21])
    names = [c['control'] for c in cs if not c['control'].startswith('OBSERVED')]
    x = np.arange(len(names))
    ax2.bar(x - 0.27, [float(c['call_rate']) for c in cs if c['control'] in names], width=0.26, color='#d1803a', label='predeclared rule (incl. NEG-phase)')
    ax2.bar(x, [float(c['call_rate_posthoc']) for c in cs if c['control'] in names], width=0.26, color='#5b9e4d', label='post-hoc 1 rule (NEG-phase-insert)')
    shr = [np.mean([float(c['P_NEG_shuffle']) <= 0.05 for c in ctrl if c['control'] == n]) for n in names]
    ax2.bar(x + 0.27, shr, width=0.26, color='#3b75af', label='NEG-shuffle P <= 0.05 only')
    for xx, v in zip(x, shr): ax2.text(xx + 0.27, v + 0.02, f'{v:.2f}', ha='center', fontsize=9)
    ax2.text(-0.4, 0.5, 'predeclared and post-hoc 1:\n0 calls in every group', fontsize=9.5)
    ax2.set_xticks(x); ax2.set_xticklabels([n.replace('NEG-DNA-shuffle-background', 'NEG-DNA-\nshuffle').replace('POS-planted-', 'POS-planted\n') for n in names], fontsize=10)
    ax2.set_ylim(0, 1.05); ax2.set_ylabel('call rate (20 synthetic arrays)'); ax2.legend(fontsize=9.5, loc='upper left')
    ax2.set_title('B  NEG- / POS- synthetic arrays', loc='left')
    # C: control T vs observed
    ax3 = fig.add_axes([0.58, 0.33, 0.38, 0.21])
    for i, n in enumerate(names):
        v = [float(c['T']) for c in ctrl if c['control'] == n]
        ax3.scatter(np.full(len(v), i) + np.random.default_rng(i).uniform(-0.15, 0.15, len(v)), v, s=14, color='#555555')
    ax3.axhline(T, color='#c0504d', lw=2); ax3.text(len(names) - 0.5, T, ' observed', color='#c0504d', va='bottom', ha='right', fontsize=10)
    ax3.set_xticks(range(len(names))); ax3.set_xticklabels([n.replace('NEG-DNA-shuffle-background', 'NEG-DNA-\nshuffle').replace('POS-planted-', 'POS-planted\n') for n in names], fontsize=10)
    ax3.set_ylabel('T'); ax3.set_title('C  T of synthetic arrays', loc='left')
    # D: text results
    ax4 = fig.add_axes([0.04, 0.03, 0.92, 0.25]); ax4.axis('off')
    lines = []
    for r in trows[:3]:
        lines.append(f"{r['test']}: {r['status']}")
        lines.append(f"    {r['statistic']}")
        lines.append(f"    P NEG-shuffle {r['P_NEG_shuffle'] or '-'} | P NEG-phase {r['P_NEG_phase'] or '-'} | {r['q_or_P_call']} | shift robustness {r['shift_robust_share']}")
    sh_only = float(np.mean([(1 + (d['Tsh'] >= t).sum()) / (len(d['Tsh']) + 1) <= 0.05 for t in d['Tshift']]))
    lines.append(f"order component alone: share of 200 shift draws with P NEG-shuffle <= 0.05 = {sh_only:.2f}")
    ax4.text(0, 1, 'D  Results (short_spacing_test kept unchanged; array test reported separately)', fontsize=12, weight='bold', va='top', transform=ax4.transAxes)
    ax4.text(0, 0.86, '\n'.join(lines), fontsize=9.6, family='DejaVu Sans Mono', va='top', transform=ax4.transAxes)
    ax4.text(0, 0.02, 'Local within-array architecture only: not a genome-wide E71 HMM validation; no mechanism or ancestry implied.', fontsize=10.5, style='italic', transform=ax4.transAxes)
    fig.suptitle(f'{MAC} Mac_SAT01513: E71 array-level module test with phase-aware NEG- and POS- controls', fontsize=13, y=0.985)
    save(fig, pdf, 'P4_E71_array_test')


def page_block_seq(pdf):
    B = read_tsv(f'{RES}/E71_ARRAY_BEST_BLOCK_2026-11-23.tsv'); U = {int(u['order_AC']): u for u in load_units()}
    n = len(B); fig = plt.figure(figsize=(10, max(6, 0.32 * n + 2.5))); ax = fig.add_axes([0.02, 0.03, 0.96, 0.88]); ax.axis('off')
    for xx, lab in ((0.0, 'copy A start'), (0.17, "3' end + tract (20 bp, AC reading)"), (0.47, 'copy B start'), (0.64, "3' end + tract"), (0.915, 'tract A/B')):
        ax.text(xx, 1.0, lab, fontsize=9.5, weight='bold', transform=ax.transAxes, va='top')
    for k, b in enumerate(B):
        y = 0.96 - k * (0.93 / max(n, 1))
        ua, ub = U[int(b['unit_a_order'])], U[int(b['unit_b_order'])]
        da, db = ua['downstream20_AC'], ub['downstream20_AC']
        ax.text(0.0, y, f"{ua['genome_start0']:>9}", fontsize=9.5, family='DejaVu Sans Mono', transform=ax.transAxes, color=UCOL[ua['cls']])
        ax.text(0.47, y, f"{ub['genome_start0']:>9}", fontsize=9.5, family='DejaVu Sans Mono', transform=ax.transAxes, color=UCOL[ub['cls']])
        for i, (x, z) in enumerate(zip(da, db)):
            c = '#c0504d' if x != z else '#222222'
            ax.text(0.17 + i * 0.0135, y, x, fontsize=9.5, family='DejaVu Sans Mono', color=c, transform=ax.transAxes)
            ax.text(0.64 + i * 0.0135, y, z, fontsize=9.5, family='DejaVu Sans Mono', color=c, transform=ax.transAxes)
        ax.text(0.925, y, f"{b['unit_a_tract']}/{b['unit_b_tract']}", fontsize=9.5, family='DejaVu Sans Mono', transform=ax.transAxes)
    fig.suptitle(f'{MAC} E71 best recurring block: aligned unit pairs\nred = differing base; genome start coloured by unit class (as on the array map); tract in bp', fontsize=12, y=0.99)
    save(fig, pdf, 'P5_E71_best_block_sequence')


def page_posthoc(pdf):
    d = np.load(f'{RES}/_e71_posthoc3_figdata.npz'); Zobs = float(d['Zobs'])
    p2 = read_tsv(f'{RES}/E71_ARRAY_POSTHOC2_2026-11-23.tsv'); p3 = read_tsv(f'{RES}/E71_ARRAY_POSTHOC3_2026-11-23.tsv')[0]
    c2 = read_tsv(f'{RES}/E71_ARRAY_POSTHOC2_CONTROLS_2026-11-23.tsv')
    fig = plt.figure(figsize=(10, 11.5))
    ax = fig.add_axes([0.09, 0.60, 0.55, 0.31])
    allz = np.concatenate([d['Zph'], d['Zin'], d['Zs'], [Zobs]]); bins = np.linspace(min(allz.min(), -3) - 0.2, max(allz.max(), 6) + 0.2, 50)
    ax.hist(d['Zph'], bins=bins, alpha=0.4, color='#d1803a', label=f"NEG-phase re-read arrays (200): median {np.median(d['Zph']):.1f}")
    ax.hist(d['Zin'], bins=bins, alpha=0.4, color='#5b9e4d', label=f"NEG-phase-insert arrays (200): median {np.median(d['Zin']):.1f}")
    ax.hist(d['Zs'], bins=bins, histtype='step', color='black', lw=1.4, label=f"observed under +-2 bp shifts (100): median {np.median(d['Zs']):.1f}")
    ax.axvline(Zobs, color='#c0504d', lw=2.5); ax.text(Zobs, ax.get_ylim()[1] * 0.9, f' observed Z = {Zobs:.1f}', color='#c0504d')
    ax.set_xlabel('order excess Z = (T - mean of 100 within-module shuffles) / SD'); ax.set_ylabel('arrays')
    ax.set_title('A  Post-hoc 3: order excess vs phase-aware position nulls', loc='left'); ax.legend(fontsize=9, loc='upper left', bbox_to_anchor=(0, -0.17), frameon=False)
    ax2 = fig.add_axes([0.73, 0.60, 0.24, 0.31])
    names = ['NEG-DNA-shuffle-background', 'POS-planted-k6', 'POS-planted-k9', 'POS-planted-k12']
    for i, n in enumerate(names):
        v = d['ctrlZ'][d['ctrlname'] == n]
        ax2.scatter(np.full(len(v), i) + np.random.default_rng(i).uniform(-0.15, 0.15, len(v)), v, s=14, color='#555555')
    th = min(np.percentile(d['Zph'], 95), np.percentile(d['Zin'], 95))
    ax2.axhline(Zobs, color='#c0504d', lw=2); ax2.axhline(max(np.percentile(d['Zph'], 95), np.percentile(d['Zin'], 95)), color='black', ls='--', lw=1)
    ax2.text(3.4, Zobs, 'observed', color='#c0504d', ha='right', va='bottom', fontsize=9.5)
    ax2.text(-0.45, max(np.percentile(d['Zph'], 95), np.percentile(d['Zin'], 95)) + 0.1, 'p95 of position nulls', ha='left', va='bottom', fontsize=9)
    ax2.set_xticks(range(4)); ax2.set_xticklabels(['NEG-DNA-\nshuffle', 'POS-\nk6', 'POS-\nk9', 'POS-\nk12'], fontsize=10)
    ax2.set_ylabel('Z'); ax2.set_title('B  Z of synthetic arrays', loc='left')
    ax3 = fig.add_axes([0.04, 0.03, 0.92, 0.40]); ax3.axis('off')
    L = ['Specification ladder (only the first array test is the official, predeclared call):', '']
    t = read_tsv(f'{RES}/E71_ARRAY_TEST_2026-11-23.tsv')
    for r in t[:3]: L.append(f"{r['test'][:44]:<46}{r['status']}   (P shuffle {r['P_NEG_shuffle'] or '-'}, P phase {r['P_NEG_phase'] or '-'}, shift {r['shift_robust_share']})")
    for r in p2[:2]: L.append(f"{r['rule'][:44]:<46}{r['status']}   (P shuffle {r['P_NEG_shuffle']}, P phase {r['P_NEG_phase']}, shift {r['shift_robust_share']})")
    L.append(f"{'POSTHOC3 order-excess Z':<46}{p3['status']}   (Z {p3['Z_obs']}; P phase {p3['P_NEG_phase']}, P insert {p3['P_NEG_insert']}, shift {p3['shift_robust_share']})")
    L.append('')
    cs = collections.defaultdict(list)
    for c in c2: cs[c['control']].append(c)
    L.append('Post-hoc 2 synthetic controls (10 each): called with phase / with insert / NEG-shuffle P <= 0.05 only')
    for k, v in cs.items():
        L.append(f"   {k:<30}{sum(int(c['called_with_phase']) for c in v)} / {sum(int(c['called_with_insert']) for c in v)} / {sum(int(c['called_shuffle_only']) for c in v)} of {len(v)}")
    c3 = read_tsv(f'{RES}/E71_ARRAY_POSTHOC3_CONTROLS_2026-11-23.tsv'); L.append('')
    L.append('Post-hoc 3 synthetic controls (10 each): Z >= p95 of both position-null Z distributions')
    for k in names: L.append(f"   {k:<30}{sum(int(c['called']) for c in c3 if c['control'] == k)} of {sum(1 for c in c3 if c['control'] == k)}")
    ax3.text(0, 1, '\n'.join(L), fontsize=9.2, family='DejaVu Sans Mono', va='top', transform=ax3.transAxes)
    ax3.text(0, 0.0, 'Local within-array architecture only: not a genome-wide E71 HMM validation; no mechanism or ancestry implied.', fontsize=10.5, style='italic', transform=ax3.transAxes)
    fig.suptitle(f'{MAC} Mac_SAT01513 E71: post-hoc specifications\n(exploratory, reported apart from the official predeclared call)', fontsize=13, y=0.99)
    save(fig, pdf, 'P6_E71_posthoc_specifications')


def main():
    with PdfPages(f'{LANE}/FIGURES_E_hierarchy_E71_2026-11-23.pdf') as pdf:
        page_periodic_support(pdf); page_periodic_examples(pdf); page_array_map(pdf); page_test(pdf); page_block_seq(pdf); page_posthoc(pdf)
    print('figures written')


if __name__ == '__main__':
    main()
