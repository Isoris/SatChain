"""epm_figures.py (2026-11-23) - Task 5 figures: FIGURES_E_period_modules_2026-11-23.pdf + 450-dpi PNG per page (png/).
A' genome maps (E calls by host repeat class, proximity-only separate), B' repeat-substrate - E association graph (period-aware),
C' module panels (top runs, starting with Mac_SAT01513), D' module-test controls + spacing definition + nested periodicity.
Needs the RESULTS tables of epm_build / epm_nested / epm_modules. usage: python -I epm_figures.py"""
import os, sys, collections
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from epm_common import *
plt = setup_plot()
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Rectangle, FancyBboxPatch
from matplotlib.lines import Line2D

SPI = {'Gar': r'$\it{C.\ gariepinus}$ (Gar)', 'Mac': r'$\it{C.\ macrocephalus}$ (Mac)'}
NEST_MARK = {'E family (non-periodic insert)': 'o', 'periodic variant of host / minisatellite unit': 's', 'host motif tract (period 1-2)': '^', '': 'o'}
PAGES = []


def save(fig, name):
    os.makedirs(PNG, exist_ok=True)
    fig.savefig(f'{PNG}/{name}.png', dpi=450); PAGES.append(fig)


def is_generic(f):
    return 'SatMicro_' in f or 'SatLowC_' in f


# ---------------- A' genome map ----------------
def page_A(G, rows):
    fai = Fai(G); lgs = sorted(fai.idx, key=lambda c: c); lgs = [c for c in lgs if 'LG' in c]
    R = [r for r in rows if r['species'] == G]
    fig = plt.figure(figsize=(10, 13)); ax = fig.add_axes([0.1, 0.05, 0.66, 0.84]); axb = fig.add_axes([0.80, 0.05, 0.17, 0.84], sharey=ax)
    lanes = [('microsatellite', 'yes'), ('minisatellite', 'yes'), ('satellite', 'yes'), ('no_period_detected', 'yes'), ('any', 'proximity-only')]
    off = {l: 0.32 - 0.13 * i for i, l in enumerate(lanes)}
    cnt = collections.Counter(); per = collections.defaultdict(collections.Counter)
    for r in R:
        lane = ('any', 'proximity-only') if r['direct_run_overlap'] != 'yes' else (r['host_repeat_class'], 'yes'); cnt[lane] += 1; per[r['LG']][lane] += 1
    maxL = max(fai.idx[c][0] for c in lgs)
    for i, c in enumerate(lgs):
        y = len(lgs) - i; ax.plot([0, fai.idx[c][0] / 1e6], [y - 0.24, y - 0.24], color='#444', lw=1.6, solid_capstyle='round')
        for lane in lanes:
            xs = [((int(r['E_start']) + int(r['E_end'])) / 2e6) for r in R if r['LG'] == c and
                  (((r['direct_run_overlap'] != 'yes') and lane[1] != 'yes') or (r['direct_run_overlap'] == 'yes' and lane[1] == 'yes' and r['host_repeat_class'] == lane[0]))]
            if not xs: continue
            col = HC_COL.get(lane[0], 'black') if lane[1] == 'yes' else 'black'
            ax.scatter(xs, [y + off[lane]] * len(xs), marker='|', s=40, lw=0.7, color=col, alpha=0.8 if lane[1] == 'yes' else 0.9)
        left = 0
        for lane in lanes:
            v = per[c][lane]
            if v: axb.barh(y, v, left=left, height=0.7, color=(HC_COL.get(lane[0]) if lane[1] == 'yes' else 'white'), edgecolor='black' if lane[1] != 'yes' else 'none', lw=0.6)
            left += v
    ax.set_yticks([len(lgs) - i for i in range(len(lgs))]); ax.set_yticklabels([c.split('_')[-1] for c in lgs]); ax.set_xlim(0, maxL / 1e6 * 1.01)
    ax.set_ylim(0.3, len(lgs) + 0.8); ax.set_xlabel('position (Mb)')
    axb.set_xlabel('E copies per chromosome'); plt.setp(axb.get_yticklabels(), visible=False)
    lab = {('microsatellite', 'yes'): 'host microsatellite (1-9 bp period)', ('minisatellite', 'yes'): 'host minisatellite (10-99 bp)',
           ('satellite', 'yes'): 'host satellite (>= 100 bp)', ('no_period_detected', 'yes'): 'host period not detected', ('any', 'proximity-only'): 'proximity-only, <= 2.5 kb outside run (black tick, white bar)'}
    hs = [Line2D([], [], marker='|', ls='none', ms=14, mew=2, color=(HC_COL.get(l[0]) if l[1] == 'yes' else 'black'), label=f'{lab[l]}: {cnt[l]:,}') for l in lanes]
    fig.legend(handles=hs, loc='upper left', bbox_to_anchor=(0.04, 0.998), ncol=2, frameon=False, fontsize=10)
    fig.text(0.5, 0.918, f"A'  E calls by measured host period, {SPI[G]}\nsub-rows per chromosome: micro / mini / satellite / no period / proximity-only (top to bottom)",
             ha='center', va='center', fontsize=11.5)
    save(fig, f'A_{G}_E_map_by_host_class')


# ---------------- B' period-aware substrate graph ----------------
def page_B(G, rows, nested):
    R = [r for r in rows if r['species'] == G and r['direct_run_overlap'] == 'yes']
    edge = collections.Counter((r['SAT_family'], r['E_family']) for r in R)
    ecl = collections.defaultdict(collections.Counter)
    for r in R: ecl[(r['SAT_family'], r['E_family'])][r['host_repeat_class']] += 1
    hostinfo = collections.defaultdict(lambda: [collections.Counter(), collections.Counter()])
    for r in R:
        hostinfo[r['SAT_family']][0][r['host_primitive_motif']] += 1; hostinfo[r['SAT_family']][1][r['host_period_bp']] += 1
    ecount = collections.Counter(r['E_family'] for r in R)
    named = sorted({h for h, _ in edge if not is_generic(h)}, key=lambda h: -sum(v for (a, _), v in edge.items() if a == h))
    named_E = {e for (h, e), v in edge.items() if h in named}
    topE = [e for e, _ in ecount.most_common(22)]
    Es = list(dict.fromkeys(topE + sorted(named_E, key=lambda e: -ecount[e])))[:40]
    hosts_g = sorted({h for (h, e) in edge if e in Es and is_generic(h)}, key=lambda h: -sum(v for (a, b), v in edge.items() if a == h and b in Es))[:14]
    named = [h for h in named if any(e in Es for (a, e) in edge if a == h)][:16]
    fig = plt.figure(figsize=(10, 13)); ax = fig.add_axes([0.02, 0.02, 0.96, 0.83]); ax.axis('off')
    H = hosts_g + named; yh = {}; ng = len(hosts_g); nn = len(named); tot = ng + nn + 1.5
    for i, h in enumerate(hosts_g): yh[h] = 1 - (i + 0.5) / tot
    for i, h in enumerate(named): yh[h] = 1 - (ng + 1.5 + i + 0.5) / tot
    # order E nodes by mean y of their hosts
    def ey(e):
        w = [(yh[h], v) for (h, ee), v in edge.items() if ee == e and h in yh]
        return sum(a * b for a, b in w) / max(1, sum(b for _, b in w)) if w else 0
    Es = sorted([e for e in Es if any(h in yh for (h, ee) in edge if ee == e)], key=lambda e: -ey(e)); ye = {e: 1 - (i + 0.5) / len(Es) for i, e in enumerate(Es)}
    xh, xe = 0.30, 0.70
    if hosts_g:
        ax.add_patch(FancyBboxPatch((0.005, min(yh[h] for h in hosts_g) - 0.5 / tot), 0.30, (ng) / tot, boxstyle='round,pad=0.005', fc='#efefef', ec='#999'))
        ax.text(0.01, max(yh[h] for h in hosts_g) + 0.55 / tot, 'generic microsatellite buckets (SatMicro / SatLowC)', fontsize=10.5, va='bottom', color='#555')
    if named:
        ax.add_patch(FancyBboxPatch((0.005, min(yh[h] for h in named) - 0.5 / tot), 0.30, nn / tot, boxstyle='round,pad=0.005', fc='#e8f3e4', ec='#5b9e4d'))
        ax.text(0.01, max(yh[h] for h in named) + 0.55 / tot, 'named SAT sequence families', fontsize=10.5, va='bottom', color='#3c6e32')
    mx = max((v for (h, e), v in edge.items() if h in yh and e in ye), default=1)
    for (h, e), v in edge.items():
        if h in yh and e in ye:
            c = ecl[(h, e)].most_common(1)[0][0]
            ax.plot([xh, xe], [yh[h], ye[e]], color=HC_COL[c], lw=0.4 + 5 * (v / mx) ** 0.5, alpha=0.55, solid_capstyle='round', zorder=1)
    for h in H:
        m = hostinfo[h][0].most_common(1)[0][0]; p = hostinfo[h][1].most_common(1)[0][0]
        n = sum(v for (a, _), v in edge.items() if a == h)
        ax.scatter([xh], [yh[h]], s=60, color='#666' if is_generic(h) else '#5b9e4d', zorder=3)
        ax.text(xh - 0.012, yh[h], f'{h}\n{m}, period {p} bp, {n:,} E', ha='right', va='center', fontsize=9.2)
    for e in Es:
        v = nested.get(e, {}).get('nested_periodicity_verdict', '')
        ax.scatter([xe], [ye[e]], s=60, marker=NEST_MARK.get(v, 'o'), color='#7b4fa0', zorder=3)
        ax.text(xe + 0.012, ye[e], f'{e}  ({ecount[e]:,})', ha='left', va='center', fontsize=9.2)
    ax.set_xlim(0, 1); ax.set_ylim(-0.01, 1.04)
    hs = [Line2D([], [], color=HC_COL[c], lw=4, label=f'edge: E copies with host {c.replace("_", " ")}') for c in HOST_CLASSES] + \
         [Line2D([], [], marker=m, ls='none', color='#7b4fa0', ms=8, label=f'E node: {v}') for v, m in list(NEST_MARK.items())[:3]] + \
         [Line2D([], [], marker='o', ls='none', color='#666', ms=8, label='host node: generic bucket'), Line2D([], [], marker='o', ls='none', color='#5b9e4d', ms=8, label='host node: named SAT family')]
    fig.legend(handles=hs, loc='upper left', bbox_to_anchor=(0.01, 0.997), ncol=2, frameon=False, fontsize=9.3, handlelength=1.6, labelspacing=0.3)
    fig.text(0.5, 0.875, f"B'  Repeat-substrate - E association graph, {SPI[G]} (direct-overlap copies; host label = measured modal motif + period;"
             f"\nedge width = copies; top 22 E families + every E family on a named SAT family; occurrence only, no ancestry implied)", ha='center', va='center', fontsize=10.2)
    save(fig, f'B_{G}_substrate_E_graph')


# ---------------- C' module panels ----------------
VCOL = ['#c0392b', '#2471a3', '#d4ac0d', '#7d3c98']


def module_row(fig, y0, h, u, seqb, rng):
    import epm_modules as em
    G, fam = u['species'], u['E_family']
    cps = sorted([r for r in ROWS if r['species'] == G and r['SAT_run'] == u['SAT_run'] and r['E_family'] == fam and r['direct_run_overlap'] == u['direct_run_overlap']],
                 key=lambda r: int(r['E_start']))
    x = np.array([int(r['E_start']) for r in cps]); xe = np.array([int(r['E_end']) for r in cps])
    sq = [seqb[a:b].decode() for a, b in zip(x, xe)]
    vc = collections.Counter(sq); vrank = {s: i for i, (s, _) in enumerate(vc.most_common())}
    col = [VCOL[vrank[s]] if vrank[s] < 3 else '#888888' for s in sq]
    lo, hi = [int(v) for v in u['null_region'].split('-')]
    hp = int(u['host_local_period_bp']) if u['host_local_period_bp'] not in ('', None) else None
    t = em.test_unit(x, lo, hi, hp, rng)
    o = x[0]
    a1 = fig.add_axes([0.07, y0 + 0.76 * h, 0.56, 0.12 * h])
    a1.add_patch(Rectangle((0, -0.5), (xe[-1] - o), 1, color='#e6e6e6', lw=0))
    for a, b, c in zip(x, xe, col): a1.add_patch(Rectangle((a - o, -0.45), b - a, 0.9, color=c, lw=0))
    a1.set_xlim(-0.02 * (xe[-1] - o), (xe[-1] - o) * 1.02); a1.set_ylim(-0.6, 0.6); a1.set_yticks([]); a1.tick_params(labelbottom=False)
    for s in ('left', 'bottom'): a1.spines[s].set_visible(False)
    a1.set_title(f"{fam} x{len(x)} in {u['SAT_array']} ({u['LG'].split('_')[-1]}:{x[0]:,}-{xe[-1]:,}); local {u['host_primitive_motif']} "
                 f"{u['host_local_period_bp']} bp" + (f", step-03 monomer {u['host_sat_monomer_period_bp']} bp" if u['host_sat_monomer_period_bp'] else '') +
                 f" -> {u['host_repeat_class']}", fontsize=9.4, loc='left')
    a2 = fig.add_axes([0.07, y0 + 0.43 * h, 0.56, 0.30 * h], sharex=a1)
    d = np.diff(x); M = t['M']; tol = max(4, 0.05 * M)
    for k in (1, 2, 3): a2.axhspan(k * M - tol, k * M + tol, color='#cfe3f3', lw=0)
    a2.scatter((x[1:] + x[:-1]) / 2 - o, d, s=14, color='#1b4f72', zorder=3, label='start-to-start')
    a2.scatter((x[1:] + x[:-1]) / 2 - o, x[1:] - xe[:-1], s=12, marker='x', color='#b9770e', zorder=3, label='end-to-start (tract)')
    a2.set_ylim(0, min(max(d.max(), 3 * M) * 1.35, 7 * M + 10)); a2.set_ylabel('distance (bp)', fontsize=10)
    a2.set_xlabel('position in run (bp from first copy)', fontsize=10)
    a2.legend(handles=a2.get_legend_handles_labels()[0] + [Rectangle((0, 0), 1, 1, color='#cfe3f3')],
              labels=a2.get_legend_handles_labels()[1] + [f'k x M +- {tol:.0f} bp, k = 1-3 (M = {M:.0f} bp)'],
              loc='upper left', fontsize=8.2, frameon=True, framealpha=0.85, edgecolor='none', ncol=3)
    a3 = fig.add_axes([0.07, y0 + 0.0 * h, 0.56, 0.30 * h]); a3.axis('off')
    j0 = int(np.argmin([abs(dd - M) for dd in d[:max(1, len(d) - 4)]])) if len(d) > 1 else 0
    nm = min(5, len(x) - 1 - j0) if len(x) > 1 else 0
    rowsq = []
    for j in range(j0, j0 + nm):
        a, b = x[j], x[j + 1]
        if b - a > 90: b = a + 90
        rowsq.append((seqb[a:b].decode(), xe[j] - a, col[j], int(x[j + 1] - x[j])))
    W = 90
    a3.set_xlim(0, W + 13); a3.set_ylim(len(rowsq) + 0.2, -0.9)
    a3.text(0, -0.6, 'consecutive modules (E coloured by variant, host tract grey); module = E start to next E start', fontsize=9)
    for i, (s, el, c, dist) in enumerate(rowsq):
        for k, ch in enumerate(s):
            a3.text(k, i + 0.3, ch, family='monospace', fontsize=6.8, color=c if k < el else '#777777', ha='left', va='center',
                    fontweight='bold' if k < el else 'normal')
        a3.text(W + 1, i + 0.3, f'{dist} bp' + (' (cut)' if dist > 90 else ''), fontsize=8.5, va='center')
    a4 = fig.add_axes([0.74, y0 + 0.56 * h, 0.23, 0.21 * h])
    bins = np.linspace(0, 1, 21)
    a4.hist(t['nulls'][0], bins=bins, color='#aaaaaa', alpha=0.8, label='NEG-uniform re-draw')
    if t['nulls'][1] is not None: a4.hist(t['nulls'][1], bins=bins, histtype='step', color='black', lw=1.3, label='NEG-phase-kept re-draw')
    a4.axvline(t['S'], color='#c0392b', lw=2.2, label=f'observed S = {t["S"]:.2f}')
    a4.set_xlabel('S = share of distances on k x M', fontsize=10); a4.set_ylabel('draws', fontsize=10)
    a4.legend(fontsize=8, frameon=False, loc='lower left', bbox_to_anchor=(-0.05, 1.0))
    vtxt = ', '.join(f'{n}' for _, n in vc.most_common(4))
    mu = u['motif_units_in_tract_median']
    txt = (f"module M (start-to-start) {M:.0f} bp\ntract (end-to-start) median {u['intervening_tract_median']:.0f} bp" + (f" = {mu} units" if mu not in ('', None) else '') +
           f"\nE length median {u['E_length_median']:.0f} bp; spacing CV {u['spacing_cv']}; modal phase {u['modal_phase_share']}"
           f"\nvariants {len(vc)} (largest {vtxt}; red, blue, yellow, grey)"
           f"\nP NEG-uniform {u['P_NEG_uniform']}, NEG-phase {u['P_NEG_phase']}, q {u['q_BH']}"
           f"\nshift-robust share {u['shift_robust_share']}: {u['module_call']}\nnested: {u['nested_periodicity_verdict'].replace(' / minisatellite unit', '/mini unit')}")
    fig.text(0.65, y0 + 0.0 * h, txt, fontsize=7.6, va='bottom', ha='left', linespacing=1.3)


def pages_C(units):
    rng = np.random.default_rng(11); seqs = {}
    for u in units:
        k = (u['species'], u['LG'])
        if k not in seqs: seqs[k] = Fai(u['species']).chrom(u['LG'])
    npg = (len(units) + 2) // 3
    for pg in range(npg):
        fig = plt.figure(figsize=(10, 13.5)); h = 0.28
        for i, u in enumerate(units[pg * 3:pg * 3 + 3]):
            module_row(fig, 0.665 - i * 0.325, h, u, seqs[(u['species'], u['LG'])], rng)
        fig.text(0.5, 0.99, f"C'  (motif)n-E module panels ({pg + 1}/{npg}): track = E copies in the run, middle = distances between consecutive copies,"
                 f"\nbottom = module sequences; right = observed S vs NEG- re-draws", ha='center', va='top', fontsize=11)
        save(fig, f'C{pg + 1}_module_panels')


# ---------------- D' controls, spacing definition, nested periodicity ----------------
def page_D(summ, csum, spacing, nested_rows):
    fig = plt.figure(figsize=(10, 13))
    ax = fig.add_axes([0.25, 0.70, 0.25, 0.24])
    cats = [('module support', '#1e8449'), ('module call, not shift-stable', '#f0b27a'), ('no module support', '#d5d8dc')]
    labs = []; i = 0
    for G in GENOMES:
        for dflag in ('yes', 'proximity-only'):
            for hc in HOST_CLASSES:
                s = next((r for r in summ if r['species'] == G and r['direct_run_overlap'] == dflag and r['host_repeat_class'] == hc), None)
                if not s: continue
                left = 0
                for (c, colr), key in zip(cats, ('module_support', 'module_call_not_shift_stable', 'no_module_support')):
                    v = int(s[key]); ax.barh(i, v, left=left, color=colr, height=0.75); left += v
                ax.text(left * 1.05, i, f'{s["module_support"]}/{s["units_tested"]}', va='center', fontsize=8.5)
                labs.append(f'{G} {"direct" if dflag == "yes" else "prox.-only"}, {hc.replace("_detected", "").replace("_", " ")}'); i += 1
    ax.set_yticks(range(len(labs))); ax.set_yticklabels(labs, fontsize=8.8); ax.invert_yaxis(); ax.set_xscale('symlog', linthresh=10)
    ax.set_xlabel('E-family x run units (>= 3 copies)'); ax.set_title('a  module test by host class', loc='left')
    ax.legend(handles=[Rectangle((0, 0), 1, 1, color=c, label=l) for l, c in cats], fontsize=8.5, frameon=False, loc='upper left', bbox_to_anchor=(-0.6, -0.17), ncol=3, handlelength=1.2, columnspacing=0.8)
    ax = fig.add_axes([0.72, 0.70, 0.25, 0.24])
    order = ['NEG-uniform-redraw', 'NEG-phase-redraw', 'POS-planted-full', 'POS-planted-30pct-slots-missing', 'POS-planted-shifted', 'OBSERVED (same rule, no BH)']
    w = 0.38
    for j, G in enumerate(GENOMES):
        vals = [next((float(r['call_rate']) for r in csum if r['control'] == o and r['species'] == G), np.nan) for o in order]
        ax.barh(np.arange(len(order)) + (j - 0.5) * w, vals, height=w, color=['#7f8c8d', '#2c3e50'][j], label=G)
        for k, v in enumerate(vals):
            if v == v: ax.text(v + 0.01, k + (j - 0.5) * w, f'{v:.2f}', va='center', fontsize=8)
    ax.set_yticks(range(len(order))); ax.set_yticklabels(['NEG-uniform re-draw', 'NEG-phase-kept re-draw', 'POS-planted, all slots', 'POS-planted, 30 % slots missing',
                                                          'POS-planted + shifts', 'observed units (same rule)'], fontsize=8.8)
    ax.invert_yaxis(); ax.set_xlim(0, 1.2); ax.set_xlabel('share called (P <= 0.05, shift-stable)'); ax.legend(frameon=False, fontsize=9, loc='lower right')
    ax.set_title('b  NEG- / POS- controls', loc='left')
    ctl = read_tsv(f'{RES}/MODULE_CONTROLS_2026-11-23.tsv'); bt = []
    for lo_, hi_, nm in ((3, 4, '3-4'), (5, 7, '5-7'), (8, 10 ** 6, '>= 8')):
        v = [int(c['called']) for c in ctl if c['control'] == 'POS-planted-full' and lo_ <= int(c['copies']) <= hi_]
        if v: bt.append(f'{nm} copies {sum(v) / len(v):.2f}')
    ax.text(-2.6, -0.30, 'POS-planted, all slots, call rate by copies: ' + '; '.join(bt), transform=ax.transAxes, fontsize=8.5, va='top')
    for k, fam in enumerate(('Mac_AC_E71', 'Mac_AC_E90')):
        ax = fig.add_axes([0.10 + k * 0.49, 0.38, 0.38, 0.20])
        s = [r for r in spacing if r['E_family'] == fam]
        ss = [int(v) for r in s for v in r['start_to_start_values'].split(',') if v]
        tt = [int(v) for r in s for v in r['end_to_start_values'].split(',') if v]
        ss = [v for v in ss if v <= 150]; tt = [v for v in tt if v <= 150]
        bins = np.arange(-5, 152, 3)
        ax.hist(ss, bins=bins, color='#1b4f72', alpha=0.75, label=f'start-to-start (median {np.median(ss):.0f} bp)')
        ax.hist(tt, bins=bins, color='#b9770e', alpha=0.6, label=f'end-to-start tract (median {np.median(tt):.0f} bp)')
        ax.set_xlabel('bp between consecutive copies (<= 150 shown)'); ax.set_ylabel('pairs'); ax.legend(fontsize=8.5, frameon=False, loc='upper right')
        ax.set_title(f'{"cd"[k]}  {fam}: spacing, all runs pooled', loc='left')
    ax = fig.add_axes([0.10, 0.12, 0.36, 0.17])
    vs = ['E family (non-periodic insert)', 'periodic variant of host / minisatellite unit', 'host motif tract (period 1-2)']
    vcol = ['#7b4fa0', '#d1803a', '#3b75af']
    for j, G in enumerate(GENOMES):
        left = 0
        for v, c in zip(vs, vcol):
            n = sum(1 for r in nested_rows if r['species'] == G and r['nested_periodicity_verdict'] == v)
            ax.barh(j, n, left=left, color=c)
            if n: ax.text(left + n / 2, j, str(n), ha='center', va='center', fontsize=9, color='white')
            left += n
    ax.set_yticks([0, 1]); ax.set_yticklabels(['Gar', 'Mac']); ax.invert_yaxis(); ax.set_xlabel('E families')
    ax.legend(handles=[Rectangle((0, 0), 1, 1, color=c, label=v) for v, c in zip(vs, vcol)], fontsize=8.5, frameon=False, loc='upper left', bbox_to_anchor=(0, -0.3))
    ax.set_title('e  nested periodicity per E family', loc='left')
    ax = fig.add_axes([0.55, 0.04, 0.43, 0.27]); ax.axis('off')
    pr = ['Mac_AG_E2', 'Mac_AC_E6', 'Mac_AC_E12', 'Mac_AC_E71', 'Mac_AC_E90', 'Mac_AC_E28', 'Gar_AC_E28', 'Gar_AC_E33']
    ax.set_title('f  priority families (reference sequence, verdict)', loc='left')
    for k, f in enumerate(pr):
        r = next((x for x in nested_rows if x['E_family'] == f), None)
        if not r: continue
        ax.text(0, 1 - k * 0.125, f"{f}  {r['reference'][:34]}", family='monospace', fontsize=8.3, va='top')
        ax.text(0.02, 1 - k * 0.125 - 0.05, f"{r['nested_periodicity_verdict'].replace('periodic variant of host / minisatellite unit', 'periodic variant (host / mini unit)')}; {r['verdict_detail'].split(';')[0].split(' (lag')[0]}", fontsize=7.8, va='top', color='#444')
    fig.text(0.5, 0.985, "D'  Module test vs NEG- / POS- controls, E71 / E90 spacing definitions, nested periodicity", ha='center', va='top', fontsize=12)
    save(fig, 'D_controls_spacing_nested')


def main():
    global ROWS
    ROWS = read_tsv(f'{RES}/E_PERIOD_TABLE_2026-11-23.tsv.gz')
    nested_rows = read_tsv(f'{RES}/E_NESTED_PERIODICITY_2026-11-23.tsv'); nested = {r['E_family']: r for r in nested_rows}
    runs = read_tsv(f'{RES}/MODULE_TEST_RUNS_2026-11-23.tsv')
    for u in runs:
        for k in ('intervening_tract_median', 'E_length_median'): u[k] = float(u[k])
    only = sys.argv[1] if len(sys.argv) > 1 else 'ABCD'
    if 'A' in only:
        for G in GENOMES: page_A(G, ROWS)
    if 'B' in only:
        for G in GENOMES: page_B(G, ROWS, nested)
    if 'C' in only:
        first = [u for u in runs if u['SAT_array'] == 'Mac_SAT01513' and u['E_family'] in ('Mac_AC_E71', 'Mac_AC_E90') and u['direct_run_overlap'] == 'yes']
        first.sort(key=lambda u: (u['E_family'] != 'Mac_AC_E71', -int(u['copies'])))
        f71 = [u for u in first if u['E_family'] == 'Mac_AC_E71'][:1]; f90 = [u for u in first if u['E_family'] == 'Mac_AC_E90'][:1]; first = f71 + f90
        sup = [u for u in runs if u['module_call'] == 'module support' and u not in first]
        sup.sort(key=lambda u: (float(u['P_module']), -int(u['copies'])))
        pick, seen = [], set(u['E_family'] for u in first)
        for hc in ('minisatellite', 'satellite', 'no_period_detected'):
            c = next((u for u in sup if u['host_repeat_class'] == hc and u['E_family'] not in seen), None)
            if c: pick.append(c); seen.add(c['E_family'])
        for u in sup:
            if len(first) + len(pick) >= 6: break
            if u['E_family'] not in seen and u not in pick: pick.append(u); seen.add(u['E_family'])
        units = first + pick
        print('C units:', [(u['SAT_array'], u['E_family'], u['copies'], u['module_call']) for u in units])
        pages_C(units)
    if 'D' in only:
        page_D(read_tsv(f'{RES}/MODULE_TEST_SUMMARY_2026-11-23.tsv'), read_tsv(f'{RES}/MODULE_CONTROLS_SUMMARY_2026-11-23.tsv'),
               read_tsv(f'{RES}/E71_E90_SPACING_DEFINITION_2026-11-23.tsv'), nested_rows)
    if only == 'ABCD':
        with PdfPages(f'{LANE}/FIGURES_E_period_modules_2026-11-23.pdf') as pdf:
            for f in PAGES: pdf.savefig(f)
    print('pages', len(PAGES))


if __name__ == '__main__':
    main()
