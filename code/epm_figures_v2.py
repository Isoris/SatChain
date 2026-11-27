"""epm_figures_v2.py (2026-11-23, revision v2) - B'' scale-aware SAT family - E association graph and C'' nested organisation / module
tract-n panels. Needs RESULTS/SAT_E_SCALES_v2_2026-11-23.tsv, E_PERIOD_TABLE_2026-11-23.tsv.gz, MODULE_TEST_RUNS_2026-11-23.tsv.
Writes FIGURES_E_period_modules_v2_2026-11-23.pdf + png/*_v2.png (450 dpi). usage: python -I epm_figures_v2.py"""
import os, sys, collections
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from epm_common import *
plt = setup_plot()
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Rectangle, FancyBboxPatch
from matplotlib.lines import Line2D

SPI = {'Gar': r'$\it{C.\ gariepinus}$ (Gar)', 'Mac': r'$\it{C.\ macrocephalus}$ (Mac)'}
PAGES = []


def save(fig, name):
    fig.savefig(f'{PNG}/{name}.png', dpi=450); PAGES.append(fig)


def generic(f): return 'SatMicro_' in f or 'SatLowC_' in f


def page_B2(G, S):
    fam = [r for r in S if r['level'] == 'SAT_family' and r['species'] == G and r['direct_run_overlap'] == 'yes']
    runs = [r for r in S if r['level'] == 'SAT_run' and r['species'] == G and r['direct_run_overlap'] == 'yes']
    ecount = collections.Counter()
    for r in fam: ecount[r['E_family']] += int(r['E_copies'])
    named_E = {r['E_family'] for r in fam if not generic(r['SAT_family'])}
    Es = list(dict.fromkeys([e for e, _ in ecount.most_common(20)] + sorted(named_E, key=lambda e: -ecount[e])))[:38]
    edges = {(r['SAT_family'], r['E_family']): r for r in fam if r['E_family'] in Es}
    hcount = collections.Counter()
    for (h, e), r in edges.items(): hcount[h] += int(r['E_copies'])
    hg = [h for h, _ in hcount.most_common() if generic(h)][:12]; hn = [h for h, _ in hcount.most_common() if not generic(h)][:16]
    edges = {k: v for k, v in edges.items() if k[0] in hg + hn}
    Es = [e for e in Es if any(k[1] == e for k in edges)]
    # supported runs per edge -> label
    lab = {}
    for (h, e) in edges:
        sup = [r for r in runs if r['SAT_family'] == h and r['E_family'] == e and r['module_call'] == 'module support']
        if sup:
            ns = [float(r['tract_n_median']) for r in sup if r['tract_n_median']]; Ms = [float(r['module_period_bp']) for r in sup]
            lab[(h, e)] = (len(sup), f"({collections.Counter(r['primitive_motif'] for r in sup).most_common(1)[0][0]})n median n={np.median(ns):.0f} | module {np.median(Ms):.0f} bp")
    fig = plt.figure(figsize=(10, 13)); ax = fig.add_axes([0.01, 0.02, 0.98, 0.84]); ax.axis('off')
    tot = len(hg) + len(hn) + 1.5; yh = {}
    for i, h in enumerate(hg): yh[h] = 1 - (i + 0.5) / tot
    for i, h in enumerate(hn): yh[h] = 1 - (len(hg) + 1.5 + i + 0.5) / tot
    def ey(e):
        w = [(yh[h], int(r['E_copies'])) for (h, ee), r in edges.items() if ee == e]
        return sum(a * b for a, b in w) / max(1, sum(b for _, b in w))
    Es = sorted(Es, key=lambda e: -ey(e)); ye = {e: 1 - (i + 0.5) / len(Es) for i, e in enumerate(Es)}
    xh, xe = 0.27, 0.55
    if hg:
        ax.add_patch(FancyBboxPatch((0.003, min(yh[h] for h in hg) - 0.5 / tot), 0.27, len(hg) / tot, boxstyle='round,pad=0.004', fc='#efefef', ec='#999'))
        ax.text(0.006, max(yh[h] for h in hg) + 0.55 / tot, 'generic microsatellite buckets: SAT monomer none', fontsize=10, va='bottom', color='#555')
    if hn:
        ax.add_patch(FancyBboxPatch((0.003, min(yh[h] for h in hn) - 0.5 / tot), 0.27, len(hn) / tot, boxstyle='round,pad=0.004', fc='#e8f3e4', ec='#5b9e4d'))
        ax.text(0.006, max(yh[h] for h in hn) + 0.55 / tot, 'named SAT families: representative monomer (bp)', fontsize=10, va='bottom', color='#3c6e32')
    mx = max(int(r['E_copies']) for r in edges.values())
    for (h, e), r in edges.items():
        sup = (h, e) in lab
        ax.plot([xh, xe], [yh[h], ye[e]], color='#1e8449' if sup else '#7f8c8d', lw=0.4 + 4.5 * (int(r['E_copies']) / mx) ** 0.5,
                alpha=0.75 if sup else 0.35, solid_capstyle='round', zorder=2 if sup else 1)
    for h in hg + hn:
        r0 = next(r for (hh, _), r in edges.items() if hh == h)
        mono = 'none (microsatellite bucket)' if generic(h) else f"monomer {r0['sat_family_representative_bp'] or '?'} bp"
        ax.scatter([xh], [yh[h]], s=50, color='#666' if generic(h) else '#5b9e4d', zorder=3)
        ax.text(xh - 0.01, yh[h], f'{h}\n{mono}', ha='right', va='center', fontsize=8.6)
    for e in Es:
        best = sorted([(v[0], h, v[1]) for (h, ee), v in lab.items() if ee == e], reverse=True)
        ax.scatter([xe], [ye[e]], s=50, color='#7b4fa0', zorder=3)
        t = f'{e} ({ecount[e]:,})'
        if best: t += f'   via {best[0][1].replace("SatMicro_", "Micro_").replace("SatLowC_", "LowC_")}: {best[0][2]}'
        ax.text(xe + 0.01, ye[e], t, ha='left', va='center', fontsize=8.3, color='black')
    ax.set_xlim(0, 1); ax.set_ylim(-0.01, 1.04)
    hs = [Line2D([], [], color='#1e8449', lw=4, label='edge with >= 1 run with module support (label at the E node)'),
          Line2D([], [], color='#7f8c8d', lw=4, alpha=0.5, label='edge: E family occurrence only (width = copies)'),
          Line2D([], [], marker='o', ls='none', color='#666', label='SAT host: generic microsatellite bucket'),
          Line2D([], [], marker='o', ls='none', color='#5b9e4d', label='SAT host: named SAT family'),
          Line2D([], [], marker='o', ls='none', color='#7b4fa0', label='E family (copies in brackets)')]
    fig.legend(handles=hs, loc='upper left', bbox_to_anchor=(0.01, 0.995), ncol=2, frameon=False, fontsize=9)
    fig.text(0.5, 0.895, f"B''  SAT family - E family association, {SPI[G]} (direct-overlap copies)\nleft: SAT family + independently defined monomer; right: E family"
             "\nlabel = (motif)n median n between E copies | module period (start-to-start)\nedges = occurrence only; "
             "top edges shown, all associations in SAT_E_SCALES_v2", ha='center', va='center', fontsize=10)
    save(fig, f'B2_{G}_SAT_E_scales_v2')


def tract_string(seqb, cps, p, mot, fam, kmax=10):
    parts = []
    for j in range(min(kmax, len(cps) - 1)):
        tb = int(cps[j + 1]['E_start']) - int(cps[j]['E_end'])
        n = tb / p
        parts.append(f"{fam.split('_')[-1]}-({mot}){n:.1f}".replace('.0)', ')').replace('.0', '') if n == int(n) else f"{fam.split('_')[-1]}-({mot}){n:.1f}")
    return '-'.join(parts) + f"-{fam.split('_')[-1]}"


def page_C2(S, rows, mruns):
    run_rows = [r for r in S if r['level'] == 'SAT_run']
    ge100_sup = [r for r in run_rows if r['sat_monomer_period_bp'] not in ('none', 'none (microsatellite bucket)') and float(r['sat_monomer_period_bp']) >= 100
                 and r['module_call'] == 'module support']
    n_ind = sum(1 for r in run_rows if r['sat_monomer_period_bp'] not in ('none', 'none (microsatellite bucket)'))
    n_ge = sum(1 for r in run_rows if r['sat_monomer_period_bp'] not in ('none', 'none (microsatellite bucket)') and float(r['sat_monomer_period_bp']) >= 100)
    n_s03 = sum(1 for r in run_rows if r['run_step03_bp_in_classes_ge100'] not in ('', '0'))
    n_s03s = sum(1 for r in run_rows if r['run_step03_bp_in_classes_ge100'] not in ('', '0') and r['module_call'] == 'module support')
    pick = [('Mac', 'Mac_E07589', 'Mac_AC_E90'), ('Mac', 'Mac_E07536', 'Mac_AC_E71'), ('Mac', 'Mac_E08986', 'Mac_AC_E17'),
            ('Mac', 'Mac_E08222', 'Mac_AC_E7'), ('Mac', 'Mac_E03555', 'Mac_AC_E20')]
    fig = plt.figure(figsize=(10, 13.5))
    msg = (f"C''  Runs with an independently defined SAT monomer >= 100 bp AND E module support: {len(ge100_sup)}"
           f"\n{len(run_rows):,} SAT run x E family associations; independent SAT monomer: {n_ind} (>= 100 bp: {n_ge});"
           f"\noverlapping step-03 classes >= 100 bp: {n_s03} ({n_s03s} with module support)."
           f"\nShown instead: microsatellite-module runs with tract n per module (n = tract bp / motif period)")
    fig.text(0.5, 0.985, msg, ha='center', va='top', fontsize=9.8)
    seqs = {}
    h = 0.165
    for i, (G, run, fam) in enumerate(pick):
        sr = next(r for r in run_rows if r['species'] == G and r['SAT_run'] == run and r['E_family'] == fam and r['direct_run_overlap'] == 'yes')
        cps = sorted([r for r in rows if r['species'] == G and r['SAT_run'] == run and r['E_family'] == fam and r['direct_run_overlap'] == 'yes'], key=lambda r: int(r['E_start']))
        p = int(sr['minimal_primitive_period_bp']); mot = sr['primitive_motif']
        y0 = 0.765 - i * 0.168
        # strip: first 10 modules drawn to scale
        a = fig.add_axes([0.06, y0 + 0.078, 0.60, 0.045]); a.axis('off')
        x0 = int(cps[0]['E_start']); k = min(11, len(cps)); xend = int(cps[k - 1]['E_end'])
        for j in range(k):
            s, e = int(cps[j]['E_start']) - x0, int(cps[j]['E_end']) - x0
            a.add_patch(Rectangle((s, 0), e - s, 1, color='#c0392b', lw=0))
            if j < k - 1:
                t0, t1 = e, int(cps[j + 1]['E_start']) - x0
                if t1 > t0:
                    a.add_patch(Rectangle((t0, 0.2), t1 - t0, 0.6, color='#bdc3c7', lw=0))
                    a.text((t0 + t1) / 2, 1.15, f'{(t1 - t0) / p:.0f}' if (t1 - t0) % p == 0 else f'{(t1 - t0) / p:.1f}', ha='center', va='bottom', fontsize=7.5)
        a.set_xlim(-2, xend - x0 + 2); a.set_ylim(-0.2, 2.0)
        mono = 'none (micro bucket)' if 'bucket' in sr['sat_monomer_period_bp'] else sr['sat_monomer_period_bp'] + ' bp'
        fig.text(0.06, y0 + 0.145, f"{fam} in {sr['SAT_array']} / {run}; host {sr['SAT_family']}, SAT monomer {mono}", fontsize=9.6, fontweight='bold')
        fig.text(0.06, y0 + 0.132, f"{sr['E_copies']} copies; module {float(sr['module_period_bp']):.0f} bp start-to-start; {sr['module_call']}", fontsize=9)
        fig.text(0.06, y0 + 0.062, f"first {k - 1} modules to scale: red = {fam.split('_')[-1]} copy, grey = ({mot})n tract, number = n", fontsize=8, color='#555')
        ts = tract_string(None, cps, p, mot, fam, kmax=7)
        fig.text(0.06, y0 + 0.042, ts[:82] + ('...' if len(ts) > 82 else ''), fontsize=8.2, family='monospace')
        fig.text(0.06, y0 + 0.022, f"tract n median {sr['tract_n_median']} (IQR {sr['tract_n_IQR']}), tract bp median {float(sr['tract_bp_median']):.0f}", fontsize=8.3)
        fig.text(0.06, y0 + 0.006, f"E length median {float(sr['E_length_median']):.0f} bp; minimal motif period {p} bp (fitted lag {sr['lag_period_bp_modal']})", fontsize=8.3)
        b = fig.add_axes([0.76, y0 + 0.03, 0.21, 0.10])
        tr = np.array([int(cps[j + 1]['E_start']) - int(cps[j]['E_end']) for j in range(len(cps) - 1)]) / p
        M = float(sr['module_period_bp']); dd = np.diff([int(c['E_start']) for c in cps]); tr = tr[dd <= 3 * M]
        b.hist(tr, bins=np.arange(0, min(80, max(tr.max() if len(tr) else 1, 10)) + 2, 1), color='#7f8c8d')
        b.set_xlabel(f'tract n ({mot} units) between copies', fontsize=8.5); b.set_ylabel('pairs', fontsize=8.5); b.tick_params(labelsize=8)
    # named-family monomer = module cases (report only)
    eq = [r for r in run_rows if r['module_vs_monomer'] == 'equal']
    txt = ('Named SAT families (monomer 20-44 bp) where the module period equals the monomer within 5 % (report only, no inference): '
           + '; '.join(f"{r['SAT_family']} {r['sat_monomer_period_bp']} bp - {r['E_family']} module {r['module_period_bp']} bp ({r['module_call']})" for r in eq[:6])
           + (f'; +{len(eq) - 6} more' if len(eq) > 6 else ''))
    import textwrap
    fig.text(0.06, 0.035, '\n'.join(textwrap.wrap(txt, 150)), fontsize=8, va='bottom')
    fig.text(0.06, 0.012, 'The satellite family is classified from its tandem organisation only; no mechanism (e.g. unequal crossing-over) is claimed.',
             fontsize=8, va='bottom', color='#555')
    save(fig, 'C2_nested_modules_v2')


def main():
    S = read_tsv(f'{RES}/SAT_E_SCALES_v2_2026-11-23.tsv')
    rows = read_tsv(f'{RES}/E_PERIOD_TABLE_2026-11-23.tsv.gz')
    for G in GENOMES: page_B2(G, S)
    page_C2(S, rows, None)
    with PdfPages(f'{LANE}/FIGURES_E_period_modules_v2_2026-11-23.pdf') as pdf:
        for f in PAGES: pdf.savefig(f)
    print('pages', len(PAGES))


if __name__ == '__main__':
    main()
