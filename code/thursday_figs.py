"""thursday_figs.py (2026-11-23): the three Thursday figures (figures only, no slides), from the one feature table
RESULTS/MULTISCALE_FEATURES_v49_2026-11-23.tsv.gz + RESULTS/DOMAINS_<G>_2026-11-23.tsv. v4.9 coordinates; v4.9b pending.
  T1  Gar vs Mac major-locus architecture (candidate centromere array of every chromosome; classes of architecture_v49; Gar loci whose
      class changes when gaps are read from the FASTA are flagged, see GAR_GAP_CORRECTION_CLASS_DELTA)
  T2  MacSat03 / RTE region (Mac_SAT00626, LG08) vs GarSat03 locus (Gar_SAT01084, LG18): coordinate-linked run / monomer / TE / (AC)n tracks
  T3  Mac_SAT01513 (LG22) (AC)n-E90 compound module zoom (data of E_period_modules v2 page 3), E71 as the contrast
usage: python -I thursday_figs.py (no arguments). Observation only: no mechanism or ancestry claim."""
import os, sys, collections
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import multiscale_fig as MF
from mst_common import *
plt = MF.plt
from matplotlib.patches import Rectangle, Patch
from matplotlib.lines import Line2D
import types
ARGS = types.SimpleNamespace(seed=SEED, perm=0)
OUT = f'{FIG}/thursday'


def fig1(T):
    delta = {r['locus_id']: r for r in read_tsv(f'{RES}/GAR_GAP_CORRECTION_CLASS_DELTA_2026-11-23.tsv') if r['class_v49'] != r['class_fasta_gaps']}
    fig = plt.figure(figsize=(10, 12.5)); XMAX = 800
    for j, G in enumerate(('Gar', 'Mac')):
        ax = fig.add_axes([0.07 + j * 0.49, 0.15, 0.40, 0.74])
        cen = sorted([m for m in T[(G, 'LOCUS')] if 'candidate_centromere_array=1' in m['detail']], key=lambda m: lgkey(m['chrom']))
        cnt = collections.Counter(m['status'] for m in cen)
        for i, m in enumerate(cen):
            y = -i; c, lo, hi = m['chrom'], m['start0'], m['end']
            def bar(a, b, yy, h, col):
                a, b = (max(a, lo) - lo) / 1e3, (min(b, hi) - lo) / 1e3
                if a < XMAX: ax.add_patch(Rectangle((a, yy - h / 2), max(min(b, XMAX) - a, 0.8), h, color=col, lw=0))
            ax.add_patch(Rectangle((0, y - 0.05), min((hi - lo) / 1e3, XMAX), 0.1, color='#e5e2da', lw=0))
            for r in MF.on(T[(G, 'RUN')], c, lo, hi):
                if r['locus_id'] != m['label']: continue
                bar(r['start0'], r['end'], y + (0.12 if r['strand'] != '-' else -0.12), 0.22, MF.run_colour(r))
            for r in MF.on(T[(G, 'RTE')], c, lo, hi): bar(r['start0'], r['end'], y + 0.36, 0.12, COL['RTE'])
            for r in MF.on(T[(G, 'INS')], c, lo, hi): bar(r['start0'], r['end'], y - 0.36, 0.12, COL['INS'])
            for r in MF.on(T[(G, 'GAP')], c, lo, hi): ax.plot([((r['start0'] + r['end']) / 2 - lo) / 1e3], [y - 0.36], marker='v', ms=4, color=COL['GAP'])
            xe = min((hi - lo) / 1e3, XMAX)
            if (hi - lo) / 1e3 > XMAX: ax.text(XMAX, y + 0.2, f'cut, {(hi - lo) / 1e6:.2f} Mb', fontsize=8, ha='right', va='bottom')
            lab = m['status'] + (f" ({delta[m['label']]['class_fasta_gaps']} with FASTA gaps)" if m['label'] in delta else '')
            ax.text(xe + 12, y, lab, fontsize=10, fontweight='bold', va='center', color='#b03a2e' if m['label'] in delta else 'black')
            ax.text(-8, y, c.split('_')[-1], fontsize=9.5, ha='right', va='center')
        ax.set_xlim(0, XMAX); ax.set_ylim(-len(cen) + 0.4, 0.7); ax.set_yticks([])
        for s in ('top', 'right', 'left'): ax.spines[s].set_visible(False)
        ax.set_xlabel('kb from the first run of the locus')
        ax.set_title(f"{SPI[G]}\nclasses: " + ', '.join(f'{k} {cnt[k]}' for k in 'PCVISRG' if cnt[k]), fontsize=11.5, loc='left')
    fig.text(0.02, 0.985, 'Largest satellite DNA locus of each chromosome and its architecture class', fontsize=13.5, fontweight='bold', va='top')
    fig.text(0.02, 0.962, 'one locus per chromosome = most run bp inside the synteny-inferred interval (not called a centromere); class letters describe organisation only',
             fontsize=9.5, va='top')
    h = [Patch(color=COL['Sat03'], label='Sat03 run (MacSat03 / GarSat03)'), Patch(color=COL['named family'], label='other named SAT family run'),
         Patch(color=COL['gene array'], label='gene-array run'), Patch(color=COL['AC-rich low-complexity'], label='AC-rich low-complexity run'),
         Patch(color=COL['AG-rich low-complexity'], label='AG-rich low-complexity run'), Patch(color=COL['RTE'], label='RTE LINE BLAST hit (above)'),
         Patch(color=COL['INS'], label='~6-kb insert BLAST hit (below)'), Line2D([], [], marker='v', ls='', color=COL['GAP'], label='assembly gap (FASTA N)'),
         Patch(color='#e5e2da', label='locus span (interruptions)')]
    fig.legend(handles=h, loc='lower left', bbox_to_anchor=(0.02, 0.045), ncol=3, fontsize=9, frameon=False)
    fig.text(0.02, 0.018, 'P composite periodic, C colinear homogeneous, V colinear multi-variant, I interrupted irregular, S scattered, R single run, G gene array;\n'
             'runs: upper = + / lower = - strand. Red: Gar class changes when gaps are read from the FASTA (architecture_v49 read a Gar gap bed that does not match the FASTA).',
             fontsize=8, va='bottom')
    MF.stamp(fig); p = f'{OUT}/T1_architecture_Gar_vs_Mac.png'; fig.savefig(p, dpi=450); plt.close(fig)
    MF.manifest(p, ARGS, 'candidate centromere array of every chromosome, both genomes', {'classes': 'architecture_v49/loci.tsv (via the feature table)', 'gap_delta': f'{RES}/GAR_GAP_CORRECTION_CLASS_DELTA_2026-11-23.tsv'})
    return p


def dom_txt(D, G, lid):
    r = D[(G, lid)]; bp = float(r['A_orientation_binom_P']); bps = '< 1e-6' if bp < 1e-6 else f'{bp:.2g}'
    return chr(10).join([f"domain test: {r['domain_class']}; NEG- relocation gives the same class in {float(r['NEG_same_class_share']):.0%}",
                      f"(AC)n bp inside Sat03 runs {float(r['inside_share']):.2f} vs NEG- {float(r['NEG_inside_share_mean']):.2f} (P {float(r['NEG_inside_share_P']):.3f}); "
                      f"S/A transitions {r['transitions']} vs NEG- {float(r['NEG_transitions_mean']):.0f}",
                      f"(AC)n tracts in the same reading as the nearest Sat03 run: {float(r['A_same_orientation_share']):.2f} of {r['A_orientation_n']} (binomial P {bps})"])


def fig2(T, D):
    fig = plt.figure(figsize=(10, 16))
    spec = [('Mac', 'Mac_SAT00626', (31480000, 31510000)), ('Gar', 'Gar_SAT01084', (20640000, 20670000))]
    axs = [fig.add_axes([0.24, 0.785, 0.73, 0.095]), fig.add_axes([0.24, 0.565, 0.73, 0.165]), fig.add_axes([0.24, 0.345, 0.73, 0.095]), fig.add_axes([0.24, 0.12, 0.73, 0.165])]
    k = 0
    for G, lid, (a, b) in spec:
        L = next(m for m in T[(G, 'LOCUS')] if m['label'] == lid); c = L['chrom']; pad = 2000
        MF.zoom_panel(axs[k], T, G, c, L['start0'] - pad, L['end'] + pad, False, '')
        axs[k].set_title(f"({'abcd'[k]}) {SPI[G].split(' (')[0]} {lid}, {c.split('_')[-1]}, class {L['status']}, {(L['end'] - L['start0']) / 1e3:.0f} kb; shaded = detail window\n"
                         + dom_txt(D, G, lid), loc='left', fontsize=9.5)
        axs[k].axvspan(a / 1e3, b / 1e3, color=COL['highlight'], zorder=0)
        MF.zoom_panel(axs[k + 1], T, G, c, a, b, True, f"({'abcd'[k + 1]}) detail {c}:{a:,}-{b:,} (30 kb)")
        k += 2
    fig.text(0.02, 0.99, 'Sat03 composite arrays: MacSat03 with RTE / ~6-kb insert hits vs a GarSat03 locus', fontsize=13.5, fontweight='bold', va='top')
    fig.text(0.02, 0.968, 'same tracks and colours in all panels; physical bp; RTE / insert = BLAST hits (annotations, not verified insertions); monomer copies identity >= 80 %',
             fontsize=9.5, va='top')
    h = [Patch(color=COL['Sat03'], label='Sat03 run / monomer copy'), Patch(color=COL['named family'], label='other named SAT run'), Patch(color=COL['mono_other'], label='other monomer copy'),
         Patch(color=COL['AC'], label='(AC)n / (GT)n tract, AC-rich run'), Patch(color=COL['AG'], label='(AG)n / (CT)n tract'), Patch(color=COL['AT'], label='(AT)n / (CG)n tract'),
         Patch(color=COL['RTE'], label='RTE LINE hit (> + / < -)'), Patch(color=COL['INS'], label='~6-kb insert hit (> + / < -)'), Patch(color=COL['TE'], label='EDTA TE (provisional)'),
         Patch(facecolor=COL['AC'], hatch='////', alpha=0.6, label='TE_00002102_LTR hit = (AC)n only'), Patch(facecolor=COL['TEcomp'], hatch='xx', label='composite (ACAG)n/(AG)n unit'),
         Patch(facecolor='white', hatch='xxx', edgecolor=COL['GAP'], label='assembly gap (FASTA N)')]
    h += [Patch(color=E_STATUS_COL[s], label=f'E (provisional v4): {s.replace("E: ", "")}') for s in E_STATUS_ORDER]
    fig.legend(handles=h, loc='lower left', bbox_to_anchor=(0.02, 0.012), ncol=3, fontsize=8.4, frameon=False)
    MF.stamp(fig, 'domain test: RESULTS/DOMAINS_<G>_2026-11-23.tsv')
    p = f'{OUT}/T2_MacSat03_RTE_vs_GarSat03.png'; fig.savefig(p, dpi=450); plt.close(fig)
    MF.manifest(p, ARGS, f'Mac C_mac_LG08 Mac_SAT00626 detail 31480000-31510000; Gar C_gar_LG18 Gar_SAT01084 detail 20640000-20670000')
    return p


def fig3(T):
    G = 'Mac'; c = 'C_mac_LG22'; fa = Fasta(FA.replace('{G}', G))
    E = [r for r in T[(G, 'E')] if r['chrom'] == c]
    def copies(run, fam): return sorted([r for r in E if r['run_id'] == run and r['label'] == fam and 'direct_run_overlap=yes' in r['detail']], key=lambda r: r['start0'])
    e90 = copies('Mac_E07589', 'Mac_AC_E90'); e71 = copies('Mac_E07536', 'Mac_AC_E71')
    def stats(cp, M):
        ss = np.diff([r['start0'] for r in cp]); tr = np.array([cp[i + 1]['start0'] - cp[i]['end'] for i in range(len(cp) - 1)])
        ok = ss <= 3 * M; return ss, tr[ok] / 2.0
    s90, n90 = stats(e90, 31); s71, n71 = stats(e71, 54)
    chk = dict(E90_copies=len(e90), E90_start_to_start_median=float(np.median(s90)), E90_tract_n_median=float(np.median(n90)),
               E71_copies=len(e71), E71_start_to_start_median=float(np.median(s71)), E71_tract_n_median=float(np.median(n71)))
    print('fig3 check', chk)
    run = next(r for r in T[(G, 'RUN')] if r['run_id'] == 'Mac_E07589'); run71 = next(r for r in T[(G, 'RUN')] if r['run_id'] == 'Mac_E07536')
    fig = plt.figure(figsize=(10, 13))
    # (a) locus context
    ax = fig.add_axes([0.18, 0.80, 0.78, 0.11]); lo, hi = 360000, 530000
    for r in MF.on(T[(G, 'RUN')], c, lo, hi): ax.add_patch(Rectangle((r['start0'] / 1e3, 1.6 + (0.2 if r['strand'] != '-' else -0.2)), max((r['end'] - r['start0']) / 1e3, 0.25), 0.35, color=MF.run_colour(r), lw=0))
    for i, s in enumerate(E_STATUS_ORDER):
        for r in MF.on(E, c, lo, hi):
            if r['status'] == s: ax.add_patch(Rectangle((r['start0'] / 1e3, 0.95 - i * 0.22), 0.2, 0.17, color=E_STATUS_COL[s], lw=0))
    for rr, nm in ((run71, 'E71 run\nMac_E07536'), (run, 'E90 run\nMac_E07589')):
        ax.annotate(nm, xy=((rr['start0'] + rr['end']) / 2e3, 2.05), xytext=((rr['start0'] + rr['end']) / 2e3, 2.7), ha='center', fontsize=9.5, arrowprops=dict(arrowstyle='->', lw=1))
    ax.set_xlim(lo / 1e3, hi / 1e3); ax.set_ylim(0.2, 3.4); ax.set_yticks([1.6, 0.62]); ax.set_yticklabels(['SAT runs (+/-)', 'E calls by status'])
    ax.set_xlabel(f'{c} position (kb)'); ax.set_title('(a) Mac_SAT01513 (LG22, class S, MacSatMicro_AC-dominated): runs and provisional E calls', loc='left', fontsize=11)
    for s in ('top', 'right', 'left'): ax.spines[s].set_visible(False)
    ax.tick_params(axis='y', length=0)
    # (b) E90 run to scale
    ax = fig.add_axes([0.18, 0.61, 0.78, 0.10]); a, b = run['start0'] - 100, run['end'] + 100
    ax.add_patch(Rectangle((run['start0'] - a, 1.75), run['end'] - run['start0'], 0.3, color=COL['AC'], lw=0))
    for r in MF.on(T[(G, 'ACSEQ')], c, a, b): ax.add_patch(Rectangle((r['start0'] - a, 1.25), r['end'] - r['start0'], 0.3, color=COL.get(r['family'], COL['AT']), lw=0))
    for r in MF.on(E, c, a, b):
        col = '#111111' if r['label'] == 'Mac_AC_E90' else '#e67e22'
        ax.add_patch(Rectangle((r['start0'] - a, 0.55 if r['label'] == 'Mac_AC_E90' else 0.2), max(r['end'] - r['start0'], 4), 0.28, color=col, lw=0))
    ax.set_xlim(0, b - a); ax.set_ylim(0, 2.3); ax.set_yticks([1.9, 1.4, 0.69, 0.34]); ax.set_yticklabels(['catalogue run', '(motif)n scan', 'E90 copies', 'other E calls'])
    ax.set_xlabel(f'bp from {c}:{a:,}'); ax.set_title(f"(b) run Mac_E07589 ({run['end'] - run['start0']:,} bp): {len(e90)} E90 copies inside an AC-rich tract run", loc='left', fontsize=11)
    for s in ('top', 'right', 'left'): ax.spines[s].set_visible(False)
    ax.tick_params(axis='y', length=0)
    # (c) first modules to scale + sequence
    ax = fig.add_axes([0.05, 0.40, 0.91, 0.13]); ax.axis('off'); k = 9; x0 = e90[0]['start0']; xe = e90[k]['end']
    for j in range(k + 1):
        s, e = e90[j]['start0'] - x0, e90[j]['end'] - x0; ax.add_patch(Rectangle((s, 0.9), e - s, 0.5, color='#111111', lw=0))
        if j < k:
            t0, t1 = e, e90[j + 1]['start0'] - x0
            if t1 > t0:
                ax.add_patch(Rectangle((t0, 1.0), t1 - t0, 0.3, color=COL['AC'], lw=0)); ax.text((t0 + t1) / 2, 1.5, f'{(t1 - t0) / 2:g}', ha='center', va='bottom', fontsize=9.5)
    ax.set_xlim(-2, xe - x0 + 2); ax.set_ylim(-1.6, 2.3)
    ax.text(0, 2.25, f'(c) first {k} modules to scale (start {c}:{x0:,})' + chr(10) + 'black = E90 call, magenta = intervening sequence (mostly (AC)n), number = n = intervening bp / 2', fontsize=11, va='bottom')
    seq = fa.get(c, x0, e90[2]['end']).decode(); spans = [(r['start0'] - x0, r['end'] - x0) for r in e90[:3]]
    line = ''.join(ch.upper() if any(p <= i < q for p, q in spans) else ch.lower() for i, ch in enumerate(seq))
    ax.text(0, 0.2, 'sequence of modules 1-3 (+ strand; UPPER = E90 call, lower = intervening sequence):', fontsize=9.5, va='top')
    ax.text(0, -0.45, line, fontsize=8.8, family='monospace', va='top')
    # (d) histograms E90 vs E71
    for j, (ss, nn, nm, M, call) in enumerate(((s90, n90, 'E90 (Mac_E07589)', 31, 'module support (q 0.017)'), (s71, n71, 'E71 (Mac_E07536)', 54, 'short-spacing test unsupported (q 0.67)'))):
        a1 = fig.add_axes([0.08 + j * 0.48, 0.20, 0.38, 0.14]); a1.hist(ss[ss <= 150], bins=np.arange(0, 152, 4), color='#111111' if j == 0 else '#e67e22')
        a1.axvline(M, color='#555', ls='--', lw=1); a1.set_xlabel('E start-to-start spacing (bp)'); a1.set_ylabel('pairs')
        a1.set_title(f'(d{j + 1}) {nm}: {len(ss) + 1} copies\nmedian {np.median(ss):g} bp; {call}', loc='left', fontsize=10.5)
        a2 = fig.add_axes([0.08 + j * 0.48, 0.075, 0.38, 0.075]); a2.hist(nn, bins=np.arange(0, 40, 1), color=COL['AC']); a2.set_xlabel('(AC)n tract n between copies (spacing <= 3 x module)', fontsize=10)
        a2.set_ylabel('pairs', fontsize=10); a2.tick_params(labelsize=9)
    fig.text(0.02, 0.99, r'$\it{C.\ macrocephalus}$ Mac_SAT01513: (AC)n-E90 compound module inside an AC-rich array', fontsize=13.5, fontweight='bold', va='top')
    fig.text(0.02, 0.965, 'locally repeated (AC)n-E architecture within one array; not a >= 100-bp SAT monomer and not a genome-wide validated E family' + chr(10) + '(E-v4 calls provisional; HMM v1 released no model; E90 9-bp core alone is not a genome-wide family marker)',
             fontsize=9.2, va='top')
    h = [Patch(color=COL['AC-rich low-complexity'], label='AC-rich run / (AC)n tract'), Patch(color=COL['named family'], label='other named SAT run'),
         Patch(color=COL['AT'], label='other (motif)n tract')] + [Patch(color=E_STATUS_COL[s_], label=f'(a) E: {s_.replace("E: ", "")}') for s_ in E_STATUS_ORDER] + [
         Patch(color='#e67e22', label='(b) other E calls, any status')]
    fig.legend(handles=h, loc='center left', bbox_to_anchor=(0.04, 0.395), ncol=3, fontsize=8.6, frameon=False)
    MF.stamp(fig, 'data: E_PERIOD_TABLE_2026-11-23 (= E_period_modules v2 page 3 runs)')
    p = f'{OUT}/T3_MacSAT01513_ACn_E90_module.png'; fig.savefig(p, dpi=450); plt.close(fig)
    MF.manifest(p, ARGS, f'Mac {c}:{lo}-{hi}; E90 run Mac_E07589 {run["start0"]}-{run["end"]}; E71 run Mac_E07536 {run71["start0"]}-{run71["end"]}', {k_: v for k_, v in chk.items()})
    return p, chk


def main():
    os.makedirs(OUT, exist_ok=True); T = MF.load_table()
    D = {}
    for G in ('Mac', 'Gar'):
        for r in read_tsv(f'{RES}/DOMAINS_{G}_2026-11-23.tsv'): D[(G, r['locus_id'])] = r
    for p in (fig1(T), fig2(T, D), fig3(T)[0]): print(p)


if __name__ == '__main__':
    main()
