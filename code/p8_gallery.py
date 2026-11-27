#!/usr/bin/env python
"""p8_gallery.py (2026-11-17, pattern 8): one page per strand switch, candidate centromere arrays first.

Page: A the locus to scale (strand of every scan window, catalogue runs with the catalogue strand, assembly gaps, breakpoint);
B zoom on the breakpoint (identity of each window to the two strands of the family representative, what lies in the interval);
C mirror test of the two arms (chunk i on the left vs reverse complement of chunk j on the right); D classification and evidence.
All numbers come from switch_summary.tsv / switches.tsv / windows.tsv.gz. Text stays text (pdf.fonttype 42). READ-ONLY except output.
"""
import sys, os, csv, gzip, collections, datetime, textwrap
import numpy as np
csv.field_size_limit(1 << 30)
V = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
ARCH = os.path.join(V, 'architecture_2026-11-17'); OUT = os.path.join(V, 'patterns_2026-11-17', 'P8_strand_switches')
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from matplotlib.backends.backend_pdf import PdfPages
plt.rcParams.update({'font.family': 'Arial', 'font.size': 7, 'pdf.fonttype': 42, 'ps.fonttype': 42, 'axes.spines.top': False, 'axes.spines.right': False})
def rd(p): return list(csv.DictReader(open(p, newline=''), delimiter='\t'))
CP, CM, CO, CN, CB = '#2F6DB5', '#D1495B', '#B8B8B8', '#111111', '#7B3FA0'
TEC = {'TE': '#C9A66B', 'RTE': '#8C6D31', 'INS': '#59A14F', 'NCRNA': '#EDC948', 'GAP': '#111111', 'SATN': '#76B7B2'}
VCOL = {'likely real': '#2E7D32', 'likely assembly': '#C0392B', 'undetermined': '#555555'}

def spans(wins, key):
    out = []
    for (s, e, c) in wins:
        if c != key: continue
        if out and s <= out[-1][1]: out[-1][1] = e
        else: out.append([s, e])
    return [(a, b - a) for a, b in out]

def main():
    only = set(sys.argv[1].split(',')) if len(sys.argv) > 1 else None
    SUM = rd(os.path.join(OUT, 'switch_summary.tsv')); RAW = {r['switch_id']: r for r in rd(os.path.join(OUT, 'switches.tsv'))}
    loci = {r['locus_id']: r for r in rd(os.path.join(ARCH, 'loci.tsv'))}
    need = {r['locus_id'] for r in SUM}
    frame = collections.defaultdict(dict)
    for r in rd(os.path.join(OUT, 'locus_families.tsv')): frame[r['locus_id']][r['family']] = r['frame_vs_reference']
    WIN = collections.defaultdict(list)
    with gzip.open(os.path.join(OUT, 'windows.tsv.gz'), 'rt') as fh:
        fh.readline()
        for l in fh:
            f = l.rstrip('\n').split('\t')
            if f[1] in need: WIN[f[1]].append((int(f[3]), int(f[4]), f[5], float(f[6]), float(f[7]), f[8], f[9]))
    coarse = collections.defaultdict(list); fine = collections.defaultdict(list)
    for r in rd(os.path.join(ARCH, 'features.tsv')):
        if r['locus_id'] in need: r['start0'] = int(r['start0']); r['end'] = int(r['end']); (coarse if r['level'] == 'coarse' else fine)[r['locus_id']].append(r)
    bysw = collections.defaultdict(list)
    for r in SUM: bysw[r['locus_id']].append(r)
    name = 'strand_switch_gallery.pdf' if not only else 'strand_switch_gallery_test.pdf'
    idx = []
    with PdfPages(os.path.join(OUT, name)) as pdf:
        # ---- how to read
        fig = plt.figure(figsize=(11.69, 8.27)); fig.text(0.04, 0.93, 'Strand switches in satellite loci: one page per switch', fontsize=17, fontweight='bold')
        n = collections.Counter(r['class'] for r in SUM); v = collections.Counter(r['assembly_or_real'] for r in SUM)
        txt = f"""{len(SUM)} switches found by the direct scan in both genomes ({sum(1 for r in SUM if r['candidate_centromere_array'] == '1')} in candidate centromere arrays, shown first).
At the breakpoint: satellite directly against satellite {n['direct_junction']}; short interruption {n['short_interruption']}; interruption > 1 kb {n['interruption']}; assembly gap within 200 bp {n['assembly_gap']}.
Verdict: likely real {v['likely real']}; likely assembly {v['likely assembly']}; undetermined {v['undetermined']}.

HOW THE STRAND IS CALLED. Each window of the genome (one unit long, 100-300 bp, half a window step) is aligned to the family representative repeated, on both strands.
A window is '+' or '-' when it matches one strand at >= 70 % and the other strand at least 8 points less. Nothing comes from the per-array class consensus.
Families of a locus whose representatives align to each other share one strand frame; an unrelated family is drawn grey and is never compared.

PANEL A. The locus to scale. Blue above the line = windows on the + strand; red below = windows on the - strand; grey = satellite of an unrelated family.
The thin row under it shows the catalogue runs coloured by the strand the catalogue gave them (so disagreements are visible). Black ticks = assembly gaps (N).
Purple line = this switch; thin purple lines = the other switches of the locus.

PANEL B. Zoom on the breakpoint. Blue line = identity of each window to the + strand of the representative, red line = to the - strand (0 = no alignment within the limit).
Purple band = breakpoint interval (left arm end to right arm start). Boxes under the lines = what array_architecture annotated there (TE, RTE LINE, ~6-kb insert, ncRNA, assembly gap).

PANEL C. Mirror test. Chunk 1, 2, 3 ... counted outward from the junction on the left (rows) against the reverse complement of chunk 1, 2, 3 ... on the right (columns).
Mirrored arms (a recent inversion duplication) give a bright diagonal: each chunk matches its mirror partner best. An ordinary array gives a flat matrix.

PANEL D. What the switch is, the monomer position where each arm breaks (a junction that is its own mirror image breaks both arms at the same position),
the evidence from other assemblies (does one alignment block of a Flye or hifiasm assembly cross the breakpoint), Hi-C where a block is >= 20 kb, the verdict and the one check that would settle it.

Monomer positions are positions in the family representative (1-based). 'convergent' = + then -, 'divergent' = - then +; the sign depends on how the representative was written, the change does not."""
        fig.text(0.04, 0.86, txt, fontsize=8.2, va='top', linespacing=1.55)
        fig.text(0.97, 0.012, f'p8_gallery.py {datetime.date.today()} | tables: patterns_2026-11-17/P8_strand_switches/switch_summary.tsv, switches.tsv, windows.tsv.gz', fontsize=5.5, color='#555555', ha='right')
        pdf.savefig(fig); plt.close(fig)
        for r in SUM:
            if only and r['switch_id'] not in only: continue
            k = r['locus_id']; L = loci[k]; a0, b0 = int(L['start0']), int(L['end']); W = WIN[k]; fr = frame[k]; s = RAW[r['switch_id']]
            lo, hi = int(r['breakpoint_start0']), int(r['breakpoint_end'])
            def cls(f, c):
                if c not in '+-pm': return None
                if s['frame'] == 'locus': return c if c in '+-' else 'o'
                if f == s['frame']: return {'p': '+', 'm': '-'}.get(c, c)
                return 'o'
            wins = [(x[0], x[1], cls(x[2], x[6])) for x in W]
            fig = plt.figure(figsize=(11.69, 8.27))
            cen = 'candidate centromere array' if r['candidate_centromere_array'] == '1' else 'not a candidate centromere array'
            fig.text(0.04, 0.955, f"{r['switch_id']}   {r['genome']} {r['chrom']}:{lo:,}-{hi:,}   {k}", fontsize=15, fontweight='bold')
            fig.text(0.04, 0.925, f"{cen}; architecture class {r['arch_class']}; dominant family {r['dominant_family']}; locus {a0:,}-{b0:,} ({(b0 - a0) / 1000:.0f} kb); strand frame: {s['frame']}", fontsize=8)
            fig.text(0.04, 0.902, textwrap.shorten(r['what_it_is'], 190), fontsize=9, fontweight='bold', color=CB)
            fig.text(0.96, 0.955, r['assembly_or_real'].upper(), fontsize=13, fontweight='bold', color=VCOL[r['assembly_or_real']], ha='right')
            # ---- A locus
            ax = fig.add_axes([0.06, 0.70, 0.90, 0.15])
            for key, col, y in (('+', CP, 0.05), ('-', CM, -1.05), ('o', CO, -0.25)):
                sp = spans(wins, key)
                if sp: ax.broken_barh(sp, (y, 1.0 if key != 'o' else 0.5), color=col, lw=0)
            for cr in coarse[k]:
                if cr['kind'] in ('RUN_SAT', 'RUN_GENE'): ax.broken_barh([(cr['start0'], cr['end'] - cr['start0'])], (-1.75, 0.35), color={'+': CP, '-': CM}.get(cr['strand'], CO), lw=0, alpha=0.75)
            for f in fine[k]:
                if f['kind'] == 'GAP': ax.plot([(f['start0'] + f['end']) / 2] * 2, [1.15, 1.6], color=CN, lw=1.2)
            for o in bysw[k]:
                m = (int(o['breakpoint_start0']) + int(o['breakpoint_end'])) / 2; me = o['switch_id'] == r['switch_id']
                ax.plot([m, m], [-1.9, 1.7], color=CB, lw=1.6 if me else 0.4, alpha=1 if me else 0.6, zorder=5)
            ax.axhline(0, color='#888888', lw=0.4); ax.set_xlim(a0, b0); ax.set_ylim(-1.95, 1.75); ax.set_yticks([0.55, -0.55, -1.57]); ax.set_yticklabels(['+ strand', '- strand', 'catalogue runs'], fontsize=6.5)
            ax.ticklabel_format(axis='x', style='plain'); ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda x, p: f'{x / 1e6:.3f}'))
            ax.set_xlabel(f"X AXIS = POSITION ON {r['chrom']} (Mb), LOCUS TO SCALE", fontweight='bold', fontsize=7); ax.set_title('A. The locus: strand of every window', loc='left', fontsize=9, fontweight='bold')
            ax.legend(handles=[Patch(color=CP, label='window on + strand (scan)'), Patch(color=CM, label='window on - strand (scan)'), Patch(color=CO, label='satellite of an unrelated family'),
                               Patch(color=CP, alpha=0.75, label='catalogue run, catalogue strand +'), Patch(color=CM, alpha=0.75, label='catalogue run, catalogue strand -'),
                               Line2D([], [], color=CN, lw=1.2, label='assembly gap'), Line2D([], [], color=CB, lw=1.6, label='this switch'), Line2D([], [], color=CB, lw=0.4, label='other switches')],
                      fontsize=5.5, frameon=False, ncol=8, loc='lower left', bbox_to_anchor=(0.0, 1.13), handlelength=1.2, columnspacing=1.0)
            # ---- B zoom
            pad = max(1500, min(hi - lo, 4000)); z0, z1 = lo - pad, hi + pad
            ax = fig.add_axes([0.06, 0.37, 0.56, 0.22]); xs, yf, yr = [], [], []
            for (ws, we, f, x, y, cf, cl) in W:
                if we < z0 or ws > z1: continue
                if s['frame'] == 'locus' and fr.get(f) == '-': x, y = y, x
                if s['frame'] != 'locus' and f != s['frame']: x, y = 0.0, 0.0
                if s['frame'] == 'locus' and f and fr.get(f, '.') not in '+-': x, y = 0.0, 0.0
                xs.append((ws + we) / 2); yf.append(x); yr.append(y)
            ax.axvspan(lo, max(hi, lo + (z1 - z0) / 400), color=CB, alpha=0.18, lw=0)
            ax.plot(xs, yf, color=CP, lw=0.9, marker='o', ms=1.8); ax.plot(xs, yr, color=CM, lw=0.9, marker='o', ms=1.8)
            ax.axhline(70, color='#888888', lw=0.4, ls=':'); ax.text(z1, 71, '70 %', fontsize=5.5, ha='right', color='#666666')
            used = set(); yb = -22
            for f in fine[k]:
                if f['end'] < z0 or f['start0'] > z1: continue
                kd = f['kind']; used.add(kd); a, b = max(z0, f['start0']), min(z1, f['end'])
                ax.broken_barh([(a, b - a)], (yb, 12), color=TEC.get(kd, '#999999'), lw=0.3, edgecolor='white')
                if (b - a) > (z1 - z0) * 0.07: ax.text((a + b) / 2, yb + 6, (f['sublabel'] or f['label'])[:16] + f['strand'], ha='center', va='center', fontsize=5, color='white' if kd in ('GAP', 'RTE') else 'black')
            ax.set_xlim(z0, z1); ax.set_ylim(-26, 104); ax.set_yticks([0, 25, 50, 75, 100])
            ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda x, p: f'{x:,.0f}')); ax.tick_params(axis='x', labelsize=6)
            ax.set_xlabel(f"X AXIS = POSITION ON {r['chrom']} (bp), {(z1 - z0) / 1000:.1f} kb AROUND THE BREAKPOINT", fontweight='bold', fontsize=7); ax.set_ylabel('Y AXIS = IDENTITY OF THE WINDOW\nTO THE REPRESENTATIVE (%)', fontweight='bold', fontsize=6.5)
            ax.set_title(f"B. Zoom: breakpoint interval {lo:,}-{hi:,} ({int(r['width_bp']):,} bp)", loc='left', fontsize=9, fontweight='bold')
            names = {'TE': 'TE (EDTA)', 'RTE': 'RTE LINE hit', 'INS': '~6-kb insert hit', 'NCRNA': 'ncRNA gene', 'GAP': 'assembly gap', 'SATN': 'nested satellite run'}
            ax.legend(handles=[Line2D([], [], color=CP, marker='o', ms=2, lw=0.9, label='identity to + strand'), Line2D([], [], color=CM, marker='o', ms=2, lw=0.9, label='identity to - strand'),
                               Patch(color=CB, alpha=0.18, label='breakpoint interval')] + [Patch(color=TEC.get(u, '#999999'), label=names.get(u, u)) for u in sorted(used)],
                      fontsize=5.5, frameon=False, ncol=7, loc='lower left', bbox_to_anchor=(0.0, 1.09), handlelength=1.2, columnspacing=1.0)
            # ---- C mirror
            ax = fig.add_axes([0.70, 0.37, 0.20, 0.22]); mm = s['mirror_matrix']
            if mm:
                M = np.array([[float(x) if x else np.nan for x in row.split(',')] for row in mm.split(';')]); im = ax.imshow(M, cmap='viridis', vmin=max(40, np.nanmin(M) - 1), vmax=100, aspect='auto')
                for i in range(M.shape[0]):
                    for j in range(M.shape[1]):
                        if not np.isnan(M[i, j]): ax.text(j, i, f'{M[i, j]:.0f}', ha='center', va='center', fontsize=5, color='white' if M[i, j] < (np.nanmin(M) + 100) / 2 else 'black')
                ax.set_xticks(range(M.shape[1])); ax.set_xticklabels(range(1, M.shape[1] + 1), fontsize=6); ax.set_yticks(range(M.shape[0])); ax.set_yticklabels(range(1, M.shape[0] + 1), fontsize=6)
                cax = fig.add_axes([0.91, 0.37, 0.008, 0.22]); cb = fig.colorbar(im, cax=cax); cb.set_label('identity of the two chunks (%)', fontsize=6); cb.ax.tick_params(labelsize=5.5)
                ax.set_xlabel(f"X AXIS = CHUNK ON THE RIGHT ARM (reverse complement),\n1 = next to the junction; chunk = {s['mirror_chunk_bp']} bp", fontweight='bold', fontsize=6.3); ax.set_ylabel('Y AXIS = CHUNK ON THE LEFT ARM', fontweight='bold', fontsize=6.3)
            else:
                ax.axis('off'); ax.text(0.5, 0.5, f"mirror test not possible:\n{s['mirror_verdict']}\n(left arm {int(s['left_arm_bp']):,} bp, right arm {int(s['right_arm_bp']):,} bp;\n3 chunks of {s['mirror_chunk_bp']} bp needed on each side)", ha='center', va='center', fontsize=7.5, transform=ax.transAxes)
            ax.set_title(f"C. Mirror test: {s['mirror_verdict']}" + (f" (diagonal {s['mirror_diag']} vs other {s['mirror_offdiag']})" if mm else ''), loc='left', fontsize=9, fontweight='bold')
            # ---- D text
            same = {'1': 'yes', '0': 'no', '': 'not comparable'}[r['same_monomer_position']]
            lines = [f"CLASS: {r['class'].replace('_', ' ')}{' / ' + r['subclass'] if r['subclass'] else ''}; {s['orientation']}; left arm {int(s['left_arm_bp']):,} bp ({s['family_left']}, {s['left_arm_identity']} % to its representative), right arm {int(s['right_arm_bp']):,} bp ({s['family_right']}, {s['right_arm_identity']} %).",
                     f"BREAKPOINT: left arm ends at {int(s['left_arm_end']):,} (uncertainty {s['left_uncertainty']}), right arm starts at {int(s['right_arm_start']):,} (uncertainty {s['right_uncertainty']}); N bases within 200 bp: {s['N_bp_within_200bp']}; nearest assembly gap (AGP): {r['distance_to_nearest_AGP_gap_bp']} bp.",
                     f"MONOMER POSITION: left arm ends at position {s['monomer_pos_left_end']} of {s['unit_bp_left']}, right arm starts at position {s['monomer_pos_right_start']} of {s['unit_bp_right']}; same position on both arms: {same}. Subfamily left | right: {s['subfamily_left'] or 'none'} | {s['subfamily_right'] or 'none'}. Same catalogue run on both sides: {'yes' if s['same_catalogue_run'] == '1' else 'no'}.",
                     f"IN THE INTERVAL: {s['interval_features'] or 'no annotated feature'}" + (f"; other satellite: {s['interval_other_satellite']}" if s['interval_other_satellite'] else '') + (f". Spacer orientation: {s['spacer_reading']} [{s['spacer_track']}]" if s['spacer_reading'] else ''),
                     f"RECURRENCE: {'the same inverted block is present in ' + str(r['recurrence_n']) + ' composite units of this locus (' + s['recurrent_block'] + ')' if int(r['recurrence_n']) >= 3 else 'single (no block of this size elsewhere in the locus)'}. Position in the locus: {float(r['rel_pos_in_locus']):.3f}.",
                     f"OTHER ASSEMBLIES: {r['paf_reading']} ({r['n_assemblies_spanning']} assemblies cross it in one alignment block; alignment ends at the breakpoint: {r['alignment_ends_at_contig_end'] or 0} at a contig end, {r['alignment_ends_inside_contig'] or 0} inside a contig)." + (f" HI-C: {r['hic']}." if r['hic'] else ''),
                     f"VERDICT: {r['assembly_or_real']}. {r['reason']}.",
                     f"CHECK THAT WOULD SETTLE IT: {r['check_that_would_settle_it']}."]
            y = 0.285
            for ln in lines:
                for i, part in enumerate(textwrap.wrap(ln, 215)):
                    fig.text(0.04, y, part, fontsize=6.9, fontweight='bold' if (i == 0 and ln.startswith('VERDICT')) else 'normal', color=VCOL[r['assembly_or_real']] if ln.startswith('VERDICT') else 'black'); y -= 0.0165
                y -= 0.006
            fig.text(0.04, 0.305, 'D. Classification and evidence', fontsize=9, fontweight='bold')
            fig.text(0.97, 0.012, f"p8_gallery.py {datetime.date.today()} | architecture_2026-11-17, denovo_final_2026-11-17 representatives, fClaHyb_{r['genome']}_LG.fa, remap_2026-11 PAFs, Hi-C full depth | row {r['switch_id']} of switch_summary.tsv", fontsize=5.5, color='#555555', ha='right')
            pdf.savefig(fig); plt.close(fig); idx.append(r['switch_id'])
    print(datetime.datetime.now().strftime('%H:%M:%S'), name, len(idx) + 1, 'pages')
main()
