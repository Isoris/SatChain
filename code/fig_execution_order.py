"""fig_execution_order.py (2026-11-15): execution order of the SatChain v4.8 fresh run (run_fresh_v48.sh U/S/N + run_chain_fresh.sh A-H),
with the status of each stage. Output: figures/execution_order_v48_fresh.pdf / .png (450 dpi)."""
import os, textwrap
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

R = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); OUT = os.path.join(R, 'figures'); os.makedirs(OUT, exist_ok=True)
COL = {'done': '#d9ead3', 'open': '#d9c6f2', 'wait': '#eeeeee', 'input': '#ffffff'}
EDGE = {'done': '#5b8c51', 'open': '#6a3fa0', 'wait': '#9a9a9a', 'input': '#444444'}

# (stage label, scripts, status)
STAGES = [
    ('U  candidates', '57 genome tandem scan  >  58 calibrate  >  58b new candidates  >  58c to 02 format', 'done'),
    ('S  step 03, main arrays', '03_monomer_copies (seed > StringDecomposer > rebuild C / P classes > final pass > k-mer rescue K)', 'done'),
    ('N  step 03, new candidates', '03_monomer_copies, same settings', 'done'),
    ('Families', 'famnew: export class consensuses > BLAST vs v4.5 library > assign > apply to copies', 'open'),
    ('A  catalogue pass 1', '56 path HMM  >  val56 run filter  >  59 catalogue  >  59d family names', 'wait'),
    ('B  unit content', '59g unit content', 'wait'),
    ('C  catalogue pass 2', '59 catalogue  >  59c TE layer (+ min rule)  >  59d names  >  59e interruptions', 'wait'),
    ('D  sequence clusters', '55 pooled k-mer clusters  >  59f', 'wait'),
    ('E  runs of record', 'runs_of_record', 'wait'),
    ('F  topology', '53 array segmentation  >  53b topology compare  >  53b o2 summary', 'wait'),
    ('G  release', '59g run axis  >  59h family metrics  >  library v1.0.1 export  >  IGV tracks  >  pair check', 'wait'),
    ('H  benchmarks + figures', 'band test  >  benchmark plots  >  ideograms', 'wait'),
    ('Numbers', 'regenerate_numbers_v48  >  compare v4.7 / v4.8  >  family crosswalk', 'wait'),
]
INPUTS = [('arrays of record', 'v4.7 tables 02 / 31 / 36', 0), ('genome + annotation', 'fClaHyb_func_annotation_v1.0', 0),
          ('family library', 'v4.5 step 04, 13 Oct 2026\n4,383 Gar + 6,343 Mac families', 3)]

fig, ax = plt.subplots(figsize=(7.2, 8.4)); ax.set_xlim(0, 10); ax.set_ylim(-0.9, len(STAGES) + 0.9); ax.axis('off')
X0, W, H = 0.2, 6.9, 0.62
ys = {}
for i, (lab, scr, st) in enumerate(STAGES):
    y = len(STAGES) - i - 0.3; ys[i] = y
    ax.add_patch(FancyBboxPatch((X0, y - H / 2), W, H, boxstyle='round,pad=0.02,rounding_size=0.08', fc=COL[st], ec=EDGE[st], lw=1.6 if st == 'open' else 0.9))
    ax.text(X0 + 0.12, y + 0.11, lab, fontsize=8.6, fontweight='bold', va='center', color='black')
    ax.text(X0 + 0.12, y - 0.15, scr, fontsize=6.2, va='center', color='black', wrap=True)
    if i: ax.annotate('', xy=(X0 + 0.45, y + H / 2), xytext=(X0 + 0.45, ys[i - 1] - H / 2), arrowprops=dict(arrowstyle='-|>', color='#555', lw=0.8))
# inputs on the right
for k, (lab, sub, tgt) in enumerate(INPUTS):
    y = ys[tgt] + (0.42 if tgt == 0 and k == 0 else -0.42 if tgt == 0 else 0)
    hh = 0.45 if chr(10) in sub else 0.3
    ax.add_patch(FancyBboxPatch((7.55, y - hh), 2.3, 2 * hh, boxstyle='round,pad=0.02,rounding_size=0.06', fc=COL['input'], ec=EDGE['input'], lw=0.7, ls='--'))
    ax.text(7.65, y + hh - (0.15 if chr(10) in sub else 0.17), lab, fontsize=7, fontweight='bold', va='center'); ax.text(7.65, y + (0.08 if chr(10) in sub else -0.1), sub, fontsize=5.6, va='top' if chr(10) in sub else 'center', linespacing=1.3)
    ax.annotate('', xy=(X0 + W, ys[tgt]), xytext=(7.55, y), arrowprops=dict(arrowstyle='-|>', color='#444', lw=0.7))
ax.text(7.6, ys[3] - 0.62, 'open: which method assigns\nfamilies, and whether to rerun\nstep 04 on the v4.8 classes', fontsize=6, color='black', va='top',
        bbox=dict(fc=COL['open'], ec=EDGE['open'], lw=0.8, boxstyle='round,pad=0.25'))
# where each script runs
ax.text(X0 + W + 0.08, ys[1], 'WSL', fontsize=6, rotation=90, va='center', color='#444'); ax.text(X0 + W + 0.08, ys[2], 'WSL', fontsize=6, rotation=90, va='center', color='#444')
# legend
for k, lab, x in [('done', 'done 2026-11-15 (03 identical to the pilot)', 0.25), ('open', 'decision open', 4.3), ('wait', 'waiting', 6.2), ('input', 'input of record', 7.8)]:
    ax.add_patch(FancyBboxPatch((x, -0.75), 0.28, 0.22, boxstyle='round,pad=0.01', fc=COL[k], ec=EDGE[k], lw=0.8, ls='--' if k == 'input' else '-'))
    ax.text(x + 0.35, -0.64, lab, fontsize=6.2, va='center')
ax.text(0.2, len(STAGES) + 0.55, 'SatChain v4.8 fresh run: execution order', fontsize=11, fontweight='bold')
ax.text(0.2, len(STAGES) + 0.2, 'run_fresh_v48.sh U / S / N, then run_chain_fresh.sh A-H (Windows Git Bash unless marked WSL)', fontsize=7, color='#333')
fig.text(0.01, 0.003, 'Provenance: satchain_v4.8_fresh_2026-11-15/code/{run_fresh_v48.sh, run_chain_fresh.sh}; repo F:/data/SatChain_classify '
         '(branch classify-2026-11-09, uncommitted v4.8 edits); script fig_execution_order.py, 2026-11-15', fontsize=4.6, color='#555')
plt.tight_layout(rect=(0, 0.015, 1, 1))

# ---- page 2: script > what it does (from the script docstrings)
SCRIPTS = [
    ('U', '57_genome_tandem_scan', 'Tiles every chromosome in windows; measures label-free tandem signal at each lag (micro- to ~1-kb units).'),
    ('U', '58_scan_calibrate', 'Calibrates the scan against a null of ordinary genome windows; sets the tiers (p99.9).'),
    ('U', '58b_new_candidates', 'New tandem candidates outside the known arrays; tests recurrence and 3-copy chains against a shuffle.'),
    ('U', '58c_new_arrays_02format', 'Writes the new candidates in the table format step 03 reads.'),
    ('S/N', '03_monomer_copies', 'Cuts each array into copies: seed > StringDecomposer > rebuild classes C (and P pool) > final pass.'),
    ('S/N', 'kmer_rescue', 'Inside 03: finds extra units from 15-mer spacing (K classes); keeps them only if they explain new bases.'),
    ('Fam', 'famnew', 'Gives each class a family: BLAST of class consensus vs the v4.5 family library; writes family_id to copies.'),
    ('A', '56_path_hmm', 'Reads the copies in order along the chromosome; a 2-state HMM calls runs (satellite stretches).'),
    ('A', 'val56_runfilter', 'Checks each run against a background null (k-mer excess); keeps the runs that pass.'),
    ('A/C', '59_final_catalogue', 'The validated catalogue of one haplotype: runs, family, tier, overlaps resolved, gene arrays flagged.'),
    ('A/C', '59d_family_names', 'Groups unmatched classes into NewSat families; ranks all families by bp and names them (CgaSat001...).'),
    ('B', '59g_unit_content', 'What is inside each family unit (genes, TE pieces, 5S...), read from the unit sequence itself.'),
    ('C', '59c_te_layer', 'TE content of each run without counting the satellite itself (EDTA overlap rules).'),
    ('C', '59e_interruptions', 'Gaps between neighbouring runs of one family: TE insertion, other repeat, assembly gap...'),
    ('D', '55a-d + 59f_apply_clusters', 'k-mer composition clusters of monomers (sequence clusters, K chosen by stability); added to the catalogue.'),
    ('E', 'runs_of_record', 'Writes the runs-of-record tables the manuscript figures and tables read.'),
    ('F', '53_array_segmentation', 'Windowed features and local topology inside each run.'),
    ('F', '53b_topology_compare', 'Each run as an ordered path of copy states; big topology vs sub-topologies.'),
    ('F', '53b_o2_summary', 'Second-order (Miga) test summarised over the runs.'),
    ('G', '59g_run_axis', 'The unit-content axis per run, for the 5S-related families (MacSat06 decision).'),
    ('G', '59h_family_metrics', 'Standard per-family satellitome table (copies, bp, unit length, identity, loci...).'),
    ('G', 'export_library_v1', 'Portable family reference library: consensus FASTA + catalogue + aliases + checksums.'),
    ('G', 'igv_tracks_v47', 'IGV tracks (BED / GFF3 / bedGraph) and a one-click session per haplotype.'),
    ('G', 'library_pair_check', 'QC: is a family pair shared by the two haplotypes really the same family?'),
    ('H', 'benchmark_band_test', 'Are scan windows just below the old threshold tandem? (band test).'),
    ('H', 'plot_benchmarks', 'One figure per decision of the run, from the shipped tables.'),
    ('H', 'ideogram_share_v48', 'Chromosome ideograms of the catalogue.'),
    ('Num', 'regenerate_numbers + compare', 'Recomputes every number quoted in the text; compares v4.7 vs v4.8; maps old to new family names.'),
]
STC = {'U': 'done', 'S/N': 'done', 'Fam': 'open'}
fig2, ax2 = plt.subplots(figsize=(7.2, 8.4)); ax2.axis('off'); ax2.set_xlim(0, 10); ax2.set_ylim(0, len(SCRIPTS) + 2)
ax2.text(0.1, len(SCRIPTS) + 1.45, 'Script > what it does', fontsize=11, fontweight='bold')
ax2.text(0.1, len(SCRIPTS) + 0.95, 'stage letter as on page 1; repo F:/data/SatChain_classify/satchain/<script>.py', fontsize=6.8, color='#333')
for i, (stg, sc, what) in enumerate(SCRIPTS):
    y = len(SCRIPTS) - i; st = STC.get(stg, 'wait')
    ax2.add_patch(FancyBboxPatch((0.1, y - 0.4), 9.85, 0.8, boxstyle='square,pad=0', fc=COL[st] if i % 2 == 0 or st != 'wait' else '#f7f7f7', ec='none'))
    ax2.text(0.2, y, stg, fontsize=6.6, fontweight='bold', va='center')
    ax2.text(0.85, y, sc, fontsize=6.4, va='center', family='monospace')
    ax2.text(3.85, y, textwrap.fill(what, 78), fontsize=6.0, va='center', linespacing=1.15)
fig2.text(0.01, 0.003, 'Provenance: one-line summaries of each script docstring (repo branch classify-2026-11-09), fig_execution_order.py, 2026-11-15',
          fontsize=4.6, color='#555')
plt.tight_layout(rect=(0, 0.015, 1, 1))
from matplotlib.backends.backend_pdf import PdfPages
with PdfPages(os.path.join(OUT, 'execution_order_v48_fresh.pdf')) as pdf:
    pdf.savefig(fig); pdf.savefig(fig2)
fig.savefig(os.path.join(OUT, 'execution_order_v48_fresh_p1.png'), dpi=450); fig2.savefig(os.path.join(OUT, 'execution_order_v48_fresh_p2.png'), dpi=450)
print(os.path.join(OUT, 'execution_order_v48_fresh.pdf'))
