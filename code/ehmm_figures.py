"""ehmm_figures.py (2026-11-22) - figure pages of the E-family HMM lane (template style: code/pilot_figure.py; canvas 10 x 9.5 in, text
10-14 pt, direct labels with real family names, every colour labelled, NEG- / POS- groups with those prefixes, violins, species italic).
Pages: 1 status + held-out / NEG- / POS- summary; 2 score violins per family with the threshold; 3 motif-only null vs iid-background
comparator; 4 boundary uncertainty; 5 core profiles (information per position, terminal states); 6 module order + preview recognition; 7 architecture-level evidence (within one array).
Writes FIGURES_E_family_HMM_library_2026-11-22.pdf + _p<N>.png (450 dpi) in the lane root. usage: python -I ehmm_figures.py"""
import sys, os, site, pickle, collections
sys.path.append(site.getusersitepackages()); HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
import numpy as np
from satutils import plot as P
import ehmm_core as H
plt = P.setup()
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
plt.rcParams.update({'mathtext.fontset': 'custom', 'mathtext.it': 'Arial:italic', 'mathtext.rm': 'Arial', 'font.size': 10})
LANE = os.path.dirname(HERE); RES = f'{LANE}/RESULTS'; NAME = 'FIGURES_E_family_HMM_library_2026-11-22'
O = pickle.load(open(f'{RES}/ehmm_state.pkl', 'rb')); FAMS = list(O); MOD = [f for f in FAMS if 'metrics' in O[f]]
SP = {'Gar': r'$\it{C.\ gariepinus}$', 'Mac': r'$\it{C.\ macrocephalus}$'}
STC = {'PASS': '#2E7D32', 'PROVISIONAL': '#E8A33D', 'FAIL': '#C62828', 'no_model_core_not_reproducible': '#8A8A8A'}
GRP = [('train', 'train copies', '#1F4E79'), ('held-out', 'held-out copies (other arrays)', '#4E79A7'), ('POS-synthetic', 'POS-synthetic (core, 1-3 edits)', '#59A14F'),
       ('NEG-shuffle eval', 'NEG-shuffle', '#E15759'), ('NEG-motif eval', 'NEG-motif', '#B07AA1'), ('NEG-tract eval', 'NEG-tract', '#9C755F')]
PROV = 'E_family_HMM_library_2026-11-22; inputs E_msa_refinement_2026-11-22 + compounds_v4 + genome FASTA; code/ehmm_*.py; 2026-11-22; provisional pending v4.9b'
FS = dict(title=13, label=11, tick=10, text=10)
pdf = PdfPages(f'{LANE}/{NAME}.pdf'); page = [0]


def save(fig):
    P.provenance(fig, PROV); page[0] += 1; pdf.savefig(fig); fig.savefig(f'{LANE}/{NAME}_p{page[0]}.png', dpi=max(P.DPI, 450)); plt.close(fig)


def head(fig, title, sub):
    fig.text(0.02, 0.975, title, fontsize=14, fontweight='bold', va='center'); fig.text(0.02, 0.948, sub, fontsize=10, va='top')


def flab(f): return f'{f}  ({O[f]["G"]} = ' + SP[O[f]['G']] + ')'


# ---------------- page 1: status summary
fig = plt.figure(figsize=(10, 9.5))
head(fig, 'E-family HMM library v1: validation per family', 'Status rule (fixed before the run): FAIL if held-out < 0.70, any NEG- > 0.10, POS- < 0.70 or train < 0.70; PROVISIONAL if core 5-11 bp,\n'
     'held-out n < 10, held-out < 0.80, NEG- > 0.05, POS- < 0.80, fold-B core differs / not testable, or CONFIRMED/CANDIDATE module order changed.')
ax = fig.add_axes([0.30, 0.17, 0.66, 0.69]); y = np.arange(len(FAMS))[::-1]
mets = [('heldout_sens', 'held-out sensitivity', '#4E79A7', 'o'), ('pos_sens', 'POS-synthetic sensitivity', '#59A14F', 's'),
        ('fp_NEG-shuffle', 'NEG-shuffle false-positive share', '#E15759', 'v'), ('fp_NEG-motif', 'NEG-motif false-positive share', '#B07AA1', '^'),
        ('fp_NEG-tract', 'NEG-tract false-positive share', '#9C755F', 'D')]
for k, (key, lab, c, mk) in enumerate(mets):
    xs = [O[f]['metrics'].get(key, np.nan) if 'metrics' in O[f] else np.nan for f in FAMS]
    ax.scatter(xs, y + (k - 2) * 0.13, color=c, marker=mk, s=60, label=lab, zorder=3)
ax.axvline(0.8, color='#888', lw=0.8, ls='--'); ax.axvline(0.05, color='#888', lw=0.8, ls=':')
ax.text(0.8, len(FAMS) - 0.35, '0.80', ha='center', fontsize=9, color='#555'); ax.text(0.05, len(FAMS) - 0.35, '0.05', ha='center', fontsize=9, color='#555')
ax.set_yticks(y); ax.set_yticklabels([''] * len(FAMS)); ax.set_xlim(-0.03, 1.05); ax.set_ylim(-0.6, len(FAMS) - 0.2)
ax.set_xlabel('share of windows scoring >= the family threshold', fontsize=FS['label']); ax.tick_params(labelsize=FS['tick'])
for yy, f in zip(y, FAMS):
    o = O[f]; st = o['status']; core = (o.get('train_R') or {}).get('profile') or 'no core'
    fig.text(0.02, 0.17 + 0.69 * (yy + 0.6) / (len(FAMS) + 0.4), f, fontsize=11, fontweight='bold', va='center')
    fig.text(0.02, 0.17 + 0.69 * (yy + 0.6) / (len(FAMS) + 0.4) - 0.022, SP[o['G']] + f'   core {len(core) if core != "no core" else 0} bp', fontsize=9, va='center')
    fig.text(0.02, 0.17 + 0.69 * (yy + 0.6) / (len(FAMS) + 0.4) - 0.043, st, fontsize=10, fontweight='bold', color=STC[st], va='center')
    if 'metrics' in o:
        ax.text(1.04, yy + 0.33, f'thr {o["metrics"]["threshold_bits"]:.1f} bits; held-out n={o["n_test"]}', fontsize=8.5, ha='right', va='center', color='#333')
ax.legend(loc='upper center', bbox_to_anchor=(0.35, -0.09), ncol=2, fontsize=9, frameon=False)
fig.text(0.02, 0.02, 'Status colours: ' + ', '.join(f'{k} = {v}' for k, v in (('green', 'PASS'), ('orange', 'PROVISIONAL'), ('red', 'FAIL'), ('grey', 'no model'))) +
         '.  NEG- shares on the evaluation half (threshold set on train + calibration half).', fontsize=9)
save(fig)

# ---------------- page 2: score violins
fig = plt.figure(figsize=(10, 9.5)); head(fig, 'Log-odds: full model vs motif-only null', 'bits = log2 P(window | flank pool -> E -> flank pool) - log2 P(window | flank pool only); dashed line = family threshold')
n = len(MOD); cols = 2; rows_ = (n + 1) // cols + ((n + 1) % cols > 0)
for k, f in enumerate(MOD):
    ax = fig.add_axes([0.13 + (k % 2) * 0.47, 0.66 - (k // 2) * 0.29, 0.36, 0.21]); o = O[f]
    data = []; labs = []; cs = []
    for key, lab, c in GRP:
        v = [x['bits'] for x in o['scores'] if x['set'] == key]
        if v: data.append(v); labs.append(lab.split(' (')[0]); cs.append(c)
    pos = np.arange(len(data))
    for p_, v, c in zip(pos, data, cs):
        if len(v) > 2 and np.ptp(v) > 0:
            vp = ax.violinplot([v], positions=[p_], orientation='horizontal', showextrema=False, widths=0.8)
            for b in vp['bodies']: b.set_facecolor(c); b.set_alpha(0.55); b.set_edgecolor(c)
        ax.scatter(v, p_ + np.random.default_rng(0).uniform(-0.12, 0.12, len(v)), s=4, color=c, zorder=3)
    ax.axvline(o['tau'], color='black', ls='--', lw=1); ax.text(o['tau'], len(data) - 0.4, f' {o["tau"]:.1f}', fontsize=9, va='bottom')
    ax.set_yticks(pos); ax.set_yticklabels(labs, fontsize=9); ax.tick_params(axis='x', labelsize=9)
    ax.set_title(flab(f) + f'  {o["status"]}', loc='left', fontsize=10.5, fontweight='bold', color=STC[o['status']], pad=14)
    ax.set_xlabel('log-odds (bits)', fontsize=10)
lx = fig.add_axes([0.56, 0.08, 0.40, 0.22]) if n % 2 else fig.add_axes([0.08, 0.02, 0.86, 0.04]); lx.axis('off')
lx.legend(handles=[Patch(color=c, label=l) for _, l, c in GRP] + [Line2D([], [], color='black', ls='--', label='threshold (train + calibration half)')], fontsize=9, frameon=False, loc='upper left')
save(fig)

# ---------------- page 3: motif-only null vs iid background comparator
fig = plt.figure(figsize=(10, 9.5)); head(fig, 'What the motif-only null adds', 'Same E profile scored against (A) the motif-only null of the lane and (B) an iid background null (classic profile log-odds);\neach with its own threshold from the same rule. Evaluation-half NEG- shares and held-out sensitivity.')
items = [('heldout_sens', 'heldout_sens_iid', 'held-out sensitivity'), ('fp_NEG-shuffle', 'fp_NEG-shuffle_iid', 'NEG-shuffle'), ('fp_NEG-motif', 'fp_NEG-motif_iid', 'NEG-motif'), ('fp_NEG-tract', 'fp_NEG-tract_iid', 'NEG-tract')]
for k, (a, b, lab) in enumerate(items):
    ax = fig.add_axes([0.08 + (k % 2) * 0.48, 0.52 - (k // 2) * 0.40, 0.40, 0.30]); x = np.arange(len(MOD))
    ax.bar(x - 0.2, [O[f]['metrics'][a] for f in MOD], 0.4, color='#1F4E79', label='motif-only null (lane score)')
    ax.bar(x + 0.2, [O[f]['metrics'][b] for f in MOD], 0.4, color='#BBBBBB', label='iid background null')
    ax.set_xticks(x); ax.set_xticklabels([f.replace('_AC_', ' ') for f in MOD], fontsize=9, rotation=20); ax.set_ylim(0, 1.05)
    ax.set_title(lab, loc='left', fontsize=12, fontweight='bold'); ax.tick_params(axis='y', labelsize=9); ax.set_ylabel('share >= threshold', fontsize=10)
    if k == 0: ax.legend(fontsize=9, frameon=False, loc='upper right')
fig.text(0.08, 0.08, 'Thresholds (bits) motif-only / iid: ' + '; '.join(f'{f.replace("_AC_", " ")} {O[f]["metrics"]["threshold_bits"]:.1f} / {O[f]["metrics"]["threshold_iid_bits"]:.1f}' for f in MOD), fontsize=9)
save(fig)

# ---------------- page 4: boundary uncertainty
fig = plt.figure(figsize=(10, 9.5)); head(fig, 'Boundary uncertainty of the core and the inclusive envelope', 'Posterior 95 % interval width (bp) of each boundary per copy (train + held-out); share of copies with alternative ends within 2 bits;\nPOS-synthetic: distance of the posterior-mode boundary from the inserted core (bp).')
keys = [('core_start_ci95_bp', 'core start', '#1F4E79'), ('core_end_ci95_bp', 'core end', '#4E79A7'), ('env_start_ci95_bp', 'envelope start', '#F28E2B'), ('env_end_ci95_bp', 'envelope end', '#EDC948')]
ax = fig.add_axes([0.10, 0.50, 0.86, 0.36])
for i, f in enumerate(MOD):
    cp = [b for b in O[f]['bounds'] if b['set'] != 'POS-synthetic']
    for j, (key, lab, c) in enumerate(keys):
        v = [b[key] for b in cp]; p_ = i * 5 + j
        if len(v) > 2 and np.ptp(v) > 0:
            vp = ax.violinplot([v], positions=[p_], showextrema=False, widths=0.9)
            for bb in vp['bodies']: bb.set_facecolor(c); bb.set_alpha(0.6)
        ax.scatter(np.full(len(v), p_) + np.random.default_rng(1).uniform(-0.15, 0.15, len(v)), v, s=4, color=c, zorder=3)
    ax.text(i * 5 + 1.5, ax.get_ylim()[1] if False else -2.2, f.replace('_AC_', ' '), ha='center', fontsize=10, fontweight='bold')
ax.set_xticks([]); ax.set_ylabel('95 % interval width (bp)', fontsize=11); ax.set_ylim(-3, None); ax.tick_params(labelsize=10)
ax.legend(handles=[Patch(color=c, label=l) for _, l, c in keys], fontsize=9, frameon=False, ncol=4, loc='upper left')
bx = fig.add_axes([0.10, 0.08, 0.38, 0.30]); x = np.arange(len(MOD))
bx.bar(x - 0.2, [O[f]['metrics']['share_alt_core_start'] for f in MOD], 0.4, color='#1F4E79', label='alternative core start')
bx.bar(x + 0.2, [O[f]['metrics']['share_alt_core_end'] for f in MOD], 0.4, color='#4E79A7', label='alternative core end')
bx.set_xticks(x); bx.set_xticklabels([f.replace('_AC_', ' ') for f in MOD], fontsize=9, rotation=20); bx.set_ylim(0, 1.05)
bx.set_title('copies with alternative ends (<= 2 bits)', loc='left', fontsize=11, fontweight='bold'); bx.legend(fontsize=9, frameon=False); bx.tick_params(labelsize=9)
cx = fig.add_axes([0.58, 0.08, 0.38, 0.30])
cx.bar(x, [O[f]['metrics']['pos_boundary_within_1bp'] for f in MOD], 0.6, color='#59A14F', label='POS- both ends within 1 bp')
cx.bar(x, [O[f]['metrics']['share_hmm_vs_pilot_core_1bp'] for f in MOD], 0.25, color='#333333', label='copies: HMM core = pilot core (+-1 bp)')
cx.set_xticks(x); cx.set_xticklabels([f.replace('_AC_', ' ') for f in MOD], fontsize=9, rotation=20); cx.set_ylim(0, 1.05)
cx.set_title('boundary agreement', loc='left', fontsize=11, fontweight='bold'); cx.legend(fontsize=9, frameon=False, loc='lower left'); cx.tick_params(labelsize=9)
save(fig)

# ---------------- page 5: core profiles
fig = plt.figure(figsize=(10, 9.5)); head(fig, 'Core profiles (training copies only) and optional terminal states', 'Bar = information of the state emission vs background (bits); letter = most likely base. Terminal states (orange) carry\nweight 0.25 of a core state (mixture with background), so they shape the envelope, not the family evidence.')
for k, f in enumerate(MOD):
    o = O[f]; pr = o['prof']; ax = fig.add_axes([0.08, 0.80 - k * 0.165, 0.88, 0.11])
    def info(e): return float((e * np.log2(e / H.BG_FREQ)).sum())
    seqs = [(b, info(e), '#E8902E') for b, e in zip(pr['termL_cons'], pr['termL'])] + [(pr['cons'][i], info(pr['mE'][i]), '#1F4E79') for i in range(pr['L'])] + \
           [(b, info(e), '#E8902E') for b, e in zip(pr['termR_cons'], pr['termR'])]
    xs = np.arange(len(seqs)); ax.bar(xs, [s[1] for s in seqs], color=[s[2] for s in seqs], width=0.85)
    for x_, (b, v, c) in zip(xs, seqs): ax.text(x_, v + 0.05, b if c != '#E8902E' else b.lower(), ha='center', fontsize=9, fontweight='bold')
    ax.set_xlim(-0.6, 45); ax.set_ylim(0, 2.3); ax.set_xticks([]); ax.tick_params(labelsize=9); ax.set_ylabel('bits', fontsize=9)
    ax.set_title(flab(f) + f'   n = {pr["n_rows"]} aligned training copies   {o["status"]}', loc='left', fontsize=10.5, fontweight='bold', color=STC[o['status']])
fig.legend(handles=[Patch(color='#1F4E79', label='core match state'), Patch(color='#E8902E', label='optional terminal state (lower-case letter)')], fontsize=10, frameon=False, loc='lower center', ncol=2)
save(fig)

# ---------------- page 6: module order + preview recognition
fig = plt.figure(figsize=(10, 9.5)); head(fig, 'Module order when HMM calls replace v4 calls (pilot arrays only)', 'Catalogue blocks of each family (emsa_modules.tsv); calls >= threshold, both strands, one call per base (higher score keeps bases).')
ax = fig.add_axes([0.08, 0.50, 0.88, 0.36]); x = np.arange(len(MOD)); ks = [('v4_copies', 'v4 copies', '#BBBBBB'), ('hmm_calls', 'HMM calls kept', '#1F4E79'),
     ('lost', 'v4 copies without HMM call', '#E15759'), ('gained', 'HMM calls without v4 copy', '#59A14F'), ('conflicts', 'calls on another v4 element (not added)', '#B07AA1')]
for j, (key, lab, c) in enumerate(ks):
    vals = [O[f]['mod_summary'][key] for f in MOD]; ax.bar(x + (j - 2) * 0.16, vals, 0.16, color=c, label=lab)
    for xx, v in zip(x + (j - 2) * 0.16, vals): ax.text(xx, v, str(v), ha='center', va='bottom', fontsize=8)
ax.set_xticks(x); ax.set_xticklabels([f.replace('_AC_', ' ') for f in MOD], fontsize=10); ax.set_ylabel('copies / calls', fontsize=11); ax.legend(fontsize=9, frameon=False); ax.tick_params(labelsize=10)
bx = fig.add_axes([0.08, 0.10, 0.88, 0.28]); ks2 = [('modules', 'modules in the blocks', '#BBBBBB'), ('modules_changed_exact', 'modules with changed tokens (counts)', '#F28E2B'),
     ('modules_changed_order', 'modules with changed element order', '#C62828'), ('confirmed_candidate_blocks_order_changed', 'CONFIRMED/CANDIDATE blocks with changed order', '#333333')]
for j, (key, lab, c) in enumerate(ks2):
    vals = [O[f]['mod_summary'][key] for f in MOD]; bx.bar(x + (j - 1.5) * 0.2, vals, 0.2, color=c, label=lab)
    for xx, v in zip(x + (j - 1.5) * 0.2, vals): bx.text(xx, v, str(v), ha='center', va='bottom', fontsize=8)
bx.set_xticks(x); bx.set_xticklabels([f.replace('_AC_', ' ') for f in MOD], fontsize=10); bx.set_ylabel('modules / blocks', fontsize=11); bx.legend(fontsize=9, frameon=False); bx.tick_params(labelsize=10)
save(fig)

# ---------------- page 7: architecture-level evidence (within one array only)
import csv
AR = list(csv.DictReader(open(f'{RES}/ehmm_architecture_arrays.tsv'), delimiter='\t')); AF = {r['family']: r for r in csv.DictReader(open(f'{RES}/EHMM_ARCHITECTURE_SUPPORT_2026-11-22.tsv'), delimiter='\t')}
fig = plt.figure(figsize=(10, 9.5)); head(fig, 'Architecture-level evidence, within one array only', 'Separate from the sequence-level status (does not change PASS / PROVISIONAL / FAIL); never used to link distant loci or to infer ancestry.\nPeriodic run = >= 3 (motif)n-E slots, spacing CV <= 0.30; robust = run + module order kept in >= 95 % of phase / boundary / alternative-end draws.')
ax = fig.add_axes([0.14, 0.57, 0.82, 0.29]); LC = {'ROBUST periodic run': '#1F4E79', 'phase/boundary artefact': '#E15759'}
for i, f in enumerate(FAMS):
    rs = [r for r in AR if r['family'] == f and r['architecture_label'] != 'no periodic run']
    for r in rs:
        ax.scatter(float(r['spacing_cv']), i + np.random.default_rng(int(r['block'])).uniform(-0.25, 0.25), s=12 + 3 * int(r['periodic_run_slots']), color=LC[r['architecture_label']], alpha=0.8, zorder=3)
    ax.text(0.335, i + 0.25, f'{AF[f]["arrays_with_periodic_run_ge3"]} periodic / {AF[f]["blocks"]} arrays; robust {AF[f]["arrays_robust"]}', fontsize=9, va='center')
ax.set_yticks(range(len(FAMS))); ax.set_yticklabels(FAMS, fontsize=10); ax.set_xlim(0, 0.45); ax.set_xlabel('spacing CV of the periodic run (tract length between consecutive E copies)', fontsize=10)
ax.legend(handles=[Line2D([], [], marker='o', ls='', color=c, label=l) for l, c in LC.items()] + [Line2D([], [], marker='o', ls='', color='#999', markersize=9, label='dot size = slots in the run')], fontsize=9, frameon=False, loc='upper center', bbox_to_anchor=(0.5, -0.17), ncol=3)
bx = fig.add_axes([0.10, 0.08, 0.40, 0.30]); x = np.arange(len(FAMS))
bx.set_ylim(0, 75); bx.bar(x - 0.2, [float(AF[f]['slot_variant_pairs_obs']) for f in FAMS], 0.4, color='#1F4E79', label='observed')
bx.bar(x + 0.2, [float(AF[f]['slot_variant_pairs_NEG_permuted_mean']) for f in FAMS], 0.4, color='#BBBBBB', label='NEG-permuted slot labels (mean)')
for xx, f in zip(x, FAMS): bx.text(xx, max(float(AF[f]['slot_variant_pairs_obs']), float(AF[f]['slot_variant_pairs_NEG_permuted_mean'])) + 1, f'P {AF[f]["slot_variant_P"] or "-"}', ha='center', fontsize=8)
bx.set_xticks(x); bx.set_xticklabels([f.replace('_AC_', ' ') for f in FAMS], fontsize=9, rotation=25); bx.tick_params(labelsize=9)
bx.set_title('same variant at corresponding slots', loc='left', fontsize=11, fontweight='bold'); bx.legend(fontsize=9, frameon=False); bx.set_ylabel('pairs of copies', fontsize=10)
cx = fig.add_axes([0.60, 0.08, 0.36, 0.30]); rb = [r for r in AR if r['robustness_share']]
for i, f in enumerate(FAMS):
    v = [float(r['robustness_share']) for r in rb if r['family'] == f]
    cx.scatter(v, np.full(len(v), i) + np.random.default_rng(i).uniform(-0.2, 0.2, len(v)), s=18, color=['#1F4E79' if t >= 0.95 else '#E15759' for t in v], zorder=3)
cx.axvline(0.95, color='black', ls='--', lw=0.8); cx.text(0.95, len(FAMS) - 0.4, ' 0.95', fontsize=9)
cx.set_yticks(range(len(FAMS))); cx.set_yticklabels([f.replace('_AC_', ' ') for f in FAMS], fontsize=9); cx.set_xlim(-0.02, 1.05); cx.tick_params(labelsize=9)
cx.set_title('robustness per periodic array', loc='left', fontsize=11, fontweight='bold'); cx.set_xlabel('share of perturbation draws kept', fontsize=10)
save(fig)
pdf.close(); print('pages', page[0])
