"""compound_v3_validate.py (2026-11-20): regression check of compound_scan_v3.py on the Mac_SAT01513 span (run 'compound_scan_v3.py test'
first). Compares the v3 test output with the ground truth of the single-array prototypes (extras/ACn_split_check) and with compounds_v2,
and repeats the controls with more replicates than the scanner makes on one array:
 (a) E1 module array 369.2-373.5 kb = one block, 5-6 modules, recurring ~47-bp junction recorded; 80 bp across each junction identical;
     no ordinary genome bridged (bp added to blocks = junction bp only); E1 variant-position test on the junction modules.
 (b) module compound 423.9-426.7 kb: joint order test with the rare members, P < 0.05; joint variant-position test; genome-wide (v2)
     status of the candidate copies looked up by coordinate in compounds_v2.
 (c) controls: fix 1 NEG- shuffled breaks / random genome windows (NREP_J replicates), POS-/NEG- synthetic arrays (NREP_S replicates);
     fix 2 NEG- whole pipeline on base-shuffled interruptions kept in their blocks (NREP_N replicates), POS- synthetic module tokens.
Outputs extras/compounds_v3/VALIDATION.tsv, REPORT.txt, VALIDATION.png. usage: compound_v3_validate.py (no arguments)"""
import sys, csv, collections, time
t0 = time.time()
SRC = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18/code/compound_scan_v3.py'
sys.argv = [sys.argv[0], 'test']; exec(open(SRC).read().split('fa_cache = {}')[0])          # functions and parameters of the scanner
from satutils import plot
VO = f'{V9}/extras/compounds_v3'; T = f'{VO}/test_{TEST_ARRAY}'; V2 = f'{V9}/extras/compounds_v2'; CH = 'C_mac_LG22'
NREP_J, NREP_S, NREP_N, NREP_P = 50, 20, 50, 20
rng.seed(7)
fa = io.Fasta('F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Mac/fClaHyb_Mac_genome/fClaHyb_Mac_LG.fa')
rd = lambda p: list(csv.DictReader(open(p), delimiter=TAB))
cmp3, jun3, tst3, int3, ctl3, reg3, cop3 = (rd(f'{T}/Mac_{n}.tsv') for n in ('compounds', 'module_boundaries', 'tests', 'interruptions', 'controls', 'regions', 'element_copies'))
ele3 = {r['element']: r for r in rd(f'{T}/Mac_elements.tsv')}
cmp2 = [r for r in rd(f'{V2}/Mac_compounds.tsv') if r['chrom'] == CH and r['motif'] == 'AC']
tst2 = [r for r in rd(f'{V2}/Mac_tests.tsv') if r['chrom'] == CH]
ac = lambda rows: [r for r in rows if r['motif'] == 'AC']
cmp3, jun3, tst3, int3 = ac(cmp3), ac(jun3), ac(tst3), ac(int3); ctl = [r for r in ctl3 if r['motif'] == 'AC'][0]
V = []
def check(cid, what, expected, observed, ok): V.append((cid, what, expected, observed, 'pass' if ok else 'FAIL'))

# ---- (a) E1 module array ----
A0, A1 = 369207, 373543
blkA = [r for r in cmp3 if int(r['start0']) <= A0 and int(r['end']) >= A1]
v2A = [r for r in cmp2 if int(r['start0']) < A1 and int(r['end']) > 368990 and r['class'] == 'compound']
check('a1', 'E1 array 369.2-373.5 kb is ONE block', f"one block (compounds_v2: {len(v2A)} compounds, blocks " + ','.join(r['block'] for r in v2A) + ')',
      f'{len(blkA)} block: {blkA[0]["start0"]}-{blkA[0]["end"]}, type {blkA[0]["compound_type"]}' if blkA else 'none', len(blkA) == 1)
bA = blkA[0]['block'] if blkA else None; jA = sorted([r for r in jun3 if r['block'] == bA], key=lambda r: int(r['start0']))
edges = [int(blkA[0]['start0'])] + [x for r in jA for x in (int(r['start0']), int(r['end']))] + [int(blkA[0]['end'])] if blkA else []
mlen = [edges[k + 1] - edges[k] for k in range(0, len(edges), 2)]
check('a2', 'modules in the E1 block', '5-6 modules; lengths 791, 477, 766, 972, 1142 bp (+ a 164-bp first piece)', f'{blkA[0]["modules"]} modules; lengths {", ".join(map(str, mlen))} bp' if blkA else '',
      bool(blkA) and 5 <= int(blkA[0]['modules']) <= 6 and all(x in mlen for x in (791, 477, 766, 972, 1142)))
check('a3', 'recurring junction recorded as module boundaries', 'boundaries at 369,160 / 369,998 / 370,522 / 371,335 / 372,354; one group; ~47 bp',
      f"{len(jA)} boundaries at " + ' / '.join(f"{int(r['start0']):,}" for r in jA) + f"; groups {sorted({r['junction_group'] for r in jA})}; lengths {sorted({r['length_bp'] for r in jA})} bp; distinct sequences {len({r['sequence'] for r in jA})}",
      [int(r['start0']) for r in jA] == [369160, 369998, 370522, 371335, 372354] and len({r['junction_group'] for r in jA}) == 1)
w80 = [fa.get(CH, int(r['start0']) - 20, int(r['start0']) + 60) for r in jA]
id80 = min(100 * (1 - edlib.align(a, b, mode='NW')['editDistance'] / 80) for k, a in enumerate(w80) for b in w80[k + 1:]) if len(w80) > 1 else 0
check('a4', '80 bp across each junction (20 before + 60 after) identical', '100 % (prototype)', f'lowest pairwise identity {id80:.1f} %', id80 >= 99.9)
# bridged bp: v3 block bp minus v2 block bp inside the array span (only junction bp may be added)
span = (365454 - 2000, 521973 + 2000); inside = lambda r: int(r['start0']) >= span[0] and int(r['end']) <= span[1]
bp2 = sum(int(r['length_bp']) for r in cmp2 if inside(r)); bp3 = sum(int(r['length_bp']) for r in cmp3 if inside(r)); jbp = sum(int(r['length_bp']) for r in jun3)
n2 = sum(1 for r in cmp2 if inside(r)); n3 = sum(1 for r in cmp3 if inside(r))
check('a5', 'no ordinary genome bridged in the 160-kb array', f'bp added to blocks = recurring junction bp only ({jbp} bp)', f'v2 {n2} blocks {bp2:,} bp; v3 {n3} blocks {bp3:,} bp; added {bp3 - bp2} bp', bp3 - bp2 == jbp and n2 - n3 == len(jun3))
tA = [r for r in tst3 if r['block'] == bA]
check('a6', 'E1 variant-position test on the junction modules', 'P < 0.05 (e1_flank_test.py: 12-copy duplicated block, P 0.001)',
      f"{tA[0]['same_slot_shared_variant_pairs']} same-slot shared-variant pairs vs {tA[0]['shuffled_median_pairs']} shuffled; P {tA[0]['P_variant_order']} (q {tA[0]['q_variant_order_BH']}); modules = {tA[0]['variant_module_source']}" if tA else 'no test',
      bool(tA) and tA[0]['P_variant_order'] != '' and float(tA[0]['P_variant_order']) < 0.05)

# ---- (b) module compound ----
B0, B1 = 423921, 426674
tB = [r for r in tst3 if int(r['start0']) <= B0 + 100 and int(r['end']) >= B1 - 100]; tB = tB[0] if tB else None
t2B = [r for r in tst2 if int(r['start0']) == B0]
check('b1', 'module compound 423.9-426.7 kb: joint order test', f'P well below 0.05 (prototype P 0.010; compounds_v2 order test P {t2B[0]["P_order"] if t2B else "?"})',
      f"P {tB['P_joint_order']} ({tB['joint_shuffles']} shuffles, q {tB['q_joint_order_BH']}); anchor {tB['joint_anchor']} ({tB['joint_anchor_status']}), {tB['joint_module_copies']} module copies, collinearity {tB['joint_collinearity']} vs shuffled {tB['joint_shuffled_median']}" if tB else 'no test',
      bool(tB) and tB['P_joint_order'] != '' and float(tB['P_joint_order']) < 0.05)
# genome-wide (compounds_v2) status of each candidate's copies, by coordinate
c2 = {(r['chrom'], r['start0']): r['element'] for r in rd(f'{V2}/Mac_element_copies.tsv') if r['chrom'] == CH and B0 <= int(r['start0']) < B1}
st2 = {r['element']: r['status'] for r in rd(f'{V2}/Mac_elements.tsv') if r['element'] in set(c2.values())}
gw = collections.defaultdict(collections.Counter)
for r in cop3:
    if r['chrom'] == CH and B0 <= int(r['start0']) < B1:
        e2 = c2.get((CH, r['start0'])); gw[r['element'].split('_')[-1]][f"{e2.split('_')[-1]} {st2[e2]}" if e2 else 'no genome-wide element (< 3 copies)'] += 1
cands = [c.split(':') for c in tB['joint_candidates_element:copies_in_block:genome_wide_status'].split(';')] if tB else []
gw_txt = '; '.join(f"{e} ({n} copies, region: {s}; genome-wide v2: " + ', '.join(f'{k} x{v}' for k, v in gw[e].most_common()) + ')' for e, n, s in cands)
nrare_gw = sum(1 for e, n, s in cands if not any('element' == k.split(' ', 1)[-1] for k in gw[e]))
check('b2', 'rare members included in the joint test', '>= 1 candidate that fails the chance threshold (prototype E11, E15, E16, ~6 copies each)',
      f"{tB['joint_candidates']} candidates, {tB['joint_candidates_not_above_chance']} not above chance in this region; {nrare_gw} without a genome-wide element in compounds_v2. {gw_txt}" if tB else '',
      bool(tB) and (int(tB['joint_candidates_not_above_chance']) >= 1 or nrare_gw >= 1))
check('b3', 'module compound: joint variant-position test', 'P < 0.01 (element_variants.py P 0.001)',
      f"{tB['joint_variant_element']}: {tB['joint_same_slot_shared_variant_pairs']} pairs vs {tB['joint_shuffled_median_pairs']} shuffled; P {tB['P_joint_variant_order']} (q {tB['q_joint_variant_order_BH']})" if tB else '',
      bool(tB) and tB['P_joint_variant_order'] != '' and float(tB['P_joint_variant_order']) < 0.01)

# ---- (c) controls with replicates ----
regs = [(r['chrom'], int(r['start0']), int(r['end'])) for r in reg3 if r['motif'] == 'AC']; p = 2; rots = {'AC', 'CA'}; rrots = {'GT', 'TG'}; MT = 12
chroms = [(c, v[0]) for c, v in fa.idx.items() if v[0] > 50000]; ctot = sum(l for _, l in chroms)
def rand_window(n):
    x = rng.randrange(ctot)
    for c, l in chroms:
        if x < l: a = min(x, max(0, l - n)); return fa.get(c, a, a + n)
        x -= l
real_c = real_r = 0; ns = nc = nrw = nrwc = 0; dist_rand = []
for ch, X0, X1 in regs:
    s = fa.get(ch, X0, X1); tr, cand, jx, bl = run_breaks(s, p, rots, rrots, MT); real_c += len(cand); real_r += len(jx)
    if len(cand) < 2: continue
    for _ in range(NREP_J):
        nc += len(cand); ns += len(recur([(k, a, ''.join(rng.sample(s[a:b], b - a))) for k, a, b in cand]))
        w = rand_window(len(s))
        if len(w) == len(s):
            it = [(k, a, w[a:b]) for k, a, b in cand if 'N' not in w[a:b] and periodicity(w[a:b]) < SIMPLE]; nrwc += len(it); nrw += len(recur(it))
check('c1', 'fix 1 NEG- candidate breaks with bases shuffled in place', '~0 recurring', f'{ns} of {nc} breaks recur ({NREP_J} replicates; real {real_r} of {real_c})', ns <= 0.01 * nc)
check('c2', 'fix 1 NEG- random genome windows, breaks at the real offsets', '~0 recurring', f'{nrw} of {nrwc} breaks recur ({NREP_J} replicates)', nrw <= 0.01 * nrwc)
pos_ok = neg_ok = 0
for _ in range(NREP_S):
    J = rand_seq(50); tr_, c_, jx_, bl_ = run_breaks(synthetic_array('AC', [mutate(J, 0.02) for _ in range(5)]), p, rots, rrots, MT)
    big = [b for b in bl_ if b[0][-1][1] - b[0][0][0] >= 250]; pos_ok += (len(big), sum(len(b[1]) for b in bl_)) == (1, 5)
    tr_, c_, jx_, bl_ = run_breaks(synthetic_array('AC', [rand_seq(50) for _ in range(5)]), p, rots, rrots, MT)
    big = [b for b in bl_ if b[0][-1][1] - b[0][0][0] >= 250]; neg_ok += (len(big), sum(len(b[1]) for b in bl_)) == (6, 0)
check('c3', 'fix 1 POS- synthetic: 6 (AC)n modules + planted recurring 50-bp junction (2 % substitutions)', 'joined: one block, 5 boundaries', f'{pos_ok} of {NREP_S} replicates joined (scanner run: {ctl["POS_synthetic_junction_array"]})', pos_ok == NREP_S)
check('c4', 'fix 1 NEG- synthetic: the same with 5 unrelated 50-bp junctions', 'not joined: 6 blocks, 0 boundaries', f'{neg_ok} of {NREP_S} replicates stayed 6 blocks (scanner run: {ctl["NEG_synthetic_unrelated_junctions"]})', neg_ok == NREP_S)
# fix 2 NEG-: the whole candidate rule + joint test on base-shuffled interruptions kept in their blocks
ints = [dict(bid=r['block'], start0=int(r['start0']), seq=r['sequence_motif_reading']) for r in int3]
negP = []; nblk = 0
for _ in range(NREP_N):
    sh = shuffled([r['seq'] for r in ints]); lab = {i: f'S{k}' for k, f in enumerate(cluster(sh, 2)) for i in f[1]}; per = collections.defaultdict(list)
    for i, r in enumerate(ints):
        if i in lab: per[r['bid']].append(i)
    for v in per.values():
        j = joint_test(sorted(v, key=lambda i: ints[i]['start0']), lab)
        if j: negP.append(j['P'])
    nblk += len(per)
npass = sum(1 for x in negP if x < 0.05)
check('c5', 'fix 2 NEG- joint test on base-shuffled interruptions (same clustering, candidate rule, anchor search)', 'pass rate <= ~5 % of tests; few tests',
      f'{len(negP)} joint tests in {NREP_N} replicates ({nblk} blocks with candidates); {npass} with P < 0.05 ({100 * npass / max(1, len(negP)):.1f} %); real data: {sum(1 for r in tst3 if r["P_joint_order"] != "")} tests',
      npass <= max(1, 0.05 * len(negP)))
posP = []
for _ in range(NREP_P):
    x = pos_synthetic_tokens(); sc = collinearity(x)[0]; posP.append(seq_P(sc, lambda: collinearity(rng.sample(x, len(x)))[0])[0])
check('c6', 'fix 2 POS- synthetic module (8 elements x 4 copies, 25 % lost, 30 % copy-number change)', 'P < 0.05 in most replicates',
      f'{sum(1 for x in posP if x < 0.05)} of {NREP_P} replicates P < 0.05 (median P {np.median(posP):.4f})', sum(1 for x in posP if x < 0.05) >= 0.8 * NREP_P)
io.write_table(f'{VO}/VALIDATION.tsv', V, TAB.join(['check', 'what', 'expected', 'observed', 'result']))
for v in V: print(v[0], v[4], '|', v[3])

# ---- figure ----
plt = plot.setup(); fig = plt.figure(figsize=plot.A4_LANDSCAPE); gs = fig.add_gridspec(3, 3, height_ratios=[1, 1.25, 1.1], hspace=0.8, wspace=0.55, left=0.15, right=0.98, top=0.9, bottom=0.08)
C = dict(v2='#BAB0AC', v3='#4E79A7', junction='#E15759', E1='#F28E2B', other='#59A14F', real='#4E79A7', neg='#BAB0AC', pos='#59A14F', obs='#E15759')
ax = fig.add_subplot(gs[0, :])
for r in cmp2:
    if int(r['end']) > 368900 and int(r['start0']) < 373700: ax.add_patch(plt.Rectangle((int(r['start0']) / 1e3, 1.6), (int(r['end']) - int(r['start0'])) / 1e3, 0.6, color=C['v2'], lw=0))
for r in cmp3:
    if int(r['end']) > 368900 and int(r['start0']) < 373700: ax.add_patch(plt.Rectangle((int(r['start0']) / 1e3, 0.6), (int(r['end']) - int(r['start0'])) / 1e3, 0.6, color=C['v3'], lw=0))
for r in jA: ax.add_patch(plt.Rectangle((int(r['start0']) / 1e3, 0.45), max(0.03, int(r['length_bp']) / 1e3), 0.9, color=C['junction'], lw=0))
e1 = [int(r['start0']) for r in cop3 if r['block'] == bA]
ax.vlines([x / 1e3 for x in e1], 0.05, 0.4, color=C['E1'], lw=0.6)
ax.set_xlim(368.9, 373.7); ax.set_ylim(0, 2.4); ax.set_yticks([0.22, 0.9, 1.9]); ax.set_yticklabels(['element copies (v3)', 'compound_scan_v3 blocks', 'compound_scan v2 blocks'])
ax.set_xlabel(f'POSITION ON {CH} (kb)')
from matplotlib.patches import Patch
ax.legend(handles=[Patch(color=C['v2'], label=f'v2: {len(v2A)} compounds (cut at every break > 40 bp)'), Patch(color=C['v3'], label='v3: one block'), Patch(color=C['junction'], label='recurring 47-bp junction = module boundary'),
                   Patch(color=C['E1'], label='element copies (E1 and E8)')], fontsize=6, ncol=4, frameon=False, loc='upper center', bbox_to_anchor=(0.5, -0.32))
ax.set_title('A  Fix 1: the E1 module array is one block with 6 modules', loc='left', fontsize=8.5, fontweight='bold', pad=4)
# B tokens of the module compound, rows = module copies cut before the joint anchor
bx = fig.add_subplot(gs[1, :2])
if tB:
    copsB = sorted([r for r in cop3 if r['chrom'] == CH and B0 <= int(r['start0']) < B1], key=lambda r: int(r['start0']))
    cset = {c[0] for c in cands}; copsB = [r for r in copsB if r['element'].split('_')[-1] in cset]
    tok = []
    for r in copsB:
        e = r['element'].split('_')[-1]
        if tok and tok[-1][0] == e: tok[-1][1] += 1
        else: tok.append([e, 1, int(r['start0'])])
    anc = tB['joint_anchor']; rows_ = [[]]
    for t in tok:
        if t[0] == anc and rows_[-1]: rows_.append([])
        rows_[-1].append(t)
    els = [c[0] for c in cands]; EC = {e: plot.PALETTE[k % len(plot.PALETTE)] for k, e in enumerate(els)}; stat = {c[0]: c[2] for c in cands}
    for y, row in enumerate(rows_):
        for k, t in enumerate(row):
            bx.add_patch(plt.Rectangle((k + 0.05, y + 0.1), 0.9, 0.8, facecolor=EC[t[0]], lw=0.6 if stat[t[0]] != 'element' else 0, hatch='///' if stat[t[0]] != 'element' else None, edgecolor='black' if stat[t[0]] != 'element' else EC[t[0]]))
            bx.text(k + 0.5, y + 0.5, t[0] + (f'\nx{t[1]}' if t[1] > 1 else ''), ha='center', va='center', fontsize=6, color='black')
    bx.set_xlim(0, max(len(r) for r in rows_)); bx.set_ylim(len(rows_), 0); bx.set_xticks([])
    bx.set_yticks([y + 0.5 for y in range(len(rows_))]); bx.set_yticklabels([('leading fragment ' if y == 0 and row[0][0] != anc else 'module copy ') + f'from {row[0][2] / 1e3:.2f} kb' for y, row in enumerate(rows_)], fontsize=6.5)
    bx.set_xlabel('TOKEN ORDER INSIDE THE MODULE COPY (consecutive copies of one element collapsed, xN)')
    bx.legend(handles=[Patch(facecolor=EC[e], edgecolor='black' if s != 'element' else EC[e], hatch='///' if s != 'element' else None, label=f'{e} ({n} copies; {s})') for e, n, s in cands] + [Patch(facecolor='white', edgecolor='black', hatch='///', label='hatched = fails the chance threshold alone')],
              fontsize=5.8, frameon=False, loc='upper left', bbox_to_anchor=(1.0, 1.0))
    bx.set_title(f"B  Fix 2: module compound {B0 / 1e3:.1f}-{B1 / 1e3:.1f} kb, all candidates, cut before {anc}; joint order P {tB['P_joint_order']}, variant-position P {tB['P_joint_variant_order']}", loc='left', fontsize=8.5, fontweight='bold')
# C fix 1 controls
cx = fig.add_subplot(gs[2, 0])
lab_ = ['real long breaks', 'NEG- bases shuffled', 'NEG- random genome windows', 'POS- synthetic junction', 'NEG- synthetic unrelated']
val = [100 * real_r / max(1, real_c), 100 * ns / max(1, nc), 100 * nrw / max(1, nrwc), 100 * pos_ok / NREP_S, 100 * (NREP_S - neg_ok) / NREP_S]
cx.barh(range(5), val, color=[C['real'], C['neg'], C['neg'], C['pos'], C['neg']])
for k, v in enumerate(val): cx.text(v + 1, k, f'{v:.1f} %', va='center', fontsize=6)
cx.set_yticks(range(5)); cx.set_yticklabels(lab_, fontsize=6.5); cx.invert_yaxis(); cx.set_xlim(0, 115)
cx.set_xlabel('BREAKS RECURRING (%) / SYNTHETIC ARRAYS JOINED (%)', fontsize=6.5)
cx.legend(handles=[Patch(color=C['real'], label='real data'), Patch(color=C['neg'], label='NEG- control'), Patch(color=C['pos'], label='POS- control')], fontsize=5.8, frameon=False, loc='upper right')
cx.set_title('C  Fix 1 controls', loc='left', fontsize=8.5, fontweight='bold')
# D fix 2: NEG- P distribution and POS-
dx = fig.add_subplot(gs[2, 1])
bins = np.linspace(0, 1, 21)
dx.hist(negP, bins=bins, color=C['neg'], label=f'NEG- base-shuffled interruptions ({len(negP)} tests, {NREP_N} replicates)')
dx.hist(posP, bins=bins, color=C['pos'], alpha=0.8, label=f'POS- synthetic module ({NREP_P} replicates)')
if tB: dx.axvline(float(tB['P_joint_order']), color=C['obs'], lw=1.2, label=f"module compound {B0 / 1e3:.1f} kb (P {tB['P_joint_order']})")
dx.axvline(0.05, color='black', ls=':', lw=0.8, label='P = 0.05')
dx.set_xlabel('P OF THE JOINT ORDER TEST'); dx.set_ylabel('TESTS'); dx.legend(fontsize=5.6, frameon=False)
dx.set_title('D  Fix 2 controls', loc='left', fontsize=8.5, fontweight='bold')
ex = fig.add_subplot(gs[2, 2]); ex.axis('off')
ex.text(0, 1, '\n'.join(f'{v[0]}  {v[4]}  {v[1][:58]}' for v in V), fontsize=5.8, va='top', family='Arial')
ex.set_title('E  Regression checks (VALIDATION.tsv)', loc='left', fontsize=8.5, fontweight='bold')
fig.suptitle(f'compound_scan_v3 on {TEST_ARRAY} ((AC)n, Mac {CH}): module boundaries and joint test of rare elements', fontsize=10.5, fontweight='bold', x=0.02, ha='left')
plot.provenance(fig, f'compound_scan_v3.py test + compound_v3_validate.py, 2026-11-20; compounds_v2 = baseline; MAXJ {MAXJ} bp, JID {JID} %, WIN {WIN} bp, SIMPLE {SIMPLE}; sequential P (h {HSTOP}, max {NMAXJ}).')
fig.savefig(f'{VO}/VALIDATION.png', dpi=plot.DPI); print('figure', f'{VO}/VALIDATION.png', f'{time.time() - t0:.0f}s')
