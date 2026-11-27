"""c4_validate.py (2026-11-21, compounds_v4 step 2; copy of compound_v3_validate.py (2026-11-20) pointed at compound_scan_v4.py, figure dropped,
v3-vs-v4 comparison table added at the end). Original docstring: regression check of compound_scan_v3.py on the Mac_SAT01513 span (run 'compound_scan_v3.py test'
first). Compares the v3 test output with the ground truth of the single-array prototypes (extras/ACn_split_check) and with compounds_v2,
and repeats the controls with more replicates than the scanner makes on one array:
 (a) E1 module array 369.2-373.5 kb = one block, 5-6 modules, recurring ~47-bp junction recorded; 80 bp across each junction identical;
     no ordinary genome bridged (bp added to blocks = junction bp only); E1 variant-position test on the junction modules.
 (b) module compound 423.9-426.7 kb: joint order test with the rare members, P < 0.05; joint variant-position test; genome-wide (v2)
     status of the candidate copies looked up by coordinate in compounds_v2.
 (c) controls: fix 1 NEG- shuffled breaks / random genome windows (NREP_J replicates), POS-/NEG- synthetic arrays (NREP_S replicates);
     fix 2 NEG- whole pipeline on base-shuffled interruptions kept in their blocks (NREP_N replicates), POS- synthetic module tokens.
Outputs extras/compounds_v4/VALIDATION.tsv and v3_vs_v4_Mac_SAT01513.tsv. usage: c4_validate.py (no arguments; run compound_scan_v4.py test first)"""
import sys, csv, collections, time
t0 = time.time()
SRC = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18/code/compound_scan_v4.py'
sys.argv = [sys.argv[0], 'test']; exec(open(SRC).read().split('fa_cache = {}')[0])          # functions and parameters of the scanner
VO = f'{V9}/extras/compounds_v4'; T = f'{VO}/test_{TEST_ARRAY}'; V2 = f'{V9}/extras/compounds_v2'; CH = 'C_mac_LG22'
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


# ---- v3 vs v4 on Mac_SAT01513 (2026-11-21) ----
T3 = f'{V9}/extras/compounds_v3/test_{TEST_ARRAY}'
val3 = {r['check']: r for r in rd(f'{V9}/extras/compounds_v3/VALIDATION.tsv')}
CMPR = []
def cm(section, item, a, b, note=''): CMPR.append((section, item, a, b, 'same' if str(a) == str(b) else 'differs', note))
for v in V: cm('validation check', v[0] + ' ' + v[1], val3.get(v[0], {}).get('result', '') + ' | ' + val3.get(v[0], {}).get('observed', ''), v[4] + ' | ' + v[3])
cop3v = [r for r in rd(f'{T3}/Mac_element_copies.tsv') if r['motif'] == 'AC']; e3v = {r['element']: r for r in rd(f'{T3}/Mac_elements.tsv')}
idm = {r['v3_element']: r for r in rd(f'{T}/Mac_idmap_v3_to_v4.tsv')} if os.path.exists(f'{T}/Mac_idmap_v3_to_v4.tsv') else {}
for lab_, (lo, hi) in (('GT15 E1 array', (368996, 373543)), ('GT72 module compound', (423921, 426674))):
    c3 = collections.Counter(r['element'] for r in cop3v if r['chrom'] == CH and lo <= int(r['start0']) < hi)
    c4 = collections.Counter(r['element'] for r in cop3 if r['chrom'] == CH and lo <= int(r['start0']) < hi)
    for e, n in c4.most_common():
        frm = sorted(k for k in c3 if idm.get(k, {}).get('v4_element') == e)
        cm(f'{lab_}: element family', e.split('_')[-1] + ' ' + ele3.get(e, {}).get('reference_sequence', ''),
           ', '.join(f"{k.split('_')[-1]} x{c3[k]} ({e3v[k]['reference_sequence']}, div {e3v[k]['median_divergence_pct_element_columns']} %)" for k in frm) or 'none',
           f"{e.split('_')[-1]} x{n} ({ele3.get(e, {}).get('reference_sequence', '')}, div {ele3.get(e, {}).get('median_divergence_pct_element_columns', '')} %)", '; '.join(idm[k]['reason'] for k in frm))
    j3 = sorted(int(r['start0']) for r in rd(f'{T3}/Mac_module_boundaries.tsv') if r['chrom'] == CH and lo <= int(r['start0']) < hi)
    j4 = sorted(int(r['start0']) for r in jun3 if r['chrom'] == CH and lo <= int(r['start0']) < hi)
    cm(f'{lab_}: module boundaries', 'junction starts', ' / '.join(map(str, j3)) or 'none', ' / '.join(map(str, j4)) or 'none')
    t3 = [r for r in rd(f'{T3}/Mac_tests.tsv') if r['motif'] == 'AC' and int(r['start0']) <= lo + 100 and int(r['end']) >= hi - 100]
    t4 = [r for r in tst3 if int(r['start0']) <= lo + 100 and int(r['end']) >= hi - 100]
    for col in ('modules', 'element_copies', 'tokens', 'anchor', 'module_copies', 'P_order', 'variant_element', 'P_variant_order', 'joint_tokens', 'joint_candidates', 'joint_candidates_element:copies_in_block:genome_wide_status',
                'joint_anchor', 'joint_module_copies', 'joint_collinearity', 'P_joint_order', 'joint_variant_element', 'joint_same_slot_shared_variant_pairs', 'P_joint_variant_order'):
        cm(f'{lab_}: tests', col, t3[0][col] if t3 else '', t4[0][col] if t4 else '', 'element names differ between v3 and v4 (see idmap); P values are Monte-Carlo' if col.startswith(('P_', 'joint_c', 'anchor', 'joint_anchor', 'variant', 'joint_variant')) else '')
io.write_table(f'{VO}/v3_vs_v4_Mac_SAT01513.tsv', CMPR, TAB.join(['section', 'item', 'v3', 'v4', 'same_or_differs', 'note']))
print('v3_vs_v4 rows', len(CMPR), f'{time.time() - t0:.0f}s')
