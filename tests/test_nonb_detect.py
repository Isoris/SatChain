#!/usr/bin/env python3
"""tests/test_nonb_detect.py (SatChain v5.0, lane F6, 2026-11-30): the FAST-tier detectors of the non-B lane (code/nonb_detect.py),
on FIXTURES ONLY (sequences built by construction; nothing here is a result on project data, and nothing is a comparison with a
reference tool: that is tests/compare_nonb_reference.py, waiting for the author's go).

  D1  hand-made example per track: the candidate is at the planted coordinates with the planted arm / spacer / unit (coordinate offsets)
  D2  reverse-complement property: every candidate of a sequence is found at the mirrored coordinates, opposite strand, same score, on
      the reverse complement (random, planted, low-complexity and gap-holding sequences)
  D3  offset: the same motif behind 0 / 7 / 50 extra bases is found shifted by exactly that many bases
  D4  control cells per track (nonb_controls.py): every POS- cell alone >= 0.80; NEG-gap_interrupted and NEG-truncated_at_end <= 0.05 for
      every track; the per-track validation is PRINTED per cell (a permissive rule fails its random / shuffle categories: reported, not hidden)
  D5  telomeric repeat: (TTAGGG)n and (CCCTAA)n candidates carry the overlap; a G4 motif that is not telomeric does not
  D6  unknown bases: no candidate contains an N; an all-N sequence and a sequence shorter than the G4Hunter window are NOT_TESTED, not zero
  D7  scale limits: a sequence above max_seq_bp_pairwise is NOT_TESTED for the pairwise tracks and TESTED for the linear ones; seed saturation = NOT_TESTED
  D8  tracks side by side: every candidate names one registered IMPLEMENTED track; the registry lists the NOT_IMPLEMENTED tools; no track is a sum of others
  D9  parameter set: the id changes with a detector parameter and not with a sampling parameter; every PROPOSAL constant has a source text
  D10 dinucleotide-preserving shuffle keeps every dinucleotide count, the first and the last base
  D11 i-motif-compatible candidates report their overlap with the G4 candidates of the complementary strand (never independent evidence)
  D12 low-complexity truth table: each rule calls / does not call the low-complexity sequences as its definition says
usage: python -B -P -X utf8 tests/test_nonb_detect.py"""
import collections, os, random, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.join(os.path.dirname(HERE), 'code'); sys.path.insert(0, CODE)
T0 = time.time(); RES = []
import nonb_common as NB, nonb_detect as D, nonb_controls as CT
P = NB.params(); PS = NB.parameter_set(P)


def check(name, ok, text=''):
    RES.append((name, bool(ok))); print(('PASS  ' if ok else 'FAIL  ') + name + (' | ' + text if text else ''), flush=True)


def got(seq, track): return [(c['s'], c['e'], c['d'], c['v'], c['a'], c['g']) for c in D.scan(seq, P)['cand'] if c['t'] == track]


R = random.Random(20261130)
def bg(k, alphabet='ACGT'): return ''.join(R.choice(alphabet) for _ in range(k))


# ---------------------------------------------------------------- D1 hand-made examples (flanks chosen so that they cannot extend the motif)
L, Rf = 'ATTCATTCATAT', 'ATACTTACTTAC'; a = len(L)
ex = []
m = 'GGGTAGGGTAGGGTAGGG'; ex.append(('G4_Grun_rule', L + m + Rf, (a, a + 18, '+', 4, '', ''))); ex.append(('G4_Grun_rule_unsplit', L + m + Rf, (a, a + 18, '+', 4, '', '')))
ex.append(('G4_Grun_rule', NB.rc(L + m + Rf), (len(Rf), len(Rf) + 18, '-', 4, '', '')))
m = 'CCCTACCCTTTTTTTTTTTTCCCACCC'; ex.append(('IM_Ctract_rule', 'ATTGATTGATAT' + m + 'ATAGTTAGTTAG', (12, 12 + len(m), '+', 4, '', '')))
m = 'GC' * 10; ex.append(('Z_APR_rule', 'TTTAA' + m + 'CTTTT', (5, 25, '.', 20, '', '')))
ex.append(('Z_ZSeeker_style', 'TTTAA' + m + 'CTTTT', (5, 25, '+', 133.0, '', '')))      # 19 GC / CG steps x 7
ex.append(('IR_gfa', 'AAAAA' + 'GACTGCA' + 'TTTT' + 'TGCAGTC' + 'AAAAA', (5, 23, '.', 7, 7, 4)))
ex.append(('IR_gfa_cruciform', 'AAAAA' + 'GACTGCA' + 'TTTT' + 'TGCAGTC' + 'AAAAA', (5, 23, '.', 7, 7, 4)))
ex.append(('MR_gfa', 'CAGTG' + 'TCTCCTCTTCCT' + 'GA' + 'TCCTTCTCCTCT' + 'GACAG', (4, 32, '.', 13, 13, 2)))
ex.append(('MR_gfa_triplex_arm', 'CAGTG' + 'TCTCCTCTTCCT' + 'GA' + 'TCCTTCTCCTCT' + 'GACAG', (4, 32, '+', 0.9231, 13, 2)))      # arm purity 12 / 13; whole motif 24 / 28 = 0.857: not the motif reading
ex.append(('DR_gfa', 'CAGTG' + 'ACGTTGCATGCA' + 'GGG' + 'ACGTTGCATGCA' + 'TTATA', (4, 32, '.', 13, 13, 2)))
ex.append(('DR_gfa_slipped', 'CAGTC' + 'ACGTTGCATGCA' * 2 + 'TTATA', (5, 29, '.', 12, 12, 0)))
ex.append(('STR_u1-9_ge8bp_c2', 'CAGTG' + 'AAT' * 5 + 'GCAGC', (5, 20, '.', 15, 3, 0))); ex.append(('STR_u1-9_ge10bp_c3', 'CAGTG' + 'AAT' * 5 + 'GCAGC', (5, 20, '.', 15, 3, 0)))
bad = []
for track, seq, want in ex:
    g = got(seq, track)
    if want not in g: bad.append((track, want, g[:4]))
check('D1 hand-made example per track at the planted coordinates', not bad, f'{len(ex)} examples; wrong: {bad}')
# the G4Hunter score itself: (GGGTA)3GGG between A/T flanks: 12 G in runs of 3 = 36 over a window of 25 = 1.44
wm = D.g4hunter_windows(NB.encode('ATTATTATTATTAT' + 'GGGTAGGGTAGGGTAGGG' + 'ATTATTATTATTAT'), 25)
g1 = [c for c in D.scan('ATTATTATTATTAT' + 'GGGTAGGGTAGGGTAGGG' + 'ATTATTATTATTAT', P)['cand'] if c['t'] == 'G4H_w25_ge1.2']
check('D1b G4Hunter: window mean of (GGGTA)3GGG in A/T = 36 / 25; region TRIMMED to its first and last G, score = mean of the trimmed region (36 / 18), window maximum kept as second score',
      abs(float(wm.max()) - 1.44) < 1e-9 and len(g1) == 1 and (g1[0]['s'], g1[0]['e'], g1[0]['d'], g1[0]['v'], g1[0]['u']) == (14, 32, '+', 2.0, 1.44) and 'untrimmed window region 5-41' in g1[0]['x'], f"region {g1[0]['s']}-{g1[0]['e']}, score {g1[0]['v']}, window maximum {g1[0]['u']}")
# ---- round F6b: the verifier's reproductions of the rule readings
v1 = [c for c in D.scan('A' * 30 + 'GGGAGGGAGGGAGGG' + 'T' * 30, P)['cand'] if c['t'] == 'G4H_w25_ge1.2']
check('D1c (verifier) (A)30 GGGAGGGAGGGAGGG (T)30: G4Hunter region is 30-45 with score 2.4, not the 39-bp window region 18-57', len(v1) == 1 and (v1[0]['s'], v1[0]['e'], v1[0]['v'], v1[0]['u']) == (30, 45, 2.4, 1.44), f"{[(c['s'], c['e'], c['v'], c['u']) for c in v1]}")
lr = {name: {t: [(c['s'], c['e'], c['v']) for c in D.scan('ATTAT' + m_ + 'TATTA', P)['cand'] if c['t'] == t] for t in ('G4_Grun_rule', 'G4_Grun_rule_unsplit')} for name, m_ in (('G15', 'G' * 15), ('G7AG3AG3', 'GGGGGGGAGGGAGGG'), ('G11', 'G' * 11), ('G7AG3', 'GGGGGGGAGGG'))}
check('D1d (verifier) long G runs: G15 alone and G7-A-G3-A-G3 are called by the split reading (POS-), not by the unsplit variant; G11 and G7-A-G3 hold fewer than four runs (NEG-)',
      lr['G15']['G4_Grun_rule'] == [(5, 20, 4)] and lr['G7AG3AG3']['G4_Grun_rule'] == [(5, 20, 4)] and not lr['G15']['G4_Grun_rule_unsplit'] and not lr['G7AG3AG3']['G4_Grun_rule_unsplit'] and not lr['G11']['G4_Grun_rule'] and not lr['G7AG3']['G4_Grun_rule'], str(lr))
st = {t: [(c['s'], c['e']) for c in D.scan('CAGTG' + 'ACGT' * 2 + 'TCAAC' + 'ACGT' * 3 + 'GCAGC', P)['cand'] if c['t'] == t] for t in ('STR_u1-9_ge8bp_c2', 'STR_u1-9_ge8bp_c3', 'STR_u1-9_ge10bp_c2', 'STR_u1-9_ge10bp_c3')}
check('D1e STR copy readings are separate tracks: (ACGT)2 is an STR only under the 2-unit reading, (ACGT)3 under both',
      st['STR_u1-9_ge8bp_c2'] == [(5, 13), (18, 30)] and st['STR_u1-9_ge8bp_c3'] == [(18, 30)] and st['STR_u1-9_ge10bp_c2'] == [(18, 30)] and st['STR_u1-9_ge10bp_c3'] == [(18, 30)] and [t for t, mb, k in NB.str_tracks(P)] == list(st), str(st))
tp = {t: [(c['s'], c['e'], c['d'], c['v'], c['u']) for c in D.scan(s_, P)['cand'] if c['t'] == t] for s_, t in (('CAGTG' + 'TCTCCTCTTCCT' + 'CT' + 'TCCTTCTCCTCT' + 'GACAG', 'MR_gfa_triplex'), ('CAGTG' + 'TCTCCTCTTCCT' + 'GA' + 'TCCTTCTCCTCT' + 'GACAG', 'MR_gfa_triplex'))}
t0 = D.scan('CAGTG' + 'TCTCCTCTTCCT' + 'CT' + 'TCCTTCTCCTCT' + 'GACAG', P); t1 = D.scan('CAGTG' + 'TCTCCTCTTCCT' + 'GA' + 'TCCTTCTCCTCT' + 'GACAG', P)
check('D1f triplex purity, two readings: a pyrimidine motif passes both; a purine spacer in a short motif passes the arm reading only (NEG- for the motif reading)',
      any(c['t'] == 'MR_gfa_triplex' for c in t0['cand']) and any(c['t'] == 'MR_gfa_triplex_arm' for c in t0['cand']) and not any(c['t'] == 'MR_gfa_triplex' for c in t1['cand']) and any(c['t'] == 'MR_gfa_triplex_arm' and c['u'] == 0.8571 for c in t1['cand']),
      f"pure motif: {sorted({c['t'] for c in t0['cand'] if 'triplex' in c['t']})}; purine spacer: {[(c['t'], c['v'], c['u']) for c in t1['cand'] if 'triplex' in c['t']]}")
cc = [c for c in D.scan('TTCAG' + 'CA' * 10 + 'GGATC' + 'TG' * 10 + 'TTA', P)['cand'] if c['t'] == 'IR_gfa']; col = [c for c in cc if c['k'] > 1]; one = [c for c in cc if c['k'] == 1]
check('D1g collapse (the lane own rule): a collapsed row has a count column and RANGES of arm and spacer, no single arm / spacer / score; an uncollapsed row keeps its own values',
      len(col) == 1 and col[0]['a'] == '' and col[0]['g'] == '' and col[0]['v'] == '' and col[0]['k'] == 14 and col[0]['ar'] == [6, 19] and col[0]['gr'] == [7, 19] and one and all(c['ar'] == [c['a'], c['a']] and c['gr'] == [c['g'], c['g']] for c in one)
      and all(t['lane_own_rule'] and 'OWN RULE' in t['rule'] for t in NB.tracks(P) if t['track'] in NB.COLLAPSED_TRACKS), f"collapsed row: {col[0]['k']} pairs, arms {col[0]['ar']}, spacers {col[0]['gr']}; {len(one)} single rows")

# ---------------------------------------------------------------- D2 reverse complement
FL = {'+': '-', '-': '+', '.': '.'}
def norm(r): return sorted((c['t'], c['s'], c['e'], c['d'], str(c['v']), str(c['a']), str(c['g']), str(c['u']), str(c['k']), str(c['ar']), str(c['gr'])) for c in r['cand'])
nbad = 0; ncand = 0; nseq = 0
for i in range(150):
    n = R.choice([40, 100, 300, 700]); s = bg(n)
    if i % 3 == 0: s = s[:n // 2] + 'AC' * 25 + 'GGGAGGGAGGGAGGG' + 'NNN' + 'TTAGGG' * 4 + s[n // 2:]
    if i % 5 == 0: s = s + 'CG' * 12 + bg(20) + 'AAGAAGGAAAGGAGAA' + 'AAGAGGAAAGGAAGAA'
    A = D.scan(s, P); B = D.scan(NB.rc(s), P); n = len(s); nseq += 1; ncand += len(A['cand'])
    if sorted((t, n - e, n - st, FL[d]) + tuple(rest) for t, st, e, d, *rest in norm(B)) != norm(A): nbad += 1
check('D2 reverse-complement property', nbad == 0 and ncand > 500, f'{nseq} sequences, {ncand} candidates, {nbad} sequences differ')

# ---------------------------------------------------------------- D3 offsets
core = 'ATTCATTCATAT' + 'GGGTAGGGTAGGGTAGGG' + 'ATAC' + 'GACTGCA' + 'TTTT' + 'TGCAGTC' + 'ATACTTACTTAC'; base = norm(D.scan(core, P)); bad = 0
for k in (7, 50):
    pre = 'N' * k; sh = norm(D.scan(pre + core, P))
    if [(t, s + k, e + k, d) + tuple(rest) for t, s, e, d, *rest in base] != sh: bad += 1
check('D3 coordinate offset: candidates shift with the sequence', bad == 0 and len(base) >= 4, f'{len(base)} candidates, offsets 7 and 50 behind unknown bases')

# ---------------------------------------------------------------- D4 control cells
NC = 8      # sequences per control cell in this test (the stage uses 25; CONTROLS.tsv of the lane folder holds that run)
t1 = time.time(); rows, val = CT.control_cells(P, n=NC); dt = time.time() - t1
pos_bad = [(r['method'], r['cell'], r['called'], r['n']) for r in rows if r['kind'] == 'POS' and r['within_limit'] != 'yes']
hard_bad = [(r['method'], r['cell'], r['called'], r['n']) for r in rows if r['kind'] == 'NEG' and r['cell'] in ('NEG-gap_interrupted', 'NEG-truncated_at_end') and r['within_limit'] != 'yes']
print(f'      control cells: {len(rows)} cells, {len(CT.control_sequences(P, NC))} sequences (n = {NC} per cell), {dt:.0f} s; called / tested per cell:')
for r in rows: print(f"        {r['method']:<26}{r['kind']:<9}{r['cell']:<58}{r['called']:>4} / {r['n']:<4} {r['limit']:<8} {r['within_limit']}")
for t, v in val.items(): print(f"      {t}: {v['validation']} ({v['text']})")
check('D4a every POS- cell of every track alone >= 0.80 (called / tested shown above)', not pos_bad and len(val) == len(NB.track_names(P)), f'{sum(1 for r in rows if r["kind"] == "POS")} POS- cells; below: {pos_bad}')
check('D4b NEG-gap_interrupted and NEG-truncated_at_end <= 0.05 for every track', not hard_bad, f'above: {hard_bad}')
nv = collections.Counter(v['validation'] for v in val.values())
check('D4c per-track validation written per track and parameter set (reported, whatever it is)', all(r['method_key'] == PS for r in rows) and set(val) == set(NB.track_names(P)), f'{dict(nv)}; parameter set {PS}')
req = CT.required_cells(P, NC); have = collections.Counter((r['method'], r['kind'], r['cell']) for r in rows)
check('D4d REQUIRED design generated from the code: every required cell is in the table exactly once with its n; the hash follows n and the parameters',
      len(req) == len(rows) and all(have[(t, kd, c)] == 1 for t, kd, c, n in req) and all(int(r['n']) == n for r in rows for t, kd, c, n in req if (t, kd, c) == (r['method'], r['kind'], r['cell']))
      and CT.design_hash(P, NC) != CT.design_hash(P, NC + 1) and CT.design_hash(P, NC) == CT.design_hash(P, NC), f'{len(req)} required cells; hash {CT.design_hash(P, NC)}; shared random set {NC * CT.RANDOM_FACTOR} sequences')
ft = next(t for t, v in val.items() if v['validation'] == 'FAILED_VALIDATION'); mine = [dict(r) for r in rows if r['method'] == ft]; badrow = next(r for r in mine if r['kind'] == 'NEG' and r['within_limit'] == 'no')
dil = mine + [dict(badrow, called=0, n=1000)]; rem = [r for r in mine if not (r['kind'] == 'NEG' and r['within_limit'] == 'no')]
check('D4e (verifier A5) each cell is judged ALONE: a same-label row 0 / 1000 beside a failing NEG- row does not rescue the track (NEG- for the dilution)', CT.judge(mine)[ft][0] == 'FAILED_VALIDATION' and CT.judge(dil)[ft][0] == 'FAILED_VALIDATION' and CT.judge(rem)[ft][0] == 'VALIDATED',
      f"{ft}: judged alone FAILED; with a 0 / 1000 row of the same label still {CT.judge(dil)[ft][0]}; the removal of the failing rows is caught by the required design (gate), not here")
near = [t for t, v in val.items() if 'within the binomial uncertainty' in v['text']]
check('D4f the 95 % interval of a failing cell and the cells within the binomial uncertainty of their limit are written in the validation text', all('95 % interval' in v['text'] for v in val.values() if v['validation'] == 'FAILED_VALIDATION'), f'tracks with a cell near its limit at n = {NC}: {near}')
fam, out_ = NB.family_tracks(P)
check('D4g test-family roles: duplicate, nested threshold, subsets, variants and the slipped class are not primary tracks',
      fam == ['G4H_w25_ge1.2', 'G4_Grun_rule', 'IM_Ctract_rule', 'Z_ZSeeker_style', 'Z_APR_rule', 'IR_gfa', 'MR_gfa'] and out_['IM_G4H_w25_Crich_ge1.2'].startswith('duplicate_of G4H_w25_ge1.2') and out_['G4H_w25_ge1.5'].startswith('nested_threshold_of')
      and out_['IR_gfa_cruciform'] == 'subset_of IR_gfa' and 'saturates' in out_['DR_gfa'], f'primary: {fam}')
dup = 0
for i in range(60):
    r_ = D.scan(bg(200), P); a_ = sorted((c['s'], c['e']) for c in r_['cand'] if c['t'] == 'G4H_w25_ge1.2'); b_ = sorted((c['s'], c['e']) for c in r_['cand'] if c['t'] == 'IM_G4H_w25_Crich_ge1.2'); dup += a_ != b_
check('D4h (verifier) the C-rich reading has exactly the intervals of G4Hunter at 1.2 (so it is a duplicate, never a second test)', dup == 0, '60 random sequences, 0 differ')

# ---------------------------------------------------------------- D5 telomeric repeat
r1 = D.scan('ATCA' + 'TTAGGG' * 6 + 'CATA', P); r2 = D.scan('ATCA' + 'CCCTAA' * 6 + 'CATA', P); r3 = D.scan('ATTCATTCATAT' + 'GGGCAGGGCAGGGCAGGG' + 'ATACTTACTTAC', P)
t_ok = all(c['tb'] > 0 for r in (r1, r2) for c in r['cand'] if c['t'] in ('G4_Grun_rule', 'IM_Ctract_rule', 'G4H_w25_ge1.2', 'STR_u1-9_ge8bp_c2')) and any(c['t'] == 'G4_Grun_rule' for c in r1['cand']) and any(c['t'] == 'G4_Grun_rule' and c['d'] == '-' for c in r2['cand'])
check('D5 telomeric repeat flag on (TTAGGG)n and (CCCTAA)n; none on a non-telomeric G4 motif', t_ok and r1['telo'] == [[4, 40]] and r2['telo'] == [[3, 41]] and r3['telo'] == [] and all(c['tb'] == 0 for c in r3['cand']), f"tracts {r1['telo']} {r2['telo']} (the flanking A and C continue the CCCTAA phase) {r3['telo']}")

# ---------------------------------------------------------------- D6 unknown bases
s = bg(60) + 'GGGTAGGGT' + 'N' * 5 + 'AGGGTAGGG' + bg(30) + 'GACTGCATT' + 'NN' + 'AATGCAGTC' + bg(40); r = D.scan(s, P); x = NB.encode(s)
withN = [c for c in r['cand'] if 'N' in s[c['s']:c['e']]]
rn = D.scan('N' * 80, P); rs = D.scan('GGGTAGGGTAGGGTAGGG', P)
check('D6 no candidate holds an unknown base; all-N and too-short sequences are NOT_TESTED', not withN and r['n_N'] == 7 and all(v[0] == 'NOT_TESTED' for v in rn['cov'].values()) and rs['cov']['G4H_w25_ge1.2'][0] == 'NOT_TESTED' and rs['cov']['G4_Grun_rule'][0] == 'TESTED',
      f"{len(withN)} candidates with N; short sequence: G4Hunter {rs['cov']['G4H_w25_ge1.2'][:2]}")

# ---------------------------------------------------------------- D7 scale limits
p2 = NB.params(dict(max_seq_bp_pairwise=300)); r = D.scan(bg(400), p2)
p3 = NB.params(dict(max_seed_pairs=50)); r3 = D.scan('AC' * 60, p3)
check('D7 scale limits give NOT_TESTED rows, never zeros', r['cov']['IR_gfa'][0] == 'NOT_TESTED' and r['cov']['MR_gfa'][0] == 'NOT_TESTED' and r['cov']['DR_gfa'][0] == 'TESTED' and r3['cov']['MR_gfa'][0] == 'NOT_TESTED' and 'saturation' in r3['cov']['MR_gfa'][1],
      f"{r['cov']['IR_gfa'][1][:60]} | {r3['cov']['MR_gfa'][1][:50]}")

# ---------------------------------------------------------------- D8 registry
T = NB.tracks(P); impl = [t['track'] for t in T if t['implementation_state'] == 'IMPLEMENTED']; notimpl = [t['track'] for t in T if t['implementation_state'] == 'NOT_IMPLEMENTED']
seen = {c['t'] for i in range(30) for c in D.scan(bg(300) + 'AC' * 20 + 'GGGAGGGAGGGAGGG', P)['cand']}
check('D8 tracks side by side: registered tracks only; NOT_IMPLEMENTED tools listed; every class has a caveat and a source; second scores are named',
      seen <= set(impl) and len(notimpl) >= 5 and len(impl) == 20 and all(t['second_score_definition'] for t in T if t['track'].startswith(('G4H', 'IM_G4H', 'MR_gfa_triplex'))) and all(t['class_caveat'] and t['method_source'] for t in T) and {t['structure_class'] for t in T if t['implementation_state'] == 'IMPLEMENTED'} == set(NB.CLASSES),
      f'{len(impl)} implemented, {len(notimpl)} not implemented ({", ".join(notimpl)}); classes {len(NB.CLASSES)}')

# ---------------------------------------------------------------- D9 parameter set
check('D9 parameter-set id follows the detector parameters; every constant has a source text',
      NB.parameter_set(NB.params(dict(ir_min_arm=7))) != PS and NB.parameter_set(NB.params(dict(variant_sample_per_family=5, end_permutations=99))) == PS and all(NB.source_of(k) for k in NB.DEFAULTS) and PS.startswith('NONB_PS'),
      f'{PS}; {sum(1 for k in NB.DEFAULTS if "no published source" not in NB.source_of(k))} of {len(NB.DEFAULTS)} constants name a paper or tool')

# ---------------------------------------------------------------- D10 dinucleotide shuffle
bad = 0; same = 0
for i in range(200):
    s = bg(R.choice([30, 120])) + 'GGGTAGGGTAGGG' * (i % 2); t = NB.dinuc_shuffle(s, R)
    if collections.Counter(zip(s, s[1:])) != collections.Counter(zip(t, t[1:])) or s[0] != t[0] or s[-1] != t[-1]: bad += 1
    same += int(s == t)
check('D10 dinucleotide-preserving shuffle keeps every dinucleotide count and both ends', bad == 0 and same < 10, f'200 sequences, {bad} differ in counts, {same} unchanged')

# ---------------------------------------------------------------- D11 i-motif-compatible against the complementary G4
r = D.scan('ATTGATTGATAT' + 'CCCTACCCTACCCTACCC' + 'ATAGTTAGTTAG', P); im = [c for c in r['cand'] if c['t'] == 'IM_Ctract_rule']; g4 = [c for c in r['cand'] if c['t'] == 'G4_Grun_rule']
check('D11 C-rich motif reports its overlap with the G4 candidate of the complementary strand', len(im) == 1 and im[0]['d'] == '+' and len(g4) == 1 and g4[0]['d'] == '-' and im[0]['c'] == 18, f"overlap {im[0]['c'] if im else None} bp")

# ---------------------------------------------------------------- D12 low-complexity truth table
tt = {}
for name, s in CT.LOWC.items():
    r = D.scan(s, P)
    for t in impl: tt[(t, name)] = any(c['t'] == t for c in r['cand'])
bad = [(t, n) for t in impl for n in (CT.lowc_expect(t) or ()) if tt[(t, n)]]
want_call = [('STR_u1-9_ge8bp_c2', 'poly-A'), ('STR_u1-9_ge8bp_c3', '(AC)n'), ('Z_APR_rule', '(AC)n'), ('MR_gfa', 'poly-A'), ('MR_gfa_triplex', 'poly-A'), ('MR_gfa_triplex', '(AG)n'), ('IR_gfa', '(AT)n'), ('DR_gfa_slipped', '(AAT)n')]
miss = [k for k in want_call if not tt[k]]
check('D12 low-complexity truth table (called where low complexity is the motif of the rule, not called elsewhere)', not bad and not miss, f'called against the rule: {bad}; not called although the rule says so: {miss}')

nf = sum(1 for _, ok in RES if not ok)
print(f'\n{len(RES) - nf} of {len(RES)} checks passed; {time.time() - T0:.0f} s' + ('' if not nf else f'; FAILED: {[n for n, ok in RES if not ok]}'))
sys.exit(1 if nf else 0)
