#!/usr/bin/env python3
"""tests/test_e_calibration.py (SatChain v5.0 closure, 2026-11-29): decisions EW4, EW5, EW6, EW7, EW8 and the permutation schedule of the
compound scan, on a synthetic genome (planted arrays; no project data, no run tree).

Synthetic genome: c1 = an (AC)n array of 6 module copies of 9 element slots (the POS- design of c4_calibrate.py), a (AC)n array of
6 modules joined by ONE planted 50-bp junction (5 copies at 2 % substitutions), an (AC)n array whose modules are joined by an asymmetric
junction (short tract on the left, long on the right), and a tandem of a 180-bp monomer that holds one (A)14 per copy (the GarSat04
structure); c3 = 60 kb of random sequence (the scan draws its NEG- windows from chromosomes above 50 kb).

  (a fourth array holds two low-complexity interruption types in turn, so that the NEG- runs of the calibration have tests)
  P01 capped draws: no test of <G>_tests.tsv used more than 499 shuffles; P_*_how columns filled; tail_p: a value far above a null of 499
      draws gets a P below the empirical floor, a discrete null gets no fit; SATCHAIN_E_DRAWS=exhaustive restores the old cap
  EW4a the guard is unchanged (left module, cut 1.0): the planted junction is 5 accepted boundaries, the monomer bodies are rejected;
       both tables carry the RIGHT-flank tract bp and ratio and three two-sided comparison flags; per-condition table of the left rule
       against the two-sided rules on planted POS- (symmetric, asymmetric, long junction) and NEG- (monomer with one tract) arrays
  EW5a junction_candidate_id is the same for a sequence and its reverse complement and does not depend on the region ordinal;
       E_junction_candidates.tsv / E_junction_groups.tsv: the planted junction is ONE group with its 5 occurrences; the monomer body is a
       group of rejected breaks; statuses UNRESOLVED; no junction row in E_library.tsv; NEG- shuffled junctions do not group
  EW6a c4_calibrate: 1 worker and 2 workers write the same bytes; a run killed after 1 saved unit and resumed writes the same bytes;
       every row carries seed_key / seed_value / seed_algo and the seed is checkpoint.seed_of(key, base); provenance file written
  EW6b c4_calib_summary pools only the table of this run: a copy without provenance, a stale copy, a copy with the same base seed and a
       file of a genome whose name merely starts the same are refused or not seen, each with its reason in neg_files_used.tsv
  EW7a axis_validation.tsv and rule_comparison.tsv exist with POS- cells per planted copy number and the NEG- of the genome, per axis;
       power.tsv has the per-axis columns
  EW7b catalogue: class = the unchanged rule on the yes / no columns; order_status / variant_position_status / stability_status /
       guided_status use the evidence vocabulary; an axis without a test is NOT_TESTED (never read as failed); not SUPPORTED unless validated
  EW8a e_measures on the tree: three statuses per unit plus the block's separate order / variant-position statuses
usage: python -B -P -X utf8 tests/test_e_calibration.py [--keep]"""
import collections, csv, hashlib, json, os, random, shutil, subprocess, sys, tempfile, time
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.join(os.path.dirname(HERE), 'code'); sys.path.insert(0, CODE)
T0 = time.time(); TMP = tempfile.mkdtemp(prefix='satchain_test_e_calib_').replace('\\', '/'); KEEP = '--keep' in sys.argv
for k in ('SATCHAIN_E_MODULE_GUARD', 'SATCHAIN_E_DRAWS', 'SATCHAIN_E_MOTIF_MAX_BP', 'C4_TAG', 'C4_SEED', 'C4_STOP_AFTER', 'SATCHAIN_C4_POOL_UNCHECKED'): os.environ.pop(k, None)
SO = TMP + '/epath/compounds'; fa = TMP + '/genome/Tst.fa'; CFG = TMP + '/config_Tst.toml'; SEEDS = TMP + '/fork/Tst/e_seeds.tsv'
os.environ.update(SATCHAIN_ROOT=TMP, SATCHAIN_E_OUT=SO, SATCHAIN_CONFIG=CFG, SATCHAIN_E_SEEDS=SEEDS, PYTHONHASHSEED='0', C4_NREP='2')
import numpy as np, checkpoint as CK, layers_common as LC
PY = [sys.executable, '-B', '-P', '-X', 'utf8']; RES = []; ESV = ('SUPPORTED', 'SUPPORTED_PROVISIONAL', 'NOT_DETECTED_WITH_VALIDATED_POWER', 'UNRESOLVED', 'NOT_TESTED')


def check(name, ok, text=''):
    RES.append((name, bool(ok))); print(('PASS  ' if ok else 'FAIL  ') + name + (' | ' + str(text) if text != '' else ''), flush=True)


def run(args, **env):
    p = subprocess.run(PY + args, capture_output=True, text=True, encoding='utf-8', env=dict(os.environ, **env)); return p.returncode, p.stdout + p.stderr


def rd(path):
    if not os.path.exists(path): return []
    with open(path, encoding='utf-8') as fh: return list(csv.DictReader((l for l in fh if not l.startswith('#')), delimiter='\t'))


def md5f(p): return hashlib.md5(open(p, 'rb').read()).hexdigest() if os.path.exists(p) else 'absent'


# ------------------------------------------------------------------------------------------------ the synthetic genome
os.makedirs(TMP + '/genome'); os.makedirs(TMP + '/fork/Tst')
open(CFG, 'w', encoding='utf-8', newline='\n').write(f'[genome.Tst]\nuse = true\nfasta = "{fa}"\n')
sav = sys.argv; sys.argv = [sys.argv[0], 'functions']
import e_compound_scan as S
sys.argv = sav
R = random.Random(20261129); rs = lambda n: ''.join(R.choice('ACGT') for _ in range(n)); mut = lambda q, r_: ''.join(R.choice('ACGT'.replace(c, '')) if R.random() < r_ else c for c in q)
els = [rs(R.randint(12, 24)) for _ in range(7)]; slots = [0, 1, 2, 0, 3, 4, 0, 5, 6]; anc = [mut(els[e], 0.08) for e in slots]; trl = [R.randint(8, 25) for _ in slots]
arr1 = 'AC' * 20
for c in range(6):
    for k in range(len(slots)):
        if R.random() < 0.15: continue
        arr1 += mut(anc[k], 0.02) + 'AC' * max(7, trl[k] + R.choice([-3, -2, -1, 0, 0, 0, 1, 2, 3]))
def junction_array(juncs, left_bp=None):
    """6 (AC)n modules (each with 3 random 10-20 bp interruptions) joined by the given junctions; left_bp = tract bp before each junction (None = long)"""
    s = ''
    for m in range(6):
        L = R.randint(300, 600); mod = list(('AC' * (L // 2 + 1))[:L])
        for x in sorted(R.sample(range(30, L - 100, 40), 3), reverse=True): mod[x:x] = list(rs(R.randint(10, 20)))
        mod = ''.join(mod)
        if left_bp is not None: mod = mod + rs(45) + 'AC' * (left_bp // 2)      # a long break not recurring (ends the module run), then a SHORT tract before the junction
        s += mod + (juncs[m] if m < 5 else '')
    return s
J = rs(50); arr2 = junction_array([mut(J, 0.02) for _ in range(5)]); J3 = rs(50); arr3 = junction_array([mut(J3, 0.02) for _ in range(5)], left_bp=20)
mono_arr = S.synthetic_monomer_array('A', 166, random.Random(3), ncopy=30)      # carries its own 1-kb flanks
# a fourth (AC)n array with two LOW-COMPLEXITY interruption types in turn (12 G + 1 T, 12 T + 1 G, the odd base at a random place): their base-shuffled copies still cluster,
# so the NEG- runs of the calibration (c4_calibrate.py) have tests to draw for, and the seed columns and the byte-equality checks below are not empty
def lowc(i): b, o = ('G', 'T') if i % 2 == 0 else ('T', 'G'); x = R.randrange(13); return b * x + o + b * (12 - x)
arr4 = 'AC' * 20 + ''.join(lowc(i) + 'AC' * R.randint(8, 14) for i in range(40))
parts = [rs(1000), arr1, rs(1500), arr2, rs(1500), arr3, rs(500), mono_arr, rs(500), arr4, rs(1000)]
pos = [0]
for x in parts: pos.append(pos[-1] + len(x))
chr1 = ''.join(parts); chr3 = rs(60000)
with open(fa, 'w', encoding='utf-8', newline='\n') as fh, open(fa + '.fai', 'w', encoding='utf-8', newline='\n') as fi:
    off = 0
    for name, s in (('c1', chr1), ('c3', chr3)):
        h = f'>{name}\n'; fh.write(h); off += len(h); fi.write(f'{name}\t{len(s)}\t{off}\t60\t61\n')
        for i in range(0, len(s), 60): fh.write(s[i:i + 60] + '\n')
        off += len(s) + (len(s) + 59) // 60
with open(SEEDS, 'w', encoding='utf-8', newline='\n') as fh:
    fh.write('genome\tset\tarray_id\tmonomer_class\tchrom\tstart0\tend\tseed_id\tmotif\tperiod_bp\tspan_bp\tseed_source\n')
    for i, (a, b, m) in enumerate(((pos[1], pos[2], 'AC'), (pos[3], pos[4], 'AC'), (pos[5], pos[6], 'AC'), (pos[7] + 1000, pos[8] - 1000, 'A'), (pos[9], pos[10], 'AC'))):
        fh.write(f'Tst\texisting\tTst_A{i + 1}\t\tc1\t{a}\t{b}\tTst_S_c1_{a}_{b}_{m}\t{m}\t{len(m)}\t{b - a}\ttest\n')

# ------------------------------------------------------------------------------------------------ P01 + EW4 + EW5: the scan
rc, out = run([CODE + '/e_compound_scan.py', 'Tst'])
T = {n: rd(f'{SO}/Tst_{n}.tsv') for n in ('tests', 'module_boundaries', 'long_breaks_rejected', 'controls', 'interruptions', 'elements', 'element_copies', 'compounds')}
tst = T['tests']; shuf = [int(r['joint_shuffles']) for r in tst if r['joint_shuffles']]
hows = collections.Counter(r[c] for r in tst for c in ('P_order_how', 'P_variant_order_how', 'P_joint_order_how', 'P_joint_variant_order_how') if r.get(c))
r_ = np.random.default_rng(1); null = list(r_.normal(0, 1, 499)); tp = S.tail_p(6.0, null); tp0 = S.tail_p(0.5, null); tpd = S.tail_p(9, list(r_.integers(0, 3, 499)))
S.rng.seed(1); cnt = [0]
def draw(): cnt[0] += 1; return S.rng.random()
Pc, _, nd = S.seq_P(2.0, draw); S.DRAWS_MODE = 'exhaustive'; cnt2 = [0]
def draw2(): cnt2[0] += 1; return S.rng.random()
Pe, _, nde = S.seq_P(2.0, draw2, nmax=1500); S.DRAWS_MODE = 'capped'
check('P01 permutation schedule: no joint order test used more than 499 shuffles; the P_*_how columns are filled; tail_p gives a P below the empirical floor 1/500 for a value far above 499 null draws, no fit below the tail threshold or on a '
      'discrete null; an unreached value takes 499 draws in capped mode and the old cap in exhaustive mode',
      rc == 0 and shuf and max(shuf) <= 499 and sum(hows.values()) > 0 and set(hows) <= {'empirical', 'empirical_unresolved', f'exp_tail(n_exc={S.TAIL_EXC})'} and tp is not None and 0 < tp < 1 / 500 and tp0 is None and tpd is None
      and nd == 499 and nde == 1500 and Pe == 1 / 1501 and Pc <= 1 / 500 and S.N_CAP == 499,
      out[-400:] if rc else f'{len(tst)} tested blocks, max shuffles {max(shuf) if shuf else None}, how: {dict(hows)}; tail P of 6 sd {tp:.2e}; capped {nd} draws P {Pc:.2e}, exhaustive {nde} draws')
jb = T['module_boundaries']; rj = T['long_breaks_rejected']; a2 = [r for r in jb if pos[3] <= int(r['start0']) < pos[4]]; rm = [r for r in rj if r['motif'] == 'A']
check('EW4a guard unchanged: the planted junction = 5 accepted boundaries in one block; the monomer bodies (one (A)n per 180-bp copy) are rejected, none accepted; both tables carry right-flank bp and ratio, the three two-sided flags, '
      'guard_result and bridge_status',
      len(a2) == 5 and len({r['block'] for r in a2}) == 1 and all(r['guard_result'] == 'accepted_by_left_guard' and r['bridge_status'] == 'SUPPORTED_PROVISIONAL' and float(r['tract_to_break_ratio_left']) >= 1 and float(r['tract_to_break_ratio_right']) >= 1
                                                                 and r['two_sided_both_ge_cut'] == 'yes' for r in a2)
      and len(rm) >= 20 and not [r for r in jb if r['motif'] == 'A'] and all(r['guard_result'] == 'rejected_by_left_guard' and r['bridge_status'] == 'UNRESOLVED' and float(r['tract_to_break_ratio']) < 1 and float(r['tract_to_break_ratio_right']) < 1
                                                                            and r['two_sided_either_ge_cut'] == 'no' and r['junction_candidate_id'] for r in rm),
      f'{len(a2)} accepted in the junction array, {len(rm)} rejected monomer-body breaks; left / right ratios of the junctions: {[(r["tract_to_break_ratio_left"], r["tract_to_break_ratio_right"]) for r in a2][:3]}')
# per-condition comparison of the left-only rule and the two-sided rules (planted arrays through the scanner functions; nothing here is used by build_blocks)
def sides(seq, motif):
    p = len(motif); rots = {motif[i:] + motif[:i] for i in range(p)}; rc_ = S.sq.rc(motif); rr = {rc_[i:] + rc_[:i] for i in range(p)}
    tr, cand, jx, bl = S.run_breaks(seq, p, rots, rr, max(12, 4 * p)); return [S.break_sides(tr, k) for k in sorted(jx)], sum(len(b[1]) for b in bl)
cond = collections.OrderedDict()
def tally(name, kind, seq, motif):
    sd, nb = sides(seq, motif); c = cond.setdefault(name, dict(kind=kind, n=0, left=0, both=0, either=0, mean=0)); c['n'] += len(sd)
    for x in sd: c['left'] += x[1] >= 1.0; c['both'] += x[6] == 'yes'; c['either'] += x[7] == 'yes'; c['mean'] += x[8] == 'yes'
for rep in range(5):
    Jx = rs(50); tally('POS- symmetric junction (long tracts on both sides)', 'POS', rs(500) + junction_array([mut(Jx, 0.02) for _ in range(5)]) + rs(500), 'AC')
    Jx = rs(50); tally('POS- asymmetric junction (20 bp of tract on the left, long on the right)', 'POS', rs(500) + junction_array([mut(Jx, 0.02) for _ in range(5)], left_bp=20) + rs(500), 'AC')
    Jx = rs(150); tally('POS- long junction of 150 bp (long tracts on both sides)', 'POS', rs(500) + junction_array([mut(Jx, 0.02) for _ in range(5)]) + rs(500), 'AC')
    for m in ('A', 'AC', 'AAT'):
        for body in (60, 160): tally('NEG- monomer array with one tract per copy (GarSat04 structure)', 'NEG', S.synthetic_monomer_array(m, body, random.Random(rep * 100 + body + len(m))), m)
print('  EW4 recurring breaks that each rule would bridge (left-only = the rule in force; the others are comparison flags):')
for name, c in cond.items(): print(f"    {name}: {c['n']} recurring breaks | left-only {c['left']} | both sides {c['both']} | either side {c['either']} | mean of sides {c['mean']}")
cp_, ca_, cl_, cn_ = (cond[k] for k in cond)
check('EW4b comparison grid, per condition: NEG- monomer arrays: no rule bridges any break; POS- symmetric and long junctions: every rule bridges all; POS- asymmetric junctions: the left-only rule in force bridges almost none (<= 20 %: a known limit of the '
      'baseline), "either side" and "mean of sides" bridge all, "both sides" almost none',
      cn_['n'] > 500 and cn_['left'] == cn_['both'] == cn_['either'] == cn_['mean'] == 0 and cp_['left'] == cp_['both'] == cp_['n'] > 0 and cl_['left'] == cl_['n'] > 0 and ca_['n'] > 0 and ca_['left'] <= 0.2 * ca_['n'] and ca_['both'] <= 0.2 * ca_['n']
      and ca_['either'] == ca_['n'] and ca_['mean'] == ca_['n'], {k: (c['n'], c['left'], c['both'], c['either'], c['mean']) for k, c in cond.items()})
# ---- author follow-up 2026-11-29, EW4: min / max / mean two-sided ratios beside the left-only baseline; reversal invariance; which statistic separates POS- from NEG-
RESD = os.environ.get('SATCHAIN_TEST_RESULTS', '')
def wres(name, cols, rows):
    if RESD:
        os.makedirs(RESD, exist_ok=True)
        with open(os.path.join(RESD, name), 'w', encoding='utf-8', newline='\n') as fh: fh.write('\t'.join(cols) + '\n' + ''.join('\t'.join(str(x) for x in r) + '\n' for r in rows))
def stats(seq, motif):
    p = len(motif); rots = {motif[i:] + motif[:i] for i in range(p)}; rc_ = S.sq.rc(motif); rr = {rc_[i:] + rc_[:i] for i in range(p)}
    tr, cand, jx, bl = S.run_breaks(seq, p, rots, rr, max(12, 4 * p)); return [(S.break_sides(tr, k)[1], S.break_sides(tr, k)[3]) + S.two_sided(tr, k) for k in sorted(jx)]
G4 = collections.OrderedDict(); inv_ok = True; left_changed = 0; nrev = 0
def cell4(name, kind, seq, motif):
    global inv_ok, left_changed, nrev
    a = stats(seq, motif); b = stats(S.sq.rc(seq), motif)[::-1]; G4.setdefault(name, dict(kind=kind, v=[]))['v'] += a
    if len(a) == len(b):
        nrev += len(a); inv_ok &= all(x[2:] == y[2:] for x, y in zip(a, b)); left_changed += sum(1 for x, y in zip(a, b) if x[0] != y[0])
    else: inv_ok = False
for rep in range(2):
    Jx = rs(50); cell4('POS- symmetric junction, 50 bp', 'POS', rs(500) + junction_array([mut(Jx, 0.02) for _ in range(5)]) + rs(500), 'AC')
    Jx = rs(50); cell4('POS- asymmetric junction (20 bp of tract on the left)', 'POS', rs(500) + junction_array([mut(Jx, 0.02) for _ in range(5)], left_bp=20) + rs(500), 'AC')
    Jx = rs(150); cell4('POS- long junction, 150 bp', 'POS', rs(500) + junction_array([mut(Jx, 0.02) for _ in range(5)]) + rs(500), 'AC')
    Jx = rs(50); cell4('POS- period-1 tracts, symmetric junction', 'POS', rs(500) + junction_array([mut(Jx, 0.02) for _ in range(5)]).replace('AC', 'AA') + rs(500), 'A')
    for m in ('A', 'AC', 'AAT'):
        for body in (60, 160): cell4(f'NEG- monomer with one ({m})n per copy, body {body} bp (GarSat04 structure)', 'NEG', S.synthetic_monomer_array(m, body, random.Random(rep * 100 + body + len(m))), m)
    te = rs(300); cell4('NEG- one repeated body with a poly(A) tail per copy (TE-like, 300 bp)', 'NEG', rs(500) + ''.join(mut(te, 0.03)[:150] + 'A' * R.randint(14, 22) for _ in range(20)) + rs(500), 'A')
rows4 = []
for name, c in G4.items():
    v = c['v']
    rows4.append((name, c['kind'], len(v)) + tuple(f'{min(x[i] for x in v):.2f}-{max(x[i] for x in v):.2f}' if v else '' for i in (0, 2, 3, 4)))
pos4 = [x for c in G4.values() if c['kind'] == 'POS' for x in c['v']]; neg4 = [x for c in G4.values() if c['kind'] == 'NEG' for x in c['v']]
sep = {nm: (min(x[i] for x in pos4), max(x[i] for x in neg4)) for nm, i in (('left_only', 0), ('two_sided_min', 2), ('two_sided_max', 3), ('two_sided_mean', 4))}
print('  EW4 ratios per cell (range over the recurring breaks): cell | kind | breaks | left-only | two-sided min | max | mean')
for r in rows4: print('    ' + ' | '.join(map(str, r)))
print('  EW4 separation over all cells (lowest POS- against highest NEG-): ' + '; '.join(f'{k}: POS- min {a:.2f}, NEG- max {b:.2f} -> {"separates" if a > b else "overlaps"}' for k, (a, b) in sep.items()))
wres('EW4_two_sided_ratios_by_cell.tsv', ['cell', 'kind', 'recurring_breaks', 'left_only_range', 'two_sided_min_range', 'two_sided_max_range', 'two_sided_mean_range'], rows4)
wres('EW4_separation.tsv', ['statistic', 'lowest_POS', 'highest_NEG', 'separates_every_cell'], [(k, a, b, 'yes' if a > b else 'no') for k, (a, b) in sep.items()])
check('EW4c (author follow-up) min / max / mean two-sided ratios: the reverse-complemented locus gives the SAME three values for every recurring break, while the left-only ratio changes for some breaks; the asymmetric POS- cell '
      'lies BELOW the cut 1.0 under left-only and under the two-sided minimum (lowest POS- under 1, only just above the highest NEG-), and far above it under the two-sided maximum and mean (lowest POS- above 2, NEG- under 0.5); nothing chooses a rule',
      inv_ok and nrev > 250 and left_changed > 0 and sep['left_only'][0] < 1.0 and sep['two_sided_min'][0] < 1.0 and sep['two_sided_max'][0] > 2.0 > 0.5 > sep['two_sided_max'][1]
      and sep['two_sided_mean'][0] > 2.0 > 0.5 > sep['two_sided_mean'][1] and all({'two_sided_ratio_min', 'two_sided_ratio_max', 'two_sided_ratio_mean'} <= set(r) for r in jb + rj) and len(jb) > 0,
      f'{nrev} breaks compared in both directions, two-sided equal: {inv_ok}; left-only changed for {left_changed}; {sep}')
# ---- author follow-up 2026-11-29: old schedule (sequential, cap 10,000) against new (499 draws + tail of mc_tail.py) on the same planted token strings
t6 = time.time(); S.rng.seed(77); cases = []
for i in range(8):                                                         # POS-: planted module token strings of the scan's own control (8-element module, 4 copies, losses and copy-number changes)
    x = S.pos_synthetic_tokens()
    if len(x) >= S.MINTOK: cases.append(('POS', x))
for i in range(100): x = S.pos_synthetic_tokens(); cases.append(('NEG', S.rng.sample(x, len(x))))      # NEG-: the same tokens in shuffled order
cmp6 = []
for kind, x in cases:
    sc = S.collinearity(x)[0]
    if sc <= -1e8: continue
    st_ = S.rng.getstate(); S.DRAWS_MODE = 'capped'; Pn, _, dn = S.seq_P(sc, lambda: S.collinearity(S.rng.sample(x, len(x)))[0]); info = dict(S.P_INFO)
    S.rng.setstate(st_); S.DRAWS_MODE = 'exhaustive'; Po, _, do = S.seq_P(sc, lambda: S.collinearity(S.rng.sample(x, len(x)))[0], nmax=2000 if kind == 'POS' else S.NMAXJ); S.DRAWS_MODE = 'capped'
    cmp6.append((kind, len(x), round(sc, 3), Po, do, Pn, info['emp'], info['how'], dn))
t6 = time.time() - t6
conc = {a: sum(1 for r in cmp6 if (r[3] <= a) == (r[5] <= a)) for a in (0.05, 0.03, 0.015)}; negP = [r[5] for r in cmp6 if r[0] == 'NEG']; cal = {a: sum(p <= a for p in negP) / len(negP) for a in (0.10, 0.05, 0.02, 0.01)}
posr = [r for r in cmp6 if r[0] == 'POS']
print(f'  schedules on {len(cmp6)} planted token strings ({len(posr)} POS-, {len(negP)} NEG-; {t6:.0f} s): decisions equal at alpha 0.05 / 0.03 / 0.015: ' + ' / '.join(f'{conc[a]}/{len(cmp6)}' for a in (0.05, 0.03, 0.015))
      + '; NEG- share with new P <= alpha: ' + ', '.join(f'{a}: {v:.3f}' for a, v in cal.items()) + '; POS- old P | new P (how): ' + '; '.join(f'{r[3]:.1e} | {r[5]:.1e} ({r[7].split("(")[0]})' for r in posr[:6]))
wres('SCHEDULE_old_vs_new_P.tsv', ['kind', 'tokens', 'collinearity', 'P_old_schedule', 'draws_old', 'P_new_schedule', 'P_new_empirical', 'P_new_how', 'draws_new'], cmp6)
wres('SCHEDULE_concordance_and_calibration.tsv', ['item', 'value', 'n'], [(f'decisions equal at alpha {a}', conc[a], len(cmp6)) for a in conc] + [(f'NEG- share with new P <= {a}', round(v, 4), len(negP)) for a, v in cal.items()])
check('P02 (author follow-up) old schedule against 499 draws + tail on the same planted token strings: at least 98 % of the decisions are the same at alpha 0.05, 0.03 and 0.015 (the range of the calibrated cuts; the counts are printed); the new P of the NEG- strings is calibrated '
      '(share with P <= alpha is not above alpha + 2 standard errors for alpha 0.10, 0.05, 0.02, 0.01); a tail P is never below its floor and never above the empirical P; the empirical P stands beside it in <G>_tests.tsv',
      all(conc[a] >= 0.98 * len(cmp6) for a in conc) and all(v <= a + 2 * (a * (1 - a) / len(negP)) ** 0.5 for a, v in cal.items()) and all(r[5] <= r[6] + 1e-12 and r[5] >= 0.01 / 500 - 1e-12 for r in cmp6) and len(posr) >= 5
      and all('P_joint_order_empirical' in r and 'P_order_empirical' in r for r in tst) and all(r['P_joint_order_empirical'] != '' for r in tst if r['P_joint_order'] != ''),
      f'concordance {conc} of {len(cmp6)}; NEG- calibration {cal}; {t6:.0f} s')
q = 'ACGTTGCATTGACCA' * 4
check('EW5a junction_candidate_id: one id for a sequence and its reverse complement, another for another sequence, no region ordinal in it; the 5 planted junction copies carry ids of that form and keep the ordinal junction_group beside them',
      S.junction_candidate_id('Tst', 'AC', q) == S.junction_candidate_id('Tst', 'AC', S.sq.rc(q)) != S.junction_candidate_id('Tst', 'AC', q[1:] + 'A') and all(r['junction_candidate_id'] == S.junction_candidate_id('Tst', 'AC', r['sequence']) and r['junction_group'] for r in a2),
      [r['junction_candidate_id'] for r in a2][:2])

# ------------------------------------------------------------------------------------------------ EW6: calibration draws
CAL = SO + '/calibration'; NT = CAL + '/neg_tests_Tst.tsv'
rc1, o1 = run([CODE + '/c4_calibrate.py', 'Tst'], C4_WORKERS='1'); m1 = md5f(NT); neg = rd(NT)
rc2, o2 = run([CODE + '/c4_calibrate.py', 'Tst', '--fresh'], C4_WORKERS='2'); m2 = md5f(NT)
rc3, o3 = run([CODE + '/c4_calibrate.py', 'Tst', '--fresh'], C4_WORKERS='1', C4_STOP_AFTER='1'); gone = md5f(NT)
rc4, o4 = run([CODE + '/c4_calibrate.py', 'Tst'], C4_WORKERS='2'); m4 = md5f(NT)
prov = json.load(open(NT + '.provenance.json', encoding='utf-8')) if os.path.exists(NT + '.provenance.json') else {}
check('EW6a c4_calibrate: 1 worker = 2 workers = killed after 1 unit and resumed, byte for byte; every row carries its seed key, the seed = checkpoint.seed_of(key, base seed) and the versioned rule; provenance file with seed, generator, '
      'schedule and input md5',
      rc1 == 0 and rc2 == 0 and rc3 == 9 and rc4 == 0 and m1 == m2 == m4 != 'absent' and 'stopped after 1 saved units' in o3 and 'resuming: 1 units already saved' in o4 and neg
      and all(r['seed_key'] == f"Tst|{r['motif']}|{r['replicate']}" and int(r['seed_value']) == CK.seed_of(r['seed_key'], 20261121) and r['seed_algo'].startswith('md5(') for r in neg)
      and prov.get('base_seed') == 20261121 and prov.get('draws_mode') == 'capped' and prov.get('inputs', {}).get('interruptions') == md5f(SO + '/Tst_interruptions.tsv') and 'MT19937' in prov.get('seed_algo', ''),
      (o1 + o2 + o3 + o4)[-500:] if (rc1 or rc2 or rc4 or rc3 != 9) else f'{len(neg)} NEG- tests in {len({r["seed_key"] for r in neg})} units; md5 equal {m1 == m2 == m4}')
rcp, op = run([CODE + '/c4_calibrate.py', 'pos'], C4_WORKERS='2'); posr = rd(CAL + '/pos_tests.tsv')
shutil.copy2(NT, CAL + '/neg_tests_Tst_noprov.tsv')                                                                    # a table copied in, without provenance
shutil.copy2(NT, CAL + '/neg_tests_Tst_dup.tsv'); shutil.copy2(NT + '.provenance.json', CAL + '/neg_tests_Tst_dup.tsv.provenance.json')      # the same base seed again
shutil.copy2(NT, CAL + '/neg_tests_Tst_stale.tsv'); d = dict(prov, base_seed=99, inputs=dict(prov.get('inputs', {}), interruptions='0' * 32)); json.dump(d, open(CAL + '/neg_tests_Tst_stale.tsv.provenance.json', 'w', encoding='utf-8'))
shutil.copy2(NT, CAL + '/neg_tests_Tstx.tsv')                                                                          # a genome whose name starts the same
rcs, os_ = run([CODE + '/c4_calib_summary.py']); used = {r['file']: (r['decision'], r['reason']) for r in rd(CAL + '/neg_files_used.tsv')}
check('EW6b c4_calib_summary pools only the table of this run: without provenance = refused; changed inputs = refused as stale; same base seed = refused as duplicate; the file of genome Tstx is not a candidate of genome Tst',
      rcs == 0 and used.get('neg_tests_Tst.tsv', ('',))[0] == 'pooled' and used.get('neg_tests_Tst_noprov.tsv', ('', ''))[0] == 'refused' and 'no provenance' in used['neg_tests_Tst_noprov.tsv'][1]
      and used.get('neg_tests_Tst_dup.tsv', ('', ''))[0] == 'refused' and 'duplicate' in used['neg_tests_Tst_dup.tsv'][1] and used.get('neg_tests_Tst_stale.tsv', ('', ''))[0] == 'refused' and 'stale' in used['neg_tests_Tst_stale.tsv'][1]
      and 'neg_tests_Tstx.tsv' not in used, os_[-500:] if rcs else used)
# ------------------------------------------------------------------------------------------------ EW7: axes apart
axv = rd(CAL + '/axis_validation.tsv'); rul = rd(CAL + '/rule_comparison.tsv'); pw = rd(CAL + '/power.tsv')
print('  EW7 per-axis power on the planted modules (fixture, calibrated on the NEG- runs of the synthetic genome): ' + '; '.join(f"{r['module_copies']} copies: order {r['power_order']}, variant {r['power_variant']}, both {r['power_both']}" for r in pw))
check('EW7a each axis alone: axis_validation.tsv has, for order and for variant_position, one POS- cell per planted copy number (3 / 4 / 6) and the NEG- of the genome, with the per-cell verdict; rule_comparison.tsv puts four rules side by side on '
      'the same POS- and NEG- sets; power.tsv has per-axis columns',
      rcp == 0 and len(posr) == 60 and {r['axis'] for r in axv} == {'order', 'variant_position'} and sum(1 for r in axv if r['kind'] == 'POS') == 6 and sum(1 for r in axv if r['kind'] == 'NEG') == 2
      and all(r['axis_validation'] in ('VALIDATED', 'FAILED_VALIDATION', 'PROVISIONAL') for r in axv) and len({r['rule'] for r in rul}) == 4 and all('power_order' in r and 'power_variant' in r and 'power_order_or_variant' in r for r in pw) and pw,
      (op + os_)[-400:] if rcp or rcs else [(r['axis'], r['cell'], r['called'], r['n'], r['axis_validation']) for r in axv])
rcc, oc = run([CODE + '/c4_catalogue.py']); cat = rd(SO + '/catalogue/catalogue_all.tsv'); yn = lambda r, c: r[c] == 'yes'
def rule(r): return 'CONFIRMED' if yn(r, 'order_pass') and yn(r, 'variant_pass') and yn(r, 'stable') and yn(r, 'guided_agree') else None
real = {(r['motif'], r['block']): r for r in rd(CAL + '/real_calibrated.tsv')}
okst = all(r[c] in ESV for r in cat for c in ('order_status', 'variant_position_status', 'stability_status', 'guided_status'))
notest = [r for r in cat if real.get((r['motif'], r['block']), {}).get('P_variant', '') == '']
axval = {r['axis']: r['axis_validation'] for r in axv}
check('EW7b catalogue: the class rule is unchanged (no block CONFIRMED without all four yes); the four axis columns use the evidence vocabulary; a block without a variant-position P is NOT_TESTED on that axis (its yes / no column still says no); '
      'stability and guided are NOT_TESTED when those stages did not run; an axis is SUPPORTED only when it is VALIDATED alone',
      rcc == 0 and cat and okst and all((r['class'] == 'CONFIRMED') == (rule(r) == 'CONFIRMED') for r in cat) and all(r['variant_position_status'] == 'NOT_TESTED' and r['variant_pass'] == 'no' for r in notest)
      and all(r['stability_status'] == 'NOT_TESTED' and r['guided_status'] == 'NOT_TESTED' for r in cat) and all(r['order_status'] != 'SUPPORTED' or axval.get('order') == 'VALIDATED' for r in cat)
      and all('unchanged' in r['class_rule'] for r in cat) and os.path.exists(SO + '/catalogue/axis_counts.tsv'),
      oc[-400:] if rcc else f"{len(cat)} compound blocks; classes {dict(collections.Counter(r['class'] for r in cat))}; order {dict(collections.Counter(r['order_status'] for r in cat))}; variant {dict(collections.Counter(r['variant_position_status'] for r in cat))}")
# round F1d (2026-11-29): the fitted tail P is not conservative; the writers say where it decides and cap the status (the real stages on the planted fixture)
TK_ = ('', 'empirical', 'empirical_unresolved'); realr = list(real.values()); negr = rd(NT); posr2 = rd(CAL + '/pos_tests.tsv')
kinds = collections.Counter((ax, 'exp_tail' if r[ax + '_P_kind'].startswith('exp_tail') else r[ax + '_P_kind'] or 'no_test', r[ax + '_tail_decides']) for r in realr for ax in ('order', 'variant'))
okk = all((r[p] == '') == (r[ax + '_tail_decides'] == 'no_test') and (r[p] == '' or (r[ax + '_P_kind'] != '' and r['P_' + ax + '_empirical'] != '' and r[ax + '_pass_empirical_only'] in ('yes', 'no')))
          for r in realr for ax, p in (('order', 'P_order'), ('variant', 'P_variant')))
okd = all((r[ax + '_tail_decides'] == 'yes') == (r[ax + '_pass'] != r[ax + '_pass_empirical_only']) for r in realr for ax in ('order', 'variant') if r[ax + '_tail_decides'] in ('yes', 'no'))
okc = all(not (ax in r['tail_P_decides'].replace('unknown:', '').split(';')) or (r[ax + '_status'] != 'SUPPORTED' and r['promoted_class'] == 'NOT_PROMOTED') for r in cat for ax in ('order', 'variant_position'))
axe = {r['axis']: r['axis_validation_empirical_only'] for r in axv}
check('F1d tail P on the real stages: NEG- and POS- tables carry the empirical P and the kind of BOTH tests; every real test with a P has its kind, its empirical P and the call under the empirical P alone (cut recomputed on the empirical '
      'NEG- P); tail_decides = yes exactly where the two calls differ; no catalogue axis is SUPPORTED where the tail decides or where the axis does not validate on empirical P alone, and such a block is NOT_PROMOTED; '
      'class and the yes / no columns are those of the rule (EW7b)',
      all('P_joint_variant_empirical' in r and 'P_joint_variant_how' in r for r in negr + posr2) and all((r['P_joint_variant'] == '') == (r['P_joint_variant_empirical'] == '') for r in negr + posr2) and realr and okk and okd and okc
      and all(r[ax + '_status'] != 'SUPPORTED' or axe.get(ax) == 'VALIDATED' for r in cat for ax in ('order', 'variant_position')) and all(r['called_empirical_only'] != '' for r in axv)
      and all(r['class_empirical_only'] in ('CONFIRMED', 'CANDIDATE', 'UNRESOLVED') for r in cat),
      f"real tests by (axis, kind, tail decides): {dict(kinds)}; axis validation of record {axval} / on empirical P alone {axe}; catalogue tail_P_decides {dict(collections.Counter(r['tail_P_decides'] for r in cat))}; "
      f"class vs class_empirical_only differ in {sum(1 for r in cat if r['class'] != r['class_empirical_only'])} of {len(cat)} blocks")
# ------------------------------------------------------------------------------------------------ EW5b / EW8: library and measures
EL = TMP + '/epath/library'
rcl, ol = run([CODE + '/e_library.py', '--genomes', 'Tst', '--compounds', SO, '--fork-root', TMP + '/fork', '--out', EL, '--version', 'test'])
jc = rd(EL + '/E_junction_candidates.tsv'); jg = rd(EL + '/E_junction_groups.tsv'); lib = rd(EL + '/E_library.tsv')
g2 = collections.Counter(r['junction_homology_group'] for r in jc if pos[3] <= int(r['start0']) < pos[4]); gm = [r for r in jg if r['motif'] == 'A']
head = [l for l in open(EL + '/E_junction_groups.tsv', encoding='utf-8') if l.startswith('#')] if rcl == 0 else []
check('EW5b junction candidates beside the library: the 5 planted junction copies are ONE homology group (5 occurrences, all accepted); the monomer bodies form groups whose occurrences are all rejected by the guard; every row UNRESOLVED and '
      'in_E_library = no; the E library has no junction entry; ids = the stable id of the scan; the NEG- line (shuffled junctions) is in the header',
      rcl == 0 and len(g2) == 1 and list(g2.values()) == [5] and next(r for r in jg if r['junction_homology_group'] == list(g2)[0])['occurrences_accepted_by_guard'] == '5' and gm and all(r['occurrences_accepted_by_guard'] == '0' for r in gm)
      and all(r['evidence_status'] == 'UNRESOLVED' and r['in_E_library'] == 'no' and r['record_type'] == 'JUNCTION_HOMOLOGY_GROUP' for r in jg) and all(r['record_type'] == 'JUNCTION_CANDIDATE' and r['junction_candidate_id'].startswith('Tst_J_') for r in jc)
      and {r['entry_type'] for r in lib} <= {'primitive_motif', 'E_element', 'compound_module'} and len(jc) == len(jb) + len(rj) and any('NEG-' in l for l in head),
      ol[-400:] if rcl else f'{len(jc)} candidates in {len(jg)} groups; planted junction group {dict(g2)}; monomer-body groups {[(r["occurrences"], r["loci"]) for r in gm][:3]}')
un = rd(EL + '/E_units.tsv'); libid = {r['library_id']: r for r in lib}; pcp = open(EL + '/E_copy_parent_copies.tsv', encoding='utf-8').read().split('\n') if os.path.exists(EL + '/E_copy_parent_copies.tsv') else []
check('XS units (lanes F2 + F9): E_units.tsv has one row per library entry with entity_class E on every row, original_id = library_id, rank = entry type, parent (module -> its E element, E element -> its primitive motif entry, both present in the '
      'table) and the sequence; E_copy_parent_copies.tsv is written (header only here: the fixture has no step-03 copies table, said in the sources)',
      rcl == 0 and len(un) == len(lib) and {r['entity_class'] for r in un} == {'E'} and all(r['original_id'] in libid and r['rank'] == libid[r['original_id']]['entry_type'] and r['sequence'] == libid[r['original_id']]['sequence'] for r in un)
      and all(r['parent'] in libid for r in un if r['rank'] != 'primitive_motif') and all(libid[r['parent']]['entry_type'] == ('E_element' if r['rank'] == 'compound_module' else 'primitive_motif') for r in un if r['rank'] != 'primitive_motif')
      and any(r['rank'] == 'E_element' for r in un) and sum(1 for l in pcp if l and not l.startswith('#')) == 1 and pcp[1].startswith('genome\tfeature_kind\tfeature_id'),
      ol[-300:] if rcl else dict(collections.Counter(r['rank'] for r in un)))
rcm, om = run([CODE + '/e_measures.py', '--genomes', 'Tst', '--compounds', SO, '--elib', EL, '--reps', '2', '--grid-reps', '0', '--axes-reps', '0'])
bm = rd(EL + '/E_measures_block.tsv'); catk = {(r['motif'], r['block']): r for r in cat}
check('EW8a e_measures: module recurrence (tract length free), periodicity and E recurrence each with a status; the order / variant-position statuses of the block stand in their own columns, equal to the catalogue (NOT_TESTED for a block '
      'outside it); no status of the unit is derived from them',
      rcm == 0 and bm and all(r['module_recurrence_status'] in ESV and r['module_periodicity_status'] in ESV and r['e_recurrence_status'] in ESV and r['block_order_status'] in ESV and r['block_variant_position_status'] in ESV for r in bm)
      and all(r['block_order_status'] == catk[(r['motif'], r['block'])]['order_status'] for r in bm if (r['motif'], r['block']) in catk) and any((r['motif'], r['block']) in catk for r in bm),
      om[-400:] if rcm else f"{len(bm)} block x element units; module recurrence {dict(collections.Counter(r['module_recurrence_status'] for r in bm))}")
ax = rd(EL + '/E_module_axes.tsv'); axk = {(r['motif'], r['block']): r for r in ax}
five = ('order_status', 'variant_position_status', 'e_recurrence_status', 'module_recurrence_status', 'reconstruction_reliability_status')
check('EW7c one evidence table per module (E_module_axes.tsv) on the planted fixture: every catalogue block has a row; the five axis statuses are in the vocabulary; the rule IN FORCE recomputed from the columns of the table gives the '
      'same class as the catalogue for every block (identical calls), the OR column is only reported; the order axis ran through module_order on the block tokens',
      rcm == 0 and ax and all(k in axk for k in catk) and all(r[c] in ESV for r in ax for c in five) and all(axk[k]['class_rule_in_force'] == catk[k]['class'] and axk[k]['rule_in_force_equals_catalogue'] == 'yes' for k in catk)
      and all(axk[k]['class_or_rule_reported'] in ('CONFIRMED', 'CANDIDATE', 'UNRESOLVED') for k in catk) and any(int(r['order_tokens']) > 0 for r in ax) and all(r['order_method'] == 'order.self_alignment' for r in ax),
      om[-400:] if rcm else f"{len(ax)} modules; classes by the rule in force {dict(collections.Counter(r['class_rule_in_force'] for r in ax))}; OR rule would change {sum(1 for r in ax if r['or_rule_would_change_class'] == 'yes')}; "
      f"order axis {dict(collections.Counter(r['order_status'] for r in ax))}")

bad = [n for n, ok in RES if not ok]
print(f'\n{len(RES) - len(bad)} of {len(RES)} tests passed in {time.time() - T0:.0f} s' + (f'; FAILED: {bad}' if bad else '') + (f'; folder kept: {TMP}' if KEEP else ''))
if not KEEP: shutil.rmtree(TMP, ignore_errors=True)
sys.exit(1 if bad else 0)
