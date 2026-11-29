#!/usr/bin/env python3
"""tests/test_profile_anchors.py (SatChain v5.0; 2026-11-30, lane WIRING): code/profile_anchors.py (decision PR3: the producer of the
phase-anchor table) on planted units with KNOWN ANSWERS, read back through the consumer's own code (sat_profiles.read_anchors,
class_strand / anchored_phase). Synthetic fixture: it shows the rule and the table contract, it validates nothing on real arrays.
Fixture genome Syn: family famP, unit 24 bp = random sequence with ONE (CA)4 tract; famQ, unit 24 bp with one (AT)4 tract (motif equal
to its reverse complement); famR, unit 120 bp (outside the 10-49 bp range). Copies of famP: rotations that keep the tract and 3 bp on
both sides, half of them on the minus strand of the genome, half of those stored reverse-complemented (column reverse_complemented).
  POS- A01 scan functions: tracts on both strands; a tract over the origin of the circular unit is one tract; symmetric motifs
  POS- A02 build: two anchors (left, right) per eligible copy; through the consumer every copy is junction_anchored at the planted
           rotation with concordant sides; nothing else is anchored
  NEG- A03 no anchor, each with its reason: symmetric motif, tract over the copy border, copy missing, tract not where the link says
           (shuffled copy), tract longer than in the unit, tract in another context; a unit outside the range is out of scope
  NEG- A04 absent link table / copy table / definitions, or a missing column: exit 2 and no table
  NEG- A05 a link table with no usable link: header-only anchor table + the NOTE row of the summary (stated, not silent)
  POS- A06 planted controls (Targeted 8): no NEG- category above 0.05 false certainty; every POS- cell with whole-tract copies
           >= 0.80; the 10-bp cell is reported untested (PROVISIONAL), never VALIDATED
  POS- A07 --validation writes method_validation per anchor (stratum of the unit length); an absent validation table stops the build
usage: python -B -P -X utf8 tests/test_profile_anchors.py [--keep]"""
import csv, os, random, shutil, subprocess, sys, tempfile, time
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.join(os.path.dirname(HERE), 'code'); sys.path.insert(0, CODE)
T0 = time.time(); TMP = tempfile.mkdtemp(prefix='satchain_test_anchors_').replace('\\', '/'); KEEP = '--keep' in sys.argv
PY = [sys.executable, '-B', '-P', '-X', 'utf8']; RES = []; TAB = '\t'
import profile_anchors as PA, sat_profiles as SP
P = dict(PA.DEFAULTS)


def check(name, ok, text=''):
    RES.append((name, bool(ok))); print(('PASS  ' if ok else 'FAIL  ') + name + (' | ' + text if text else ''), flush=True)


def wr(path, cols, rows, comments=()):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w', encoding='utf-8', newline='\n') as fh:
        for c in comments: fh.write('# ' + c + '\n')
        fh.write(TAB.join(cols) + '\n')
        for r in rows: fh.write(TAB.join(str(x) for x in r) + '\n')


def rd(path):
    with open(path, encoding='utf-8') as fh: return list(csv.DictReader((l for l in fh if not l.startswith('#')), delimiter=TAB))


# ---- A01
r1 = PA.tract_runs('GGTCACACACATTTGTGTGTGAA', 'CA', 6); st, ut = PA.unit_tracts('ACACGGTTGGATCCTTAGGCTCAC', 'CA', 6)
check('POS- A01 tract scan: both strands, circular tract across the origin, symmetric motifs', r1 == [(3, 11, '+'), (13, 21, '-')] and st == 'ok' and ut == [(21, 4, '+', 7)] and PA.unit_tracts('CACACACACA', 'CA', 6)[0] == 'whole'
      and PA.strand_symmetric('AT') and PA.strand_symmetric('CG') and not PA.strand_symmetric('CA') and not PA.strand_symmetric('A'), f'{r1} {st} {ut}')

# ---- fixture
rng = random.Random(11)
def unit_with(m, L, t):
    x = PA._rand(rng, L - t, 'CA', P)
    while PA.tract_runs(x + x, 'AT', 2): x = PA._rand(rng, L - t, 'CA', P)
    pos = rng.randrange(4, L - t - 4); return x[:pos] + (m * t)[:t] + x[pos:]
UP = unit_with('CA', 24, 8); UQ = unit_with('AT', 24, 8); UR = ''.join(rng.choice('ACGT') for _ in range(120))
LK = ['genome', 'feature_kind', 'feature_id', 'chrom', 'feature_start0', 'feature_end', 'set', 'array_id', 'monomer_id', 'monomer_class', 'copy_start0', 'copy_end', 'copy_strand', 'copy_unit_bp', 'overlap_bp', 'feature_inside_copy',
      'feature_start_offset_in_copy', 'feature_end_offset_in_copy']
CC = ['array_id', 'monomer_class', 'monomer_id', 'chrom', 'strand', 'strand_status', 'reverse_complemented', 'complete_or_truncated', 'sequence']
copies = {'existing': [], 'new': []}; links = []; truth = {}; expect = {}


def add(mid, fam_unit, m, st='existing', arr='A1', cls='C1', r=None, minus=False, stored_rc=False, mutate=None, link=True, inside='yes', unit_bp=24, in_table=True):
    """a copy = rotation r of the unit; genome strand = the unit strand or its reverse complement; stored as the genome strand or its reverse complement"""
    L = len(fam_unit); t0 = fam_unit.find((m * 8)[:8]); r = rng.choice([x for x in range(L) if 3 <= (t0 - x) % L <= L - 8 - 3]) if r is None else r
    s = fam_unit[r:] + fam_unit[:r]
    if mutate: s = mutate(s)
    g = PA.rc(s) if minus else s; stored = PA.rc(g) if stored_rc else g
    runs = PA.tract_runs(g, m, 6); fs, fe = (max(runs, key=lambda x: x[1] - x[0])[:2] if runs else (0, 8))
    if in_table: copies[st].append((arr, cls, mid, 'c1', '-' if minus else '+', 'resolved', 1 if stored_rc else 0, 'complete', stored))
    if link: links.append(('Syn', 'exact_tract', f'Syn_T_c1_{1000 + len(links) * 100}_{1008 + len(links) * 100}_{m}', 'c1', 0, 0, st, arr, mid, cls, 0, len(g), '-' if minus else '+', unit_bp, fe - fs, inside, fs, fe))
    truth[f'{st}|{mid}'] = ((L - r) % L, stored, arr, cls)


# step 03 stores the copies of one class on one strand of the class consensus. Class C1: stored on the strand of the family representative
# (a minus-strand copy is stored reverse-complemented); class C1b: stored on the other strand (both ways of getting there)
for i in range(12):
    st = 'existing' if i % 2 else 'new'; expect[f'{st}|P{i:02d}'] = 'anchor'
    if i < 6: add(f'P{i:02d}', UP, 'CA', st=st, minus=bool(i % 2), stored_rc=bool(i % 2))
    else: add(f'P{i:02d}', UP, 'CA', st=st, arr='A1b', cls='C1b', minus=bool(i % 2), stored_rc=not i % 2)
add('Q01', UQ, 'AT', arr='A2', cls='C2'); expect['existing|Q01'] = 'motif_strand_symmetric'
add('P20', UP, 'CA', inside='no'); expect['existing|P20'] = 'tract_not_inside_copy'
add('P21', UP, 'CA', in_table=False); expect['existing|P21'] = 'copy_not_in_copy_tables'
add('P22', UP, 'CA', mutate=lambda s: ''.join(random.Random(5).sample(s, len(s))).replace('CACACA', 'CTCTCA').replace('TGTGTG', 'TCTCTG')); expect['existing|P22'] = 'tract_not_found_in_stored_copy'
t0 = UP.find('CACACACA')
add('P23', UP, 'CA', r=(t0 + 14) % 24, mutate=lambda s: s.replace('CACACACA' + s[s.find('CACACACA') + 8:s.find('CACACACA') + 10], 'CACACACACA')); expect['existing|P23'] = 'tract_length_differs_from_unit'
def moved(s):
    i = s.find('CACACACA'); rest = s[:i] + s[i + 8:]
    for j in range(3, len(rest) - 2):
        new = rest[:j] + 'CACACACA' + rest[j:]
        if abs(j - i) >= 4 and [e - b for b, e, _ in PA.tract_runs(new, 'CA', 6)] == [8]: return new
    raise SystemExit('fixture: no place to move the tract')
add('P24', UP, 'CA', r=(t0 + 14) % 24, mutate=moved); expect['existing|P24'] = 'junction_flank_differs'
add('R01', UR, 'CA', arr='A3', cls='C3', r=0, unit_bp=120, link=True); expect['existing|R01'] = 'out_of_scope'
D = f'{TMP}/defs'
wr(f'{D}/classes_families.tsv', ['array_id', 'monomer_class', 'family'], [('A1', 'C1', 'famP'), ('A1b', 'C1b', 'famP'), ('A2', 'C2', 'famQ'), ('A3', 'C3', 'famR')])
os.makedirs(D, exist_ok=True); open(f'{D}/family_representatives.fa', 'w', newline='\n').write(f'>famP\n{UP}\n>famQ\n{UQ}\n>famR\n{UR}\n')
for st in copies: wr(f'{TMP}/{st}/03_monomer_copies.tsv', CC, copies[st])
wr(f'{TMP}/links.tsv', LK, links, ['e_tract_parent_copies.tsv (fixture)'])


def build(out, links_=f'{TMP}/links.tsv', ex=f'{TMP}/existing/03_monomer_copies.tsv', nw=f'{TMP}/new/03_monomer_copies.tsv', defs=D, *extra):
    return subprocess.run(PY + [f'{CODE}/profile_anchors.py', 'build', '--genome', 'Syn', '--links', links_, '--copies-files', ex, nw, '--defs', defs, '--out', out] + list(extra), capture_output=True, text=True)


# ---- A02
p = build(f'{TMP}/o/anchors_Syn.tsv'); A = rd(f'{TMP}/o/anchors_Syn.tsv') if p.returncode == 0 else []
by = {}
for r in A: by.setdefault(f"{r['set']}|{r['monomer_id']}", []).append(r)
want = {k for k, v in expect.items() if v == 'anchor'}; okc = 0; msg = ''
if p.returncode == 0:
    anc = SP.read_anchors(f'{TMP}/o/anchors_Syn.tsv'); sample = [(k, truth[k][2], 'c1', truth[k][3], k.split('|')[0], truth[k][1]) for k in sorted(want)]
    for c, al in zip(sample, SP.class_strand(UP, sample, anc)):
        good = al['phase']['phase_source'] == 'junction_anchored' and al['rot'] == truth[c[0]][0] and al['phase']['left_right_concordance'] == 'concordant'; okc += good
        if not good: msg += f" {c[0]}: {al['phase']['phase_source']} rot {al['rot']} planted {truth[c[0]][0]}"
check('POS- A02 two anchors per eligible copy; the consumer anchors every one at the planted rotation, sides concordant', p.returncode == 0 and set(by) == want and all(len(v) == 2 and {x['side'] for x in v} == {'left', 'right'} for v in by.values())
      and okc == len(want) and all(r['anchor_type'] == 'junction' and r['unit_id'] == 'famP' for r in A), (p.stderr.strip()[-200:] or f'{okc}/{len(want)} copies{msg}; anchored set {sorted(set(by) ^ want)}'))
# ---- A03
R = {f"{r['set']}|{r['monomer_id']}": r['reason'] for r in rd(f'{TMP}/o/anchors_Syn_rejected.tsv')} if p.returncode == 0 else {}
S = {r['item']: r['n'] for r in rd(f'{TMP}/o/anchors_Syn_summary.tsv')} if p.returncode == 0 else {}
exp3 = {k: v for k, v in expect.items() if v not in ('anchor', 'out_of_scope')}
check('NEG- A03 every other link is rejected with its reason; the 120-bp unit is out of scope and counted', R == exp3 and S.get('links_unit_outside_range') == '1' and S.get('links_read') == str(len(links)) and S.get('anchors') == str(2 * len(want)),
      str({k: (R.get(k), v) for k, v in exp3.items() if R.get(k) != v}) + f' {S}')
# ---- A04
wr(f'{TMP}/links_bad.tsv', [c for c in LK if c != 'feature_inside_copy'], [])
ps = [build(f'{TMP}/x/a.tsv', links_=f'{TMP}/nope.tsv'), build(f'{TMP}/x/a.tsv', nw=f'{TMP}/nope.tsv'), build(f'{TMP}/x/a.tsv', defs=f'{TMP}/nodefs'), build(f'{TMP}/x/a.tsv', links_=f'{TMP}/links_bad.tsv')]
check('NEG- A04 absent input or missing column: exit 2, no table', all(q.returncode == 2 for q in ps) and all('Nothing was written' in q.stderr for q in ps) and not os.path.exists(f'{TMP}/x/a.tsv'), ' / '.join(q.stderr.strip()[-90:] for q in ps))
# ---- A05
wr(f'{TMP}/links_none.tsv', LK, [l for l in links if l[8] in ('Q01', 'P20')]); p5 = build(f'{TMP}/z/a.tsv', links_=f'{TMP}/links_none.tsv')
S5 = rd(f'{TMP}/z/a_summary.tsv') if p5.returncode == 0 else []
check('NEG- A05 no usable link: header-only table and a NOTE row (a stated result)', p5.returncode == 0 and rd(f'{TMP}/z/a.tsv') == [] and any(r['item'] == 'NOTE' and 'no anchor was written' in r['note'] for r in S5) and len(rd(f'{TMP}/z/a_rejected.tsv')) == 2)
# ---- A06
t6 = time.time(); p6 = subprocess.run(PY + [f'{CODE}/profile_anchors.py', 'controls', '--dest', f'{TMP}/ctl'], capture_output=True, text=True); s6 = time.time() - t6
C = rd(f'{TMP}/ctl/profile_anchors_controls.tsv') if p6.returncode == 0 else []; V = {r['scope']: r for r in rd(f'{TMP}/ctl/profile_anchors_validation.tsv')} if p6.returncode == 0 else {}
neg = max((float(r['false_certainty_share']) for r in C), default=1); pos = [r for r in C if r['control'].startswith('POS-') and int(r['copies_tract_inside']) > 0]
low = [(r['control'], r['unit_bp'], r['correct_phase_share']) for r in pos if float(r['correct_phase_share']) < 0.80]
print('      cells: ' + '; '.join(f"{r['control']} {r['unit_bp']} bp: {r['copies_anchored_at_planted_phase']}/{r['copies_tract_inside']} of {r['copies']}" for r in C if r['control'].startswith('POS-')))
print('      validation: ' + '; '.join(f"{k} {v['method_validation']}" for k, v in V.items()))
check('POS- A06 controls: false certainty <= 0.05 in every cell (max %.4f); POS- cells with whole-tract copies >= 0.80; the 10-bp cell untested, not VALIDATED' % neg, p6.returncode == 0 and len(C) == 48 and neg <= 0.05 and not low
      and V.get('unit_bp=10', {}).get('method_validation') == 'PROVISIONAL' and V.get('unit_bp=12', {}).get('method_validation') == 'PROVISIONAL' and 'FAILED_VALIDATION' not in {v['method_validation'] for v in V.values()}
      and V['unit_bp=24']['method_validation'] == 'VALIDATED', f'{s6:.0f} s; low {low}; {p6.stderr.strip()[-200:]}')
print('      false certainty by cell (> 0 only): ' + ('; '.join(f"{r['control']} {r['unit_bp']} bp {r['copies_falsely_certain']}/{r['copies']}" for r in C if int(r['copies_falsely_certain'])) or 'none'))
# ---- A07
p7 = build(f'{TMP}/v/a.tsv', f'{TMP}/links.tsv', f'{TMP}/existing/03_monomer_copies.tsv', f'{TMP}/new/03_monomer_copies.tsv', D, '--validation', f'{TMP}/ctl/profile_anchors_validation.tsv')
p8 = build(f'{TMP}/w/a.tsv', f'{TMP}/links.tsv', f'{TMP}/existing/03_monomer_copies.tsv', f'{TMP}/new/03_monomer_copies.tsv', D, '--validation', f'{TMP}/nope.tsv')
mv = {r['method_validation'] for r in rd(f'{TMP}/v/a.tsv')} if p7.returncode == 0 else set()
check('POS- A07 method_validation per anchor from the controls (24-bp stratum); absent validation table stops', mv == {V.get('unit_bp=24', {}).get('method_validation')} and p8.returncode == 2 and not os.path.exists(f'{TMP}/w/a.tsv'), f'{mv} {p8.stderr.strip()[-120:]}')

bad = [n for n, o in RES if not o]
print(f'\n{len(RES) - len(bad)} of {len(RES)} checks passed in {time.time() - T0:.1f} s' + (f'; FAILED: {bad}' if bad else ''))
if not KEEP: shutil.rmtree(TMP, ignore_errors=True)
sys.exit(1 if bad else 0)
