"""test_n_seqres.py (2026-12-18): stage n03_seqres on SYNTHETIC data with PLANTED TRUTH. No genome of the project is read.
sections (--only align,kmer,window,pattern,e2e; default all)
  align    planted substitutions, insertions, deletions with type and position; ties: an edit inside a homopolymer is movable, a unique one is
           not; the tie count equals an exhaustive enumeration of all optimal paths on random pairs; event fixed flags equal the enumeration
  kmer     one change in 20 bp at position 15 (the author's example): positional windows by closed form; a shifted copy keeps shared k-mers but
           loses positional ones; shared k-mers equal the KWeave engine (nkmer.core.forward_kmers) when that tree is on the disk
  window   a constant phase offset gives a listed change under the fixed scan pad and none under the modal flank (the E117 25A>- case); a planted
           junction change, element insertion (hidden from the scan) and cut-only copy get their class; element range DP = edlib distance
  pattern  each label of the pattern rule on a planted entry; < 10 copies = not assessed
  e2e      the stage CLI on a mini run tree: closure, every planted Q01 class, cause of < 80 %, resume reuses the parts, NEG- a shifted copy FAILS
usage: python -B -P -X utf8 tests/test_n_seqres.py [--only align]"""
import argparse, collections, gzip, json, os, random, shutil, subprocess, sys, tempfile, time
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.join(os.path.dirname(HERE), 'code'); sys.path.insert(0, CODE)
import edlib
from n_series.common import rc, read_tsv, write_tsv
from n_series import n03_seqres as S

ap = argparse.ArgumentParser(); ap.add_argument('--only', default=''); A = ap.parse_args(); ONLY = {x for x in A.only.split(',') if x}; T0 = time.time(); RES = []
def want(s): return not ONLY or s in ONLY
def check(name, ok, detail=''): RES.append(bool(ok)); print(('PASS  ' if ok else 'FAIL  ') + name + (f'   [{detail}]' if not ok else ''), flush=True)
def rand(r, n): return ''.join(r.choice('ACGT') for _ in range(n))
REF = 'GATTCAGCTTGACCATGCGA'          # 20 bp


def all_paths(q, t):
    """every optimal global alignment by enumeration -> list of sets of changes (type, position, index in q)"""
    ed = edlib.align(q, t, mode='NW')['editDistance']; out = []
    def go(i, j, c, ev):
        if c + abs((len(q) - i) - (len(t) - j)) > ed: return
        if i == len(q) and j == len(t): out.append(frozenset(ev)); return
        if i < len(q) and j < len(t): go(i + 1, j + 1, c + (q[i] != t[j]), ev + ([('sub', j + 1, i)] if q[i] != t[j] else []))
        if i < len(q): go(i + 1, j, c + 1, ev + [('ins', j, i)])
        if j < len(t): go(i, j + 1, c + 1, ev + [('del', j + 1, i)])
    go(0, 0, 0, []); return out


if want('align'):
    q = REF[:4] + 'T' + REF[5:]; d, ev, _ = S.nw_events(q, REF); check('align: planted substitution C5T', [e[:4] for e in ev] == [('sub', 5, 'C', 'T')] and (d['identical'], d['substitutions'], d['insertions'], d['deletions'], d['longest_identical']) == (19, 1, 0, 0, 15), (d, ev))
    q = REF[:7] + 'A' + REF[7:]; d, ev, _ = S.nw_events(q, REF); check('align: planted insertion of A after position 7', [e[:4] for e in ev] == [('ins', 7, '-', 'A')] and d['alignment_columns'] == 21, ev)
    q = REF[:11] + REF[12:]; d, ev, _ = S.nw_events(q, REF); check('align: planted deletion of position 12', [e[:4] for e in ev] == [('del', 12, REF[11], '-')] and d['deletions'] == 1, ev)
    n, f = S.tie_analysis(*(lambda q: (q, REF, S.nw_events(q, REF)[1]))(REF[:4] + 'T' + REF[5:])); check('align: a lone substitution has one optimal path', (n, f) == (1, [1]), (n, f))
    q, t = 'GACCGT', 'GACCCGT'; n, f = S.tie_analysis(q, t, S.nw_events(q, t)[1]); check('align: a base lost from a run of three can be placed at 3 positions (3 paths, not fixed)', (n, f) == (3, [0]), (n, f))
    r = random.Random(5); bad = 0; nt = 0
    for _ in range(400):
        t = ''.join(r.choice('AC') if r.random() < .6 else r.choice('ACGT') for _ in range(r.randint(3, 7))); q = ''.join(r.choice('AC') if r.random() < .6 else r.choice('ACGT') for _ in range(r.randint(3, 7)))
        P = all_paths(q, t); ev = S.nw_events(q, t)[1]; n, f = S.tie_analysis(q, t, ev); inall = [int(all((e[0], e[1], e[4]) in p for p in P)) for e in ev]; bad += n != len(P) or f != inall or frozenset((e[0], e[1], e[4]) for e in ev) not in P; nt += n > 1
    check('align: path count, fixed flags and the reported path equal an exhaustive enumeration (400 random pairs)', bad == 0 and nt > 50, (bad, nt))
    r = random.Random(6); bad = 0
    for _ in range(500):
        t = rand(r, r.randint(5, 40)); q = rand(r, r.randint(5, 40)); d, ev, runs = S.nw_events(q, t); bad += d['identical'] + d['substitutions'] + d['insertions'] + d['deletions'] != d['alignment_columns'] or d['identical'] + d['substitutions'] + d['insertions'] != len(q) or d['identical'] + d['substitutions'] + d['deletions'] != len(t) or sum(runs) != d['identical'] or len(ev) != d['edit_distance']
    check('align: closure of the counts on 500 random pairs', bad == 0, bad)
    check('align: host string in the best phase', S.host_string('CACACAGA', 'AC') == ('CACACACA', 1), S.host_string('CACACAGA', 'AC'))

if want('kmer'):
    q = REF[:14] + ('A' if REF[14] != 'A' else 'C') + REF[15:]; d, ev, runs = S.nw_events(q, REF); k = S.kmer_counts(q, REF, runs)
    exp = [max(0, 14 - i + 1) + max(0, 5 - i + 1) for i in range(1, 21)]
    check('kmer: one change at position 15 of 20 bp: positional matches = max(0, 15-k) + max(0, 6-k), eligible = 21-k', [x[1] for x in k] == exp and [x[0] for x in k] == [21 - i for i in range(1, 21)] and ev[0][1] == 15, [x[1] for x in k])
    check('kmer: identity stays 95 % while k = 14 keeps 1 of 7 windows and k = 15 none', d['identity_pct'] == 95 and k[13][:2] == (7, 1) and k[14][1] == 0)
    t = 'GATTCAGCTT'; q = 'CAGCTTGATT'; n = S.nw_events(q, t); k = S.kmer_counts(q, t, n[2]); check('kmer: two exchanged halves: shared 4-mers >= 4 wherever they lie, positional fewer', k[3][2] == 4 and k[3][1] < 4, k[3])
    bad = 0; r = random.Random(8); kw = 'F:/data/KWeave/lanes/L09_nucleotide_kmer_engine/code'
    if os.path.isdir(kw):
        sys.path.insert(0, kw)
        from nkmer.core import encode, forward_kmers
        for _ in range(200):
            t = ''.join(r.choice('AC') if r.random() < .5 else r.choice('ACGT') for _ in range(r.randint(5, 32))); q = ''.join(r.choice('AC') if r.random() < .5 else r.choice('ACGT') for _ in range(r.randint(5, 32))); mine = S.kmer_counts(q, t, S.nw_events(q, t)[2])
            for k in range(1, len(t) + 1):
                a, b = (collections.Counter(forward_kmers(encode(x), k)[0].tolist()) for x in (q, t)); bad += sum((a & b).values()) != mine[k - 1][2]
        check('kmer: shared k-mers equal the KWeave engine on 200 random pairs, every k', bad == 0, bad)
    else: print('NOTE  KWeave tree absent: cross-check NOT RUN')
    C = S.Curves(); C.add(('x',), [(99, [(5, 5, 5)])]); C.add(('x',), [(1, [(5, 0, 1)])]); v = C.d[('x',)][1]; check('kmer: entry mean (0.5) is not the pooled value (0.99)', v[2] / v[1] == 0.5 and v[5] / v[4] == 0.99, v)

if want('window'):
    ref = 'GTTACGTACAGTACACACGT'; host = 'AC' * 15; w = host[:15][::-1]; L = len(ref); w = ('AC' * 8)[1:] + ref + ('CA' * 8)[:15]
    s, div, hid = S.scan_columns('AC', ref, w); check('window: the fixed scan pad lists a change although the copy is the reference and the host continues (constant phase)', s == f'{L + 1}A>-' and div == 0, s)
    lf, rf = w[9:15], w[15 + L:21 + L]; check('window: no change with the modal flanks', S.window_events(lf, ref, rf, w)[0] == [] and S.element_range(lf, ref, rf, w) == (0, 0, 0))
    def cls(read, after='CA' * 12, before=('AC' * 8)[1:]):
        g = before + read + after; g = g[:30 + len(read)]; ev, j0, j1 = S.window_events(lf, ref, rf, g); return S.q01_class(read == ref, S.scan_columns('AC', ref, g)[1], ev, 15, 15 + len(read), j0, j1), ev, S.element_range(lf, ref, rf, g), S.scan_columns('AC', ref, g)
    check('window: identical reading', cls(ref)[0] == 'identical_reading')
    c = cls(ref + 'CT'); check('window: host base changed behind the element (reading + CT): a downstream junction substitution at L+2, element unchanged on every path', c[0] == 'junction_change_downstream' and [e[:4] for e in c[1]] == [('sub', L + 2, 'A', 'T')] and c[2] == (1, 0, 0), c)
    c = cls(ref[:10] + 'G' + ref[10:]); check('window: a base inserted into the element: the scan reports divergence 0, the window an element change', c[3][1] == 0 and c[3][2] == 1 and c[0] == 'element_change', c)
    c = cls(ref + 'CACACACAT'); check('window: a further interruption beyond the 6-bp zone', c[0] == 'beyond_junction' and c[1] == [], c)
    c = cls(ref + 'CA'); check('window: only the cut differs', c[0] == 'cut_only', c)
    c = cls(ref[:5] + 'A' + ref[6:]); check('window: a substitution in the element', c[0] == 'divergent_element' and [e[:4] for e in c[1]] == [('sub', 6, ref[5], 'A')], c)
    r = random.Random(9); bad = 0
    for _ in range(300):
        x = rand(r, 12); g = rand(r, 15) + x[:r.randint(5, 12)] + rand(r, 15); ev, _, _ = S.window_events('ACACAC', x, 'ACACAC', g); ed, lo, hi = S.element_range('ACACAC', x, 'ACACAC', g); bad += ed != len(ev) or not lo <= sum(e[4] == 'element' for e in ev) <= hi
    check('window: range DP gives the edlib distance and holds the reported path (300 random windows)', bad == 0, bad)

if want('pattern'):
    def pat(cons, reads): V = {s: S.nw_events(s, cons)[1] for s in reads}; return S.pattern(len(cons), sum(reads.values()), cons, reads, V)
    def sub(*ps): s = list(REF); [s.__setitem__(p - 1, 'ACGT'[('ACGT'.index(s[p - 1]) + 1) % 4]) for p in ps]; return ''.join(s)
    check('pattern: no change', pat(REF, {REF: 12})['pattern'] == 'no_change'); check('pattern: fewer than 10 copies are not assessed', pat(REF, {REF: 9})['pattern'] == 'not_assessed')
    check('pattern: one variant in 8 of 20 copies = recurrent', pat(REF, {REF: 12, sub(4): 8})['pattern'] == 'recurrent')
    check('pattern: single copies with one change each = isolated', pat(REF, dict([(REF, 10)] + [(sub(p), 1) for p in (1, 4, 7, 10, 13, 16, 19)]))['pattern'] == 'isolated')
    r_ = pat(REF, dict([(REF, 30)] + [(sub(1, p), 2) for p in (2, 3)] + [(sub(1, 2, 3), 2), (sub(1, 4), 2), (sub(1), 2)])); check('pattern: changes only at positions 1-4, position 1 in 25 % = core 5-20', r_['pattern'] == 'core' and (r_['core_start'], r_['core_bp']) == (5, 16), r_)
    r_ = pat(REF, dict([(REF, 60)] + [(sub(p, p + 1), 1) for p in (8, 9, 10, 11)] + [(sub(8, 10), 1)])); check('pattern: changes inside one third, each rare = clustered', r_['pattern'] == 'clustered', r_)

if want('e2e'):
    TMP = tempfile.mkdtemp(prefix='satchain_test_seqres_')
    try:
        ref = 'GTTACGTACAGTACACACGT'; reads = [ref, ref, ref, ref, ref + 'CT', ref[:10] + 'G' + ref[10:], ref[:5] + 'A' + ref[6:], ref + 'CACACACAT', ref, ref + 'CT', ref]; nest = 'TACGTACAGTACAC'
        def build(d, shift=0):
            g = 'GGATC' * 20; cp = []; it = []; strand = '+'; items = [('T_AC_E1', x) for x in reads] + [('T_AC_E1', nest)] + [('T_AC_E2', 'GGTTGG')] * 2
            for b, st in enumerate('+-'):
                r_ = 'CA' * 10 + 'C'; sp = []
                for eid, x in items[b::2]: sp.append((eid, x, len(r_), len(r_) + len(x))); r_ += x + 'CA' * 10 + ('C')
                start = len(g); g += (r_ if st == '+' else rc(r_)) + 'TTGAG' * 20
                for eid, x, p, q in sp: a, e = (start + p, start + q) if st == '+' else (start + len(r_) - q, start + len(r_) - p); cp.append((eid, x, b, a, e, st))
            os.makedirs(f'{d}/run/epath/compounds'); os.makedirs(f'{d}/inv'); fa = f'{d}/T.fa'; open(fa, 'w', newline='\n').write('>chr1\n' + '\n'.join(g[i:i + 60] for i in range(0, len(g), 60)) + '\n'); open(fa + '.fai', 'w', newline='\n').write(f'chr1\t{len(g)}\t6\t60\t61\n')
            R = {'T_AC_E1': ref, 'T_AC_E2': 'GGTTGG'}; C = []
            for i, (eid, x, b, a, e, st) in enumerate(cp):
                w = g[a - 15:e + 15]; w = rc(w) if st == '-' else w; v, div, _ = S.scan_columns('AC', R[eid], w); ed = edlib.align(x, R[eid])['editDistance']
                C.append(dict(copy_id=f'{eid}|chr1:{a}-{e}', haplotype='T', chrom='chr1', start0=a + (shift if i == 0 else 0), end=e + (shift if i == 0 else 0), strand=st, sequence_reading=x, entry_id=eid, variant_id=f'{eid}.{x}', identity_to_reference_pct=round(100 * (1 - ed / max(len(x), len(R[eid]))), 2),
                              divergence_pct_element_columns=div, variants_vs_reference=v, member_cluster='c9' if x == nest else 'c1', block=b, locus_id='L', SAT_array_by_run=''))
            write_tsv(f'{d}/inv/E_copies.tsv.gz', C, list(C[0]), gz=True); write_tsv(f'{d}/inv/E_entries.tsv', [dict(entry_id=k, haplotype='T', host_motif='AC', reference_sequence=v, entry_state='element') for k, v in R.items()], ['entry_id', 'haplotype', 'host_motif', 'reference_sequence', 'entry_state'])
            write_tsv(f'{d}/run/epath/compounds/T_element_members.tsv', [dict(element='T_AC_E1', member_cluster='c1', member_consensus=ref, role='reference + largest member (core)'), dict(element='T_AC_E1', member_cluster='c9', member_consensus=nest, role='nested')], ['element', 'member_cluster', 'member_consensus', 'role'])
            write_tsv(f'{d}/run/epath/compounds/T_interruptions.tsv', [dict(motif='AC', block=b, module_in_block=0, start0=a, end=e) for _, _, b, a, e, _ in cp], ['motif', 'block', 'module_in_block', 'start0', 'end']); return fa
        def call(d, fa): return subprocess.run([sys.executable, '-B', '-P', '-X', 'utf8', f'{CODE}/n_series/n03_seqres.py', '--run', f'{d}/run', '--out-dir', f'{d}/out', '--inventory', f'{d}/inv', '--n03', f'{d}/none', '--genomes', 'T', '--fasta', f'T={fa}', '--work', f'{d}/work'], capture_output=True, text=True)
        fa = build(f'{TMP}/a'); p = call(f'{TMP}/a', fa); check('e2e: the stage ends with exit 0', p.returncode == 0, (p.stdout + p.stderr)[-1500:]); o = f'{TMP}/a/out'
        ck = read_tsv(f'{o}/CHECKS.tsv'); check('e2e: no FAIL row', ck and not [c for c in ck if c['result'] == 'FAIL'], [c for c in ck if c['result'] == 'FAIL'])
        e = {r['entry_id']: r for r in read_tsv(f'{o}/SR_q01_split.tsv')}['T_AC_E1']; got = {k: int(e['q01_' + k]) for k in ('identical_reading', 'junction_change_downstream', 'element_change', 'divergent_element', 'beyond_junction', 'cut_only', 'zero_div_scan', 'zero_div_with_hidden_insertion')}
        check('e2e: the planted classes (6 identical, 2 junction, 1 hidden insertion, 1 beyond)', (got['identical_reading'], got['junction_change_downstream'], got['element_change'], got['beyond_junction'], got['zero_div_with_hidden_insertion']) == (6, 2, 1, 1, 1), got)
        ca = {r['entry_id']: r for r in read_tsv(f'{o}/SR_cause_below80.tsv')}['T_AC_E1']; cp_ = {r['copy_id']: r for r in read_tsv(f'{o}/SR_copies.tsv.gz')}; nx = [r for r in cp_.values() if int(r['copy_bp']) == 14]
        check('e2e: the nested partial copy is below 80 % for the reason nested_member; the long extended one for length', nx[0]['cause_below_80'] == 'nested_member' and ca['cause_nested_member'] == '1' and [r['cause_below_80'] for r in cp_.values() if int(r['copy_bp']) == 29] == ['length'], ca)
        sp = [r for r in cp_.values() if r['spacer_bp'] != '']; check('e2e: 14 copies in 2 blocks have 12 spacers of 9 bp, pure host', len(cp_) == 14 and len(sp) == 12 and {r['spacer_bp'] for r in sp} == {'9'} and {r['spacer_edits'] for r in sp} == {'0'}, (len(sp), {r['spacer_bp'] for r in sp}))
        a1 = {f: open(f'{o}/{f}', 'rb').read() for f in os.listdir(o)}; q = call(f'{TMP}/a', fa); check('e2e: a second call reuses the saved parts and writes the same bytes', 'reuse' in q.stdout and {f: open(f'{o}/{f}', 'rb').read() for f in os.listdir(o)} == a1, q.stdout[-300:])
        fa = build(f'{TMP}/b', shift=1); p = call(f'{TMP}/b', fa); ck = {c['check']: c['result'] for c in read_tsv(f'{TMP}/b/out/CHECKS.tsv')}; check('e2e NEG-: a copy shifted by one base FAILS the re-extraction check and the exit code is 1', p.returncode == 1 and ck['reading_reextracted_from_genome'] == 'FAIL', (p.returncode, ck))
    finally: shutil.rmtree(TMP, ignore_errors=True)
n, k = len(RES), sum(RES); print(f'test_n_seqres: {k} of {n} checks passed, {n - k} failed; {time.time() - T0:.0f} s; sections {",".join(sorted(ONLY)) or "all"}'); sys.exit(0 if k == n and n else 1)
