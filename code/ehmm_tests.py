"""ehmm_tests.py (2026-11-22) - tests of the E-family HMM engine (ehmm_core.py) and, when the library exists, of the library files.
T1 forward = brute-force sum over all state paths (tiny model)        T2 transition rows sum to 1 (single / null / scan models)
T3 sum over all 4^n sequences of P(x) = forward on an all-N sequence   T4 Viterbi score <= forward score
T5 exact core inside an (AC)n tract scores > 0 bits; pure (AC)n tract < 0 bits
T6 library round trip: read_model(write_model(profile)) gives the same score (|diff| < 1e-3 bits)
T7 library: retraining from <FAM>_v1_core_alignment.fasta reproduces the stored match emissions (|diff| < 1e-5); md5 in
   LIBRARY_INDEX.tsv equals the files on disk.
usage: python -I ehmm_tests.py (no arguments); writes RESULTS/TESTS_ehmm_2026-11-22.txt"""
import sys, os, site, itertools, math, tempfile
sys.path.append(site.getusersitepackages()); HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
import ehmm_core as H
LANE = os.path.dirname(HERE); out = []
def check(name, ok, info=''):
    out.append(f'{"PASS" if ok else "FAIL"}  {name}  {info}'); print(out[-1])

# T1
rng = np.random.default_rng(1); K = 3
T = rng.random((K, K)); T /= T.sum(1, keepdims=True); E = rng.random((K, 4)); E /= E.sum(1, keepdims=True); pi = np.array([0.5, 0.3, 0.2]); end = np.array([1.0, 0.5, 0.2])
M = H.Model(['a', 'b', 'c'], E, T, pi, end, {}); x = H.enc('ACGT')
bf = sum(pi[p[0]] * E[p[0], x[0]] * np.prod([T[p[i - 1], p[i]] * E[p[i], x[i]] for i in range(1, 4)]) * end[p[-1]] for p in itertools.product(range(K), repeat=4))
_, lf = H.forward(M, x); check('T1 forward = brute force', abs(math.log(bf) - lf) < 1e-9, f'{math.log(bf):.6f} vs {lf:.6f}')
# toy profile
rows = ['GCACAGCTT'] * 20 + ['GCACAG-TT'] * 3 + ['ACACAGCTT'] * 3
prof = H.train_profile(('MMMMMMMMM', rows), [('A', 0.9)], [('A', 0.9), ('C', 0.9)]); S = H.Scorer(prof)
for nm, m in (('single', S.full), ('null', S.null), ('scan', S.scan)):
    rs = m.T.sum(1); check(f'T2 rows sum to 1 ({nm})', np.allclose(rs, 1.0), f'max |1-sum| {np.abs(rs - 1).max():.2e}')
# T3 on the null model and on a reduced single model (pool BG only) with n = 5
n = 5; m = S.null
tot = sum(math.exp(H.forward(m, H.enc(''.join(s)))[1]) for s in itertools.product('ACGT', repeat=n))
_, lN = H.forward(m, np.full(n, 4)); check(f'T3 sum_x P(x) = P(all-N) (null, n={n})', abs(tot - math.exp(lN)) < 1e-9, f'{tot:.9f} vs {math.exp(lN):.9f}')
# T3b single model, short profile: all 4^n sequences, n = 2 + L + 2 with an iid pool (BG only) -> equals P(all-N)
pr2 = H.train_profile(('MM', ['GC'] * 5), [], []); m2 = H.assemble(pr2, 'single', units=()); n = 5
tot = sum(math.exp(H.forward(m2, H.enc(''.join(s)))[1]) for s in itertools.product('ACGT', repeat=n))
_, lN = H.forward(m2, np.full(n, 4)); check(f'T3 sum_x P(x) = P(all-N) (single, iid pool, n={n})', abs(tot - math.exp(lN)) < 1e-9, f'{tot:.9f} vs {math.exp(lN):.9f}')
# T4
fl = 'AC' * 20
for s in (fl + 'GCACAGCTT' + fl, fl + fl):
    _, lf = H.forward(S.full, H.enc(s)); _, vb, _ = H.viterbi(S.full, H.enc(s), path=False); check('T4 Viterbi <= forward', vb <= lf + 1e-9, f'{vb:.3f} <= {lf:.3f}')
# T5
a = S.score(fl + 'GCACAGCTT' + fl)['bits']; b = S.score(fl + fl + 'AC')['bits']
check('T5 core in (AC)n > 0 bits, (AC)n alone < 0 bits', a > 0 > b, f'{a:.2f} / {b:.2f}')
# T6
with tempfile.TemporaryDirectory() as td:
    p = os.path.join(td, 'm.hmm'); H.write_model(p, prof, dict(family='toy')); prof2, _ = H.read_model(p)
    s = fl + 'GCACAGCTTAC' + fl; d = abs(H.Scorer(prof2).score(s)['bits'] - S.score(s)['bits']); check('T6 library round trip score', d < 1e-3, f'|diff| {d:.2e} bits')
# T7
idx = os.path.join(LANE, 'library', 'LIBRARY_INDEX.tsv')
if os.path.exists(idx):
    import csv
    for r in csv.DictReader(open(idx), delimiter='\t'):
        if not r.get('hmm_file') or r['hmm_file'] == '-': continue
        lib = os.path.join(LANE, 'library'); prof_l, meta = H.read_model(os.path.join(lib, r['hmm_file']))
        names = []; seqs = []
        for l in open(os.path.join(lib, r['core_alignment_file'])):
            l = l.strip()
            if l.startswith('>'): names.append(l)
            elif l: seqs.append(l)
        mask = ''.join('M' if (c.isupper() or c == '-') else 'I' for c in seqs[0])
        tl = [(b, f) for b, f in zip(prof_l['termL_cons'], [float(x) for x in meta.get('terminal_L_freq', '').split(',') if x])]
        tr = [(b, f) for b, f in zip(prof_l['termR_cons'], [float(x) for x in meta.get('terminal_R_freq', '').split(',') if x])]
        p3 = H.train_profile((mask, seqs), tl, tr); d = float(np.abs(p3['mE'] - prof_l['mE']).max())
        check(f'T7 {r["family"]} retrain from core alignment = stored emissions', d < 1e-5, f'max |diff| {d:.1e}')
        bad = [k for k in r if k.startswith('md5_') and r[k] not in ('', '-') and H.md5(os.path.join(lib, r[k.replace('md5_', '') + '_file'])) != r[k]]
        check(f'T7 {r["family"]} md5 in LIBRARY_INDEX = files', not bad, ','.join(bad))
open(os.path.join(LANE, 'RESULTS', 'TESTS_ehmm_2026-11-22.txt'), 'w', newline='\n').write('\n'.join(out) + '\n')
print('failed:', sum(l.startswith('FAIL') for l in out))
