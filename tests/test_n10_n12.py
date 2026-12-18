"""test_n10_n12.py (2026-12-18): stages n10 (copied spacing), n11 and n12 (modules across chromosomes and species) on SYNTHETIC data with PLANTED
TRUTH. No genome of the project is read.
usage: python -B -P -X utf8 tests/test_n10_n12.py"""
import gzip, itertools, os, random, sys, tempfile
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(HERE), 'code'))
from n_series import n10_spacing as S, n11_module_sharing as N
from n_series.common import read_tsv, write_tsv
RES = []
def check(name, ok, detail=''): RES.append(bool(ok)); print(('PASS  ' if ok else 'FAIL  ') + name + (f'   [{detail}]' if not ok else ''), flush=True)


# ---- n10: the fast score equals plain loops; nulls keep what they must keep; a planted copy is found at its place, in both reading directions
R = np.random.default_rng(1); bad = 0
for _ in range(60):
    c, w = S.coder(R.integers(1, 6, int(R.integers(13, 40)))); o = float(S.best(c[None, :], w)[0]); top = 0.
    for d in range(S.SHIFT, len(c) - 4):
        for i in range(len(c) - d):
            k = 0.
            for z in range(i, len(c) - d): k += float(w[c[z]]) if c[z] == c[z + d] else -S.MISMATCH; top = max(top, k)
    bad += abs(o - top) > 1e-3 or abs(S.where(c, w)[0] - top) > 1e-3
check('n10 score = exhaustive search (60 series)', not bad, bad)
x = [int(v) for v in R.integers(0, 4, 60)]; e = S.euler(x, R); pairs = lambda v: sorted(zip(v[:-1], v[1:]))
check('n10 pair-preserving order: same neighbouring pairs, same ends', pairs(x) == pairs(e) and (x[0], x[-1]) == (e[0], e[-1]))
W = S.window_orders(64, 50, 8, R); check('n10 window order: a permutation, no spacer moves 8 or more places', all(sorted(r) == list(range(64)) for r in W.tolist()) and np.abs(W - np.arange(64)).max() < 8)
check('n10 BH', np.allclose(S.bh([.01, .04, .03, .5]), [.04, .05333333, .05333333, .5]))


def interruptions(gaps, strand, chrom='c1', start=1000):
    out, p = [], start
    for k, g in enumerate([0] + list(gaps)): p += int(g); out.append(dict(motif='AC', chrom=chrom, start0=str(p), end=str(p + 7), flank_strand=strand, sequence_motif_reading='TTG' if k % 2 else 'GGT', block='1')); p += 7
    return out


base = R.integers(5, 60, 80); gaps = np.concatenate([base, R.integers(5, 60, 30), base[20:50]])
for st in '+-':
    U, mixed = S.arrays(interruptions(gaps, st)); r = S.test(U[0]['gap'], np.random.default_rng(3), False); v, i, j, l = S.where(r[4], r[5])
    check(f'n10 planted copy of 30 spacers, strand {st}: P <= 0.01, >= 28 spacers paired', len(U) == 1 and mixed == 0 and r[0] <= .01 and l >= 28 and abs((j - i) - 90) == 0, (r[:3], i, j, l))
U, mixed = S.arrays(interruptions(gaps[:20], '+') + interruptions(gaps[:20], '-', start=2200)); check('n10 arrays split at > 200 bp, or counted as mixed', len(U) + mixed in (1, 2) and len(U) != 2 or all(len(u['gap']) == 20 for u in U))
P = [S.test(R.permutation(gaps), R, False)[0] for _ in range(100)]; check('n10 random order: at most 10 of 100 with P <= 0.05', sum(p <= .05 for p in P) <= 10, sum(p <= .05 for p in P))

# ---- n11: helpers against brute force
rng = random.Random(2); bad = bad2 = 0
for _ in range(300):
    a = [(rng.choice('ABCD'), rng.choice('+-')) for _ in range(rng.randint(1, 8))]; b = [(rng.choice('abcd'), rng.choice('+-')) for _ in range(rng.randint(1, 8))]
    a, b = N.steps(a), N.steps(b); sm = {u: {w for w in 'abcd' if rng.random() < .4} for u in 'ABCD'}; top = 0
    for c in (b, N.flip(b)):
        for i, j in itertools.product(range(len(a)), range(len(c))):
            n = 0
            while i + n < len(a) and j + n < len(c) and a[i + n][1] == c[j + n][1] and c[j + n][0] in sm[a[i + n][0]]:
                n += 1
                if len({t for t, _ in a[i:i + n]}) > 1 and len({t for t, _ in c[j:j + n]}) > 1: top = max(top, n)
    bad += N.series(a, b, sm) != top
    A, B = sorted({t for t, _ in a}), sorted({t for t, _ in b}); m = max((sum(w in sm[u] for u, w in zip(p, q)) for k in (min(len(A), len(B)),) for p in itertools.permutations(A, k) for q in [tuple(B[:k])]), default=0)
    if len(B) <= len(A): bad2 += N.matching(A, B, sm) != m
check('n11 longest common series = exhaustive search (300 pairs)', not bad, bad); check('n11 one-to-one shared elements = exhaustive search', not bad2, bad2)
check('n11 repeats in a row are one step; flip twice = same', N.steps([('A', '+')] * 3 + [('B', '+')]) == [('A', '+'), ('B', '+')] and N.flip(N.flip([('A', '+'), ('B', '-')])) == [('A', '+'), ('B', '-')])
check('n11 similar: 20 % of the longer, at least one edit', N.similar('TGAACATTAT', 'TGAACATT') and not N.similar('TGAACATTAT', 'TTACAA') and N.similar('ACGTA', 'ACGA') and not N.similar('ACGTA', 'GGGTA'))

import collections
v = ['A', 'B', 'A', 'C', 'B', 'D']; ok_ = {p for p in itertools.permutations(v) if all(a != b for a, b in zip(p, p[1:]))}; c = collections.Counter()
for _ in range(400 * len(ok_)): N.order_shuffle(v, rng, 12); c[tuple(v)] += 1
check('n11 order shuffle: all and only the orders without equal neighbours, equally often (within 25 %)', set(c) == ok_ and all(abs(k / 400 - 1) < .25 for k in c.values()), (len(c), len(ok_), min(c.values()), max(c.values())))
B = {(f'L{k}', 'b', 'AC'): set(rng.sample(range(40), rng.randint(2, 6))) for k in range(60)}; chrom_ = {f'L{k}': k % 6 for k in range(60)}; deg = lambda B: ({b: len(s) for b, s in B.items()}, collections.Counter(e for s in B.values() for e in s)); d0 = deg(B)
brute = [len({a[0] for a in B for b in B if chrom_[a[0]] != chrom_[b[0]] and len(B[a] & B[b]) >= k}) for k in (2, 3)]; check('n11 shared combinations = exhaustive search', N.combinations(B, chrom_, (2, 3)) == brute, brute)
C0 = {b: set(s) for b, s in B.items()}; N.trade(B, [list(B)], rng, 20); check('n11 trades keep the size of every block and of every entry, and change the content', deg(B) == d0 and B != C0)
# ---- n11 / n12 whole stage on a made-up inventory: two genomes, planted order on two chromosomes and between the species
EL = {'AA': 'TTGCATTGCA', 'BB': 'GGATCCGGAT', 'CC': 'CAGTGACTGA', 'DD': 'TAAGCTTTAA', 'EE': 'GTCCTAGGAC', 'FF': 'CATATGGCAT', 'GG': 'AGAGGTCTCA', 'HH': 'CCTTTTCCGA'}; tmp = tempfile.mkdtemp(prefix='n10n12_'); cop, loc = [], []


def locus(g, name, chrom, start, word):
    p = start
    for k, t in enumerate(word): cop.append(dict(copy_id=f'{name}|{k}', haplotype=g, chrom=chrom, start0=p, end=p + 10, strand='+', sequence_reading=EL[t * 2], host_motif='AC', run_id=name, chain_id=name, locus_id=name, entry_id=f'{g}_{t}', entry_state='element', reference_sequence=EL[t * 2], block=f'{name}b', block_class='compound')); p += 30
    loc.append(dict(locus_id=name, haplotype=g, chrom=chrom, start0=start, end=p))


for k in range(12): locus('Gx', f'G{k}', f'g{k % 4}', 100_000 + 200_000 * (k // 4), 'ABCDEFGH' if k < 8 else ''.join(rng.sample('ABCDEFGH', 8)))
for k in range(12): locus('Mx', f'M{k}', f'm{k % 4}', 100_000 + 200_000 * (k // 4), 'ABCDEFGH' if k < 4 else ''.join(rng.sample('ABCDEFGH', 8)))
write_tsv(f'{tmp}/inv/E_copies.tsv.gz', cop, list(cop[0]), gz=True); write_tsv(f'{tmp}/inv/E_loci.tsv', loc, list(loc[0]))
with open(f'{tmp}/a.paf', 'w') as fh:
    for c in range(4): fh.write('\t'.join(map(str, (f'g{c}', 1_000_000, 10_000, 900_000, '+', f'm{c}', 1_000_000, 10_000, 900_000, 800_000, 890_000, 60, 'tp:A:P'))) + '\n')
with open(f'{tmp}/m.fa.fai', 'w') as fh: [fh.write(f'm{c}\t1000000\t0\t60\t61\n') for c in range(4)]
rc1 = N.main(['chromosomes', '--inventory', f'{tmp}/inv', '--out-dir', f'{tmp}/o', '--genomes', 'Gx', 'Mx', '--draws', '100']); s = {(r['haplotype'], r['steps'], r['different_at_least'], r['shuffled'][:5]): r for r in read_tsv(f'{tmp}/o/N11_summary.tsv')}
r = s[('Gx', '4', '3', 'steps')]; check('n11 planted module on several chromosomes is above the shuffled order', rc1 == 0 and int(r['observed']) >= 8 and float(r['P']) <= .05, r)
rc2 = N.main(['species', '--inventory', f'{tmp}/inv', '--out-dir', f'{tmp}/o', '--genomes', 'Gx', 'Mx', '--paf', f'{tmp}/a.paf', '--fasta', 'Gx=none', f'Mx={tmp}/m.fa'])
p = {r['locus_1']: r for r in read_tsv(f'{tmp}/o/N12_locus_pairs.tsv')}; check('n12 every locus meets the locus at its own position', rc2 == 0 and len(p) == 12 and all(k[1:] == r['locus_2'][1:] for k, r in p.items()), p.keys())
check('n12 planted module between species: series of 8, three in order', all(p[f'G{k}']['longest_series'] == '8' and p[f'G{k}']['F'] == '1' for k in range(4)))
try: N.main(['species', '--inventory', f'{tmp}/inv', '--out-dir', f'{tmp}/o', '--genomes', 'Gx', 'Mx']); ok = False
except SystemExit as e: ok = 'n_species_paf' in str(e)
check('n12 without an alignment stops with the name of the setting', ok)
print(f'{sum(RES)} of {len(RES)} PASS'); sys.exit(0 if all(RES) else 1)
