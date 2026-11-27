"""e1_flank_test.py (2026-11-20; focused validation requested by the author): do the E1 copies of Mac LG22 365-380 kb carry distinctive
variants that recur IN THE SAME ORDER in non-overlapping blocks (duplication of larger E1-bearing blocks), or is E1 only a recurrent motif?
E1 = ACGTGTGTACTGTATGTGTGTAAC (24 bp, (AC)n strand read as GT), kept separate from the merged E3/E5/E6 element of 423-427 kb.
 1. Copies: E1 copies of extras/ACn_split_check/Mac_SAT01513_element_copies.tsv (clustering, 67); the regex copies of the earlier count
    (69 in 365-380 kb) are listed for comparison.
 2. Fingerprint per copy, independent of the (AC)n periodicity:
      E1 variants: reference GTGTGT + E1 consensus + GTGTGT, copy +- 15 bp aligned (edlib HW), (column, base) != reference;
      tract variants: the (AC)n tract after the copy (to the next E1 copy, max 120 bp) read in GT phase; a variant = a base that breaks
      the period-2 pattern, recorded as (offset from the tract start, base) for offsets < 40;
      tract length kept but NOT used for matching (slippage changes it).
    Informative variant = carried by >= 2 copies and by <= n - 2 copies.
 3. Pair score s(i, j) = shared informative variants - 0.5 x informative variants carried by only one of the two.
    Candidate blocks = gapless diagonals (copy i..i+L-1 against copy i+d..i+d+L-1) with L <= d (NON-OVERLAPPING), best-scoring segment
    per lag d (max subarray). Statistic = best block score over all lags.
 4. Controls (the block search is repeated on every replicate):
      NEG- global: fingerprints permuted among the E1 positions (positions, spacing, copy number and variant set kept);
      NEG- local: fingerprints permuted only within the same compound block (also keeps local composition);
      POS- planted: the fingerprints of 8 consecutive real copies copied onto 8 other consecutive positions, then searched.
 5. Pairwise level: shared informative variants for copy pairs at distance 1, 2-5, > 5 copies versus the permuted expectation
    (homologous E-bearing segments without block structure would show up here).
 6. Report: top non-overlapping blocks with coordinates, length in copies, score, empirical P (vs NEG- local), DNA identity of the two
    segments (edlib global), supporting variants. If informative variants are too few, the report says so; no reconstruction forced.
Outputs extras/ACn_split_check/E1_flank_test.{tsv,txt,png}. usage: e1_flank_test.py (no arguments)"""
import sys, csv, re, random, collections
import numpy as np, edlib
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import io, plot, seq as sq
V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'; OUT = f'{V9}/extras/ACn_split_check'; TAB = chr(9); CH = 'C_mac_LG22'; LO, HI = 365000, 380000
NREP, FL, TMAX = 1000, 15, 120; rng = random.Random(67)
fa = io.Fasta('F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Mac/fClaHyb_Mac_genome/fClaHyb_Mac_LG.fa')
E1 = [r for r in csv.DictReader(open(f'{OUT}/Mac_SAT01513_element_copies.tsv'), delimiter=TAB) if r['element'] == 'E1' and LO <= int(r['start0']) < HI]
cons = [r for r in csv.DictReader(open(f'{OUT}/Mac_SAT01513_elements.tsv'), delimiter=TAB) if r['element'] == 'E1'][0]['consensus_GT_orientation']
E1.sort(key=lambda r: int(r['start0'])); n = len(E1)
blk_of = {}
for r in csv.DictReader(open(f'{OUT}/Mac_SAT01513_seqint_blocks.tsv'), delimiter=TAB):
    for c in E1:
        if int(r['start0']) <= int(c['start0']) < int(r['end']): blk_of[c['start0']] = int(r['block'])
# regex copies for comparison
reg = re.compile(r'GA[CG][AG]?[CG]?GTGTGTACTGTATGTG[CT]GTAAC|GTTAC[AG]CACATACAGTACACAC[AG]?[CG]?[CG]TC')
seg = fa.get(CH, LO, HI).upper(); rx = [LO + m.start() for m in reg.finditer(seg)]
cl_pos = [int(c['start0']) for c in E1]
rx_only = [p for p in rx if not any(abs(p - q) <= 10 for q in cl_pos)]; cl_only = [q for q in cl_pos if not any(abs(p - q) <= 10 for p in rx)]
R = 'GTGTGT' + cons + 'GTGTGT'


def columns(win):
    a = edlib.align(R, win, mode='HW', task='path'); j = a['locations'][0][0]; out = []
    for k_, op in re.findall(r'(\d+)([=XID])', a['cigar']):
        k_ = int(k_)
        if op in '=X':
            for _ in range(k_): out.append(win[j]); j += 1
        elif op == 'I': out.extend('-' * k_)
        else: j += k_
    return out, a['locations'][0][1] + 1


fp, tlen, tseqs = [], [], []
for i, c in enumerate(E1):
    a, b = int(c['start0']), int(c['end']); w = fa.get(CH, a - FL, b + FL).upper(); w = sq.rc(w) if c['flank_strand'] == '-' else w
    cols, _ = columns(w); v = {('E1', k, cols[k]) for k in range(min(len(R), len(cols))) if cols[k] != R[k]}
    nxt = int(E1[i + 1]['start0']) if i + 1 < n and blk_of.get(E1[i + 1]['start0']) == blk_of.get(c['start0']) else None
    t = fa.get(CH, b, min(b + TMAX, nxt) if nxt else b + 40).upper()
    for k in range(2, min(40, len(t))):
        if t[k] != t[k - 2]: v.add(('tract', k, t[k]))
    fp.append(v); tlen.append((nxt - b) if nxt else None); tseqs.append(t)
cnt = collections.Counter(x for v in fp for x in v); info = {x for x, k in cnt.items() if 2 <= k <= n - 2}
F = [v & info for v in fp]
print(f'E1 copies {n} (clustering); regex copies {len(rx)}; regex-only {len(rx_only)} at {rx_only}; clustering-only {len(cl_only)} at {cl_only}')
print(f'variants: {len(cnt)} distinct, {len(info)} informative (2..n-2 copies); copies with >= 1 informative variant: {sum(1 for v in F if v)}')


def S(Fx):
    M = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            sh = len(Fx[i] & Fx[j]); dis = len(Fx[i] ^ Fx[j]); M[i, j] = M[j, i] = sh - 0.5 * dis
    return M


def best_blocks(M, top=1):
    """best non-overlapping gapless diagonal segment per lag; returns sorted list (score, i0, L, d)"""
    out = []
    for d in range(1, n):
        diag = [M[i, i + d] for i in range(n - d)]; best = (0, 0, 0); cur = 0; st = 0
        for i, x in enumerate(diag):
            if cur <= 0: cur, st = x, i
            else: cur += x
            if i - st + 1 > d: cur -= diag[st]; st += 1               # keep L <= d (non-overlapping)
            if cur > best[0]: best = (cur, st, i - st + 1)
        if best[0] > 0: out.append((best[0], best[1], best[2], d))
    return sorted(out, reverse=True)[:top] if top else sorted(out, reverse=True)


M = S(F); obs = best_blocks(M, 0); stat = obs[0][0] if obs else 0
def perm_global(): x = F[:]; rng.shuffle(x); return x
def perm_local():
    x = F[:]; by = collections.defaultdict(list)
    for i, c in enumerate(E1): by[blk_of.get(c['start0'])].append(i)
    for ks in by.values():
        s = [F[k] for k in ks]; rng.shuffle(s)
        for k, v in zip(ks, s): x[k] = v
    return x
nullG = [(best_blocks(S(perm_global())) or [(0,)])[0][0] for _ in range(NREP)]
nullL = [(best_blocks(S(perm_local())) or [(0,)])[0][0] for _ in range(NREP)]
PG = (1 + sum(v >= stat for v in nullG)) / (NREP + 1); PL = (1 + sum(v >= stat for v in nullL)) / (NREP + 1)
# POS- planted duplication of 8 copies
src = rng.randrange(0, n // 2 - 8); dst = src + n // 2; Fp = F[:]; Fp[dst:dst + 8] = F[src:src + 8]
pos_stat = best_blocks(S(Fp))[0]; pos_found = pos_stat[3] == dst - src
# pairwise level
def pair_share(Fx):
    out = collections.defaultdict(list)
    for i in range(n):
        for j in range(i + 1, n):
            k = j - i; b = 'adjacent (1)' if k == 1 else '2-5 copies apart' if k <= 5 else 'more than 5 apart'; out[b].append(len(Fx[i] & Fx[j]))
    return {b: float(np.mean(v)) for b, v in out.items()}
pobs = pair_share(F); pnull = collections.defaultdict(list)
for _ in range(300):
    for b, v in pair_share(perm_global()).items(): pnull[b].append(v)
# report blocks: greedy non-overlapping set of significant diagonals (score > 95th pct of NEG- local)
thr = float(np.percentile(nullL, 95)); rows = []; used = set()
for sc, i0, L, d in obs:
    if sc <= thr: break
    a_ = set(range(i0, i0 + L)); b_ = set(range(i0 + d, i0 + d + L))
    if a_ & used or b_ & used: continue
    used |= a_ | b_
    s1 = fa.get(CH, int(E1[i0]['start0']), int(E1[i0 + L - 1]['end'])).upper(); s2 = fa.get(CH, int(E1[i0 + d]['start0']), int(E1[i0 + d + L - 1]['end'])).upper()
    idn = 100 * (1 - edlib.align(s1, s2, mode='NW')['editDistance'] / max(len(s1), len(s2)))
    sup = sorted(set().union(*[F[i0 + k] & F[i0 + d + k] for k in range(L)]))
    rows.append((round(sc, 1), L, d, f"{int(E1[i0]['start0']):,}-{int(E1[i0 + L - 1]['end']):,}", f"{int(E1[i0 + d]['start0']):,}-{int(E1[i0 + d + L - 1]['end']):,}", round(idn, 1),
                 ' '.join(f'{p}:{k}{b}' for p, k, b in sup), (1 + sum(v >= sc for v in nullL)) / (NREP + 1)))
io.write_table(f'{OUT}/E1_flank_test.tsv', rows, TAB.join(['score', 'copies', 'lag_copies', 'segment_1', 'segment_2', 'dna_identity_pct', 'supporting_variants (part:column base)', 'P_vs_NEG_local']))
txt = [f'E1 flank-variant test, Mac {CH} {LO:,}-{HI:,}, {n} E1 copies (clustering); regex count {len(rx)} (regex-only {len(rx_only)}, clustering-only {len(cl_only)}).',
       f'Variants: {len(cnt)} distinct; {len(info)} informative (carried by 2..n-2 copies); {sum(1 for v in F if v)} of {n} copies carry >= 1 informative variant.',
       f'Best non-overlapping block score {stat:.1f}; NEG- global median {np.median(nullG):.1f} (P {PG:.4f}); NEG- local (within compound) median {np.median(nullL):.1f} (P {PL:.4f}).',
       f'POS- planted 8-copy duplication: best block lag {pos_stat[3]} (planted lag {dst - src}) -> {"found" if pos_found else "NOT found"}, score {pos_stat[0]:.1f}.',
       'Pairwise shared informative variants (observed vs NEG- global mean): ' + '; '.join(f'{b}: {pobs[b]:.2f} vs {np.mean(pnull[b]):.2f}' for b in pobs),
       f'Blocks above the NEG- local 95th percentile ({thr:.1f}), non-overlapping: {len(rows)}.']
for r in rows[:10]: txt.append(f'  block {r[1]} copies, lag {r[2]} copies: {r[3]} vs {r[4]}; DNA identity {r[5]} %; score {r[0]} (P {r[7]:.4f}); variants {r[6]}')
open(f'{OUT}/E1_flank_test.txt', 'w').write(chr(10).join(txt)); print(chr(10).join(txt))
# figure
plt = plot.setup(); fig = plt.figure(figsize=(11.69, 8.27)); gs = fig.add_gridspec(2, 2, width_ratios=[1.4, 1], height_ratios=[1, 1], hspace=0.4, wspace=0.3)
ax = fig.add_subplot(gs[:, 0]); allv = sorted(info, key=lambda x: (x[0], x[1], x[2]))
for i in range(n):
    for k, v in enumerate(allv):
        if v in F[i]: ax.add_patch(plt.Rectangle((k, i), 1, 1, color='#C2410C' if v[0] == 'E1' else '#1F4E79', lw=0))
prevb = None
for i, c in enumerate(E1):
    b = blk_of.get(c['start0'])
    if prevb is not None and b != prevb: ax.axhline(i, color='black', lw=0.8)
    prevb = b
ax.set_xlim(0, max(1, len(allv))); ax.set_ylim(n, 0); ax.set_xticks([k + 0.5 for k in range(len(allv))]); ax.set_xticklabels([f'{p} {k}{b}' for p, k, b in allv], fontsize=5, rotation=90)
ax.set_yticks([i + 0.5 for i in range(0, n, 3)]); ax.set_yticklabels([f"{int(E1[i]['start0']) / 1e3:.2f} kb" for i in range(0, n, 3)], fontsize=6)
ax.set_title('A  Informative variants of each E1 copy, in genome order\n(red = in E1, blue = in the (AC)n tract after it; black lines = compound boundaries)', loc='left', fontsize=8.5, fontweight='bold')
bx = fig.add_subplot(gs[0, 1]); im = bx.imshow(M, cmap='RdBu_r', vmin=-max(1, abs(M).max()), vmax=max(1, abs(M).max()))
bx.set_title('B  Copy x copy: shared minus unshared informative\nvariants (blocks = lines parallel to the diagonal)', loc='left', fontsize=8.5, fontweight='bold'); bx.set_xlabel('E1 copy (genome order)', fontsize=7); bx.set_ylabel('E1 copy', fontsize=7)
fig.colorbar(im, ax=bx, fraction=0.046, label='score')
cx = fig.add_subplot(gs[1, 1]); cx.hist(nullG, bins=25, color='#7A8B99', alpha=0.7, label='NEG- fingerprints permuted (global)'); cx.hist(nullL, bins=25, color='#1F4E79', alpha=0.6, label='NEG- permuted within each compound')
cx.axvline(stat, color='#C2410C', lw=1.5, label=f'observed best block ({stat:.1f}; P local {PL:.3f})'); cx.axvline(pos_stat[0], color='#2E8B57', ls='--', lw=1.2, label=f'POS- planted 8-copy duplication ({"found" if pos_found else "not found"})')
cx.set_xlabel('best non-overlapping block score', fontsize=7.5); cx.legend(fontsize=6.3, frameon=False); cx.set_title('C  Block test with controls (search repeated per replicate)', loc='left', fontsize=8.5, fontweight='bold')
fig.suptitle(f'E1 flank-variant test, Mac {CH} {LO / 1e3:.0f}-{HI / 1e3:.0f} kb: do E1 copies share distinctive variants in the same order?', fontsize=10.5, fontweight='bold', x=0.02, ha='left')
plot.provenance(fig, f'E1 copies = compound_elements.py; variants vs GTGTGT+{cons}+GTGTGT and period-2 breaks in the following tract (< 40 bp); {NREP} replicates; code/e1_flank_test.py, 2026-11-20.')
fig.savefig(f'{OUT}/E1_flank_test.png', dpi=plot.DPI); print('written', f'{OUT}/E1_flank_test.png')
