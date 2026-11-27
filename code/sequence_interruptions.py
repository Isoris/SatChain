"""sequence_interruptions.py (2026-11-20; corrects entropy_recurrence_prototype.py on the author's definition): interruptions of a
simple-sequence repeat are SHORT sequence-level breaks of the primitive (GT)n / (AC)n motif, found directly in the genome sequence,
independently of any v4.8 / v4.9 run boundary (the intervals between annotated runs are NOT interruptions: they can be annotation
fragmentation). The first prototype's results are kept as <array>_entropy_recurrence_interrun_v1.{tsv,png}.

Steps, on the array span +- FLANK:
 1. GT/AC tract: a base is in a tract when the sequence is period-2 there (s[i] == s[i+2]) and the dinucleotide is GT/TG (forward) or
    AC/CA (reverse strand); tracts are maximal runs of such bases, kept when >= MINTRACT bp. Each tract gets its strand (GT = +, AC = -).
 2. Gap between two consecutive tracts, by length:
      1-4 bp          point change (one or two substituted / inserted bases: a single change breaks the period-2 test over ~3 bp)
      5-LONG bp       short interruption (a sequence-level insertion in the repeat)
      > LONG bp       long non-GT tract: ends the block
    Blocks = runs of tracts joined by gaps <= LONG.
 3. Each short interruption is recorded with position, length, sequence, the strand of its flanking tracts, and its sequence in the
    GT orientation (reverse-complemented when the flanks are (AC)n), so that the same motif on either strand is one motif.
 4. Recurrence: short interruptions are clustered (single linkage; shorter inside longer >= MATCH %, length ratio >= 0.6); a motif =
    a cluster of >= 2. Per block: share of its short interruptions that belong to a motif; null = the same share for random genome pieces
    of the same lengths taken outside the blocks; Beta(1,1) prior updated with the matches, P(rate > null).
 5. Spacing: distance between consecutive interruptions of the same motif in a block (median), as a check for a regular period.
 6. Entropy: median dinucleotide entropy of 20-bp windows over the whole block (tracts + interruptions).
 Call per block: compound repeat (short interruptions recur: >= 2 recurring, P > null >= 0.95), microsatellite block (interruptions do
 not recur, or only substitutions).
Outputs extras/ACn_split_check/<array>_seqint_{interruptions,motifs,blocks}.tsv and _seqint.png
usage: sequence_interruptions.py [array=Mac_SAT01513] [flank=5000]"""
import sys, os, csv, math, random, collections, shutil
import numpy as np, edlib
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import io, plot, seq as sq
A = sys.argv[1] if len(sys.argv) > 1 else 'Mac_SAT01513'; FLANK = int(sys.argv[2]) if len(sys.argv) > 2 else 5000; G = A.split('_')[0]; TAB = chr(9)
V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'; OUT = f'{V9}/extras/ACn_split_check'
MINTRACT, LONG, MATCH, NNULL, POINT = 12, 40, 80.0, 30, 4     # v2b: tracts >= 12 bp (short GT pieces inside a motif do not cut it); gaps <= 4 bp = point changes
for ext in ('tsv', 'png'):                                              # keep the first (inter-run) prototype for comparison
    o = f'{OUT}/{A}_entropy_recurrence.{ext}'; k = f'{OUT}/{A}_entropy_recurrence_interrun_v1.{ext}'
    if os.path.exists(o) and not os.path.exists(k): shutil.copy2(o, k)
R = [r for r in csv.DictReader(open(f'{V9}/run/cat59/59_catalogue_{G}.tsv'), delimiter=TAB) if r['array_id'] == A]
CH = R[0]['chrom']; X0 = min(int(r['start0']) for r in R) - FLANK; X1 = max(int(r['end']) for r in R) + FLANK
fa = io.Fasta(f'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa'); s = fa.get(CH, X0, X1); L = len(s)
# 1. tracts
st = np.zeros(L, np.int8)                                               # +1 GT/TG, -1 AC/CA, 0 none
for i in range(L - 2):
    if s[i] == s[i + 2] and s[i] != s[i + 1]:
        d = s[i:i + 2]
        if d in ('GT', 'TG'): st[i] = 1
        elif d in ('AC', 'CA'): st[i] = -1
tracts = []; i = 0
while i < L:
    if st[i] == 0: i += 1; continue
    j = i
    while j < L and st[j] == st[i]: j += 1
    e = min(L, j + 2)                                                   # the last 2 bases of a period-2 run belong to it
    if e - i >= MINTRACT: tracts.append([i, e, int(st[i])])
    i = j
merged = []
for t in tracts:                                                        # overlapping tracts of the same strand are one tract
    if merged and t[0] <= merged[-1][1] and t[2] == merged[-1][2]: merged[-1][1] = max(merged[-1][1], t[1])
    else: merged.append(t)
tracts = merged
# 2-3. gaps, blocks, interruptions
blocks = []; cur = [tracts[0]] if tracts else []
for t in tracts[1:]:
    if t[0] - cur[-1][1] <= LONG: cur.append(t)
    else: blocks.append(cur); cur = [t]
if cur: blocks.append(cur)
ints = []
for b, bl in enumerate(blocks):
    for x, y in zip(bl, bl[1:]):
        g0, g1 = x[1], y[0]; n = g1 - g0
        if n <= 0: continue
        kind = 'substitution' if n <= POINT else 'short interruption'
        strand = '+' if x[2] + y[2] > 0 else '-' if x[2] + y[2] < 0 else 'mixed'
        q = s[g0:g1]; qg = sq.rc(q) if strand == '-' else q
        ints.append(dict(block=b + 1, start0=X0 + g0, end=X0 + g1, length=n, kind=kind, flank_strand=strand, sequence=q, sequence_GT_orientation=qg, motif=''))
# 4. recurrence: cluster the short interruptions
def ident(a, b):
    sh, lo = (a, b) if len(a) <= len(b) else (b, a)
    if not sh or len(sh) / len(lo) < 0.6: return 0.0
    return 100 * (1 - edlib.align(sh, lo, mode='HW')['editDistance'] / len(sh))
SI = [k for k, r in enumerate(ints) if r['kind'] == 'short interruption']
par = {k: k for k in SI}
def f(x):
    while par[x] != x: par[x] = par[par[x]]; x = par[x]
    return x
for a_, k1 in enumerate(SI):
    for k2 in SI[a_ + 1:]:
        if f(k1) != f(k2) and ident(ints[k1]['sequence_GT_orientation'], ints[k2]['sequence_GT_orientation']) >= MATCH: par[f(k1)] = f(k2)
cl = collections.defaultdict(list)
for k in SI: cl[f(k)].append(k)
motifs = sorted([v for v in cl.values() if len(v) >= 2], key=len, reverse=True)
for m, v in enumerate(motifs, 1):
    for k in v: ints[k]['motif'] = f'M{m}'
# null: random pieces outside the blocks, same lengths, same clustering test against each other
inblock = np.zeros(L, bool)
for bl in blocks: inblock[bl[0][0]:bl[-1][1]] = True
outside = np.flatnonzero(~inblock); rng = random.Random(7)
def recur_share(seqs):
    hit = 0
    for i_, a in enumerate(seqs):
        if any(ident(a, b) >= MATCH for j_, b in enumerate(seqs) if j_ != i_): hit += 1
    return hit
brows = []
for b, bl in enumerate(blocks, 1):
    a0, a1 = bl[0][0], bl[-1][1]; mine = [ints[k] for k in SI if ints[k]['block'] == b]; n = len(mine)
    subs = sum(1 for r in ints if r['block'] == b and r['kind'] == 'substitution')
    k = recur_share([r['sequence_GT_orientation'] for r in mine]) if n >= 2 else 0
    nk = nn = 0
    if n >= 3:
        for _ in range(NNULL):
            ctrl = []
            for r in mine:
                p = int(outside[rng.randrange(len(outside))]); ctrl.append(s[p:p + r['length']])
            nk += recur_share(ctrl); nn += n
    p0 = (nk + 1) / (nn + 2) if nn else float('nan')
    pgt = float((np.random.default_rng(1).beta(1 + k, 1 + n - k, 20000) > p0).mean()) if n >= 3 else float('nan')
    w = s[a0:a1]; H = float(np.median([sq_ for sq_ in [(lambda q: -sum(v / sum(collections.Counter(q[i:i + 2] for i in range(len(q) - 1)).values()) * math.log2(v / sum(collections.Counter(q[i:i + 2] for i in range(len(q) - 1)).values())) for v in collections.Counter(q[i:i + 2] for i in range(len(q) - 1)).values()))(w[i:i + 20]) for i in range(0, max(1, len(w) - 20), 10)]]))
    sp = []
    for mname in {r['motif'] for r in mine if r['motif']}:
        pos = sorted(r['start0'] for r in mine if r['motif'] == mname); sp += list(np.diff(pos))
    call = ('compound repeat: short interruptions recur' if n >= 3 and k >= 2 and pgt >= 0.95 else
            'microsatellite block: interruptions do not recur' if n >= 1 else 'microsatellite block: substitutions only' if subs else 'pure microsatellite tract')
    brows.append(dict(block=b, start0=X0 + a0, end=X0 + a1, length_bp=a1 - a0, tracts=len(bl), substitutions=subs, short_interruptions=n, recurring=k,
                      recurring_share=round(k / n, 2) if n else float('nan'), null_share=round(p0, 3), P_above_null=round(pgt, 3), entropy=round(H, 2),
                      motifs=';'.join(sorted({r['motif'] for r in mine if r['motif']})), median_spacing_same_motif_bp=int(np.median(sp)) if sp else '', call=call))
io.write_table(f'{OUT}/{A}_seqint_interruptions.tsv', [tuple(r.values()) for r in ints], TAB.join(ints[0]) if ints else 'none')
io.write_table(f'{OUT}/{A}_seqint_blocks.tsv', [tuple(r.values()) for r in brows], TAB.join(brows[0]))
mrows = []
for m, v in enumerate(motifs, 1):
    rs = [ints[k] for k in v]; cons = collections.Counter(r['sequence_GT_orientation'] for r in rs).most_common(1)[0][0]
    mrows.append((f'M{m}', len(rs), len({r['block'] for r in rs}), int(np.median([r['length'] for r in rs])), sum(r['flank_strand'] == '+' for r in rs), sum(r['flank_strand'] == '-' for r in rs), cons))
io.write_table(f'{OUT}/{A}_seqint_motifs.tsv', mrows, TAB.join(['motif', 'copies', 'blocks', 'median_length_bp', 'on_GT_strand', 'on_AC_strand', 'most_common_sequence_GT_orientation']))
big = [r for r in brows if r['length_bp'] >= 300]
print(f'{CH} {X0:,}-{X1:,}: {len(tracts)} GT/AC tracts, {len(blocks)} blocks ({len(big)} of >= 300 bp); substitutions {sum(r["kind"] == "substitution" for r in ints)}, short interruptions {len(SI)}, motifs (>= 2 copies) {len(motifs)}')
for m in mrows[:8]: print('  motif', m)
for r in big: print(f"  block {r['start0']:,}-{r['end']:,} {r['length_bp']:>6} bp: subst {r['substitutions']:3d} short {r['short_interruptions']:3d} recurring {r['recurring']:3d} ({r['recurring_share']}) null {r['null_share']} P {r['P_above_null']} entropy {r['entropy']} motifs {r['motifs'][:30]} spacing {r['median_spacing_same_motif_bp']} -> {r['call']}")
# figure: entropy vs recurrence, blocks >= 300 bp
plt = plot.setup(); fig, ax = plt.subplots(figsize=(8.3, 5.8)); C = {'compound repeat: short interruptions recur': '#C2410C', 'microsatellite block: interruptions do not recur': '#7A8B99', 'microsatellite block: substitutions only': '#BBBBBB', 'pure microsatellite tract': '#DDDDDD'}
for r in big:
    y = r['recurring_share'] if r['short_interruptions'] >= 3 else -0.05
    ax.scatter(r['entropy'], y, s=15 + r['length_bp'] / 40, color=C[r['call']], alpha=0.85, edgecolor='black', lw=0.4)
    ax.annotate(f"{r['start0'] / 1e3:.1f} kb", (r['entropy'], y), fontsize=6.5, xytext=(4, 3), textcoords='offset points')
nul = [r['null_share'] for r in big if r['null_share'] == r['null_share']]
if nul: ax.axhline(float(np.mean(nul)), color='#555', ls=':', lw=0.8)
ax.set_xlabel('X AXIS = median dinucleotide entropy of the block (bits, max 4)', fontsize=8, fontweight='bold'); ax.set_ylabel('Y AXIS = share of the short interruptions (5-40 bp)\nthat recur in the block (below 0 = fewer than 3)', fontsize=8)
ax.legend(handles=[plt.matplotlib.patches.Patch(color=v, label=k) for k, v in C.items()] + [plt.matplotlib.lines.Line2D([], [], color='#555', ls=':', label='null: random genome pieces, same lengths')], fontsize=7, frameon=False, loc='upper right')
ax.set_title(f'{A}: GT/AC blocks of >= 300 bp, interruptions read from the sequence (not from run boundaries); size = block length', loc='left', fontsize=8.5, fontweight='bold')
plot.provenance(fig, f'genome {CH}; tracts = period-2 GT/AC runs >= {MINTRACT} bp; interruptions 5-{LONG} bp; motif = >= {MATCH:.0f} % identity, either strand; code/sequence_interruptions.py, 2026-11-20. Prototype v2.')
fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(f'{OUT}/{A}_seqint.png', dpi=plot.DPI)
