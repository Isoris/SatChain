"""p3_01_spacers_junctions.py (2026-11-17, pattern 3): every spacer of every composite locus of the 03 satellites (both genomes), with
the junctions read at base resolution and reported in ONE common monomer frame.
Loci: architecture_2026-11-17/loci.tsv, class P or I, >= 3 units, dominant family MacSat03 / MacSat162 / MacSat10002 / GarSat03.
WHY NOT THE CATALOGUE RUN ENDS: they overshoot or undershoot the satellite by hundreds of bp to > 1.5 kb in many loci (Mac LG05: the
runs contain spacer pieces filed as 50-copy 'families'), so blocks are found here from the sequence:
  rulers  = class consensuses of the locus for every 03-like family (master inside the doubled representative >= 0.66 identity; random
            pairs ~0.55), rotated and oriented onto the master (MacSat03 family representative, 231 bp), each with an explicit
            coordinate map ruler position -> master position (global alignment);
  scan    = 60-bp windows every 30 bp over the locus +- 3 kb, edit distance to the tiled rulers on both strands (random DNA: ~25 of 60);
  block   = windows with <= 12 edits (>= 80 %), same strand, holes <= 300 bp closed, >= 600 bp;
  spacer  = between two consecutive blocks, >= 1,000 bp.
Junctions are read by p3_02 on the consensus of each locus (one decision per locus, projected to every unit).
Outputs: blocks.tsv, gaps.tsv (one row per gap between blocks), rulers.tsv, scan_profiles.tsv.
usage: p3_01_spacers_junctions.py"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from p3_common import *
master = load_reps('Mac')['MacSat03']; LM = len(master)
BL = []; JN = []; RU = []; PR = []
for G in GEN:
    fx = Fasta(FA(G)); reps = load_reps(G); loc = locus_class_consensus(G); like = {}
    for f, s in reps.items():
        if 150 <= len(s) <= 760: like[f] = max(hw(master, t + t + (t if len(t) < 2 * LM else ''))[0] for t in (s, rc(s))) >= 0.66
    for lc in target_loci():
        if lc['genome'] != G: continue
        a = lc['locus_id']; dom = lc['dominant_family']; chrom = lc['chrom']; s0 = max(0, int(lc['start0']) - 3000); e0 = int(lc['end']) + 3000
        fams = [dom] + sorted({f for (aa, f) in loc if aa == a and like.get(f) and f != dom})
        rulers = []
        for f in fams:
            s = loc.get((a, f)) or reps[f]; s2, idn, o = rotate_to(master, s); mp, i2 = frame_map(master, s2); rulers.append((f, s2, mp))
            RU.append(dict(genome=G, locus=a, chrom=chrom, family=f, ruler_bp=len(s2), identity_to_master=round(idn, 3), map_identity=round(i2, 3), ruler=s2, map=','.join(map(str, mp))))
        seq = fx.get(chrom, s0, e0); T = [(t * (60 // len(t) + 3)) for f, r_, m_ in rulers[:3] for t in (r_, rc(r_))]; n = (len(seq) - 60) // 30 + 1
        ed = np.full((n, 2), 60, int)
        for i in range(n):
            W = seq[i * 30:i * 30 + 60]
            if 'N' in W: continue
            for q, t in enumerate(T):
                d = edlib.align(W, t, mode='HW', task='distance', k=24)['editDistance']
                if d >= 0 and d < ed[i, q % 2]: ed[i, q % 2] = d
        st = np.where(ed.min(1) <= 12, np.where(ed[:, 0] <= ed[:, 1], 1, -1), 0); blocks = []
        for i in np.nonzero(st)[0]:
            p = s0 + i * 30
            if blocks and blocks[-1][2] == st[i] and p - blocks[-1][1] <= 300: blocks[-1][1] = p + 60
            else: blocks.append([p, p + 60, int(st[i])])
        # a short opposite-strand hit inside a block must not cut it: keep blocks >= 600 bp, then merge same-strand neighbours <= 300 bp apart
        blocks = [b for b in blocks if b[1] - b[0] >= 600]; mb = []
        for b in blocks:
            if mb and mb[-1][2] == b[2] and b[0] - mb[-1][1] <= 300: mb[-1][1] = b[1]
            else: mb.append(b)
        blocks = mb
        for i, b in enumerate(blocks): BL.append(dict(genome=G, locus=a, chrom=chrom, block=i + 1, start0=b[0], end=b[1], bp=b[1] - b[0], strand='+' if b[2] == 1 else '-'))
        for i in range(0, n, 2): PR.append(dict(genome=G, locus=a, pos0=s0 + i * 30, ed_plus=int(ed[i, 0]), ed_minus=int(ed[i, 1])))
        for i in range(len(blocks) - 1):
            e1 = blocks[i][1]; s2 = blocks[i + 1][0]; gap = s2 - e1; same = blocks[i][2] == blocks[i + 1][2]
            JN.append(dict(genome=G, locus=a, chrom=chrom, locus_class=lc['arch_class'], candidate_centromere_array=lc['candidate_centromere_array'], dominant_family=dom, subfamily=lc['variant1'], gap_index=i + 1,
                           scan_left_end0=e1, scan_right_start0=s2, scan_gap_bp=gap, left_block_bp=blocks[i][1] - blocks[i][0], right_block_bp=blocks[i + 1][1] - blocks[i + 1][0],
                           left_block_strand='+' if blocks[i][2] == 1 else '-', right_block_strand='+' if blocks[i + 1][2] == 1 else '-',
                           kind=('spacer' if same else 'spacer_between_opposite_strands') if gap >= 1000 else ('short_gap' if same else 'strand_switch_no_spacer')))
        k = collections.Counter(j['kind'] for j in JN if j['locus'] == a); g = [j['scan_gap_bp'] for j in JN if j['locus'] == a and j['scan_gap_bp'] >= 1000]
        print(f"{a} {chrom[-4:]} {dom} {lc['variant1'].split('.')[-1]:>3s} blocks {len(blocks)} {dict(k)} gap median {int(np.median(g)) if g else 0}", flush=True)
wr(f'{OUT}/gaps.tsv', JN); wr(f'{OUT}/blocks.tsv', BL); wr(f'{OUT}/rulers.tsv', RU); wr(f'{OUT}/scan_profiles.tsv', PR)
