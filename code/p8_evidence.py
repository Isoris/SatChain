#!/usr/bin/env python
"""p8_evidence.py (2026-11-17, pattern 8): independent evidence at the breakpoints of the strand switches (switches.tsv).

(a) AGP: distance from the breakpoint interval to the nearest assembly gap (= contig join) of fClaHyb_v1.0_both.agp.
(b) PAFs of the other assemblies of the same parents on the same reference (remap_2026-11/paf: CGA Flye contigs / edges, CGA
    hifiasm unitigs x 2, CMA Flye contigs, CMA hifiasm unitigs): alignments (any tp, mapq as given) that cross the whole breakpoint
    interval with >= FLANK bp on both sides in ONE alignment block (the other assembly has the same structure), and alignments that
    END within END_BP of the interval (the other assembly breaks there).
    An alignment end is a CONTIG END when the contig stops there (within CONTIG_END_BP of its end; 5 kb, because unitig ends in
    arrays often carry a few kb that do not align) or a BREAK INSIDE THE CONTIG when the contig goes on.
(c) Hi-C (full-depth pairs, D:/hic_full_2026-11-10/build_full/short.txt, deduplicated, no MAPQ column): for every inverted block of
    >= HIC_MIN_BLOCK bp, contacts of the flank next to the block (D bp) with the near part of the block (D bp) and with the far
    part; D = min(block / 2, 50 kb). Orientation as assembled predicts near > far; a block that should be flipped gives far > near.
Streams every file once; nothing is kept but counts. READ-ONLY except the output folder.
"""
import sys, os, csv, collections, datetime, math, glob
csv.field_size_limit(1 << 30)
V = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(V, 'patterns_2026-11-17', 'P8_strand_switches')
PAFDIR = 'F:/data/manuscript_ready/_fusion_fission/junctions/remap_2026-11/paf'
AGP = 'D:/HIC_SHARE_fClaHyb_full_2026-11-10/fClaHyb_v1.0_both.agp'
HIC = 'D:/hic_full_2026-11-10/build_full/short.txt'
FLANK, END_BP, HIC_MIN_BLOCK, HIC_D, CONTIG_END_BP = 2000, 500, 20000, 50000, 5000
def log(*a): print(datetime.datetime.now().strftime('%H:%M:%S'), *a, flush=True)
def rd(p): return list(csv.DictReader(open(p, newline=''), delimiter='\t'))
def wr(name, rows):
    cols = []
    for r in rows:
        for c in r:
            if c not in cols: cols.append(c)
    with open(os.path.join(OUT, name), 'w', newline='') as fh:
        w = csv.DictWriter(fh, cols, delimiter='\t'); w.writeheader(); w.writerows(rows)
def binom_p(k, n):
    """two-sided exact binomial p for k of n at 0.5"""
    if n == 0: return 1.0
    pk = [math.comb(n, i) * 0.5 ** n for i in range(n + 1)] if n <= 2000 else None
    if pk is None:
        z = abs(k - n / 2) / math.sqrt(n / 4); return math.erfc(z / math.sqrt(2))
    return min(1.0, sum(p for p in pk if p <= pk[k] * (1 + 1e-9)))

def main():
    SW = rd(os.path.join(OUT, 'switches.tsv')); BL = rd(os.path.join(OUT, 'inverted_blocks.tsv'))
    for s in SW: s['lo'] = min(int(s['left_arm_end']), int(s['right_arm_start'])); s['hi'] = max(int(s['left_arm_end']), int(s['right_arm_start']))
    # ---- (a) AGP gaps
    gaps = collections.defaultdict(list)
    if os.path.exists(AGP):
        for l in open(AGP):
            f = l.rstrip('\n').split('\t')
            if len(f) > 5 and f[4] == 'N': gaps[f[0]].append((int(f[1]) - 1, int(f[2])))
    bych = collections.defaultdict(list)
    for s in SW: bych[s['chrom']].append(s)
    # ---- (b) PAFs
    span = collections.defaultdict(lambda: collections.defaultdict(list)); ends = collections.defaultdict(collections.Counter); kinds = collections.defaultdict(collections.Counter); cend_asm = collections.defaultdict(set); asms = []
    for p in sorted(glob.glob(os.path.join(PAFDIR, '*_vs_ref.paf'))):
        asm = os.path.basename(p).replace('_vs_ref.paf', ''); asms.append(asm); n = 0
        with open(p, 'rb') as fh:
            for l in fh:
                f = l.split(b'\t', 12)
                if len(f) < 12: continue
                c = f[5].decode()
                if c not in bych: continue
                ts, te = int(f[7]), int(f[8]); n += 1
                for s in bych[c]:
                    if ts <= s['lo'] - FLANK and te >= s['hi'] + FLANK:
                        span[s['switch_id']][asm].append((min(s['lo'] - ts, te - s['hi']), f[0].decode(), f[4].decode(), int(f[11]), int(f[10])))
                    for refend, at_start in ((ts, True), (te, False)):
                        if abs(refend - s['lo']) <= END_BP or abs(refend - s['hi']) <= END_BP:
                            ends[s['switch_id']][asm] += 1; ql, qs, qe = int(f[1]), int(f[2]), int(f[3]); plus = f[4] == b'+'
                            qpos = (qs if plus else qe) if at_start else (qe if plus else qs)          # query coordinate that sits at this reference end
                            ce = qpos <= CONTIG_END_BP or ql - qpos <= CONTIG_END_BP
                            kinds[s['switch_id']]['contig_end' if ce else 'break_inside_contig'] += 1
                            if ce: cend_asm[s['switch_id']].add(asm)
        log(asm, n, 'alignments on chromosomes with switches')
    rows = []
    for s in SW:
        g = gaps.get(s['chrom'], []); d = min((0 if (a <= s['hi'] and b >= s['lo']) else min(abs(a - s['hi']), abs(b - s['lo'])) for a, b in g), default='')
        pre = 'CGA' if s['genome'] == 'Gar' else 'CMA'; mine = [a for a in asms if a.startswith(pre)]
        r = dict(switch_id=s['switch_id'], genome=s['genome'], locus_id=s['locus_id'], chrom=s['chrom'], breakpoint_lo=s['lo'], breakpoint_hi=s['hi'], distance_to_nearest_AGP_gap_bp=d,
                 n_assemblies_tested=len(mine), n_assemblies_spanning=0, spanning_assemblies='', best_min_flank_bp=0, n_assemblies_with_alignment_end=0, alignment_end_assemblies='')
        sp = []; best = 0
        for a in mine:
            v = span[s['switch_id']].get(a, [])
            if v:
                b = max(v); best = max(best, b[0]); sp.append(f"{a}({len(v)} aln; best {b[1]} {b[2]} flank {b[0]} mapq {b[3]})")
            r[f'span_{a.replace(pre + "_", "")}'] = len(v)
        en = [f'{a}({ends[s["switch_id"]][a]})' for a in mine if ends[s['switch_id']][a]]
        r['alignment_ends_at_contig_end'] = kinds[s['switch_id']]['contig_end']; r['alignment_ends_inside_contig'] = kinds[s['switch_id']]['break_inside_contig']
        r['n_assemblies_with_contig_end'] = len(cend_asm[s['switch_id']])
        r.update(n_assemblies_spanning=len(sp), spanning_assemblies='; '.join(sp), best_min_flank_bp=best, n_assemblies_with_alignment_end=len(en), alignment_end_assemblies='; '.join(en))
        fl = any('Flye' in x for x in sp); hf = any('hifiasm' in x for x in sp)
        r['paf_reading'] = ('spanned by Flye and hifiasm assemblies' if fl and hf else ('spanned by a Flye assembly' if fl else ('spanned by hifiasm unitigs only' if hf else (('not spanned; contigs of the other assemblies end at the breakpoint' if kinds[s['switch_id']]['contig_end'] >= kinds[s['switch_id']]['break_inside_contig'] else 'not spanned; alignments of the other assemblies break at the breakpoint inside their contigs') if en else 'not spanned'))))
        rows.append(r)
    wr('evidence_paf_agp.tsv', rows)
    # ---- (c) Hi-C
    tests = collections.defaultdict(list); hrows = []
    for b in BL:
        bp = int(b['block_bp'])
        if bp < HIC_MIN_BLOCK: continue
        s, e = int(b['block_start0']), int(b['block_end']); D = min(bp // 2, HIC_D)
        if b['left_switch']:
            sw = next(x for x in SW if x['switch_id'] == b['left_switch']); fe = sw['lo']
            tests[b['chrom']].append(dict(block=b, side='left', flank=(fe - D, fe), near=(s, s + D), far=(e - D, e), n_near=0, n_far=0, D=D))
        if b['right_switch']:
            sw = next(x for x in SW if x['switch_id'] == b['right_switch']); fs = sw['hi']
            tests[b['chrom']].append(dict(block=b, side='right', flank=(fs, fs + D), near=(e - D, e), far=(s, s + D), n_near=0, n_far=0, D=D))
    if os.path.exists(HIC) and tests:
        keys = {c.encode(): v for c, v in tests.items()}; n = 0
        with open(HIC, 'rb') as fh:
            for l in fh:
                f = l.split(b' ', 7)
                v = keys.get(f[1])
                if v is None or f[5] != f[1]: continue
                p1, p2 = int(f[2]), int(f[6]); n += 1
                for t in v:
                    a, b_ = t['flank']
                    if a <= p1 < b_: q = p2
                    elif a <= p2 < b_: q = p1
                    else: continue
                    if t['near'][0] <= q < t['near'][1]: t['n_near'] += 1
                    elif t['far'][0] <= q < t['far'][1]: t['n_far'] += 1
        log('Hi-C pairs on test chromosomes', n)
        for c, v in tests.items():
            for t in v:
                b = t['block']; k, m = t['n_near'], t['n_far']; p = binom_p(k, k + m)
                rd_ = 'too few contacts' if k + m < 20 else ('orientation as assembled supported (near > far)' if k > m and p < 0.01 else ('block looks flipped (far > near)' if m > k and p < 0.01 else 'no difference'))
                hrows.append(dict(genome=b['genome'], locus_id=b['locus_id'], chrom=c, block_start0=b['block_start0'], block_end=b['block_end'], block_bp=b['block_bp'], side=t['side'],
                                  switch_id=b['left_switch'] if t['side'] == 'left' else b['right_switch'], window_bp=t['D'], flank=f"{t['flank'][0]}-{t['flank'][1]}",
                                  contacts_flank_near=k, contacts_flank_far=m, binomial_p=f'{p:.3g}', hic_reading=rd_))
    wr('evidence_hic.tsv', hrows) if hrows else open(os.path.join(OUT, 'evidence_hic.tsv'), 'w').write('no Hi-C pairs file or no block >= %d bp\n' % HIC_MIN_BLOCK)
    log('done', len(rows), 'switches;', len(hrows), 'Hi-C tests')
main()
