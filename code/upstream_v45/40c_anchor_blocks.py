#!/usr/bin/env python3
"""
40c_anchor_blocks.py  -- collapse rare-k-mer anchors (40_*_anchors.tsv.gz) into
BLOCKS: maximal runs of anchors on the same diagonal (pos_b - pos_a constant
for same orientation, pos_b + pos_a constant for opposite) whose consecutive
pos_a differ by <= --max-step bp. One block = one exactly shared stretch
(length = span + k). Collinearity is then measured on blocks, not on k-mers,
so a single short identical island cannot masquerade as a collinear alignment.

Outputs (same directory): <label>_k<k>_blocks.tsv per anchor file and
40c_block_summary.tsv: label, k, n_anchors, n_blocks, longest_block_bp,
median_block_bp, blocks_ge_1kb, bp_in_blocks, collinear_blocks (LIS over block
order, best orientation), self_offdiagonal_bp (self mode: blocks off the main
diagonal, i.e. internal duplicated segments).
"""
import argparse, bisect, csv, glob, gzip, os, re


def lis(x):
    t = []
    for v in x:
        i = bisect.bisect_left(t, v)
        if i == len(t): t.append(v)
        else: t[i] = v
    return len(t)


def blocks_from(anchors, k, max_step):
    by = {}
    for pa, pb, o in anchors:
        key = (o, pb - pa if o == '+' else pb + pa)
        by.setdefault(key, []).append((pa, pb))
    out = []
    for (o, d), pts in by.items():
        pts.sort()
        s = prev = pts[0]
        for p in pts[1:]:
            if p[0] - prev[0] <= max_step: prev = p; continue
            out.append((s[0], prev[0] + k, s[1], prev[1], o)); s = prev = p
        out.append((s[0], prev[0] + k, s[1], prev[1], o))
    out.sort()
    return out


def segments_from(B, max_gap=2000, band=100):
    """chain exact blocks lying on the same diagonal (within +/- band bp) with
    gaps <= max_gap into duplicated SEGMENTS (identity-diverged copies)"""
    groups = {}
    for b in B:
        d = (b[2] - b[0]) if b[4] == '+' else (b[2] + b[0])
        groups.setdefault((b[4], int(round(d / band))), []).append(b)
    segs = []
    for (o, _), bs in groups.items():
        bs.sort()
        s = bs[0]; end = s[1]; n = 1; cov = s[1] - s[0]
        for b in bs[1:]:
            if b[0] - end <= max_gap: end = max(end, b[1]); n += 1; cov += b[1] - b[0]
            else: segs.append((s[0], end, s[2], o, n, cov)); s = b; end = b[1]; n = 1; cov = b[1] - b[0]
        segs.append((s[0], end, s[2], o, n, cov))
    return sorted(segs)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--dir', required=True); ap.add_argument('--max-step', type=int, default=1)
    ap.add_argument('--max-gap', type=int, default=2000, help='gap tolerance when chaining exact blocks into segments')
    ap.add_argument('--suffix', default='')
    a = ap.parse_args()
    rows = []
    for f in sorted(glob.glob(os.path.join(a.dir, '*_anchors.tsv.gz'))):
        m = re.match(r'(.+)_k(\d+)_anchors\.tsv\.gz$', os.path.basename(f))
        label, k = m.group(1), int(m.group(2))
        with gzip.open(f, 'rt') as fh:
            next(fh); anchors = [(int(x), int(y), o.strip()) for x, y, o in (l.split('\t') for l in fh)]
        B = blocks_from(anchors, k, a.max_step)
        with open(f.replace('_anchors.tsv.gz', '_blocks.tsv'), 'w', newline='') as fh:
            w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(['a_start', 'a_end', 'b_start', 'b_end_anchor', 'orientation', 'length_bp'])
            for b in B: w.writerow(list(b) + [b[1] - b[0]])
        L = sorted(b[1] - b[0] for b in B)
        self_mode = label.startswith('S_')
        if self_mode:
            off = [b for b in B if abs(b[2] - b[0]) > 100]
            same = [b for b in off if b[4] == '+']
        else:
            off = B
        same = [b[2] for b in B if b[4] == '+']; opp = [-b[2] for b in B if b[4] == '-']
        S = segments_from([b for b in B if not self_mode or abs(b[2] - b[0]) > 100], max_gap=a.max_gap)
        if self_mode: S = [x for x in S if x[0] < x[2]]          # one triangle of the symmetric self plot
        SL = sorted(x[1] - x[0] for x in S if x[4] >= 3)          # segments supported by >= 3 exact blocks
        with open(f.replace('_anchors.tsv.gz', '_segments' + a.suffix + '.tsv'), 'w', newline='') as fh:
            w = csv.writer(fh, delimiter='\t', lineterminator='\n')
            w.writerow(['a_start', 'a_end', 'b_start', 'orientation', 'n_exact_blocks', 'exact_bp', 'span_bp', 'exact_fraction'])
            for x in S: w.writerow([x[0], x[1], x[2], x[3], x[4], x[5], x[1] - x[0], round(x[5] / max(1, x[1] - x[0]), 4)])
        rows.append([label, k, len(anchors), len(B), (L[-1] if L else 0), (L[len(L) // 2] if L else 0), sum(1 for x in L if x >= 1000),
                     sum(L), max(lis(same), lis(opp)) if B else 0,
                     (sum(b[1] - b[0] for b in off) // 2 if self_mode else 'NA'),
                     len(SL), (SL[-1] if SL else 0), sum(1 for x in SL if x >= 5000), sum(SL)])
    with open(os.path.join(a.dir, '40c_block_summary' + a.suffix + '.tsv'), 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(['label', 'k', 'n_anchors', 'n_blocks', 'longest_block_bp', 'median_block_bp', 'blocks_ge_1kb', 'bp_in_blocks',
                    'collinear_blocks', 'self_offdiagonal_duplicated_bp', 'n_segments_ge3_blocks', 'longest_segment_bp',
                    'segments_ge_5kb', 'bp_in_segments'])
        w.writerows(rows)
    print(f'    {len(rows)} anchor files collapsed into blocks -> 40c_block_summary.tsv')


if __name__ == '__main__':
    main()
