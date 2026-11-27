"""p5_junctions.py (2026-11-17, pattern 5): the segment ends themselves, from p5_segments_<G>.tsv (segments of >= 4 tiles).
Per genome, boundary type and end: number of ends, share with flank inside the end tile (boundary placed too far out), median flank bp,
share where homology to the reference continues beyond the boundary (>= 8 bp; >= half a unit = a degenerate monomer lies beyond the
run end), and for interruptions with the same orientation on both sides and exact ends on both sides the phase step across the
interruption (0 = the satellite resumes at the next base of the monomer: clean insertion; -k = k bases repeated on both sides, as a
target-site duplication would give; +k = k bases missing; |step| > 20 = the two sides are not one interrupted monomer).
Output <dir>/T8_segment_ends.tsv. usage: p5_junctions.py <dir>"""
import sys, csv, collections
import numpy as np
D = sys.argv[1]; rows = []
for G in ('Gar', 'Mac'):
    g = collections.defaultdict(list)
    for r in csv.DictReader(open(f'{D}/p5_segments_{G}.tsv'), delimiter='\t'):
        if int(r['seg_n']) >= 4: g[(r['boundary'], r['segment_end'])].append(r); g[('ALL', r['segment_end'])].append(r)
    for (b, e), L in sorted(g.items()):
        n = len(L); tail = np.array([int(r['tail_inside_bp']) for r in L]); ext = np.array([int(r['extension_outside_bp']) for r in L]); u = np.array([int(r['ref_len']) for r in L])
        st = np.array([int(r['phase_step_across']) for r in L if r['phase_step_across'] != '']); fc = np.array([int(r['flank_cluster_size']) for r in L])
        rows.append([G, b, e, n, f'{(tail > 0).mean():.3f}', int(np.median(tail[tail > 0])) if (tail > 0).any() else 0, f'{(ext >= 8).mean():.3f}', f'{(ext >= 0.5 * u).mean():.3f}', f'{((tail == 0) & (ext == 0)).mean():.3f}', f'{(fc >= 3).mean():.3f}', len(st)] +
                    ([f'{(st == 0).mean():.3f}', f'{((st < 0) & (st >= -20)).mean():.3f}', f'{((st > 0) & (st <= 20)).mean():.3f}', f'{(abs(st) > 20).mean():.3f}', ';'.join(f'{k}:{v}' for k, v in collections.Counter(st[(st < 0) & (st >= -20)].tolist()).most_common(5))] if len(st) else ['NA'] * 5))
with open(f'{D}/T8_segment_ends.tsv', 'w', newline='\n') as fh:
    fh.write('genome\tboundary_type\tend\tn_ends\tshare_flank_inside_end_tile\tmedian_flank_bp\tshare_homology_continues_beyond\tshare_degenerate_monomer_beyond(>=0.5_unit)\tshare_exact_end\tshare_junction_sequence_seen_3_times\tn_phase_steps\tshare_step_0\tshare_step_-1..-20_(repeat_at_both_sides)\tshare_step_+1..+20_(bases_missing)\tshare_other_phase\ttop_negative_steps\n')
    for r in rows: fh.write('\t'.join(map(str, r)) + '\n'); print(' | '.join(map(str, r)))
