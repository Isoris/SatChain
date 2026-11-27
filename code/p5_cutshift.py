"""p5_cutshift.py (2026-11-17, pattern 5): does the cut-following 'edge excess' of cut_shift_test.py come from boundary tiles?
Same measure and same runs as code/cut_shift_test.py (rare change = base held by < 5 % of the copies at that position; 'original' =
step-03 copies projected circularly on the family representative; 'recut k' = copies cut again k sub-units later from touching pairs),
repeated on subsets of the copies defined by the flag table of p5_extract.py:
  all                 as cut_shift_test.py
  no rank 1           without the tile at each segment end
  no rank 1-2         without the two tiles at each segment end
  clean               rank >= 3, in frame, not on a step-03 window edge, in a segment (a recut copy needs both of its tiles clean)
  only boundary       the complement of 'clean'
For each run: rare changes per 1,000 copies in the first W = unit / 6 positions after the cut, in the rest of the unit, their ratio,
and the share of the rare changes of the first W positions (all copies) that sit in copies that are not clean.
Output <dir>/T7_cutshift_<family>.tsv (+ per-position profile T7_cutshift_<family>_profile.tsv, per-copy counts T7_cutshift_<family>_copies.tsv;
a recut copy lists its two tiles separated by ;)
usage: p5_cutshift.py <G> <family> <start2,start3,... 1-based> <dir> [MINID=80]"""
import sys, os, csv
import numpy as np
V = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path.insert(0, os.path.join(V, 'code'))
import denovo_final as df
csv.field_size_limit(1 << 30)
G, F = sys.argv[1:3]; ST = [int(x) - 1 for x in sys.argv[3].split(',')]; OUT = sys.argv[4]; MINID = float(sys.argv[5]) if len(sys.argv) > 5 else 80.0
D = f'{V}/denovo_final_2026-11-17/{G}'
fam = next(r for r in csv.DictReader(open(f'{D}/families.tsv'), delimiter='\t') if r['family'] == F)
ref = next(r['sequence'] for r in csv.DictReader(open(f'{D}/support.tsv'), delimiter='\t') if r['array_id'] + '|' + r['monomer_class'] == fam['representative']); L = len(ref); W = L // 6
cls = {(r['array_id'], r['monomer_class']) for r in csv.DictReader(open(f'{D}/classes_families.tsv'), delimiter='\t') if r['family'] == F}; arrs = {a for a, _ in cls}
flag = {}
with open(f'{OUT}/p5_flag_table_{G}.tsv', newline='') as fh:
    for r in csv.DictReader(fh, delimiter='\t'):
        if r['array_id'] in arrs: flag[(r['array_id'], int(r['start0']))] = (int(r['rank_end']), int(r['in_frame']), int(r['window_edge_tile']), int(r['seg_n']), r['frame_problem'], r['monomer_class'], r['nearer_end'], r['boundary_type'], r['core_div_pct'])
cop = []
for d in (f'{V}/out/fClaHyb_{G}_satellites', f'{V}/new03_{G}'):
    with open(d + '/03_monomer_copies.tsv', newline='') as fh:
        rd = csv.reader(fh, delimiter='\t'); h = next(rd); I = {x: h.index(x) for x in ('array_id', 'monomer_class', 'genomic_start_0based', 'genomic_end', 'strand', 'best_alignment_identity', 'complete_or_truncated', 'sequence')}
        for r in rd:
            if r[I['array_id']] not in arrs: continue
            try: idn = float(r[I['best_alignment_identity']])
            except ValueError: idn = 0.0
            ok = (r[I['array_id']], r[I['monomer_class']]) in cls and r[I['complete_or_truncated']] == 'complete' and idn >= MINID
            fl = flag.get((r[I['array_id']], int(r[I['genomic_start_0based']])), (0, 0, 0, 0, 'not_in_a_segment', '', '', '', ''))
            cop.append((r[I['array_id']], int(r[I['genomic_start_0based']]), int(r[I['genomic_end']]), r[I['strand']], ok, r[I['sequence']].upper(), fl + (int(r[I['genomic_start_0based']]), len(r[I['sequence']]))))
cop.sort(key=lambda c: c[:3])
SUB = {'all': lambda f: True, 'no rank 1': lambda f: f[0] != 1, 'no rank 1-2': lambda f: f[0] not in (1, 2), 'clean': lambda f: f[0] >= 3 and f[1] == 1 and f[2] == 0, 'only boundary': lambda f: not (f[0] >= 3 and f[1] == 1 and f[2] == 0)}
def rare_matrix(M):
    """bool matrix: the copy carries a rare base (< 5 % of the copies read) at the position; and positions read"""
    R = np.zeros(M.shape, bool); ok = M < 4
    for j in range(M.shape[1]):
        col = M[:, j]; o = ok[:, j]
        if o.sum() < 30: continue
        cnt = np.bincount(col[o], minlength=4); rb = [b for b in range(4) if 0 < cnt[b] < 0.05 * o.sum()]
        if rb: R[:, j] = o & np.isin(col, rb)
    return R, ok
runs = {}
use = [c for c in cop if c[4]]; runs['original'] = (0, np.array([df.project(ref, c[5]) for c in use]), [(c[6],) for c in use])
for k, s in enumerate(ST, 1):
    new = []; fl = []
    for i in range(len(cop) - 1):
        a, b = cop[i], cop[i + 1]
        if not (a[4] and b[4] and a[0] == b[0] and a[2] == b[1] and a[3] == b[3]): continue
        x, y = (a, b) if a[3] == '+' else (b, a); new.append(x[5][s:] + y[5][:s]); fl.append((x[6], y[6]))
    refk = ref[s:] + ref[:s]; Mk = np.array([df.project(refk, q) for q in new]); runs[f'recut at {s + 1}'] = (s, np.c_[Mk[:, L - s:], Mk[:, :L - s]], fl)
rows = []; prof = {}; percopy = []
for name, (s, M, fl) in runs.items():
    pos = (np.arange(L) - s) % L; first = pos < W
    for sub, fn in SUB.items():
        keep = np.array([all(fn(f) for f in fs) for fs in fl])
        if keep.sum() < 30: rows.append([F, name, sub, int(keep.sum())] + ['NA'] * 5); continue
        R, ok = rare_matrix(M[keep]); a_ = 1000 * R[:, first].sum() / max(ok[:, first].sum(), 1); b_ = 1000 * R[:, ~first].sum() / max(ok[:, ~first].sum(), 1)
        prof[(name, sub)] = 1000 * R.sum(0) / np.maximum(ok.sum(0), 1)
        sing = np.zeros(M.shape[1]); Mk_ = M[keep]
        for j in range(L):
            col = Mk_[:, j]; col = col[col < 4]
            if len(col) >= 30: sing[j] = 1000 * (np.bincount(col, minlength=4) == 1).sum() / len(col)
        rows.append([F, name, sub, int(keep.sum()), f'{a_:.2f}', f'{b_:.2f}', f'{a_ / b_:.2f}' if b_ else 'NA', f'{sing[first].mean():.2f}', f'{sing[~first].mean():.2f}'])
    # where do the rare changes of the first W positions (all copies) sit?
    R, ok = rare_matrix(M); clean = np.array([all(SUB['clean'](f) for f in fs) for fs in fl]); r1 = np.array([any(f[0] == 1 for f in fs) for fs in fl]); r12 = np.array([any(f[0] in (1, 2) for f in fs) for fs in fl])
    tot = R[:, first].sum(); totr = R[:, ~first].sum()
    for i, fs in enumerate(fl):
        percopy.append([F, name, ';'.join(str(f[9]) for f in fs), ';'.join(str(f[10]) for f in fs), ';'.join(f[5] for f in fs), ';'.join(str(f[0]) for f in fs), ';'.join(f[6] for f in fs), ';'.join(f[7] for f in fs), ';'.join(f[4] for f in fs), ';'.join(str(f[2]) for f in fs), ';'.join(f[8] for f in fs),
                        int(clean[i]), int(R[i, first].sum()), int(R[i, ~first].sum()), int((M[i] == 4).sum())])
    rows.append([F, name, 'SHARE of the rare changes in the first W positions carried by copies that are not clean / with a rank-1 tile / with a rank-1 or 2 tile (share of copies)', len(fl),
                 f'{R[~clean][:, first].sum() / max(tot, 1):.3f} ({(~clean).mean():.3f})', f'{R[r1][:, first].sum() / max(tot, 1):.3f} ({r1.mean():.3f})', f'{R[r12][:, first].sum() / max(tot, 1):.3f} ({r12.mean():.3f})',
                 f'rest of unit: not clean {R[~clean][:, ~first].sum() / max(totr, 1):.3f}', f'rare changes first W {int(tot)}, rest {int(totr)}'])
with open(f'{OUT}/T7_cutshift_{F}.tsv', 'w', newline='\n') as fh:
    fh.write(f'family\trun\tsubset\tn_copies\trare_per_1000_first_{W}_positions_after_cut\trare_per_1000_rest_of_unit\tratio\tsingletons_per_1000_first\tsingletons_per_1000_rest\n')
    for r in rows: fh.write('\t'.join(map(str, r)) + '\n'); print('\t'.join(map(str, r)))
with open(f'{OUT}/T7_cutshift_{F}_profile.tsv', 'w', newline='\n') as fh:
    ks = list(prof); fh.write('unit_position_1based\t' + '\t'.join(f'{a} | {b}' for a, b in ks) + '\n')
    for j in range(L): fh.write(f'{j + 1}\t' + '\t'.join(f'{prof[k][j]:.2f}' for k in ks) + '\n')
with open(f'{OUT}/T7_cutshift_{F}_copies.tsv', 'w', newline=chr(10)) as fh:
    fh.write(chr(9).join(['family', 'run', 'start0', 'length', 'monomer_class', 'rank_end', 'nearer_end', 'boundary_type', 'frame_problem', 'window_edge_tile', 'core_div_pct', 'clean', 'rare_changes_first_W', 'rare_changes_rest', 'positions_without_base']) + chr(10))
    for r in percopy: fh.write(chr(9).join(map(str, r)) + chr(10))
