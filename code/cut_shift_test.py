"""cut_shift_test.py (2026-11-17, exploratory): is the excess of new changes at the start of the unit real, or an effect of where copies
are cut and lined up? (MacSat168: positions 1-120 of sub-unit 1 run 3-10x above the same ranges of sub-units 2 and 3.)
Rare change = a copy carries a base held by < 5 % of all copies at that position (same measure in every run, no grouping).
Runs, all reported per ORIGINAL unit position:
  original   copies as cut by step 03, lined up on the representative (start = unit position 1)
  ruler      same copies; the representative is rotated to start at sub-unit 2 (only the alignment ends move)
  recut k    the genome sequence is cut again k sub-units later: new copy = end of copy i from the new start + beginning of the next
             copy up to the new start (only pairs of copies that touch in the genome, same strand), lined up on the rotated ruler
If the excess follows the cut (appears just after the new start), it is an edge effect; if it stays at unit positions 1-120, it is real.
Output exploratory_context_2026-11-17/array_view/<family>_cut_shift_test.tsv / .png
usage: cut_shift_test.py <G> <family> <start2,start3,... 1-based sub-unit starts> [MINID=80]"""
import sys, os, csv
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import denovo_final as df
csv.field_size_limit(1 << 30)
G, F = sys.argv[1:3]; ST = [int(x) - 1 for x in sys.argv[3].split(',')]; MINID = float(sys.argv[4]) if len(sys.argv) > 4 else 80.0
R = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); D = f'{R}/denovo_final_2026-11-17/{G}'; OUT = f'{R}/exploratory_context_2026-11-17/array_view'
fam = next(r for r in csv.DictReader(open(f'{D}/families.tsv'), delimiter='\t') if r['family'] == F)
ref = next(r['sequence'] for r in csv.DictReader(open(f'{D}/support.tsv'), delimiter='\t') if r['array_id'] + '|' + r['monomer_class'] == fam['representative']); L = len(ref)
cls = {(r['array_id'], r['monomer_class']) for r in csv.DictReader(open(f'{D}/classes_families.tsv'), delimiter='\t') if r['family'] == F}; arrs = {a for a, _ in cls}; cop = []
for d in (f'{R}/out/fClaHyb_{G}_satellites', f'{R}/new03_{G}'):
    with open(d + '/03_monomer_copies.tsv', newline='') as fh:
        rd = csv.reader(fh, delimiter='\t'); h = next(rd); I = {x: h.index(x) for x in ('array_id', 'monomer_class', 'genomic_start_0based', 'genomic_end', 'strand', 'best_alignment_identity', 'complete_or_truncated', 'sequence', 'reverse_complemented')}
        for r in rd:
            if r[I['array_id']] not in arrs: continue
            try: idn = float(r[I['best_alignment_identity']])
            except ValueError: idn = 0.0
            ok = (r[I['array_id']], r[I['monomer_class']]) in cls and r[I['complete_or_truncated']] == 'complete' and idn >= MINID
            cop.append((r[I['array_id']], int(r[I['genomic_start_0based']]), int(r[I['genomic_end']]), r[I['strand']], ok, r[I['sequence']].upper(), r[I['reverse_complemented']]))
cop.sort(); print(F, 'copies in the arrays', len(cop), 'usable', sum(c[4] for c in cop), 'strands', {s: sum(1 for c in cop if c[3] == s) for s in '+-'}, 'reverse_complemented flags', {s: sum(1 for c in cop if c[6] == s) for s in {c[6] for c in cop}})
def rare(M):
    """per ruler position: rare changes per 1,000 copies read"""
    out = np.full(M.shape[1], np.nan)
    for j in range(M.shape[1]):
        col = M[:, j]; ok = col < 4
        if ok.sum() < 30: continue
        cnt = np.bincount(col[ok], minlength=4); out[j] = 1000 * sum(c for c in cnt if 0 < c < 0.05 * ok.sum()) / ok.sum()
    return out
res = {}
M0 = np.array([df.project(ref, c[5]) for c in cop if c[4]]); res['original'] = rare(M0)
s = ST[0]; ref2 = ref[s:] + ref[:s]; r2 = rare(np.array([df.project(ref2, c[5]) for c in cop if c[4]])); res['ruler shifted to sub-unit 2'] = np.r_[r2[L - s:], r2[:L - s]]
for k, s in enumerate(ST, 1):
    new = []
    for i in range(len(cop) - 1):
        a, b = cop[i], cop[i + 1]
        if not (a[4] and b[4] and a[0] == b[0] and a[2] == b[1] and a[3] == b[3]): continue
        x, y = (a, b) if a[3] == '+' else (b, a)            # stored sequences follow the unit orientation: on '-' the next unit is the genomic previous copy
        new.append(x[5][s:] + y[5][:s])
    refk = ref[s:] + ref[:s]; rk = rare(np.array([df.project(refk, q) for q in new])); res[f'recut at sub-unit {k + 1} (n {len(new)})'] = np.r_[rk[L - s:], rk[:L - s]]
bounds = [0] + ST + [L]; W = 40
with open(f'{OUT}/{F}_cut_shift_test.tsv', 'w', newline='\n') as fh:
    fh.write('unit_position_1based\t' + '\t'.join(res) + '\n')
    for j in range(L): fh.write(f'{j + 1}\t' + '\t'.join('NA' if v[j] != v[j] else f'{v[j]:.2f}' for v in res.values()) + '\n')
print('rare changes per 1,000 copies, mean over ranges of the ORIGINAL unit positions')
print(f'{"range":>10s}  ' + '  '.join(f'{k[:28]:>28s}' for k in res))
for u in range(len(bounds) - 1):
    for a in range(bounds[u], bounds[u + 1], 54):
        b = min(bounds[u + 1], a + 54); print(f'{a + 1:>4d}-{b:<5d}  ' + '  '.join(f'{np.nanmean(v[a:b]):28.1f}' for v in res.values()) + (f'   <- sub-unit {u + 1} starts' if a == bounds[u] else ''))
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'Arial', 'font.size': 7, 'pdf.fonttype': 42, 'axes.spines.top': False, 'axes.spines.right': False})
fig, ax = plt.subplots(len(res), 1, figsize=(11.69, 7.6), sharex=True, sharey=True); x = np.arange(1, L + 1); cuts = {'original': 0, 'ruler shifted to sub-unit 2': ST[0]}
for a, (k, v) in zip(ax, res.items()):
    sm = np.array([np.nanmean(v[max(0, j - W // 2):j + W // 2]) for j in range(L)]); a.bar(x, np.nan_to_num(v), width=1.0, color='#C9CED6', label='per position'); a.plot(x, sm, color='#8E2C48', lw=1.6, label=f'mean over {W} positions')
    c = cuts.get(k, ST[int(k.split('sub-unit ')[1].split()[0]) - 2] if k.startswith('recut') else 0)
    a.axvline(c + 0.5, color='#2C6E9B', lw=2); a.text(c + 4, 0.86, 'copies cut / lined up from here', transform=a.get_xaxis_transform(), color='#2C6E9B', fontsize=7, fontweight='bold')
    for s in ST: a.axvline(s + 0.5, color='#555555', lw=0.7, ls=':')
    a.set_title(k, loc='left', fontsize=8, fontweight='bold'); a.set_ylabel('rare changes\nper 1,000 copies'); a.set_ylim(0, np.nanpercentile(np.concatenate(list(res.values())), 99.5))
ax[0].legend(frameon=False, ncol=2, loc='upper right'); ax[-1].set_xlabel(f'X AXIS = ORIGINAL POSITION IN THE {L}-bp UNIT (dotted lines = sub-unit starts)', fontsize=8, fontweight='bold'); ax[-1].set_xlim(0.5, L + 0.5)
fig.suptitle(f'{F}: does the excess of rare changes follow the place where copies are cut?', fontsize=12, fontweight='bold', x=0.02, ha='left')
fig.text(0.98, 0.005, f'{G}; rare change = base held by < 5 % of the copies at that position; code/cut_shift_test.py, 2026-11-17.', fontsize=5.5, color='#555555', ha='right')
fig.tight_layout(rect=(0, 0.02, 1, 0.96)); fig.savefig(f'{OUT}/{F}_cut_shift_test.png', dpi=450); fig.savefig(f'{OUT}/{F}_cut_shift_test.pdf'); print('figure written')
