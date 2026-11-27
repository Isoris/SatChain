"""fig_period_check.py (2026-11-16): is the repeat unit of an array really ~1 kb? Direct check on the genome sequence, no pipeline step
involved: a 30-kb window from the middle of the array is compared with itself shifted by d bases (ungapped; share of identical bases),
d = 1..3,000. A tandem repeat of period P gives a peak at d = P and at 2P, 3P; unrelated DNA stays near 0.25-0.30.
Arrays: Gar_SAT00741 (GarSat154, unit 991 bp), Gar_SAT01582 (GarSat62, 1,039 bp) and, as a contrast, Gar_SAT00462 (GarSat04, 214 bp).
Output: denovo_v3_2026-11-16/Gar/period_check.pdf / .png (450 dpi), period_check.tsv"""
import csv, numpy as np, os
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
R = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); FA = 'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Gar/fClaHyb_Gar_genome/fClaHyb_Gar_LG.fa'
idx = {l.split('\t')[0]: [int(x) for x in l.split('\t')[1:5]] for l in open(FA + '.fai')}
def get(c, a, b):
    ln, off, lb, lby = idx[c]
    with open(FA, 'rb') as fh:
        fh.seek(off + (a // lb) * lby + a % lb); return fh.read((b // lb) * lby + b % lb - (a // lb) * lby - a % lb).replace(b'\n', b'').replace(b'\r', b'').upper()
arr = {r['array_id']: r for r in csv.DictReader(open(f'{R}/out/fClaHyb_Gar_satellites/02_satellite_arrays.tsv'), delimiter='\t')}
SEL = [('Gar_SAT00741', 'GarSat154', 991), ('Gar_SAT01582', 'GarSat62', 1039), ('Gar_SAT00462', 'GarSat04', 214)]
plt.rcParams.update({'font.family': 'Arial', 'font.size': 7, 'pdf.fonttype': 42}); fig, axs = plt.subplots(3, 1, figsize=(7.2, 6.4)); rows = []
for ax, (aid, fam, unit) in zip(axs, SEL):
    a = arr[aid]; mid = (int(a['start_0based']) + int(a['end'])) // 2; s = np.frombuffer(get(a['chrom'], mid - 15000, mid + 15000), dtype=np.uint8)
    d = np.arange(1, 3001); y = np.array([float((s[:-k] == s[k:]).mean()) for k in d])
    pk = [int(d[i]) for i in np.argsort(-y)[:400]]; top = []
    for p in pk:
        if all(abs(p - q) > 30 for q in top): top.append(p)
        if len(top) == 4: break
    ax.plot(d, y, color='#1F2A44', lw=0.6); ax.axhline(0.27, color='#999999', lw=0.5, ls='--')
    for p in top: ax.annotate(f'{p} bp', (p, y[p - 1]), xytext=(0, 4), textcoords='offset points', ha='center', fontsize=6.5)
    ax.set_ylim(0.15, 1.05); ax.set_xlim(0, 3000); ax.set_ylabel('share of identical bases')
    ax.set_title(f"{fam}: array {aid.replace('Gar_', '')}, {a['chrom'].replace('C_gar_', '')}:{int(a['start_0based']):,}-{int(a['end']):,}; unit used by SatChain {unit:,} bp; highest peaks at {', '.join(str(p) for p in sorted(top))} bp", fontsize=7, loc='left')
    for s_ in ('top', 'right'): ax.spines[s_].set_visible(False)
    rows.append((aid, fam, unit, sorted(top), [round(float(y[p - 1]), 3) for p in sorted(top)], round(float(np.median(y)), 3)))
axs[-1].set_xlabel('shift d (bp): the sequence compared with itself moved by d bases')
fig.text(0.01, 0.005, 'Window: 30 kb at the middle of each array (Gar LG assembly), ungapped comparison; dashed line = level of unrelated DNA (0.27). Script: code/fig_period_check.py, 2026-11-16', fontsize=5.5, color='#444444')
fig.tight_layout(rect=(0, 0.02, 1, 1)); O = f'{R}/denovo_v3_2026-11-16/Gar'; fig.savefig(f'{O}/period_check.pdf'); fig.savefig(f'{O}/period_check.png', dpi=450)
with open(f'{O}/period_check.tsv', 'w', newline='\n') as fh:
    fh.write('array_id\tfamily\tunit_bp\tpeak_shifts_bp\tpeak_identity\tmedian_identity_all_shifts\n')
    for r in rows: fh.write('\t'.join(str(x) for x in r) + '\n'); print(r)
