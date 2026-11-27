"""msa_top_families.py (2026-11-15): look at the de novo families. For the NF largest families (confident bp) of one genome, the NS
largest member classes (confident bp) are aligned with MAFFT and drawn as a nucleotide view (rows = class consensuses, columns =
aligned positions; colours as satDNA Figure 2 panel B, satellite_style.NUC).
Monomers are circular and of either strand, so before MAFFT every consensus is rotated and oriented onto the family representative
(edlib infix of the representative in the doubled consensus, both strands; the consensus starts where that alignment starts).
  prep  <G> <denovo_graph dir of G>     writes msa/<family>.fa (unaligned, rotated) and msa/families.txt
  (MAFFT in WSL: mafft --auto --quiet msa/<family>.fa > msa/<family>.aln.fa)
  draw  <G> <denovo_graph dir of G>     writes msa/msa_top_families_<G>.pdf / .png (450 dpi) and msa/msa_numbers.tsv
usage: msa_top_families.py prep|draw <G> <dir> [NF=10] [NS=10]"""
import sys, os, csv, collections
import numpy as np, edlib
csv.field_size_limit(1 << 30)
mode, G, D = sys.argv[1:4]; NF = int(sys.argv[4]) if len(sys.argv) > 4 else 10; NS = int(sys.argv[5]) if len(sys.argv) > 5 else 10
M = f'{D}/msa'; os.makedirs(M, exist_ok=True); PER = 3
COMP = str.maketrans('ACGTN', 'TGCAN')
def rc(s): return s.translate(COMP)[::-1]
def read_fa(p):
    out = []
    for l in open(p):
        l = l.rstrip('\r\n')
        if l.startswith('>'): out.append([l[1:], ''])
        elif l: out[-1][1] += l
    return out
fams = list(csv.DictReader(open(f'{D}/families.tsv'), delimiter='\t'))[:NF]
if mode == 'prep':
    seq = {r['array_id'] + '|' + r['monomer_class']: r['sequence'] for r in csv.DictReader(open(f'{D}/support.tsv'), delimiter='\t')}
    mem = collections.defaultdict(list)
    for r in csv.DictReader(open(f'{D}/classes_families.tsv'), delimiter='\t'):
        if r['family'] != 'unsupported': mem[r['family']].append(r)
    with open(f'{M}/families.txt', 'w', newline='\n') as fl:
        for f in fams:
            # 2026-11-16: rows chosen to show the subfamilies (letters): letters by confident bp, up to PER largest classes of each, NS rows in all
            byl = collections.defaultdict(list)
            for r in sorted(mem[f['family']], key=lambda r: -int(r['good_bp'])): byl[r['letter']].append(r)
            lorder = sorted(byl, key=lambda l: -sum(int(r['good_bp']) for r in byl[l])); rows = [r for l in lorder for r in byl[l][:PER]][:NS]; ref = seq[f['representative']]
            with open(f'{M}/{f["family"]}.fa', 'w', newline='\n') as fh:
                for r in rows:
                    k = r['array_id'] + '|' + r['monomer_class']; q = seq[k]; best = None
                    for st, s in (('+', q), ('-', rc(q))):
                        a = edlib.align(ref if len(ref) <= len(s) * 2 else ref[:len(s)], s + s, mode='HW', task='locations')
                        if best is None or a['editDistance'] < best[0]: best = (a['editDistance'], st, a['locations'][0][0] % len(s), s)
                    _, st, k0, s = best; s = s[k0:] + s[:k0]
                    fh.write(f'>{k}|{len(q)}bp|{r["good_bp"]}|{r["letter"]}|{r["confidence"]}|{st}\n{s}\n')
            fl.write(f['family'] + '\n')
    print('prep done', len(fams)); sys.exit(0)
sys.path.insert(0, r'F:\data\SatChain\figures\paper_figures\code')
import satellite_style as ST
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
NUCCOL = [ST.NUC[c] for c in 'ACGT'] + ['#D9DCDE']; CMAP = ListedColormap(NUCCOL); IDX = {c: i for i, c in enumerate('ACGT')}
plt.rcParams.update({'font.family': 'Arial', 'font.size': 6.5, 'pdf.fonttype': 42})
fig = plt.figure(figsize=(7.2, 10.6)); num = []
top = 0.955; h = 0.078; gap = 0.0135
for x, f in enumerate(fams):
    aln = read_fa(f'{M}/{f["family"]}.aln.fa'); A = np.array([[IDX.get(c.upper(), 4) for c in s] for _, s in aln]); n, L = A.shape
    ax = fig.add_axes([0.20, top - (x + 1) * h - x * gap, 0.76, h]); ax.imshow(A, cmap=CMAP, vmin=0, vmax=4, aspect='auto', interpolation='nearest')
    lets = [hd.split('|')[4].split('.')[-1] for hd, _ in aln]
    ax.set_yticks(range(n)); ax.set_yticklabels([f"{lets[i]}  {hd.split('|')[0].replace(G + '_', '')} {hd.split('|')[1]}  {hd.split('|')[2]}" for i, (hd, _) in enumerate(aln)], fontsize=4.3)
    for i in range(1, n):
        if lets[i] != lets[i - 1]: ax.axhline(i - 0.5, color='black', lw=0.9)
    ax.tick_params(length=1.5, width=0.4, pad=1.5); ax.set_xticks([])
    for s_ in ax.spines.values(): s_.set_linewidth(0.4)
    # mean pairwise identity over aligned columns where both rows have a base
    ids = []
    for i in range(n):
        for j in range(i + 1, n):
            ok = (A[i] < 4) & (A[j] < 4)
            if ok.sum(): ids.append(100 * float((A[i][ok] == A[j][ok]).mean()))
    gapc = float((A == 4).mean()); mid = float(np.mean(ids)) if ids else float('nan'); lo = float(np.min(ids)) if ids else float('nan')
    ax.set_title(f"{f['family']}", fontsize=6.6, fontweight='bold', loc='left', pad=2)
    ax.text(0.12, 1.03, f"{int(f['confident_bp']) / 1e6:.2f} Mb, {f['n_classes']} classes, {f['n_arrays']} arrays, {f['n_letters']} letter(s); {f['status']}; "
            + (f"shown {n}: identity mean {mid:.0f} % (min {lo:.0f} %), " if ids else "shown 1: ") + f"{L} columns, gaps {100 * gapc:.0f} %", transform=ax.transAxes, fontsize=5.4, va='bottom')
    num.append(dict(family=f['family'], confident_bp=f['confident_bp'], n_classes=f['n_classes'], n_arrays=f['n_arrays'], n_letters=f['n_letters'], mean_confidence=f['mean_confidence'], status=f['status'],
                    shown=n, alignment_columns=L, pairwise_identity_mean=round(mid, 1), pairwise_identity_min=round(lo, 1), gap_share=round(gapc, 3)))
fig.text(0.02, 0.985, f'De novo satellite families of {G}: the {len(fams)} largest, with their subfamilies (MAFFT)', fontsize=8.5, fontweight='bold', va='top')
fig.legend(handles=[Patch(color=NUCCOL[i], label=l) for i, l in enumerate(['A', 'C', 'G', 'T', 'gap'])], loc='upper right', bbox_to_anchor=(0.965, 0.992), ncol=5, frameon=False, fontsize=6.5, handlelength=1, columnspacing=1)
fig.text(0.02, 0.006, 'Rows: class consensus (letter = subfamily, array, class, length), rotated and oriented onto the family representative, then MAFFT --auto; black lines separate letters (up to 3 classes per letter).' + chr(10)
         + 'Families: ' + os.path.basename(os.path.dirname(os.path.abspath(D))) + ' (supported classes), SatChain v4.8 fresh run 2026-11-15. Script: code/msa_top_families.py', fontsize=5, color='#444444', linespacing=1.4)
fig.savefig(f'{M}/msa_top_families_{G}.pdf'); fig.savefig(f'{M}/msa_top_families_{G}.png', dpi=450)
with open(f'{M}/msa_numbers.tsv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(num[0]), delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(num)
for r in num: print(r)
