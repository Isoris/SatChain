"""subunit_msa_figure.py (2026-11-20, diagnostic): the sub-units that --split-multiples cut a unit into, aligned one under the other,
so that one can see whether they are copies of one monomer (plain multiple) or different monomers in a fixed order (higher-order unit).
Star alignment to sub-unit 1 (edlib global alignment, insertions merged into extra columns). Colour = base; a column is boxed when the
sub-units do not all carry the same base there. Right: identity matrix of the sub-units. Row labels: copies of each sub-unit class in the
array (v4.9 step-03 copies). usage: subunit_msa_figure.py <array> <class> [<array> <class> ...]"""
import sys, re, csv
import numpy as np, edlib
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import plot
V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'; OUT = f'{V9}/extras/ACn_split_check'; TAB = chr(9); NL = chr(10)
args = sys.argv[1:] or ['Mac_SAT01280', 'K03', 'Gar_SAT01022', 'C02', 'Mac_SAT01422', 'C01']
pairs = list(zip(args[0::2], args[1::2]))


def red_row(a, c):
    G = a.split('_')[0]
    for d in (f'{V9}/out/fClaHyb_{G}_satellites', f'{V9}/new03_{G}'):
        for r in csv.DictReader(open(f'{d}/03_unit_reduction.tsv'), delimiter=TAB):
            if r['array_id'] == a and r['parent_class'] == c: return r


def copies(a, classes):
    """copies of each sub-unit class in this array (v4.9 step-03 copies table)"""
    G = a.split('_')[0]; n = dict.fromkeys(classes, 0)
    for d in (f'{V9}/out/fClaHyb_{G}_satellites', f'{V9}/new03_{G}'):
        with open(f'{d}/03_monomer_copies.tsv') as fh:
            h = next(fh).rstrip(NL).split(TAB); ia, ic = h.index('array_id'), h.index('monomer_class')
            for l in fh:
                f = l.split(TAB, max(ia, ic) + 1)
                if f[ia] == a and f[ic] in n: n[f[ic]] += 1
    return n


def star_msa(seqs):
    """rows of equal length with '-' for gaps; sequence 0 is the reference"""
    ref = seqs[0]; ins_max = [0] * (len(ref) + 1); per = []
    for s in seqs[1:]:
        cg = edlib.align(s, ref, mode='NW', task='path')['cigar']; i = j = 0; cols = []; ins = {}
        for n, op in re.findall(r'(\d+)([=XID])', cg):
            n = int(n)
            if op in '=X':
                for _ in range(n): cols.append(s[i]); i += 1; j += 1
            elif op == 'I': ins.setdefault(j, []).extend(s[i:i + n]); i += n
            else:
                for _ in range(n): cols.append('-'); j += 1
        per.append((cols, ins))
        for k, v in ins.items(): ins_max[k] = max(ins_max[k], len(v))
    def build(cols, ins, is_ref=False):
        out = []
        for k in range(len(ref) + 1):
            e = ins.get(k, []); out.extend(e + ['-'] * (ins_max[k] - len(e)))
            if k < len(ref): out.append(ref[k] if is_ref else cols[k])
        return out
    return np.array([build(None, {}, True)] + [build(c, i) for c, i in per])


COL = {'A': '#2E8B57', 'C': '#3B5BDB', 'G': '#D9895B', 'T': '#C0392B', '-': '#FFFFFF'}
plt = plot.setup(); n = len(pairs)
fig, AX = plt.subplots(n, 2, figsize=(11.69, 2.8 * n + 0.8), gridspec_kw=dict(width_ratios=[9, 1.15], wspace=0.06, hspace=0.75)); AX = np.atleast_2d(AX)
for (ax, mx), (a, c) in zip(AX, pairs):
    r = red_row(a, c); b = [int(v) for v in r['boundaries'].split(',')]; pc = r['parent_consensus'].upper()
    sub = [pc[b[i]:b[i + 1]] for i in range(len(b) - 1)]; M = star_msa(sub); L = M.shape[1]
    img = np.array([[plt.matplotlib.colors.to_rgb(COL.get(x, '#999999')) for x in row] for row in M])
    ax.imshow(img, aspect='auto', interpolation='nearest', extent=(0.5, L + 0.5, len(sub) + 0.5, 0.5))
    diff = [k for k in range(L) if len(set(M[:, k])) > 1]
    for k in diff: ax.add_patch(plt.Rectangle((k + 0.5, 0.5), 1, len(sub), fill=False, ec='black', lw=0.6))
    cls = [x.split('>')[-1] for x in r['subunit_classes'].split(',')]; cn = copies(a, set(cls))
    if len(cls) == len(sub): lab = [f'sub-unit {i + 1} ({len(q)} bp){NL}class {cls[i]}: {cn[cls[i]]} copies' for i, q in enumerate(sub)]
    else: lab = [f'sub-unit {i + 1} ({len(q)} bp)' for i, q in enumerate(sub)]; lab[0] += f'{NL}all slots = one class {cls[0]}: {cn[cls[0]]} copies'
    ax.set_yticks(range(1, len(sub) + 1)); ax.set_yticklabels(lab, fontsize=7.5)
    e = max(1, L // 10); outer = sum(1 for k in diff if k < e or k >= L - e)
    ax.set_xlabel(f'X AXIS = ALIGNED POSITION; black box = the sub-units differ here ({outer} of the {len(diff)} differences in the outer 2 x 10 %, {len(diff) - outer} in the middle 80 %)', fontsize=7.5, fontweight='bold')
    m = np.full((len(sub), len(sub)), 100.0)
    for i in range(len(sub)):
        for j in range(len(sub)):
            if i != j: m[i, j] = 100 * (1 - edlib.align(sub[i], sub[j], mode='NW')['editDistance'] / max(len(sub[i]), len(sub[j])))
    mx.imshow(m, cmap='viridis', vmin=80, vmax=100)
    for i in range(len(sub)):
        for j in range(len(sub)): mx.text(j, i, f'{m[i, j]:.0f}', ha='center', va='center', fontsize=7.5, color='white' if m[i, j] < 92 else 'black')
    mx.set_xticks(range(len(sub))); mx.set_yticks(range(len(sub))); mx.set_xticklabels([str(i + 1) for i in range(len(sub))], fontsize=7); mx.set_yticklabels([str(i + 1) for i in range(len(sub))], fontsize=7)
    mx.set_title('% identity between sub-units', fontsize=7)
    ax.set_title(f"{a} {c}: unit {r['parent_unit_bp']} bp ({r['parent_copies']} copies) cut into {len(sub)} sub-units; called '{r['unit_label']}'; {len(diff)} of {L} columns differ", loc='left', fontsize=8.5, fontweight='bold')
fig.legend(handles=[plt.matplotlib.patches.Patch(facecolor=v, edgecolor='#888', label=k if k != '-' else 'gap') for k, v in COL.items()], loc='upper right', ncol=5, fontsize=8, frameon=False)
fig.suptitle('The sub-units of the split units, aligned one under the other (same base = same colour down a column)', fontsize=11, fontweight='bold', x=0.02, ha='left')
plot.provenance(fig, 'v4.9 03_unit_reduction.tsv (parent consensus cut at its slot boundaries) and 03_monomer_copies.tsv; star alignment to sub-unit 1 (edlib); code/subunit_msa_figure.py, 2026-11-20. Diagnostic.')
fig.subplots_adjust(left=0.13, right=0.98, top=0.9, bottom=0.07); fig.savefig(f'{OUT}/subunit_msa_v2.png', dpi=plot.DPI); fig.savefig(f'{OUT}/subunit_msa_v2.pdf'); print('written', f'{OUT}/subunit_msa_v2.png')
