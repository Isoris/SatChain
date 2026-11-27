"""element_variants.py (2026-11-20; author: for short elements use the POSITION of the differences, not only a percent): positional
variant fingerprints of the copies of one element inside a compound.
 1. Nested elements merged: elements whose consensus lies inside another element's consensus (>= 90 % identity of the shorter, either
    strand orientation already normalised to the (AC)n reading) are one element; the longest consensus is the reference.
    (Mac_SAT01513 423.9-426.7 kb: E3 AAGCTGTGC, E5 CTGTGTAAGCTGTGC, E6 CTGTGTAAGC are one element; their 'differences' were where the
    (AC)n tract boundary fell.)
 2. Reference R = 6 bp of (GT) + longest consensus + 6 bp of (GT) (GT reading of the (AC)n strand). Each copy: genome window copy +- 15 bp
    in the same reading, R aligned into it (edlib HW, path); per R column the copy's base (or '-'). Variant = (column, base) != R.
 3. Module position: the compound is cut into module copies before each ANCHOR element copy (default E16, from element_collinearity.py);
    within a module copy, the element copies are numbered in order (slot 1, 2, ... from the start of the module copy).
 4. Positional test: for each variant carried by >= 2 copies in >= 2 module copies, count carrier pairs from DIFFERENT module copies
    that sit at the SAME slot. NEG-: slots shuffled within each module copy (keeps how many copies each module copy has and which
    variants exist), 1000 times. POS-: synthetic 4 module copies x 7 copies, one variant always at slot 1 plus random noise variants.
Outputs extras/ACn_split_check/<array>_variants_<start>.png and .tsv
usage: element_variants.py [array=Mac_SAT01513] [compound start=423921] [anchor=E16]"""
import sys, csv, random, collections, re
import numpy as np, edlib
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import io, plot, seq as sq
A = sys.argv[1] if len(sys.argv) > 1 else 'Mac_SAT01513'; S0 = int(sys.argv[2]) if len(sys.argv) > 2 else 423921; ANC = sys.argv[3] if len(sys.argv) > 3 else 'E16'
G = A.split('_')[0]; TAB = chr(9); V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'; OUT = f'{V9}/extras/ACn_split_check'; FL = 15; NP = 1000; rng = random.Random(4)
CH = [r for r in csv.DictReader(open(f'{V9}/run/cat59/59_catalogue_{G}.tsv'), delimiter=TAB) if r['array_id'] == A][0]['chrom']
fa = io.Fasta(f'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa')
comp = [r for r in csv.DictReader(open(f'{OUT}/{A}_compound_types.tsv'), delimiter=TAB) if int(r['start0']) == S0][0]; E0 = int(comp['end'])
cons = {r['element']: r['consensus_GT_orientation'] for r in csv.DictReader(open(f'{OUT}/{A}_elements.tsv'), delimiter=TAB)}
cop = sorted([r for r in csv.DictReader(open(f'{OUT}/{A}_element_copies.tsv'), delimiter=TAB) if S0 <= int(r['start0']) < E0], key=lambda r: int(r['start0']))
# 1. merge nested elements present in this compound
here = sorted({r['element'] for r in cop}, key=lambda e: -len(cons[e])); fam = {e: e for e in here}
for i, a in enumerate(here):
    for b in here[i + 1:]:
        if fam[b] != b: continue
        sh = cons[b]; lo = cons[a]
        if 100 * (1 - edlib.align(sh, lo, mode='HW')['editDistance'] / len(sh)) >= 90: fam[b] = fam[a]
groups = collections.defaultdict(list)
for e, f in fam.items(): groups[f].append(e)
merged = {f: v for f, v in groups.items() if len(v) > 1}
print('merged elements:', {f: sorted(v) for f, v in merged.items()})
target = max(merged, key=lambda f: sum(1 for r in cop if fam[r['element']] == f)) if merged else max(groups, key=lambda f: sum(1 for r in cop if r['element'] == f))
R = 'GTGTGT' + cons[target] + 'GTGTGT'
# 2. per-copy bases on R columns
def columns(win):
    a = edlib.align(R, win, mode='HW', task='path'); cg = a['cigar']; j = a['locations'][0][0]; out = []; i = 0
    for n, op in re.findall(r'(\d+)([=XID])', cg):
        n = int(n)
        if op in '=X':
            for _ in range(n): out.append(win[j]); i += 1; j += 1
        elif op == 'I':
            for _ in range(n): out.append('-'); i += 1          # base of R missing in the copy
        else: j += n                                            # extra base in the copy (insertion): not a column of R
    return out
anchors = [int(r['start0']) for r in cop if r['element'] == ANC]
def module_of(p): return sum(1 for a in anchors if a <= p)       # 0 = leading fragment
rows = []
for r in cop:
    if fam[r['element']] != target: continue
    a, b = int(r['start0']), int(r['end']); w = fa.get(CH, a - FL, b + FL).upper(); w = sq.rc(w) if r['flank_strand'] == '-' else w
    rows.append(dict(pos=a, called_as=r['element'], module=module_of(a), bases=columns(w)))
for m in sorted({x['module'] for x in rows}):
    for k, x in enumerate([x for x in rows if x['module'] == m], 1): x['slot'] = k
for x in rows: x['var'] = {(c, x['bases'][c]) for c in range(len(R)) if x['bases'][c] != R[c]}
# 4. positional test
def same_slot_pairs(rows_, slots):
    carriers = collections.defaultdict(list)
    for x, s in zip(rows_, slots):
        for v in x['var']: carriers[v].append((x['module'], s))
    n = 0
    for v, cs in carriers.items():
        for i in range(len(cs)):
            for j in range(i + 1, len(cs)):
                if cs[i][0] != cs[j][0] and cs[i][1] == cs[j][1]: n += 1
    return n
def shuffled_slots(rows_):
    sl = [None] * len(rows_); by = collections.defaultdict(list)
    for k, x in enumerate(rows_): by[x['module']].append(k)
    for m, ks in by.items():
        s = [rows_[k]['slot'] for k in ks]; rng.shuffle(s)
        for k, v in zip(ks, s): sl[k] = v
    return sl
obs = same_slot_pairs(rows, [x['slot'] for x in rows]); null = [same_slot_pairs(rows, shuffled_slots(rows)) for _ in range(NP)]; P = (1 + sum(v >= obs for v in null)) / (NP + 1)
# POS- synthetic
syn = []
for m in range(1, 5):
    for s in range(1, 8):
        v = {(rng.randrange(len(R)), rng.choice('ACGT'))} if rng.random() < 0.3 else set()
        if s == 1: v |= {(6, 'C')}
        syn.append(dict(module=m, slot=s, var=v))
sobs = same_slot_pairs(syn, [x['slot'] for x in syn]); snull = [same_slot_pairs(syn, shuffled_slots(syn)) for _ in range(NP)]; sP = (1 + sum(v >= sobs for v in snull)) / (NP + 1)
print(f'element {target} (merged {sorted(merged.get(target, [target]))}): {len(rows)} copies in {len({x["module"] for x in rows})} module parts; same-slot shared-variant pairs {obs} vs shuffled median {np.median(null):.0f} (P {P:.4f}); POS- synthetic {sobs} vs {np.median(snull):.0f} (P {sP:.4f})')
vc = collections.Counter(v for x in rows for v in x['var'])
for (c, bse), n in vc.most_common(8):
    sl = collections.Counter((x['module'], x['slot']) for x in rows if (c, bse) in x['var'])
    print(f'   variant column {c + 1} ({R[c]}>{bse}): {n} copies; (module part, slot): {sorted(sl)}')
io.write_table(f'{OUT}/{A}_variants_{S0}.tsv', [(x['pos'], x['called_as'], x['module'], x['slot'], ''.join(x['bases']), ';'.join(f'{c + 1}{R[c]}>{b}' for c, b in sorted(x['var']))) for x in rows],
               TAB.join(['start0', 'called_as', 'module_part', 'slot', 'bases_on_reference_columns', 'variants']))
# figure
plt = plot.setup(); COL = {'A': '#2E8B57', 'C': '#3B5BDB', 'G': '#D9895B', 'T': '#C0392B', '-': '#FFFFFF'}
fig = plt.figure(figsize=(11.69, 8.27)); gs = fig.add_gridspec(1, 2, width_ratios=[2.3, 1], wspace=0.3, left=0.2)
ax = fig.add_subplot(gs[0, 0]); L = len(R); n = len(rows)
for i, x in enumerate(rows):
    for c in range(L):
        b = x['bases'][c] if c < len(x['bases']) else '-'
        ax.add_patch(plt.Rectangle((c, i), 1, 1, color=COL[b] if b != R[c] else '#E6E6E6', lw=0))
        if b != R[c]: ax.text(c + 0.5, i + 0.55, b, ha='center', va='center', fontsize=5.5, color='white' if b != '-' else 'black')
for c in range(L): ax.text(c + 0.5, -0.6, R[c], ha='center', va='center', fontsize=6.5, fontweight='bold')
ax.axvspan(0, 6, color='#FFF3C4', alpha=0.35, lw=0, zorder=0); ax.axvspan(L - 6, L, color='#FFF3C4', alpha=0.35, lw=0, zorder=0)
prev = None
for i, x in enumerate(rows):
    if prev is not None and x['module'] != prev: ax.axhline(i, color='black', lw=1.2)
    prev = x['module']
ax.set_xlim(0, L); ax.set_ylim(n, -1.2); ax.set_xticks([0.5, 6.5, L - 6.5]); ax.set_xticklabels(['(AC)n side', 'element start', 'element end'], fontsize=6.5)
ax.set_yticks([i + 0.5 for i in range(n)]); ax.set_yticklabels([f"{'leading part' if x['module'] == 0 else f'module copy {x[chr(109) + chr(111) + chr(100) + chr(117) + chr(108) + chr(101)]}'}, slot {x['slot']}, {x['pos'] / 1e3:.2f} kb (called {x['called_as']})" for x in rows], fontsize=6)
ax.set_title(f'A  Every copy of element {target} on the reference columns (grey = same base as the reference; letter = the copy differs;\nblack lines = module copy boundaries, cut before each {ANC}; pale yellow = (AC)n tract next to the element)', loc='left', fontsize=8, fontweight='bold')
bx = fig.add_subplot(gs[0, 1]); bx.hist(null, bins=range(0, max(null + [obs]) + 3), color='#1F4E79', alpha=0.8, label='NEG- slots shuffled within each module copy')
bx.axvline(obs, color='#C2410C', lw=1.5, label=f'observed: {obs} (P = {P:.3f})'); bx.axvline(sobs, color='#2E8B57', ls='--', lw=1.2, label=f'POS- synthetic, variant always at slot 1: {sobs}')
bx.set_xlabel('pairs of copies in different module copies,\nsame slot, sharing a variant', fontsize=7.5); bx.legend(fontsize=6.5, frameon=False, loc='upper right')
bx.set_title('B  Do variants stay at the same\nmodule position?', loc='left', fontsize=8.5, fontweight='bold')
fig.suptitle(f'{A}, compound {CH} {S0:,}-{E0:,}: where the copies of one short element differ (positions, not percent)', fontsize=10.5, fontweight='bold', x=0.02, ha='left')
plot.provenance(fig, f'element copies = compound_elements.py; nested elements merged (>= 90 %); reference = GTGTGT + {cons[target]} + GTGTGT; copies +- {FL} bp aligned (edlib HW); {NP} shuffles; code/element_variants.py, 2026-11-20. Prototype.')
fig.savefig(f'{OUT}/{A}_variants_{S0}.png', dpi=plot.DPI); print('written', f'{OUT}/{A}_variants_{S0}.png')
