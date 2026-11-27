"""scale_ladder.py (2026-11-17, exploratory): the same array compared with references of four scales, to show the scale mismatch the
author saw in the painting figure ("we compare families and not the level below, so our calculation is a summary ... maybe we go one
level down and get a different curve? test both").
One array (copies in genome order). The reference each copy is compared with:
  1 family      the family representative (one sequence for the whole family, genome-wide)
  2 subfamily   the consensus of the subfamily (V) each stretch of the copy matches
  3 letter      the consensus of the letter each stretch matches
  4 own         the array's OWN versions: copies with the same letter-level painting (same sources, same switch points) are one
                version (kept when >= 2 % of the copies); its consensus is the reference
At every scale: per position, the share of copies that differ from their reference with a change shared by >= 2 copies of the array
('shared local') and with a change of one copy only ('single'); per copy, the mean number of each; positions where >= 20 % of the
copies differ. If the references of a scale fit the array, shared local changes fall to about zero and only single changes stay.
Built on code/satutils. Outputs exploratory_context_2026-11-17/scale_ladder/<array>_{ladder,positions}.tsv, <array>_ladder.png/.pdf
usage: scale_ladder.py <G> <family> <array_id> [definitions folder=denovo_final_2026-11-17b] [max copies=1500]"""
import sys, os, collections
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from satutils import seq, io, positions, paint, plot
G, F, A = sys.argv[1:4]; DEFS = sys.argv[4] if len(sys.argv) > 4 else 'denovo_final_2026-11-17b'; CAPN = int(sys.argv[5]) if len(sys.argv) > 5 else 1500
R = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); D = f'{R}/{DEFS}/{G}'; OUT = f'{R}/exploratory_context_2026-11-17/scale_ladder'; os.makedirs(OUT, exist_ok=True)
fam = next(r for r in io.rows(f'{D}/families.tsv') if r['family'] == F)
ref = next(r['sequence'] for r in io.rows(f'{D}/support.tsv') if r['array_id'] + '|' + r['monomer_class'] == fam['representative']); L = len(ref)
cls = {(r['array_id'], r['monomer_class']) for r in io.rows(f'{D}/classes_families.tsv') if r['family'] == F}
by = {'subfamily': collections.defaultdict(list), 'letter': collections.defaultdict(list)}
for r in io.rows(f'{D}/sampled_copies.tsv'):
    if r['family'] == F:
        row = seq.project(ref, r['sequence']); by['subfamily'][r['class_subfamily']].append(row); by['letter'][r['class_subfamily'] + '.' + r['letter']].append(row)
cop = [c for c in io.stream_copies([f'{R}/out/fClaHyb_{G}_satellites/03_monomer_copies.tsv', f'{R}/new03_{G}/03_monomer_copies.tsv'], keep=lambda a, m: a == A and (a, m) in cls)]
cop.sort(key=lambda c: c['start0']); cop = cop[:CAPN]; n = len(cop); M = np.array([seq.project(ref, c['sequence']) for c in cop])
def run(sources, names):
    """paint with the sources, return (expected matrix, states per copy, informative positions)"""
    S = np.array(sources)
    if len(S) == 1: return np.repeat(S, n, 0), None, np.zeros(0, int)
    info = paint.informative_positions(S)
    if len(info) == 0: return np.repeat(S[:1], n, 0), None, info
    ST = np.array([paint.paint_copy(m, S, info) for m in M]); near = np.abs(np.arange(L)[:, None] - info[None, :]).argmin(1)
    return S[ST[:, near], np.arange(L)[None, :]], ST, info
scales = []; refrow = np.array([seq.B[c] for c in ref], np.int8)
scales.append(('1 family', 'the family representative', [refrow], ['rep']))
for lev, label in (('subfamily', '2 subfamily'), ('letter', '3 letter')):
    ks = sorted(k for k, v in by[lev].items() if len(v) >= 15); scales.append((label, f'{len(ks)} {lev} consensuses of the family', [positions.consensus(np.array(by[lev][k])) for k in ks], ks))
res = []; POS = {}; own = None
for label, what, src, names in scales:
    EXP, ST, info = run(src, names); res.append((label, what, EXP, ST, len(src), len(info)))
    if label.startswith('3') and ST is not None:
        key = [tuple(x) for x in ST]; cnt = collections.Counter(key); keep = [k for k, v in cnt.most_common() if v >= 0.02 * n]
        own = [positions.consensus(M[[i for i in range(n) if key[i] == k]]) for k in keep]; ownn = [f'own{i + 1}' for i in range(len(keep))]
if own:
    EXP, ST, info = run(own, ownn); res.append(('4 own', f"{len(own)} versions of this array (copies with the same letter-level painting, >= 2 %)", EXP, ST, len(own), len(info)))
T = []
for label, what, EXP, ST, ns, ni in res:
    shared, single = paint.split_local(M, EXP); POS[label] = (shared.mean(0), single.mean(0)); mos = float(((ST[:, 1:] != ST[:, :-1]).any(1)).mean()) if ST is not None and ST.shape[1] > 1 else 0.0
    T.append(dict(array=A, scale=label, reference=what, references=ns, positions_telling_them_apart=ni, shared_local_changes_per_copy=round(float(shared.sum(1).mean()), 2), single_changes_per_copy=round(float(single.sum(1).mean()), 3),
                  positions_where_20pct_of_copies_differ=int((shared.mean(0) >= 0.20).sum()), positions_where_5pct_differ=int((shared.mean(0) >= 0.05).sum()), copies_matching_more_than_one_reference=round(mos, 3)))
    r = T[-1]; print(f"{label:12s} {what[:62]:62s}: shared local {r['shared_local_changes_per_copy']:6.2f} per copy, single {r['single_changes_per_copy']:.3f}; positions with >= 20 % of copies differing {r['positions_where_20pct_of_copies_differ']:3d} (>= 5 %: {r['positions_where_5pct_differ']}); copies matching > 1 reference {r['copies_matching_more_than_one_reference']:.0%}")
io.write_table(f'{OUT}/{A}_positions.tsv', [(j + 1,) + tuple(f'{POS[l][k][j]:.4f}' for l in POS for k in (0, 1)) for j in range(L)], 'position_1based\t' + '\t'.join(f'{l.split()[1]}_{k}' for l in POS for k in ('shared_local', 'single')))
common = np.min(np.array([POS[l][0] for l in POS]), axis=0)      # per position: what no reference removes
plt = plot.setup(); fig, ax = plt.subplots(len(POS), 1, figsize=(11.69, 7.6), sharex=True, sharey=True); x = np.arange(1, L + 1)
for a, r in zip(ax, T):
    sh, si = POS[r['scale']]; ex = np.clip(sh - common, 0, None)      # 2026-11-17 (author): the part common to all scales is drawn apart from the part this reference adds
    a.bar(x, common, width=1.0, color='#9AA5B1', label='left at every scale (common to all four references)'); a.bar(x, ex, bottom=common, width=1.0, color='#C2410C', label='added by this reference (scale mismatch)')
    a.bar(x, -si * 10, width=1.0, color='#1F4E79', label='single change (x 10, drawn downwards)'); r['mismatch_part_per_copy'] = round(float(ex.sum()), 2); r['common_part_per_copy'] = round(float(common.sum()), 2)
    a.set_title(f"Reference = {r['scale'].split()[1]}: {r['reference']}.  Per copy: {r['common_part_per_copy']} common to all scales + {r['mismatch_part_per_copy']} added by this reference; positions where >= 20 % of copies differ: {r['positions_where_20pct_of_copies_differ']}", loc='left', fontsize=8, fontweight='bold')
    a.set_ylabel('share of copies'); a.set_xlim(0.5, L + 0.5)
ax[0].legend(frameon=False, fontsize=6.5, ncol=3, loc='upper right'); ax[-1].set_xlabel(f'X AXIS = POSITION IN THE MONOMER (1 to {L})', fontsize=8, fontweight='bold')
fig.suptitle(f'{F}, array {A} ({cop[0]["chrom"]}, {n} copies): the same copies against references of four scales', fontsize=12, fontweight='bold', x=0.02, ha='left')
plot.provenance(fig, f'{G}; definitions {DEFS}; code/scale_ladder.py + code/satutils, 2026-11-17.'); fig.tight_layout(rect=(0, 0.02, 1, 0.96)); fig.savefig(f'{OUT}/{A}_ladder_v2.png', dpi=plot.DPI); fig.savefig(f'{OUT}/{A}_ladder_v2.pdf'); print('written', OUT)

io.write_table(f'{OUT}/{A}_ladder.tsv', T)