"""family_versions.py (2026-11-17): versions of the monomer in every array of a family, in ONE alphabet, and the units they form.
Built on code/satutils (no copied functions). Replaces the first try array_versions.py (exact haplotypes, one alphabet per array).
Per array (complete copies, step-03 identity >= 80, genome order): versions from the positions that change together
(satutils.versions.call_versions, linked + absorb), full-length consensus of every version, then versions that are >= SAME identical
between arrays get the same global name (v1, v2 ...; satutils.versions.global_versions), and every array is written as a string in
that common alphabet (one printable character per global version; '.' = unplaced). On that string: repeating order (lag profile),
tandem motifs, exact block repeats, and motifs SHARED between arrays (the same word of global versions repeated in two arrays).
Detector tables (first columns as agreed: detector, genome, locus, chrom, start0, end, item, count, frequency, confidence, evidence):
  detector_monomer_versions.tsv   one row per version of an array (frequency = share of the array's copies)
  detector_version_motifs.tsv     one row per tandem motif of an array (frequency = share of the array's copies covered)
  detector_shared_motifs.tsv      one row per motif found in >= 2 arrays
  detector_array_order.tsv        one row per array: does the order of versions repeat, at which period
plus <family>_strings.tsv, <family>_global_versions.tsv and <family>_versions.pdf (one page per array; text selectable).
usage: family_versions.py <G> <family> [max arrays=40] [definitions folder=denovo_final_2026-11-17]"""
import sys, os, collections
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from satutils import seq, io, positions, versions, plot
G, F = sys.argv[1:3]; NA = int(sys.argv[3]) if len(sys.argv) > 3 else 40; DEFS = sys.argv[4] if len(sys.argv) > 4 else 'denovo_final_2026-11-17'
SAME = 0.985; CAPN = 2500; MINCOP = 60; SYM = 'ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789!#%&*+<=>@~'      # versions beyond these all print as '?'
R = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); D = f'{R}/{DEFS}/{G}'; OUT = f'{R}/versions_2026-11-17/{G}/{F}'; os.makedirs(OUT, exist_ok=True)
fam = next(r for r in io.rows(f'{D}/families.tsv') if r['family'] == F)
ref = next(r['sequence'] for r in io.rows(f'{D}/support.tsv') if r['array_id'] + '|' + r['monomer_class'] == fam['representative']); L = len(ref)
cls = {(r['array_id'], r['monomer_class']): r for r in io.rows(f'{D}/classes_families.tsv') if r['family'] == F}
cop = collections.defaultdict(list)
for c in io.stream_copies([f'{R}/out/fClaHyb_{G}_satellites/03_monomer_copies.tsv', f'{R}/new03_{G}/03_monomer_copies.tsv'], keep=lambda a, m: (a, m) in cls):
    if len(cop[c['array_id']]) < CAPN * 3: cop[c['array_id']].append(c)
arrs = [a for a in sorted(cop, key=lambda a: -len(cop[a])) if len(cop[a]) >= MINCOP][:NA]
loc = {}; CONS = {}; LAB = {}
for a in arrs:
    c = sorted(cop[a], key=lambda x: x['start0'])[:CAPN]; M = np.array([seq.project(ref, x['sequence']) for x in c]); lab, V, pos = versions.call_versions(M, linked=True, absorb=True)
    loc[a] = (c, M, pos); LAB[a] = lab
    for v in range(len(V)):
        if (lab == v).any(): CONS[(a, v)] = positions.consensus(M[lab == v])
gid = versions.global_versions(CONS, SAME); ng = max(gid.values()) + 1 if gid else 0
sym = lambda g: SYM[g] if g < len(SYM) else '?'
garr = collections.defaultdict(set)
for (a, v), g in gid.items(): garr[g].add(a)
VT = []; MT = []; OT = []; STR = {}; words = collections.defaultdict(dict); pages = []
for a in arrs:
    c, M, pos = loc[a]; lab = LAB[a]; n = len(c); s = ''.join(sym(gid[(a, int(v))]) if v >= 0 else '.' for v in lab); STR[a] = s
    ch = c[0]['chrom']; s0 = c[0]['start0']; e0 = c[-1]['end']; base = dict(genome=G, locus=a, chrom=ch, start0=s0, end=e0)
    for v in sorted({int(x) for x in lab if x >= 0}):
        g = gid[(a, v)]; k = int((lab == v).sum()); d0 = int(((CONS[(a, v)] != positions.consensus(M)) & (CONS[(a, v)] < 4)).sum())
        VT.append(dict(detector='monomer_versions', **base, item=f'{F}:v{g + 1}', count=k, frequency=round(k / n, 4), confidence='shared' if len(garr[g]) > 1 else 'this array only',
                       evidence=f'symbol={sym(g)};arrays_with_this_version={len(garr[g])};differs_from_array_consensus_at={d0};positions_defining_versions={len(pos)}', family=F, symbol=sym(g)))
    prof, chance, best, sh95 = versions.lag_profile(s.replace('.', '~')); mot, cov = versions.tandem_motifs(s, skip='.'); blocks = versions.block_repeats(M)
    periodic = bool(best and prof[best] > sh95 + 0.05)
    OT.append(dict(detector='array_order', **base, item=f'period {best}' if periodic else 'no repeating order', count=n, frequency=round(prof.get(best, 0), 3), confidence='clear' if periodic and prof[best] > sh95 + 0.15 else 'weak' if periodic else 'none',
                   evidence=f'same_version_next_copy={prof.get(1, 0):.3f};chance={chance:.3f};shuffled_95pct={sh95:.3f};versions={len(set(s) - {"."})};unplaced={s.count(".") / n:.3f};in_tandem_motifs={cov:.3f};block_repeats=' + ','.join(f'k{k}:{v}' for k, v in blocks.items()), family=F))
    wc = collections.Counter(); wn = collections.Counter()
    for i, m, r, w in mot: cw = versions.canonical_rotation(w); wc[cw] += m * r; wn[cw] += 1
    for w, k in wc.most_common():
        MT.append(dict(detector='version_motifs', **base, item=w, count=k // len(w), frequency=round(k / n, 4), confidence='clear' if k // len(w) >= 6 else 'weak', evidence=f'motif_length={len(w)};stretches={wn[w]};copies_covered={k}', family=F)); words[w][a] = k // len(w)
    pages.append((a, c, s, prof, chance, best, sh95, mot, cov, periodic))
    print(f"{a} {ch[-4:]} {n} copies: {len(set(s) - {'.'})} versions, unplaced {s.count('.') / n:.0%}; order {'repeats every ' + str(best) + ' copies (' + format(prof[best], '.2f') + ' vs ' + format(sh95, '.2f') + ')' if periodic else 'does not repeat'}; in motifs {cov:.0%}: " + ', '.join(f'{w}x{k // len(w)}' for w, k in wc.most_common(3)), flush=True)
SM = [dict(detector='shared_motifs', genome=G, locus=';'.join(sorted(d)), chrom=';'.join(sorted({loc[a][0][0]['chrom'][-4:] for a in d})), start0='', end='', item=w, count=len(d), frequency=round(sum(d.values()) / len(d), 1), confidence='clear' if len(w) >= 3 and min(d.values()) >= 3 else 'weak',
           evidence=';'.join(f'{a}={k}' for a, k in sorted(d.items())), family=F) for w, d in words.items() if len(d) >= 2]
SM.sort(key=lambda r: (-r['count'], -len(r['item'])))
io.write_table(f'{OUT}/detector_monomer_versions.tsv', VT); io.write_table(f'{OUT}/detector_version_motifs.tsv', MT); io.write_table(f'{OUT}/detector_array_order.tsv', OT)
io.write_table(f'{OUT}/detector_shared_motifs.tsv', SM if SM else [], 'detector\tgenome\tlocus\tchrom\tstart0\tend\titem\tcount\tfrequency\tconfidence\tevidence\tfamily')
io.write_table(f'{OUT}/{F}_strings.tsv', [(a, loc[a][0][0]['chrom'], len(STR[a]), STR[a]) for a in arrs], 'array\tchrom\tcopies\tstring_in_genome_order')
GV = []
for g in range(ng):
    ks = [k for k, v in gid.items() if v == g]; tot = sum(int((LAB[a] == v).sum()) for a, v in ks)
    GV.append(dict(family=F, version=f'v{g + 1}', symbol=sym(g), arrays=len(garr[g]), copies=tot, chromosomes=';'.join(sorted({loc[a][0][0]['chrom'][-4:] for a in garr[g]})), arrays_and_copies=';'.join(f'{a}:{int((LAB[a] == v).sum())}' for a, v in sorted(ks)),
                   consensus=''.join('ACGT-'[x] for x in CONS[ks[0]])))
io.write_table(f'{OUT}/{F}_global_versions.tsv', GV)
shared = [g for g in range(ng) if len(garr[g]) > 1]; nper = sum(1 for r in OT if r['item'].startswith('period'))
print(f'{F}: {len(arrs)} arrays, {ng} versions in the common alphabet, {len(shared)} found in more than one array (largest: ' + ', '.join(f"v{g + 1} in {len(garr[g])} arrays" for g in sorted(shared, key=lambda g: -len(garr[g]))[:5]) + f'); arrays with a repeating order: {nper}; motifs shared between arrays: {len(SM)}')
for r in SM[:8]: print('   shared motif', r['item'], 'in', r['count'], 'arrays:', r['evidence'])
# ---------------- gallery
plt = plot.setup(); from matplotlib.colors import ListedColormap; from matplotlib.backends.backend_pdf import PdfPages; from matplotlib.patches import Patch
COL = (plot.PALETTE * (ng // len(plot.PALETTE) + 2))
with PdfPages(f'{OUT}/{F}_versions.pdf') as pdf:
    for a, c, s, prof, chance, best, sh95, mot, cov, periodic in pages:
        n = len(s); fig = plot.new_page(plt, f'{F}: versions of the monomer along the array on {c[0]["chrom"]}', f"{a}  {c[0]['chrom']}:{c[0]['start0']:,}-{c[-1]['end']:,}  {n} copies; {len(set(s) - {'.'})} versions; unplaced {s.count('.') / n:.0%}; "
                                    + (f'the order repeats every {best} copies' if periodic else 'the order does not repeat') + f'; {cov:.0%} of the copies in repeated motifs')
        ax = fig.add_axes([0.05, 0.80, 0.92, 0.07]); idx = np.array([SYM.index(x) if x in SYM else ng for x in s]); used = sorted(set(idx.tolist()) - {ng})
        ax.imshow(idx[None, :], aspect='auto', interpolation='nearest', cmap=ListedColormap(COL[:ng] + ['#FFFFFF']), vmin=-0.5, vmax=ng + 0.5, extent=(0.5, n + 0.5, 0, 1)); ax.set_yticks([])
        ax.set_xlabel('X AXIS = COPIES in genome order; colour = version of the copy (same colour and name in every array of the family)', fontsize=7.5, fontweight='bold', labelpad=1)
        for i, m, r, w in mot: ax.plot([i + 0.5, i + m * r + 0.5], [1.08, 1.08], color='#111111', lw=2, clip_on=False)
        fig.text(0.05, 0.875, 'black bars = stretches where one motif is repeated head to tail', fontsize=6.5, color='#333333')
        fig.legend(handles=[Patch(color=COL[g], label=f'{SYM[g]} = v{g + 1} ({(idx == g).mean():.0%}; in {len(garr[g])} array{"s" if len(garr[g]) > 1 else ""})') for g in used][:16] + [Patch(facecolor='#FFFFFF', edgecolor='#999999', label='. = unplaced')],
                   loc='upper left', bbox_to_anchor=(0.05, 0.745), ncol=6, frameon=False, fontsize=6.5, handlelength=1)
        d = fig.add_axes([0.05, 0.36, 0.40, 0.24]); ks = sorted(prof); d.bar(ks, [prof[k] for k in ks], color=['#8E2C48' if (k == best and periodic) else '#2C6E9B' for k in ks]); d.axhline(chance, color='#555555', ls='--', lw=1); d.axhline(sh95, color='#999999', ls=':', lw=1)
        d.set_xlabel('k = number of copies further on', fontsize=7); d.set_ylabel('share with the same version'); d.set_title('Does the order repeat? (dashed = chance, dotted = shuffled 95 %)', loc='left', fontsize=7.5, fontweight='bold')
        fig.text(0.52, 0.615, 'Repeated motifs (word, times in one stretch, copies)', fontsize=9, fontweight='bold'); y = 0.59
        for i, m, r, w in sorted(mot, key=lambda h: -h[1] * h[2])[:11]: fig.text(0.52, y, f'{w:<16s} x {r:<3d} {i + 1}-{i + m * r}' + ('   also in ' + ', '.join(loc[b][0][0]['chrom'][-4:] for b in words[versions.canonical_rotation(w)] if b != a) if len(words[versions.canonical_rotation(w)]) > 1 else ''), fontsize=6.5, family='monospace'); y -= 0.019
        if not mot: fig.text(0.52, y, 'none', fontsize=7)
        fig.text(0.05, 0.295, 'The array as a string (first 800 copies)', fontsize=9, fontweight='bold'); y = 0.27
        for k in range(0, min(n, 800), 100): fig.text(0.05, y, f'{k + 1:>5d}  {s[k:k + 100]}', fontsize=6.5, family='monospace'); y -= 0.019
        plot.provenance(fig, f'{G}; versions from positions that change together, joined between arrays when >= {SAME:.1%} identical; definitions {DEFS}; code/family_versions.py + code/satutils, 2026-11-17.')
        pdf.savefig(fig); plt.close(fig)
print('written', OUT)
