"""mutation_rates.py (2026-11-17, exploratory annotation; reads denovo_final + copy_variants, changes nothing).
Author: "calculate mutation rates per position ... the big column is copied, then some letter can change with more bias than others;
maybe it is the starting one + some multiplication, maybe the polymerase, maybe the pool of nucleotides."
Two kinds of change are kept apart, per position of the monomer (position on the family representative):
  COPIED  (old, multiplied): the consensus of a group differs from the consensus of the family -> one event however many copies carry it
          (as substitution_spectrum.py; groups = variants where a letter has them, else letters; >= MING copies).
  PRIVATE (new, not multiplied): a copy carries a base that is rare in its own group (< RARE of the group's copies at that position) and
          differs from the group consensus. Each is counted once: these approximate independent mutations (plus assembly errors).
Per position: copies read, private changes, private rate (changes per copy), by which base into which; copied events.
Per genome: private spectrum as rate per available base (12 types), transitions / transversions, GC>AT vs AT>GC (mutation bias),
CpG effect, and the same for the copied events; HOTSPOTS: are private changes spread evenly over positions (Poisson) or concentrated
(dispersion index, permutation p); do positions with many private changes coincide with positions that carry copied events?
Outputs exploratory_context_2026-11-17/mutation_rates/: positions_<G>.tsv (family, position), spectrum_<G>.tsv, families_<G>.tsv,
mutation_rates.pdf (page 1 summary, then one page per family with >= MINPAGE copies) and mutation_rates_summary.png (450 dpi)
usage: mutation_rates.py"""
import sys, os, csv, collections
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import denovo_final as df
csv.field_size_limit(1 << 30)
R = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); DEFS = os.environ.get('SATCHAIN_DEFS', 'denovo_final_2026-11-17'); TWOCUT = os.environ.get('SATCHAIN_TWOCUT', '1') == '1'      # 2026-11-17: definitions folder and two-cut switch
OUT = f'{R}/exploratory_context_2026-11-17/mutation_rates' + ('' if DEFS == 'denovo_final_2026-11-17' else '_' + DEFS.replace('denovo_final_', '')) + ('' if TWOCUT else '_onecut'); os.makedirs(OUT, exist_ok=True)
MING = 20; RARE = 0.05; MINPAGE = 300; BS = 'ACGT'; TS = {('A', 'G'), ('G', 'A'), ('C', 'T'), ('T', 'C')}
TYPES = [(a, b) for a in BS for b in BS if a != b]; RES = {}; PAGES = {}
rng = np.random.default_rng(3)
for G in ('Gar', 'Mac'):
    D = f'{R}/{DEFS}/{G}'
    fams = {r['family']: r for r in csv.DictReader(open(f'{D}/families.tsv'), delimiter='\t')}
    seqs = {r['array_id'] + '|' + r['monomer_class']: r['sequence'] for r in csv.DictReader(open(f'{D}/support.tsv'), delimiter='\t')}
    var = {(r['chrom'], r['start0']): r['variant'] for r in csv.DictReader(open(f'{D}/copy_variants.tsv'), delimiter='\t')} if os.path.exists(f'{D}/copy_variants.tsv') else {}
    cop = collections.defaultdict(list)
    for r in csv.DictReader(open(f'{D}/sampled_copies.tsv'), delimiter='\t'): cop[r['family']].append(r)
    priv = collections.Counter(); opp = collections.Counter(); cpgp = collections.Counter(); cpgo = collections.Counter(); copd = collections.Counter(); oppc = collections.Counter()
    # 2026-11-17 TWO-CUT CORRECTION (cut_shift_test.py: rare changes pile up in the ~100 positions after the place where step 03 cuts
    # the copies). Every sampled copy is cut a second time half a unit later, with its neighbour in the genome (the copy that touches
    # it, same array and strand, complete, identity >= 80): second copy = second half of the copy + first half of the next unit. Each
    # position is then read from the cut that keeps it in the interior: positions in the middle half of the unit from the first cut,
    # the outer quarters from the second cut. Stored sequences follow the unit orientation, so on '-' the next unit is the genomic
    # previous copy.
    want = {(r['chrom'], r['start0']) for v in cop.values() for r in v}; nb = {}; prev = None
    for d in (f'{R}/out/fClaHyb_{G}_satellites', f'{R}/new03_{G}'):
        prev = None
        with open(d + '/03_monomer_copies.tsv', newline='') as fh:
            rd = csv.reader(fh, delimiter='\t'); h = next(rd); ia, ic, ist, ien, isd, iid, ico, isq = (h.index(x) for x in ('array_id', 'chrom', 'genomic_start_0based', 'genomic_end', 'strand', 'best_alignment_identity', 'complete_or_truncated', 'sequence'))
            for r in rd:
                try: good = r[ico] == 'complete' and float(r[iid]) >= 80
                except ValueError: good = False
                cur = (r[ia], r[ic], r[ist], r[ien], r[isd], good, r[isq].upper())
                if prev and prev[0] == cur[0] and prev[4] == cur[4] and prev[3] == cur[2]:
                    if cur[4] == '+' and cur[5] and (prev[1], prev[2]) in want: nb[(prev[1], prev[2])] = cur[6]
                    if cur[4] == '-' and prev[5] and (cur[1], cur[2]) in want: nb[(cur[1], cur[2])] = prev[6]
                prev = cur
    print(f'{G}: {len(nb):,} of {len(want):,} sampled copies have a touching neighbour for the second cut', flush=True)
    edge = collections.defaultdict(lambda: [0.0, 0])        # distance from a cut end (bp) -> [rare changes, bases read], pooled over families and both cuts
    prow = []; frow = []; pages = []
    for f in sorted(cop, key=lambda f: -len(cop[f])):
        rows = cop[f]; ref = seqs[fams[f]['representative']]; L = len(ref)
        M1 = np.array([df.project(ref, r['sequence']) for r in rows]); hl = L // 2; ref2 = ref[hl:] + ref[:hl]; M2 = np.full(M1.shape, 4, np.int8)
        for i, r in enumerate(rows):
            x = nb.get((r['chrom'], r['start0']))
            if x:
                s_ = r['sequence'].upper(); row2 = df.project(ref2, s_[len(s_) // 2:] + x[:len(x) // 2]); M2[i, hl:] = row2[:L - hl]; M2[i, :hl] = row2[L - hl:]
        inner = np.zeros(L, bool); inner[L // 4:L - L // 4] = True
        if not TWOCUT: inner[:] = True
        M = np.where(inner[None, :], M1, M2)
        for Mx, start in ((M1, 0), (M2, hl)):               # edge profile: rare (< 5 % of all copies) changes by distance from the nearer cut end
            for j in range(L):
                col = Mx[:, j]; okx = col < 4
                if okx.sum() < 30: continue
                cnt = np.bincount(col[okx], minlength=4); dj = (j - start) % L; dist = min(dj, L - 1 - dj); e = edge[min(dist, 400)]; e[0] += sum(c for c in cnt if 0 < c < 0.05 * okx.sum()); e[1] += okx.sum()
        grp = np.array([var.get((r['chrom'], r['start0']), f"{f}.{r['class_subfamily']}.{r['letter']}") for r in rows])
        fam_cons = np.array([np.bincount(c[c < 4], minlength=4).argmax() if (c < 4).any() else 4 for c in M.T])
        nread = np.zeros(L, int); npriv = np.zeros(L, int); ncop = np.zeros(L, int); into = [collections.Counter() for _ in range(L)]; ngroups = 0
        for g in sorted(set(grp)):
            if g.endswith('minor') or '|' in g: continue
            S = M[grp == g]
            if len(S) < MING: continue
            ngroups += 1
            for j in range(L):
                col = S[:, j]; ok = col < 4
                if ok.sum() < MING: continue
                cnt = np.bincount(col[ok], minlength=4); c = int(cnt.argmax())
                if cnt[c] < 0.7 * ok.sum(): continue                     # no clear group consensus here: position skipped for this group
                a = BS[c]; cpg = (a == 'C' and j + 1 < L and fam_cons[j + 1] == 2) or (a == 'G' and j > 0 and fam_cons[j - 1] == 1)
                nread[j] += ok.sum(); opp[a] += ok.sum(); cpgo[(a, cpg)] += ok.sum()
                for b in range(4):
                    if b != c and 0 < cnt[b] < RARE * ok.sum():
                        npriv[j] += cnt[b]; priv[(a, BS[b])] += cnt[b]; into[j][a + '>' + BS[b]] += cnt[b]; cpgp[(a, BS[b], cpg)] += cnt[b]
                if fam_cons[j] < 4:
                    oppc[BS[fam_cons[j]]] += 1
                    if c != fam_cons[j]: ncop[j] += 1; copd[(BS[fam_cons[j]], a)] += 1
        if not ngroups or nread.sum() == 0: continue
        ok = nread > 0; rate = np.where(ok, npriv / np.maximum(nread, 1), np.nan); tot = int(npriv.sum()); mean = tot / ok.sum()
        # hotspot test: private changes per position vs an even spread (weights = copies read)
        w = nread[ok] / nread[ok].sum(); obs = npriv[ok]; disp = float(obs.var() / obs.mean()) if obs.mean() > 0 else float('nan')
        sim = rng.multinomial(tot, w, size=500); sd = sim.var(1) / np.maximum(sim.mean(1), 1e-9); p = float((sd >= disp).mean()) if tot else float('nan')
        hot = int((obs >= np.percentile(sim, 99, axis=0)).sum() if tot else 0)
        cc = np.corrcoef(rate[ok], (ncop[ok] > 0).astype(float))[0, 1] if tot and (ncop[ok] > 0).any() and not (ncop[ok] > 0).all() else float('nan')
        frow.append(dict(family=f, copies=len(rows), groups=ngroups, unit_bp=L, positions_read=int(ok.sum()), private_changes=tot, private_rate_per_copy_per_position=round(float(npriv.sum() / nread.sum()), 5),
                         dispersion_index=round(disp, 2), p_even_spread=round(p, 3), positions_above_99pct_of_even=hot, positions_with_copied_events=int((ncop > 0).sum()), r_private_rate_vs_copied=round(float(cc), 3) if cc == cc else 'NA'))
        for j in range(L):
            if ok[j]: prow.append((f, j + 1, BS[fam_cons[j]] if fam_cons[j] < 4 else '-', int(nread[j]), int(npriv[j]), f'{rate[j]:.5f}', ';'.join(f'{k}:{v}' for k, v in into[j].most_common()), int(ncop[j])))
        if len(rows) >= MINPAGE: pages.append((f, rate, ncop, len(rows), ngroups, disp, p, hot, tot))
    with open(f'{OUT}/positions_{G}.tsv', 'w', newline='\n') as fh:
        fh.write('family\tposition_1based\tfamily_base\tcopies_read\tprivate_changes\tprivate_rate\tprivate_changes_by_type\tcopied_events\n'); [fh.write('\t'.join(map(str, r)) + '\n') for r in prow]
    with open(f'{OUT}/families_{G}.tsv', 'w', newline='\n') as fh:
        fh.write('\t'.join(frow[0]) + '\n'); [fh.write('\t'.join(str(v) for v in r.values()) + '\n') for r in frow]
    pr = {k: priv[k] / opp[k[0]] for k in TYPES}; cr = {k: copd[k] / max(1, oppc[k[0]]) for k in TYPES}
    with open(f'{OUT}/spectrum_{G}.tsv', 'w', newline='\n') as fh:
        fh.write('from\tto\tkind\tprivate_changes\tbases_read\tprivate_rate\tcopied_events\tfamily_positions\tcopied_rate\n')
        for k in TYPES: fh.write(f"{k[0]}\t{k[1]}\t{'transition' if k in TS else 'transversion'}\t{priv[k]}\t{opp[k[0]]}\t{pr[k]:.6f}\t{copd[k]}\t{oppc[k[0]]}\t{cr[k]:.4f}\n")
    def summ(cnt, o, name):
        n = sum(cnt.values()); ts = sum(v for k, v in cnt.items() if k in TS)
        gc2at = sum(cnt[k] for k in TYPES if k[0] in 'GC' and k[1] in 'AT') / max(1, o['G'] + o['C']); at2gc = sum(cnt[k] for k in TYPES if k[0] in 'AT' and k[1] in 'GC') / max(1, o['A'] + o['T'])
        print(f'   {name}: {n} changes; transitions / transversions {ts / max(1, n - ts):.2f}; GC>AT {gc2at:.5f} vs AT>GC {at2gc:.5f} per base (ratio {gc2at / max(1e-12, at2gc):.2f}); '
              f'equilibrium GC from this bias {100 * at2gc / (at2gc + gc2at):.0f} %')
        return ts / max(1, n - ts), gc2at / max(1e-12, at2gc)
    print(f'== {G}: {len(frow)} families, {sum(opp.values()):,} bases read (two-cut correction applied)')
    bins = ((0, 5), (5, 10), (10, 20), (20, 30), (30, 50), (50, 75), (75, 100), (100, 150), (150, 401)); prof = []
    for a, b in bins:
        x = sum(edge[d][0] for d in range(a, b) if d in edge); y = sum(edge[d][1] for d in range(a, b) if d in edge); prof.append((a, b, 1000 * x / max(1, y), y))
    print('   rare changes per 1,000 copies by distance from the nearer cut end (bp): ' + ', '.join(f'{a}-{b - 1}: {v:.1f}' for a, b, v, y in prof if y))
    with open(f'{OUT}/edge_profile_{G}.tsv', 'w', newline='\n') as fh:
        fh.write('distance_from_cut_end_from\tto\trare_changes_per_1000\tbases_read\n'); [fh.write(f'{a}\t{b - 1}\t{v:.2f}\t{y}\n') for a, b, v, y in prof]
    s1 = summ(priv, opp, 'PRIVATE (new)'); s2 = summ(copd, oppc, 'COPIED (old) ')
    c1 = (cpgp[('C', 'T', True)] + cpgp[('G', 'A', True)]) / max(1, cpgo[('C', True)] + cpgo[('G', True)]); c0 = (cpgp[('C', 'T', False)] + cpgp[('G', 'A', False)]) / max(1, cpgo[('C', False)] + cpgo[('G', False)])
    print(f'   private C>T / G>A at CpG {c1:.5f} vs other C / G {c0:.5f} per base: x{c1 / max(1e-12, c0):.1f}')
    print('   private rate per base: ' + ', '.join(f'{a}>{b} {pr[(a, b)] * 1000:.2f}' for a, b in sorted(TYPES, key=lambda k: -pr[k])) + '  (x 1e-3)')
    hs = [r for r in frow if r['private_changes'] >= 50]
    print(f'   hotspots: {sum(1 for r in hs if r["p_even_spread"] <= 0.01)} of {len(hs)} families (>= 50 private changes) are more concentrated than an even spread (p <= 0.01); median dispersion index {np.median([r["dispersion_index"] for r in hs]):.1f} (1 = even)')
    rr = [r['r_private_rate_vs_copied'] for r in hs if r['r_private_rate_vs_copied'] != 'NA']
    print(f'   private rate vs positions with copied events: median r {np.median(rr):.2f} over {len(rr)} families')
    RES[G] = (pr, cr, c1, c0, s1, s2); PAGES[G] = pages
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.backends.backend_pdf import PdfPages
plt.rcParams.update({'font.family': 'Arial', 'font.size': 7, 'pdf.fonttype': 42, 'axes.spines.top': False, 'axes.spines.right': False})
CT, CV = '#B5651D', '#2C6E9B'
with PdfPages(f'{OUT}/mutation_rates.pdf') as pdf:
    fig, ax = plt.subplots(2, 2, figsize=(11.69, 8.27))
    for i, G in enumerate(('Gar', 'Mac')):
        pr, cr, c1, c0, s1, s2 = RES[G]
        for j, (d, nm, sc, st) in enumerate(((pr, 'PRIVATE changes (new, in single copies): rate per base read', 1000, s1), (cr, 'COPIED changes (old, carried by a whole group): events per family position', 1, s2))):
            a = ax[i, j]; ks = sorted(TYPES, key=lambda k: -pr[k]); a.bar(range(12), [d[k] * sc for k in ks], color=[CT if k in TS else CV for k in ks])
            a.set_xticks(range(12)); a.set_xticklabels([f'{x}>{y}' for x, y in ks]); a.set_ylabel('x 1e-3 per base' if sc == 1000 else 'events per position')
            a.set_title(f'{G}: {nm}\ntransitions / transversions {st[0]:.2f}; GC>AT / AT>GC {st[1]:.2f}', loc='left', fontsize=8, fontweight='bold')
    ax[0, 0].legend(handles=[Patch(color=CT, label='transition'), Patch(color=CV, label='transversion')], frameon=False)
    fig.text(0.02, 0.012, 'Private = a base that is rare (< 5 %) in the copy\'s own group (variant or letter, >= 20 copies) and differs from the group consensus; counted per copy. Copied = a group consensus differs from the family consensus; counted once per group and position.\n'
             'Bars in the same order (by private rate) in both columns. Private changes include assembly errors. SatChain v4.8 fresh run, ' + DEFS + '; code/mutation_rates.py, 2026-11-17.', fontsize=6, color='#444444')
    fig.tight_layout(rect=(0, 0.04, 1, 1)); pdf.savefig(fig); fig.savefig(f'{OUT}/mutation_rates_summary.png', dpi=450); plt.close(fig)
    for G in ('Gar', 'Mac'):
        for f, rate, ncop, n, ng, disp, p, hot, tot in PAGES[G]:
            fig = plt.figure(figsize=(11.69, 8.27)); fig.text(0.04, 0.95, f'{f}: mutation rate per position', fontsize=18, fontweight='bold', va='center')
            fig.text(0.04, 0.91, f'{n} copies in {ng} groups; {tot} private changes; dispersion index {disp:.1f} (1 = spread evenly), p {p:.3f}; {hot} positions above the 99 % limit of an even spread', fontsize=9, va='center')
            a = fig.add_axes([0.07, 0.38, 0.90, 0.46]); x = np.arange(1, len(rate) + 1); a.bar(x, np.nan_to_num(rate) * 1000, width=1.0, color='#2C6E9B')
            a.set_ylabel('private changes per 1,000 copies'); a.set_xlim(0, len(rate) + 1); a.set_title('Y AXIS = new changes at this position (per 1,000 copies read)', loc='left', fontsize=8, fontweight='bold')
            b = fig.add_axes([0.07, 0.20, 0.90, 0.12], sharex=a); b.bar(x, ncop, width=1.0, color='#8E2C48'); b.set_ylabel('copied events\n(groups)')
            b.set_xlabel('X AXIS = POSITION IN THE MONOMER (every position, 1 to %d)' % len(rate), fontsize=8, fontweight='bold')
            fig.legend(handles=[Patch(color='#2C6E9B', label='private changes (new, single copies)'), Patch(color='#8E2C48', label='copied events (groups whose consensus differs from the family)')], loc='lower left', bbox_to_anchor=(0.07, 0.06), ncol=2, frameon=False, fontsize=8)
            fig.text(0.97, 0.02, f'{G}; SatChain v4.8 fresh run, denovo_final_2026-11-17; code/mutation_rates.py, 2026-11-17.', fontsize=6, color='#555555', ha='right')
            pdf.savefig(fig); plt.close(fig)
print('figure written')
