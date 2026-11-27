"""substitution_spectrum.py (2026-11-17, exploratory annotation; reads denovo_final, changes nothing).
Author's idea: letters are discrete groups, and where a column changes colour between letters a substitution happened once and was then
copied; so the changes can be counted as transition rates (which base turns into which) to see what changes slowly.
Per family with sampled copies (denovo_final sampled_copies.tsv): copies projected onto the family representative; consensus of every
letter with >= MINL copies (majority base, >= 70 % support, gaps < 20 %). ANCESTRAL state of a position = the base held by most letters
(>= 3 letters, strict majority): unpolarised by an outgroup, so a change shared by most letters is read the wrong way round. An EVENT =
one (position, derived base) seen in at least one letter (counted once however many letters carry it, as it was inherited).
Reported per genome: the 12 substitution types as events and as rate per available ancestral base; transitions / transversions; CpG
effect (C>T and G>A at ancestral CpG sites vs other C / G sites); strand-symmetric 6-type spectrum.
Outputs exploratory_context_2026-11-17/substitution_spectrum_<G>.tsv, substitution_events_<G>.tsv, substitution_spectrum.pdf/.png
usage: substitution_spectrum.py"""
import sys, os, csv, collections
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import denovo_final as df
csv.field_size_limit(1 << 30)
R = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); OUT = f'{R}/exploratory_context_2026-11-17'; MINL = 20; BS = 'ACGT'
TS = {('A', 'G'), ('G', 'A'), ('C', 'T'), ('T', 'C')}; res = {}
for G in ('Gar', 'Mac'):
    D = f'{R}/denovo_final_2026-11-17/{G}'
    fams = {r['family']: r for r in csv.DictReader(open(f'{D}/families.tsv'), delimiter='\t')}
    seqs = {r['array_id'] + '|' + r['monomer_class']: r['sequence'] for r in csv.DictReader(open(f'{D}/support.tsv'), delimiter='\t')}
    cop = collections.defaultdict(list)
    for r in csv.DictReader(open(f'{D}/sampled_copies.tsv'), delimiter='\t'): cop[r['family']].append(r)
    ev = []; opp = collections.Counter(); oppcpg = collections.Counter(); nf = 0
    for f, rows in cop.items():
        ref = seqs[fams[f]['representative']]; byl = collections.defaultdict(list)
        for r in rows: byl[r['class_subfamily'] + '.' + r['letter']].append(r['sequence'])
        byl = {l: s for l, s in byl.items() if len(s) >= MINL}
        if len(byl) < 3: continue
        cons = {}
        for l, s in byl.items():
            M = np.array([df.project(ref, x) for x in s]); c = np.full(M.shape[1], 4, np.int8)
            for j in range(M.shape[1]):
                col = M[:, j]; ok = col < 4
                if ok.mean() >= 0.8:
                    cnt = np.bincount(col[ok], minlength=4)
                    if cnt.max() >= 0.7 * ok.sum(): c[j] = cnt.argmax()
            cons[l] = c
        C = np.array(list(cons.values())); L = C.shape[1]; anc = np.full(L, 4, np.int8)
        for j in range(L):
            col = C[:, j]; col = col[col < 4]
            if len(col) >= 3:
                cnt = np.bincount(col, minlength=4)
                if cnt.max() > len(col) / 2: anc[j] = cnt.argmax()
        nf += 1
        for j in range(L):
            if anc[j] == 4: continue
            a = BS[anc[j]]; cpg = (a == 'C' and j + 1 < L and anc[j + 1] == 2) or (a == 'G' and j > 0 and anc[j - 1] == 1)
            opp[a] += 1; oppcpg[(a, cpg)] += 1
            for d in set(C[:, j][(C[:, j] < 4) & (C[:, j] != anc[j])].tolist()):
                ev.append((f, j + 1, a, BS[d], int(cpg), int((C[:, j] == d).sum()), len(cons)))
    with open(f'{OUT}/substitution_events_{G}.tsv', 'w', newline='\n') as fh:
        fh.write('family\trep_position_1based\tancestral\tderived\tancestral_CpG\tletters_with_derived\tletters\n'); [fh.write('\t'.join(map(str, e)) + '\n') for e in ev]
    cnt = collections.Counter((e[2], e[3]) for e in ev); n = sum(cnt.values()); ts = sum(v for k, v in cnt.items() if k in TS)
    rate = {k: cnt[k] / opp[k[0]] for k in [(a, b) for a in BS for b in BS if a != b]}
    cg = {(a, c): sum(1 for e in ev if e[2] == a and e[4] == c and (e[2], e[3]) in (('C', 'T'), ('G', 'A'))) for a in 'CG' for c in (0, 1)}
    r_cpg = (cg[('C', 1)] + cg[('G', 1)]) / max(1, oppcpg[('C', True)] + oppcpg[('G', True)]); r_non = (cg[('C', 0)] + cg[('G', 0)]) / max(1, oppcpg[('C', False)] + oppcpg[('G', False)])
    with open(f'{OUT}/substitution_spectrum_{G}.tsv', 'w', newline='\n') as fh:
        fh.write('ancestral\tderived\tkind\tevents\tancestral_sites\trate_per_site\n')
        for (a, b), v in sorted(rate.items()): fh.write(f"{a}\t{b}\t{'transition' if (a, b) in TS else 'transversion'}\t{cnt[(a, b)]}\t{opp[a]}\t{v:.4f}\n")
    print(f'== {G}: {nf} families, {sum(opp.values())} polarised positions, {n} events; transitions {ts} / transversions {n - ts} (ratio {ts / max(1, n - ts):.2f}; 0.5 expected if all 12 changes were equally likely)')
    print('   rate per ancestral base: ' + ', '.join(f'{a}>{b} {rate[(a, b)]:.3f}' for a, b in sorted(rate, key=lambda k: -rate[k])))
    print(f'   C>T / G>A at ancestral CpG sites: {r_cpg:.3f} per site ({oppcpg[("C", True)] + oppcpg[("G", True)]} sites) vs {r_non:.3f} at other C / G sites ({oppcpg[("C", False)] + oppcpg[("G", False)]}): x{r_cpg / max(1e-9, r_non):.1f}')
    res[G] = (rate, r_cpg, r_non, n, nf, ts)
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'Arial', 'font.size': 7, 'pdf.fonttype': 42, 'axes.spines.top': False, 'axes.spines.right': False})
fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.7), gridspec_kw=dict(width_ratios=[3, 3, 1.3])); CT, CV = '#B5651D', '#2C6E9B'
for a, G in zip(ax, ('Gar', 'Mac')):
    rate, r_cpg, r_non, n, nf, ts = res[G]; ks = sorted(rate, key=lambda k: -rate[k])
    a.bar(range(12), [rate[k] for k in ks], color=[CT if k in TS else CV for k in ks]); a.set_xticks(range(12)); a.set_xticklabels([f'{x}>{y}' for x, y in ks], rotation=90, fontsize=6)
    a.set_ylabel('events per ancestral site'); a.set_title(f'{G}: {n} events in {nf} families; transitions / transversions {ts / max(1, n - ts):.2f}', loc='left', fontsize=7, fontweight='bold')
from matplotlib.patches import Patch
ax[0].legend(handles=[Patch(color=CT, label='transition'), Patch(color=CV, label='transversion')], frameon=False, fontsize=6)
x = np.arange(2); ax[2].bar(x - 0.2, [res[G][1] for G in ('Gar', 'Mac')], 0.4, color='#8E2C48', label='at CpG'); ax[2].bar(x + 0.2, [res[G][2] for G in ('Gar', 'Mac')], 0.4, color='#C9CED6', label='other C / G')
ax[2].set_xticks(x); ax[2].set_xticklabels(['Gar', 'Mac']); ax[2].set_title('C>T, G>A', loc='left', fontsize=7, fontweight='bold'); ax[2].legend(frameon=False, fontsize=5.5); ax[2].set_ylabel('events per site')
fig.text(0.01, 0.005, 'Event = a position where a letter consensus differs from the base held by most letters of its family (majority = taken as ancestral; no outgroup). Letters with >= 20 sampled copies, families with >= 3 such letters.\n'
         'SatChain v4.8 fresh run, denovo_final_2026-11-17. Script: code/substitution_spectrum.py, 2026-11-17.', fontsize=4.8, color='#444444')
fig.tight_layout(rect=(0, 0.07, 1, 1)); fig.savefig(f'{OUT}/substitution_spectrum.pdf'); fig.savefig(f'{OUT}/substitution_spectrum.png', dpi=450); print('figure written')
