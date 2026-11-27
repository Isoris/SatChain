"""positional_pilot.py (2026-11-17): do the copies of a family fall into discrete variant groups defined by POSITIONS (diagnostic, co-inherited
variants), as transposable-element subfamilies are, rather than by one global identity? Pilot on GarSat03, MacSat03, MacSat06.
1. COPIES: confident complete copies of the family's classes (step-03 identity >= 85, complete), from out/ and new03_<G>/ (family_id of
   denovo_apply_v3); random sample of up to NS, at most CAP per array (so one huge array does not dominate).
2. POSITIONS: each copy is oriented and rotated onto the family representative (edlib infix on the doubled copy, both strands), then
   aligned end to end (edlib NW, path) and projected onto the representative's coordinates: one column per representative position;
   insertions in the copy are dropped, deletions are gaps.
3. DIAGNOSTIC COLUMNS: gap share < 20 %, minor base (second most common) >= MINF of the copies; and LINKED: r^2 of the major/minor indicator
   >= R2 with at least 2 other such columns (variants inherited together). NULL: the same on a copy of the alignment with every column
   permuted independently across copies (keeps each column's frequencies, destroys linkage); 5 permutations.
4. GROUPS: copies clustered on the diagnostic columns (average linkage on the share of differing diagnostic columns, gaps ignored); k from
   2 to 12 by the best silhouette; groups < 2 % of copies merged into 'minor'.
5. COMPARISON: groups vs letters (90 %, subfamily_id), vs the gap-cut pieces (gapcut_2026-11-17), vs the v4.5 family of the class.
Outputs positional_pilot_2026-11-17/<family>_{copies,columns,groups,crosstab}.tsv, positional_pilot.pdf/.png (450 dpi), summary.txt
usage: positional_pilot.py [NS=2500] [CAP=150]"""
import sys, os, csv, random, collections
import numpy as np, edlib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
csv.field_size_limit(1 << 30)
R = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); OUT = f'{R}/positional_pilot_2026-11-17'; os.makedirs(OUT, exist_ok=True)
NS = int(sys.argv[1]) if len(sys.argv) > 1 else 2500; CAP = int(sys.argv[2]) if len(sys.argv) > 2 else 150
MINF = 0.10; R2 = 0.30; GAPMAX = 0.20; FAMS = [('Gar', 'GarSat03'), ('Mac', 'MacSat03'), ('Mac', 'MacSat06')]
COMP = str.maketrans('ACGTN', 'TGCAN'); rc = lambda s: s.translate(COMP)[::-1]; B = {c: i for i, c in enumerate('ACGT')}
log = open(f'{OUT}/summary.txt', 'w')
def say(*a):
    m = ' '.join(str(x) for x in a); print(m, flush=True); log.write(m + '\n'); log.flush()
def project(ref, s):
    best = None
    for st, q in (('+', s), ('-', rc(s))):
        a = edlib.align(ref[:min(len(ref), len(q))], q + q, mode='HW', task='locations')
        if a['editDistance'] >= 0 and (best is None or a['editDistance'] < best[0]): best = (a['editDistance'], q, a['locations'][0][0] % len(q))
    _, q, k = best; q = q[k:] + q[:k]
    a = edlib.align(q, ref, mode='NW', task='path'); cig = a['cigar']; row = np.full(len(ref), 4, np.int8); i = j = 0; num = ''
    for ch in cig:
        if ch.isdigit(): num += ch; continue
        n = int(num); num = ''
        if ch in '=X':
            for _ in range(n): row[j] = B.get(q[i], 4); i += 1; j += 1
        elif ch == 'I': i += n             # base in the copy, not in the representative
        elif ch == 'D': j += n             # representative position missing in the copy
    return row, 100 * (1 - a['editDistance'] / len(ref))
def diag(M):
    n, L = M.shape; cand = []; ind = {}
    for c in range(L):
        col = M[:, c]; ok = col < 4
        if ok.mean() < 1 - GAPMAX: continue
        cnt = np.bincount(col[ok], minlength=4); o = np.argsort(-cnt)
        if cnt[o[1]] / ok.sum() >= MINF: cand.append(c); ind[c] = (np.where(ok, (col == o[1]).astype(float), np.nan), o[0], o[1])
    if len(cand) < 3: return cand, [], np.zeros((len(cand), len(cand)))
    X = np.array([ind[c][0] for c in cand]); r2 = np.zeros((len(cand), len(cand)))
    for a in range(len(cand)):
        for b in range(a + 1, len(cand)):
            ok = ~np.isnan(X[a]) & ~np.isnan(X[b])
            if ok.sum() > 30 and X[a][ok].std() > 0 and X[b][ok].std() > 0: r2[a, b] = r2[b, a] = np.corrcoef(X[a][ok], X[b][ok])[0, 1] ** 2
    keep = [cand[a] for a in range(len(cand)) if (r2[a] >= R2).sum() >= 2]
    return cand, keep, r2
from scipy.cluster.hierarchy import linkage, fcluster
from sklearn.metrics import silhouette_score
from scipy.spatial.distance import squareform
res = {}
for G, F in FAMS:
    pieces = {(r['array_id'], r['monomer_class']): r['piece'] for r in csv.DictReader(open(f'{R}/gapcut_2026-11-17/{G}/class_pieces.tsv'), delimiter='\t')}
    v45 = {(r['array_id'], r['monomer_class']): r['v45_best_family_same_genome'] for r in csv.DictReader(open(f'{R}/denovo_v3_2026-11-16/{G}/classes_families.tsv'), delimiter='\t')}
    ref = next(r for r in csv.DictReader(open(f'{R}/denovo_v3_2026-11-16/{G}/families.tsv'), delimiter='\t') if r['family'] == F)['representative']
    refseq = next(r['sequence'] for r in csv.DictReader(open(f'{R}/denovo_v3_2026-11-16/{G}/support.tsv'), delimiter='\t') if r['array_id'] + '|' + r['monomer_class'] == ref)
    cop = []
    for d in (f'{R}/out/fClaHyb_{G}_satellites', f'{R}/new03_{G}'):
        with open(d + '/03_monomer_copies.tsv', newline='') as fh:
            rd = csv.reader(fh, delimiter='\t'); h = next(rd); I = {x: h.index(x) for x in ('array_id', 'monomer_class', 'family_id', 'subfamily_id', 'best_alignment_identity', 'complete_or_truncated', 'sequence', 'chrom', 'genomic_start_0based')}
            for r in rd:
                if r[I['family_id']] != F or r[I['complete_or_truncated']] != 'complete': continue
                try:
                    if float(r[I['best_alignment_identity']]) < 85: continue
                except ValueError: continue
                cop.append({k: r[i] for k, i in I.items()})
    rng = random.Random(7); rng.shuffle(cop); per = collections.Counter(); sam = []
    for c in cop:
        if per[c['array_id']] < CAP: per[c['array_id']] += 1; sam.append(c)
        if len(sam) >= NS: break
    rows = []; ids = []
    for c in sam:
        row, idn = project(refseq, c['sequence'].upper()); rows.append(row); ids.append(idn)
    M = np.array(rows); cand, keep, r2 = diag(M)
    nul = []
    for p in range(5):
        rg = np.random.default_rng(p); Mp = M.copy()
        for c in range(M.shape[1]): Mp[:, c] = rg.permutation(Mp[:, c])
        nul.append(len(diag(Mp)[1]))
    say(f'== {G} {F}: {len(cop)} confident copies, sampled {len(sam)} from {len(per)} arrays; representative {len(refseq)} bp; identity to it median {np.median(ids):.1f} %')
    say(f'   variable columns (minor >= {MINF:.0%}): {len(cand)}; linked diagnostic columns: {len(keep)}; null (columns permuted): {nul}')
    K = M[:, keep]; n = len(K)
    if len(keep) >= 3:
        ok = K < 4; Dm = np.zeros((n, n), np.float32)
        for i in range(n):
            both = ok[i] & ok; diff = (K[i] != K) & both; Dm[i] = diff.sum(1) / np.maximum(both.sum(1), 1)
        Dm = (Dm + Dm.T) / 2; np.fill_diagonal(Dm, 0); Z = linkage(squareform(Dm, checks=False), 'average'); sc = []
        for k in range(2, 13):
            lab = fcluster(Z, k, 'maxclust')
            if len(set(lab)) > 1: sc.append((silhouette_score(Dm, lab, metric='precomputed'), k, lab))
        s, k, lab = max(sc, key=lambda x: x[0])
        size = collections.Counter(lab); big = {a for a, v in size.items() if v >= 0.02 * n}
        order = {a: i for i, (a, _) in enumerate(sorted(((a, v) for a, v in size.items() if a in big), key=lambda x: -x[1]), 1)}
        grp = np.array([f'V{order[a]}' if a in big else 'minor' for a in lab])
        say(f'   variant groups: k = {k} (silhouette {s:.2f}; all k: ' + ', '.join(f'{kk}:{ss:.2f}' for ss, kk, _ in sc) + ')')
        cons = {}
        for gname in sorted(set(grp)):
            sub = K[grp == gname]; cons[gname] = np.array([np.bincount(col[col < 4], minlength=4).argmax() if (col < 4).any() else 4 for col in sub.T])
        gl = sorted(cons)
        for a in gl:
            sh = (grp == a).mean(); dd = ', '.join(f'{b}:{int((cons[a] != cons[b]).sum())}' for b in gl if b != a)
            say(f'     {a}: {sh:.1%} of copies; diagnostic columns differing from {dd}')
    else:
        grp = np.array(['V1'] * n); s = float('nan'); k = 1; say('   fewer than 3 linked diagnostic columns: no variant groups')
    with open(f'{OUT}/{F}_copies.tsv', 'w', newline='\n') as fh:
        fh.write('array_id\tmonomer_class\tchrom\tstart0\tletter\tgapcut_piece\tv45_family\tidentity_to_rep\tvariant_group\n')
        for c, idn, g_ in zip(sam, ids, grp):
            kk = (c['array_id'], c['monomer_class']); fh.write(f"{c['array_id']}\t{c['monomer_class']}\t{c['chrom']}\t{c['genomic_start_0based']}\t{c['subfamily_id']}\t{pieces.get(kk, 'NA')}\t{v45.get(kk, 'NA')}\t{idn:.1f}\t{g_}\n")
    with open(f'{OUT}/{F}_columns.tsv', 'w', newline='\n') as fh:
        fh.write('rep_position_1based\tvariable\tdiagnostic\n'); [fh.write(f'{c + 1}\t1\t{int(c in keep)}\n') for c in cand]
    ct = {}
    for lab_name, key in (('letter', 'subfamily_id'), ('gapcut_piece', None), ('v45_family', None)):
        t = collections.defaultdict(collections.Counter)
        for c, g_ in zip(sam, grp):
            kk = (c['array_id'], c['monomer_class']); v = c['subfamily_id'] if key else (pieces.get(kk, 'NA') if lab_name == 'gapcut_piece' else v45.get(kk, 'NA'))
            t[g_][v] += 1
        ct[lab_name] = t
    with open(f'{OUT}/{F}_crosstab.tsv', 'w', newline='\n') as fh:
        fh.write('compared_with\tvariant_group\tlabel\tcopies\tshare_of_group\n')
        for nm, t in ct.items():
            for g_, cc in sorted(t.items()):
                tot = sum(cc.values())
                for v, x in cc.most_common(): fh.write(f'{nm}\t{g_}\t{v}\t{x}\t{x / tot:.3f}\n')
    for nm, t in ct.items():
        say(f'   {nm} per group: ' + ' | '.join(f'{g_}: ' + ', '.join(f'{v.split(".")[-1] if nm == "letter" else v} {x / sum(cc.values()):.0%}' for v, x in cc.most_common(3)) for g_, cc in sorted(t.items())))
    # chromosome spread of the groups
    chs = collections.defaultdict(collections.Counter)
    for c, g_ in zip(sam, grp): chs[g_][c['chrom'].split('_')[-1]] += 1
    say('   chromosomes per group: ' + ' | '.join(f'{g_}: {len(cc)} LGs, top ' + ', '.join(f'{x} {v}' for x, v in cc.most_common(3)) for g_, cc in sorted(chs.items())))
    res[F] = (M, keep, grp, np.array([c['subfamily_id'].split('.')[-1] for c in sam]), np.array([pieces.get((c['array_id'], c['monomer_class']), 'NA').split('.')[-1] for c in sam]), len(cand), nul, k, s)
sys.path.insert(0, r'F:\data\SatChain\figures\paper_figures\code')
import satellite_style as ST
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
plt.rcParams.update({'font.family': 'Arial', 'font.size': 6.5, 'pdf.fonttype': 42})
NUCCOL = [ST.NUC[c] for c in 'ACGT'] + ['#D9DCDE']; GC = ['#4E79A7', '#F28E2B', '#59A14F', '#E15759', '#B07AA1', '#76B7B2', '#EDC948', '#9C755F', '#BAB0AC', '#FF9DA7', '#3B3B3B', '#8CD17D']
fig = plt.figure(figsize=(7.2, 8.4)); top = 0.95; H = 0.255
for x, (F, (M, keep, grp, let, pc, ncand, nul, k, s)) in enumerate(res.items()):
    y0 = top - (x + 1) * H - x * 0.045
    if not keep: continue
    o = np.lexsort((let, grp)); K = M[o][:, keep]
    ax = fig.add_axes([0.16, y0, 0.70, H]); ax.imshow(K, aspect='auto', interpolation='nearest', cmap=ListedColormap(NUCCOL), vmin=0, vmax=4)
    ax.set_yticks([]); ax.set_xticks(range(len(keep))); ax.set_xticklabels([str(c + 1) for c in keep], fontsize=3.4, rotation=90)
    ax.set_xlabel('diagnostic positions (position on the family representative)', fontsize=5.5, labelpad=1)
    gs = sorted(set(grp)); gi = {g: i for i, g in enumerate(gs)}
    for side, lab_, xx, title in ((grp[o], 'group', 0.10, 'variant\ngroup'), (let[o], 'letter', 0.125, 'letter\n(90 %)'), (pc[o], 'piece', 0.87, 'gap-cut\npiece')):
        u = sorted(set(side)); ui = {v: i for i, v in enumerate(u)}
        a2 = fig.add_axes([xx, y0, 0.02, H]); a2.imshow(np.array([[ui[v]] for v in side]), aspect='auto', interpolation='nearest', cmap=ListedColormap((GC * 10)[:max(1, len(u))]), vmin=-0.5, vmax=len(u) - 0.5)
        a2.set_xticks([]); a2.set_yticks([])
        if lab_ == 'piece': a2.text(0.5, -0.012, title.replace(chr(10), ' '), transform=a2.transAxes, ha='center', va='top', fontsize=4.6)
        else: a2.set_title(title, fontsize=4.6, pad=1.5)
        if lab_ == 'group':
            for g in gs:
                w = np.where(grp[o] == g)[0]; a2.text(-0.8, w.mean(), g, ha='right', va='center', fontsize=5.2, transform=a2.transData)
    ax.set_title(f'{F}: {M.shape[0]} copies from {len(set(let))} letters; {ncand} variable positions, {len(keep)} linked (diagnostic; permuted-column null: {min(nul)}-{max(nul)}); {len([g for g in gs if g != "minor"])} variant groups (silhouette {s:.2f})',
                 fontsize=6.3, loc='left', fontweight='bold', pad=3)
fig.text(0.02, 0.985, 'Positional pilot: do copies form discrete variant groups (shared, co-inherited variants)?', fontsize=8.5, fontweight='bold', va='top')
fig.legend(handles=[Patch(color=NUCCOL[i], label=l) for i, l in enumerate(['A', 'C', 'G', 'T', 'gap'])], loc='upper right', bbox_to_anchor=(0.98, 0.99), ncol=5, frameon=False, fontsize=6, handlelength=1)
fig.text(0.02, 0.006, 'Rows: monomer copies (step-03 identity >= 85 %, complete; random, <= 150 per array), sorted by variant group, then letter. Columns: positions where the minor base is >= 10 % and co-varies (r2 >= 0.3)\n'
         'with >= 2 other positions. Side bars: variant group (left, named), letter of the copy\'s class (90 % identity level), and gap-cut piece of its class (right); bar colours only separate neighbouring groups.\n'
         'SatChain v4.8 fresh run, de novo families (denovo_v3, 75 %). Script: code/positional_pilot.py, 2026-11-17.', fontsize=4.8, color='#444444', linespacing=1.4)
fig.savefig(f'{OUT}/positional_pilot.pdf'); fig.savefig(f'{OUT}/positional_pilot.png', dpi=450); say('figure written')
