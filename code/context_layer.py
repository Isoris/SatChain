"""context_layer.py (2026-11-17, EXPLORATORY; annotation only, separate from the de novo definitions, which it reads and never changes): context layer of the satellite families and of the positional subfamilies (variant groups).
Author, 2026-11-17: "one special layer for centromeric and for elements inside ... some have elements, some are associated with centromeres,
some are 5S, some have something inside"; "maybe it is because of context, maybe because of their own sequence characteristics".
FAMILY LEVEL (every family of the run of record, run/cat59/59_catalogue_<G>.tsv):
  position   bp in candidate centromere intervals (runs_of_record/<G>/centromere_check.tsv) / within 2 Mb of one (pericentromeric) / arms;
             also the catalogue flags putative_centromeric_array_L1 and cen_candidate_ror
  inside     gene arrays (element_class gene_array:<type>), sequence_origin (5S-, tRNA-, miR-430-derived units), TE insertions inside runs
             (59c, intrinsic cut 0.3), interruptions between runs of the family (59e) by class
  sequence   bp-weighted unit length, consensus GC, copy identity (mean_identity_conf), number of chromosomes and runs
  context labels (several can apply): centromeric (>= 50 % of bp in centromere intervals), pericentromeric (>= 50 % within 2 Mb), gene array,
             gene-derived unit, TE-carrying (TE insertions >= 5 % of run bp), interrupted (>= 1 interruption per 10 runs), arm
FIRST TEST "context or own sequence": families >= MINBP; centromeric vs other: distributions of unit length, GC, copy identity, chromosome
  count; AUC of each feature for centromeric (supplementary table; not a model).
SUBFAMILY LEVEL (variant groups of positional_pilot_2026-11-17: GarSat03, MacSat03, MacSat06): per group, share of copies in centromere
  intervals, chromosomes, position of the copy inside its run (0 = run edge, 0.5 = run centre), copy identity to its class consensus
  (step 03; local homogeneity). Layering test (as T2T macaque centromeres: homogeneous young core, divergent older flanks): copy identity vs
  position in run, inside centromere intervals.
Outputs exploratory_context_2026-11-17/: family_context_<G>.tsv, cen_vs_other_<G>.tsv, vgroup_context.tsv, layering.tsv, context_layer.pdf/.png
usage: context_layer.py"""
import os, csv, collections, bisect
import numpy as np
csv.field_size_limit(1 << 30)
R = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); RUN = f'{R}/run'; OUT = f'{R}/exploratory_context_2026-11-17'; os.makedirs(OUT, exist_ok=True)
NEAR = 2_000_000; MINBP = 20_000
def rows(p): return list(csv.DictReader(open(p), delimiter='\t'))
def fnum(x, d=float('nan')):
    try: return float(x)
    except (TypeError, ValueError): return d
def auc(pos, neg):
    pos, neg = np.asarray(pos, float), np.asarray(neg, float); pos, neg = pos[~np.isnan(pos)], neg[~np.isnan(neg)]
    if not len(pos) or not len(neg): return float('nan')
    allv = np.concatenate([pos, neg]); rk = np.argsort(np.argsort(allv)) + 1.0
    # tie-aware ranks
    from scipy.stats import rankdata
    rk = rankdata(allv); return float((rk[:len(pos)].sum() - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg)))
CEN = {}; FAMC = {}
for G in ('Gar', 'Mac'):
    cen = {r['chrom']: (int(r['cen_start0']), int(r['cen_end'])) for r in rows(f'{RUN}/runs_of_record/{G}/centromere_check.tsv') if r['cen_start0'] not in ('', 'NA')}
    CEN[G] = cen
    cat = rows(f'{RUN}/cat59/59_catalogue_{G}.tsv')
    te = {r['run_id']: fnum(r['TE_insert_bp_0.3'], 0) for r in rows(f'{RUN}/cat59/59c_te_{G}.tsv')}
    itr = collections.defaultdict(collections.Counter)
    for r in rows(f'{RUN}/cat59/59e_interruptions_{G}.tsv'): itr[r['family']][r['class']] += 1
    F = collections.defaultdict(lambda: collections.defaultdict(float)); EL = collections.defaultdict(collections.Counter); OR = collections.defaultdict(collections.Counter)
    chroms = collections.defaultdict(set)
    for r in cat:
        f = r['family']; b = int(r['bp']); s, e = int(r['start0']), int(r['end']); c = cen.get(r['chrom'])
        if c:
            ov = max(0, min(e, c[1]) - max(s, c[0])); d = 0 if ov else min(abs(s - c[1]), abs(c[0] - e))
            pos = 'cen' if ov >= b / 2 else 'near' if d <= NEAR else 'arm'
        else: pos = 'arm'
        x = F[f]; x['bp'] += b; x['runs'] += 1; x[pos] += b; x['flagL1'] += b * (r['putative_centromeric_array_L1'] == 'yes'); x['flagror'] += b * (r['cen_candidate_ror'] == 'yes')
        x['te'] += te.get(r['run_id'], 0); x['unit'] += b * fnum(r['unit_bp'], 0); x['gc'] += b * fnum(r['consensus_GC'], 0)
        idn = fnum(r['mean_identity_conf']);
        if idn == idn: x['idn'] += b * idn; x['idn_bp'] += b
        EL[f][r['element_class']] += b; OR[f][r['sequence_origin'] or 'none'] += b; chroms[f].add(r['chrom'])
    out = []
    for f, x in F.items():
        bp = x['bp']; el = EL[f].most_common(1)[0][0]; org = OR[f].most_common(1)[0][0]; nint = sum(itr[f].values())
        lab = []
        if x['cen'] >= 0.5 * bp: lab.append('centromeric')
        elif x['cen'] + x['near'] >= 0.5 * bp: lab.append('pericentromeric')
        if el.startswith('gene_array'): lab.append(el.replace('gene_array:', 'gene array ').replace('_', ' '))
        if org not in ('none', '', 'NA'): lab.append(org.replace('-', ' ') + ' unit')
        if x['te'] >= 0.05 * bp: lab.append('TE-carrying')
        if nint and nint >= 0.1 * x['runs']: lab.append('interrupted')
        if f.startswith(('GarSatMicro', 'MacSatMicro', 'GarSatLowC', 'MacSatLowC')): lab.append('simple repeat')
        if not any(l in ('centromeric', 'pericentromeric') for l in lab): lab.append('arm')
        out.append(dict(family=f, bp=int(bp), runs=int(x['runs']), chromosomes=len(chroms[f]), cen_share=round(x['cen'] / bp, 3), pericen_share=round(x['near'] / bp, 3), arm_share=round(x['arm'] / bp, 3),
                        flag_L1_share=round(x['flagL1'] / bp, 3), flag_ror_share=round(x['flagror'] / bp, 3), element_class=el, sequence_origin=org, TE_inside_share=round(x['te'] / bp, 3),
                        interruptions=nint, interruption_classes=';'.join(f'{k}:{v}' for k, v in itr[f].most_common()), unit_bp=round(x['unit'] / bp), GC=round(x['gc'] / bp, 1),
                        copy_identity=round(x['idn'] / x['idn_bp'], 1) if x['idn_bp'] else 'NA', context=';'.join(lab)))
    out.sort(key=lambda r: -r['bp']); FAMC[G] = out
    with open(f'{OUT}/family_context_{G}.tsv', 'w', newline='\n') as fh:
        fh.write('\t'.join(out[0]) + '\n'); [fh.write('\t'.join(str(v) for v in r.values()) + '\n') for r in out]
    # first test: centromeric vs other (complex satellite families >= MINBP, simple repeats and gene arrays excluded)
    sat = [r for r in out if r['bp'] >= MINBP and r['element_class'] == 'satellite' and 'simple repeat' not in r['context']]
    cpos = [r for r in sat if 'centromeric' in r['context'].split(';')]; cneg = [r for r in sat if r not in cpos]
    with open(f'{OUT}/cen_vs_other_{G}.tsv', 'w', newline='\n') as fh:
        fh.write('feature\tcentromeric_n\tother_n\tcentromeric_median\tcentromeric_IQR\tother_median\tother_IQR\tAUC_centromeric_higher\n')
        for k in ('unit_bp', 'GC', 'copy_identity', 'chromosomes', 'TE_inside_share', 'bp'):
            a = np.array([fnum(r[k]) for r in cpos]); b = np.array([fnum(r[k]) for r in cneg])
            q = lambda v: (np.nanmedian(v), np.nanpercentile(v, 25), np.nanpercentile(v, 75)) if len(v) else (np.nan,) * 3
            qa, qb = q(a), q(b)
            fh.write(f'{k}\t{len(a)}\t{len(b)}\t{qa[0]:.2f}\t{qa[1]:.2f}-{qa[2]:.2f}\t{qb[0]:.2f}\t{qb[1]:.2f}-{qb[2]:.2f}\t{auc(a, b):.3f}\n')
    lc = collections.Counter(l for r in out for l in r['context'].split(';')); lb = collections.Counter()
    for r in out:
        for l in r['context'].split(';'): lb[l] += r['bp']
    tot = sum(r['bp'] for r in out)
    print(f'== {G}: {len(out)} families, {tot / 1e6:.2f} Mb; context labels: ' + '; '.join(f'{k} {v} fam / {100 * lb[k] / tot:.1f} % bp' for k, v in lc.most_common()))
    print('   centromeric families (>= 20 kb): ' + ', '.join(f"{r['family']} {r['bp'] / 1e6:.2f} Mb ({r['chromosomes']} LGs)" for r in cpos[:12]))
# ---------------- variant groups of the pilot
P = f'{R}/positional_pilot_2026-11-17'; vg = []; lay = []
RUNS = {}
for G in ('Gar', 'Mac'):
    by = collections.defaultdict(list)
    for r in rows(f'{RUN}/cat59/59_catalogue_{G}.tsv'): by[r['chrom']].append((int(r['start0']), int(r['end']), r['run_id']))
    for c in by: by[c].sort()
    RUNS[G] = by
IDN = {}
for G, F in (('Gar', 'GarSat03'), ('Mac', 'MacSat03'), ('Mac', 'MacSat06')):
    want = {(r['chrom'], r['start0']) for r in rows(f'{P}/{F}_copies.tsv')}
    for d in (f'{R}/out/fClaHyb_{G}_satellites', f'{R}/new03_{G}'):
        with open(d + '/03_monomer_copies.tsv', newline='') as fh:
            rd = csv.reader(fh, delimiter='\t'); h = next(rd); ic, isx, ii = h.index('chrom'), h.index('genomic_start_0based'), h.index('best_alignment_identity')
            for r in rd:
                if (r[ic], r[isx]) in want: IDN[(r[ic], r[isx])] = fnum(r[ii])
GD = {}
for G, F in (('Gar', 'GarSat03'), ('Mac', 'MacSat03'), ('Mac', 'MacSat06')):
    cop = rows(f'{P}/{F}_copies.tsv'); cen = CEN[G]; by = RUNS[G]; grp = collections.defaultdict(list)
    for r in cop:
        c, s = r['chrom'], int(r['start0']); iv = by.get(c, []); k = bisect.bisect_right(iv, (s, 10**12, '')) - 1
        rel = np.nan
        if k >= 0 and iv[k][0] <= s < iv[k][1]: a, b, _ = iv[k]; rel = min(s - a, b - s) / max(1, b - a)
        ce = cen.get(c); inc = int(bool(ce) and ce[0] <= s < ce[1])
        grp[r['variant_group']].append((inc, c, rel, IDN.get((c, r['start0']), np.nan)))
        lay.append(dict(family=F, variant_group=r['variant_group'], chrom=c, in_centromere=inc, position_in_run=rel, copy_identity=IDN.get((c, r['start0']), np.nan)))
    GD[F] = grp
    for g, v in sorted(grp.items()):
        a = np.array([x[0] for x in v]); rel = np.array([x[2] for x in v], float); idn = np.array([x[3] for x in v], float); ch = collections.Counter(x[1].split('_')[-1] for x in v)
        vg.append(dict(family=F, variant_group=g, copies=len(v), in_centromere_share=round(float(a.mean()), 3), chromosomes=len(ch), top_chromosomes=';'.join(f'{k}:{n}' for k, n in ch.most_common(4)),
                       position_in_run_median=round(float(np.nanmedian(rel)), 3), copy_identity_median=round(float(np.nanmedian(idn)), 1)))
with open(f'{OUT}/vgroup_context.tsv', 'w', newline='\n') as fh:
    fh.write('\t'.join(vg[0]) + '\n'); [fh.write('\t'.join(str(v) for v in r.values()) + '\n') for r in vg]
with open(f'{OUT}/layering.tsv', 'w', newline='\n') as fh:
    fh.write('family\tvariant_group\tchrom\tin_centromere\tposition_in_run\tcopy_identity\n')
    [fh.write(f"{r['family']}\t{r['variant_group']}\t{r['chrom']}\t{r['in_centromere']}\t{r['position_in_run']:.3f}\t{r['copy_identity']:.1f}\n") for r in lay]
for r in vg: print('  ', r['family'], r['variant_group'], r['copies'], 'cen', r['in_centromere_share'], r['chromosomes'], 'LGs', r['top_chromosomes'], '| pos', r['position_in_run_median'], '| identity', r['copy_identity_median'])
from scipy.stats import spearmanr
for F in GD:
    L = [r for r in lay if r['family'] == F and r['in_centromere'] and r['position_in_run'] == r['position_in_run'] and r['copy_identity'] == r['copy_identity']]
    if len(L) > 50:
        rho, p = spearmanr([r['position_in_run'] for r in L], [r['copy_identity'] for r in L]); print(f'   layering {F}: {len(L)} centromeric copies, identity vs distance from run edge rho {rho:.2f} (p {p:.1e})')
# ---------------- figure
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Patch
plt.rcParams.update({'font.family': 'Arial', 'font.size': 6.5, 'pdf.fonttype': 42, 'axes.spines.top': False, 'axes.spines.right': False})
PC = {'cen': '#8E2C48', 'near': '#D98C9E', 'arm': '#C9CED6'}
fig = plt.figure(figsize=(7.2, 8.6))
for g, G in enumerate(('Gar', 'Mac')):
    top = [r for r in FAMC[G] if r['bp'] >= MINBP][:25]
    ax = fig.add_axes([0.11 + g * 0.5, 0.56, 0.28, 0.38]); y = np.arange(len(top))[::-1]
    l = np.zeros(len(top))
    for k, kk in (('cen_share', 'cen'), ('pericen_share', 'near'), ('arm_share', 'arm')):
        v = np.array([r[k] * r['bp'] / 1e6 for r in top]); ax.barh(y, v, left=l, color=PC[kk], height=0.75, edgecolor='white', linewidth=0.3); l += v
    for yi, r in zip(y, top):
        tags = []
        if 'gene array' in r['context']: tags.append(r['element_class'].replace('gene_array:', ''))
        if 'unit' in r['context'] and 'derived' in r['context']: tags.append(r['sequence_origin'])
        if 'TE-carrying' in r['context']: tags.append(f"TE {100 * r['TE_inside_share']:.0f} %")
        if 'interrupted' in r['context']: tags.append(f"{r['interruptions']} interr.")
        ax.text(r['bp'] / 1e6 * 1.02 + 0.02, yi, '  '.join(tags), va='center', fontsize=4.6, color='#333333')
    ax.set_yticks(y); ax.set_yticklabels([r['family'] for r in top], fontsize=5); ax.set_xlabel('satellite bp (Mb)'); ax.set_xscale('symlog', linthresh=0.1)
    ax.set_title(f'A. {G}: 25 largest families, position and content', loc='left', fontweight='bold', fontsize=7)
fig.legend(handles=[Patch(color=PC['cen'], label='in a candidate centromere interval'), Patch(color=PC['near'], label='within 2 Mb of it'), Patch(color=PC['arm'], label='chromosome arms')],
           loc='upper center', bbox_to_anchor=(0.5, 0.995), ncol=3, frameon=False, fontsize=6)
# B: centromeric vs other families, sequence features (violins)
feat = [('unit_bp', 'unit length (bp)', True), ('copy_identity', 'copy identity (%)', False), ('GC', 'consensus GC (%)', False), ('chromosomes', 'chromosomes', False)]
for j, (k, lab_, lg) in enumerate(feat):
    ax = fig.add_axes([0.07 + j * 0.235, 0.29, 0.17, 0.18]); data = []; ticks = []
    for G in ('Gar', 'Mac'):
        sat = [r for r in FAMC[G] if r['bp'] >= MINBP and r['element_class'] == 'satellite' and 'simple repeat' not in r['context']]
        for nm, sel in (('cen', lambda r: 'centromeric' in r['context'].split(';')), ('other', lambda r: 'centromeric' not in r['context'].split(';'))):
            v = np.array([fnum(r[k]) for r in sat if sel(r)], float); v = v[~np.isnan(v)]
            data.append(np.log10(v) if lg else v); ticks.append(f'{G}\n{nm}\n(n {len(v)})')
    parts = ax.violinplot([d if len(d) > 1 else np.array([np.nan, np.nan]) for d in data], showmedians=True, widths=0.8)
    for i, b in enumerate(parts['bodies']): b.set_facecolor(PC['cen'] if i % 2 == 0 else PC['arm']); b.set_alpha(0.9); b.set_edgecolor('#555555')
    for kk in ('cbars', 'cmins', 'cmaxes', 'cmedians'): parts[kk].set_color('#333333'); parts[kk].set_linewidth(0.6)
    ax.set_xticks(range(1, 5)); ax.set_xticklabels(ticks, fontsize=4.6); ax.set_ylabel(('log10 ' if lg else '') + lab_, fontsize=6)
fig.text(0.07, 0.49, 'B. Centromeric (>= 50 % bp in a candidate centromere) vs other satellite families >= 20 kb (descriptive, n small)', fontsize=6.4, fontweight='bold')
# C: variant groups
ax = fig.add_axes([0.07, 0.06, 0.40, 0.16]); x = 0; xt = []; xl = []
for F in GD:
    for r in [v for v in vg if v['family'] == F]:
        ax.bar(x, r['in_centromere_share'], color=PC['cen'], width=0.8); ax.text(x, r['in_centromere_share'] + 0.02, str(r['chromosomes']), ha='center', fontsize=4.4)
        xt.append(x); xl.append(f"{F.replace('Sat', '')}\n{r['variant_group']}"); x += 1
    x += 0.8
ax.set_xticks(xt); ax.set_xticklabels(xl, fontsize=3.9, rotation=90); ax.set_ylim(0, 1.15); ax.set_ylabel('share of copies in\ncandidate centromeres')
ax.set_title('C. Subfamilies (variant groups): centromeric share; number = chromosomes', loc='left', fontweight='bold', fontsize=7)
ax = fig.add_axes([0.57, 0.06, 0.40, 0.16]); cols = ['#2C6E9B', '#B5651D', '#5B8C3A']
for (F, col) in zip(GD, cols):
    L = [r for r in lay if r['family'] == F and r['in_centromere'] and r['position_in_run'] == r['position_in_run'] and r['copy_identity'] == r['copy_identity']]
    if not L: continue
    pos = np.array([r['position_in_run'] for r in L]); idn = np.array([r['copy_identity'] for r in L]); bins = np.linspace(0, 0.5, 6)
    mid = [(bins[i] + bins[i + 1]) / 2 for i in range(5)]; med = [np.median(idn[(pos >= bins[i]) & (pos < bins[i + 1])]) if ((pos >= bins[i]) & (pos < bins[i + 1])).any() else np.nan for i in range(5)]
    ax.plot(mid, med, '-o', color=col, ms=3, lw=1.2, label=f'{F} (n {len(L)})')
ax.set_xlabel('position of the copy in its run (0 = edge, 0.5 = centre)'); ax.set_ylabel('median copy identity (%)'); ax.legend(frameon=False, fontsize=5)
ax.set_title('D. Layering inside candidate centromeres: core vs flanks', loc='left', fontweight='bold', fontsize=7)
fig.text(0.01, 0.004, 'Candidate centromere intervals: runs_of_record/<G>/centromere_check.tsv (all candidates, not confirmed centromeres). TE inside = TE insertions in runs (59c, intrinsic cut 0.3); interr. = interruptions between runs of the family (59e).\n'
         'Copy identity = identity of copies to their class consensus (local homogeneity). SatChain v4.8 fresh run (75 % families), positional pilot groups. Script: code/context_layer.py, 2026-11-17.', fontsize=4.6, color='#444444')
fig.savefig(f'{OUT}/context_layer.pdf'); fig.savefig(f'{OUT}/context_layer.png', dpi=450); print('figure written')
