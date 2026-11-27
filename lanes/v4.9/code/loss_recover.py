"""loss_recover.py (2026-11-17, M095): the RECOVERED LAYER (separate from every pipeline output) and the ranked recovery table.
Recovered layer = every lost item that an independent test supports, with coordinates and a proposed label; nothing in the pipeline changes.
  layer                    proposed label                                   evidence required
  gene_array_candidate     gene_array_candidate:<class>                     >= 5 annotated genes <= 5 kb apart, < 50 % in the catalogue, and periodic at the
                                                                            median gene spacing or regular spacing (CV < 0.2)
  gene_cluster             gene_cluster:<class>                             same, spacing irregular and not periodic (annotation layer, not a satellite)
  residual_tandem          tandem_unit_<lag>bp                              58 p99.9 window outside every run AND periodic by self-identity (local windows)
  unsupported_periodic     <family> | new_unit_<L>bp:<class>                unsupported class periodic at its own length (contiguous stretch)
  orphan_stretch           <family>                                         >= 3 tiles >= 80 % of a supported family outside every run, periodic at the unit
  long_period_repeat       long_period_repeat:unit~<bp>,period~<bp>          recurring multi-family stretches, neighbours >= 80 % identical, flank < 65 %
  minority_block           <family> (inside run <run_id> of <run family>)   >= 3 consecutive confident copies of another family inside a catalogue run
out (AUD): recovered_layer_<G>.tsv, recovered_layer_<G>.bed (BED9, one colour per layer), recovery_table.tsv (both genomes, ranked),
recovered_summary_<G>.tsv, top20_recoverable_<G>.tsv. usage: loss_recover.py   (both genomes)"""
import sys, os, pickle
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from loss_common import *
COL = {'gene_array_candidate': '215,48,39', 'gene_cluster': '253,174,97', 'residual_tandem': '69,117,180', 'unsupported_periodic': '116,173,209', 'orphan_stretch': '26,152,80',
       'long_period_repeat': '118,42,131', 'minority_block': '140,81,10'}
SUM = {}; TOP = {}
for G in ('Gar', 'Mac'):
    Lr = pickle.load(open(f'{WORK}/layers_{G}.pkl', 'rb')); CV = {k: Cover(v) for k, v in Lr.items()}
    PS = {(r['item'], r['chrom'], r['start0'], r['end']): r for r in rd(f'{AUD}/period_scores_{G}.tsv')}
    rec = []

    def add(layer, c, s, e, label, conf, ev, lost_at, unit='', n=''):
        s = int(s); e = int(e)
        rec.append(dict(genome=G, layer=layer, chrom=c, start0=s, end=e, bp=e - s, proposed_label=label, unit_bp=unit, n_units_or_genes=n, confidence=conf, evidence=ev, lost_at=lost_at,
                        in_candidate_centromere_interval=int(CV['cen31'].cov(c, s, e) > 0), already_in_catalogue_bp=CV['cat'].cov(c, s, e)))

    for r in rd(f'{AUD}/gene_clusters_{G}.tsv'):
        if float(r['cat_share']) >= 0.5: continue
        p = PS.get(('gene_cluster', r['chrom'], r['start0'], r['end']), {}); per = p.get('periodic') == 'yes'; reg = float(r['spacing_cv']) < 0.2
        lost = 'never a candidate (57/58 tier p99.9)' if float(r['in02_share']) < 0.5 else 'step 03 (no confident tile)' if float(r['tC_share']) < 0.3 else '56 / val56'
        add('gene_array_candidate' if per or reg else 'gene_cluster', r['chrom'], r['start0'], r['end'], ('gene_array_candidate:' if per or reg else 'gene_cluster:') + r['gene_class'], 'high (annotated genes)' if per or reg else 'annotation only',
            f"{r['n_genes']} annotated genes, spacing median {r['spacing_median']} bp (CV {r['spacing_cv']}); periodicity score {p.get('score', 'NA')}", lost, r['spacing_median'], r['n_genes'])
    for r in rd(f'{AUD}/residual_tandem_local_{G}.tsv'):
        add('residual_tandem', r['chrom'], r['start0'], r['end'], f"tandem_unit_{r['lag_bp']}bp", 'high (two independent signals)', f"57 max_excess {r['max_excess_57']} (> p99.9 null); self-identity score {r['lag_identity_score']} at lag {r['lag_bp']}",
            'never a candidate (58b / 58c)' if float(r['in_02_share']) < 0.5 else 'step 03 (interval tiled with another period; W / J tiles)', r['lag_bp'], round((int(r['end']) - int(r['start0'])) / max(1, int(r['lag_bp']))))
    for r in rd(f'{AUD}/unsupported_periodic_stretches_{G}.tsv'):
        add('unsupported_periodic', r['chrom'], r['start0'], r['end'], r['proposed_label'], 'high' if not r['proposed_label'].startswith('new_unit') else 'medium (periodic, no family)', f"class {r['class']} periodic at {r['unit_bp']} bp, score {r['periodicity_score']}",
            'definitions (support filter: < 8 copies >= 80 %)', r['unit_bp'], round(int(r['bp']) / max(1, int(r['unit_bp']))))
    for r in rd(f'{AUD}/orphan_stretches_{G}.tsv'):
        if int(r['n_tiles']) < 3 or r['sequence_type'] == 'unsupported': continue
        p = PS.get(('orphan_stretch', r['chrom'], r['start0'], r['end']), {})
        if p.get('periodic') != 'yes': continue
        add('orphan_stretch', r['chrom'], r['start0'], r['end'], r['family'], 'high', f"{r['n_tiles']} tiles >= 80 % ({r['n_confident']} complete), mean identity {r['mean_identity']}, periodic at {r['unit_bp']} bp (score {p.get('score')})",
            {'failed_val56': 'val56 (q0.9)', 'dropped_by_59': '59 overlap resolution', 'posterior_0.5_to_0.95': '56 posterior cut 0.95', 'fewer_than_4_confident_copies': '56 --min-c 4', 'HMM_background': '56 (background state)', 'run_edge_trim': '56 run trimming / 59'}[r['loss_reason']],
            r['unit_bp'], r['n_tiles'])
    if os.path.exists(f'{AUD}/long_period_repeats_{G}.tsv'):
        LP = {r['array_id']: r for r in rd(f'{AUD}/long_period_repeats_{G}.tsv') if r.get('call') == 'long_period_repeat'}
        for o in rd(f'{AUD}/orphan_stretches_{G}.tsv'):
            r = LP.get(o['array_id'])
            if r is None or int(o['n_tiles']) < 3 or int(o['n_families']) < 3: continue
            add('long_period_repeat', o['chrom'], o['start0'], o['end'], f"long_period_repeat:unit~{r['stretch_bp_median']}bp,period~{r['spacing_median']}bp", 'medium (repeat real; spacing CV ' + r['spacing_cv'] + ')',
                f"one of {r['n_stretches']} copies of a ~{r['stretch_bp_median']}-bp element in {o['array_id']} ({r['chrom']}:{r['start0']}-{r['end']}), cut into {o['n_families']} monomer classes; neighbouring copies {r['neighbour_identity_median']} % identical, flank {r['null_identity_median']} %",
                'val56 / 56 (' + r['loss_reasons'] + ')', r['spacing_median'], o['n_tiles'])
    for r in rd(f'{AUD}/minority_blocks_{G}.tsv'):
        add('minority_block', r['chrom'], r['start0'], r['end'], r['family_75'], 'high (copies >= 80 %, complete)', f"{r['n_confident_copies']} consecutive confident copies, mean identity {r['mean_identity']}, inside run {r['run_id']} labelled {r['run_family']}",
            '59 (one family per run)', '', r['n_confident_copies'])
    rec.sort(key=lambda r: (r['chrom'], r['start0']))
    cols = list(rec[0])
    with open(f'{AUD}/recovered_layer_{G}.tsv', 'w', newline='\n', encoding='utf-8') as fh:
        fh.write('\t'.join(cols) + '\n')
        for r in rec: fh.write('\t'.join(str(r[k]) for k in cols) + '\n')
    with open(f'{AUD}/recovered_layer_{G}.bed', 'w', newline='\n') as fh:
        fh.write(f'track name="SatChain_v4.8_recovered_layer_{G}" description="pipeline loss audit M095 2026-11-17: recovered layer (proposal, not part of the catalogue)" itemRgb="On"\n')
        for r in rec: fh.write(f"{r['chrom']}\t{r['start0']}\t{r['end']}\t{r['layer']}|{r['proposed_label'].replace(' ', '_')}\t0\t.\t{r['start0']}\t{r['end']}\t{COL[r['layer']]}\n")
    S = collections.defaultdict(lambda: [0, 0, 0, 0])
    for r in rec:
        a = S[r['layer']]; a[0] += 1; a[1] += r['bp']; a[2] += r['bp'] - r['already_in_catalogue_bp']; a[3] += r['in_candidate_centromere_interval']
    with open(f'{AUD}/recovered_summary_{G}.tsv', 'w', newline='\n') as fh:
        fh.write('layer\tn_items\tbp\tbp_not_in_catalogue\titems_in_candidate_centromere_intervals\ttop_chromosomes\tbp_median\tbp_min\tbp_max\n')
        for k, a in sorted(S.items(), key=lambda kv: -kv[1][2]):
            ch = collections.Counter()
            for r in rec:
                if r['layer'] == k: ch[r['chrom']] += r['bp']
            b = [r['bp'] for r in rec if r['layer'] == k]
            fh.write(f"{k}\t{a[0]}\t{a[1]}\t{a[2]}\t{a[3]}\t{'; '.join(f'{c}:{v}' for c, v in ch.most_common(3))}\t{int(np.median(b))}\t{min(b)}\t{max(b)}\n"); print(G, k, *a, flush=True)
    SUM[G] = S
    # top 20 recoverable items for the zoom pages: the largest of each layer first (round robin), so every kind is shown
    by = collections.defaultdict(list)
    for r in rec: by[r['layer']].append(r)
    for k in by: by[k].sort(key=lambda r: -(r['bp'] - r['already_in_catalogue_bp'] if k != 'minority_block' else r['bp']))
    quota = {'gene_array_candidate': 4, 'gene_cluster': 2, 'residual_tandem': 4, 'unsupported_periodic': 3, 'orphan_stretch': 2, 'long_period_repeat': 3, 'minority_block': 2}; top = []
    for k, q in quota.items(): top += by.get(k, [])[:q]
    with open(f'{AUD}/top20_recoverable_{G}.tsv', 'w', newline='\n', encoding='utf-8') as fh:
        fh.write('\t'.join(cols) + '\n')
        for r in top[:20]: fh.write('\t'.join(str(r[k]) for k in cols) + '\n')
# ---------------- ranked recovery table (both genomes)
L = {G: {(r['step'], r['category']): r for r in rd(f'{AUD}/loss_ledger_{G}.tsv')} for G in ('Gar', 'Mac')}


def led(G, prefix):
    for (s, c), r in L[G].items():
        if c.startswith(prefix): return r
    return {'bp': 0, 'n_items': 0}


def lay(G, k, i=2): return SUM[G][k][i] if k in SUM[G] else 0


HH = {G: [r for r in rd(f'{AUD}/hidden_hor_{G}.tsv') if r['call'] == 'hidden_higher_order_unit'] for G in ('Gar', 'Mac')}
UM = {G: list(rd(f'{AUD}/run_unit_mismatch_{G}.tsv')) for G in ('Gar', 'Mac')}
T = []


def rowt(rank, what, gar, mac, questions, change, step, risk, without, files):
    T.append(dict(rank=rank, recovered=what, Gar=gar, Mac=mac, matters_for=questions, minimal_change=change, at_step=step, risk=risk, recoverable_without_changing_the_pipeline=without, files=files))


f = lambda G, k: f"{lay(G, k, 0)} items, {lay(G, k) / 1e6:.2f} Mb"
rowt(1, 'gene arrays and gene clusters outside the catalogue (miR-430, tRNA, snRNA U3 / U4 / U6, 5S remnants)', f"array candidates {f('Gar', 'gene_array_candidate')}; clusters {f('Gar', 'gene_cluster')}",
     f"array candidates {f('Mac', 'gene_array_candidate')}; clusters {f('Mac', 'gene_cluster')}", 'gene arrays (largest bp; miR-430 arrays are almost absent from the catalogue)',
     'add an annotation-seeded candidate route: clusters of >= 5 same-class genes <= 5 kb apart become candidate intervals for step 03 with the median gene spacing as the seed period (separate annotation script, as the author rule of 2026-11-17 asks); or lower nothing and keep them as an annotation layer',
     '58c (new route) or a new annotation layer after 59', 'irregular clusters are not tandem arrays: 03 will tile them badly; keep them as gene_cluster, not satellite; tRNA pseudogenes of SINE origin inflate tRNA clusters',
     'yes: recovered_layer (gene_array_candidate / gene_cluster)', 'gene_clusters_<G>.tsv, genes_by_level_<G>.tsv')
rowt(2, 'tandem sub-arrays whose period differs from the single seed period of their 02 interval (tiled as W / J), and p99.9 tandem windows never routed to 03', f('Gar', 'residual_tandem'), f('Mac', 'residual_tandem'),
     'family definitions (new units), candidate centromere flanks, satellite Mb',
     'step 03: split an interval where the 57 best lag changes (the windows exist in scan57) and seed each block with its own lag; or accept k-mer rescue candidates on a per-block basis (novel bp >= 2 % of the BLOCK, not of the array)',
     '03 (seed per block) / kmer_rescue.py:164 (NOVEL_FRAC x array)', 'more classes per interval (MAX_CLASSES 12 would bind more often); short minisatellites (20-60 bp) dominate the list, so satellite Mb >= 100 bp barely moves',
     'yes: recovered_layer (residual_tandem, with the lag as unit)', 'residual_tandem_local_<G>.tsv, residual_tandem_scored_<G>.tsv')
rowt(3, 'copies of another family inside catalogue runs (one family per run) and the letter / subfamily / variant levels that never reach the catalogue',
     f"minority blocks {lay('Gar', 'minority_block', 0)} ({lay('Gar', 'minority_block', 1) / 1e6:.2f} Mb); minority bp {int(led('Gar', 'confident copies of another family')['bp']) / 1e6:.2f} Mb in {led('Gar', 'confident copies of another family')['n_items']} runs",
     f"minority blocks {lay('Mac', 'minority_block', 0)} ({lay('Mac', 'minority_block', 1) / 1e6:.2f} Mb); minority bp {int(led('Mac', 'confident copies of another family')['bp']) / 1e6:.2f} Mb in {led('Mac', 'confident copies of another family')['n_items']} runs",
     'family definitions (bp per family, families that exist only as minorities), candidate centromeres (which family / subfamily sits in the array)',
     '59: write per-run family composition columns (families and bp, n_letters, subfamily of the majority) and split a run where >= 3 consecutive confident copies of another family start; carry subfamily_id (letter) and the V subfamily into the catalogue',
     '59_final_catalogue.py:183 (stats) and the catalogue columns', 'more, shorter runs; tiers and family ranks shift slightly; interleaved arrays (HOR-like) must not be split (keep the composition columns instead)',
     'yes: recovered_layer (minority_block) + minority_family_runs_<G>.tsv', 'minority_family_runs_<G>.tsv, minority_blocks_<G>.tsv')
rowt(4, 'long-period repeats: one long element cut into several monomer classes, runs dropped by val56 / the posterior cut', f('Gar', 'long_period_repeat'), f('Mac', 'long_period_repeat'),
     'family definitions (these classes are supported but are not monomers: they inflate the family count), satellite Mb (correctly excluded at the monomer scale)',
     'definitions: flag classes whose copies never neighbour a copy of the same class (self-transition 0) and whose run fails val56 as element pieces, keep them out of the family count; architecture layer: describe them as long-period units',
     'denovo_v3 support filter (add a tandem-neighbour condition) / architecture layer', 'a real composite satellite (unit of several monomers in tandem, e.g. the LG20 1,455-bp unit) has the same class pattern: the neighbour-identity and period test is needed to tell them apart',
     'yes: recovered_layer (long_period_repeat)', 'long_period_repeats_<G>.tsv')
rowt(5, 'units stored at a multiple of the true unit (hidden higher-order units and period multiples)', f"{len({r['family'] for r in HH['Gar']})} families, {sum(int(r['confident_bp']) for r in {r['letter']: r for r in HH['Gar']}.values()) / 1e6:.2f} Mb confident bp",
     f"{len({r['family'] for r in HH['Mac']})} families, {sum(int(r['confident_bp']) for r in {r['letter']: r for r in HH['Mac']}.values()) / 1e6:.2f} Mb confident bp",
     'family definitions (unit length, copy number, identity families of sub-units), candidate centromeres (monomeric vs higher-order)',
     'definitions: after the families, test every representative against itself at L / 2, L / 3, L / 4 (this audit) and write unit_bp_primitive and n_subunits; do not re-tile',
     'new column in families.tsv (denovo_final.py) and in the catalogue', 'a diverged internal duplication is not a higher-order repeat of an existing family; label it as structure of the unit, not as a new family',
     'yes: hidden_hor_<G>.tsv (table per family; no coordinates needed)', 'hidden_hor_<G>.tsv, hidden_hor_sweep_<G>.tsv')
rowt(6, 'unsupported classes that are periodic units (short arrays, long units with < 8 copies)', f('Gar', 'unsupported_periodic'), f('Mac', 'unsupported_periodic'),
     'family definitions (small families, long units), satellite Mb', 'definitions: second support route = class periodic at its own length in the genome (contiguous stretch >= 2 units, score >= PERIODIC_EXCESS) and >= 3 good copies; family by the usual threshold',
     'denovo_v3.py:75 (support filter)', 'the 5 % chance level of the family threshold applies per class: with ~14,000-19,000 unsupported classes a join without the periodicity condition would add hundreds of chance members',
     'yes: recovered_layer (unsupported_periodic) + unsupported_classes_<G>.tsv', 'unsupported_classes_<G>.tsv, unsupported_periodic_stretches_<G>.tsv')
rowt(7, 'short stretches of supported families outside every run (fewer than 4 confident copies, posterior 0.5-0.95, val56 failures that are periodic)', f('Gar', 'orphan_stretch'), f('Mac', 'orphan_stretch'),
     'family definitions (dispersed short arrays = seeds), satellite Mb (small)', 'chain: keep the posterior 0.5 runs and the 3-copy stretches as a tier-2 set (flag, not catalogue rows); val56: test the run at its own unit lag instead of the 2-kb window mean',
     '56_path_hmm.py:106 (--min-c, --post) / val56_runfilter.py:155', 'more false runs in TE-rich intervals if promoted to the catalogue; as a flagged tier there is none', 'yes: recovered_layer (orphan_stretch)', 'orphan_stretches_<G>.tsv')
rowt(8, 'run unit taken from the 02 period instead of the copies', f"{len(UM['Gar'])} runs, {sum(int(r['bp']) for r in UM['Gar']) / 1e6:.2f} Mb; unit class flips in {sum(1 for r in UM['Gar'] if r['unit_class_catalogue'] != r['unit_class_by_class_length'])}",
     f"{len(UM['Mac'])} runs, {sum(int(r['bp']) for r in UM['Mac']) / 1e6:.2f} Mb; unit class flips in {sum(1 for r in UM['Mac'] if r['unit_class_catalogue'] != r['unit_class_by_class_length'])}",
     'candidate centromeres (only unit >= 100 bp runs can be candidates), gene arrays (59b expected gene share uses unit_bp), satellite Mb', '59: unit_bp = consensus length of the dominant class (or median copy length of the confident copies); keep the 02 period as unit_bp_02',
     '59_final_catalogue.py:180', 'K (k-mer) classes carry the long unit, C classes the sub-unit: decide which one is the unit of record (author)', 'yes: run_unit_mismatch_<G>.tsv (corrected unit per run)', 'run_unit_mismatch_<G>.tsv')
rowt(9, 'copy-level information written by 03 and never read: phase offset (cut position), truncated-but-identical copies, qc flags, class consensus length vs copies',
     f"{led('Gar', 'confident copies cut out of phase')['n_items']} confident copies out of phase; {led('Gar', 'classes whose copies are shorter')['n_items']} classes with a too-long consensus",
     f"{led('Mac', 'confident copies cut out of phase')['n_items']} confident copies out of phase; {led('Mac', 'classes whose copies are shorter')['n_items']} classes with a too-long consensus",
     'family definitions (mutation rates near the cut, length variants), architecture', '03: consensus by medoid start + gap / insertion voting (pilot proposal of 2026-11-11); mutation_rates.py: use phase_offset_bp to choose the cut per copy',
     '03_monomer_copies.py:209-222, 508', 'changes every class consensus (a full fresh run)', 'partly: class_length_<G>.tsv lists the classes; the offsets are already in the 03 table', 'class_length_<G>.tsv, tiles_summary_<G>.tsv')
rowt(10, 'gene arrays inside candidate centromere intervals (flags set to na) and mini-satellite runs excluded from the largest-cluster rule',
     str(led('Gar', 'gene arrays')['real_signal_or_noise']) if led('Gar', 'gene arrays').get('real_signal_or_noise') else '', str(led('Mac', 'gene arrays')['real_signal_or_noise']) if led('Mac', 'gene arrays').get('real_signal_or_noise') else '',
     'candidate centromeres', '59: fill putative_centromeric_array_L1 for every run (location is a fact), keep the eligibility rule in a second column', '59_final_catalogue.py:287', 'none (adds a column)', 'yes: overlap of the catalogue with 31_centromere_summary (numbers in the ledger)', 'loss_ledger_<G>.tsv')
with open(f'{AUD}/recovery_table.tsv', 'w', newline='\n', encoding='utf-8') as fh:
    cols = list(T[0]); fh.write('\t'.join(cols) + '\n')
    for r in T: fh.write('\t'.join(str(r[k]).replace('\t', ' ') for k in cols) + '\n')
print('recovery table', len(T), 'rows')
