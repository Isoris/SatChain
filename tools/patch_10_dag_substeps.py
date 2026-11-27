"""patch_10_dag_substeps.py: the DAG data gains what happens INSIDE a stage (key `steps`: 'name | module | what'), so that a step
that is not a stage of its own (k-mer rescue, batch-edge repair, hidden-multiple split, ... inside step 03) is visible on the map.
The driver ignores the key; docs/DAG.tsv and the page show it. Run once."""
import os
p = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'dag', 'stages.toml')
s = open(p, encoding='utf-8').read()
S03 = '''steps = [
  "1 seed | 03_monomer_copies.py | approximate period of the 02 table as a prior; detector seed units (seeds_v2, SATCHAIN_SEED_UNITS) enter as extra classes D01..",
  "2 library loop | 03_monomer_copies.py + StringDecomposer | tile the array, extract copies, fix strand and phase, cluster copies into classes (identity 90 %, coverage 0.85, length), consensus per class = a library; repeat until boundaries stop moving",
  "3 pool low | 03_monomer_copies.py --pool-low | copies failing the rebuild identity gate are clustered among themselves: classes P01..",
  "4 K-MER RESCUE | kmer_rescue.py --kmer-rescue all | additive: candidate units from canonical 15-mer recurrence spacing (units 30-3,000 bp), second loop with the library frozen, accept or reject each candidate (support, new bp, margin, new >= 3 x lost, no harmonic): classes K01..; tables 03k_candidates.tsv, 03k_library.tsv",
  "5 batch-edge repair | v49_fixes.py --edge-fix | tiles cut at the 5,000-bp StringDecomposer batch limits are replaced by one-window tiles",
  "6 hidden multiples | v49_fixes.py --split-multiples clear, SATCHAIN_SPLIT_EVIDENCE=1 | a class that is n x a shorter period is replaced by its sub-unit classes only under the evidence rule (primitive share, information gain on >= 20 copies); tables 03_unit_reduction.tsv, 03_subunit_slots.tsv",
  "7 clean-up and ledger | 03_monomer_copies.py | duplicate and overlapping tiles resolved; every copy left out of the last rebuild with its reason: 03_rebuild_ledger.tsv; per-array status: 03_array_status.tsv",
  "8 architecture metadata | 03c_architecture.py | per array: primitive motif and its share, interruption density, recurring element clusters: 03_architecture.tsv",
]
'''
for sid in ('s03_sat', 's03_new'):
    a = f'[[stage]]\nid = "{sid}"\n'
    assert s.count(a) == 1
    if f'{a}steps' not in s: s = s.replace(a, a + S03)
MORE = {
 'defs3_final': ['family | denovo_final.py | families of defs 1 cut once more at the per-family gap cut of defs 2',
                 'subfamily | denovo_final.py + satutils_contrib/lengthfirst_utils.py | copies projected on the family representative; linked diagnostic positions; average-linkage clustering; k = 2..12 by silhouette (finest within 0.02 of the best); length events as single characters (LENGTHFIRST = 2)',
                 'letter | denovo_final.py | classes of one subfamily joined at 90 % identity'],
 'A_runs': ['56 copy-chain HMM | 56_path_hmm.py | copies as confident / weak / junk / gap observations; two-state HMM; run = posterior >= 0.95, trimmed to confident copies, >= 4 confident copies; continuity by evidence; split at assembly gaps',
            'run check | val56_runfilter.py | mean 1-kb tandem signal of the run (step-57 scan) against the background quantile',
            'catalogue pass 1 | 59_final_catalogue.py (imports 59b_gene_arrays.py, classify_rules.py, gaps.py, unit_reduction.py) | overlapping runs resolved, gates G1-G3, family, unit class, gene arrays, tiers: PROVISIONAL labels',
            'names | 59d_family_names.py | display names and tiers on the final family column'],
 'fork': ['unit of a copy | fork_route.py + sizerule.py | primitive period of the class consensus (a 30-bp class that is (AC)15 is a 2-bp unit)',
          'segments | fork_route.py | consecutive copies of one array with one size class',
          'route | sizerule.py | satDNA (unit >= 100 bp and the tandem floor), small_repeat (micro, mini), or unrouted with a reason; both rule sets computed'],
 'xsp_update': ['fast pass | xsp_library.py | shared canonical 8-mers on the circular sequence; simple repeats by motif',
                'verification | xsp_library.py + edlib | circular alignment on both strands: identity, reciprocal coverage, length multiple',
                'edges | xsp_library.py | typed by evidence: near identical, related variant, homologous family, broad lineage, same motif; ambiguous links kept',
                'global ids | xsp_library.py | founder rule (no chaining); bridges listed, never merged; threshold sweep; release folder'],
 'e_scan': ['regions | e_compound_scan.py | small-repeat segments of the fork, merged within 2 kb, padded 500 bp, per primitive motif',
            'tracts and interruptions | e_compound_scan.py | exact (motif)n tracts; gaps: point change, short interruption, block end, or a recurring long break (module boundary)',
            'elements | e_compound_scan.py | interruptions clustered at 80 % identity; element = >= 3 copies above the chance threshold of shuffled interruptions',
            'compounds and tests | e_compound_scan.py | blocks with a recurring element; order test and variant-position test with NEG- shuffles and POS- synthetic modules'],
}
for sid, steps in MORE.items():
    a = f'[[stage]]\nid = "{sid}"\n'
    assert s.count(a) == 1, sid
    if f'{a}steps' not in s: s = s.replace(a, a + 'steps = [\n' + ''.join('  "' + x.replace('"', "'") + '",\n' for x in steps) + ']\n')
open(p, 'w', encoding='utf-8', newline='\n').write(s)
print('sub-steps written')
