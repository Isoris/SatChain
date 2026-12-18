"""n04_n06_contract.py (2026-12-18, lane WL139): the CONTRACTS of N04-A, N04-max, N05-A / N05-C, N06b-A and N06c-A, written and committed
BEFORE any real score was computed. Design approved by the author (register WL139_Q08_N04_N05_N06BC_DESIGNS; decision table WL06, 18 Dec 2026).
Known when this was written: shapes only (chains, blocks, arrangements, junction-group sizes and lengths, entries per stratum). No real
coverage, junction identity comparison or property-abundance association had been looked at. The five 47-bp junctions of the focal block were
known to be identical (that is the published observation N05 asks about).
Every constant the stages use is read from here. A change after the first real score is a deviation and must be reported.
CLI: python -B -P -X utf8 code/n_series/n04_n06_contract.py --to <folder>   writes CONTRACTS.json"""
import argparse, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

VERSION = 'N04_N06_contract_v1 (2026-12-18)'
SEED = 20261218
ALPHA = 0.05
# ------------------------------------------------------------------ N04
GAP_BP = 50; GAP_SENS = (30, 100)          # blocks = chains split at gap_bp > GAP_BP, fixed by the design; the others are labelled sensitivity
B = 999; B_CAL = 200                       # null replicates; a separate set of permutations (other seed) for eligibility and for the scale calibration
MIN_COPIES = 6; MIN_ARRANGEMENTS = 20      # copies per unit (module_order MIN_TOKENS); distinct block orders (below 20 no P <= 0.05 exists)
BANDS = ((2, 3), (4, 7), (8, 15), (16, 31), (32, 10 ** 6))    # N04-max scales: distance in collapsed tokens between the two copies of the pattern
MAX_TOKENS = 900
SIM_REPS = 1000; SIM_B = 199; SIM_LEVEL = 0.999               # calibration: chains per cell, replicates, one-sided confidence of 'clearly above ALPHA'
NULL_CELLS = ('iid', 'within_persist_0.3', 'within_persist_0.6', 'within_persist_0.8', 'within_successor_0.5', 'within_successor_0.8', 'block_pool',
              'cross_persist_0.3', 'cross_persist_0.6', 'cross_persist_0.8', 'cross_successor_0.5', 'cross_successor_0.8', 'cross_fitted')
REPORT_CELLS = ('local_block_amplification_0.5',)
# ------------------------------------------------------------------ N05
N05_MIN_SETS = 50; N05_LEN = 0.25; N05_GC = 0.10; N05_COMPLEXITY = 0.15; N05_COPIES = 5
# ------------------------------------------------------------------ N06b
EPS_GRID = (0.001, 0.003, 0.01, 0.03, 0.1); N06B_CUT = 0.01
# ------------------------------------------------------------------ N06c
N06C_PROPS = ('gc', 'dyad', 'complexity', 'host_register'); N06C_B = 9999; N06C_MIN_STRATUM = 5; N06C_EFFECT = 0.2; N06C_BOOT = 2000

C = {
 'N04A_BLOCK_PERMUTATION': dict(
  question='Is the order of the blocks of a chain more repetitive than another order of the same blocks?',
  H0='the order of the blocks of the unit is exchangeable', H1='a pattern of entries recurs along the unit because of the order of its blocks',
  unit='chain (ordered E copies of one compound block within one junction-defined module); sensitivity: locus (all chains of a scan region, a chain end is always a block end)',
  block=f'maximal run of copies with gap_bp <= {GAP_BP}; sensitivity {GAP_SENS}',
  eligible_set=f'>= {MIN_COPIES} copies; >= 2 distinct blocks; >= {MIN_ARRANGEMENTS} distinct block orders; smallest attainable P <= {ALPHA}, read from {B_CAL} separate permutations (share at their maximum), never from the observed order; unit <= {MAX_TOKENS} copies',
  score='repeated-pattern coverage: tokens = entry + strand, consecutive equal tokens collapsed, best local self-alignment off the diagonal of module_order.sw (match 2, mismatch -2, gap -1); coverage = copies in same-label aligned pairs (either side) / all copies of the unit. The collapse and the alignment are repeated in every replicate',
  tail='upper', null=f'uniform random order of the blocks, B = {B}, P = (1 + #null >= observed) / (B + 1)', preserves=['block multiset', 'order and gaps inside each block', 'copies per entry', 'blocks per unit'],
  destroys=['adjacency across block ends', 'every arrangement larger than a block'],
  cannot_show='structure inside a block is invisible; identical blocks give no support; a small P does not separate a module from first-order dependence that crosses the block ends, unless the calibration shows that it does',
  family='all eligible chains of both haplotypes together', multiplicity='Benjamini-Hochberg', seed_rule='md5(SEED | analysis | unit)[:8]'),
 'N04MAX_SEARCH_REPLAY': dict(
  question='Does any chain hold a repeated arrangement larger than expected when the whole search is replayed on reordered blocks?', H0='as N04-A, in every unit', H1='at least one unit has a pattern above the maximum of the replayed search',
  unit='chain', eligible_set='as N04-A', score=f'per unit and scale band {BANDS} (token distance of the two copies): best local alignment inside the band with free ends (boundaries), kept only with >= 3 same-label pairs of >= 3 labels (filters of module_order), coverage, then (coverage - mean) / max(sd, 1 / copies) with mean and sd of the {B_CAL} separate permutations (scale calibration); maximum over the bands; for the family the maximum over all units of a haplotype',
  tail='upper', null=f'N04-A permutation, complete search in each of B = {B} replicates; p = (1 + #null_max >= observed_max) / (B + 1)', preserves=['as N04-A'], destroys=['as N04-A'],
  family='one statement per haplotype; per unit the same null maximum gives a family-wise P', multiplicity='maximum statistic (family-wise)', seed_rule='as N04-A'),
 'N04_CALIBRATION_RULE': dict(rule=f'{SIM_REPS} synthetic chains per cell with the block shapes of real chains (shapes only), {SIM_B} permutations. A cell fails when the one-sided {SIM_LEVEL} Clopper-Pearson lower bound of its false-call rate at {ALPHA} is above {ALPHA}. ONE failing null cell makes the test NOT ELIGIBLE: no real P is computed and the observed coverage is reported as a description only',
  null_cells=NULL_CELLS, cell_meaning=dict(iid='independent tokens', within_persist='first-order persistence inside a block, blocks independent', within_successor='each label has a preferred successor, inside a block only', block_pool='blocks drawn from a small pool in random order', cross_persist='first-order persistence that continues across the block ends', cross_successor='preferred successor that continues across the block ends', cross_fitted='order-1 chain fitted to the neighbour pairs INSIDE the 50-bp blocks of the real chains (per haplotype and motif), continued across the block ends: the real first-order structure without any higher order'),
  report_only=REPORT_CELLS, power='planted modules of 2, 3 or 4 blocks, 3, 4 or 6 copies, 0 / 10 / 25 % of the blocks lost; below 0.8 = insufficient power'),
 'N05A_MATCHED_BOUNDARIES': dict(
  question='Is the junction set of Mac_AC block 39649 (five 47-bp junctions) more uniform than natural junction sets found by the same boundary selection?', H0='the focal set is exchangeable with its matched natural sets', H1='its minimum pairwise identity is higher',
  unit='junction SET (one junction group of the scan); the 47-bp and the 80-bp interval are one observation', eligible_set=f'junction groups of both haplotypes selected by the scan (41-200 bp, recurring within 5 kb at >= 90 %, left module guard), with the same host motif, >= {N05_COPIES} junctions (larger sets: the first {N05_COPIES} in genome order), median length within {N05_LEN:.0%}, GC within {N05_GC}, linguistic complexity within {N05_COMPLEXITY}, and the same flank state (the E entry left of the junctions is the same in the whole set, and so is the one on the right, or not)',
  score='minimum pairwise identity of the set (100 x (1 - edit distance / longer length)); pairs stay dependent', tail='upper', null='rank of the focal set among the matched natural sets, P = (1 + #>=) / (sets + 1)', preserves=['boundary selection', 'matched covariates'], destroys=['nothing: natural controls'],
  family='one test', multiplicity='none', fallback=f'fewer than {N05_MIN_SETS} matched sets: N05-C, descriptive, no P. Calipers are not widened to reach {N05_MIN_SETS}; the number of sets under wider calipers is listed'),
 'N06B_OPPORTUNITY': dict(
  question='How many independent origins of the sequence of an entry would point changes of its host tract give, and how many loci hold it?', H0='none (descriptive model, no P value)', H1='none',
  unit='entry; the sequence is its most common exact reading, because the probability is that of ONE sequence. The whole entry (all readings) is a separate column and is not compared with the expectation', eligible_set='every entry with >= 3 copies; host motif p bp',
  score='E(e) = (host tract bp / p) x phases at the smallest distance x (e/3)^d x (1 - e)^(L - d), d = fewest edits to the pure motif',
  null=f'no fitted rate: E on the grid {EPS_GRID} and at e = d / L, the value at which E is largest. Search-adjusted: A = (number of sequences of that length and distance, C(L, d) 3^d) x P(Poisson(E) >= loci). Class "not reached at any rate" when A at the largest E is < {N06B_CUT}',
  assumptions=['every specific edit has the same probability e/3 per base', 'edits are independent, equal along the genome and over time', 'only the shortest edit path is counted', 'a new sequence arises in a pure tract, stepwise', 'insertion of foreign sequence, slippage, gene conversion and copying are NOT in the model', 'loci do not share ancestry under the model'],
  spread='chromosomes expected when the observed loci fall on the chromosomes in proportion to the host tract bp: sum over chromosomes of 1 - (1 - h)^loci; rate-free', calibration='closed form against simulated tracts; origin-only genomes with the same discovery rule: share of sequences called "not reached at any rate"'),
 'N06C_PROPERTIES': dict(
  question='Is a property of the entry sequence associated with its number of copies?', H0='abundance is independent of the property given haplotype, host motif, length bin and length', H1='an association (two-sided)',
  unit='entry', eligible_set=f'entries above chance (entry_state element) in strata haplotype x host motif x length bin of the scan with >= {N06C_MIN_STRATUM} entries; host_register only for motifs of >= 2 bp; a property without variation in a stratum gives no information there',
  properties=dict(gc='G + C share', dyad='longest perfect inverted repeat, arm bp x 2 / length, loop 0-10 bp', complexity='linguistic complexity of n06a', host_register='length is a multiple of the motif period (the tract after the copy stays in the register of the tract before it)', length='CONFOUNDED: the chance threshold and the edits allowed by the 80 % rule both depend on length. Description only, no P'),
  score='partial rank correlation: ranks inside the stratum, the length rank regressed out, residuals pooled over strata; abundance = copies (sensitivity: loci)',
  null=f'neutral background: abundance residuals permuted among the entries of a stratum, B = {N06C_B}, P = (1 + #|null| >= |observed|) / (B + 1)', preserves=['properties and lengths', 'abundances per stratum', 'the detection threshold, constant in a stratum'], destroys=['property-abundance link inside a stratum'],
  family='4 properties x 2 haplotypes = 8 tests', multiplicity='Benjamini-Hochberg', effect=f'coefficient with a bootstrap 95 % interval ({N06C_BOOT} resamples of entries inside strata); power is judged at {N06C_EFFECT}',
  calibration=f'{SIM_REPS} synthetic abundance sets on the real properties: independent; truncated at a threshold per length bin; growing with length. Same failure rule as N04', cannot_show='selection, function or retention: an association can come from recruitment by the 80 % rule or from repeated origin of host-like sequences'),
}

ADDENDUM = [dict(number=1, date='2026-12-18', when='before any real score', reason='author directive WL139_E_LENGTH_CONSTRAINT: the nested merge (length ratio 0.5) puts copies of very different length into one entry',
 changes=['the copy -> token table is an input (copy_groups.py); every table names its annotation; the current one is "library v1.1.0 entries"',
          'N06c: copy number and reference length both depend on the nested merge. Second sensitivity beside loci: abundance = copies whose length is >= 0.8 of the reference or the reverse. Effect only, no extra P value. An association whose sign or size depends on it is not reported as a property of the entries',
          'N06b: the expectation and the observed loci refer to ONE exact reading, so the nested merge does not enter the comparison'])]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); ap.add_argument('--to', required=True); a = ap.parse_args(argv)
    os.makedirs(a.to, exist_ok=True)
    with open(f'{a.to}/CONTRACTS.json', 'w', encoding='utf-8', newline='\n') as fh: json.dump(dict(version=VERSION, seed=SEED, alpha=ALPHA, contracts=C, addendum=ADDENDUM), fh, indent=1)
    print(f'{len(C)} contracts -> {a.to}/CONTRACTS.json')


if __name__ == '__main__':
    main()
