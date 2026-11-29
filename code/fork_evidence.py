#!/usr/bin/env python3
"""fork_evidence.py (SatChain v5.0, 2026-11-26; NEW; tests v2 2026-11-26; round 3 2026-11-27: strand-aware columns + checkpoints): the fork as EVIDENCE LAYERS
(docs/SPEC_fork_evidence_layers_v5.0.md, sections 2-4).

Every step-03 class and every segment gets one evidence label from sequence tests; unit length decides nothing (size bin = report
column under both rule sets of sizerule.py). No copy is moved and no lane exists: this stage only writes tables, for every class of
every set, with no restriction by unit length (author, 2026-11-26: the chain works on everything; there is no fork mode).

    motif_tract        consensus minimal period <= micro motif max (6 legacy_v49 / 9 design), or test R3 explained. Any unit length.
    compound_module    consensus = primitive-motif tract(s) + a non-motif E part, tracts >= COMPOUND_MIN_TRACT_SHARE of the unit, and the
                       E part recurs at a regular spacing in the stretch (module test). Module period is recorded, never used as a monomer.
    monomer_satellite  R3 not explained AND R2 periodic AND R4 support AND R1 distinct. Unit >= 10 bp.
    unresolved         everything else; the failing / untestable tests are named in label_reason.
Order of the rule: motif_tract > compound candidate (compound_module, or unresolved with the module result) > monomer_satellite > unresolved.
evidence_label_if_compound_tested_before_R3 = the label when a compound candidate goes to the module test before the R3 branch.

TWO READINGS of the periodicity tests are written side by side:
  v2 (columns without suffix; the label the other stages read)   adjacent-copy identity, indel tolerant
  v1 (columns with the suffix _fixedlag)                          fixed-offset Hamming lag of lane gdefs_gate_redesign_2026-11-23 (gr2 / gr5)

Stretch of a class (stretch_type):
  own          the longest block of consecutive copies of the class (gap <= one unit), FASTA through the .fai, cap 20 kb (gr2).
  interleaved  when that block has < 5 copies or < 300 bp: copies of the class <= 5 units apart, the space between them tiled by other
               step-03 copies of the array (sub-unit slots s1/s2/s3).
  array_run    (v2 only) when neither reaches 5 copies and 300 bp: the tandem run the class sits in = consecutive copies of the array
               whose class unit is 0.7-1.3 x this unit (sister classes), gap <= one unit; the run with most copies of the class, a
               20-kb window centred on them. R4 then counts the copies of all sister classes in the window (stretch_copies_all_classes).
  v1 uses own / interleaved only (stretch_source_fixedlag).

v2 measures (need edlib):
  adjacent-copy identity   windows of one unit (q = L; for L < 24 bp q = the smallest multiple of L >= 24 bp), <= 24 windows evenly
       spaced over the stretch; each window is aligned (edlib, infix) to the NEXT window with the start free within +-6 % of q (DET_TOL
       of gr2): identity = 1 - edit distance / q. Every window is re-anchored, so length differences between copies do not accumulate
       and a consensus that is shorter or longer than the tandem spacing (<= 6 %) is read at the true spacing.
       stretch_period_bp = median start-to-start spacing of the aligned windows (per unit); period_minus_unit_bp = that minus the unit.
       spectrum_period_relation = where the best period of the whole lag spectrum (1..min(stretch / 3, 2000) bp) lies: within_window,
       multiple_of_unit, submultiple_of_unit, motif_range, outside_window (reported, never silently accepted).
  NEG-shuffled null built the same way: the same windows on 50 base shuffles of the stretch.
  R2 periodic   adjacent-copy identity > max of the 50 shuffles.
  R3 motif      periodicity excess = (value - median of the 50 shuffles) / (1 - median), for the adjacent-copy identity (unit) and for
       the best Hamming lag identity at 1..micro motif max bp (motif; short lags do not drift). excess_unit - excess_motif <= delta =
       explained, when the motif lag identity itself >= floor; delta = 99th percentile of the difference and floor = 1st percentile of
       the motif lag identity over NEG-microsat-v2 synthetic stretches (motif 1..max bp, 5/10/15 % substitutions x 1/3/5 % indels,
       read at units of 10-99 and 100-400 bp), recomputed in every run. (The floor is on the raw lag, not on the excess: a
       mononucleotide tract keeps its lag under a base shuffle, so its excess is near 0.)
       Within delta but below the floor = no_motif_periodicity (cannot become motif_tract through R3).
  R4 support    >= 8 copies of the class at >= 80 % identity, and the stretch >= 300 bp with >= 5 copies.
  R1 distinct   fails when (a) the consensus is a 2-6x multiple of a shorter period p > micro motif max: identity of the consensus to
       itself rotated by round(L/k) (edit distance) >= max(75 %, max of 20 order-1 Markov decoys), AND the stretch carries that period
       (adjacent-window identity at p > max of the 50 shuffles); or (b) the unit is a 2-6x multiple (within 10 %) of a shorter class
       of the same array labelled monomer_satellite. decision_status = supported_monomer_reduction when the shorter period explains
       the stretch equally well (excess at p >= excess at L - delta), else ambiguous_keep_parent. The fork never rewrites step 03.
v1 measures: lag identity at the unit (max of L-1, L, L+1; Hamming) against 50 shuffles (R2); lag_unit - lag_micro <= delta with the
  motif lag >= floor (R3), delta / floor from the 600 NEG-microsat stretches of gr2 (seed 20261123; 1-6 bp reproduces 0.0041).
STRAND-AWARE reading (round 3, 2026-11-27; ADDED columns only: evidence_label and every earlier column are unchanged):
  The v2 measure compares a window with the next window on the same strand. A tandem whose copies alternate orientation is not seen.
  adjacent_identity_inverted   the reverse complement of each window is aligned (edlib, infix) inside the NEXT THREE window lengths, the
       same windows on the same 50 shuffles (its own null). Three lengths because the reverse complement of a window of an alternating
       tandem lies 1 to 3 units ahead depending on the phase of the window; the next window alone would see it at one phase only.
  periodicity_orientation   direct = adjacent identity above its null (R2 of v2); inverted = inverted identity above its null AND at least
       half of the windows individually above the window null (max single-window value over all shuffles); both = the two hold and
       the weaker excess is at least half of the stronger one (otherwise the stronger one is the call); none.
       inverted_window_share is written for every stretch. A stretch with ONE inversion has inverted windows only up to three units
       before the flip: a long stretch stays `direct` (a stretch of a few units can read `both`), and inversion_point_estimate = the
       first reverse-complement occurrence. Units below 24 bp are read in windows of several units: when that number is even, an
       alternating tandem is periodic window to window as well (same-strand period = two units); direct support is then asked at one
       unit (fixed lag L-1..L+1 above its 50 shuffles), so an alternating tandem reads `inverted` and a direct tandem of a short unit
       keeps `direct` (the first version of this round called every such stretch with both signals `inverted`; corrected 2026-11-27).
  unit_self_revcomp   yes when the consensus equals its own reverse complement at some rotation (identity >= max(75 %, 20 Markov decoys);
       palindromic monomers, motifs such as AT or ACGT): direct and inverted are then the same sequence and `both` says nothing more.
  stretch_strand_pattern   from the step-03 strands of the class copies of the stretch. Step 03 orients a copy against its class
       consensus; a copy is confident when strand_status = resolved (orientation margin >= ORIENT_MARGIN of step 03, class not
       palindromic). With >= 4 confident copies that are at least half of the copies: single_strand; two_domains (one flip, >= 2
       copies on each side; strand_flip_position = start of the first copy after it); alternating (>= 80 % of adjacent pairs flip);
       scattered_flips; otherwise uncertain. reverse_copy_share = share of '-' among the confident copies.
  evidence_label_strand_aware   the v2 rule with R2 = the larger of the direct and the inverted excess above a null that takes the larger
       too (per shuffle, max of the two excesses; max over the 50), and R3 on that excess with its own delta (99th percentile over the
       NEG-microsat-v2 stretches). A stretch too short for the inverted windows (< 5 window lengths) keeps the v2 reading.
  Controls: POS-inverted-tandem, POS-two-domain, NEG-palindromic-unit; the earlier controls carry the strand-aware columns too.
  Segments are not read strand-aware in this round.
module test  E part = the longest non-tract interval (>= 4 bp) of the circular consensus; probe = the E part (first 24 bp; padded to
  8 bp); occurrences = non-overlapping matches in the stretch (either strand, <= 15 % mismatches); module_test.test_unit on their
  starts (NEG-uniform, NEG-phase), BH within genome, q <= 0.05 and >= 95 % shift-robust. Run for every class with a tract and an E part.
Independent fields on every class, whatever the label: primitive_motif (primitive unit of the consensus, periods < 100 bp), tract_motif,
  motif_tract_share_of_unit, e_part_present, e_part_seq, module_test_result (module_support | module_call_not_shift_stable |
  no_module_support | untestable: reason | not_applicable).
segments  one row per stretch of consecutive copies of one class (gap <= one unit). Own tests when the segment alone meets R4
  (>= 8 copies at >= 80 % and >= 300 bp); otherwise the class label with label_source = class.
Missing evidence is written as `untestable` with a reason, never as 0.
Synthetic controls of every run (evidence_controls.tsv, cells in evidence_summary.tsv): NEG-microsat (gr2), NEG-microsat-v2,
  POS-synthetic (gr2), POS-synthetic-grid (units 10-1500 bp x 5/10/15 % substitutions x 1/3/5 % indels), POS-synthetic-lattice-offset
  (consensus 2-6 % shorter / longer than the spacing), POS-synthetic-polyA-unit (AT-rich unit with a poly-A tract of variable
  length), NEG-shuffled-grid, POS-synthetic-3x-multiple, POS-synthetic-compound with
  tract-length jitter 0 / +-1 / +-2 motif units.

PROGRESSIVE SAVING (checkpoint.py, 2026-11-27): <dest>/_checkpoint/controls.jsonl (unit = one control cell: control x micro motif range x
  substitutions x indels x unit / jitter / offset; the gr2 controls of each motif range = one unit each) and arrays.jsonl (unit = one array
  batch: consecutive arrays in (set, array id) order until 20,000 copies or --batch-arrays arrays). Each unit is saved by the parent as soon
  as it finishes (a compressed pickle, so tuples, floats and the shared ev1 / ev2 objects come back exactly); a restart with the same
  fingerprint (md5 of this script, module_test.py, sizerule.py, fork_route.py; seed; batch size; md5 / size+mtime of every input; limit file)
  skips the saved units, other fingerprints set the checkpoint aside (<name>.jsonl.stale_<n>). Every evaluation is seeded by its own key,
  so the order of work does not matter. BH, the labels (R1 part b reads shorter classes of the array), the class / segment / control
  tables, validation and summary are computed after loading, over all units. --fresh starts again. A run stopped and resumed writes the
  same tables byte for byte as an uninterrupted one (evidence_summary.tsv apart from its 'run' rows); test: tests/test_fork_evidence.py.
  Test hook: FORK_EVIDENCE_STOP_AFTER=N stops the process hard after N saved units.
Reads  <set dir>/03_monomer_copies.tsv, 03_array_consensus.tsv, 02_satellite_arrays.tsv; optional 03_unit_reduction.tsv (step-03 record of
       reduced multiples: annotation + R1 check on the parent consensus); the genome FASTA through its .fai (random access).
Writes <dest>/evidence_classes.tsv, evidence_segments.tsv, evidence_controls.tsv, evidence_summary.tsv, evidence_validation.tsv,
       evidence_disagreement.tsv. Exit 3 when copies in != copies in segments.
DECISIONS FE1-FE9 (2026-11-28; coded 2026-11-29). ADDED columns, controls and tables only: evidence_label, every earlier column and every
earlier control draw are unchanged (new controls are appended after the old ones, so the seed keys of the old ones do not move).
  FE1  module_support_status (+ reason, method validation): the module test as its own evidence field (vocabulary of evidence_status.py),
       never read by the label; summary rows 'label motif-first -> module-first'. NEG-synthetic-compound-scattered = E copies at random
       places of one (motif)n tract (the NEG- category of the module test).
  FE2  compound_candidate_strict_0p85, compound_screen, compound_rescue_status: 0.50 stays the screen, 0.85 is a sensitivity column, a class
       below 0.50 with a tract and an E part enters the rescue lane (module test already run for it); never promoted. Controls
       POS-synthetic-compound-lowshare, NEG- = monomers with one tract per copy (POS-synthetic-polyA-unit, now with its module test).
  FE3  no family-name rule by default: --neg-family-regex is empty; a named regression report against an OLDER table needs --baseline-classes
       AND a regex (validation_set NEG-baseline-motif-name-regex) and is skipped when the table is absent. --neg-classes = a curated list of
       independently characterised primitive-motif classes (by coordinates, or by the ids of THIS run). The validation of record = the
       planted controls, per cell (evidence_validation_cells.tsv, evidence_status.validate_cells).
  FE4  array_run_sister_identity / array_run_series_support / array_run_status: the three evidence levels apart (array organisation = R2 on
       the run; class homology = its own >= 8 good copies; series membership = identity of the class consensus to a sister class of the run,
       above max(SERIES_MIN_ID, 20 Markov decoys)). Controls POS-interleaved-variants, NEG-unrelated-inserts.
  FE5  r1_rescue_*: the best 2-6x submultiple whose consensus self identity is below R1_FLOOR (75 %) and R1_RESCUE_MARGIN above its decoys, with
       the stretch test at that period; never read by the label. Controls NEG-distinct-3-block, POS-synthetic-3x-multiple-divergent.
  FE6  strict strand reading side by side: *_strict columns = step-03 orientation_margin >= ORIENT_STRICT_MARGIN and identity >=
       ORIENT_STRICT_ID; ambiguity counts. Copy-strand controls (planted strands, the step-03 margin formula): evidence_strand_controls.tsv.
  FE7  strand_aware_discordant, strand_aware_discordance (which way), both labels kept.
  FE8  inversion_point_status / _window_bp / _identity / _source_window_start0, strand_flip_copy_index, strand_flip_status: two estimates,
       report only, 'candidate orientation transition' (NOT a validated inversion). Controls POS-multi-transition, NEG-gap-direct.
  FE9  segments read strand-aware: evidence_label_strand_aware, periodicity_orientation, adjacent_identity_inverted, strand_aware_test_state
       and the step-03 strand pattern of the segment in evidence_segments.tsv; summary rows segment against class.
usage: fork_evidence.py --genome G --set existing=<dir> [--set new=<dir>] --fasta <fa> --dest <dir> [--neg-classes <tsv>] [--baseline-classes <tsv>]
                        [--pos-families A,B] [--neg-family-regex RE] [--workers N] [--limit-arrays file] [--controls-cache pkl]
                        [--batch-arrays N] [--fresh]"""
import argparse, base64, collections, csv, os, pickle, random, re, sys, time, zlib
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sizerule, module_test, checkpoint
import evidence_status as ES          # read only: the status vocabulary and the per-cell validation rule (validate_cells)
from fork_route import prim
try:
    import edlib
except Exception:      # R1 and the v2 measures need an indel-aware identity; without edlib they are written as untestable
    edlib = None

csv.field_size_limit(1 << 30); TAB = '\t'
SEED = 20261123
MINC = 8; GOOD_ID = 80.0; STRETCH_MIN_BP = 300; STRETCH_MIN_COPIES = 5; NSHUF = 50; CAP = 20000; DET_TOL = 0.06      # gr2 / gr5 values
MONOMER_MIN_BP = 10                    # spec section 3: monomer_satellite from 10 bp
R1_K = (2, 3, 4, 5, 6); R1_FLOOR = 75.0; R1_DECOYS = 20; R1_LEN_TOL = 0.10                # gr_common.relation: k 2..6 within 10 %; floor of the chance threshold
INTERLEAVE_MAX_UNITS = 5               # an interleaved block spans up to a 6x arrangement (the R1 range)
SISTER_RATIO = (0.7, 1.3)              # gr_common 'same unit' length ratio: classes of one tandem run
ADJ_MIN_Q = 24; ADJ_MAX_WINDOWS = 24   # v2: window length floor in bp, windows per stretch
MIN_TRACT_BP = 8; MIN_TRACT_PERIODS = 3; E_MIN_BP = 4; PROBE_MIN_BP = 8; PROBE_MAX_BP = 24; PROBE_MISMATCH = 0.15
COMPOUND_MIN_TRACT_SHARE = 0.5         # proposal (author decision): the motif tracts are the larger part of a compound unit
# ---- decisions FE2-FE8 (2026-11-28). None of these constants is read by evidence_label.
COMPOUND_STRICT_TRACT_SHARE = 0.85     # FE2: the strict sensitivity reading named in the decision (a column, never a requirement)
R1_RESCUE_MARGIN = 5.0                 # PROPOSAL (FE5, not approved): percent points by which the consensus self identity of a submultiple below R1_FLOOR must exceed the max of its 20 Markov decoys
                                       # to be a rescue candidate. A margin and not a floor: the self identity at a shift of L/k has the trivial lower bound 100 x (1 - 2/k) (60 % at k = 5, 66.7 % at k = 6)
SERIES_MIN_ID = 75.0                   # PROPOSAL (FE4, not approved): floor of the identity of a class consensus to a sister class of its array run (the R1_FLOOR value)
ORIENT_STRICT_MARGIN = 10.0; ORIENT_STRICT_ID = 80.0      # FE6: the alternative named in the decision (margin >= 10 and identity >= 80 %), computed beside margin >= 3
STEP03_ORIENT_MARGIN = 3.0; STEP03_PALIN_ID = 80.0        # the values of 03_monomer_copies.py (ORIENT_MARGIN, PALIN_ID), used only by the copy-strand CONTROLS below
NEG_REGEX_BEFORE_FE3 = r'Sat(Micro|LowC)_'               # FE3: the default NEG- family-name rule before 2026-11-29 (every Micro AND LowC name); reproducible with --neg-family-regex, no longer a default
CURATED_MIN_INSIDE = 0.9                                  # --neg-classes by coordinates: share of the class span that must lie inside the curated interval
MM ={r: sizerule.RULES[r]['micro_motif_max'] for r in sizerule.RULES}                   # {'legacy_v49': 6, 'design': 9}
MMS = tuple(sorted(set(MM.values())))
RULE_OF = {mm: [r for r in MM if MM[r] == mm][0] for mm in MMS}
ENC = np.zeros(256, dtype=np.uint8); ENC[ord('A')] = 1; ENC[ord('C')] = 2; ENC[ord('G')] = 3; ENC[ord('T')] = 4
COMP = str.maketrans('ACGTNacgtn', 'TGCANtgcan')
LABELS = ('motif_tract', 'compound_module', 'monomer_satellite', 'unresolved')
VERS = (2, 1); VNAME = {1: 'fixedlag', 2: 'adjacent_copy', 3: 'strand_aware'}
THR = {1: {}, 2: {}, 3: {}}     # {version: {micro motif max: (delta, floor)}}; set by run_controls in the parent process (3 = strand-aware reading of v2)


def rc(s): return s.translate(COMP)[::-1]
def enc(s): return ENC[np.frombuffer(s.encode('ascii', 'replace'), dtype=np.uint8)]
def rgen(*parts): return np.random.default_rng([SEED, zlib.crc32('|'.join(map(str, parts)).encode())])
def f4(x): return '' if x is None or x == '' else f'{x:.4f}'


# ---------------------------------------------------------------------------------------------------- lag identity (gr2)
def lag(a, p):
    if p >= len(a) or p < 1: return 0.0
    x, y = a[:-p], a[p:]; m = (x > 0) & (y > 0)
    return float((x[m] == y[m]).mean()) if m.any() else 0.0


def lag_unit(a, L): return max(lag(a, p) for p in (L - 1, L, L + 1) if p >= 1)
def lag_micro(a, L, mm=6): return max(lag(a, p) for p in range(1, min(mm, L - 1) + 1)) if L > 2 else 0.0


def lag_rows(M, p, hasN=True):
    """lag(a, p) for every row of a matrix of stretches (the 50 shuffles) at once"""
    if p >= M.shape[1] or p < 1: return np.zeros(M.shape[0])
    x, y = M[:, :-p], M[:, p:]
    if not hasN: return (x == y).mean(axis=1)
    m = (x > 0) & (y > 0); n = m.sum(axis=1); k = ((x == y) & m).sum(axis=1)
    return np.where(n > 0, k / np.maximum(n, 1), 0.0)


def lag_table(a, maxp):
    """lag identity at every lag 0..maxp in one pass (FFT autocorrelation of the four base indicators); equal to lag(a, p)"""
    n = len(a); maxp = min(maxp, n - 1); m = 1 << int(2 * n - 1).bit_length()
    num = np.zeros(maxp + 1)
    for b in (1, 2, 3, 4):
        f = np.fft.rfft((a == b).astype(np.float64), m); num += np.fft.irfft(f * np.conj(f), m)[:maxp + 1]
    f = np.fft.rfft((a > 0).astype(np.float64), m); den = np.rint(np.fft.irfft(f * np.conj(f), m)[:maxp + 1]); num = np.rint(num)
    out = np.zeros(maxp + 1); ok = den > 0; out[ok] = num[ok] / den[ok]; out[0] = 0.0
    return out


def dinuc_entropy(a):
    x, y = a[:-1], a[1:]; m = (x > 0) & (y > 0)
    if not m.any(): return None
    c = np.bincount((x[m].astype(np.int64) - 1) * 4 + (y[m] - 1), minlength=16).astype(float); p = c[c > 0] / c.sum()
    return float(-(p * np.log2(p)).sum())


# ---------------------------------------------------------------------------------------------------- v2: adjacent-copy identity
def adj_plan(n, P):
    """windows for a period P on a stretch of n bp: (q, w, m, starts). q = window length (m units), w = free start (+-6 % of q, >= 2 bp)"""
    m = 1 if P >= ADJ_MIN_Q else -(-ADJ_MIN_Q // P); q = P * m; w = min(max(2, int(round(DET_TOL * q))), q - 1)
    last = n - (2 * q + w)
    if last < 0: return q, w, m, []
    k = min(ADJ_MAX_WINDOWS, last // q + 1)
    return q, w, m, sorted({int(x) for x in np.linspace(0, last, k)})


def adj_measure(buf, xs, q, w, locate=False):
    """mean identity of each window to the next window (edlib infix alignment, start free within +-w); optional start-to-start spacings"""
    ids = []; sp = []
    for x in xs:
        r = edlib.align(buf[x:x + q], buf[x + q - w:x + 2 * q + w], mode='HW', task='locations' if locate else 'distance')
        ids.append(1.0 - r['editDistance'] / q)
        if locate and r.get('locations'): sp.append(q - w + r['locations'][0][0])
    return float(np.mean(ids)), sp


def excess(v, med): return (v - med) / (1.0 - med) if med < 1.0 else 0.0


# ---------------------------------------------------------------------------------------------------- strand-aware reading (round 3)
RCB = bytes.maketrans(b'\x01\x02\x03\x04', b'\x04\x03\x02\x01')      # reverse complement of an encoded stretch (A 1, C 2, G 3, T 4; N 0 stays)
N_WINDOWS_KEEP = os.environ.get('FORK_EVIDENCE_N_WINDOWS', '') == 'keep'      # way back for inversion_point_estimate (see evaluate)
INV_UNITS = 3                 # the reverse complement of a window is searched in the next 3 window lengths (any phase of an alternating tandem lies there)
ORIENT_BOTH_RATIO = 0.5       # `both` = the weaker of the two excesses is at least half of the stronger one
INV_MIN_WINDOW_SHARE = 0.5    # inverted periodicity = the mean test AND at least half of the windows individually above the window null
STRAND_MIN_COPIES = 4         # strand pattern from at least 4 confident copies (strand_status = resolved) that are at least half of the class copies of the stretch
ALTERNATING_MIN_FLIP_SHARE = 0.8


def rcb(b): return b.translate(RCB)[::-1]


def inv_plan(n, P):
    """windows for the inverted reading: as adj_plan, with room for the next INV_UNITS window lengths"""
    m = 1 if P >= ADJ_MIN_Q else -(-ADJ_MIN_Q // P); q = P * m; w = min(max(2, int(round(DET_TOL * q))), q - 1)
    last = n - ((1 + INV_UNITS) * q + w)
    if last < 0: return q, w, m, []
    k = min(ADJ_MAX_WINDOWS, last // q + 1)
    return q, w, m, sorted({int(x) for x in np.linspace(0, last, k)})


def inv_measure(buf, xs, q, w, locate=False):
    """identity of the REVERSE COMPLEMENT of each window inside the following INV_UNITS window lengths (edlib infix): per-window identities
    and, with locate, the start of the reverse-complement occurrence (offset in buf)"""
    ids = []; loc = []
    for x in xs:
        r = edlib.align(rcb(buf[x:x + q]), buf[x + q - w:x + (1 + INV_UNITS) * q + w], mode='HW', task='locations' if locate else 'distance')
        ids.append(1.0 - r['editDistance'] / q)
        if locate: loc.append(x + q - w + r['locations'][0][0] if r.get('locations') else -1)
    return ids, loc


def self_revcomp(cons):
    """(identity %, yes | no | untestable) of a unit to its own reverse complement at the best rotation; yes = at or above max(75 %, 20 Markov decoys):
    for such a unit a direct and an inverted tandem are the same sequence"""
    s = cons.upper()
    if not s or edlib is None: return None, 'untestable'
    if len(s) < 8: s2 = s * (-(-8 // len(s)))
    else: s2 = s
    v = _hw(rc(s2), s2 + s2); r = rgen('selfrc', s2[:64], len(s2))
    thr = max(R1_FLOOR, max(_hw(rc(d), d + d) for d in (markov(s2, r) for _ in range(R1_DECOYS)))) if len(set(s2)) > 1 else 101.0
    return v, 'yes' if v >= thr else 'no'


def strand_pattern(codes, starts):
    """pattern of the step-03 strands of the class copies of a stretch, in genome order. codes: +1 / -1 (strand_status = resolved) or 0.
    returns (pattern, reverse_copy_share, flip position or '', confident copies, index of the first copy after the flip among the copies
    given or '' (FE8: the copy the step-03 estimate rests on))"""
    conf = [(c, s, i) for i, (c, s) in enumerate(zip(codes, starts)) if c]; n = len(conf)
    if n < STRAND_MIN_COPIES or 2 * n < len(codes): return 'uncertain', '', '', n, ''
    rev = sum(1 for c, _, _ in conf if c < 0) / n; flips = [i for i in range(1, n) if conf[i][0] != conf[i - 1][0]]
    if not flips: return 'single_strand', rev, '', n, ''
    if len(flips) == 1 and min(flips[0], n - flips[0]) >= 2: return 'two_domains', rev, conf[flips[0]][1], n, conf[flips[0]][2]
    if len(flips) >= ALTERNATING_MIN_FLIP_SHARE * (n - 1): return 'alternating', rev, '', n, ''
    return 'scattered_flips', rev, '', n, ''


def step03_strand_call(raw, cons, palindromic=None):
    """the orientation call of 03_monomer_copies.py written again for the copy-strand CONTROLS (step 03 itself is not edited and not imported):
    identity of the copy and of its reverse complement to the class consensus (global alignment, edit distance over the longer length),
    margin = |difference| in percent points. Returns (strand '+' | '-', margin, identity of the better orientation in %, palindromic class)"""
    Lm = max(len(raw), len(cons)); df = edlib.align(raw, cons, mode='NW')['editDistance']; dr = edlib.align(rc(raw), cons, mode='NW')['editDistance']
    if palindromic is None: palindromic = 100 * (1 - edlib.align(cons, rc(cons) + rc(cons), mode='HW')['editDistance'] / len(cons)) >= STEP03_PALIN_ID
    return ('+' if df <= dr else '-'), abs(df - dr) / Lm * 100, 100 * (1 - min(df, dr) / Lm), palindromic


def strand_codes(strand, margin, identity, palindromic):
    """(code under the step-03 rule margin >= 3, code under the strict rule margin >= 10 and identity >= 80 %); 0 = not confident"""
    s = 1 if strand == '+' else -1
    return (0 if palindromic or margin < STEP03_ORIENT_MARGIN else s), (0 if palindromic or margin < ORIENT_STRICT_MARGIN or identity < ORIENT_STRICT_ID else s)


# ---------------------------------------------------------------------------------------------------- consensus: motif tracts and E part
def tracts(cons, mm):
    """primitive-motif tracts (period 1..mm, >= 3 periods and >= 8 bp) of the CIRCULAR consensus; the non-tract intervals >= 4 bp = E parts"""
    s = cons.upper(); L = len(s)
    r = dict(has_tract=False, pure=False, min_period=0, motif='', share=0.0, e_seq='', e_start=-1, n_e_parts=0, deviation_bp=0, candidate=False, probe='', probe_start=-1)
    if L == 0: return r
    if L <= mm:
        u = sizerule.primitive(s); r.update(has_tract=True, pure=True, min_period=len(u), motif=sizerule.canonical(u), share=1.0); return r
    cov = [False] * L; best = (0, 0, 0)
    for p in range(1, min(mm, L // 2) + 1):
        match = [s[i] in 'ACGT' and s[i] == s[(i + p) % L] for i in range(L)]
        if all(match):
            cov = [True] * L; best = max(best, (L, -p, 0)); continue
        j0 = match.index(False); i = 1
        while i <= L:
            if match[(j0 + i) % L]:
                i0 = i
                while i <= L and match[(j0 + i) % L]: i += 1
                tl = min(i - i0 + p, L)
                if tl >= max(MIN_TRACT_BP, MIN_TRACT_PERIODS * p):
                    st = (j0 + i0) % L
                    for j in range(tl): cov[(st + j) % L] = True
                    best = max(best, (tl, -p, st))
            else: i += 1
    if not any(cov): return r
    tl, mp, st = best; u = sizerule.primitive((s + s)[st:st + (-mp)])
    r.update(has_tract=True, min_period=len(u), motif=sizerule.canonical(u), share=round(sum(cov) / L, 4))
    if all(cov): r['pure'] = True; return r
    j0 = cov.index(True); gaps = []; i = 1
    while i <= L:
        if not cov[(j0 + i) % L]:
            i0 = i
            while i <= L and not cov[(j0 + i) % L]: i += 1
            gaps.append((i - i0, (j0 + i0) % L))
        else: i += 1
    eparts = [g for g in gaps if g[0] >= E_MIN_BP]; r['deviation_bp'] = sum(g[0] for g in gaps if g[0] < E_MIN_BP); r['n_e_parts'] = len(eparts)
    if not eparts: r['pure'] = True; return r
    gl, gs = max(eparts, key=lambda g: (g[0], -g[1])); s2 = s + s + s
    r['e_seq'] = s2[gs:gs + gl]; r['e_start'] = gs
    if gl >= PROBE_MIN_BP: r['probe'] = r['e_seq'][:PROBE_MAX_BP]; r['probe_start'] = gs
    else:
        ps = (gs - (PROBE_MIN_BP - gl) // 2) % L; r['probe'] = s2[ps:ps + PROBE_MIN_BP] if L >= PROBE_MIN_BP else s2[gs:gs + gl]; r['probe_start'] = ps
    r['candidate'] = r['share'] >= COMPOUND_MIN_TRACT_SHARE
    return r


def screen_of(tr):
    """FE2: where the consensus of a class stands in the compound screen (tr = tracts() of the consensus). The screen is not a label."""
    if not tr['has_tract']: return 'no_motif_tract'
    if tr['pure'] or not tr['e_seq']: return 'motif_only_no_E_part'
    return 'candidate_share_ge_0p50' if tr['share'] >= COMPOUND_MIN_TRACT_SHARE else 'rescue_lane_share_lt_0p50'


def find_hits(a, probe):
    """non-overlapping matches of the probe in the encoded stretch, either strand, <= 15 % mismatches (N = mismatch); (starts, strand)"""
    best = ([], '+')
    for strand, q in (('+', probe), ('-', rc(probe))):
        pe = enc(q); m = len(pe); n = len(a)
        if m == 0 or n < m: continue
        mis = np.zeros(n - m + 1, dtype=np.int16)
        for j in range(m): mis += (a[j:n - m + 1 + j] != pe[j])
        k = int(PROBE_MISMATCH * m); pos = np.flatnonzero(mis <= k)
        if not len(pos): continue
        order = pos[np.lexsort((pos, mis[pos]))]; blocked = np.zeros(n + m, dtype=bool); keep = []
        for x in order:
            if not blocked[x]: keep.append(int(x)); blocked[max(0, x - m + 1):x + m] = True
        keep.sort()
        if len(keep) > len(best[0]): best = (keep, strand)
    return best


def module_eval(a, coord0, tr, seedkey):
    """the module test for one tract analysis: dict(state = tested | untestable, ...)"""
    if not (tr['has_tract'] and tr['e_seq']): return None
    hits, strand = find_hits(a, tr['probe'])
    if len(hits) < module_test.MIN_OCCURRENCES:
        return dict(state='untestable', why=f'{len(hits)} E occurrences in the stretch (< {module_test.MIN_OCCURRENCES})', n=len(hits))
    x = np.asarray(hits, dtype=np.int64) + coord0; M0 = float(np.median(np.diff(x)))
    lo = max(coord0, int(x[0] - max(M0, 1))); hi = min(coord0 + len(a) - len(tr['probe']), int(x[-1] + max(M0, 1))) + 1
    # 2026-11-29 (author follow-up, check FE1): the min-gap null beside the test of record. Two E copies cannot start closer than one E part + the shortest tract
    # (MIN_TRACT_BP, MIN_TRACT_PERIODS): the third null keeps that distance. Drawn after the draws of record, so P, rob and every earlier column are unchanged.
    t = module_test.test_unit(x, lo, hi, tr['min_period'], rgen('module', *seedkey), min_gap=len(tr['e_seq']) + max(MIN_TRACT_BP, MIN_TRACT_PERIODS * tr['min_period']))
    return dict(state='tested', n=len(hits), strand=strand, M=t['M'], S=t['S'], Pu=t['P_uniform'], Pp=t['P_phase'], P=t['P_module'], rob=t['robust_share'],
                Pm=t.get('P_mingap'), Pg=t.get('P_module_mingap'), robg=t.get('robust_share_mingap'), gmin=t.get('min_gap_used'))


# ---------------------------------------------------------------------------------------------------- R1 helpers (gr_common)
def markov(s, rng):
    """order-1 Markov decoy of a sequence (denovo_graph.markov)"""
    t = s + s[0]; nx = collections.defaultdict(list)
    for a, b in zip(t, t[1:]): nx[a].append(b)
    u = rng.random(len(s)).tolist(); out = [s[int(u[0] * len(s))]]
    for x in u[1:]: v = nx[out[-1]]; out.append(v[int(x * len(v))])
    return ''.join(out)


def _hw(q, t):
    r = edlib.align(q, t, mode='HW', task='distance')['editDistance']
    return 100.0 * (1 - r / len(q)) if r >= 0 else 0.0


def circ_short(a, b):
    """identity of the shorter unit inside the doubled longer one, both strands, % of the shorter (gr_common.circ_short)"""
    if not a or not b: return 0.0
    q, t = (a, b) if len(a) <= len(b) else (b, a)
    return max(_hw(q, t + t), _hw(rc(q), t + t))


def self_shift_identity(s, p):
    """identity (%) of a unit to itself rotated by p bp, global alignment"""
    return 100.0 * (1 - edlib.align(s, s[p:] + s[:p], mode='NW', task='distance')['editDistance'] / len(s))


def series_identity(cons, sisters, seedkey):
    """FE4, evidence level (c): does a class tested on its array run belong to the monomer series of its sister classes?
    sisters = [(class name, consensus)] of the OTHER classes of the run. Identity = the shorter consensus inside the doubled longer one,
    either strand (circ_short, % of the shorter); best sister; threshold = max(SERIES_MIN_ID, the same measure for 20 order-1 Markov
    decoys of the class consensus against every sister). Returns dict(n, best, identity, threshold, support = yes | no | untestable)."""
    sis = [(k, s) for k, s in sisters if s]
    if not cons or not sis or edlib is None: return dict(n=len(sis), best='', identity=None, threshold=None, support='untestable')
    s = cons.upper(); v, k = max((circ_short(s, x), k) for k, x in sis); r = rgen('series', *seedkey)
    thr = max(SERIES_MIN_ID, max(circ_short(d, x) for d in (markov(s, r) for _ in range(R1_DECOYS)) for _, x in sis)) if len(set(s)) > 1 else 101.0
    return dict(n=len(sis), best=k, identity=round(v, 2), threshold=round(thr, 2), support='yes' if v >= thr else 'no')


# ---------------------------------------------------------------------------------------------------- one stretch
def evaluate(a, cons, L, seedkey, coord0=0, want_r1=True, want_module=True, want_spectrum=True, want_inv=True):
    """all measurements (v1 fixed lag and v2 adjacent copy) on one encoded stretch for a unit of length L with consensus cons (may be '').
    Deterministic for a seedkey."""
    n = len(a); ev = dict(n=n, L=L, lag_ok=bool(L >= 1 and n >= 2 * L + 2), adj_ok=False)
    ev['tr'] = {mm: tracts(cons, mm) for mm in MMS}
    if want_inv: ev['self_rc'] = self_revcomp(cons)
    if ev['lag_ok']:
        maxp = min(n - 1, max(2 * L + 1, min(n // 3, 2000), 9)); T = lag_table(a, maxp)
        g = lambda p: float(T[p]) if 1 <= p <= maxp else 0.0
        ev['lag_unit'] = max(g(p) for p in (L - 1, L, L + 1) if p >= 1)
        for mm in MMS: ev[f'lag_micro{mm}'] = max(g(p) for p in range(1, min(mm, L - 1) + 1)) if L > 2 else 0.0
        rng = rgen('shuffle', *seedkey); sh = np.stack([rng.permutation(a) for _ in range(NSHUF)]); hasN = bool((a == 0).any())
        v = np.max([lag_rows(sh, p, hasN) for p in (L - 1, L, L + 1) if p >= 1], axis=0)                       # lag_unit of each of the 50 shuffles
        ev['shuf_max'] = float(v.max()); ev['shuf_median'] = float(np.median(v))
        neg = rng.permutation(a); ev['neg_lag_unit'] = lag_unit(neg, L)
        for mm in MMS: ev[f'neg_lag_micro{mm}'] = lag_micro(neg, L, mm)
        div = {}
        for k in R1_K:
            p = int(round(L / k))
            if p < 1: continue
            w = max(1, int(round(DET_TOL * p))); qs = [q for q in range(max(1, p - w), p + w + 1) if q <= maxp]
            if qs: div[k] = (p, max(g(q) for q in qs), qs)
        ev['lag_div'] = {k: (p, v) for k, (p, v, _) in div.items()}
        if want_spectrum or True:
            top = min(maxp, max(1, min(n // 3, 2000))); seg = T[1:top + 1]; bi = int(np.flatnonzero(seg >= seg.max() - 0.05)[0]) + 1   # epm_common: smallest lag within 0.05 of the best
            ev['best_period'] = bi; ev['best_period_lag'] = float(T[bi]); ev['spectrum_top'] = top
        if want_spectrum:
            ev['lag_1to9'] = [g(p) for p in range(1, 10)]; ev['lag_2x'] = max(g(p) for p in (2 * L - 1, 2 * L, 2 * L + 1)) if 2 * L + 1 <= maxp else None
            ev['entropy'] = dinuc_entropy(a)
        # ---- v2: adjacent-copy identity, the same windows on the 50 shuffles; motif lag excess over the shuffles
        if edlib is None: ev['adj_why'] = 'edlib not installed'
        else:
            q, w, m, xs = adj_plan(n, L)
            if len(xs) < 2: ev['adj_why'] = f'stretch of {n} bp holds fewer than 2 windows of {q} bp with their next window (unit {L} bp)'
            else:
                buf = a.tobytes(); shb = [r.tobytes() for r in sh]
                ev['adj'], sp = adj_measure(buf, xs, q, w, locate=True); sv = [adj_measure(b, xs, q, w)[0] for b in shb]
                ev['adj_shuf_max'] = max(sv); ev['adj_shuf_med'] = float(np.median(sv)); ev['adj_windows'] = len(xs); ev['adj_q'] = q; ev['adj_m'] = m
                ev['period'] = float(np.median(sp)) / m if sp else None; ev['exc_unit'] = excess(ev['adj'], ev['adj_shuf_med'])
                ev['neg_adj'] = adj_measure(neg.tobytes(), xs, q, w)[0]; ev['neg_exc_unit'] = excess(ev['neg_adj'], ev['adj_shuf_med'])
                mic = np.stack([lag_rows(sh, p, hasN) for p in range(1, min(MMS[-1], L - 1) + 1)]) if L > 2 else None
                for mm in MMS:
                    med = float(np.median(mic[:mm].max(axis=0))) if mic is not None else 0.0
                    ev[f'micro_shuf_med{mm}'] = med; ev[f'exc_micro{mm}'] = excess(ev[f'lag_micro{mm}'], med); ev[f'neg_exc_micro{mm}'] = excess(ev[f'neg_lag_micro{mm}'], med)
                ev['adj_ok'] = True
                # ---- round 3: the same reading against the reverse complement (no new random draw: the 50 shuffles and the extra one are reused)
                if want_inv:
                    qi, wi, mi_, xi = inv_plan(n, L)
                    if len(xi) < 2: ev['inv_why'] = f'stretch of {n} bp holds fewer than 2 windows of {qi} bp with the next {INV_UNITS} window lengths (unit {L} bp)'
                    else:
                        ids, loc = inv_measure(buf, xi, qi, wi, locate=True); sm = [inv_measure(b, xi, qi, wi)[0] for b in shb]
                        means = [float(np.mean(x)) for x in sm]; wnull = max(max(x) for x in sm)
                        ev['inv'] = float(np.mean(ids)); ev['inv_shuf_max'] = max(means); ev['inv_shuf_med'] = float(np.median(means)); ev['inv_windows'] = len(xi)
                        sup = [i for i, v_ in enumerate(ids) if v_ > wnull]; ev['inv_share'] = len(sup) / len(ids)
                        # FE8 (2026-11-29, found by the control NEG-gap-direct): a window that holds N (an assembly gap) equals its own reverse complement, so it
                        # 'found' a transition at every gap of a direct tandem (48 of 48 planted gaps). The ESTIMATE now rests on windows without N only; the
                        # identities, shares and labels above are as before. FORK_EVIDENCE_N_WINDOWS=keep gives the estimate of the code before.
                        # Not only the windows on the gap: the 50 shuffles spread the N over the whole stretch, which lowers the window null, so ordinary windows far
                        # from the gap passed it at chance identity (0.53-0.59; 37 of 48 planted gaps still reported after leaving out the N windows alone). A stretch
                        # that holds N therefore gives NO estimate (status NOT_TESTED with this reason). The same weakness touches inverted_window_share of such a
                        # stretch (a column of round 3, left as it was: see the receipt of 2026-11-29).
                        ev['inv_has_N'] = bool(hasN); supe = sup if N_WINDOWS_KEEP else [] if hasN else sup
                        ev['inv_first'] = coord0 + min(loc[i] for i in supe) if supe and min(loc[i] for i in supe) >= 0 else None
                        if ev['inv_first'] is not None:      # FE8: what the estimate rests on (window length, its start, its reverse-complement identity)
                            jb = min(supe, key=lambda i: (loc[i], i)); ev['inv_first_id'] = float(ids[jb]); ev['inv_q'] = qi; ev['inv_first_window'] = coord0 + xi[jb]
                        ev['exc_inv'] = excess(ev['inv'], ev['inv_shuf_med']); ev['T'] = max(ev['exc_unit'], ev['exc_inv'])
                        ev['T_null_max'] = max(max(excess(d_, ev['adj_shuf_med']), excess(i_, ev['inv_shuf_med'])) for d_, i_ in zip(sv, means))      # the null takes the max too
                        ev['neg_inv'] = float(np.mean(inv_measure(neg.tobytes(), xi, qi, wi)[0])); ev['neg_T'] = max(ev['neg_exc_unit'], excess(ev['neg_inv'], ev['inv_shuf_med']))
                        ev['inv_ok'] = True
        ev['r1'] = []
        if ev['tr'][MMS[0]]['pure']: ev['r1_not_applicable'] = True       # a primitive-motif consensus is motif_tract under every rule set; a multiple of a motif is not a monomer question
        elif want_r1 and cons and L >= 2 * (MMS[0] + 1):
            if edlib is None: ev['r1_untestable'] = 'edlib not installed'
            else:
                s = cons.upper(); dec = None; low = []
                for k in R1_K:
                    if k not in div: continue
                    p, lv, qs = div[k]
                    if p <= MMS[0]: continue
                    cid = self_shift_identity(s, p)
                    if cid < R1_FLOOR:
                        low.append((cid, p, k))      # FE5: below the 75 % floor, kept for the rescue reading
                        continue
                    if dec is None:
                        r2 = rgen('decoy', *seedkey); dec = [markov(s, r2) for _ in range(R1_DECOYS)]
                    thr = max(R1_FLOOR, max(self_shift_identity(d, p) for d in dec))
                    if cid < thr: continue
                    smax = max(float(lag_rows(sh, q_, hasN).max()) for q_ in qs)
                    c = dict(k=k, p=p, cid=round(cid, 2), thr=round(thr, 2), lag=lv, lag_shuf_max=smax, adj=None)
                    q2, w2, m2, xs2 = adj_plan(n, p)
                    if ev['adj_ok'] and len(xs2) >= 2:
                        sv2 = [adj_measure(b, xs2, q2, w2)[0] for b in shb]; c['adj'] = adj_measure(buf, xs2, q2, w2)[0]; c['adj_shuf_max'] = max(sv2); c['exc'] = excess(c['adj'], float(np.median(sv2)))
                    ev['r1'].append(c)
                # ---- FE5 (2026-11-29): the SENSITIVE RESCUE reading, kept apart from R1. The best submultiple whose consensus self identity lies in
                # below R1_FLOOR and R1_RESCUE_MARGIN points above the max of its Markov decoys (the same 20 decoys as R1), and the stretch test at that period (adjacent
                # identity above the 50 shuffles). Recorded only; decide() never reads it. No new random draw (the decoy generator is the one of R1).
                ev['r1_rescue'] = None
                if low:
                    if dec is None:
                        r2 = rgen('decoy', *seedkey); dec = [markov(s, r2) for _ in range(R1_DECOYS)]
                    cand = []
                    for cid, p, k in low:
                        dm = max(self_shift_identity(d, p) for d in dec)
                        if cid - dm >= R1_RESCUE_MARGIN: cand.append((cid - dm, cid, -p, k, dm))
                    if cand:
                        exc_, cid, mp, k, dm = max(cand); p = -mp; c = dict(k=k, p=p, cid=round(cid, 2), thr=round(dm + R1_RESCUE_MARGIN, 2), above_decoys=True, adj=None, adj_shuf_max=None, carried=None)
                        q2, w2, m2, xs2 = adj_plan(n, p)
                        if ev['adj_ok'] and len(xs2) >= 2:
                            sv2 = [adj_measure(b, xs2, q2, w2)[0] for b in shb]; c['adj'] = adj_measure(buf, xs2, q2, w2)[0]; c['adj_shuf_max'] = max(sv2); c['carried'] = bool(c['adj'] > c['adj_shuf_max'])
                        ev['r1_rescue'] = c
    else:
        ev['lag_why'] = f'stretch of {n} bp is shorter than 2 units + 2 bp (unit {L} bp)'; ev['adj_why'] = ev['lag_why']
    ev['mod'] = {}
    if want_module:
        done = {}
        for mm in MMS:
            tr = ev['tr'][mm]; key = (tr['probe'], tr['min_period'])
            if key not in done: done[key] = module_eval(a, coord0, tr, seedkey)
            ev['mod'][mm] = done[key]
    return ev


def view(ev, mm, v):
    """the periodicity reading of a stretch for one version: ok, why, U (unit value), N (null max), d (unit - motif), fl (motif value), names"""
    if v == 1:
        if not ev['lag_ok']: return dict(ok=False, why=ev.get('lag_why', ''))
        return dict(ok=True, U=ev['lag_unit'], N=ev['shuf_max'], d=ev['lag_unit'] - ev[f'lag_micro{mm}'], fl=ev[f'lag_micro{mm}'], un='lag_unit', dn=f'lag_unit - lag_micro_1to{mm}', fn='motif lag')
    if not ev.get('adj_ok'): return dict(ok=False, why=ev.get('adj_why', ''))
    if v == 3 and ev.get('inv_ok'):      # strand-aware: the larger of the direct and the inverted excess, against a null that takes the larger too
        return dict(ok=True, U=ev['T'], N=ev['T_null_max'], d=ev['T'] - ev[f'exc_micro{mm}'], fl=ev[f'lag_micro{mm}'], un='strand-aware excess (direct or inverted)', dn=f'strand-aware excess - excess_motif_1to{mm}', fn='motif lag')
    return dict(ok=True, U=ev['adj'], N=ev['adj_shuf_max'], d=ev['exc_unit'] - ev[f'exc_micro{mm}'], fl=ev[f'lag_micro{mm}'], un='adjacent-copy identity', dn=f'excess_unit - excess_motif_1to{mm}', fn='motif lag')


def r1_self(ev, mm, v):
    """R1 part (a): None (no submultiple), or dict(k, p, cid, thr, val, status); status candidate_only = consensus only, the stretch does not carry the period"""
    ok = [c for c in ev.get('r1', []) if c['p'] > mm]
    if not ok: return None
    delta = THR[v][mm][0]
    if v == 1: sup = [dict(c, val=c['lag']) for c in ok if c['lag'] > c['lag_shuf_max']]
    else: sup = [dict(c, val=c['adj']) for c in ok if c['adj'] is not None and c['adj'] > c['adj_shuf_max']]
    if not sup:
        c = max(ok, key=lambda c: (c['cid'], -c['p'])); return dict(c, val=c['lag'] if v == 1 else c['adj'], status='candidate_only')
    c = max(sup, key=lambda c: (c['cid'], -c['p']))
    eq = c['lag'] >= ev['lag_unit'] - delta if v == 1 else c['exc'] >= ev['exc_unit'] - delta
    return dict(c, status='supported_monomer_reduction' if eq else 'ambiguous_keep_parent')


def decide(L, ev, rule, v, r4, r1b=None, mod_state=None, compound_first=False):
    """the label rule of spec section 3 for one rule set and one version of the periodicity tests (v = 1 fixed lag, 2 adjacent copy).
    r4 = (ok, why); r1b = None or (text, status, ...) from the same-array shorter class; mod_state = None | ('pass' | 'fail' | 'untestable', text).
    returns dict(label, reason, R1, R2, R3, R4, module, hier, status, status_source, sub)"""
    if v == 3 and not ev.get('inv_ok'): v = 2      # strand-aware reading without a testable inverted identity = the v2 reading, unchanged
    mm = MM[rule]; tr = ev['tr'][mm]; o = dict(sub=None); delta, floor = THR[v][mm]; V = view(ev, mm, v)
    if V['ok']:
        d = V['d']; o['R2'] = 'pass' if V['U'] > V['N'] else 'fail'
        o['R3'] = 'not_explained' if d > delta else 'explained' if V['fl'] >= floor else 'no_motif_periodicity'      # 'explained' needs a motif periodicity to explain
    else: d = None; o['R3'] = o['R2'] = 'untestable'
    o['R4'] = 'pass' if r4[0] else 'fail'
    a = r1_self(ev, mm, v) if V['ok'] else None
    if ev.get('r1_not_applicable'): o['R1'] = 'not_applicable'
    elif not V['ok'] or 'r1_untestable' in ev: o['R1'] = 'untestable'
    elif a and a['status'] != 'candidate_only': o['R1'] = 'fail'; o['sub'] = a
    elif r1b: o['R1'] = 'fail'
    else: o['R1'] = 'pass'; o['sub'] = a
    o['module'] = mod_state[0] if mod_state else 'not_applicable'
    o['status'] = 'none'; o['status_source'] = ''
    if L <= mm: lab, why, hier = 'motif_tract', f'unit of {L} bp <= micro motif max {mm}', 'simple_LowC'
    elif tr['pure']:
        lab, why = 'motif_tract', f'consensus minimal period {tr["min_period"]} bp ({tr["motif"]}) <= micro motif max {mm}'
        hier = 'simple_LowC' if tr['share'] >= 1.0 else 'interrupted_LowC'
    elif o['R3'] == 'explained' and not (compound_first and tr['candidate']):
        lab, why, hier = 'motif_tract', f'R3: {V["dn"]} = {d:.4f} <= delta {delta:.4f} ({V["fn"]} {V["fl"]:.4f} >= {floor:.4f})', 'simple_LowC' if not tr['has_tract'] or not tr['e_seq'] else 'interrupted_LowC'
    elif tr['candidate']:
        base = f'consensus = {tr["motif"]} tracts ({tr["share"]:.2f} of the unit) + E part {tr["e_seq"][:30]}'
        if mod_state and mod_state[0] == 'pass': lab, why, hier = 'compound_module', f'{base}; module test: {mod_state[1]}', 'compound_LowC'; o['status'] = 'supported_compound_model'
        else: lab, why, hier = 'unresolved', f'{base}; module test {mod_state[0] if mod_state else "untestable"}: {mod_state[1] if mod_state else "not run"}', 'interrupted_LowC'; o['status'] = 'candidate_only'
        o['status_source'] = 'module_test'
    elif L < MONOMER_MIN_BP: lab, why, hier = 'unresolved', f'unit of {L} bp: above the micro motif max {mm}, below the monomer minimum {MONOMER_MIN_BP} bp, not motif-explained', 'unresolved'
    else:
        bad = []
        if o['R3'] == 'untestable': bad.append('R2 and R3 untestable: ' + V.get('why', ''))
        elif o['R3'] == 'no_motif_periodicity': bad.append(f'R3: {V["dn"]} = {d:.4f} <= delta {delta:.4f}, but the {V["fn"]} {V["fl"]:.4f} is below the NEG-microsat floor {floor:.4f} (no motif periodicity to explain)')
        if o['R3'] != 'untestable' and o['R2'] == 'fail': bad.append(f'R2 fail: {V["un"]} {V["U"]:.4f} <= NEG-shuffled max {V["N"]:.4f}')
        if not r4[0]: bad.append('R4 fail: ' + r4[1])
        if o['R1'] == 'fail':
            if o['sub']:
                s = o['sub']; bad.append(f'R1 fail: unit = {s["k"]} x {s["p"]} bp (consensus self identity {s["cid"]:.1f} >= {s["thr"]:.1f}; {V["un"]} at L/{s["k"]} {s["val"]:.4f})'); o['status'] = s['status']
            else: bad.append('R1 fail: ' + r1b[0]); o['status'] = r1b[1]
            o['status_source'] = 'fork_R1'
        elif o['R1'] == 'untestable' and 'r1_untestable' in ev: bad.append('R1 untestable: ' + ev['r1_untestable'])
        if bad: lab, why, hier = 'unresolved', '; '.join(bad), 'unresolved'
        else: lab, why, hier = 'monomer_satellite', f'R3 not explained ({V["dn"]} = {d:.4f} > {delta:.4f}), R2 ({V["un"]} {V["U"]:.4f} > {V["N"]:.4f}), R4, R1 pass', 'complex_monomer'
    o.update(label=lab, reason=why, hier=hier)
    return o


def mod_call(m, q):
    """module state for decide(): ('pass' | 'fail' | 'untestable', text)"""
    if m is None: return None
    if m['state'] != 'tested': return ('untestable', m['why'])
    ok = q is not None and q <= module_test.ALPHA and m['rob'] >= module_test.ROB_MIN
    return ('pass' if ok else 'fail', f'{m["n"]} E occurrences, module period {m["M"]:.0f} bp, S {m["S"]:.2f}, q {"not computed" if q is None else format(q, ".4f")}, shift-robust share {m["rob"]:.2f}')


def mod_result(m, q):
    """the independent field module_test_result (names of epm_modules.py)"""
    if m is None: return 'not_applicable'
    if m['state'] != 'tested': return 'untestable: ' + m['why']
    if q is None or q > module_test.ALPHA: return 'no_module_support'
    return 'module_support' if m['rob'] >= module_test.ROB_MIN else 'module_call_not_shift_stable'


def mod_result_mingap(m, q):
    """module_test_result under the three nulls (uniform, phase, min-gap): the reading the FE1 status column uses since 2026-11-29"""
    if m is None: return 'not_applicable'
    if m['state'] != 'tested': return 'untestable: ' + m['why']
    if m.get('Pg') is None: return 'untestable: min-gap null not drawn'
    if q is None or q > module_test.ALPHA: return 'no_module_support'
    return 'module_support' if m['robg'] >= module_test.ROB_MIN else 'module_call_not_shift_stable'


def monomer_reading(o):
    """FE2 (author follow-up 2026-11-29): does the MONOMER reading of the same stretch hold? holds = the unit is periodic as a whole (R2 pass) and no motif explains it
    (R3 not explained): then a module call in the rescue lane (tract share < 0.5) rests on the monomer period itself: a satellite whose every copy holds one tract."""
    return 'holds' if o['R2'] == 'pass' and o['R3'] == 'not_explained' else 'untestable' if o['R2'] == 'untestable' else 'does_not_hold'


def neg_pass(ev, mm, v):
    """does the one further shuffle of the stretch pass R2 and R3 (not explained)?"""
    delta = THR[v][mm][0]
    if v == 1: return bool(ev['lag_ok'] and ev['neg_lag_unit'] > ev['shuf_max'] and ev['neg_lag_unit'] - ev[f'neg_lag_micro{mm}'] > delta)
    if v == 3 and ev.get('inv_ok'): return bool(ev['neg_T'] > ev['T_null_max'] and ev['neg_T'] - ev[f'neg_exc_micro{mm}'] > delta)
    return bool(ev.get('adj_ok') and ev['neg_adj'] > ev['adj_shuf_max'] and ev['neg_exc_unit'] - ev[f'neg_exc_micro{mm}'] > delta)


def orientation(ev):
    """periodicity_orientation of a stretch: direct | inverted | both | none, and whether the inverted reading was testable.
    direct = adjacent identity above its null (test R2 of v2); inverted = inverted identity above its null AND >= half of the windows above the window null"""
    if not ev.get('adj_ok'): return 'untestable', False
    d = ev['adj'] > ev['adj_shuf_max']; i = bool(ev.get('inv_ok') and ev['inv'] > ev['inv_shuf_max'] and ev['inv_share'] >= INV_MIN_WINDOW_SHARE)
    # units below 24 bp are read in windows of several units; when that number is even, an alternating tandem is also periodic window to window (its
    # same-strand period is two units). Direct support is then asked at ONE unit: the fixed lag at L-1..L+1 above its 50 shuffles (an alternating
    # tandem compares U with its reverse complement there and stays at the null; a direct tandem of a short unit does not lose the fixed lag)
    if d and i and ev.get('adj_m', 1) % 2 == 0 and ev.get('self_rc', (None, 'no'))[1] != 'yes': d = bool(ev.get('lag_ok') and ev['lag_unit'] > ev['shuf_max'])
    # both above their null: `both` only when the weaker excess is at least ORIENT_BOTH_RATIO of the stronger one. An inverted tandem is weakly above the
    # direct null more often than chance (its junctions are palindromes), and a stretch with one inversion is weakly above the inverted null
    if d and i:
        lo_, hi_ = sorted((ev['exc_unit'], ev['exc_inv']))
        if lo_ < ORIENT_BOTH_RATIO * hi_: d, i = ev['exc_unit'] >= ev['exc_inv'], ev['exc_inv'] > ev['exc_unit']
    return ('both' if d and i else 'direct' if d else 'inverted' if i else 'none'), bool(ev.get('inv_ok'))


def inversion_point(ev):
    """first reverse-complement occurrence (genome coordinate) of a stretch that is periodic on the direct strand and has inverted windows: the
    estimate of ONE inversion point. '' for an inverted tandem, a self-reverse-complementary unit, or no inverted window"""
    ori, itest = orientation(ev)
    if not itest or ori not in ('direct', 'both') or ev.get('self_rc', (None, 'no'))[1] == 'yes' or ev.get('inv_first') is None: return ''
    return ev['inv_first']


# ---------------------------------------------------------------------------------------------------- synthetic controls
def mutate(s, sub, ind, rng):
    o = []
    for ch in s:
        x = rng.random()
        if x < ind / 2: continue
        if x < ind: o.append(rng.choice('ACGT'))
        o.append(rng.choice('ACGT'.replace(ch, '')) if rng.random() < sub else ch)
    return ''.join(o)


def rng_perm(a, rng):
    b = a.copy(); np.random.default_rng(rng.randint(0, 2 ** 31)).shuffle(b); return b


def controls(mm, seed=SEED):
    """gr2_seed_evidence.controls with the micro motif range 1..mm (mm = 6 reproduces the v4.9 lane draw for draw): (delta, floor), rows, kept stretches"""
    rng = random.Random(seed); rows = []; D = []; keep = []
    for sub in (0.05, 0.10, 0.15):
        for _ in range(200):
            p = rng.randint(1, mm); m = ''.join(rng.choice('ACGT') for _ in range(p))
            if len(set(m)) == 1 and p > 1: m = m[0]; p = 1
            s = mutate(m * (2000 // p), sub, 0.01, rng); a = enc(s)
            ks = [k for k in range(2, 100) if 10 <= k * p <= 99]; L = k = rng.choice(ks) * p
            lu, lm = lag_unit(a, L), lag_micro(a, L, mm); d = lu - lm; D.append(d)
            rows.append(dict(control='NEG-microsat', substitution_rate=sub, indel_rate=0.01, motif_bp=p, unit_bp=L, lag_identity_unit=round(lu, 4), lag_identity_micro=round(lm, 4), lag_unit_minus_micro=round(d, 4)))
            keep.append(('NEG-microsat', len(rows) - 1, a, m * (L // p), L))
    delta = float(np.percentile(D, 99)); floor = float(np.percentile([r['lag_identity_micro'] for r in rows], 1))
    for sub in (0.05, 0.10, 0.15):
        for L in (10, 15, 20, 30, 45, 60, 80, 99):
            for _ in range(25):
                u = ''.join(rng.choice('ACGT') for _ in range(L)); n = max(30, -(-600 // L))
                s = ''.join(mutate(u, sub, 0.01, rng) for _ in range(n)); a = enc(s)
                lu, lm = lag_unit(a, L), lag_micro(a, L, mm)
                sh = max(lag_unit(rng_perm(a, rng), L) for _ in range(NSHUF))
                rows.append(dict(control='POS-synthetic', substitution_rate=sub, indel_rate=0.01, motif_bp='', unit_bp=L, lag_identity_unit=round(lu, 4), lag_identity_micro=round(lm, 4), lag_unit_minus_micro=round(lu - lm, 4),
                                 **{'NEG-shuffled_max_lag_unit': round(sh, 4)}, gr2_lag_rule_pass=int(lu > sh and lu - lm > delta)))
                keep.append(('POS-synthetic', len(rows) - 1, a, u, L))
    return (delta, floor), rows, keep


def rseq(rng, n): return ''.join(rng.choice('ACGT') for _ in range(n))


def synth_microsat_v2(rng, mm, sub, ind, long_):
    """a microsatellite stretch (motif 1..mm bp) read at a unit L = k x motif: 10-99 bp, or 100-400 bp when long_"""
    p = rng.randint(1, mm); m = rseq(rng, p)
    if len(set(m)) == 1 and p > 1: m = m[0]; p = 1
    ks = [k for k in range(2, 401) if (100 <= k * p <= 400 if long_ else 10 <= k * p <= 99)]; L = rng.choice(ks) * p
    return m * (L // p), mutate(m * (max(2000, 12 * L) // p), sub, ind, rng), L, p


def synth_tandem(rng, L, sub, ind):
    """a tandem of a random unit of L bp: >= 30 copies and >= 600 bp below 100 bp, 8-30 copies (about 6 kb) from 100 bp"""
    u = rseq(rng, L); n = max(30, -(-600 // L)) if L < 100 else max(8, min(30, 6000 // L))
    return u, ''.join(mutate(u, sub, ind, rng) for _ in range(n))


def synth_tandem_polya(rng, L, sub, ind):
    """a tandem of an AT-rich unit (A 40, T 30, C 15, G 15 %) that holds one poly-A tract of 10 % of its length; the tract length varies by
    +-25 % between copies. The structure of a large satellite with a homopolymer tract: short lags are high by composition."""
    t = max(4, int(round(0.1 * L))); body = ''.join(rng.choice('AAAAAAAATTTTTTCCCGGG') for _ in range(L - t)); cut = rng.randint(0, L - t)
    n = max(8, min(30, 6000 // L)); j = max(1, t // 4)
    return body[:cut] + 'A' * t + body[cut:], ''.join(mutate(body[:cut] + 'A' * (t + rng.randint(-j, j)) + body[cut:], sub, ind, rng) for _ in range(n))


def synth_compound(rng, mm, sub, jitter):
    """(motif)n-E modules: motif 1..mm bp, n varies by +-jitter motif units per module, E = 6-15 random bases"""
    while True:
        p = rng.randint(1, mm); m = rseq(rng, p)
        if len(sizerule.primitive(m)) == p: break
    n0 = max(4, rng.randint(16, 30) // p); e = rseq(rng, rng.randint(6, 15))
    mods = rng.randint(30, 60); s = ''.join(mutate(m * max(3, n0 + rng.randint(-jitter, jitter)) + e, sub, 0.005, rng) for _ in range(mods))
    return m * n0 + e, s


def synth_multiple(rng, sub_between):
    """a unit made of 3 diverged copies of one random sub-unit (30-250 bp); copies of the unit carry 2 % substitutions + 1 % indels"""
    p = rng.randint(30, 250); u = rseq(rng, p); unit = ''.join(mutate(u, sub_between, 0.01, rng) for _ in range(3))
    n = max(10, -(-6000 // len(unit))); return unit, ''.join(mutate(unit, 0.02, 0.01, rng) for _ in range(n)), p


# ---- controls of the decisions FE1-FE8 (2026-11-29): drawn AFTER all earlier controls, from their own generators
def _motif(rng, mm):
    while True:
        p = rng.randint(1, mm); m = rseq(rng, p)
        if len(sizerule.primitive(m)) == p: return p, m


def synth_compound_scattered(rng, mm, sub):
    """FE1, NEG- of the module test: the E part of a (motif)n-E consensus at RANDOM places of one (motif)n tract: as many E copies as
    synth_compound has modules and the same total tract, the tract units split at random among the gaps (every gap >= 3 units)"""
    p, m = _motif(rng, mm); n0 = max(4, rng.randint(16, 30) // p); e = rseq(rng, rng.randint(6, 15)); mods = rng.randint(30, 60)
    extra = mods * (n0 - 3); cuts = sorted(rng.randint(0, extra) for _ in range(mods - 1)); g = [b - a for a, b in zip([0] + cuts, cuts + [extra])]
    return m * n0 + e, ''.join(mutate(m * (3 + gi) + e, sub, 0.005, rng) for gi in g)


def synth_compound_lowshare(rng, mm, sub, jitter):
    """FE2, rescue lane: (motif)n-E modules whose E part is LONGER than the tract (tract 12-20 bp and >= 3 periods, E = 30-60 random bases):
    the tract share of the unit is below 0.5"""
    p, m = _motif(rng, mm); n0 = max(3, -(-rng.randint(12, 20) // p)); e = rseq(rng, rng.randint(30, 60)); mods = rng.randint(30, 60)
    return m * n0 + e, ''.join(mutate(m * max(3, n0 + rng.randint(-jitter, jitter)) + e, sub, 0.005, rng) for _ in range(mods))


def synth_interleaved(rng, L, dv):
    """FE4, POS-: an array of three sister variants A, B, C (B and C = A with dv substitutions each), 70 copies; the target class A stands at
    every 7th place (never two in a row), B or C at random elsewhere; every copy with 3 % substitutions and 1 % indels.
    Returns consensus of A, the array, the sister consensuses"""
    A = rseq(rng, L); B = mutate(A, dv, 0.0, rng); C = mutate(A, dv, 0.0, rng)
    return A, ''.join(mutate(A if j % 7 == 3 else rng.choice((B, C)), 0.03, 0.01, rng) for j in range(70)), [('B', B), ('C', C)]


def synth_unrelated_inserts(rng, L):
    """FE4, NEG-: a periodic array of a unit M that holds an UNRELATED unit X of similar length (0.7-1.3 x) at every 7th place (10 of 70
    copies, homologous among themselves). X is a recurrent class in a tandem context, but not a member of the monomer series of M"""
    M = rseq(rng, L); X = rseq(rng, max(8, int(round(L * rng.uniform(0.7, 1.3)))))
    return X, ''.join(mutate(X if j % 7 == 3 else M, 0.03, 0.01, rng) for j in range(70)), [('M', M)]


def synth_distinct3(rng):
    """FE5, NEG-: a unit of three UNRELATED blocks of one length (30-250 bp each): a distinct longer unit without a shorter period"""
    p = rng.randint(30, 250); unit = rseq(rng, 3 * p); n = max(10, -(-6000 // len(unit)))
    return unit, ''.join(mutate(unit, 0.02, 0.01, rng) for _ in range(n)), p


GRID_UNITS = (10, 15, 20, 30, 45, 60, 80, 99, 100, 200, 400, 800, 1500); GRID_SUB = (0.05, 0.10, 0.15); GRID_IND = (0.01, 0.03, 0.05); GRID_REPS = 8
INV_UNITS_BP = (20, 50, 100, 200, 400, 800); INV_REPS = 6
POLYA_UNITS = (100, 200, 400); OFFSET_UNITS = (30, 60, 100, 200, 400); OFFSETS = (-0.06, -0.04, -0.02, 0.02, 0.04, 0.06); OFFSET_REPS = 6
FE_UNITS = (60, 150, 400); FE_VAR_DIV = (0.05, 0.10, 0.15); FE_REPS = 8; FE_MULT_DIV = (0.20, 0.25)      # controls of FE4 / FE5 / FE8 (2026-11-29)
SHORT_UNIT_MAX = 30                    # FE3: the 'short monomer' cells of the validation = planted units of 10-30 bp of POS-synthetic-grid


def _ev_job(j):
    ev = evaluate(j[0], j[1], j[2], j[3], want_spectrum=False, want_module=j[4])
    if len(j) > 5 and j[5] is not None: ev['series'] = series_identity(j[1], j[5], j[3])      # FE4 controls: the sister consensuses of the planted array
    return ev


def _cell_job(cj): return cj[0], [_ev_job(j) for j in cj[1]]      # one control cell: (cell key, evaluations in job order)


# ---------------------------------------------------------------------------------------------------- progressive saving (checkpoint.py)
CELL_FIELDS = ('substitution_rate', 'indel_rate', 'tract_jitter_units', 'tandem_spacing_bp', 'lattice_offset_pct')
CELL_UNIT = {'POS-synthetic', 'POS-synthetic-grid', 'NEG-shuffled-grid', 'POS-synthetic-polyA-unit', 'POS-inverted-tandem', 'POS-two-domain', 'NEG-palindromic-unit',   # unit length is a design axis of these controls
             'POS-interleaved-variants', 'NEG-unrelated-inserts', 'POS-multi-transition', 'NEG-gap-direct'}
CELL_FIELDS_2 = ('variant_divergence',)      # further design axes of the 2026-11-29 controls (appended to their cell key only, so the keys of the earlier cells do not change)
BATCH_COPIES = 20000; BATCH_ARRAYS = 50      # one array batch = consecutive arrays (sorted by set, array id) until 20,000 copies or 50 arrays


def blob(x):
    """a checkpoint value that keeps Python objects exactly (tuples, floats, shared references inside one unit: ev2 is ev1)"""
    return base64.b64encode(zlib.compress(pickle.dumps(x, protocol=4), 1)).decode('ascii')


def unblob(s): return pickle.loads(zlib.decompress(base64.b64decode(s)))


class Units(checkpoint.Checkpoint):
    """Checkpoint whose saved units are released from memory once taken (the decoded results are kept by the caller, not twice)"""
    def take(self, key):
        v = self._data[str(key)]; self._data[str(key)] = 1; return unblob(v)
    def put(self, key, x):
        self.save(key, blob(x)); self._data[str(key)] = 1; _STOP[0] += 1
        if _STOP[1] and _STOP[0] >= _STOP[1]:      # test hook (tests/test_fork_evidence.py): a hard stop after N saved units, as a killed process
            print(f'!! fork_evidence: stopped after {_STOP[0]} saved units (FORK_EVIDENCE_STOP_AFTER)', flush=True); os._exit(9)


_STOP = [0, int(os.environ.get('FORK_EVIDENCE_STOP_AFTER', '0') or 0)]


def run_controls(mapper=map, cp=None, imap=None, subset=None, thr_given=None):
    """synthetic controls for both micro motif ranges and both test versions. Sets THR; returns rows, summary tuples.
    The stretches are drawn in a fixed order (sequential generators); only their evaluation goes through `mapper` (a pool).
    cp (a Units checkpoint): unit = one control cell (control x micro motif range x substitutions x indels x unit / jitter / offset), saved as
    it finishes; the gr2 controls of each micro motif range are one unit each. imap = unordered pool map for the cells (default: mapper).
    Every evaluation is seeded by its own key, so a resumed run gives the same values as an uninterrupted one.
    subset, thr_given (round F1c 2026-11-29; TESTS ONLY, the stage never passes them: default None = every planted stretch = the control step of record).
      subset = function(cell key, n stretches of the cell) -> positions (0 .. n-1) of the stretches that are EVALUATED. Every stretch is still drawn, in the
      same order, and an evaluation is seeded by its own key, so an evaluated stretch has exactly the values it has in the full control run. Fewer stretches
      per cell, the same cells: a wiring test of a few minutes, not a control result (its rates are never quoted as the rates of the check).
      thr_given = {2: {mm: (delta, floor)}, 3: {...}}: the adjacent-copy and strand-aware thresholds are SET to these values instead of being measured on the
      subset (the test passes the thresholds of the full run of record, so the label of every evaluated stretch is its label of the full run).
      THR[1] (fixed lag) is always measured (its controls are not subsampled). A checkpoint is refused with a subset (a cell unit would hold other stretches)."""
    if subset is not None and cp is not None: raise ValueError('run_controls: subset is a test option and takes no checkpoint')
    jobs = []; meta = []; cells = collections.OrderedDict()      # meta: (control, mm or None, fields, cons, L, key, expected); cells: cell key -> job indices
    def add(control, mm, fields, a, cons, L, expected, module=True, sisters=None):
        key = ('ctl', control, mm, len(meta)); jobs.append((a, cons, L, key, module, sisters)); meta.append((control, mm, fields, L, key, expected))
        ck = '|'.join(str(x) for x in (control, mm, *(fields.get(f, '') for f in CELL_FIELDS), fields.get('unit_bp', '') if control in CELL_UNIT else ''))
        if any(f in fields for f in CELL_FIELDS_2): ck += '|' + '|'.join(str(fields.get(f, '')) for f in CELL_FIELDS_2)
        cells.setdefault(ck, []).append(len(jobs) - 1)
    gr2 = {}; G2 = {}
    for mm in MMS:
        if cp is not None and cp.done(f'gr2|{mm}'): G2[mm] = cp.take(f'gr2|{mm}')
    todo = [mm for mm in MMS if mm not in G2]
    for mm, x in zip(todo, mapper(controls, todo)):
        G2[mm] = x
        if cp is not None: cp.put(f'gr2|{mm}', x)
    for mm, (thr, rr, keep) in ((mm, G2[mm]) for mm in MMS):
        THR[1][mm] = thr; gr2[mm] = rr
        for kind, i, a, cons, L in keep: add(kind, mm, rr[i], a, cons, L, 'motif_tract' if kind == 'NEG-microsat' else 'monomer_satellite')
        rng = random.Random(SEED + 200 + mm)
        for sub in GRID_SUB:
            for ind in GRID_IND:
                for i in range(70):
                    cons, s, L, p = synth_microsat_v2(rng, mm, sub, ind, i % 3 == 2)
                    add('NEG-microsat-v2', mm, dict(substitution_rate=sub, indel_rate=ind, motif_bp=p, unit_bp=L), enc(s[:CAP]), cons, L, 'motif_tract')
        rng = random.Random(SEED + 100 + mm)
        for jit in (0, 1, 2):
            for i in range(100):
                cons, s = synth_compound(rng, mm, 0.02, jit); add('POS-synthetic-compound', mm, dict(substitution_rate=0.02, indel_rate=0.005, tract_jitter_units=jit, unit_bp=len(cons)), enc(s), cons, len(cons), 'compound_module')
        for sb in (0.03, 0.08, 0.15):
            for i in range(50):
                unit, s, p = synth_multiple(rng, sb); add('POS-synthetic-3x-multiple', mm, dict(substitution_rate=sb, indel_rate=0.01, planted_subunit_bp=p, unit_bp=len(unit)), enc(s[:CAP]), unit, len(unit), 'unresolved (R1 fail, 3 x sub-unit)', module=False)
    rng = random.Random(SEED + 300)      # the grids do not depend on the micro motif range: one draw, labelled under both rule sets
    for L in GRID_UNITS:
        for sub in GRID_SUB:
            for ind in GRID_IND:
                for i in range(GRID_REPS):
                    u, s = synth_tandem(rng, L, sub, ind); a = enc(s[:CAP]); f = dict(substitution_rate=sub, indel_rate=ind, unit_bp=L)
                    add('POS-synthetic-grid', None, f, a, u, L, 'monomer_satellite', module=False)
                    b = a.copy(); np.random.default_rng([SEED, 301, len(meta)]).shuffle(b); add('NEG-shuffled-grid', None, dict(f), b, u, L, 'unresolved', module=False)
    for L in POLYA_UNITS:
        for sub in (0.05, 0.10):
            for ind in (0.01, 0.03):
                for i in range(GRID_REPS):
                    u, s = synth_tandem_polya(rng, L, sub, ind); add('POS-synthetic-polyA-unit', None, dict(substitution_rate=sub, indel_rate=ind, unit_bp=L), enc(s[:CAP]), u, L, 'monomer_satellite', module=False)
    for P in OFFSET_UNITS:
        for off in OFFSETS:
            for sub in (0.05, 0.10):
                for i in range(OFFSET_REPS):
                    u, s = synth_tandem(rng, P, sub, 0.01); L = max(1, int(round(P * (1 + off)))); cons = u[:L] if L <= P else u + u[:L - P]
                    add('POS-synthetic-lattice-offset', None, dict(substitution_rate=sub, indel_rate=0.01, unit_bp=L, tandem_spacing_bp=P, lattice_offset_pct=round(100 * off)), enc(s[:CAP]), cons, L, 'monomer_satellite', module=False)
    rng = random.Random(SEED + 400)      # round 3: orientation controls (a new generator: the draws above are unchanged)
    ncop = lambda L: max(30, -(-600 // L)) if L < 100 else max(8, min(30, 6000 // L))
    for L in INV_UNITS_BP:
        for sub in GRID_SUB:
            for ind in (0.01, 0.03):
                for i in range(INV_REPS):
                    u = rseq(rng, L); s = ''.join(mutate(u if j % 2 == 0 else rc(u), sub, ind, rng) for j in range(ncop(L)))
                    add('POS-inverted-tandem', None, dict(substitution_rate=sub, indel_rate=ind, unit_bp=L), enc(s[:CAP]), u, L, 'monomer_satellite (strand-aware); inverted', module=False)
    for L in (50, 100, 200, 400):
        for sub in (0.05, 0.10):
            for i in range(INV_REPS):
                u = rseq(rng, L); n = ncop(L); first = ''.join(mutate(u, sub, 0.01, rng) for _ in range(n // 2)); s = first + ''.join(mutate(rc(u), sub, 0.01, rng) for _ in range(n - n // 2))
                add('POS-two-domain', None, dict(substitution_rate=sub, indel_rate=0.01, unit_bp=L, planted_flip_bp=len(first)), enc(s[:CAP]), u, L, 'monomer_satellite; direct; flip reported', module=False)
    for L in (20, 50, 100, 200, 400):
        for sub in (0.05, 0.10):
            for i in range(INV_REPS):
                h = rseq(rng, L // 2); u = h + rc(h); s = ''.join(mutate(u, sub, 0.01, rng) for _ in range(ncop(L)))
                add('NEG-palindromic-unit', None, dict(substitution_rate=sub, indel_rate=0.01, unit_bp=L), enc(s[:CAP]), u, L, 'monomer_satellite; not inverted only (unit_self_revcomp = yes)', module=False)
    # ---- controls of the decisions FE1-FE8 (2026-11-29). Appended here, each block with its own generator: the index in the seed key of every
    # earlier control (len(meta) at its add) and its draws are as before.
    for mm in MMS:
        rng = random.Random(SEED + 500 + mm)
        for i in range(100):      # FE1: NEG- of the module test
            cons, s = synth_compound_scattered(rng, mm, 0.02); add('NEG-synthetic-compound-scattered', mm, dict(substitution_rate=0.02, indel_rate=0.005, unit_bp=len(cons)), enc(s[:CAP]), cons, len(cons), 'not module_support (E copies at random places)')
        for jit in (0, 1):        # FE2: the rescue lane
            for i in range(100):
                cons, s = synth_compound_lowshare(rng, mm, 0.02, jit)
                add('POS-synthetic-compound-lowshare', mm, dict(substitution_rate=0.02, indel_rate=0.005, tract_jitter_units=jit, unit_bp=len(cons)), enc(s[:CAP]), cons, len(cons), 'rescue lane (tract share < 0.5) with module_support; never compound_module')
    rng = random.Random(SEED + 600)
    for L in POLYA_UNITS:         # FE2: NEG- of the rescue lane = a monomer that holds one tract per copy (the GarSat04 structure), WITH its module test
        for sub in (0.05, 0.10):
            for i in range(GRID_REPS):
                u, s = synth_tandem_polya(rng, L, sub, 0.01); add('NEG-monomer-with-tract', None, dict(substitution_rate=sub, indel_rate=0.01, unit_bp=L), enc(s[:CAP]), u, L, 'monomer_satellite; a module call here is a false module (monomer body read as E)')
    for L in FE_UNITS:            # FE4: classes scattered among sister classes, and unrelated inserts of similar length
        for dv in FE_VAR_DIV:
            for i in range(FE_REPS):
                A, s, sis = synth_interleaved(rng, L, dv)
                add('POS-interleaved-variants', None, dict(substitution_rate=0.03, indel_rate=0.01, unit_bp=L, variant_divergence=dv), enc(s[:CAP]), A, L, 'monomer_satellite on the array run; series support yes', module=False, sisters=sis)
        for i in range(3 * FE_REPS):
            X, s, sis = synth_unrelated_inserts(rng, L)
            add('NEG-unrelated-inserts', None, dict(substitution_rate=0.03, indel_rate=0.01, unit_bp=L, insert_unit_bp=len(X)), enc(s[:CAP]), X, len(X), 'series support no (unrelated unit in a periodic array)', module=False, sisters=sis)
    for mm in MMS:                # FE5: more divergent 3x multiples (reported cells) and distinct longer units (NEG-)
        rng = random.Random(SEED + 700 + mm)
        for sb in FE_MULT_DIV:
            for i in range(50):
                unit, s, p = synth_multiple(rng, sb); add('POS-synthetic-3x-multiple-divergent', mm, dict(substitution_rate=sb, indel_rate=0.01, planted_subunit_bp=p, unit_bp=len(unit)), enc(s[:CAP]), unit, len(unit), 'reported: 3 sub-units this far apart may be a differentiated longer unit', module=False)
        for i in range(50):
            unit, s, p = synth_distinct3(rng); add('NEG-distinct-3-block', mm, dict(substitution_rate=0.02, indel_rate=0.01, planted_subunit_bp=p, unit_bp=len(unit)), enc(s[:CAP]), unit, len(unit), 'monomer_satellite; no submultiple (R1 pass, no rescue candidate)', module=False)
    rng = random.Random(SEED + 800)      # FE8: several transitions, and a gap inside a direct tandem
    for L in (50, 100, 200, 400):
        for sub in (0.05, 0.10):
            for i in range(INV_REPS):
                u = rseq(rng, L); n = max(ncop(L), 12); t = n // 3; d1 = ''.join(mutate(u, sub, 0.01, rng) for _ in range(t)); d2 = ''.join(mutate(rc(u), sub, 0.01, rng) for _ in range(t))
                s = d1 + d2 + ''.join(mutate(u, sub, 0.01, rng) for _ in range(n - 2 * t))
                add('POS-multi-transition', None, dict(substitution_rate=sub, indel_rate=0.01, unit_bp=L, planted_flip_bp=len(d1), planted_flip2_bp=len(d1) + len(d2)), enc(s[:CAP]), u, L, 'first transition reported (the estimator reports one point)', module=False)
                u = rseq(rng, L); n = ncop(L); h1 = ''.join(mutate(u, sub, 0.01, rng) for _ in range(n // 2)); s = h1 + 'N' * 500 + ''.join(mutate(u, sub, 0.01, rng) for _ in range(n - n // 2))
                add('NEG-gap-direct', None, dict(substitution_rate=sub, indel_rate=0.01, unit_bp=L, gap_start_bp=len(h1)), enc(s[:CAP]), u, L, 'no transition reported (a run of N inside a direct tandem)', module=False)
    EV = [None] * len(jobs); todo = []
    if subset is not None:      # tests only: evaluate the chosen stretches of every cell (all were drawn above, in the order of the full run)
        for ck in list(cells): cells[ck] = [cells[ck][j] for j in subset(ck, len(cells[ck]))]
    for ck, ix in cells.items():
        if cp is not None and cp.done('cell|' + ck):
            for i, ev in zip(ix, cp.take('cell|' + ck)): EV[i] = ev
        else: todo.append((ck, [jobs[i] for i in ix]))
    for ck, evs in (imap or mapper)(_cell_job, todo):
        for i, ev in zip(cells[ck], evs): EV[i] = ev
        if cp is not None: cp.put('cell|' + ck, evs)
    del jobs
    if subset is not None:      # the stretches that were not evaluated leave no row
        _kept = [(ev, mt) for ev, mt in zip(EV, meta) if ev is not None]; EV = [x[0] for x in _kept]; meta = [x[1] for x in _kept]
    for mm in MMS:      # strand-aware delta: the same NEG-microsat-v2 stretches with the strand-aware excess (floor as v2)
        x = [ev for ev, mt in zip(EV, meta) if mt[0] == 'NEG-microsat-v2' and mt[1] == mm and ev.get('adj_ok')]
        THR[3][mm] = (float(np.percentile([(ev['T'] if ev.get('inv_ok') else ev['exc_unit']) - ev[f'exc_micro{mm}'] for ev in x], 99)), float(np.percentile([ev[f'lag_micro{mm}'] for ev in x], 1))) if x else (0.0, 1.0)
    for mm in MMS:      # v2 thresholds from the NEG-microsat-v2 stretches, with the v2 measure itself
        x = [ev for ev, mt in zip(EV, meta) if mt[0] == 'NEG-microsat-v2' and mt[1] == mm and ev.get('adj_ok')]
        THR[2][mm] = (float(np.percentile([ev['exc_unit'] - ev[f'exc_micro{mm}'] for ev in x], 99)), float(np.percentile([ev[f'lag_micro{mm}'] for ev in x], 1))) if x else (0.0, 1.0)
    if thr_given is not None:      # tests only (see the docstring): thresholds given, not measured on a subset
        for v in (2, 3):
            for mm in MMS: THR[v][mm] = tuple(thr_given[v][mm])
    rows = []
    for ev, (control, mm0, fields, L, key, expected) in zip(EV, meta):
        for mm in (MMS if mm0 is None else (mm0,)):
            rule = RULE_OF[mm]; m = ev['mod'].get(mm); ms = None if m is None else mod_call(m, m.get('P')); r = dict(fields); o = {}
            for v in VERS: o[v] = decide(L, ev, rule, v, (True, ''), None, ms)
            r.update(control=control, micro_motif_range=f'1-{mm}', expected_label=expected, evidence_label=o[2]['label'], evidence_label_fixedlag=o[1]['label'],
                     test_R1_distinct=o[2]['R1'], test_R2_periodic=o[2]['R2'], test_R3_motif_explained=o[2]['R3'], test_R2_periodic_fixedlag=o[1]['R2'], test_R3_motif_explained_fixedlag=o[1]['R3'],
                     test_R1_distinct_fixedlag=o[1]['R1'], lag_rule_pass=int(o[2]['R2'] == 'pass' and o[2]['R3'] == 'not_explained'), lag_rule_pass_fixedlag=int(o[1]['R2'] == 'pass' and o[1]['R3'] == 'not_explained'),
                     lag_identity_unit=f4(ev.get('lag_unit')), lag_identity_micro=f4(ev.get(f'lag_micro{mm}')), adjacent_copy_identity=f4(ev.get('adj')), stretch_period_bp='' if ev.get('period') is None else f'{ev["period"]:.1f}',
                     excess_unit_minus_motif=f4(ev['exc_unit'] - ev[f'exc_micro{mm}']) if ev.get('adj_ok') else '', test_module=o[2]['module'], decision_status=o[2]['status'])
            r['NEG-shuffled_max_adjacent_copy_identity'] = f4(ev.get('adj_shuf_max'))
            if 'NEG-shuffled_max_lag_unit' not in r: r['NEG-shuffled_max_lag_unit'] = f4(ev.get('shuf_max'))
            if control == 'POS-synthetic-compound':
                tr = ev['tr'][mm]; r.update(motif_bp=tr['min_period'], consensus_motif_tract_share=tr['share'], E_occurrences=m['n'] if m else '', module_P='' if not m or m['state'] != 'tested' else m['P'],
                                            module_shift_robust_share='' if not m or m['state'] != 'tested' else f4(m['rob']), module_test_result=mod_result(m, m.get('P') if m else None))
            elif control in ('NEG-synthetic-compound-scattered', 'POS-synthetic-compound-lowshare', 'NEG-monomer-with-tract'):      # FE1 / FE2 controls: the module test and the screen of the planted unit
                tr = ev['tr'][mm]; r.update(motif_bp=tr['min_period'], consensus_motif_tract_share=tr['share'], E_occurrences=m['n'] if m else '', module_P='' if not m or m['state'] != 'tested' else m['P'],
                                            module_shift_robust_share='' if not m or m['state'] != 'tested' else f4(m['rob']), module_test_result=mod_result(m, m.get('P') if m else None),
                                            compound_screen=screen_of(tr))
            if m is not None: r.update(module_test_result_mingap=mod_result_mingap(m, m.get('Pg')), module_P_mingap='' if m['state'] != 'tested' or m.get('Pm') is None else m['Pm'], compound_rescue_monomer_reading=monomer_reading(o[2]))
            # ---- 2026-11-29 (FE4, FE5, FE8): added fields on every control row
            rs = ev.get('r1_rescue'); sr_ = ev.get('series')
            if rs: r.update(r1_rescue_k=rs['k'], r1_rescue_period_bp=rs['p'], r1_rescue_self_identity=rs['cid'], r1_rescue_above_decoys='yes' if rs['above_decoys'] else 'no',
                            r1_rescue_stretch_carries_period='' if rs['carried'] is None else 'yes' if rs['carried'] else 'no')
            if sr_: r.update(series_sister_identity='' if sr_['identity'] is None else sr_['identity'], series_identity_threshold='' if sr_['threshold'] is None else sr_['threshold'], series_support=sr_['support'])
            if control in ('POS-synthetic-3x-multiple', 'POS-synthetic-3x-multiple-divergent', 'NEG-distinct-3-block'):
                for v, sfx in ((2, ''), (1, '_fixedlag')):
                    s = o[v]['sub']; r['submultiple_k' + sfx] = s['k'] if s and o[v]['R1'] == 'fail' else ''; r['submultiple_period_bp' + sfx] = s['p'] if s and o[v]['R1'] == 'fail' else ''
            o3 = decide(L, ev, rule, 3, (True, ''), None, ms); ori, itest = orientation(ev)      # round 3: strand-aware reading
            r.update(evidence_label_strand_aware=o3['label'], lag_rule_pass_strand_aware=int(o3['R2'] == 'pass' and o3['R3'] == 'not_explained'), periodicity_orientation=ori,
                     adjacent_identity_inverted=f4(ev['inv']) if itest else 'untestable', inverted_window_share=f4(ev['inv_share']) if itest else '', unit_self_revcomp=ev.get('self_rc', (None, 'untestable'))[1],
                     inversion_point_estimate=inversion_point(ev))
            r['NEG-shuffled_max_adjacent_identity_inverted'] = f4(ev.get('inv_shuf_max'))
            r['inversion_point_identity'] = f4(ev.get('inv_first_id')) if r['inversion_point_estimate'] != '' else ''      # FE8
            rows.append(r)
    # ---- summary tuples: (section, item, micro motif max, k, n)
    summ = []
    def rate(sel, f): x = [r for r in rows if sel(r)]; return sum(1 for r in x if f(r)), len(x)
    for mm in MMS:
        mr = f'1-{mm}'
        summ.append(('control delta fixedlag', f'NEG-microsat 99th percentile of lag_unit - lag_micro_1to{mm}', mm, f'{THR[1][mm][0]:.6f}', 600))
        summ.append(('control motif floor fixedlag', f'NEG-microsat 1st percentile of lag_micro_1to{mm}', mm, f'{THR[1][mm][1]:.6f}', 600))
        summ.append(('control delta adjacent_copy', f'NEG-microsat-v2 99th percentile of excess_unit - excess_motif_1to{mm}', mm, f'{THR[2][mm][0]:.6f}', 630))
        summ.append(('control motif floor adjacent_copy', f'NEG-microsat-v2 1st percentile of lag_micro_1to{mm}', mm, f'{THR[2][mm][1]:.6f}', 630))
        for sfx, vn in (('', 'adjacent_copy'), ('_fixedlag', 'fixedlag')):
            lab = 'evidence_label' + sfx; lr = 'lag_rule_pass' + sfx; me = lambda r, c: r['control'] == c and r['micro_motif_range'] == mr
            for c, name, f in (('NEG-microsat', 'R2 and R3 pass (not expected)', lambda r: r[lr] == 1), ('NEG-microsat', 'label motif_tract', lambda r: r[lab] == 'motif_tract'),
                               ('NEG-microsat-v2', 'R2 and R3 pass (not expected)', lambda r: r[lr] == 1), ('NEG-microsat-v2', 'label motif_tract', lambda r: r[lab] == 'motif_tract'),
                               ('NEG-microsat-v2', 'label monomer_satellite (not expected)', lambda r: r[lab] == 'monomer_satellite'),
                               ('POS-synthetic', 'R2 and R3 pass = recovery', lambda r: r[lr] == 1), ('POS-synthetic', 'label monomer_satellite', lambda r: r[lab] == 'monomer_satellite'),
                               ('POS-synthetic', 'R1 fail (not expected)', lambda r: r['test_R1_distinct' + sfx] == 'fail'),
                               ('POS-synthetic-grid', 'label monomer_satellite = recovery', lambda r: r[lab] == 'monomer_satellite'),
                               ('POS-synthetic-lattice-offset', 'label monomer_satellite = recovery', lambda r: r[lab] == 'monomer_satellite'),
                               ('POS-synthetic-polyA-unit', 'label monomer_satellite = recovery', lambda r: r[lab] == 'monomer_satellite'),
                               ('NEG-shuffled-grid', 'R2 and R3 pass (not expected)', lambda r: r[lr] == 1), ('NEG-shuffled-grid', 'label monomer_satellite (not expected)', lambda r: r[lab] == 'monomer_satellite'),
                               ('NEG-shuffled-grid', 'label motif_tract (not expected)', lambda r: r[lab] == 'motif_tract'),
                               ('POS-synthetic-3x-multiple', 'R1 fail with k = 3 = recovery', lambda r: r['submultiple_k' + sfx] == 3),
                               ('POS-synthetic-compound', 'label compound_module = recovery', lambda r: r[lab] == 'compound_module'),
                               ('POS-synthetic-compound', 'label monomer_satellite (not expected)', lambda r: r[lab] == 'monomer_satellite')):
                k, n = rate(lambda r: me(r, c), f); summ.append((f'control {c} [{vn}]', name, mm, k, n))
            for L in GRID_UNITS:
                for ind in GRID_IND:
                    for sub in GRID_SUB:
                        k, n = rate(lambda r: me(r, 'POS-synthetic-grid') and r['unit_bp'] == L and r['indel_rate'] == ind and r['substitution_rate'] == sub, lambda r: r[lab] == 'monomer_satellite')
                        summ.append((f'sensitivity POS-synthetic-grid [{vn}]', f'unit {L} bp | substitutions {sub} | indels {ind}', mm, k, n))
            for L in POLYA_UNITS:
                for ind in (0.01, 0.03):
                    for sub in (0.05, 0.10):
                        k, n = rate(lambda r: me(r, 'POS-synthetic-polyA-unit') and r['unit_bp'] == L and r['indel_rate'] == ind and r['substitution_rate'] == sub, lambda r: r[lab] == 'monomer_satellite')
                        summ.append((f'sensitivity POS-synthetic-polyA-unit [{vn}]', f'unit {L} bp | substitutions {sub} | indels {ind}', mm, k, n))
            for P in OFFSET_UNITS:
                for off in OFFSETS:
                    k, n = rate(lambda r: me(r, 'POS-synthetic-lattice-offset') and r['tandem_spacing_bp'] == P and r['lattice_offset_pct'] == round(100 * off), lambda r: r[lab] == 'monomer_satellite')
                    summ.append((f'sensitivity POS-synthetic-lattice-offset [{vn}]', f'spacing {P} bp | consensus {round(100 * off):+d} %', mm, k, n))
        for jit in (0, 1, 2):
            me = lambda r: r['control'] == 'POS-synthetic-compound' and r['micro_motif_range'] == mr and r['tract_jitter_units'] == jit
            for name, f in (('module_support', lambda r: r['module_test_result'] == 'module_support'), ('module_call_not_shift_stable', lambda r: r['module_test_result'] == 'module_call_not_shift_stable'),
                            ('no_module_support', lambda r: r['module_test_result'] == 'no_module_support'), ('label compound_module', lambda r: r['evidence_label'] == 'compound_module'),
                            ('label motif_tract (R3 first)', lambda r: r['evidence_label'] == 'motif_tract')):
                k, n = rate(me, f); summ.append(('module test recovery POS-synthetic-compound', f'tract jitter +-{jit} motif units | {name}', mm, k, n))
            for pb in range(1, mm + 1):
                k, n = rate(lambda r: me(r) and r['motif_bp'] == pb, lambda r: r['module_test_result'] == 'module_support')
                if n: summ.append(('module test recovery POS-synthetic-compound', f'tract jitter +-{jit} motif units | motif {pb} bp | module_support', mm, k, n))
    # ---- round 3: orientation controls and the strand-aware reading against v2
    for mm in MMS:
        mr = f'1-{mm}'; me = lambda r, c: r['control'] == c and r['micro_motif_range'] == mr
        summ.append(('control delta strand_aware', f'NEG-microsat-v2 99th percentile of strand-aware excess - excess_motif_1to{mm}', mm, f'{THR[3][mm][0]:.6f}', 630))
        for c in ('POS-inverted-tandem', 'POS-two-domain', 'NEG-palindromic-unit', 'POS-synthetic-grid', 'POS-synthetic', 'POS-synthetic-lattice-offset', 'POS-synthetic-polyA-unit', 'NEG-shuffled-grid', 'NEG-microsat-v2', 'NEG-microsat',
                  'POS-synthetic-compound', 'POS-synthetic-3x-multiple'):
            for col, vn in (('evidence_label', 'adjacent_copy'), ('evidence_label_strand_aware', 'strand_aware')):
                for lb in LABELS:
                    k, n = rate(lambda r: me(r, c), lambda r: r[col] == lb)
                    if k: summ.append((f'orientation controls: label [{vn}]', f'{c} | {lb}', mm, k, n))
            for ori in ('direct', 'inverted', 'both', 'none', 'untestable'):
                k, n = rate(lambda r: me(r, c), lambda r: r['periodicity_orientation'] == ori)
                if k: summ.append(('orientation controls: periodicity_orientation', f'{c} | {ori}', mm, k, n))
            k, n = rate(lambda r: me(r, c), lambda r: r['lag_rule_pass'] == 1); k3, _ = rate(lambda r: me(r, c), lambda r: r['lag_rule_pass_strand_aware'] == 1)
            summ.append(('orientation controls: R2 and R3 pass', f'{c} | adjacent_copy', mm, k, n)); summ.append(('orientation controls: R2 and R3 pass', f'{c} | strand_aware', mm, k3, n))
        k, n = rate(lambda r: me(r, 'NEG-palindromic-unit'), lambda r: r['unit_self_revcomp'] == 'yes'); summ.append(('orientation controls: unit_self_revcomp', 'NEG-palindromic-unit | yes', mm, k, n))
        k, n = rate(lambda r: me(r, 'POS-synthetic-grid'), lambda r: r['unit_self_revcomp'] == 'yes'); summ.append(('orientation controls: unit_self_revcomp', 'POS-synthetic-grid | yes (not expected)', mm, k, n))
        k, n = rate(lambda r: me(r, 'POS-two-domain'), lambda r: r['inversion_point_estimate'] != '' and -0.1 * r['unit_bp'] <= r['inversion_point_estimate'] - r['planted_flip_bp'] <= 1.1 * r['unit_bp'])
        summ.append(('orientation controls: flip position', 'POS-two-domain | inversion_point_estimate within one unit after the planted flip', mm, k, n))
        k, n = rate(lambda r: me(r, 'POS-synthetic-grid'), lambda r: r['inversion_point_estimate'] != ''); summ.append(('orientation controls: flip position', 'POS-synthetic-grid | an inversion point reported (not expected)', mm, k, n))
        for L in INV_UNITS_BP:
            for ind in (0.01, 0.03):
                for sub in GRID_SUB:
                    sel = lambda r: me(r, 'POS-inverted-tandem') and r['unit_bp'] == L and r['indel_rate'] == ind and r['substitution_rate'] == sub
                    for col, vn in (('evidence_label', 'adjacent_copy'), ('evidence_label_strand_aware', 'strand_aware')):
                        k, n = rate(sel, lambda r: r[col] == 'monomer_satellite'); summ.append((f'sensitivity POS-inverted-tandem [{vn}]', f'unit {L} bp | substitutions {sub} | indels {ind}', mm, k, n))
                    k, n = rate(sel, lambda r: r['periodicity_orientation'] == 'inverted'); summ.append(('sensitivity POS-inverted-tandem [orientation = inverted]', f'unit {L} bp | substitutions {sub} | indels {ind}', mm, k, n))
    return rows, summ


# ---------------------------------------------------------------------------------------------------- per-cell validation of the planted controls (2026-11-29)
# Author rule 2026-11-29: a reading is VALIDATED only when EVERY planted POS- cell of its range reaches 0.80 and EVERY NEG- category alone
# stays at or under 0.05 (evidence_status.validate_cells); never pooled. The CHECKS below name what is counted for each decision; a check
# is a reading of the control table, not a new method. REPORTED cells are listed and never counted (outside the stated range of the check).
CHECKS = collections.OrderedDict([
    ('FE1_module_test', 'module test of a compound candidate (regular spacing): module_support on planted regular (motif)n-E modules; NEG- = E copies at random places'),
    ('FE2_rescue_lane', 'rescue lane (tract share < 0.50 with an E part) with module_support; NEG- = monomers with one tract per copy read as a module'),
    ('FE3_short_monomer_label', f'label monomer_satellite for planted units of 10-{SHORT_UNIT_MAX} bp; NEG- = motif tracts and shuffles labelled monomer_satellite'),
    ('FE4_array_run_series', 'class scattered among sister classes: monomer_satellite on the array run AND series support; NEG- = an unrelated unit of similar length given series support'),
    ('FE5_r1_with_rescue', '3 x sub-unit multiples reported by R1 or by the rescue reading; NEG- = a distinct longer unit given a submultiple'),
    ('FE6_copy_strand_margin3', 'copy strand, step-03 rule (margin >= 3): confident and correct; NEG- = confident and wrong'),
    ('FE6_copy_strand_margin10_id80', 'copy strand, strict rule (margin >= 10 and identity >= 80 %): confident and correct; NEG- = confident and wrong'),
    ('FE7_label_adjacent_copy', 'evidence_label (v2) on the orientation control set: direct, inverted, two-domain, palindromic tandems; NEG- = shuffles and motif tracts'),
    ('FE7_FE9_label_strand_aware', 'evidence_label_strand_aware on the same control set (classes and segments are read by the same stretch measure)'),
    ('FE8_transition_estimate', 'inversion_point_estimate within one unit after the planted transition; NEG- = a point reported on a direct tandem'),
])


def control_cells(rows, mr):
    """counts per control cell for the checks, micro motif range mr ('1-6'): [dict(check, kind = POS | NEG | REPORTED, cell, counted, called, n)]"""
    acc = collections.OrderedDict()
    def put(check, kind, cell, hit, what):
        a = acc.setdefault((check, kind, cell), [0, 0, what]); a[0] += int(bool(hit)); a[1] += 1
    for r in rows:
        if r['micro_motif_range'] != mr: continue
        c = r['control']; g = r.get; lab = r['evidence_label']; lab3 = r['evidence_label_strand_aware']; mono = lab == 'monomer_satellite'; mono3 = lab3 == 'monomer_satellite'
        cell = f"unit {g('unit_bp', '')} bp | substitutions {g('substitution_rate', '')} | indels {g('indel_rate', '')}"; ms0 = g('module_test_result') == 'module_support'
        # 2026-11-29 (author follow-up): the checks FE1 and FE2 read the min-gap result (FE2 also the monomer reading); the reading of the morning (uniform + phase nulls
        # only, no monomer guard) is kept as REPORTED cells named 'BEFORE', so the table shows both
        ms = g('module_test_result_mingap') == 'module_support'; resc = g('compound_screen') == 'rescue_lane_share_lt_0p50'; guard = g('compound_rescue_monomer_reading') == 'does_not_hold'
        if c == 'POS-synthetic-compound':
            tu = round(r['consensus_motif_tract_share'] * r['unit_bp'] / r['motif_bp']); tc = 'tract 4-5 units' if tu <= 5 else 'tract 6-9 units' if tu <= 9 else 'tract >= 10 units'
            put('FE1_module_test', 'POS' if r['tract_jitter_units'] == 0 else 'REPORTED', f"tract jitter +-{r['tract_jitter_units']} units | motif {r['motif_bp']} bp", ms, 'module_support (uniform, phase and min-gap nulls)')
            put('FE1_module_test', 'REPORTED', f"BEFORE (uniform + phase nulls) | tract jitter +-{r['tract_jitter_units']} units | motif {r['motif_bp']} bp", ms0, 'module_support')
            if r['tract_jitter_units'] == 0: put('FE1_module_test', 'REPORTED', f'regular modules by tract length | {tc}', ms, 'module_support (three nulls)')
        elif c == 'NEG-synthetic-compound-scattered':
            tu = round(r['consensus_motif_tract_share'] * r['unit_bp'] / r['motif_bp']); tc = 'tract 4-5 units' if tu <= 5 else 'tract 6-9 units' if tu <= 9 else 'tract >= 10 units'
            put('FE1_module_test', 'NEG', c, ms, 'module_support (E copies at random places; three nulls)')
            put('FE1_module_test', 'REPORTED', f'BEFORE (uniform + phase nulls) | {c}', ms0, 'module_support'); put('FE1_module_test', 'REPORTED', f'BEFORE (uniform + phase nulls) | {c} | {tc}', ms0, 'module_support')
            put('FE1_module_test', 'REPORTED', f'{c} | {tc}', ms, 'module_support (three nulls)'); put('FE1_module_test', 'REPORTED', f"{c} | motif {r['motif_bp']} bp", ms, 'module_support (three nulls)')
        elif c == 'POS-synthetic-compound-lowshare':
            cl = f"tract jitter +-{r['tract_jitter_units']} units | motif {r['motif_bp']} bp"
            put('FE2_rescue_lane', 'POS' if r['tract_jitter_units'] == 0 else 'REPORTED', cl, ms and resc and guard, 'rescue lane, module_support and the monomer reading does not hold')
            put('FE2_rescue_lane', 'REPORTED', 'BEFORE (no monomer guard, uniform + phase nulls) | ' + cl, ms0 and resc, 'rescue lane and module_support')
            put('FE2_rescue_lane', 'REPORTED', 'monomer reading holds | POS-synthetic-compound-lowshare', g('compound_rescue_monomer_reading') == 'holds', 'R2 pass and R3 not explained on the planted low-share module array')
        elif c == 'NEG-monomer-with-tract':
            put('FE2_rescue_lane', 'NEG', c, ms and resc and guard, 'rescue lane, module_support and the monomer reading does not hold (a monomer body read as E)')
            put('FE2_rescue_lane', 'REPORTED', 'BEFORE (no monomer guard, uniform + phase nulls) | ' + c, ms0 and resc, 'rescue lane and module_support')
            put('FE2_rescue_lane', 'REPORTED', c + ' | label', mono, 'label monomer_satellite (expected)')
        elif c == 'NEG-microsat-v2':
            put('FE3_short_monomer_label', 'NEG', f"{c} | motif {r['motif_bp']} bp", mono, 'label monomer_satellite (a motif tract promoted)')
            put('FE7_label_adjacent_copy', 'NEG', c, mono, 'label monomer_satellite'); put('FE7_FE9_label_strand_aware', 'NEG', c, mono3, 'strand-aware label monomer_satellite')
        elif c in ('POS-synthetic-grid', 'NEG-shuffled-grid'):
            kind = 'POS' if c.startswith('POS') else 'NEG'
            if r['unit_bp'] <= SHORT_UNIT_MAX: put('FE3_short_monomer_label', kind, cell if kind == 'POS' else c + f' | units 10-{SHORT_UNIT_MAX} bp', mono, 'label monomer_satellite')
            put('FE7_label_adjacent_copy', kind, f'direct tandem | {cell}' if kind == 'POS' else c, mono, 'label monomer_satellite')
            put('FE7_FE9_label_strand_aware', kind, f'direct tandem | {cell}' if kind == 'POS' else c, mono3, 'strand-aware label monomer_satellite')
            if kind == 'POS': put('FE8_transition_estimate', 'NEG', 'direct tandem (POS-synthetic-grid)', r['inversion_point_estimate'] != '', 'a transition point reported')
        elif c in ('POS-inverted-tandem', 'POS-two-domain', 'NEG-palindromic-unit'):
            nm = {'POS-inverted-tandem': 'inverted tandem', 'POS-two-domain': 'two domains', 'NEG-palindromic-unit': 'palindromic unit, direct tandem'}[c]
            put('FE7_label_adjacent_copy', 'POS', f'{nm} | {cell}', mono, 'label monomer_satellite'); put('FE7_FE9_label_strand_aware', 'POS', f'{nm} | {cell}', mono3, 'strand-aware label monomer_satellite')
            if c == 'POS-two-domain':
                ip = r['inversion_point_estimate']
                put('FE8_transition_estimate', 'POS', f'one transition | {cell}', ip != '' and -0.1 * r['unit_bp'] <= ip - r['planted_flip_bp'] <= 1.1 * r['unit_bp'], 'estimate within one unit after the planted transition')
        elif c == 'POS-multi-transition':
            ip = r['inversion_point_estimate']
            put('FE8_transition_estimate', 'POS', f'two transitions, the first | {cell}', ip != '' and -0.1 * r['unit_bp'] <= ip - r['planted_flip_bp'] <= 1.1 * r['unit_bp'], 'estimate within one unit after the first planted transition')
        elif c == 'NEG-gap-direct': put('FE8_transition_estimate', 'NEG', 'direct tandem with a run of N (NEG-gap-direct)', r['inversion_point_estimate'] != '', 'a transition point reported')
        elif c == 'POS-interleaved-variants':
            put('FE4_array_run_series', 'POS', f"unit {r['unit_bp']} bp | variants {r['variant_divergence']} apart", mono and g('series_support') == 'yes', 'label monomer_satellite and series support')
        elif c == 'NEG-unrelated-inserts':
            put('FE4_array_run_series', 'NEG', c, g('series_support') == 'yes', 'series support for an unrelated unit')
            put('FE4_array_run_series', 'REPORTED', c + ' | context label', mono, 'label monomer_satellite from the array context alone (the accepted array_run rule; series support is the separate level)')
        elif c in ('POS-synthetic-3x-multiple', 'POS-synthetic-3x-multiple-divergent', 'NEG-distinct-3-block'):
            base = g('submultiple_k') == 3; resc = g('r1_rescue_k') == 3 and g('r1_rescue_stretch_carries_period') == 'yes'; anyk = g('test_R1_distinct') == 'fail' or g('r1_rescue_stretch_carries_period') == 'yes'
            cl = f"sub-units {r['substitution_rate']} apart"
            if c == 'POS-synthetic-3x-multiple':
                put('FE5_r1_with_rescue', 'POS', cl, base or resc, 'k = 3 by R1 or by the rescue reading'); put('FE5_r1_with_rescue', 'REPORTED', cl + ' | R1 alone (75 % floor)', base, 'k = 3 by R1')
            elif c == 'POS-synthetic-3x-multiple-divergent':
                put('FE5_r1_with_rescue', 'REPORTED', cl, base or resc, 'k = 3 by R1 or by the rescue reading (a unit this differentiated may be a longer unit of its own)')
            else: put('FE5_r1_with_rescue', 'NEG', c, anyk, 'a submultiple reported (R1 fail or rescue) for a distinct longer unit')
    return [dict(check=k[0], kind=k[1], cell=k[2], counted=v[2], called=v[0], n=v[1]) for k, v in acc.items()]


def strand_controls(seed=SEED):
    """FE6: copy-strand controls. Planted copies of a unit on known strands (single strand, alternating, two domains; 16 copies each, 4 units
    per cell), called with the step-03 orientation formula (step03_strand_call) under both rules. Unit kinds: direct_unit (random), and
    near-palindromic units (second half = reverse complement of the first with 10 % or 30 % substitutions). Returns one row per cell x rule:
    copies, correct, wrong, abstained, and the arrangements whose strand pattern (strand_pattern) is recovered."""
    rng = random.Random(seed + 900); rows = []; RULES = ('margin3', 'margin10_id80'); ARR = ('single_strand', 'alternating', 'two_domains'); N = 16
    if edlib is None: return rows
    for kind, pd in (('direct_unit', None), ('near_palindromic_10pct', 0.10), ('near_palindromic_30pct', 0.30)):
        for L in (20, 50, 100, 200, 400):
            for sub in (0.05, 0.15, 0.25):
                for ind in (0.01, 0.05):
                    t = {x: collections.Counter() for x in RULES}; npal = 0
                    for rep in range(4):
                        if pd is None: u = rseq(rng, L)
                        else: h = rseq(rng, L // 2); u = h + mutate(rc(h), pd, 0.0, rng)
                        pal = step03_strand_call(u, u)[3]; npal += pal
                        for arr in ARR:
                            truth = [1] * N if arr == 'single_strand' else [1 if j % 2 == 0 else -1 for j in range(N)] if arr == 'alternating' else [1] * (N // 2) + [-1] * (N - N // 2)
                            calls = [strand_codes(*step03_strand_call(mutate(u if s_ > 0 else rc(u), sub, ind, rng), u, pal)) for s_ in truth]
                            for i, x in enumerate(RULES):
                                codes = [c[i] for c in calls]
                                t[x]['correct'] += sum(1 for c, s_ in zip(codes, truth) if c == s_); t[x]['wrong'] += sum(1 for c, s_ in zip(codes, truth) if c == -s_); t[x]['abstained'] += codes.count(0)
                                t[x]['pattern_' + arr] += strand_pattern(codes, list(range(N)))[0] == arr; t[x]['arrays_' + arr] += 1
                    for x in RULES:
                        n = t[x]['correct'] + t[x]['wrong'] + t[x]['abstained']
                        rows.append(dict(unit_kind=kind, unit_bp=L, substitution_rate=sub, indel_rate=ind, rule=x, copies=n, correct=t[x]['correct'], wrong=t[x]['wrong'], abstained=t[x]['abstained'],
                                         correct_share=round(t[x]['correct'] / n, 4), wrong_share=round(t[x]['wrong'] / n, 4), abstained_share=round(t[x]['abstained'] / n, 4), arrays_per_arrangement=t[x]['arrays_single_strand'],
                                         pattern_single_strand_recovered=t[x]['pattern_single_strand'], pattern_alternating_recovered=t[x]['pattern_alternating'], pattern_two_domains_recovered=t[x]['pattern_two_domains'],
                                         units_palindromic_by_step03_rule=f'{npal} of 4'))
    return rows


def strand_cells(srows):
    """the copy-strand controls as cells of the two FE6 checks"""
    out = []
    for r in srows:
        chk = 'FE6_copy_strand_' + r['rule']; cell = f"unit {r['unit_bp']} bp | substitutions {r['substitution_rate']} | indels {r['indel_rate']}"
        if r['unit_kind'] == 'direct_unit': out.append(dict(check=chk, kind='POS', cell=cell, counted='copies with a confident and correct strand', called=r['correct'], n=r['copies']))
        else: out.append(dict(check=chk, kind='REPORTED', cell=f"{r['unit_kind']} | {cell}", counted='copies with a confident and correct strand (abstention is the wanted answer for a palindromic unit)', called=r['correct'], n=r['copies']))
        out.append(dict(check=chk, kind='NEG', cell=f"wrong strand | {r['unit_kind']}", counted='copies with a confident and WRONG strand', called=r['wrong'], n=r['copies']))
    return out


def validate_checks(cells):
    """{check: evidence_status.validate_cells(POS cells, NEG categories)}; NEG rows of one category name are added, REPORTED rows are left out"""
    out = {}
    for chk in CHECKS:
        pos = [(c['cell'], c['called'], c['n']) for c in cells if c['check'] == chk and c['kind'] == 'POS']; neg = [(c['cell'], c['called'], c['n']) for c in cells if c['check'] == chk and c['kind'] == 'NEG']
        out[chk] = ES.validate_cells(pos, neg)
    return out


VC_COLS = ['genome', 'micro_motif_range', 'check', 'decision', 'check_description', 'kind', 'cell', 'counted', 'called', 'n', 'rate', 'limit', 'within_limit', 'check_validation']


def check_validation_cells(path):
    """the rule a gate can ask of evidence_validation_cells.tsv (written for gate gsplit, 2026-11-29): returns the list of problems ([] = valid).
    (1) the columns VC_COLS, in this order; (2) kind is POS, NEG or REPORTED; (3) EVERY check of CHECKS has at least one POS row and one NEG row
    with n > 0; (4) rate = called / n (4 decimals); (5) within_limit = yes / no by the per-cell limits (POS: rate >= evidence_status.MIN_POWER;
    NEG: rate <= evidence_status.MAX_FALSE), blank for REPORTED; (6) check_validation of a check = VALIDATED when every POS and NEG row of the
    check is within its limit, else FAILED_VALIDATION, the same on every row of the check."""
    bad = []
    if not os.path.exists(path): return [f'{path} missing']
    with open(path, encoding='utf-8') as fh:
        rd = csv.DictReader((l for l in fh if not l.startswith('#')), delimiter=TAB); rows = list(rd)
    if rd.fieldnames != VC_COLS: return [f'columns {rd.fieldnames} are not {VC_COLS}']
    by = collections.defaultdict(list)
    for i, r in enumerate(rows, 2):
        by[r['check']].append(r)
        if r['kind'] not in ('POS', 'NEG', 'REPORTED'): bad.append(f'line {i}: kind {r["kind"]}'); continue
        try: k, n = float(r['called']), int(r['n'])
        except ValueError: bad.append(f'line {i}: called / n not numbers'); continue
        if n <= 0 or k < 0 or k > n: bad.append(f'line {i}: called {r["called"]} of n {r["n"]}'); continue
        if r['rate'] != f'{k / n:.4f}': bad.append(f'line {i}: rate {r["rate"]} is not called / n = {k / n:.4f}')
        want = '' if r['kind'] == 'REPORTED' else 'yes' if (k / n >= ES.MIN_POWER if r['kind'] == 'POS' else k / n <= ES.MAX_FALSE) else 'no'
        if r['within_limit'] != want: bad.append(f'line {i}: within_limit {r["within_limit"]!r}, the limits give {want!r} ({r["kind"]} {r["cell"]})')
    for chk in CHECKS:
        v = by.get(chk, []); kinds = {r['kind'] for r in v}
        if 'POS' not in kinds or 'NEG' not in kinds: bad.append(f'check {chk}: no POS- cell' if 'POS' not in kinds else f'check {chk}: no NEG- category'); continue
        want = 'VALIDATED' if all(r['within_limit'] == 'yes' for r in v if r['kind'] in ('POS', 'NEG')) else 'FAILED_VALIDATION'
        if {r['check_validation'] for r in v} != {want}: bad.append(f'check {chk}: check_validation {sorted({r["check_validation"] for r in v})}, the cells give {want}')
    for chk in by:
        if chk not in CHECKS: bad.append(f'unknown check {chk}')
    return bad


def cell_power(cells, chk, pred):
    """recovery in the POS- cells of a check selected by pred(cell name): the weakest one (None when there is none)"""
    x = [c['called'] / c['n'] for c in cells if c['check'] == chk and c['kind'] == 'POS' and c['n'] and pred(c['cell'])]
    return min(x) if x else None


# ---------------------------------------------------------------------------------------------------- per-array worker
_FA = None


def fai_reader(path):
    fai = {}
    for l in open(path + '.fai', encoding='utf-8'):
        x = l.rstrip('\n').split('\t'); fai[x[0]] = tuple(map(int, x[1:5]))
    fh = open(path, 'rb')
    def fetch(c, s, e):
        if c not in fai: return None
        ln, off, lb, lby = fai[c]; s = max(0, s); e = min(e, ln)
        if e <= s: return ''
        a = off + (s // lb) * lby + s % lb; b = off + (e // lb) * lby + e % lb
        fh.seek(a); return fh.read(b - a).replace(b'\n', b'').replace(b'\r', b'').decode('ascii', 'replace').upper()
    return fetch


def _init(fasta): global _FA; _FA = fai_reader(fasta)


def pmotif(u, per):
    """canonical primitive motif of a class consensus, written for periods below sat_min only (as route_segments.tsv of fork_route.py)"""
    return sizerule.canonical(u) if u and per < sizerule.limits('design')['sat_min'] else ''


SEV_KEYS = ('lag_ok', 'adj_ok', 'lag_unit', 'shuf_max', 'adj', 'adj_shuf_max', 'adj_shuf_med', 'exc_unit', 'period', 'mod', 'lag_why', 'adj_why', 'n') + tuple(f'{x}{mm}' for mm in MMS for x in ('lag_micro', 'exc_micro'))
SEV_KEYS += ('inv_ok', 'inv_why', 'inv', 'inv_shuf_max', 'inv_shuf_med', 'inv_share', 'inv_windows', 'inv_first', 'inv_first_id', 'inv_q', 'inv_first_window', 'exc_inv', 'T', 'T_null_max', 'self_rc', 'adj_m')      # FE9 (2026-11-29): the inverted reading of a segment


def work(task):
    """one array: class stretches, segments, tests. Everything returned is plain data; labels are assigned in the parent (BH needs all classes)."""
    sname, aid, copies, cons, reductions = task
    copies.sort(); chrom = copies[0][4]; lo = copies[0][0]; hi = max(c[1] for c in copies); has_strand = any(c[5] is not None for c in copies); has_strict = any(c[6] is not None for c in copies)
    seq = _FA(chrom, lo, hi); A = enc(seq) if seq else None
    S = [c[0] for c in copies]; E = [c[1] for c in copies]; cum = [0]
    for c in copies: cum.append(cum[-1] + c[1] - c[0])
    by = collections.defaultdict(list)
    for i, c in enumerate(copies): by[c[2]].append(i)
    ulen = {k: (len(cons.get(k, '')) or (copies[by[k][0]][1] - copies[by[k][0]][0]) or 1) for k in by}
    Sn = np.asarray(S, dtype=np.int64); En = np.asarray(E, dtype=np.int64); Un = np.asarray([ulen[c[2]] for c in copies], dtype=np.float64); order = sorted(by); kcode = {k: i for i, k in enumerate(order)}
    Kn = np.asarray([kcode[c[2]] for c in copies], dtype=np.int64)
    out = dict(set=sname, array_id=aid, classes=[], segs=[], pairs=[], parents=[], n_copies=len(copies))
    info = {}
    for k in sorted(set(by) | set(cons)):
        cs = cons.get(k, ''); idx = by.get(k, []); L = len(cs) or (copies[idx[0]][1] - copies[idx[0]][0] if idx else 0) or 1
        u = prim(cs) if cs else ''; per = len(u) or L
        c = dict(monomer_class=k, chrom=chrom, unit_bp=L, primitive_period_bp=per, primitive_motif=pmotif(u, per), has_consensus=bool(cs), n_copies=len(idx))
        if not idx:
            c.update(ev1=None, ev2=None, why='no copies of this class in step 03'); out['classes'].append(c); info[k] = (cs, L, None); continue
        segs = []
        for i in idx:
            s, e, idt = copies[i][0], copies[i][1], copies[i][3]
            if segs and s - segs[-1][1] <= L: g = segs[-1]; g[1] = max(g[1], e); g[2] += 1; g[3] += idt >= GOOD_ID; g[4] += e - s; g[5].append(i)
            else: segs.append([s, e, 1, int(idt >= GOOD_ID), e - s, [i]])
        good = sum(g[3] for g in segs); c.update(start0=S[idx[0]], end=max(E[i] for i in idx), n_good=good, copy_bp=sum(g[4] for g in segs), n_segments=len(segs),
                                                 mean_identity=sum(copies[i][3] for i in idx) / len(idx))
        own = max(segs, key=lambda g: (g[1] - g[0], g[2], -g[0])); st = (own[0], own[1], own[2]); src = 'own'
        okst = lambda n_, bp_: n_ >= STRETCH_MIN_COPIES and bp_ >= STRETCH_MIN_BP
        if not okst(own[2], own[1] - own[0]):
            blocks = []
            for i in idx:
                if blocks:
                    j = blocks[-1][3]; gap = S[i] - E[j]; tiled = cum[i] - cum[j + 1]
                    if gap <= L or (gap <= INTERLEAVE_MAX_UNITS * L and gap - tiled <= L): b = blocks[-1]; b[1] = max(b[1], E[i]); b[2] += 1; b[3] = i; continue
                blocks.append([S[i], E[i], 1, i])
            ib = max(blocks, key=lambda b: (b[1] - b[0], b[2], -b[0]))
            if okst(ib[2], ib[1] - ib[0]): st = (ib[0], ib[1], ib[2]); src = 'interleaved'
        c.update(stretch1=(src, st[0], st[1], st[2], st[2]))      # v1 stretch: type, start, end, copies of the class, copies counted for R4
        st2 = c['stretch1']
        if not okst(st[2], st[1] - st[0]):      # v2: the tandem run of sister classes the class sits in
            sis = np.flatnonzero((Un >= SISTER_RATIO[0] * L) & (Un <= SISTER_RATIO[1] * L))
            if len(sis) >= STRETCH_MIN_COPIES:
                brk = np.concatenate(([0], np.cumsum(Sn[sis[1:]] - En[sis[:-1]] > L))); mine = Kn[sis] == kcode[k]
                cnt = np.bincount(brk[mine], minlength=int(brk[-1]) + 1); rid = int(np.argmax(cnt)); ri = sis[brk == rid]      # the run with most copies of the class (first on ties)
                rs, re_ = int(Sn[ri[0]]), int(En[ri].max()); km = ri[Kn[ri] == kcode[k]]; centre = int(Sn[km[len(km) // 2]])
                s0 = rs if re_ - rs <= CAP else max(rs, min(centre - CAP // 2, re_ - CAP)); e0 = min(re_, s0 + CAP)
                if s0 > rs: s0 = int(Sn[ri[min(int(np.searchsorted(Sn[ri], s0)), len(ri) - 1)]]); e0 = min(re_, s0 + CAP)      # start on a copy boundary
                inw = ri[(Sn[ri] >= s0) & (En[ri] <= e0)]; nk = int((Kn[inw] == kcode[k]).sum())
                if okst(len(inw), e0 - s0) and nk >= 1:
                    st2 = ('array_run', s0, e0, nk, int(len(inw)))
                    # FE4, evidence level (c): the class consensus against the consensuses of the OTHER classes of the run window (its sister classes)
                    c['series'] = series_identity(cs, [(order[j], cons.get(order[j], '')) for j in sorted(set(Kn[inw].tolist())) if order[j] != k], (sname, aid, k))
        c['stretch2'] = st2
        inw_k = [i for i in idx if S[i] >= st2[1] and E[i] <= st2[2]]      # round 3: step-03 strands of the class copies of the stretch
        c['strand'] = strand_pattern([copies[i][5] for i in inw_k], [S[i] for i in inw_k]) if has_strand else ('uncertain', '', '', 0, '')
        # FE6: the same pattern under the strict rule (orientation margin >= ORIENT_STRICT_MARGIN and identity >= ORIENT_STRICT_ID), side by side; None = step 03 wrote no margin
        c['strand_strict'] = strand_pattern([copies[i][6] for i in inw_k], [S[i] for i in inw_k]) if has_strict else None; c['strand_copies'] = len(inw_k)
        if A is None:
            c.update(ev1=None, ev2=None, why=f'chromosome {chrom} is not in the FASTA index')
        else:
            c['ev1'] = evaluate(A[st[0] - lo:min(st[1], st[0] + CAP) - lo], cs, L, (sname, aid, k, st[0], st[1]), coord0=st[0])
            c['ev2'] = c['ev1'] if st2 is c['stretch1'] else evaluate(A[st2[1] - lo:min(st2[2], st2[1] + CAP) - lo], cs, L, (sname, aid, k, st2[1], st2[2]), coord0=st2[1])
        info[k] = (cs, L, c)
        tr_any = c['ev1'] is not None and any(t['has_tract'] and t['e_seq'] for t in c['ev1']['tr'].values())
        for g in segs:
            sev = None
            if A is not None and g[3] >= MINC and g[1] - g[0] >= STRETCH_MIN_BP:
                if src == 'own' and (g[0], g[1]) == (st[0], st[1]): sev = 'class'
                else:
                    e2 = evaluate(A[g[0] - lo:min(g[1], g[0] + CAP) - lo], cs, L, (sname, aid, k, g[0], g[1]), coord0=g[0], want_r1=False, want_module=tr_any, want_spectrum=False, want_inv=True)      # FE9: segments are read strand-aware too (the earlier keys are the same values)
                    sev = {x: e2.get(x) for x in SEV_KEYS}
            ssp = strand_pattern([copies[i][5] for i in g[5]], [S[i] for i in g[5]]) if has_strand else ('uncertain', '', '', 0, '')      # FE9: step-03 strands of the copies of the segment
            out['segs'].append((k, g[0], g[1], g[2], g[3], g[4], sev, ssp))
        out['classes'].append(c)
    # R1 part (b): 2-6x multiples of a shorter class of the same array
    if edlib is not None:
        ks = sorted((k for k in info if info[k][0] and info[k][2] is not None), key=lambda k: (info[k][1], k))
        for bi, kl in enumerate(ks):
            sl, Ll, _ = info[kl]
            if Ll < 2 * (MMS[0] + 1): continue
            dec = None
            for ksh in ks[:bi]:
                ss, Ls, _ = info[ksh]
                if Ls <= MMS[0] or Ls >= Ll: continue
                kk = int(round(Ll / Ls))
                if not (2 <= kk <= 6 and abs(kk * Ls - Ll) <= R1_LEN_TOL * Ll): continue
                v = circ_short(ss * kk, sl)
                if v < R1_FLOOR: continue
                if dec is None:
                    r2 = rgen('decoy_pair', sname, aid, kl); dec = [markov(sl.upper(), r2) for _ in range(R1_DECOYS)]
                thr = max(R1_FLOOR, max(circ_short(ss * kk, d) for d in dec))
                if v >= thr: out['pairs'].append((kl, ksh, kk, Ls, round(v, 2), round(thr, 2)))
    # step-03 reductions marked 'applied': the R1 test on the parent consensus, on the stretch of its first sub-unit class
    for r in reductions:
        subs = [t.split('>')[-1].strip() for t in r['subunit_classes'].split(',') if t.strip() and t.strip() != 'NA']
        hit = next((k for k in subs if k in info and info[k][2] is not None and info[k][2].get('ev2')), None)
        row = dict(parent_class=r['parent_class'], parent_unit_bp=len(r['parent_consensus']), step03_n_subunits=r['n_subunits'], step03_subunit_bp=r['subunit_bp'], step03_unit_label=r['unit_label'],
                   subunit_classes=','.join(subs), stretch_class=hit or '')
        if hit and A is not None:
            t2 = info[hit][2]['stretch2']; a = A[t2[1] - lo:min(t2[2], t2[1] + CAP) - lo]; row.update(stretch_start0=t2[1], stretch_end=t2[2], chrom=chrom)
            row['ev'] = evaluate(a, r['parent_consensus'].upper(), len(r['parent_consensus']), (sname, aid, 'parent', r['parent_class']), want_module=False, want_spectrum=False, want_inv=False)
        out['parents'].append(row)
    return out


def work_batch(kb):
    """one checkpoint unit: (batch key, [work(array) for each array of the batch])"""
    return kb[0], [work(t) for t in kb[1]]


# ---------------------------------------------------------------------------------------------------- main
def read_set(sname, d, limit):
    cons = collections.defaultdict(dict)
    for r in csv.DictReader(open(os.path.join(d, '03_array_consensus.tsv'), encoding='utf-8'), delimiter=TAB):
        if limit is None or r['array_id'] in limit: cons[r['array_id']][r['monomer_class']] = r['consensus_sequence'].upper()
    arrays = {}
    for r in csv.DictReader(open(os.path.join(d, '02_satellite_arrays.tsv'), encoding='utf-8'), delimiter=TAB):
        arrays[r['array_id']] = (r['chrom'], int(r['start_0based']), int(r['end']))
    copies = collections.defaultdict(list); n = 0
    with open(os.path.join(d, '03_monomer_copies.tsv'), encoding='utf-8') as fh:
        h = fh.readline().rstrip('\n').split(TAB); ix = {k: i for i, k in enumerate(h)}
        need = ['array_id', 'chrom', 'genomic_start_0based', 'genomic_end', 'monomer_class', 'best_alignment_identity']
        miss = [k for k in need if k not in ix]
        if miss: sys.exit(f'!! {d}/03_monomer_copies.tsv lacks columns {miss}')
        iA, iC, iS, iE, iK, iI = (ix[k] for k in need); iT, iU = ix.get('strand', -1), ix.get('strand_status', -1); iM = ix.get('orientation_margin', -1); cut = max(iA, iC, iS, iE, iK, iI, iT, iU, iM) + 1
        SC = {('+', 'resolved'): 1, ('-', 'resolved'): -1}      # strand code of a copy: +1 / -1 when step 03 resolved its orientation (orientation margin at or above its ORIENT_MARGIN, class not palindromic), else 0; None = no strand columns
        for line in fh:
            f = line.rstrip('\n').split(TAB, cut)
            if limit is not None and f[iA] not in limit: continue
            try: idt = float(f[iI])
            except ValueError: idt = 0.0
            code = SC.get((f[iT], f[iU]), 0) if iT >= 0 and iU >= 0 else None; strict = None
            if code is not None and iM >= 0:      # FE6: the strict reading = the step-03 strand kept only at margin >= ORIENT_STRICT_MARGIN and identity >= ORIENT_STRICT_ID (0 = not confident; None = no margin column)
                try: strict = code if float(f[iM]) >= ORIENT_STRICT_MARGIN and idt >= ORIENT_STRICT_ID else 0
                except ValueError: strict = 0
            copies[f[iA]].append((int(f[iS]), int(f[iE]), sys.intern(f[iK]), idt, sys.intern(f[iC]), code, strict)); n += 1
    red = collections.defaultdict(list); p = os.path.join(d, '03_unit_reduction.tsv')
    if os.path.exists(p):
        for r in csv.DictReader(open(p, encoding='utf-8'), delimiter=TAB):
            if r.get('decision') == 'applied' and r.get('parent_consensus') and (limit is None or r['array_id'] in limit): red[r['array_id']].append(r)
    return cons, arrays, copies, red, n, os.path.exists(p)


def write(path, cols, rows):
    with open(path, 'w', encoding='utf-8', newline='\n') as fh:
        fh.write(TAB.join(cols) + '\n')
        for r in rows: fh.write(TAB.join('' if r.get(c) is None else str(r.get(c, '')) for c in cols) + '\n')


def peak_mb():
    """peak working set of this process in MB (Windows: psapi; elsewhere: resource); '' when it cannot be read"""
    try:
        if os.name == 'nt':
            import ctypes
            from ctypes import wintypes
            class PMC(ctypes.Structure):
                _fields_ = [('cb', wintypes.DWORD), ('PageFaultCount', wintypes.DWORD)] + [(n_, ctypes.c_size_t) for n_ in ('PeakWorkingSetSize', 'WorkingSetSize', 'QuotaPeakPagedPoolUsage', 'QuotaPagedPoolUsage',
                                                                                                                       'QuotaPeakNonPagedPoolUsage', 'QuotaNonPagedPoolUsage', 'PagefileUsage', 'PeakPagefileUsage')]
            pmc = PMC(); pmc.cb = ctypes.sizeof(PMC); k32 = ctypes.WinDLL('kernel32'); k32.GetCurrentProcess.restype = wintypes.HANDLE
            ps = ctypes.WinDLL('psapi'); ps.GetProcessMemoryInfo.argtypes = [wintypes.HANDLE, ctypes.POINTER(PMC), wintypes.DWORD]
            return int(pmc.PeakWorkingSetSize / 1e6) if ps.GetProcessMemoryInfo(k32.GetCurrentProcess(), ctypes.byref(pmc), pmc.cb) else ''
        import resource
        return int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024)
    except Exception: return ''


def spectrum_relation(ev, L):
    """where the best period of the whole lag spectrum lies relative to the +-6 % window around the unit"""
    if not ev.get('lag_ok') or 'best_period' not in ev: return 'untestable'
    b = ev['best_period']; near = lambda x: abs(b - x) <= max(1, DET_TOL * x)
    if near(L): return 'within_window'
    if any(near(k * L) for k in R1_K): return 'multiple_of_unit'
    if b <= MMS[-1]: return 'motif_range'
    if any(near(L / k) for k in R1_K): return 'submultiple_of_unit'
    if L > ev['spectrum_top']: return 'unit_beyond_spectrum_range'
    return 'outside_window'


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--genome', required=True); ap.add_argument('--set', action='append', required=True, help='name=<pristine step-03 folder>')
    ap.add_argument('--fasta', required=True); ap.add_argument('--dest', required=True)
    ap.add_argument('--baseline-classes', default='', help='OPTIONAL REGRESSION REPORT only (decision FE3; author rule 2026-11-29: nothing may depend on the ids of an older run): classes_families.tsv of an '
                    'older definitions run (array_id, monomer_class, set, family), usable only when its array ids are those of THIS run. Absent or not given: the report is skipped and said so')
    ap.add_argument('--pos-families', default='', help='regression report: comma list of baseline families expected monomer_satellite (POS-baseline-monomer)')
    ap.add_argument('--neg-family-regex', default='', help='regression report: baseline families expected motif_tract or compound_module, by NAME (validation_set NEG-baseline-motif-name-regex). '
                    f'Default: none (FE3: a family name is not a validated negative; the default before 2026-11-29 was {NEG_REGEX_BEFORE_FE3})')
    ap.add_argument('--neg-classes', default='', help='FE3: curated list of independently characterised primitive-motif classes expected motif_tract or compound_module (validation_set NEG-curated-motif). '
                    'TSV with a header: chrom, start0, end (a class is matched when >= 90 %% of its span lies in the interval) and / or array_id, monomer_class (ids of THIS run); optional set, note')
    ap.add_argument('--workers', type=int, default=4); ap.add_argument('--limit-arrays', default='', help='file with one array id per line (tests)')
    ap.add_argument('--controls-cache', default='', help='pickle of the synthetic controls: written when absent, read when present (same code version only; saves the control time of a second genome)')
    ap.add_argument('--batch-arrays', type=int, default=BATCH_ARRAYS, help=f'arrays per checkpoint unit (also closed at {BATCH_COPIES} copies)')
    checkpoint.add_args(ap)
    a = ap.parse_args(); G = a.genome; t0 = time.time(); os.makedirs(a.dest, exist_ok=True)
    act = sizerule.active(); oth = [r for r in sizerule.RULES if r != act][0]; mmA = MM[act]
    limit = {l.strip() for l in open(a.limit_arrays, encoding='utf-8') if l.strip()} if a.limit_arrays else None
    pool = Pool(a.workers, initializer=_init, initargs=(a.fasta,)) if a.workers > 1 else None
    # ---- checkpoint fingerprints: code, seed, settings and inputs; a checkpoint written under other values is set aside, never mixed in
    here = os.path.dirname(os.path.abspath(__file__))
    code_md5 = {f: checkpoint.md5_of(os.path.join(here, f)) for f in ('fork_evidence.py', 'module_test.py', 'sizerule.py', 'fork_route.py', 'evidence_status.py')}
    p_ctl = dict(code=code_md5, seed=SEED, edlib=edlib is not None, n_windows_keep=N_WINDOWS_KEEP)
    def fp(p, big=False): return (checkpoint.stat_of(p) if big else checkpoint.md5_of(p)) if os.path.exists(p) else 'absent'
    p_arr = dict(p_ctl, genome=G, fasta=fp(a.fasta, True), fai=fp(a.fasta + '.fai'), limit=fp(a.limit_arrays) if a.limit_arrays else '', batch=(a.batch_arrays, BATCH_COPIES),
                 sets={s: {f: fp(os.path.join(s.split('=', 1)[1], f), f == '03_monomer_copies.tsv') for f in ('03_monomer_copies.tsv', '03_array_consensus.tsv', '02_satellite_arrays.tsv', '03_unit_reduction.tsv')}
                       for s in sorted(a.set)})
    imap = (lambda f, xs: pool.imap_unordered(f, xs, chunksize=1)) if pool else map
    if a.controls_cache and os.path.exists(a.controls_cache):      # the synthetic controls do not depend on the genome: a cache of an earlier run of THIS code version gives the same tables
        with open(a.controls_cache, 'rb') as fh: thr, crow, csum = pickle.load(fh)
        for v in thr: THR[v].update(thr[v])
        ctl_state = 'read from the controls cache ' + a.controls_cache.replace('\\', '/')
    else:
        cpc = Units(a.dest, 'controls', p_ctl, fresh=a.fresh); resumed = len(cpc)
        crow, csum = run_controls((lambda f, xs: pool.map(f, xs, chunksize=1)) if pool else map, cp=cpc, imap=imap); cpc.finish()
        ctl_state = 'computed in this run' + (f' (resumed: {resumed} of {len(cpc)} checkpoint units read from an earlier, interrupted run)' if resumed else '')
        if a.controls_cache:
            with open(a.controls_cache, 'wb') as fh: pickle.dump((THR, crow, csum), fh)
    print(f'{G}: controls done ({time.time() - t0:.0f} s); fixedlag delta ' + ', '.join(f'1-{mm} bp = {THR[1][mm][0]:.4f}' for mm in MMS) + '; adjacent_copy delta '
          + ', '.join(f'1-{mm} bp = {THR[2][mm][0]:.4f} (floor {THR[2][mm][1]:.4f})' for mm in MMS), flush=True)
    tasks = []; n_in = 0; arrays_no_copies = []; has_red = False
    for spec in sorted(a.set):
        sname, d = spec.split('=', 1); cons, arrays, copies, red, n, hr = read_set(sname, d, limit); n_in += n; has_red |= hr
        for aid in sorted(set(copies) | set(cons)):
            if aid in copies: tasks.append((sname, aid, copies[aid], cons.get(aid, {}), red.get(aid, [])))
            else: arrays_no_copies.append((sname, aid, cons[aid], arrays.get(aid, ('', 0, 0))))
    print(f'{G}: {n_in} copies in {len(tasks)} arrays read ({time.time() - t0:.0f} s)', flush=True)
    n_tasks = len(tasks); del copies, cons
    # ---- array batches = checkpoint units: consecutive arrays in (set, array id) order; each finished batch is saved at once by the parent
    tasks.sort(key=lambda t: (t[0], t[1])); batches = []; cur = []; nc = 0
    for t in tasks:
        cur.append(t); nc += len(t[2])
        if nc >= BATCH_COPIES or len(cur) >= a.batch_arrays: batches.append(cur); cur = []; nc = 0
    if cur: batches.append(cur)
    del tasks, cur
    cpa = Units(a.dest, 'arrays', p_arr, fresh=a.fresh); res = []; todo = []
    for i, b in enumerate(batches):
        k = f'b{i:05d}|{b[0][0]}|{b[0][1]}'
        if cpa.done(k): res.extend(cpa.take(k))
        else: todo.append((k, b))
    n_batches = len(batches); n_resumed = n_batches - len(todo); del batches
    todo.sort(key=lambda kb: sum(len(t[2]) for t in kb[1]))
    def feed():      # largest batches first; a batch leaves the parent's memory when it is sent
        while todo: yield todo.pop()
    if not pool: _init(a.fasta)
    for k, outs in imap(work_batch, feed()):
        cpa.put(k, outs); res.extend(outs)
    if pool: pool.close(); pool.join()
    res.sort(key=lambda r: (r['set'], r['array_id']))
    print(f'{G}: tests done ({time.time() - t0:.0f} s); {n_batches} array batches, {n_resumed} read from the checkpoint', flush=True)
    # ---- FE3 (2026-11-29): the baseline class table is an OPTIONAL regression report (ids of an older run); absent = skipped and said
    base = {}; base_state = 'not given'
    if a.baseline_classes:
        if os.path.exists(a.baseline_classes):
            for r in csv.DictReader(open(a.baseline_classes, encoding='utf-8'), delimiter=TAB): base[(r.get('set', ''), r['array_id'], r['monomer_class'])] = r['family']
            base_state = f'read ({len(base)} classes)'
        else: base_state = 'named but absent: ' + a.baseline_classes.replace('\\', '/'); print(f'{G}: --baseline-classes {a.baseline_classes} is absent: the regression report against the older table is skipped', flush=True)
    posf = {x for x in a.pos_families.split(',') if x}; negre = re.compile(a.neg_family_regex) if a.neg_family_regex else None
    cur_ids = {}; cur_iv = collections.defaultdict(list); cur_state = 'not given'      # --neg-classes: curated primitive-motif classes, by ids of this run and / or by coordinates
    if a.neg_classes:
        if os.path.exists(a.neg_classes):
            nrow = 0
            with open(a.neg_classes, encoding='utf-8') as fh:
                for r in csv.DictReader((l for l in fh if not l.startswith('#')), delimiter=TAB):
                    nrow += 1; note = r.get('note', '') or ''
                    if r.get('array_id') and r.get('monomer_class'): cur_ids[(r.get('set', '') or '', r['array_id'], r['monomer_class'])] = note
                    if r.get('chrom') and r.get('start0') not in (None, '') and r.get('end') not in (None, ''): cur_iv[r['chrom']].append((int(r['start0']), int(r['end']), note))
            cur_state = f'read ({nrow} rows)'
        else: cur_state = 'named but absent: ' + a.neg_classes.replace('\\', '/'); print(f'{G}: --neg-classes {a.neg_classes} is absent: validation set NEG-curated-motif is skipped', flush=True)
    def curated(c):
        """is a class in the curated NEG- list? (yes, note) by its ids, or when >= CURATED_MIN_INSIDE of its span lies in a listed interval"""
        for key in ((c['set'], c['array_id'], c['monomer_class']), ('', c['array_id'], c['monomer_class'])):
            if key in cur_ids: return True, cur_ids[key]
        s0, e0 = c.get('start0'), c.get('end')
        if s0 is None or e0 is None or e0 <= s0: return False, ''
        for x, y, note in cur_iv.get(c.get('chrom', ''), ()):
            if min(e0, y) - max(s0, x) >= CURATED_MIN_INSIDE * (e0 - s0): return True, note
        return False, ''
    # ---- per-cell validation of the planted controls (author rule 2026-11-29), for the micro motif range of the active size rule
    srows = strand_controls(); CELLS = control_cells(crow, f'1-{mmA}') + strand_cells(srows); VAL = validate_checks(CELLS)
    for chk in CHECKS: print(f'{G}: check {chk}: {VAL[chk]["validation"]} ({VAL[chk]["text"]})', flush=True)
    C = []
    for r in res:
        for c in r['classes']: c['set'] = r['set']; c['array_id'] = r['array_id']; C.append(c)
    for sname, aid, cons, (ch, s0, e0) in arrays_no_copies:
        for k in sorted(cons):
            u = prim(cons[k]) if cons[k] else ''
            C.append(dict(set=sname, array_id=aid, monomer_class=k, chrom=ch, unit_bp=len(cons[k]) or 1, primitive_period_bp=len(u) or len(cons[k]) or 1, primitive_motif=pmotif(u, len(u) or len(cons[k]) or 1),
                          has_consensus=bool(cons[k]), n_copies=0, ev1=None, ev2=None, why='no copies of this array in step 03'))
    C.sort(key=lambda c: (c['set'], c['array_id'], c['monomer_class']))
    EVK = {1: 'ev1', 2: 'ev2', 3: 'ev2'}; STK = {1: 'stretch1', 2: 'stretch2', 3: 'stretch2'}      # 3 = the strand-aware reading of the v2 stretch
    # ---- BH within genome: one family per version and micro motif range for the class module tests, one for the segment tests
    def bh_assign(mods, key):
        seen = set(); u = []
        for m in mods:
            if id(m) not in seen: seen.add(id(m)); u.append(m)
        if u:
            for m, q in zip(u, module_test.bh([m['P'] for m in u])): m.setdefault('q', {})[key] = float(q)
    tested = lambda m: m is not None and m['state'] == 'tested'
    for mm in MMS:
        for v in VERS: bh_assign([c[EVK[v]]['mod'][mm] for c in C if c.get(EVK[v]) and tested(c[EVK[v]]['mod'].get(mm))], (v, mm))
        bh_assign([s[6]['mod'][mm] for r in res for s in sorted(r['segs'], key=lambda x: (x[1], x[2], x[0])) if isinstance(s[6], dict) and s[6]['mod'] and tested(s[6]['mod'].get(mm))], ('seg', mm))
    def mstate(m, key): return mod_call(m, m.get('q', {}).get(key)) if tested(m) else mod_call(m, None)
    for mm in MMS:      # 2026-11-29: the BH family of the min-gap reading (class module tests of the v2 stretch), its own key: the q values of record are not touched
        seen_ = set(); u_ = []
        for c in C:
            m_ = c['ev2']['mod'].get(mm) if c.get('ev2') else None
            if tested(m_) and m_.get('Pg') is not None and id(m_) not in seen_: seen_.add(id(m_)); u_.append(m_)
        for m_, q_ in zip(u_, module_test.bh([m_['Pg'] for m_ in u_]) if u_ else []): m_.setdefault('q', {})[('mingap', mm)] = float(q_)
    # ---- labels: per array, classes in ascending unit length (R1 part b reads the labels of the shorter classes)
    byarr = collections.defaultdict(list)
    for c in C: byarr[(c['set'], c['array_id'])].append(c)
    pairs = collections.defaultdict(list)
    for r in res:
        for kl, ksh, kk, Ls, v, thr in r['pairs']: pairs[(r['set'], r['array_id'], kl)].append((ksh, kk, Ls, v, thr))
    reduced = {}
    for r in res:
        for p in r['parents']:
            for k in p['subunit_classes'].split(','):
                if k: reduced.setdefault((r['set'], r['array_id'], k), p)
    def r4_of(c, v):
        typ, s0, e0, nk, nall = c[STK[v]]; why = []
        if c['n_good'] < MINC: why.append(f'{c["n_good"]} copies at >= {GOOD_ID:.0f} % (< {MINC})')
        if e0 - s0 < STRETCH_MIN_BP or nall < STRETCH_MIN_COPIES: why.append(f'longest stretch {e0 - s0} bp with {nall} copies (< {STRETCH_MIN_BP} bp or < {STRETCH_MIN_COPIES} copies)')
        return (not why, '; '.join(why))
    UNT = dict(R1='untestable', R2='untestable', R3='untestable', R4='untestable', module='untestable', hier='unresolved', status='none', status_source='', sub=None)
    for key in sorted(byarr):
        cl = sorted(byarr[key], key=lambda c: (c['unit_bp'], c['monomer_class'])); lab = collections.defaultdict(dict)
        for c in cl:
            c['dec'] = {}
            for v in VERS + (3,):
                ev = c.get(EVK[v])
                for rule in MM:
                    if ev is None: c['dec'][(v, rule)] = dict(UNT, label='unresolved', reason='untestable: ' + c['why']); continue
                    mm = MM[rule]; m = ev['mod'].get(mm); r1b = None
                    for ksh, kk, Ls, idn, thr in sorted(pairs.get((*key, c['monomer_class']), []), key=lambda x: (-x[3], x[0])):
                        if Ls > mm and lab[(v, rule)].get(ksh) == 'monomer_satellite':
                            lv = ev.get('lag_div', {}).get(kk, (0, None))[1]
                            st = 'supported_monomer_reduction' if ev['lag_ok'] and lv is not None and lv >= ev['lag_unit'] - THR[1][mm][0] else 'ambiguous_keep_parent'
                            r1b = (f'unit = {kk} x class {ksh} ({Ls} bp) of the same array, labelled monomer_satellite (identity {idn:.1f} >= {thr:.1f})', st, ksh, kk, idn); break
                    o = decide(c['unit_bp'], ev, rule, v, r4_of(c, v), r1b, mstate(m, (min(v, 2), mm)))
                    o['r1b'] = r1b; c['dec'][(v, rule)] = o; lab[(v, rule)][c['monomer_class']] = o['label']
                    if reduced.get((*key, c['monomer_class'])) and o['label'] == 'monomer_satellite': o['status'] = 'supported_monomer_reduction'; o['status_source'] = 'step03_unit_reduction'
    # ---- class table
    def bins(c): return sizerule.unit_class(c['primitive_period_bp'], 'legacy_v49'), sizerule.unit_class(c['primitive_period_bp'], 'design')
    def lane(c): return 'satDNA' if sizerule.unit_class(c['primitive_period_bp'], act) == 'satellite' else 'small_repeat'
    crows = []
    for c in C:
        ev = c.get('ev2'); e1 = c.get('ev1'); d = c['dec'][(2, act)]; d2 = c['dec'][(2, oth)]; f = c['dec'][(1, act)]; f2 = c['dec'][(1, oth)]; b = bins(c)
        r = dict(genome=G, set=c['set'], array_id=c['array_id'], monomer_class=c['monomer_class'], chrom=c.get('chrom', ''), start0=c.get('start0', ''), end=c.get('end', ''),
                 unit_bp=c['unit_bp'] if c['has_consensus'] or c['n_copies'] else '', unit_bp_source='consensus' if c['has_consensus'] else 'first copy (no consensus row)',
                 primitive_period_bp=c['primitive_period_bp'], primitive_motif=c['primitive_motif'], size_bin_legacy_v49=b[0], size_bin_design=b[1],
                 n_copies=c['n_copies'], n_copies_identity_ge80=c.get('n_good', 0), copy_bp=c.get('copy_bp', 0), mean_copy_identity=f'{c["mean_identity"]:.2f}' if 'mean_identity' in c else '',
                 n_segments=c.get('n_segments', 0), size_rule_active=act, tests_version='v2 adjacent_copy (columns _fixedlag = v1)', evidence_label=d['label'], label_reason=d['reason'], hierarchy_v2_label=d['hier'],
                 decision_status=d['status'], decision_status_source=d['status_source'], test_R1_distinct=d['R1'], test_R2_periodic=d['R2'], test_R3_motif_explained=d['R3'], test_R4_support=d['R4'], test_module=d['module'],
                 evidence_label_fixedlag=f['label'], label_reason_fixedlag=f['reason'], hierarchy_v2_label_fixedlag=f['hier'], decision_status_fixedlag=f['status'], test_R1_distinct_fixedlag=f['R1'],
                 test_R2_periodic_fixedlag=f['R2'], test_R3_motif_explained_fixedlag=f['R3'], test_R4_support_fixedlag=f['R4'], e_part_present='no', module_test_result='not_applicable')
        r[f'evidence_label_{oth}'] = d2['label']; r[f'label_reason_{oth}'] = d2['reason'] if d2['label'] != d['label'] else ''; r[f'evidence_label_{oth}_fixedlag'] = f2['label']
        fam = base.get((c['set'], c['array_id'], c['monomer_class']), base.get(('', c['array_id'], c['monomer_class']), '')); r['baseline_family'] = fam
        red = reduced.get((c['set'], c['array_id'], c['monomer_class']))
        if red: r.update(step03_reduction_parent_class=red['parent_class'], step03_reduction_parent_unit_bp=red['parent_unit_bp'])
        strict = d['label']
        if c['n_copies']:
            t2 = c['stretch2']; t1 = c['stretch1']
            r.update(stretch_type=t2[0], stretch_start0=t2[1], stretch_end=t2[2], stretch_bp=t2[2] - t2[1], stretch_class_copies=t2[3], stretch_copies_all_classes=t2[4],
                     stretch_source_fixedlag=t1[0], stretch_start0_fixedlag=t1[1], stretch_end_fixedlag=t1[2], stretch_class_copies_fixedlag=t1[3])
            if t2[0] != 'own' and d['label'] == 'monomer_satellite': strict = 'unresolved'
        r['evidence_label_own_stretch_only'] = strict; r['evidence_label_if_compound_tested_before_R3'] = d['label']
        un = []
        if ev is None: un.append(c['why']); r.update(e_part_present='untestable', module_test_result='untestable: ' + c['why'])
        else:
            r['stretch_bp_read'] = ev['n']
            if ev['tr'][mmA]['candidate'] and d['R3'] == 'explained':
                r['evidence_label_if_compound_tested_before_R3'] = decide(c['unit_bp'], ev, act, 2, r4_of(c, 2), d.get('r1b'), mstate(ev['mod'].get(mmA), (2, mmA)), compound_first=True)['label']
            for rule in MM:
                tr = ev['tr'][MM[rule]]; sfx = f'_1to{MM[rule]}'
                r['consensus_motif' + sfx] = tr['motif']; r['consensus_motif_tract_share' + sfx] = tr['share'] if tr['has_tract'] else 0.0
                r['consensus_minimal_period_bp' + sfx] = tr['min_period'] if tr['pure'] else ''; r['compound_candidate' + sfx] = 'yes' if tr['candidate'] and not tr['pure'] else 'no'
            tr = ev['tr'][mmA]; m = ev['mod'].get(mmA)
            r.update(tract_motif=tr['motif'], motif_tract_share_of_unit=tr['share'] if tr['has_tract'] else 0.0, e_part_present='yes' if tr['e_seq'] and tr['has_tract'] else 'no',
                     e_part_seq=tr['e_seq'] if tr['has_tract'] else '', e_part_bp=(len(tr['e_seq']) or '') if tr['has_tract'] else '', e_parts_in_consensus=tr['n_e_parts'], e_probe=tr['probe'] if tr['has_tract'] else '',
                     module_test_result=mod_result(m, m.get('q', {}).get((2, mmA)) if m else None))
            if ev['lag_ok']:
                r.update(lag_identity_micro_1to6=f4(ev.get('lag_micro6')), lag_identity_micro_1to9=f4(ev.get('lag_micro9')), lag_identity_1to9bp=','.join(f'{x:.3f}' for x in ev['lag_1to9']),
                         lag_identity_unit_div2to6=';'.join(f'L/{k}={p}bp:{v:.3f}' for k, (p, v) in sorted(ev['lag_div'].items())), lag_identity_2x_unit=f4(ev['lag_2x']) if ev['lag_2x'] is not None else 'untestable',
                         stretch_best_period_bp=ev['best_period'], stretch_best_period_lag_identity=f4(ev['best_period_lag']), spectrum_period_relation=spectrum_relation(ev, c['unit_bp']),
                         dinucleotide_entropy_bits=f4(ev['entropy']) if ev['entropy'] is not None else 'untestable')
                if ev['lag_2x'] is None: un.append('lag at 2 x unit: stretch too short')
            else: r['spectrum_period_relation'] = 'untestable'
            if ev.get('adj_ok'):
                r.update(adjacent_copy_identity=f4(ev['adj']), adjacent_copy_windows=ev['adj_windows'], adjacent_copy_window_bp=ev['adj_q'], periodicity_excess_unit=f4(ev['exc_unit']),
                         periodicity_excess_motif_1to6=f4(ev.get('exc_micro6')), periodicity_excess_motif_1to9=f4(ev.get('exc_micro9')), excess_unit_minus_motif_1to6=f4(ev['exc_unit'] - ev['exc_micro6']) if 'exc_micro6' in ev else '',
                         excess_unit_minus_motif_1to9=f4(ev['exc_unit'] - ev['exc_micro9']) if 'exc_micro9' in ev else '', stretch_period_bp='' if ev['period'] is None else f'{ev["period"]:.1f}',
                         period_minus_unit_bp='' if ev['period'] is None else f'{ev["period"] - c["unit_bp"]:.1f}')
                r['NEG-shuffled_max_adjacent_copy_identity'] = f4(ev['adj_shuf_max']); r['NEG-shuffled_median_adjacent_copy_identity'] = f4(ev['adj_shuf_med'])
                np_ = neg_pass(ev, mmA, 2); r['NEG-shuffled_R2_R3_pass'] = int(np_); r['NEG-shuffled_full_rule_pass'] = int(np_ and d['R1'] == 'pass' and d['R4'] == 'pass')
            else: un.append('R2, R3 (adjacent copy): ' + ev.get('adj_why', ''))
            if 'r1_untestable' in ev: un.append('R1: ' + ev['r1_untestable'])
            sub = d['sub']
            if sub: r.update(submultiple_k=sub['k'], submultiple_period_bp=sub['p'], submultiple_consensus_self_identity=sub['cid'], submultiple_identity_threshold=sub['thr'],
                             submultiple_adjacent_identity=f4(sub['val']), submultiple_status=sub['status'])
            if d.get('r1b'): r.update(same_array_shorter_class=d['r1b'][2], same_array_shorter_class_k=d['r1b'][3], same_array_shorter_class_identity=d['r1b'][4])
            if tested(m):
                r.update(e_occurrences_in_stretch=m['n'], e_strand_in_stretch=m['strand'], module_period_bp=f'{m["M"]:.1f}', module_regularity_S=f4(m['S']), module_q_BH=f4(m.get('q', {}).get((2, mmA))),
                         module_shift_robust_share=f4(m['rob']))
                r['module_P_NEG-uniform'] = f4(m['Pu']); r['module_P_NEG-phase'] = f4(m['Pp']); r['module_P'] = f4(m['P'])
            elif m is not None: r['e_occurrences_in_stretch'] = m['n']; un.append('module: ' + m['why'])
        if e1 is not None and e1['lag_ok']:
            r.update(lag_identity_unit_fixedlag=f4(e1['lag_unit']), lag_unit_minus_micro_1to6_fixedlag=f4(e1['lag_unit'] - e1['lag_micro6']) if 'lag_micro6' in e1 else '',
                     lag_unit_minus_micro_1to9_fixedlag=f4(e1['lag_unit'] - e1['lag_micro9']) if 'lag_micro9' in e1 else '')
            r['NEG-shuffled_max_lag_unit_fixedlag'] = f4(e1['shuf_max']); r['NEG-shuffled_median_lag_unit_fixedlag'] = f4(e1['shuf_median'])
            np_ = neg_pass(e1, mmA, 1); r['NEG-shuffled_R2_R3_pass_fixedlag'] = int(np_); r['NEG-shuffled_full_rule_pass_fixedlag'] = int(np_ and f['R1'] == 'pass' and f['R4'] == 'pass')
        elif e1 is not None: un.append('R2, R3 (fixed lag): ' + e1.get('lag_why', ''))
        r['untestable_reasons'] = '; '.join(un)
        # ---- round 3: added columns only (orientation of the periodicity, step-03 strand pattern, strand-aware label)
        d3 = c['dec'][(3, act)]; r.update(evidence_label_strand_aware=d3['label'], label_reason_strand_aware=d3['reason'] if d3['label'] != d['label'] or d3['reason'] != d['reason'] else 'as evidence_label',
                                          test_R2_periodic_strand_aware=d3['R2'], test_R3_motif_explained_strand_aware=d3['R3'])
        if ev is None: r.update(periodicity_orientation='untestable', adjacent_identity_inverted='untestable', unit_self_revcomp='untestable', stretch_strand_pattern='untestable', inverted_untestable_reason=c['why'])
        else:
            ori, itest = orientation(ev); sr = ev.get('self_rc', (None, 'untestable')); sp = c.get('strand', ('uncertain', '', '', 0))
            r.update(periodicity_orientation=ori, adjacent_identity_inverted=f4(ev['inv']) if itest else 'untestable', inverted_untestable_reason='' if itest else ev.get('inv_why', ev.get('adj_why', '')),
                     inverted_window_share=f4(ev['inv_share']) if itest else '', inverted_windows=ev['inv_windows'] if itest else '', periodicity_excess_inverted=f4(ev['exc_inv']) if itest else '',
                     strand_aware_excess=f4(ev['T']) if itest else '', inversion_point_estimate=inversion_point(ev),
                     unit_self_revcomp=sr[1], unit_self_revcomp_identity='' if sr[0] is None else f'{sr[0]:.1f}', stretch_strand_pattern=sp[0], reverse_copy_share=f4(sp[1]) if sp[1] != '' else '',
                     strand_flip_position=sp[2], strand_confident_copies=sp[3])
            if itest:
                r['NEG-shuffled_max_adjacent_identity_inverted'] = f4(ev['inv_shuf_max']); r['NEG-shuffled_median_adjacent_identity_inverted'] = f4(ev['inv_shuf_med']); r['NEG-shuffled_max_strand_aware_excess'] = f4(ev['T_null_max'])
                np_ = neg_pass(ev, mmA, 3); r['NEG-shuffled_R2_R3_pass_strand_aware'] = int(np_)
        # ---- decisions FE1-FE8 (2026-11-29): ADDED columns only; nothing below is read by evidence_label or by any other stage
        NOTE_T = 'candidate orientation transition (orientation-domain boundary); report only; not a validated genomic inversion'
        r['strand_aware_discordant'] = 'yes' if d3['label'] != d['label'] else 'no'; r['strand_aware_discordance'] = f"{d['label']} -> {d3['label']}" if d3['label'] != d['label'] else ''      # FE7
        typ = c['stretch2'][0] if c['n_copies'] else ''; sr = c.get('series'); ng = c.get('n_good', 0)
        r.update(evidence_level_array_organisation=f"R2 {d['R2']} on the {typ} stretch" if typ else 'untestable', evidence_level_class_homology=f"{'pass' if ng >= MINC else 'fail'} ({ng} copies of the class at >= {GOOD_ID:.0f} %)",      # FE4: three levels apart
                 evidence_level_series_membership=sr['support'] if sr else 'not_measured (the class is tested on its own or interleaved stretch)' if typ else 'untestable')
        if sr: r.update(array_run_sister_classes=sr['n'], array_run_best_sister_class=sr['best'], array_run_sister_identity='' if sr['identity'] is None else sr['identity'], array_run_sister_identity_threshold='' if sr['threshold'] is None else sr['threshold'],
                        array_run_series_support=sr['support'])
        v4 = VAL['FE4_array_run_series']['validation']
        if typ != 'array_run': r.update(array_run_status='NOT_TESTED', array_run_status_reason='the class is not tested on an array run' if typ else c.get('why', ''))
        elif not sr or sr['support'] == 'untestable': r.update(array_run_status='NOT_TESTED', array_run_status_reason='no sister class with a consensus in the run window, or edlib absent')
        else:
            ok = d['label'] == 'monomer_satellite' and sr['support'] == 'yes'
            r.update(array_run_status=ES.status(True, ok, v4, cell_power(CELLS, 'FE4_array_run_series', lambda x: True)),
                     array_run_status_reason=f"label {d['label']} on the array run; identity to sister class {sr['best']} {sr['identity']} against threshold {sr['threshold']}: series support {sr['support']}; check FE4_array_run_series {v4}"
                     + ('' if ok else '; the context label and the copies are kept, the placing in the monomer series of the run is not supported'))
        sp = c.get('strand', ('uncertain', '', '', 0, '')); ss = c.get('strand_strict'); nst = c.get('strand_copies', 0)      # FE6: both strand readings, and how many copies are not confident
        r.update(strand_class_copies_in_stretch=nst if c['n_copies'] else '', strand_ambiguous_copies=nst - sp[3] if c['n_copies'] and ev is not None else '',
                 strand_reading_rules=f'step 03: margin >= {STEP03_ORIENT_MARGIN:g}, class not palindromic | strict: margin >= {ORIENT_STRICT_MARGIN:g} and identity >= {ORIENT_STRICT_ID:g} %')
        if ss is None: r.update(stretch_strand_pattern_strict='untestable', strand_strict_untestable_reason='03_monomer_copies.tsv has no orientation_margin column' if c['n_copies'] else c.get('why', ''))
        else: r.update(stretch_strand_pattern_strict=ss[0], reverse_copy_share_strict=f4(ss[1]) if ss[1] != '' else '', strand_flip_position_strict=ss[2], strand_confident_copies_strict=ss[3], strand_ambiguous_copies_strict=nst - ss[3])
        v6 = VAL['FE6_copy_strand_margin3']['validation']; v8 = VAL['FE8_transition_estimate']['validation']
        if ev is None:
            for k_ in ('module_support', 'compound_rescue', 'r1_rescue', 'inversion_point', 'strand_flip'): r[k_ + '_status'] = 'NOT_TESTED'; r[k_ + '_reason'] = c['why']
            r.update(compound_screen='untestable', compound_candidate_strict_0p85='untestable')
        else:
            tr = ev['tr'][mmA]; m = ev['mod'].get(mmA); mres = r['module_test_result'].split(':')[0]; scr = screen_of(tr); mp = tr['min_period']
            # FE1: the module test as its own evidence field
            v1 = VAL['FE1_module_test']['validation']
            mres0 = mres; qg = m.get('q', {}).get(('mingap', mmA)) if m else None; mres = mod_result_mingap(m, qg).split(':')[0]; mono_r = monomer_reading(d)
            if tested(m) and m.get('Pg') is not None:
                r['module_P_NEG-mingap'] = f4(m['Pm']); r['module_q_BH_mingap'] = f4(qg); r['module_shift_robust_share_mingap'] = f4(m['robg']); r['module_min_gap_bp'] = f'{m["gmin"]:.0f}'
            r['module_test_result_mingap'] = mod_result_mingap(m, qg)
            if not tested(m): r.update(module_support_status='NOT_TESTED', module_support_reason=r['module_test_result'] if m is not None else 'no motif tract with an E part in the consensus')
            else:
                pw = cell_power(CELLS, 'FE1_module_test', lambda x: x.endswith(f'motif {mp} bp')) if mres == 'no_module_support' else None
                r.update(module_support_status=ES.status(True, mres == 'module_support', v1, pw), module_support_reason=f"{mres} under the uniform, phase and min-gap nulls (q {r.get('module_q_BH_mingap', '')}, shift-robust share {r.get('module_shift_robust_share_mingap', '')}; "
                         f"test of record, two nulls: {mres0}, q {r.get('module_q_BH', '')}, shift-robust share {r.get('module_shift_robust_share', '')}); "
                         f"check FE1_module_test {v1}; independent of evidence_label ({d['label']}); a negative result here is not the absence of a module with irregular spacing")
            # FE2: the screen, the strict reading and the rescue lane
            r.update(compound_screen=scr, compound_candidate_strict_0p85='yes' if scr == 'candidate_share_ge_0p50' and tr['share'] >= COMPOUND_STRICT_TRACT_SHARE else 'no'); v2_ = VAL['FE2_rescue_lane']['validation']
            r['compound_rescue_monomer_reading'] = mono_r if scr == 'rescue_lane_share_lt_0p50' else ''
            if scr != 'rescue_lane_share_lt_0p50': r.update(compound_rescue_status='NOT_TESTED', compound_rescue_reason=f'not in the rescue lane (screen: {scr})')
            elif not tested(m): r.update(compound_rescue_status='NOT_TESTED', compound_rescue_reason=f"tract share {tr['share']:.2f} < {COMPOUND_MIN_TRACT_SHARE} with an E part, module test {r['module_test_result']}")
            else:
                pw = cell_power(CELLS, 'FE2_rescue_lane', lambda x: x.endswith(f'motif {mp} bp')) if mres == 'no_module_support' else None
                r.update(compound_rescue_status=ES.status(True, mres == 'module_support' and mono_r == 'does_not_hold', v2_, pw), compound_rescue_reason=f"tract share {tr['share']:.2f} < {COMPOUND_MIN_TRACT_SHARE} with an E part of {len(tr['e_seq'])} bp; module test {mres}; "
                         f"monomer reading of the stretch {mono_r}" + (' (the unit is a tandem monomer by R2 and R3: a module call here rests on the monomer period, so the rescue is not supported from this array alone)' if mono_r == 'holds' else '') + f"; check FE2_rescue_lane {v2_}; "
                         'never promoted (the rescue triggers are to be calibrated, decision FE2): the label and the monomer reading are unchanged')
            # FE5: the rescue reading of R1
            v5 = VAL['FE5_r1_with_rescue']['validation']; rs = ev.get('r1_rescue')
            if d['R1'] in ('not_applicable', 'untestable') or 'r1_rescue' not in ev: r.update(r1_rescue_status='NOT_TESTED', r1_rescue_reason=f"R1 {d['R1']}" if d['R1'] != 'pass' else 'unit too short for a submultiple above the micro motif range, or no consensus')
            elif d['R1'] == 'fail' and d['sub']: r.update(r1_rescue_status='NOT_TESTED', r1_rescue_reason=f'R1 (floor {R1_FLOOR:.0f} %) already reports a submultiple: no rescue needed')
            else:
                pw = cell_power(CELLS, 'FE5_r1_with_rescue', lambda x: x == 'sub-units 0.15 apart')
                if rs is None: r.update(r1_rescue_status=ES.status(True, False, v5, pw), r1_rescue_reason=f'no 2-6x submultiple with a consensus self identity below {R1_FLOOR:.0f} % and {R1_RESCUE_MARGIN:g} points above its Markov decoys; check FE5_r1_with_rescue {v5}; not a proof that no shorter period exists')
                else:
                    r.update(r1_rescue_k=rs['k'], r1_rescue_period_bp=rs['p'], r1_rescue_self_identity=rs['cid'], r1_rescue_identity_threshold=rs['thr'], r1_rescue_adjacent_identity=f4(rs['adj']),
                             r1_rescue_stretch_carries_period='untestable' if rs['carried'] is None else 'yes' if rs['carried'] else 'no')
                    r.update(r1_rescue_status=ES.status(True, rs['carried'] is True, v5, pw if rs['carried'] is False else None),
                             r1_rescue_reason=f"unit = {rs['k']} x {rs['p']} bp at consensus self identity {rs['cid']:.1f} % (below the {R1_FLOOR:.0f} % floor of R1; decoys + {R1_RESCUE_MARGIN:g} points = {rs['thr']:.1f}); stretch carries the period: {r['r1_rescue_stretch_carries_period']}; "
                             f'check FE5_r1_with_rescue {v5}; rescue reading only: test_R1_distinct and the label are unchanged')
            # FE8: the two estimates of an orientation transition, each with what it rests on
            ori, itest = orientation(ev); ip = r.get('inversion_point_estimate', '')
            if not itest: r.update(inversion_point_status='NOT_TESTED', inversion_point_reason=r.get('inverted_untestable_reason', '') or 'inverted reading untestable')
            elif ev.get('inv_has_N') and ip == '': r.update(inversion_point_status='NOT_TESTED', inversion_point_reason='the stretch holds N (an assembly gap): the shuffle null of the inverted windows is not valid across a gap, so no transition is estimated here')
            elif ev.get('self_rc', (None, 'no'))[1] == 'yes': r.update(inversion_point_status='NOT_TESTED', inversion_point_reason='the unit is its own reverse complement: direct and inverted are the same sequence')
            elif ori == 'inverted': r.update(inversion_point_status='NOT_TESTED', inversion_point_reason='the copies alternate orientation along the stretch: one transition point is not defined')
            elif ip != '': r.update(inversion_point_status=ES.status(True, True, v8), inversion_point_window_bp=ev.get('inv_q', ''), inversion_point_identity=f4(ev.get('inv_first_id')), inversion_point_source_window_start0=ev.get('inv_first_window', ''),
                                    inversion_point_reason=f'first reverse-complement occurrence of a window above the window null; check FE8_transition_estimate {v8}; {NOTE_T}')
            else: r.update(inversion_point_status=ES.status(True, False, v8, None), inversion_point_reason=f'no window with a reverse-complement occurrence above the window null; check FE8_transition_estimate {v8}; not located is not absent')
            if sp[0] == 'uncertain': r.update(strand_flip_status='NOT_TESTED', strand_flip_reason=f'{sp[3]} confident step-03 strands among {nst} copies of the stretch (needs >= {STRAND_MIN_COPIES} and at least half)')
            elif sp[0] in ('alternating', 'scattered_flips'): r.update(strand_flip_status='NOT_TESTED', strand_flip_reason=f'step-03 strand pattern {sp[0]}: one transition point is not defined')
            elif sp[0] == 'two_domains': r.update(strand_flip_status=ES.status(True, True, v6), strand_flip_copy_index=sp[4], strand_flip_reason=f'one flip of the step-03 copy strands (margin >= {STEP03_ORIENT_MARGIN:g}); check FE6_copy_strand_margin3 {v6}; {NOTE_T}')
            else: r.update(strand_flip_status=ES.status(True, False, v6, None), strand_flip_reason='step-03 strands: single strand over the stretch; not located is not absent')
        c['row'] = r; crows.append(r)
    ccols = ['genome', 'set', 'array_id', 'monomer_class', 'chrom', 'start0', 'end', 'unit_bp', 'unit_bp_source', 'primitive_period_bp', 'primitive_motif', 'size_bin_legacy_v49', 'size_bin_design',
             'n_copies', 'n_copies_identity_ge80', 'copy_bp', 'mean_copy_identity', 'n_segments', 'size_rule_active', 'tests_version', 'evidence_label', 'label_reason', f'evidence_label_{oth}', f'label_reason_{oth}',
             'evidence_label_own_stretch_only', 'evidence_label_if_compound_tested_before_R3', 'hierarchy_v2_label', 'decision_status', 'decision_status_source', 'test_R1_distinct', 'test_R2_periodic',
             'test_R3_motif_explained', 'test_R4_support', 'test_module', 'untestable_reasons',
             'tract_motif', 'motif_tract_share_of_unit', 'e_part_present', 'e_part_seq', 'module_test_result',
             'stretch_type', 'stretch_start0', 'stretch_end', 'stretch_bp', 'stretch_bp_read', 'stretch_class_copies', 'stretch_copies_all_classes',
             'adjacent_copy_identity', 'NEG-shuffled_max_adjacent_copy_identity', 'NEG-shuffled_median_adjacent_copy_identity', 'adjacent_copy_windows', 'adjacent_copy_window_bp', 'stretch_period_bp', 'period_minus_unit_bp',
             'stretch_best_period_bp', 'stretch_best_period_lag_identity', 'spectrum_period_relation', 'periodicity_excess_unit', 'periodicity_excess_motif_1to6', 'periodicity_excess_motif_1to9',
             'excess_unit_minus_motif_1to6', 'excess_unit_minus_motif_1to9', 'lag_identity_micro_1to6', 'lag_identity_micro_1to9', 'NEG-shuffled_R2_R3_pass', 'NEG-shuffled_full_rule_pass',
             'submultiple_k', 'submultiple_period_bp', 'submultiple_consensus_self_identity', 'submultiple_identity_threshold', 'submultiple_adjacent_identity', 'submultiple_status',
             'same_array_shorter_class', 'same_array_shorter_class_k', 'same_array_shorter_class_identity', 'step03_reduction_parent_class', 'step03_reduction_parent_unit_bp',
             'consensus_motif_1to6', 'consensus_motif_tract_share_1to6', 'consensus_minimal_period_bp_1to6', 'compound_candidate_1to6', 'consensus_motif_1to9', 'consensus_motif_tract_share_1to9',
             'consensus_minimal_period_bp_1to9', 'compound_candidate_1to9', 'e_part_bp', 'e_parts_in_consensus', 'e_probe', 'e_occurrences_in_stretch', 'e_strand_in_stretch', 'module_period_bp',
             'module_regularity_S', 'module_P_NEG-uniform', 'module_P_NEG-phase', 'module_P', 'module_q_BH', 'module_shift_robust_share', 'lag_identity_1to9bp', 'lag_identity_unit_div2to6', 'lag_identity_2x_unit',
             'dinucleotide_entropy_bits', 'baseline_family',
             'evidence_label_fixedlag', 'label_reason_fixedlag', f'evidence_label_{oth}_fixedlag', 'hierarchy_v2_label_fixedlag', 'decision_status_fixedlag', 'test_R1_distinct_fixedlag', 'test_R2_periodic_fixedlag',
             'test_R3_motif_explained_fixedlag', 'test_R4_support_fixedlag', 'stretch_source_fixedlag', 'stretch_start0_fixedlag', 'stretch_end_fixedlag', 'stretch_class_copies_fixedlag', 'lag_identity_unit_fixedlag',
             'lag_unit_minus_micro_1to6_fixedlag', 'lag_unit_minus_micro_1to9_fixedlag', 'NEG-shuffled_max_lag_unit_fixedlag', 'NEG-shuffled_median_lag_unit_fixedlag', 'NEG-shuffled_R2_R3_pass_fixedlag',
             'NEG-shuffled_full_rule_pass_fixedlag',
             'evidence_label_strand_aware', 'label_reason_strand_aware', 'test_R2_periodic_strand_aware', 'test_R3_motif_explained_strand_aware', 'periodicity_orientation', 'adjacent_identity_inverted',
             'NEG-shuffled_max_adjacent_identity_inverted', 'NEG-shuffled_median_adjacent_identity_inverted', 'inverted_windows', 'inverted_window_share', 'periodicity_excess_inverted', 'strand_aware_excess',
             'NEG-shuffled_max_strand_aware_excess', 'NEG-shuffled_R2_R3_pass_strand_aware', 'inversion_point_estimate', 'inverted_untestable_reason', 'unit_self_revcomp', 'unit_self_revcomp_identity',
             'stretch_strand_pattern', 'reverse_copy_share', 'strand_flip_position', 'strand_confident_copies']
    ccols += ['module_test_result_mingap', 'module_P_NEG-mingap', 'module_q_BH_mingap', 'module_shift_robust_share_mingap', 'module_min_gap_bp', 'compound_rescue_monomer_reading',      # author follow-up 2026-11-29 (FE1 min-gap null, FE2 monomer guard)
              'module_support_status', 'module_support_reason',                                                                                                     # FE1 (added 2026-11-29, as every column below)
              'compound_screen', 'compound_candidate_strict_0p85', 'compound_rescue_status', 'compound_rescue_reason',                                              # FE2
              'evidence_level_array_organisation', 'evidence_level_class_homology', 'evidence_level_series_membership', 'array_run_sister_classes', 'array_run_best_sister_class',
              'array_run_sister_identity', 'array_run_sister_identity_threshold', 'array_run_series_support', 'array_run_status', 'array_run_status_reason',         # FE4
              'r1_rescue_k', 'r1_rescue_period_bp', 'r1_rescue_self_identity', 'r1_rescue_identity_threshold', 'r1_rescue_adjacent_identity', 'r1_rescue_stretch_carries_period', 'r1_rescue_status', 'r1_rescue_reason',   # FE5
              'strand_reading_rules', 'strand_class_copies_in_stretch', 'strand_ambiguous_copies', 'stretch_strand_pattern_strict', 'reverse_copy_share_strict', 'strand_flip_position_strict',
              'strand_confident_copies_strict', 'strand_ambiguous_copies_strict', 'strand_strict_untestable_reason',                                                 # FE6
              'strand_aware_discordant', 'strand_aware_discordance',                                                                                                 # FE7
              'inversion_point_status', 'inversion_point_window_bp', 'inversion_point_identity', 'inversion_point_source_window_start0', 'inversion_point_reason',
              'strand_flip_status', 'strand_flip_copy_index', 'strand_flip_reason']                                                                                  # FE8
    write(os.path.join(a.dest, 'evidence_classes.tsv'), ccols, crows)
    # ---- segment table
    cidx = {(c['set'], c['array_id'], c['monomer_class']): c for c in C}; n_segs = 0; n_seg_copies = 0; own_n = 0
    scols = ['genome', 'set', 'array_id', 'monomer_class', 'chrom', 'start0', 'end', 'segment_id', 'span_bp', 'n_copies', 'n_copies_identity_ge80', 'copy_bp', 'unit_bp', 'primitive_period_bp', 'primitive_motif',
             'size_bin_legacy_v49', 'size_bin_design', 'size_rule_active', 'evidence_label', f'evidence_label_{oth}', 'label_source', 'label_reason', 'hierarchy_v2_label', 'decision_status', 'test_R1_distinct',
             'test_R1_source', 'test_R2_periodic', 'test_R3_motif_explained', 'test_R4_support', 'test_module', 'adjacent_copy_identity', 'NEG-shuffled_max_adjacent_copy_identity', 'stretch_period_bp', 'evidence_label_fixedlag']
    scols += ['evidence_label_strand_aware', 'label_source_strand_aware', 'strand_aware_test_state', 'strand_aware_discordant', 'strand_aware_differs_from_class', 'periodicity_orientation', 'adjacent_identity_inverted',      # FE9 (added 2026-11-29)
              'NEG-shuffled_max_adjacent_identity_inverted', 'inverted_window_share', 'strand_aware_excess', 'NEG-shuffled_max_strand_aware_excess', 'stretch_strand_pattern', 'reverse_copy_share', 'strand_confident_copies',
              'strand_aware_check_validation']
    seg3 = collections.Counter(); v79 = VAL['FE7_FE9_label_strand_aware']['validation']
    seg_fh = open(os.path.join(a.dest, 'evidence_segments.tsv'), 'w', encoding='utf-8', newline='\n'); seg_fh.write(TAB.join(scols) + '\n')
    def seg_decide(c, sev, v, rule):
        """own label of a segment for one version and rule: (decision, why) with decision None when the class label is used"""
        cev = c[EVK[v]] if c.get(EVK[v]) is not None else c['ev1']; cd = c['dec'][(v, rule)]; mm = MM[rule]
        if sev == 'class':
            if v == 1 or c['stretch2'] is c['stretch1'] or c['stretch2'][0] == c['stretch1'][0]: return c['dec'][(v, rule)], 'segment = the test stretch of the class'
            return None, 'class tested on its array run'
        ev = dict(c['ev1']); ev.update({x: y for x, y in sev.items() if x != 'mod'}); ev['mod'] = sev['mod'] if sev['mod'] else c['ev1']['mod']; ev['r1'] = cev.get('r1', [])
        if v == 3 and not ev.get('inv_ok'): v = 2      # FE9: a segment too short for the inverted windows keeps the adjacent-copy reading (as decide() does for a class)
        V = view(ev, mm, v)
        if not V['ok']: return None, 'own test untestable: ' + V.get('why', '')
        m = ev['mod'].get(mm); tr = ev['tr'][mm]; delta, floor = THR[v][mm]
        if tr['candidate'] and not tr['pure'] and not tested(m) and not (V['d'] <= delta and V['fl'] >= floor): return None, 'compound candidate: module test untestable in the segment (< 3 E occurrences)'
        o = decide(c['unit_bp'], ev, rule, v, (True, ''), cd.get('r1b'), mstate(m, ('seg', mm)) if tested(m) else None); o['ev'] = ev
        if cd['R1'] == 'fail' and o['label'] == 'monomer_satellite':      # R1 is a property of the unit: taken from the class
            o = dict(o, label='unresolved', reason='R1 fail (class): ' + cd['reason'], hier='unresolved', status=cd['status'], status_source=cd['status_source'], R1='fail')
        return o, ''
    for r in res:
        for k, s, e, n, ng, cbp, sev, ssp in sorted(r['segs'], key=lambda x: (x[1], x[2], x[0])):
            c = cidx[(r['set'], r['array_id'], k)]; d = c['dec'][(2, act)]; n_seg_copies += n; b = bins(c)
            row = dict(genome=G, set=r['set'], array_id=r['array_id'], monomer_class=k, chrom=c['chrom'], start0=s, end=e, span_bp=e - s, n_copies=n, n_copies_identity_ge80=ng, copy_bp=cbp, unit_bp=c['unit_bp'],
                       primitive_period_bp=c['primitive_period_bp'], primitive_motif=c['primitive_motif'], size_bin_legacy_v49=b[0], size_bin_design=b[1], size_rule_active=act)
            src = 'class'; why = ''; o = d; o2 = c['dec'][(2, oth)]; of = c['dec'][(1, act)]
            if sev is None: why = f'segment below the own-test minimum (>= {MINC} copies at >= {GOOD_ID:.0f} % and >= {STRETCH_MIN_BP} bp)' if c.get('ev1') is not None else c.get('why', '')
            else:
                x, why = seg_decide(c, sev, 2, act)
                if x is not None: src = 'segment'; o = x; y, _ = seg_decide(c, sev, 2, oth); o2 = y or o2
                y, _ = seg_decide(c, sev, 1, act); of = y or of
            if src == 'segment':
                own_n += 1; ev = o.get('ev') or c['ev2']
                row.update(adjacent_copy_identity=f4(ev.get('adj')), stretch_period_bp='' if ev.get('period') is None else f'{ev["period"]:.1f}', test_R2_periodic=o['R2'], test_R3_motif_explained=o['R3'], test_R4_support='pass',
                           test_R1_distinct=d['R1'], test_R1_source='class', test_module=o['module'])
                row['NEG-shuffled_max_adjacent_copy_identity'] = f4(ev.get('adj_shuf_max'))
            row.update(evidence_label=o['label'], label_source=src, label_reason=o['reason'] if src == 'segment' else why, hierarchy_v2_label=o['hier'], decision_status=o['status'], evidence_label_fixedlag=of['label'])
            row[f'evidence_label_{oth}'] = o2['label']
            # ---- FE9 (2026-11-29): the strand-aware reading of the segment, beside its label (which is unchanged). A segment with its own tests is read on its own
            # sequence; a segment that is the test stretch of the class, or that is below the own-test minimum, carries the class reading (said in label_source_strand_aware)
            cd3 = c['dec'][(3, act)]; o3 = cd3; src3 = 'class'; ev3 = c.get('ev2'); state3 = ''
            if sev is None: state3 = 'NOT_TESTED on the segment: ' + why
            elif sev == 'class':
                y, w3 = seg_decide(c, sev, 3, act)
                if y is not None: src3 = 'segment'; state3 = 'tested on the segment (= the test stretch of the class)' if (c['ev2'] or {}).get('inv_ok') else 'NOT_TESTED strand-aware: ' + (c['ev2'] or {}).get('inv_why', (c['ev2'] or {}).get('adj_why', '')) + '; the adjacent-copy reading is carried'
                else: state3 = 'NOT_TESTED on the segment: ' + w3
            else:
                y, w3 = seg_decide(c, sev, 3, act)
                if y is not None:
                    src3 = 'segment'; o3 = y; ev3 = y.get('ev')
                    state3 = 'tested on the segment' if ev3.get('inv_ok') else 'NOT_TESTED strand-aware: ' + (ev3.get('inv_why') or ev3.get('adj_why') or 'inverted reading untestable') + '; the adjacent-copy reading is carried'
                else: state3 = 'NOT_TESTED on the segment: ' + w3
            row.update(evidence_label_strand_aware=o3['label'], label_source_strand_aware=src3, strand_aware_test_state=state3, strand_aware_discordant='yes' if o3['label'] != o['label'] else 'no',
                       strand_aware_differs_from_class='yes' if o3['label'] != cd3['label'] else 'no', stretch_strand_pattern=ssp[0], reverse_copy_share=f4(ssp[1]) if ssp[1] != '' else '', strand_confident_copies=ssp[3],
                       strand_aware_check_validation=v79)
            if src3 == 'segment' and ev3 is not None:
                ori, itest = orientation(ev3)
                row.update(periodicity_orientation=ori, adjacent_identity_inverted=f4(ev3['inv']) if itest else 'untestable', inverted_window_share=f4(ev3['inv_share']) if itest else '', strand_aware_excess=f4(ev3['T']) if itest else '')
                if itest: row['NEG-shuffled_max_adjacent_identity_inverted'] = f4(ev3['inv_shuf_max']); row['NEG-shuffled_max_strand_aware_excess'] = f4(ev3['T_null_max'])
            seg3[('label', o['label'], o3['label'])] += 1; seg3[('class', cd3['label'], o3['label'])] += 1; seg3[('source', src3, state3.split(':')[0])] += 1
            if src3 == 'segment': seg3[('orientation', row.get('periodicity_orientation', ''), ssp[0])] += 1
            n_segs += 1; row['segment_id'] = f'{G}_EVS{n_segs:07d}'      # rows are produced in the order (set, array_id, start0, end, monomer_class): written at once, never held in memory
            seg_fh.write(TAB.join('' if row.get(x) is None else str(row.get(x, '')) for x in scols) + '\n')
        r['segs'] = None
    seg_fh.close()
    # ---- controls table
    kcols = ['genome', 'control', 'micro_motif_range', 'substitution_rate', 'indel_rate', 'motif_bp', 'unit_bp', 'tandem_spacing_bp', 'lattice_offset_pct', 'tract_jitter_units', 'planted_subunit_bp', 'expected_label',
             'evidence_label', 'evidence_label_fixedlag', 'lag_rule_pass', 'lag_rule_pass_fixedlag', 'gr2_lag_rule_pass', 'test_R1_distinct', 'test_R2_periodic', 'test_R3_motif_explained', 'test_R1_distinct_fixedlag',
             'test_R2_periodic_fixedlag', 'test_R3_motif_explained_fixedlag', 'adjacent_copy_identity', 'NEG-shuffled_max_adjacent_copy_identity', 'stretch_period_bp', 'excess_unit_minus_motif', 'lag_identity_unit',
             'lag_identity_micro', 'lag_unit_minus_micro', 'NEG-shuffled_max_lag_unit', 'test_module', 'module_test_result', 'consensus_motif_tract_share', 'E_occurrences', 'module_P', 'module_shift_robust_share',
             'submultiple_k', 'submultiple_period_bp', 'submultiple_k_fixedlag', 'submultiple_period_bp_fixedlag', 'decision_status',
             'evidence_label_strand_aware', 'lag_rule_pass_strand_aware', 'periodicity_orientation', 'adjacent_identity_inverted', 'NEG-shuffled_max_adjacent_identity_inverted', 'inverted_window_share',
             'unit_self_revcomp', 'planted_flip_bp', 'inversion_point_estimate']
    kcols += ['module_test_result_mingap', 'module_P_mingap', 'compound_rescue_monomer_reading', 'compound_screen', 'variant_divergence', 'insert_unit_bp', 'series_sister_identity', 'series_identity_threshold', 'series_support', 'r1_rescue_k', 'r1_rescue_period_bp', 'r1_rescue_self_identity',      # added 2026-11-29 (FE2, FE4, FE5, FE8)
              'r1_rescue_above_decoys', 'r1_rescue_stretch_carries_period', 'planted_flip2_bp', 'gap_start_bp', 'inversion_point_identity']
    for r in crow: r['genome'] = G
    write(os.path.join(a.dest, 'evidence_controls.tsv'), kcols, crow)
    # ---- 2026-11-29: the copy-strand controls (FE6) and the per-cell validation of every check (FE1-FE9)
    for r in srows: r['genome'] = G
    write(os.path.join(a.dest, 'evidence_strand_controls.tsv'), ['genome', 'unit_kind', 'unit_bp', 'substitution_rate', 'indel_rate', 'rule', 'copies', 'correct', 'wrong', 'abstained', 'correct_share', 'wrong_share', 'abstained_share',
                                                                 'arrays_per_arrangement', 'pattern_single_strand_recovered', 'pattern_alternating_recovered', 'pattern_two_domains_recovered', 'units_palindromic_by_step03_rule'], srows)
    vc = []
    for x in CELLS:
        rate = x['called'] / x['n'] if x['n'] else None; lim = f'>= {ES.MIN_POWER}' if x['kind'] == 'POS' else f'<= {ES.MAX_FALSE}' if x['kind'] == 'NEG' else ''
        ok = '' if rate is None or not lim else 'yes' if (rate >= ES.MIN_POWER if x['kind'] == 'POS' else rate <= ES.MAX_FALSE) else 'no'
        vc.append(dict(x, genome=G, micro_motif_range=f'1-{mmA}', decision=x['check'].split('_')[0], rate='' if rate is None else f'{rate:.4f}', limit=lim, within_limit=ok, check_validation=VAL[x['check']]['validation'], check_description=CHECKS[x['check']]))
    write(os.path.join(a.dest, 'evidence_validation_cells.tsv'), VC_COLS, vc)
    vbad = check_validation_cells(os.path.join(a.dest, 'evidence_validation_cells.tsv'))
    if vbad: print(f'!! {G}: evidence_validation_cells.tsv does not meet its own rule: ' + '; '.join(vbad[:5]), file=sys.stderr, flush=True)
    # ---- validation: POS- / NEG- real classes, and the step-03 reductions
    vrows = []
    for c in C:
        fam = c['row']['baseline_family']; grps = []
        if fam and fam != 'unsupported':      # regression report against an older table (optional)
            if fam in posf: grps.append(('POS-baseline-monomer', ''))
            elif negre and negre.search(fam): grps.append(('NEG-baseline-motif-name-regex', f'family name matches {a.neg_family_regex} (a name is not a validated negative: decision FE3)'))
        cu = curated(c) if (cur_ids or cur_iv) else (False, '')
        if cu[0]: grps.append(('NEG-curated-motif', cu[1]))      # FE3: curated, independently characterised primitive-motif classes
        for grp, vnote in grps:
          exp = ('monomer_satellite',) if grp.startswith('POS') else ('motif_tract', 'compound_module'); r = c['row']; yn = lambda x: 'yes' if x in exp else 'no'
          vrows.append(dict(validation_note=vnote, genome=G, validation_set=grp, set=c['set'], array_id=c['array_id'], monomer_class=c['monomer_class'], chrom=r['chrom'], start0=r['start0'], end=r['end'], baseline_family=fam,
                          unit_bp=r['unit_bp'], n_copies=r['n_copies'], copy_bp=r['copy_bp'], expected_label=' or '.join(exp), observed_label=r['evidence_label'], agrees=yn(r['evidence_label']),
                          observed_label_fixedlag=r['evidence_label_fixedlag'], agrees_fixedlag=yn(r['evidence_label_fixedlag']),
                          **{f'observed_label_{oth}': r[f'evidence_label_{oth}'], f'agrees_{oth}': yn(r[f'evidence_label_{oth}'])},
                          label_reason=r['label_reason'], decision_status=r['decision_status'], stretch_type=r.get('stretch_type', ''), stretch_period_bp=r.get('stretch_period_bp', ''), mean_copy_identity=r['mean_copy_identity']))
    for r in res:
        for p in r['parents']:
            row = dict(genome=G, validation_set='POS-step03-reduction-parent', set=r['set'], array_id=r['array_id'], monomer_class=p['parent_class'] + ' (parent, reduced by step 03)', chrom=p.get('chrom', ''),
                       start0=p.get('stretch_start0', ''), end=p.get('stretch_end', ''), unit_bp=p['parent_unit_bp'], expected_label=f'R1 fail: {p["step03_n_subunits"]} x {p["step03_subunit_bp"]} bp ({p["step03_unit_label"]})',
                       subunit_classes=p['subunit_classes'], stretch_class=p['stretch_class'])
            ev = p.get('ev')
            for v, rule, sfx in ((2, act, ''), (1, act, '_fixedlag'), (2, oth, '_' + oth)):
                if ev is None or not view(ev, MM[rule], v)['ok']:
                    row['observed_label' + sfx] = 'untestable'; row['agrees' + sfx] = 'untestable'
                    if not sfx: row['label_reason'] = 'no sub-unit class with a stretch' if ev is None else view(ev, MM[rule], v).get('why', '')
                    continue
                sub = r1_self(ev, MM[rule], v)
                if sub and sub['status'] != 'candidate_only':
                    row['observed_label' + sfx] = f'R1 fail: {sub["k"]} x {sub["p"]} bp'; row['agrees' + sfx] = 'yes' if str(sub['k']) == str(p['step03_n_subunits']) else 'no (other k)'
                    if not sfx: row.update(decision_status=sub['status'], label_reason=f'consensus self identity {sub["cid"]:.1f} >= {sub["thr"]:.1f}; adjacent identity at L/{sub["k"]} {sub["val"]:.4f}, at L {ev["adj"]:.4f}')
                else:
                    row['observed_label' + sfx] = 'R1 pass (no submultiple reported)'; row['agrees' + sfx] = 'no'
                    if not sfx: row['label_reason'] = 'consensus candidate without stretch support' if sub else 'no consensus submultiple above the threshold'
            vrows.append(row)
    vrows.sort(key=lambda r: (r['validation_set'], r['set'], r['array_id'], r['monomer_class']))
    vcols = ['genome', 'validation_set', 'set', 'array_id', 'monomer_class', 'chrom', 'start0', 'end', 'baseline_family', 'unit_bp', 'n_copies', 'copy_bp', 'mean_copy_identity', 'expected_label', 'observed_label', 'agrees',
             'observed_label_fixedlag', 'agrees_fixedlag', f'observed_label_{oth}', f'agrees_{oth}', 'decision_status', 'label_reason', 'stretch_type', 'stretch_period_bp', 'subunit_classes', 'stretch_class', 'validation_note']
    write(os.path.join(a.dest, 'evidence_validation.tsv'), vcols, vrows)
    # ---- disagreement: label x size bin under both rule sets; v1 x v2; record of the removed split
    drows = []; cnt3 = lambda: collections.defaultdict(lambda: [0, 0, 0])
    def put(x, c): x[0] += 1; x[1] += c['n_copies']; x[2] += c.get('copy_bp', 0)
    for v, part in ((2, 'label_by_size_bin'), (1, 'label_fixedlag_by_size_bin')):
        for rule in ('legacy_v49', 'design'):
            agg = cnt3()
            for c in C: put(agg[(sizerule.unit_class(c['primitive_period_bp'], rule), c['dec'][(v, rule)]['label'])], c)
            for sb in ('micro', 'mini', 'satellite'):
                for lb in LABELS:
                    x = agg.get((sb, lb), [0, 0, 0]); drows.append(dict(genome=G, table_part=part, size_rule=rule, size_rule_role='active' if rule == act else 'other', size_bin=sb, evidence_label=lb, classes=x[0], copies=x[1], copy_bp=x[2]))
    agg = cnt3()
    for c in C: put(agg[(c['dec'][(1, act)]['label'], c['dec'][(2, act)]['label'])], c)
    for l1 in LABELS:
        for l2 in LABELS:
            x = agg.get((l1, l2), [0, 0, 0]); drows.append(dict(genome=G, table_part='label_fixedlag_by_label', size_rule=act, size_rule_role='active', evidence_label_fixedlag=l1, evidence_label=l2, classes=x[0], copies=x[1], copy_bp=x[2]))
    # RECORD OF A REMOVED BEHAVIOUR (author, 2026-11-26: no fork mode, every copy is on the satDNA path). The lane below is recomputed from
    # the primitive period (>= 100 bp or not) only to show what the retired 100-bp split would have done; nothing reads a lane.
    moved = [c for c in C if lane(c) == 'small_repeat']; agg = cnt3()
    for c in C: put(agg[(lane(c), c['dec'][(2, act)]['label'])], c)
    for ln in ('satDNA', 'small_repeat'):
        for lb in LABELS:
            x = agg.get((ln, lb), [0, 0, 0]); drows.append(dict(genome=G, table_part='REMOVED_BEHAVIOUR_record_retired_100bp_split_lane_by_label', size_rule=act, size_rule_role='active', retired_split_lane=ln, evidence_label=lb, classes=x[0], copies=x[1], copy_bp=x[2]))
    for c in moved:
        if c['dec'][(2, act)]['label'] == 'monomer_satellite':
            r = c['row']; drows.append(dict(genome=G, table_part='REMOVED_BEHAVIOUR_record_class_the_retired_100bp_split_took_off_the_satDNA_path', size_rule=act, size_rule_role='active', size_bin=r[f'size_bin_{act}'], retired_split_lane='small_repeat',
                                            evidence_label=r['evidence_label'], evidence_label_fixedlag=r['evidence_label_fixedlag'], classes=1, copies=r['n_copies'], copy_bp=r['copy_bp'], set=r['set'], array_id=r['array_id'], monomer_class=r['monomer_class'],
                                            chrom=r['chrom'], start0=r['start0'], end=r['end'], unit_bp=r['unit_bp'], primitive_period_bp=r['primitive_period_bp'], baseline_family=r['baseline_family']))
    dcols = ['genome', 'table_part', 'size_rule', 'size_rule_role', 'size_bin', 'retired_split_lane', 'evidence_label_fixedlag', 'evidence_label', 'classes', 'copies', 'copy_bp', 'set', 'array_id', 'monomer_class', 'chrom', 'start0', 'end',
             'unit_bp', 'primitive_period_bp', 'baseline_family']
    write(os.path.join(a.dest, 'evidence_disagreement.tsv'), dcols, drows)
    # ---- summary
    S = []
    def add(section, item, value, n='', rule=''): S.append(dict(genome=G, section=section, size_rule=rule, item=item, value=value, of_total=n))
    add('run', 'size rule active', act); add('run', 'copies read', n_in); add('run', 'copies in segments', n_seg_copies); add('run', 'classes', len(C)); add('run', 'segments', n_segs)
    add('run', 'segments with own tests', own_n, n_segs); add('run', 'arrays', n_tasks + len(arrays_no_copies)); add('run', 'synthetic controls', ctl_state); add('run', '03_unit_reduction.tsv read', 'yes' if has_red else 'no (optional input absent)')
    add('run', 'seed', SEED); add('run', 'edlib (R1, adjacent-copy identity)', 'available' if edlib is not None else 'NOT installed: R1 and the v2 tests untestable')
    for section, name, mm, k, n in csum: add(section, name, k, n, f'micro motif 1-{mm} bp ({RULE_OF[mm]})')
    tot_bp = sum(c.get('copy_bp', 0) for c in C)
    for v in VERS:
        vn = VNAME[v]
        for rule in (act, oth):
            for lb in LABELS:
                x = [c for c in C if c['dec'][(v, rule)]['label'] == lb]
                add(f'classes per label [{vn}]', lb, len(x), len(C), rule); add(f'copies per label [{vn}]', lb, sum(c['n_copies'] for c in x), n_in, rule); add(f'copy bp per label [{vn}]', lb, sum(c.get('copy_bp', 0) for c in x), tot_bp, rule)
            for t in ('R1', 'R2', 'R3', 'R4', 'module'):
                cnt = collections.Counter(c['dec'][(v, rule)][t] for c in C)
                for x in sorted(cnt): add(f'test {t} [{vn}]', x, cnt[x], len(C), rule)
            hs = collections.Counter(c['dec'][(v, rule)]['hier'] for c in C); ds = collections.Counter(c['dec'][(v, rule)]['status'] + ('|' + c['dec'][(v, rule)]['status_source'] if c['dec'][(v, rule)]['status_source'] else '') for c in C)
            for x in sorted(hs): add(f'hierarchy_v2_label (classes) [{vn}]', x, hs[x], len(C), rule)
            for x in sorted(ds): add(f'decision_status (classes) [{vn}]', x, ds[x], len(C), rule)
        ok = [c for c in C if c.get(EVK[v]) and view(c[EVK[v]], mmA, v)['ok']]; neg = [c for c in ok if neg_pass(c[EVK[v]], mmA, v)]
        add(f'control NEG-shuffled (real stretches) [{vn}]', 'one further shuffle passes R2 and R3', len(neg), len(ok), act)
        add(f'control NEG-shuffled (real stretches) [{vn}]', 'and the class passes R1 and R4', sum(1 for c in neg if c['dec'][(v, act)]['R1'] == 'pass' and c['dec'][(v, act)]['R4'] == 'pass'), len(ok), act)
        ss = collections.Counter(c[STK[v]][0] if c['n_copies'] else 'no copies' for c in C)
        for x in sorted(ss): add(f'stretch type (classes) [{vn}]', x, ss[x], len(C))
        for x in ('interleaved', 'array_run'):
            add(f'stretch type (classes) [{vn}]', f'monomer_satellite on a stretch of type {x}', sum(1 for c in C if c['n_copies'] and c[STK[v]][0] == x and c['dec'][(v, act)]['label'] == 'monomer_satellite'), len(C), act)
    sr = collections.Counter(c['row'].get('spectrum_period_relation', 'untestable') for c in C)
    for x in sorted(sr): add('spectrum_period_relation (classes)', x, sr[x], len(C))
    x = [abs(float(c['row']['period_minus_unit_bp'])) for c in C if c['row'].get('period_minus_unit_bp') not in ('', None) and c['row']['evidence_label'] == 'monomer_satellite']
    add('stretch period', 'monomer_satellite classes with |stretch period - unit| > 1 bp', sum(1 for y in x if y > 1), len(x), act)
    mr = collections.Counter(c['row']['module_test_result'].split(':')[0] for c in C)
    for x in sorted(mr): add('module_test_result (classes)', x, mr[x], len(C), act)
    for share in (0.5, 0.85):
        for rule in (act, oth):
            x = [c for c in C if c.get('ev2') and c['ev2']['tr'][MM[rule]]['e_seq'] and c['ev2']['tr'][MM[rule]]['share'] >= share]
            add('compound candidates (classes)', f'consensus with E part and motif tract share >= {share}', len(x), len(C), rule)
    add('run', 'regression input --baseline-classes (optional; ids of an older run)', base_state); add('run', 'curated NEG- list --neg-classes (optional)', cur_state)
    add('run', 'NEG- family-name rule', a.neg_family_regex or f'none (FE3; the default before 2026-11-29 was {NEG_REGEX_BEFORE_FE3})')
    for grp in ('POS-baseline-monomer', 'NEG-baseline-motif-name-regex', 'NEG-curated-motif', 'POS-step03-reduction-parent'):
        x = [r for r in vrows if r['validation_set'] == grp]
        if not x:
            why = (f'optional regression report skipped: baseline class table {base_state}' + ('' if grp.startswith('POS') or negre else '; no family-name rule given') if 'baseline' in grp else
                   f'curated list {cur_state}' + ('' if cur_state.startswith('read') is False else ': no class of this run matches') if grp == 'NEG-curated-motif' else 'no applied reduction in 03_unit_reduction.tsv')
            add('validation ' + grp, 'not_scanned: ' + why, 'not_scanned'); continue
        for sfx, vn in (('', 'adjacent_copy'), ('_fixedlag', 'fixedlag')):
            add(f'validation {grp} [{vn}]', 'classes with the expected result', sum(1 for r in x if r['agrees' + sfx] == 'yes'), len(x), act)
            if 'baseline' in grp or grp == 'NEG-curated-motif':
                cnt = collections.Counter(r['observed_label' + sfx] for r in x)
                for y in sorted(cnt): add(f'validation {grp} [{vn}]', 'observed ' + y, cnt[y], len(x), act)
                add(f'validation {grp} [{vn}]', 'copy bp with the expected result', sum(int(r['copy_bp']) for r in x if r['agrees' + sfx] == 'yes'), sum(int(r['copy_bp']) for r in x), act)
        add(f'validation {grp} [adjacent_copy]', 'classes with the expected result', sum(1 for r in x if r.get(f'agrees_{oth}') == 'yes'), len(x), oth)
    # ---- round 3: orientation and the strand-aware reading
    for col in ('periodicity_orientation', 'stretch_strand_pattern', 'unit_self_revcomp'):
        cnt = collections.Counter(c['row'].get(col, '') for c in C)
        for x in sorted(cnt): add(f'{col} (classes)', x, cnt[x], len(C))
    g8 = [c for c in C if c.get('n_good', 0) >= MINC]; cnt = collections.Counter((c['row'].get('periodicity_orientation', ''), c['row'].get('stretch_strand_pattern', '')) for c in g8)
    for x in sorted(cnt): add(f'orientation x strand pattern (classes with >= {MINC} copies at >= {GOOD_ID:.0f} %)', f'{x[0]} | {x[1]}', cnt[x], len(g8))
    agg = cnt3()
    for c in C: put(agg[(c['dec'][(2, act)]['label'], c['dec'][(3, act)]['label'])], c)
    for (l2, l3), x in sorted(agg.items()):
        add('label adjacent_copy -> strand_aware (classes)', f'{l2} -> {l3}', x[0], len(C), act); add('label adjacent_copy -> strand_aware (copies)', f'{l2} -> {l3}', x[1], n_in, act)
        add('label adjacent_copy -> strand_aware (copy bp)', f'{l2} -> {l3}', x[2], tot_bp, act)
    ok3 = [c for c in C if c.get('ev2') and c['ev2'].get('inv_ok')]
    add('control NEG-shuffled (real stretches) [strand_aware]', 'stretches with a testable inverted identity: one further shuffle passes R2 and R3, strand-aware', sum(1 for c in ok3 if neg_pass(c['ev2'], mmA, 3)), len(ok3), act)
    add('control NEG-shuffled (real stretches) [strand_aware]', 'the same stretches, adjacent_copy (before)', sum(1 for c in ok3 if neg_pass(c['ev2'], mmA, 2)), len(ok3), act)
    add('control NEG-shuffled (real stretches) [strand_aware]', 'the same stretches: one further shuffle has orientation inverted or both', sum(1 for c in ok3 if c['ev2']['neg_inv'] > c['ev2']['inv_shuf_max']), len(ok3), act)
    # ---- decisions FE1-FE9 (2026-11-29): counts of the added readings; none of them changes a label
    for chk in CHECKS:
        v = VAL[chk]; add('check validation (per cell; every POS- cell >= 0.80 and every NEG- category <= 0.05)', chk, v['validation'], '', act); add('check validation: cells', chk, v['text'], '', act)
        if v['failing']: add('check validation: failing cells', chk, '; '.join(v['failing'])[:1500], len(v['failing']), act)
    agg = cnt3()
    for c in C: put(agg[(c['row']['evidence_label'], c['row']['evidence_label_if_compound_tested_before_R3'])], c)
    for (l2, lm), x in sorted(agg.items()):
        if l2 != lm: add('FE1 label motif-first -> module-first (classes)', f'{l2} -> {lm}', x[0], len(C), act); add('FE1 label motif-first -> module-first (copies)', f'{l2} -> {lm}', x[1], n_in, act); add('FE1 label motif-first -> module-first (copy bp)', f'{l2} -> {lm}', x[2], tot_bp, act)
    add('FE1 label motif-first -> module-first (classes)', 'classes whose label differs', sum(x[0] for (l2, lm), x in agg.items() if l2 != lm), len(C), act)
    def count(title, key, of=None):
        cnt = collections.Counter(key(c) for c in C)
        for x in sorted(cnt, key=str): add(title, x if isinstance(x, str) else ' | '.join(map(str, x)), cnt[x], len(C) if of is None else of, act)
    R_ = lambda c, k: c['row'].get(k, '') or ''
    count('FE1 module_support_status x evidence_label (classes)', lambda c: (R_(c, 'module_support_status'), c['row']['evidence_label']))
    count('FE2 compound screen (classes)', lambda c: R_(c, 'compound_screen'))
    count('FE2 compound screen x strict 0.85 x rescue status (classes)', lambda c: (R_(c, 'compound_screen'), 'strict_0p85 ' + R_(c, 'compound_candidate_strict_0p85'), 'rescue ' + R_(c, 'compound_rescue_status')))
    count('FE2 compound screen by tract motif period and stretch type (classes with a tract and an E part)', lambda c: (R_(c, 'compound_screen'), f"motif {len(R_(c, 'tract_motif'))} bp", R_(c, 'stretch_type') or 'no copies')
          if R_(c, 'compound_screen') in ('candidate_share_ge_0p50', 'rescue_lane_share_lt_0p50') else 'other classes')
    short = [c for c in C if isinstance(c['row']['unit_bp'], int) and MONOMER_MIN_BP <= c['row']['unit_bp'] <= SHORT_UNIT_MAX]; cnt = collections.Counter(c['row']['evidence_label'] for c in short)
    for x in sorted(cnt): add(f'FE3 classes with a unit of {MONOMER_MIN_BP}-{SHORT_UNIT_MAX} bp per label (unit length forces no label)', x, cnt[x], len(short), act)
    count('FE4 array_run_status x series support (classes)', lambda c: (R_(c, 'array_run_status'), R_(c, 'array_run_series_support') or 'not_measured'))
    count('FE5 r1_rescue_status (classes)', lambda c: R_(c, 'r1_rescue_status'))
    count('FE6 strand pattern: step-03 rule x strict rule (classes)', lambda c: (R_(c, 'stretch_strand_pattern') or 'untestable', R_(c, 'stretch_strand_pattern_strict') or 'untestable'))
    count('FE7 strand_aware_discordance (classes)', lambda c: R_(c, 'strand_aware_discordance') or 'none')
    count('FE8 inversion_point_status x strand_flip_status (classes; candidate orientation transitions, not validated inversions)', lambda c: (R_(c, 'inversion_point_status'), R_(c, 'strand_flip_status')))
    for (what, x, y), n_ in sorted(seg3.items()):
        add({'label': 'FE9 segments: label adjacent_copy -> strand_aware', 'class': 'FE9 segments: class strand-aware label -> segment strand-aware label', 'source': 'FE9 segments: source of the strand-aware reading',
             'orientation': 'FE9 segments with own tests: periodicity_orientation x step-03 strand pattern'}[what], f'{x} -> {y}' if what in ('label', 'class') else f'{x} | {y}', n_, n_segs, act)
    add('run', 'checkpoint: array batches (units)', n_batches); add('run', 'checkpoint: array batches read from an earlier interrupted run', n_resumed, n_batches)
    add('run', 'peak memory of the parent process MB', peak_mb())
    add('run', 'wall time s', f'{time.time() - t0:.0f}'); add('run', 'workers', a.workers)
    write(os.path.join(a.dest, 'evidence_summary.tsv'), ['genome', 'section', 'size_rule', 'item', 'value', 'of_total'], S)
    lc = collections.Counter(c['dec'][(2, act)]['label'] for c in C); l1 = collections.Counter(c['dec'][(1, act)]['label'] for c in C)
    print(f'{G}: {n_in} copies, {len(C)} classes, {n_segs} segments ({own_n} with own tests); labels ({act}) v2: ' + ', '.join(f'{k} {lc[k]}' for k in LABELS) + '; v1 fixedlag: ' + ', '.join(f'{k} {l1[k]}' for k in LABELS)
          + f'; wall time {time.time() - t0:.0f} s; {a.dest}')
    cpa.finish()
    if n_in != n_seg_copies:
        print(f'!! fork_evidence: {n_in} copies read, {n_seg_copies} in segments: copies were lost (stop)', file=sys.stderr); sys.exit(3)


if __name__ == '__main__':
    main()
