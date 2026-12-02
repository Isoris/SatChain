#!/usr/bin/env python3
"""
03_monomer_copies.py  --  iterative multi-consensus decomposition.

The naive form of this step, one consensus per array, fails whenever an array is
heterogeneous. If an array contains

    A A A B A A C B A A          or        A A A A A A | B B B B B B

then a single consensus X lands between A and B and is neither. Every copy then
scores badly against it. That is exactly what produced the 66-69% arrays in the
first pass, while homogeneous arrays reached 90-96%.

So the loop is:

    approximate period (prior, NOT a fixed copy length)
      -> provisional indel-aware boundaries (StringDecomposer, one seed)
      -> extract copies, normalise orientation and circular phase
      -> cluster copies into monomer CLASSES
      -> consensus per class  => a monomer LIBRARY, not a single monomer
      -> re-decompose the whole array against the library
      -> repeat until boundaries and class assignments stop moving

Clustering uses identity AND coverage AND length AND completeness, not identity
alone, so that:
  - small copy-specific indels stay inside a class
  - a recurrent indel shared by many copies can define a class
  - terminal fragments are labelled truncated, never promoted to a class

Convergence currently uses repeated boundary stability. Library similarity is
reported separately but does not independently establish convergence. Class assignment stability is NOT implemented as
an independent criterion. `unresolved_fraction` is the share of array positions
not covered by a decomposer interval; it is not a confidence-filtered fraction.

2026-11-01 (audit coreA):
  CB01  StringDecomposer runs with its default 5,000-bp batches and reports the tiles of every batch-overlap zone twice
        (identical coordinates) or as partially overlapping tiles; 4-5 % of the rows of the v4.5 tables. ordered_valid_calls now
        drops exact duplicates (higher identity kept), resolves overlaps > OVL_FRAC of the shorter tile by identity and trims
        smaller overlaps (later tile's start -> previous end + 1); monomer_index is numbered on the cleaned list. The same rule is
        applied to existing tables by 03b_dedup_copies.py.
  CB19  the StringDecomposer reliability column ('?') and a trimmed start are carried into qc_flag
        (WARN_SD_unreliable, WARN_overlap_trimmed; several flags joined by ';', PASS only when no flag applies).
  CB08  03_array_status.tsv gains library_rebuilt / converged / iterations / dup_dropped / overlap_dropped / overlap_trimmed.
  CB07  period_bound_hit (low / high / no) flags arrays whose dominant-class consensus length sits at the 0.70 / 1.30 x period
        bound of the library filter (the period is a hard constraint on the unit, not a prior); --seed-multiples also tests
        per/2 and 2*per seeds and keeps the seed with the best mean identity (seed_period_bp, seed_periods_tested in the status).
  CB18  IUPAC letters in the complement table; faidx_lite.py ships with the repo.

2026-11-15 (v4.8, pilot node_profiles_pilot_2026-11-10: sweep03p S14, kadd03q S15, whole-genome run wg03r S16-S22):
  --pool-low     copies that fail the rebuild identity gate (< LIB_MIN_ID) are clustered AMONG THEMSELVES; groups >= MIN_CLASS become
                 classes P01.. (v4.7: dropped from the rebuild). Best setting of the 03p sweep (b0.3_p1_given): pooled U 19.2 -> 4.1 %.
  --kmer-rescue  additive k-mer unit rescue after the library loop (kmer_rescue.py): candidate units from canonical 15-mer recurrence
                 spacing (mode all = whole array, poor = only bases the library leaves unexplained), loop 2 with the library FROZEN plus
                 the candidates, accept/reject per candidate (support, novel bp, margin, novel >= 3 x lost, harmonic rejection). The
                 accepted view becomes the decomposition; every candidate and decision goes to 03k_candidates.tsv / 03k_library.tsv.
  ledger         every copy the last library rebuild left out, with its reason -> 03_rebuild_ledger.tsv.
  lag scan       given-period vs best-lag self-identity reported in the status (SEED_MODE 'given' stays the default).
  speed          faidx_fast.py reads the .fai (faidx_lite re-scanned 0.9 GB per worker: ~30 min over /mnt/f); arrays >= SD_BIG_BP run
                 StringDecomposer with --sd-big-threads; --mem-cap-mb admits arrays to the worker pool only while the estimated memory
                 of the running arrays stays under the cap (WSL with 6 GB).

2026-11-17 (v4.9, pilot v49_pilot_2026-11-17; both switches OFF by default = the v4.8 tables byte for byte; code in v49_fixes.py):
  --edge-fix          batch-edge copies: the tiles around every StringDecomposer batch edge (array coordinate k x 5,000 .. + 500; cut
                      at the batch limit, not at a unit boundary; CB01 only removes the duplicated ones) are replaced by the tiles of a
                      one-batch window (overlap zone +- 1.5 x the longest unit) spliced in between two boundaries both tilings share.
                      Applied to the final pass, to every pass of the k-mer rescue and to the --split-multiples pass; NOT to the
                      bootstrap iterations (their truncated tiles already fail the length band of the library rebuild).
                      03_array_status.tsv gains edge_zones / edge_spliced / edge_changed / edge_unsynced.
  --split-multiples   all | clear: hidden multiples. After the final library (and the k-mer rescue) every class consensus is tested
                      for being n x a shorter period (A_n >= 0.80; clear = A_n >= 0.85); its entry is replaced by ONE sub-unit entry
                      <class>s0 (plain multiple: sub-units interchangeable) or by its slot entries <class>s1.. (higher-order unit:
                      sub-units distinct in the copies), and one more StringDecomposer pass tiles the array with the reduced library
                      (kept only when the explained bases do not fall by more than 2 %). New tables 03_unit_reduction.tsv (per
                      reduced class, with the original unit) and 03_subunit_slots.tsv (per sub-unit copy: parent class, slot,
                      higher-order unit copy); the status gains units_reduced / reduction / explained_bp_before_ / after_reduction.
                      period_bound_hit is still judged on the unit-level library.
  unit start          (pattern 4, long insertions / deletions) step 03 never rotates a copy: tile starts come from the
                      StringDecomposer alignment. Only the report column phase_offset_bp uses a rotation search; it is read by no
                      later step. Nothing changed.
"""
import step03_defaults                    # v5.0 (2026-12-03): the default switches and options of step 03 = configuration L; must stay the first import
import argparse, csv, os, sys, subprocess, tempfile, collections, shutil, hashlib, gc
import numpy as np
import edlib

# --- clustering
CLASS_ID      = 90.0    # % identity to join a monomer class
CLASS_COV     = 0.85    # min alignment coverage of the shorter sequence
LEN_TOL       = 0.15    # max length difference within a class
MIN_CLASS     = 8       # copies needed before a class earns a library entry
MAX_CLASSES   = 12      # per array; beyond this the array is flagged, not split further
# --- orientation
ORIENT_MARGIN = 3.0
PALIN_ID      = 80.0
# --- iteration
MAX_ITER      = 5
BOUNDARY_EPS  = 2.0     # mean |delta start| in bp
STABLE_ROUNDS = 2       # consecutive rounds with boundary shift < BOUNDARY_EPS
MAX_BOOT_BP   = 150000
CLUSTER_SAMPLE = 600    # copies sampled for class discovery
# --- tile clean-up (2026-11-01, CB01) and period-bound flag (CB07)
OVL_FRAC      = 0.5     # overlap > this share of the shorter tile: keep the higher-identity tile; smaller: trim the later tile
BOUND_EPS     = 0.01    # consensus length / period within this of 0.70 or 1.30 -> period_bound_hit
MIN_SEED_PER  = 7       # smallest seed period tried by --seed-multiples
# --- v4.8 (2026-11-15): library rebuild + seed + speed; defaults reproduce v4.7 (main() sets them from the command line)
LIB_BAND      = 2 * LEN_TOL   # rebuild length window half-width (fraction of per); None = no window
LIB_MIN_ID    = 60.0          # rebuild identity gate
POOL_LOW      = False         # --pool-low: cluster gate-failing copies among themselves -> classes P01..
SEED_MODE     = 'given'       # 'given' | 'lagscan'
LAG_MIN, LAG_MAX, LAG_TOL = 30, 3000, 2.0
SD_BIG_BP     = 300000        # arrays this long or longer ...
SD_BIG_T      = 1             # ... run StringDecomposer with this many threads (--sd-big-threads)
KMER_RESCUE   = None          # --kmer-rescue all | poor
# --- v4.9 (2026-11-17): both OFF = v4.8 behaviour (v49_fixes.py is then never imported)
EDGE_FIX      = False         # --edge-fix
SPLIT_MULT    = None          # --split-multiples all | clear
# --- 2026-11-21 under-detection fixes (extras/underdetected_2026-11-20/REPORT.md), environment switches, default OFF = unchanged:
#   SATCHAIN_F3=1  rebuild guard: MIN_CLASS for the rebuild = min(MIN_CLASS, max(4, half the in-band copies)) (small arrays), and when
#                  no C class reaches it the current C entries (the seed) stay in the library next to any pooled classes (before, a
#                  library of pooled flank classes alone replaced the seed: Gar_SAT00242 336 bp x 7.8 copies at 98 % tiled at 55 %)
#   SATCHAIN_F1=1  out-of-band pooling: copies outside [1 - LIB_BAND, 1 + LIB_BAND] x period are clustered among themselves into
#                  classes B01.. (they were dropped: units of 21 / 26 bp inside a 40-bp array never got a class)
F3_GUARD      = os.environ.get('SATCHAIN_F3', '0') == '1'
F1_OUTBAND    = os.environ.get('SATCHAIN_F1', '0') == '1'
#   SATCHAIN_SEED_UNITS=<tsv>  detector-seeded classes (2026-11-21): units of an independent tandem detector found inside the array
#                  (table array_id, unit, ...; satchain_v4.9_2026-11-18/run/detector_seeds_2026-11-21/seeds_<G>.tsv) are added to the final
#                  library as classes D01.. when no class of the library already matches them (length within 30 %, >= 80 % circular
#                  identity), and when it is not a sub-unit of a longer class (>= 90 % inside a class >= 1.7 x longer; such units are
#                  handled by the hidden-multiple step). Recovers short real units outside the seed-period band (Mac_SAT01513 21 / 26 bp). Unset = off.
SEED_UNITS    = os.environ.get('SATCHAIN_SEED_UNITS', '')
_SEEDS        = None
# --- v5.0 (2026-12-03, configuration L; lane L10 pilot of 2026-12-01, ported by lane L25): tracts at seed time, detector seeds as tested
#     candidates, bp-weighted trial choice (seedfix.py); defaults = step03_defaults.py, configuration B = old switch values; sd_fast.py = same decomposition without the slow
#     post-processing of the StringDecomposer wrapper (SATCHAIN_SD_FAST=1); _ph() = wall clock per operation -> 03_profile.tsv
import seedfix, sd_fast
import time as _time


def _ph(name):
    """profile: close the running operation, open `name`; per operation [wall s, SD calls, SD wall s, dp wall s, cache hits]"""
    p = _W.setdefault('prof', {}); now = _time.perf_counter(); cur = _W.get('phase')
    if cur is not None: p.setdefault(cur, [0.0, 0, 0.0, 0.0, 0])[0] += now - _W.get('phase_t0', now)
    _W['phase'] = name; _W['phase_t0'] = now


def lag_identity(s, L):
    """share of positions i with s[i] == s[i+L] (1.0 when the stretch is too short to test, so the seed is suppressed as before)"""
    if not s or len(s) <= 2 * L: return 1.0
    a = np.frombuffer(s.encode(), dtype=np.uint8); return float((a[:-L] == a[L:]).mean())


def detector_seeds(aid):
    global _SEEDS
    if not SEED_UNITS: return []
    if _SEEDS is None:
        _SEEDS = collections.defaultdict(list)
        with open(SEED_UNITS) as fh:
            h = next(fh).rstrip('\n').split('\t'); ia, iu = h.index('array_id'), h.index('unit')
            iq = h.index('stretch_seq') if 'stretch_seq' in h else None
            for l in fh:
                f = l.rstrip('\n').split('\t'); u = f[iu].upper()
                if not 10 <= len(u) <= 99: continue          # freeze 2 (G2): seeds only for units of 10-99 bp; longer units stay with the split step
                _SEEDS[f[ia]].append((u, f[iq].upper() if iq is not None else ''))
    return _SEEDS.get(aid, [])

# 2026-11-01 (CB18): IUPAC letters complement too (R<->Y, K<->M, B<->V, D<->H, S/W/N self)
COMP = str.maketrans('ACGTNRYKMBVDHSWacgtnrykmbvdhsw', 'TGCANYRMKVBHDSWtgcanyrmkvbhdsw')
# COMPARISON RECOMMENDATION [DESIGN_ONLY]: Keep reverse-complement primitive; validate orientation on palindromic and IUPAC-containing copies.
def rc(s): return s.translate(COMP)[::-1]
# COMPARISON RECOMMENDATION [DESIGN_ONLY]: Keep sequence GC as descriptive; separately report masked/ambiguous base fraction.
def gc_(s): return (s.count('G') + s.count('C')) / max(1, len(s))


# COMPARISON RECOMMENDATION [DESIGN_ONLY]: Preserve ordered_valid_calls behavior while comparing same-grain outputs, provenance and boundary conditions.
def ordered_valid_calls(calls, array_length, stats=None):
    """Preserve observed genomic order; fail rather than silently misplace copies.
    2026-11-01 (CB01): StringDecomposer (default batch 5,000 bp) reports the tiles of each batch-overlap zone twice (identical
    coordinates) or as partially overlapping tiles. Exact duplicates are dropped (the higher-identity row is kept); an overlap larger
    than OVL_FRAC of the shorter tile keeps the higher-identity tile; a smaller overlap trims the later tile's start to the previous
    end + 1 (its identity stays the StringDecomposer value of the untrimmed tile). Tiles are lists of strings (SD columns: seq, monomer,
    start, end, identity, ...); only start is modified, on a copy. stats (dict, optional) receives dup_dropped / overlap_dropped /
    overlap_trimmed counts and 'trimmed' = set of (start, end) of trimmed tiles."""
    ordered = sorted(calls, key=lambda f: (int(f[2]), int(f[3])))
    for f in ordered:
        start, end = int(f[2]), int(f[3])  # StringDecomposer: inclusive end
        if start < 0 or end < start or end >= array_length:
            raise ValueError(f'invalid StringDecomposer interval [{start},{end}] in length={array_length}')
    st = stats if stats is not None else {}
    for k in ('dup_dropped', 'overlap_dropped', 'overlap_trimmed'): st.setdefault(k, 0)
    st.setdefault('trimmed', set())
    kept = []
    for f in ordered:
        f = list(f); s, e = int(f[2]), int(f[3]); drop = False
        while kept:
            p = kept[-1]; ps, pe = int(p[2]), int(p[3])
            if s > pe: break                                            # no overlap with the last kept tile
            if s == ps and e == pe:                                     # exact duplicate: keep the higher identity
                st['dup_dropped'] += 1
                if float(f[4]) > float(p[4]): kept[-1] = f
                drop = True; break
            ov = pe - s + 1
            if ov > OVL_FRAC * min(e - s + 1, pe - ps + 1):             # large overlap: keep the higher-identity tile
                st['overlap_dropped'] += 1
                if float(f[4]) > float(p[4]): kept.pop(); continue      # re-check f against the tile before
                drop = True; break
            f[2] = str(pe + 1); s = pe + 1; st['overlap_trimmed'] += 1  # small overlap: trim the later tile
            st['trimmed'].add((s, e)); break
        if not drop: kept.append(f)
    return kept


# COMPARISON RECOMMENDATION [DESIGN_ONLY]: Preserve nearest_boundary_shift behavior while comparing same-grain outputs, provenance and boundary conditions.
def nearest_boundary_shift(previous, current):
    """None means shift cannot be assessed (empty/insufficient calls)."""
    if not previous or not current:
        return None
    ps = np.sort(np.asarray(previous, dtype=np.int64))
    cs = np.asarray(current, dtype=np.int64)
    j = np.searchsorted(ps, cs)
    left = ps[np.maximum(j - 1, 0)]
    right = ps[np.minimum(j, len(ps) - 1)]
    return float(np.minimum(np.abs(cs - left), np.abs(cs - right)).mean())


# COMPARISON RECOMMENDATION [DESIGN_ONLY]: Keep StringDecomposer placement as primary; compare its boundaries with independent builtin/TRASH/ArraySplitter results at the same array_id.
def run_sd(seq_fa, mono_fa, outdir, second_best=False, batch=None):
    # PILOT: timed; rows of an identical call reused across pilot configurations (sd_fast.CACHE); fast path = the same dp binary
    t0 = _time.perf_counter(); tm = {}; hit = 0
    key = (sd_fast.key_of(seq_fa, mono_fa, batch) + ('F' if sd_fast.FAST else 'W')) if sd_fast.CACHE else None
    rows = sd_fast.cached(key) if key else None
    if rows is not None: hit = 1
    else:
        if sd_fast.FAST and second_best: rows = sd_fast.run(seq_fa, mono_fa, outdir, _W.get('sd_t', 1), batch, tm)
        else: rows = _run_sd_wrapper(seq_fa, mono_fa, outdir, second_best, batch)
        if key: sd_fast.store(key, rows)
    v = _W.setdefault('prof', {}).setdefault(str(_W.get('phase')) + ('|edge_windows' if batch else '|sd'), [0.0, 0, 0.0, 0.0, 0])
    v[1] += 1; v[2] += _time.perf_counter() - t0; v[3] += tm.get('dp_s', 0.0); v[4] += hit
    return [list(r) for r in rows]


def _run_sd_wrapper(seq_fa, mono_fa, outdir, second_best=False, batch=None):
    os.makedirs(outdir, exist_ok=True)
    cmd = ['stringdecomposer', seq_fa, mono_fa, '-o', outdir, '-t', str(_W.get('sd_t', 1))]   # v4.8: SD_BIG_T for big arrays
    if second_best: cmd.append('--second-best')
    if batch: cmd += ['-b', str(int(batch))]                                               # v4.9: one-batch windows of --edge-fix
    subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
    return [l.rstrip('\n').split('\t')
            for l in open(os.path.join(outdir, 'final_decomposition.tsv'))]


# COMPARISON RECOMMENDATION [DESIGN_ONLY]: Keep rotation/strand-aware recognition; benchmark edlib normalization, unequal length, true cyclic offset/strand estimates.
def circ_match(a, b):
    """rotation- and strand-invariant identity + coverage of a against b"""
    best = (0.0, 0.0, '+')
    for st, bb in (('+', b), ('-', rc(b))):
        r = edlib.align(a, bb + bb, mode='HW')
        if r['editDistance'] < 0: continue
        pid = 100.0 * (1 - r['editDistance'] / len(a))
        cov = min(1.0, len(a) / max(1, len(bb)))
        if pid > best[0]: best = (pid, cov, st)
    return best


# COMPARISON RECOMMENDATION [DESIGN_ONLY]: Keep identity+coverage+length gates; fan out threshold sensitivity and alternative linkage models.
def same_class(a, b):
    if abs(len(a) - len(b)) > LEN_TOL * max(len(a), len(b)):
        return False
    pid, cov, _ = circ_match(a, b)
    return pid >= CLASS_ID and cov >= CLASS_COV


# COMPARISON RECOMMENDATION [DESIGN_ONLY]: Keep local per-array classes; test overflow MAX_CLASSES=12 without forced merging and compare greedy vs hierarchical clustering.
def cluster_copies(copies):
    """greedy on LENGTH-ordered seeds (longest copy first; the docstring said frequency-ordered until 2026-11-10, R2); returns
    member-index lists, largest class first"""
    order = sorted(range(len(copies)), key=lambda i: -len(copies[i]))
    reps, lab = [], [-1] * len(copies)
    for i in order:
        hit = -1
        for k, ri in enumerate(reps):
            if same_class(copies[i], copies[ri]):
                hit = k; break
        if hit < 0:
            if len(reps) >= MAX_CLASSES:
                hit = int(np.argmin([edlib.align(copies[i], copies[r], mode='NW')['editDistance']
                                     for r in reps]))
            else:
                reps.append(i); hit = len(reps) - 1
        lab[i] = hit
    groups = collections.defaultdict(list)
    for i, l in enumerate(lab): groups[l].append(i)
    return [g for _, g in sorted(groups.items(), key=lambda kv: -len(kv[1]))]


# COMPARISON RECOMMENDATION [DESIGN_ONLY]: REVIEW: first explicitly phase-register rotations/strand per member, then align indels; test against varied-start synthetic copies.
def consensus_of(members, ref):
    L = len(ref)
    cnt = [collections.Counter() for _ in range(L)]
    for m in members:
        r = edlib.align(m, ref, task='path', mode='NW')
        ni = edlib.getNiceAlignment(r, m, ref)
        ci = 0
        for x, y in zip(ni['query_aligned'], ni['target_aligned']):
            if y == '-': continue
            if ci < L and x != 'N': cnt[ci][x] += 1      # N never votes
            ci += 1
    return ''.join(cnt[i].most_common(1)[0][0]
                   if cnt[i] and cnt[i].most_common(1)[0][0] != '-' else ref[i]
                   for i in range(L))


COLUMNS = ['assembly_id','species','haplotype','array_id','monomer_id','chrom',
           'genomic_start_0based','genomic_end','array_relative_start','array_relative_end',
           'monomer_index','expected_period_bp','observed_length_bp',
           'strand','strand_status','reverse_complemented','phase_offset_bp',
           'family_id','subfamily_id','monomer_class','consensus_version',
           'best_alignment_identity','second_best_family_identity','orientation_margin',
           'class_margin','divergence','matches','mismatches','insertions','deletions',
           'complete_or_truncated','boundary_copy','AT_percent','GC_percent',
           'sequence_sha1','source_tool','tool_version','run_id','qc_flag','sequence']


# COMPARISON RECOMMENDATION [DESIGN_ONLY]: Preserve iterative per-array library bootstrap; compare fixed seed vs multiple seeds and validate convergence, skipped-array inventory, complete physical paths.
# FIX v4.5.1: the per-array bootstrap is a pure function of (array row, genome),
# so arrays are distributed over a process pool (--threads workers, SD -t 1
# each). The parent writes rows in array order and checkpoints per array, as
# before. A failure in one array is recorded as FAILED:<reason> in
# 03_array_status.tsv instead of aborting the whole step.
_W = {'fai': None, 'chrom': None, 'seq': None, 'tag': None, 'run_id': None, 'seed_multiples': False}
STATUS_EXTRA = ['library_rebuilt', 'converged', 'iterations', 'period_bound_hit', 'seed_period_bp', 'seed_periods_tested',
                'dup_dropped', 'overlap_dropped', 'overlap_trimmed',     # 2026-11-01 (CB07 / CB08 / CB01) columns of 03_array_status.tsv
                'given_period_selfid', 'lag_best_bp', 'lag_best_selfid', 'lag_unit_bp', 'pool_classes', 'sd_threads',
                'kmer_candidates', 'kmer_accepted', 'explained_bp_library', 'explained_bp_final']   # v4.8 (2026-11-15)


def _worker_init(genome, tag, run_id, seed_multiples=False, settings=None):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from faidx_fast import Fai        # v4.8: reads the .fai; falls back to faidx_lite without one
    _W['fai'] = Fai(genome); _W['tag'] = tag; _W['run_id'] = run_id; _W['seed_multiples'] = seed_multiples
    for k, v in (settings or {}).items(): globals()[k] = v      # v4.8: pool / band / seed / rescue settings reach spawned workers


# COMPARISON RECOMMENDATION [DESIGN_ONLY]: Cache by chromosome; verify faidx index, coordinate convention and checksum on per-array extraction.
def _chromseq(c):
    if _W['chrom'] != c:
        _W['seq'] = None; _W['chrom'] = c; _W['seq'] = _W['fai'].get(c)
    return _W['seq']


def lag_scan(seq):
    """v4.8: ungapped self-identity (%) at every lag LAG_MIN..LAG_MAX (N positions ignored); returns (best lag, its identity,
    unit = shortest lag within LAG_TOL of the best, identity function)"""
    a = np.frombuffer(seq.encode(), dtype=np.uint8); ok = a != ord('N'); hi = min(LAG_MAX, len(seq) // 3)
    lags = np.arange(LAG_MIN, max(LAG_MIN + 1, hi + 1)); idn = np.zeros(len(lags))
    for k, L in enumerate(lags):
        if L >= len(a): break
        m = ok[:-L] & ok[L:]; idn[k] = 100.0 * ((a[:-L] == a[L:]) & m).sum() / max(1, m.sum())
    best = int(lags[idn.argmax()]); unit = int(lags[np.argmax(idn >= idn.max() - LAG_TOL)])
    f = lambda L: float(idn[L - LAG_MIN]) if LAG_MIN <= L <= lags[-1] else float('nan')
    return best, float(idn.max()), unit, f


def _decompose_at(aid, full, boot, per, fa, tmp, sub):
    """bootstrap loop + final pass at ONE seed period (2026-11-01: split out of decompose_array so that --seed-multiples can
    try per/2 and 2*per). Returns dict: status (None = ok, else a SKIPPED_* code), library, iters (trace rows), dec (final
    cleaned tiles), it (last iteration index), rebuilt, conv, stats (tile clean-up of the final pass), mean_id."""
    res = {'status': None, 'library': [], 'iters': [], 'dec': [], 'it': 0, 'rebuilt': False, 'conv': False, 'stats': {},
           'mean_id': float('nan'), 'per': per, 'ledger': [], 'pool_classes': 0}
    # SATELLITE v4.2 SOURCE CLARIFICATION: seed is NOT the TRF motif.
    # It comes from the Step-02 lag-scan period, selecting an actual
    # genome window with high identity to its neighbor one period away.
    # StringDecomposer then infers flexible boundaries using sequence
    # alignment; the seed interval does NOT enforce uniform copy length.
    # (seed alternatives: scripts/29_seed_ensemble_pilot.py)
    # ---- seed: best next-copy window; period is a PRIOR for the seed only (CB07: the library filter below then locks the
    # unit to [0.70, 1.30] x per; see period_bound_hit)
    _ph('seed_window')
    arr = np.frombuffer(boot.encode(), dtype=np.uint8)
    # FIX v4.5.1: a seed may not contain N (assembly gaps inside the
    # scan interval produced all-N consensuses on the Gar run)
    isN = np.concatenate(([0], np.cumsum(arr == ord('N'))))
    bi, bv = -1, -1.0
    for i in range(0, min(len(boot) - 2 * per, 60000), max(1, per // 4)):
        if isN[i + 2 * per] - isN[i] > 0: continue
        v = (arr[i:i + per] == arr[i + per:i + 2 * per]).mean()
        if v > bv: bv, bi = v, i
    if bi < 0:
        res['status'] = 'SKIPPED_N_MASKED_NO_CLEAN_SEED'; return res
    library = [('C01', boot[bi:bi + per])]
    _ph('bootstrap')

    prev_starts, prev_lab = None, None
    prev_libsim = float('nan')
    stable = 0
    conv = False
    rebuilt = False
    for it in range(MAX_ITER):
        mf = os.path.join(tmp, f'lib{sub}.fa')
        with open(mf, 'w') as fh:
            for nm, s in library: fh.write(f'>{nm}\n{s}\n')
        dec = ordered_valid_calls(
            run_sd(fa, mf, os.path.join(tmp, f'sd{sub}'), second_best=True), len(full))

        starts, copies, labs, ids = [], [], [], []
        for f in dec:
            idn = float(f[4])
            s0, e0 = int(f[2]), int(f[3])
            mono = f[1]; revf = mono.endswith("'")
            cpy = full[s0:e0 + 1]
            if revf: cpy = rc(cpy)
            starts.append(s0); copies.append(cpy)
            labs.append(mono.rstrip("'")); ids.append(idn)
        iv = sorted(zip(starts, [s + len(c) for s, c in zip(starts, copies)]))
        mg = []
        for s_, e_ in iv:
            if mg and s_ <= mg[-1][1]: mg[-1][1] = max(mg[-1][1], e_)
            else: mg.append([s_, e_])
        covered = sum(e_ - s_ for s_, e_ in mg)
        unres = max(0.0, 1.0 - covered / max(1, len(full)))

        shift = float('nan'); stab = float('nan')
        if prev_starts is not None:
            dshift = nearest_boundary_shift(prev_starts, starts)
            if dshift is not None: shift = dshift
            stab = prev_libsim
            # boundaries are what every downstream step consumes, so
            # convergence is declared on boundary stability, not on the
            # library churning between an equivalent set of classes
            stable = stable + 1 if np.isfinite(shift) and shift < BOUNDARY_EPS else 0
            conv = stable >= STABLE_ROUNDS
        res['iters'].append([aid, it, len(library), len(copies),
                             round(float(np.mean(ids)), 2) if ids else 'NA',
                             ('NA' if shift != shift else round(shift, 2)),
                             ('NA' if stab != stab else round(stab, 4)),
                             round(unres, 4), int(conv)])
        if conv or it == MAX_ITER - 1:
            break

        # ---- rebuild the library: cluster copies into monomer CLASSES
        # v4.8: same filter as v4.7 (identity >= 60, length in [0.70, 1.30] x per, <= 5 % N) with each limit a constant; every copy left
        # out goes to the ledger with its reason; with POOL_LOW the gate-failing copies are clustered among themselves (classes P01..)
        gk, low, ledger, oob = [], [], {}, []
        for k_, (c, i2) in enumerate(zip(copies, ids)):
            if c.count('N') > 0.05 * len(c): ledger[k_] = 'N_bases'
            elif LIB_BAND is not None and abs(len(c) - per) > LIB_BAND * per:
                ledger[k_] = 'length_out_of_band'
                if F1_OUTBAND and i2 >= LIB_MIN_ID and len(c) >= 8: oob.append(k_)
            elif i2 < LIB_MIN_ID: ledger[k_] = 'low_identity'; low.append(k_)
            else: gk.append(k_)
        def _sample(idx):
            return idx if len(idx) <= CLUSTER_SAMPLE else [idx[i] for i in np.linspace(0, len(idx) - 1, CLUSTER_SAMPLE).astype(int)]
        newlib = []; npool = 0
        mcl = min(MIN_CLASS, max(4, len(gk) // 2)) if F3_GUARD else MIN_CLASS
        if len(gk) >= mcl:
            sk = _sample(gk); groups = cluster_copies([copies[k_] for k_ in sk])
            for gi, g in enumerate(groups, 1):
                if len(g) < mcl:
                    for i in g: ledger[sk[i]] = 'class_below_MIN_CLASS'
                    continue
                mem = [copies[sk[i]] for i in g]
                newlib.append((f'C{gi:02d}', consensus_of(mem, mem[len(mem) // 2])))
        if POOL_LOW and len(low) >= MIN_CLASS:
            sk = _sample(low); groups = cluster_copies([copies[k_] for k_ in sk])
            for g in groups:
                if len(g) < MIN_CLASS: continue
                npool += 1; mem = [copies[sk[i]] for i in g]
                for i in g: ledger[sk[i]] = 'low_identity_pooled'
                newlib.append((f'P{npool:02d}', consensus_of(mem, mem[len(mem) // 2])))
        if F1_OUTBAND and len(oob) >= MIN_CLASS:                       # 2026-11-21 F1: out-of-band copies get their own classes
            sk = _sample(oob); groups = cluster_copies([copies[k_] for k_ in sk]); nb = 0
            for g in groups:
                if len(g) < MIN_CLASS: continue
                nb += 1; mem = [copies[sk[i]] for i in g]
                for i in g: ledger[sk[i]] = 'length_out_of_band_pooled'
                newlib.append((f'B{nb:02d}', consensus_of(mem, mem[len(mem) // 2])))
        if F3_GUARD and newlib and not any(nm.startswith('C') for nm, _ in newlib):   # 2026-11-21 F3: keep the seed / current C classes
            newlib = [(nm, sq) for nm, sq in library if nm.startswith('C')] + newlib
        res['ledger'] = [(starts[k_], starts[k_] + len(copies[k_]), len(copies[k_]), round(ids[k_], 2), labs[k_], why) for k_, why in sorted(ledger.items())]
        res['pool_classes'] = npool
        if not newlib:
            break                      # CB08: the raw seed stays the whole library (library_rebuilt = no)
        # library similarity: how much did the consensus set actually move?
        if len(newlib) == len(library):
            sims = []
            for (_, o), (_, n2) in zip(library, newlib):
                d = edlib.align(o, n2 + n2, mode='HW')['editDistance']
                sims.append(max(0.0, 1 - d / len(o)))
            prev_libsim = float(np.mean(sims))
        else:
            prev_libsim = 0.0
        # High library similarity alone is not evidence that the
        # source-coordinate boundaries are stable. Keep iterating
        # until the boundary criterion is satisfied or MAX_ITER hits.
        library = newlib; rebuilt = True
        prev_starts, prev_lab = starts, labs

    # ---- 2026-11-21: detector-seeded classes (SATCHAIN_SEED_UNITS) join the final library when no class matches them
    _ph('final_pass')
    nd = 0
    for u, st in detector_seeds(aid):
        if any(abs(len(u) - len(sq)) <= 0.3 * len(sq) and circ_match(u, sq)[0] >= 80.0 for _, sq in library): continue
        # sub-unit of a longer class only when the longer period fits the seed's own stretch about as well as the seed period
        # (freeze 2, G2 containment audit: 859 of 2,278 suppressed seeds were legitimate nested shorter repeats)
        if any(len(sq) >= 1.7 * len(u) and circ_match(u, sq)[0] >= 90.0 and lag_identity(st, len(sq)) >= lag_identity(st, len(u)) - 0.05 for _, sq in library): continue
        if seedfix.SEED_ADMIT == 'tested': res.setdefault('dcand', []).append(u); continue      # PILOT: judged after the k-mer rescue
        nd += 1; library = library + [(f'D{nd:02d}', u)]
    res['detector_seeded'] = nd
    # ---- final pass, library fixed
    mf = os.path.join(tmp, f'lib_final{sub}.fa')
    with open(mf, 'w') as fh:
        for nm, s in library: fh.write(f'>{nm}\n{s}\n')
    st = {}
    dec = ordered_valid_calls(
        run_sd(fa, mf, os.path.join(tmp, f'sdf{sub}'), second_best=True), len(full), st)
    if EDGE_FIX:                                      # v4.9: batch-edge tiles replaced by one-batch window tiles
        import v49_fixes
        dec = v49_fixes.edge_fix(sys.modules[__name__], fa, library, tmp, f'f{sub}', dec, st)
    res.update(library=library, dec=dec, it=it, rebuilt=rebuilt, conv=conv, stats=st,
               mean_id=(float(np.mean([float(f[4]) for f in dec])) if dec else float('nan')),
               mean_id_bp=(float(np.average([float(f[4]) for f in dec], weights=[int(f[3]) - int(f[2]) + 1 for f in dec])) if dec else float('nan')))
    return res


def decompose_array(r):
    """one array -> dict(aid, status, iters, cons, mono, nlib, extra); never raises"""
    aid = r['array_id']; tag = _W['tag']; run_id = _W['run_id']
    out = {'aid': aid, 'status': 'NOT_PROCESSED', 'iters': [], 'cons': [], 'mono': [], 'nlib': 0,
           'extra': {k: 'NA' for k in STATUS_EXTRA}, 'ledger': [], 'kcand': [], 'klib': [], 'red': [], 'slots': []}
    try:
        chrom = r['chrom']; st = int(r['start_0based']); en = int(r['end'])
        per = int(r['period_mode_bp'])
        if per <= 0 or en <= st:
            out['status'] = 'INVALID_PERIOD_OR_INTERVAL'; return out
        _W['prof'] = {}; _W['phase'] = None; _ph('genome_read')
        full = _chromseq(chrom)[st:en]
        tr = None; full_raw = full; ttrim = set()
        _ph('tract_scan')
        if seedfix.TRACTS:                                # PILOT: tract-dominated regions masked before the seed is chosen
            tr = seedfix.tract_regions(full, per); full = tr['masked']
        _ph('setup')
        boot = full[:MAX_BOOT_BP]
        if len(boot) < 3 * per:
            out['status'] = 'SKIPPED_FEWER_THAN_THREE_PERIODS'; return out
        tmp = tempfile.mkdtemp(prefix='sd_')
        try:
            fa = os.path.join(tmp, 'arr.fa')
            with open(fa, 'w') as seq_out:
                seq_out.write(f'>{aid}\n{full}\n')
            _W['sd_t'] = SD_BIG_T if len(full) >= SD_BIG_BP else 1      # v4.8
            gper = per
            _ph('lag_scan')
            lb, lbi, lu, lf = lag_scan(boot)              # v4.8: always reported; used as the seed only when SEED_MODE = lagscan
            out['extra'].update(given_period_selfid=round(lf(gper), 2), lag_best_bp=lb, lag_best_selfid=round(lbi, 2), lag_unit_bp=lu,
                                sd_threads=_W['sd_t'])
            if SEED_MODE == 'lagscan' and len(boot) >= 3 * lu: per = lu
            # 2026-11-01 (CB07): --seed-multiples tries per/2 and 2*per as well and keeps the seed with the best mean identity
            periods = [per]
            if _W['seed_multiples']:
                periods += [p for p in (per // 2, 2 * per) if p >= MIN_SEED_PER and len(boot) >= 3 * p]
            trials = [_decompose_at(aid, full, boot, p, fa, tmp, k) for k, p in enumerate(periods)]
            ok = [t for t in trials if t['status'] is None]
            out['extra']['seed_periods_tested'] = ','.join(f"{t['per']}:{t['mean_id']:.2f}" if t['status'] is None
                                                           else f"{t['per']}:{t['status']}" for t in trials)
            if not ok:
                if not (tr and tr['regions']): out['status'] = trials[0]['status']; return out
                ok = [dict(per=per, library=[], dec=[], it=0, iters=[], rebuilt=False, conv=False, stats={}, ledger=[], pool_classes=0,
                           mean_id=float('nan'), mean_id_bp=float('nan'))]      # PILOT: every clean seed window lies in a tract region
            _tk = 'mean_id_bp' if seedfix.TRIAL_BPW else 'mean_id'
            best = max(ok, key=lambda t: (t[_tk] if t[_tk] == t[_tk] else -1.0))
            per = best['per']; library = best['library']; dec = best['dec']; it = best['it']
            out['iters'] = best['iters']
            out['extra'].update(library_rebuilt='yes' if best['rebuilt'] else 'no', converged='yes' if best['conv'] else 'no',
                                iterations=it + 1, seed_period_bp=per,
                                dup_dropped=best['stats'].get('dup_dropped', 0), overlap_dropped=best['stats'].get('overlap_dropped', 0),
                                overlap_trimmed=best['stats'].get('overlap_trimmed', 0))
            out['ledger'] = [(st + a_, st + b_, L_, i_, c_, w_) for a_, b_, L_, i_, c_, w_ in best['ledger']]
            out['extra']['pool_classes'] = best['pool_classes']
            stats_final = best['stats']
            _ph('kmer_rescue')
            if KMER_RESCUE and (dec or tr is None):       # v4.8: additive k-mer unit rescue (library frozen; see kmer_rescue.py)
                import kmer_rescue
                kr = kmer_rescue.rescue(sys.modules[__name__], aid, full, fa, tmp, library, dec, KMER_RESCUE)
                library, dec, stats_final = kr['library'], kr['dec'], (kr['stats'] or best['stats'])
                out['kcand'] = [[aid, chrom, st, en] + row for row in kr['cand_rows']]
                out['klib'] = [[aid, chrom, st, en] + row for row in kr['lib_rows']]
                out['extra'].update(kmer_candidates=kr['n_candidates'], kmer_accepted=','.join(kr['accepted']) or 'none',
                                    explained_bp_library=kr['explained_library'], explained_bp_final=kr['explained_final'],
                                    dup_dropped=stats_final.get('dup_dropped', 0), overlap_dropped=stats_final.get('overlap_dropped', 0),
                                    overlap_trimmed=stats_final.get('overlap_trimmed', 0))
            _ph('seed_test')
            if seedfix.SEED_ADMIT == 'tested' and best.get('dcand') and dec:      # PILOT: propose / test / accept, as the k-mer candidates
                sr = seedfix.test_seeds(sys.modules[__name__], aid, full, fa, tmp, library, dec, best['dcand'])
                library, dec = sr['library'], sr['dec']; stats_final = sr['stats'] or stats_final
                out['kcand'] += [[aid, chrom, st, en] + row for row in sr['cand_rows']]
                out['klib'] += [[aid, chrom, st, en] + row for row in sr['lib_rows']]
                out['extra'].update(seeds_tested=sr['n_candidates'], seeds_accepted=','.join(sr['accepted']) or 'none', explained_bp_final=sr['explained_final'],
                                    dup_dropped=stats_final.get('dup_dropped', 0), overlap_dropped=stats_final.get('overlap_dropped', 0),
                                    overlap_trimmed=stats_final.get('overlap_trimmed', 0))
            _ph('status')
            trimmed = stats_final.get('trimmed', set())
            libd = dict(library)
            classcount = collections.Counter()
            for f in dec: classcount[f[1].rstrip("'")] += 1
            ntot = sum(classcount.values())
            # CB07: dominant-class consensus length against the [0.70, 1.30] x period bound of the library filter
            lcc = collections.Counter({c: v for c, v in classcount.items() if not c.startswith('K')})   # v4.8: k-mer units are not bound by per
            if lcc:
                ratio = len(libd[lcc.most_common(1)[0][0]]) / per
                out['extra']['period_bound_hit'] = ('low' if ratio <= 1 - 2 * LEN_TOL + BOUND_EPS else
                                                    'high' if ratio >= 1 + 2 * LEN_TOL - BOUND_EPS else 'no')
            slotinfo = {}
            if EDGE_FIX:
                out['extra'].update({k: stats_final.get(k, 'NA') for k in ('edge_zones', 'edge_spliced', 'edge_changed', 'edge_unsynced', 'edge_error')})
            _ph('hidden_multiples')
            if SPLIT_MULT and (dec or tr is None):        # v4.9: units that are n x a shorter period -> sub-unit entries, one more pass
                import v49_fixes
                rd = v49_fixes.reduce_multiples(sys.modules[__name__], aid, full, fa, tmp, library, dec, SPLIT_MULT)
                out['red'] = [[aid, chrom, st, en] + row for row in rd['rows']]
                out['extra'].update(units_reduced=rd['n_reduced'], reduction=rd['decision'],
                                    explained_bp_before_reduction=rd['explained_before'], explained_bp_after_reduction=rd['explained_after'])
                if rd['applied']:
                    library, dec, stats_final, slotinfo = rd['library'], rd['dec'], rd['stats'], rd['slotinfo']
                    trimmed = stats_final.get('trimmed', set()); libd = dict(library)
                    classcount = collections.Counter(f[1].rstrip("'") for f in dec); ntot = sum(classcount.values())
                    out['extra'].update(dup_dropped=stats_final.get('dup_dropped', 0), overlap_dropped=stats_final.get('overlap_dropped', 0),
                                        overlap_trimmed=stats_final.get('overlap_trimmed', 0))
                    if EDGE_FIX:
                        out['extra'].update({k: stats_final.get(k, 'NA') for k in ('edge_zones', 'edge_spliced', 'edge_changed', 'edge_unsynced', 'edge_error')})

            _ph('tables')
            if tr is not None:                            # PILOT: raw sequence back; kept regions re-inserted as tract / interruption tiles
                full = full_raw
                if tr['regions']:
                    sp = seedfix.splice(sys.modules[__name__], aid, full, dec, libd, tr)
                    dec, ttrim = sp['dec'], sp['trimmed']; library = list(library) + sp['classes']; libd = dict(library)
                    classcount = collections.Counter(f[1].rstrip("'") for f in dec); ntot = sum(classcount.values())
                out['extra'].update(tr['status'])
            for nm, cs in library:
                palin = 100 * (1 - edlib.align(cs, rc(cs) + rc(cs), mode='HW')['editDistance'] / len(cs))
                out['cons'].append([aid, chrom, st, en, nm, f'{aid}_{nm}_v{it+1}',
                                    len(cs), round(gc_(cs) * 100, 2),
                                    classcount.get(nm, 0),
                                    round(100 * classcount.get(nm, 0) / max(1, ntot), 2),
                                    round(palin, 2),
                                    'palindromic' if palin >= PALIN_ID else 'not_palindromic', cs])

            for mi, f in enumerate(dec):
                mono, s0, e0, idn = f[1], int(f[2]), int(f[3]), float(f[4])
                sb = float(f[6]) if len(f) > 6 and f[6] not in ('None', '') else -1.0
                unreliable = len(f) > 7 and f[-1].strip() == '?'      # CB19: StringDecomposer reliability column
                strand = '-' if mono.endswith("'") else '+'
                cls = mono.rstrip("'")
                cons = libd[cls]
                raw = full[s0:e0 + 1]
                oriented = rc(raw) if strand == '-' else raw
                if tr is not None and cls[0] in 'TI': cons = seedfix.tile_cons(cls, cons, oriented)
                df = edlib.align(raw, cons, mode='NW')['editDistance']
                dr = edlib.align(rc(raw), cons, mode='NW')['editDistance']
                Lm = max(len(raw), len(cons))
                omargin = abs((1 - df / Lm) - (1 - dr / Lm)) * 100
                palin = 100 * (1 - edlib.align(cons, rc(cons) + rc(cons), mode='HW')['editDistance'] / len(cons))
                sstat = ('palindromic' if palin >= PALIN_ID else
                         'resolved' if omargin >= ORIENT_MARGIN else 'ambiguous')
                al = edlib.align(oriented, cons, task='path', mode='NW')
                ni = edlib.getNiceAlignment(al, oriented, cons)
                m = ni['matched_aligned']
                L = e0 - s0 + 1
                # v4.5.1 (SAT-017, AUD L81): per-copy rotation offset = start of
                # the best infix placement of the copy in the doubled consensus
                # (0 = in phase with the class consensus)
                loc = edlib.align(oriented, cons + cons, mode='HW', task='locations')['locations']
                phase = int(loc[0][0]) % len(cons) if loc else 'NA'
                trunc = 'complete' if abs(L - len(cons)) <= LEN_TOL * len(cons) else 'truncated'
                nN = oriented.count('N')
                atp = 100 * (oriented.count('A') + oriented.count('T')) / max(1, len(oriented) - nN)   # ACGT only
                # 2026-11-01 (CB19 / CB01): qc_flag = ';'-joined warnings, PASS only when none applies
                flags = []
                if nN > 0.05 * len(oriented): flags.append('WARN_N_bases')
                elif idn < 70: flags.append('WARN_low_identity')
                if unreliable: flags.append('WARN_SD_unreliable')
                if (s0, e0) in trimmed: flags.append('WARN_overlap_trimmed')
                if (s0, e0) in ttrim: flags.append('WARN_tract_trimmed')
                if tr is not None and cls[0] == 'I': flags = ['INTERRUPTION']
                out['mono'].append([
                    tag, ('C. gariepinus' if tag.startswith('Gar') else 'C. macrocephalus'),
                    tag, aid, f'{aid}_M{mi+1:05d}', chrom,
                    st + s0, st + e0 + 1, s0, e0 + 1, mi + 1, per, L,
                    strand, sstat, 'yes' if strand == '-' else 'no', phase,
                    'unassigned', 'unassigned', cls, f'{aid}_{cls}_v{it+1}',
                    round(idn, 2), (round(sb, 2) if sb >= 0 else 'NA'),
                    round(omargin, 2), (round(abs(idn - sb), 2) if sb >= 0 else 'NA'),
                    round(100 - idn, 2), m.count('|'), m.count('.'),
                    ni['target_aligned'].count('-'), ni['query_aligned'].count('-'),
                    trunc, 'yes' if (mi == 0 or mi == len(dec) - 1) else 'no',
                    round(atp, 2), round(100 - atp, 2),
                    hashlib.sha1(oriented.encode()).hexdigest()[:16],
                    'stringdecomposer', '1.1.2', run_id,
                    (';'.join(flags) if flags else 'PASS'), oriented])
            if slotinfo:                                  # v4.9: slot and higher-order unit copy of every sub-unit copy
                out['slots'] = v49_fixes.slot_rows(aid, [(m_[4], m_[19], m_[8], m_[9], m_[13]) for m_ in out['mono']], slotinfo)
            out['status'] = 'DECOMPOSED' if dec else 'NO_MONOMER_CALLS'
            out['nlib'] = len(library)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
            _ph(None)
            out['prof'] = [[aid, en - st, k, round(v[0], 3), v[1], round(v[2], 3), round(v[3], 3), v[4]] for k, v in _W.get('prof', {}).items()]
            gc.collect()
    except Exception as ex:                       # per-array failure, step continues
        out['status'] = 'FAILED:' + type(ex).__name__ + ':' + str(ex).replace('\t', ' ').replace('\n', ' ')[:120]
        out['cons'] = []; out['mono'] = []; out['ledger'] = []; out['kcand'] = []; out['klib'] = []; out['red'] = []; out['slots'] = []
    return out


def _park(p):
    """rename p to p.stale, or p.stale2, p.stale3 ... when an earlier parked copy exists (2026-11-10, R2: os.replace onto p.stale
    destroyed the outputs parked by an earlier invalidation)"""
    q = p + '.stale'; k = 1
    while os.path.exists(q): k += 1; q = f'{p}.stale{k}'
    os.replace(p, q); return q


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--genome', required=True)
    ap.add_argument('--arrays', required=True)
    ap.add_argument('--tag', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--threads', type=int, default=1)
    ap.add_argument('--min-array-bp', type=int, default=step03_defaults.OPTIONS['min-array-bp'])
    ap.add_argument('--seed-multiples', action='store_true',
                    help='2026-11-01 (CB07): also seed at per/2 and 2*per, keep the seed with the best mean identity (3x the runtime)')
    # v5.0 (2026-12-03): defaults = configuration L (step03_defaults.py); --no-pool-low --kmer-rescue off --no-edge-fix --split-multiples off = v4.7
    ap.add_argument('--pool-low', action=argparse.BooleanOptionalAction, default=step03_defaults.OPTIONS['pool-low'], help='cluster copies failing the rebuild identity gate among themselves (classes P01..)')
    ap.add_argument('--lib-band', type=float, default=2 * LEN_TOL, help='rebuild length window half-width, fraction of the period (0 = none)')
    ap.add_argument('--seed-mode', choices=['given', 'lagscan'], default='given')
    ap.add_argument('--kmer-rescue', choices=['off', 'all', 'poor'], default=step03_defaults.OPTIONS['kmer-rescue'], help='additive k-mer unit rescue (kmer_rescue.py)')
    ap.add_argument('--sd-big-threads', type=int, default=step03_defaults.OPTIONS['sd-big-threads'], help=f'StringDecomposer threads for arrays >= {SD_BIG_BP:,} bp')
    ap.add_argument('--mem-cap-mb', type=int, default=0,
                    help='admit an array only while the estimated MB of running arrays + it stays <= this (0 = no cap); estimate '
                         '= 150 + 0.6 x kb (measured 2026-11-13: 245 kb 204 MB, 510 kb 334 MB peak RSS with the rescue)')
    # v4.9 (2026-11-17); both off = v4.8 tables
    ap.add_argument('--edge-fix', action=argparse.BooleanOptionalAction, default=step03_defaults.OPTIONS['edge-fix'], help='replace the tiles cut at StringDecomposer batch edges by one-batch window tiles (v49_fixes.py)')
    ap.add_argument('--split-multiples', choices=['off', 'clear', 'all'], default=step03_defaults.OPTIONS['split-multiples'],
                    help='units that are n x a shorter period are decomposed with their sub-units (clear: A_n >= 0.85 only; all: A_n >= 0.80)')
    a = ap.parse_args()
    run_id = os.environ.get('RUN_ID', 'na')
    settings = dict(POOL_LOW=a.pool_low, LIB_BAND=(a.lib_band or None), SEED_MODE=a.seed_mode,
                    KMER_RESCUE=(None if a.kmer_rescue == 'off' else a.kmer_rescue), SD_BIG_T=max(1, a.sd_big_threads))
    if a.edge_fix or a.split_multiples != 'off':      # v4.9: the settings, the status columns and the fingerprint change only when a switch is on
        import v49_fixes
        settings.update(EDGE_FIX=a.edge_fix, SPLIT_MULT=(None if a.split_multiples == 'off' else a.split_multiples),
                        STATUS_EXTRA=STATUS_EXTRA + (v49_fixes.EDGE_COLS if a.edge_fix else []) + (v49_fixes.RED_STATUS if a.split_multiples != 'off' else []))
    if seedfix.TRACTS or seedfix.SEED_ADMIT != 'direct':
        settings['STATUS_EXTRA'] = settings.get('STATUS_EXTRA', STATUS_EXTRA) + seedfix.STATUS_COLS
    globals().update(settings)
    print(f'    settings: {settings}', flush=True)
    print(f'    step-03 switches: ' + ' '.join(f'{k}={os.environ.get(k, "")}' for k in seedfix.ENV_KEYS), flush=True)

    with open(a.arrays) as array_handle:
        all_arrays = list(csv.DictReader(array_handle, delimiter='\t'))
    arrays = [r for r in all_arrays if int(r['array_length_bp']) >= a.min_array_bp]
    # Independent completion ledger, including calls ineligible for decomposition.
    status = {r['array_id']: ('SKIPPED_BELOW_MIN_ARRAY_BP'
              if int(r['array_length_bp']) < a.min_array_bp else 'NOT_PROCESSED')
              for r in all_arrays}
    extra = {r['array_id']: {k: 'NA' for k in STATUS_EXTRA} for r in all_arrays}
    arrays.sort(key=lambda r: (r['chrom'], int(r['start_0based'])))
    # 2026-11-01 (CB06): overlapping input intervals are decomposed independently and their copies cover the same bases twice;
    # the candidate table should be a union (58 / 58c merge regions). Warn, do not abort.
    novl = sum(1 for p, q in zip(arrays, arrays[1:]) if p['chrom'] == q['chrom'] and int(q['start_0based']) < int(p['end']))
    if novl: print(f'    WARNING: {novl} input intervals overlap the previous interval of their chromosome (copies will be duplicated across arrays)')

    monp = os.path.join(a.out, '03_monomer_copies.tsv')
    conp = os.path.join(a.out, '03_array_consensus.tsv')
    itp  = os.path.join(a.out, '03_decomposition_iterations.tsv')
    ledp = os.path.join(a.out, '03_rebuild_ledger.tsv')          # v4.8
    kcp  = os.path.join(a.out, '03k_candidates.tsv')             # v4.8 (--kmer-rescue)
    klp  = os.path.join(a.out, '03k_library.tsv')
    redp = os.path.join(a.out, '03_unit_reduction.tsv')         # v4.9 (--split-multiples)
    slp  = os.path.join(a.out, '03_subunit_slots.tsv')
    tabs = (monp, conp, itp, ledp, kcp, klp) + ((redp, slp) if SPLIT_MULT else ())
    ckpt = os.path.join(a.out, '.03_done_arrays.txt')
    # FIX v4.5.1 (audit #1): the per-array checkpoint is bound to the content
    # it depends on: the array intervals/periods it was computed for (columns
    # of the 02 table that this step consumes) and this script. A different
    # fingerprint means the old rows describe other loci -> start fresh and
    # park the old outputs as *.stale.
    fp_h = hashlib.sha256(open(os.path.abspath(__file__), 'rb').read())
    for r in arrays:
        fp_h.update(f"{r['array_id']}\t{r['chrom']}\t{r['start_0based']}\t{r['end']}\t{r['period_mode_bp']}\n".encode())
    fp_h.update(f'seed_multiples={int(a.seed_multiples)}\n'.encode())
    fp_h.update(f'v48={sorted(settings.items())}\n'.encode())
    fp_h.update(('env=' + '|'.join(f'{k}={os.environ.get(k, "")}' for k in seedfix.ENV_KEYS) + '\n').encode())   # PILOT: switches were not covered
    if SEED_UNITS and os.path.exists(SEED_UNITS): fp_h.update(hashlib.sha256(open(SEED_UNITS, 'rb').read()).digest())   # nor the seed table
    for helper in ('kmer_rescue.py', 'seedfix.py', 'sd_fast.py', 'step03_defaults.py') + (('v49_fixes.py',) if (EDGE_FIX or SPLIT_MULT) else ()):                  # v4.8: the rescue module is part of what the rows depend on
        hp = os.path.join(os.path.dirname(os.path.abspath(__file__)), helper)
        if os.path.exists(hp): fp_h.update(open(hp, 'rb').read())
    fp_tag = '#fingerprint=' + fp_h.hexdigest()
    done = set(); ckstat = {}
    if os.path.exists(ckpt):
        lines = [l.rstrip('\n') for l in open(ckpt)]
        head = lines[0] if lines else ''
        if head != fp_tag or not all(os.path.exists(p) for p in tabs):
            why = 'inputs/script changed' if head != fp_tag else 'an output table is missing'
            print(f'    step-03 checkpoint invalid ({why}); previous outputs parked as *.stale, restarting')
            for p in tabs + (ckpt, os.path.join(a.out, '03_array_status.tsv')):
                if os.path.exists(p): _park(p)
        else:
            # 2026-11-10 (R2): checkpoint lines are 'array_id<TAB>status<TAB>STATUS_EXTRA...' (bare ids in older checkpoints). The
            # status table is written only when the step ends, so a killed pass lost the status and CB08 columns of every array it had
            # finished (v4.7 new03v47_Gar: 529 arrays left as DONE_PREVIOUS_CHECKPOINT with NA columns); they are restored from here.
            for l in lines[1:]:
                if not l: continue
                f = l.split('\t'); done.add(f[0])
                if len(f) >= 2: ckstat[f[0]] = (f[1], dict(zip(STATUS_EXTRA, f[2:])))
            print(f'    resuming: {len(done)} arrays already decomposed')
    if done:
        # FIX v4.5.1 (audit #7): drop rows of arrays that were only partially
        # written before a crash (present in the tables, absent from the ckpt)
        for p in tabs:
            tmp = p + '.trim'
            with open(p, newline='') as src, open(tmp, 'w', newline='') as dst:
                hdr = src.readline(); dst.write(hdr)
                col = hdr.rstrip('\n').split('\t').index('array_id')
                for line in src:
                    if line.split('\t')[col] in done: dst.write(line)
            os.replace(tmp, p)
        for aid in done:
            if aid in status: status[aid] = 'DONE_PREVIOUS_CHECKPOINT'
    # a fresh step-03 result invalidates the step-04 family join of the old one
    if not done:
        for p in ('03_monomer_copies.pre_family_v3.tsv', '04_class_family_assignments.tsv', '04_satellite_families.tsv',
                  '04_array_dominant_family.tsv', '04_satellite_family_consensuses.fa', '04_consensus_identity_matrix.npy'):
            q = os.path.join(a.out, p)
            if os.path.exists(q): _park(q)
    # previous per-array statuses (and their CB08 columns) survive a resume (FAILED arrays are retried)
    prevstat = os.path.join(a.out, '03_array_status.tsv')
    if done and os.path.exists(prevstat):
        for r in csv.DictReader(open(prevstat), delimiter='\t'):
            if r['array_id'] in done and r['status'].startswith(('DECOMPOSED', 'NO_MONOMER', 'SKIPPED', 'INVALID')):
                status[r['array_id']] = r['status']
                extra[r['array_id']] = {k: r.get(k, 'NA') for k in STATUS_EXTRA}
    for aid, (sv, xv) in ckstat.items():                                  # R2: the checkpoint record fills what the status table lacks
        if status.get(aid) == 'DONE_PREVIOUS_CHECKPOINT':
            status[aid] = sv; extra[aid] = {k: xv.get(k, 'NA') for k in STATUS_EXTRA}
    mode = 'a' if done else 'w'
    mfh = open(monp, mode, newline=''); cfh = open(conp, mode, newline='')
    ifh = open(itp, mode, newline='')
    mw = csv.writer(mfh, delimiter='\t', lineterminator='\n')
    cw = csv.writer(cfh, delimiter='\t', lineterminator='\n')
    iw = csv.writer(ifh, delimiter='\t', lineterminator='\n')
    lfh = open(ledp, mode, newline=''); kcf = open(kcp, mode, newline=''); klf = open(klp, mode, newline='')   # v4.8
    lw = csv.writer(lfh, delimiter='\t', lineterminator='\n'); kcw = csv.writer(kcf, delimiter='\t', lineterminator='\n')
    klw = csv.writer(klf, delimiter='\t', lineterminator='\n')
    rfh = sfh = rw = slw = None
    if SPLIT_MULT:                                            # v4.9
        import v49_fixes
        rfh = open(redp, mode, newline=''); sfh = open(slp, mode, newline='')
        rw = csv.writer(rfh, delimiter='\t', lineterminator='\n'); slw = csv.writer(sfh, delimiter='\t', lineterminator='\n')
        if not done: rw.writerow(v49_fixes.RED_COLS); slw.writerow(v49_fixes.SLOT_COLS)
    if not done:
        import kmer_rescue as _kr
        lw.writerow(['array_id', 'genomic_start_0based', 'genomic_end', 'length_bp', 'identity', 'assigned_class', 'reason'])
        kcw.writerow(['array_id', 'chrom', 'start_0based', 'end'] + _kr.CAND_COLS)
        klw.writerow(['array_id', 'chrom', 'start_0based', 'end'] + _kr.LIB_COLS)
        mw.writerow(COLUMNS)
        cw.writerow(['array_id','chrom','start_0based','end','monomer_class',
                     'consensus_version','consensus_length_bp','consensus_GC_percent',
                     'n_copies_in_class','pct_of_array_copies',
                     'self_vs_revcomp_identity','palindromy_call','consensus_sequence'])
        iw.writerow(['array_id','iteration','n_library_monomers','n_copies',
                     'mean_identity','mean_boundary_shift_bp','library_similarity',
                     'unresolved_fraction','converged'])
    ck = open(ckpt, 'a')
    pfh = open(os.path.join(a.out, '03_profile.tsv'), mode, newline=''); pw = csv.writer(pfh, delimiter='\t', lineterminator='\n')
    if not done: pw.writerow(['array_id', 'array_bp', 'operation', 'wall_s', 'sd_calls', 'sd_wall_s', 'dp_wall_s', 'sd_cache_hits'])
    if not done: ck.write(fp_tag + '\n'); ck.flush()
    todo = [r for r in arrays if r['array_id'] not in done]
    nrows = narr = nfail = 0
    print(f'    {len(todo)} arrays to decompose on {max(1, a.threads)} worker(s)', flush=True)
    import contextlib
    # FIX v4.5.1 (audit #8): ProcessPoolExecutor raises BrokenProcessPool when
    # a worker is killed (OOM) instead of hanging like multiprocessing.Pool.imap
    from concurrent.futures import ProcessPoolExecutor
    if a.threads <= 1:                       # in-process: no pool, no pickling
        _worker_init(a.genome, a.tag, run_id, a.seed_multiples, settings)
        pool_cm = contextlib.nullcontext(None)
        def run_all(): return map(decompose_array, todo)
    else:
        pool_cm = ProcessPoolExecutor(a.threads, initializer=_worker_init, initargs=(a.genome, a.tag, run_id, a.seed_multiples, settings))
        if a.mem_cap_mb <= 0:
            def run_all(): return pool_cm.map(decompose_array, todo, chunksize=1)
        else:
            # v4.8: memory-capped admission, longest arrays first (results arrive in completion order; rows stay grouped per array)
            from concurrent.futures import wait, FIRST_COMPLETED
            est = lambda r: 150 + 0.6 * (int(r['end']) - int(r['start_0based'])) / 1000.0
            todo.sort(key=lambda r: -(int(r['end']) - int(r['start_0based'])))
            def run_all():
                queue = list(todo); running = {}
                while queue or running:
                    used = sum(running.values())
                    while queue and len(running) < a.threads and (not running or used + est(queue[0]) <= a.mem_cap_mb):
                        r = queue.pop(0); running[pool_cm.submit(decompose_array, r)] = est(r); used = sum(running.values())
                    fin, _ = wait(list(running), return_when=FIRST_COMPLETED)
                    for f in fin:
                        running.pop(f); yield f.result()
    ndup = ntrim = 0
    try:
        with pool_cm:
            for ai, res in enumerate(run_all(), 1):
                aid = res['aid']
                iw.writerows(res['iters']); cw.writerows(res['cons']); mw.writerows(res['mono'])
                pw.writerows(res.get('prof', [])); pfh.flush()
                lw.writerows([[aid] + list(x) for x in res.get('ledger', [])]); kcw.writerows(res.get('kcand', [])); klw.writerows(res.get('klib', []))
                lfh.flush(); kcf.flush(); klf.flush()
                if rw: rw.writerows(res.get('red', [])); slw.writerows(res.get('slots', [])); rfh.flush(); sfh.flush()
                nrows += len(res['mono'])
                if res['status'] in ('DECOMPOSED', 'NO_MONOMER_CALLS'): narr += 1
                if res['status'].startswith('FAILED'):
                    nfail += 1; print(f'    !! {aid}: {res["status"]}', flush=True)
                status[aid] = res['status']; extra[aid] = res.get('extra', extra[aid])
                x = res.get('extra', {})
                ndup += sum(int(x[k]) for k in ('dup_dropped', 'overlap_dropped') if str(x.get(k, 'NA')).isdigit())
                ntrim += int(x['overlap_trimmed']) if str(x.get('overlap_trimmed', 'NA')).isdigit() else 0
                mfh.flush(); cfh.flush(); ifh.flush()
                # checkpoint only final outcomes; FAILED arrays are retried on resume
                if not res['status'].startswith('FAILED'):
                    ck.write('\t'.join([aid, res['status']] + [str(extra[aid].get(k, 'NA')) for k in STATUS_EXTRA]) + '\n'); ck.flush()
                if ai % 5 == 0 or ai == len(todo):
                    print(f'    {ai}/{len(todo)} arrays, {nrows:,} copies, '
                          f'{res["nlib"]} classes on last array', flush=True)
    finally:
        mfh.close(); cfh.close(); ifh.close(); ck.close(); lfh.close(); kcf.close(); klf.close()
        if rfh: rfh.close(); sfh.close()
        # Status is a separate non-destructive product. Full input universe retained.
        with open(os.path.join(a.out, '03_array_status.tsv'), 'w', newline='') as sf:
            sw = csv.writer(sf, delimiter='\t', lineterminator='\n')
            sw.writerow(['array_id','chrom','start_0based','end','status','run_id'] + STATUS_EXTRA)
            for r in all_arrays:
                sw.writerow([r['array_id'],r['chrom'],r['start_0based'],r['end'],
                             status[r['array_id']],run_id] + [extra[r['array_id']].get(k, 'NA') for k in STATUS_EXTRA])
    print(f'    wrote {nrows:,} monomer copies across {narr} arrays this pass; {nfail} arrays FAILED (see 03_array_status.tsv)')
    print(f'    tile clean-up (CB01): {ndup:,} duplicate / overlapping tiles dropped, {ntrim:,} tiles trimmed this pass')
    print(f'    per-iteration trace: {itp}')


if __name__ == '__main__':
    main()
