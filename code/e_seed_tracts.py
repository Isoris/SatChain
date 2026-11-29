#!/usr/bin/env python3
"""e_seed_tracts.py (SatChain v5.0; NEW; docs/SPEC_fork_evidence_layers_v5.0.md section 4): the input of the E way = (1) the exact
(motif)n TRACTS of the genome sequence inside every step-02 interval, and (2) the SEEDS = the regions the compound scan must read.
A TRACT is a measured feature (bp of motif). A SEED is only a region to read: it can be a whole class segment and must never be
counted as bp of a motif (review finding 2). The rejoin takes the layer motif_tract from e_tracts.tsv, never from e_seeds.tsv.

The E way reads everything: every step-02 interval of every set and every step-03 class, whatever the unit length (size bin = a
column). A seed takes nothing away from the monomer way.

TRACT (direct scan, numpy): a maximal run with s[i] == s[i+p], p = 1..micro motif max of the active size rule (sizerule.micro_motif_max),
length >= max(--min-tract-bp, --min-periods x p) = max(12 bp, 4 periods): the tract definition of the compound scan (MINTRACT), so no
tract the scan can use lies outside a seed. The motif of a run = its first p bases, kept when it is not a repeat of a shorter unit
(layers_common.strict_primitive: whole repeats only, so a period-5 run that starts A-C-A-C-A is kept); canonical motif = the first
rotation over both strands. Windows = the step-02 intervals padded by --pad bp, merged per chromosome; a tract cut by a window border
is flagged (at_window_edge).

Seed sources (column seed_source; a merged seed keeps all of them as a ';' list):
  motif_tract_segment  class segments labelled motif_tract by fork_evidence.py, any unit length. Seed motif = primitive_motif when it is
                       <= micro motif max, else the short motif of the consensus (consensus_motif_1to6 / 1to9); when the class names
                       none the motif is 'unknown' or the long unit: the scan lists such a seed as not scanned, with the reason.
                       Without the evidence tables (said on screen and in e_seeds_sources.tsv): segments of route_segments.tsv with a
                       primitive period <= micro motif max, evidence_label = not_computed.
  short_period_class   segments of a class whose consensus is (motif)n with a period <= micro motif max (fork_route.prim) but whose
                       label is NOT motif_tract (review finding 11: such a class had no class-level seed and no row).
  block_03c            primitive-motif block rows (scope = block) of 03_architecture.tsv of every set.
  tract_in_array       the tracts of the direct scan; exact tracts of one motif (either strand) closer than max(4, period + 1) bp (the
                       scan's point-change limit) are one seed row (n_exact_tracts, exact_tract_bp).
  compound_unit        segments of classes labelled compound_module, and of every class whose consensus, read as a circle, holds a tract
                       part by the tract definition and is not itself (motif)n. Seed motif = the motif of the tract part.
Overlapping seed rows of one canonical motif on one chromosome are merged (merge_seeds). seed_id is built from motif and coordinates
(<G>_S_<chrom>_<start0>_<end>_<motif>), so an id from an older seed table can never name another seed (review finding 15).

Writes <dest>/e_tracts.tsv         every exact tract (the layer motif_tract of the rejoin), with the seed that holds it
       <dest>/e_seeds.tsv          merged seeds (the input of e_compound_scan.py: motif, chrom, start0, end)
       <dest>/e_seed_inputs.tsv    every seed row before merging, with the seed it went into
       <dest>/e_seed_classes.tsv   EVERY step-03 class: seeded (sources, motifs) or not seeded with the reason
       <dest>/e_seeds_summary.tsv  rows and bp per source; exact tract bp inside the seeds; what is new against the old seed file
       <dest>/e_seeds_sources.tsv  every source with its state (present / fallback / absent)
usage: e_seed_tracts.py --genome G [--set name=<step-03 folder> ...] [--fork <dir>] [--dest <dir>] [--fasta FA] [--pad 500] [--chrom C ...] [--region chrom:start-end ...]
       (no --set: <run>/s03_pristine/<G>/existing and new; no --fork / --dest: <run>/fork/<G>)"""
import argparse, collections, hashlib, os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sc5, sizerule, fork_route
import layers_common as LC
import checkpoint as CK          # v5.0 checkpoint (2026-11-27): unit = chromosome of the direct scan; --fresh = start again
TAB = '\t'; UNKNOWN = 'unknown'
SOURCES = ('motif_tract_segment', 'short_period_class', 'block_03c', 'tract_in_array', 'compound_unit')      # + 'imperfect_tract' when settings e_imperfect_seeds = 1 (EW2; default 0 = the seeds of the exact scan only)


def tract_min(p, min_bp=12, min_per=4): return max(min_bp, min_per * p)


def exact_tracts(s, pmax, min_bp=12, min_per=4):
    """exact (motif)n tracts of a sequence: [(start, end, canonical motif, strand)], period 1..pmax, motifs that are no repeat of a shorter unit"""
    if len(s) < 2: return []
    arr = np.frombuffer(s.encode('ascii', 'replace'), dtype=np.uint8); valid = (arr == 65) | (arr == 67) | (arr == 71) | (arr == 84); out = []
    for p in range(1, pmax + 1):
        if len(arr) <= p: break
        eq = (arr[:-p] == arr[p:]) & valid[:-p]
        d = np.diff(np.concatenate(([0], eq.astype(np.int8), [0]))); st = np.flatnonzero(d == 1); en = np.flatnonzero(d == -1)
        keep = (en - st + p) >= tract_min(p, min_bp, min_per)
        for i, j in zip(st[keep].tolist(), en[keep].tolist()):
            m = s[i:i + p]
            if len(LC.strict_primitive(m)) != p: continue          # (ACAC)n is found at period 2; a period-5 run starting ACACA is kept
            cm = sizerule.canonical(m); out.append((i, j + p, cm, '+' if m in {cm[k:] + cm[:k] for k in range(p)} else '-'))
    return out


# ---------------------------------------------------------------------------------------------------- EW2: imperfect tracts (2026-11-29)
# Decision EW2 (2026-11-27): the exact scan and its table stay as they are; an INDEPENDENT period-aware detector finds tracts that carry
# substitutions and small indels, also when no exact run of max(12 bp, 4 periods) exists. Period, phase (modulo) and mismatch / indel
# content are separate columns. The numeric tolerances are NOT approved: the three constants below are PROPOSALS, and every run writes the
# planted controls of the detector (imperfect_controls) and its per-cell validation next to the table.
# Method: at period p the lag identity s[i] == s[i+p] does not depend on the phase, so an indel breaks it for at most p positions and a
# substitution at two positions p apart. ANCHOR = an exact stretch of >= 3 periods and >= 6 bp; anchors of one period closer than
# p + IMPERFECT_GAP_SLACK lag positions are chained (one substitution or one small indel between two anchors), shorter exact runs (two
# periods) extend a chain that holds at least one anchor, so a change near the end of a tract does not cut the end off; a chain is a candidate
# when its observed span is >= max(12 bp, 4 periods) (the EW2 candidate regime; 20 bp and 8 bp are reported as sensitivity classes).
IMPERFECT_ANCHOR_PERIODS = 3; IMPERFECT_ANCHOR_BP = 6      # PROPOSAL (EW2): the exact stretch that anchors a chain
IMPERFECT_GAP_SLACK = 2                                    # PROPOSAL (EW2): lag positions allowed between two runs of a chain beyond one period
IMPERFECT_WEAK_MATCHES = 3                                 # PROPOSAL (EW2): a run of >= max(3, period) matching lag positions (two exact periods) may extend a chain that holds an anchor
IMPERFECT_RESCUE_BP = 8                                    # EW2: the exploratory 8-bp class (counted in the summary, never written as candidates)
IMPERFECT_METHOD = 'lag_identity_anchor_chain_v1'
IMP_COLS = ['imperfect_tract_id', 'motif', 'primitive_period_bp', 'observed_span_bp', 'approx_copy_count', 'approx_copy_count_method', 'tract_category', 'evidence_status', 'status_reason', 'periodic_identity',
            'mismatch_count', 'insertion_bp', 'deletion_bp', 'phase_state', 'span_modulo_period', 'exact_run_count', 'longest_exact_run_bp', 'n_exact_tracts_inside', 'exact_tract_bp_inside', 'exact_tract_ids',
            'span_class', 'strand', 'call_method', 'confidence', 'context', 'context_unit_bp', 'at_window_edge', 'seed_id']


def imperfect_chains(s, pmax, min_bp=12, min_per=4):
    """period-aware imperfect tract candidates of a sequence: [dict(start, end, period, motif (canonical), strand, n_anchor, longest (bp),
    identity (share of lag positions that match), rescue)] with observed span >= max(min_bp, min_per x p); plus the count of chains in the
    exploratory class (span IMPERFECT_RESCUE_BP .. min_bp - 1). Numpy per period; python only per chain kept."""
    if len(s) < 8: return [], collections.Counter()
    arr = np.frombuffer(s.encode('ascii', 'replace'), dtype=np.uint8); valid = (arr == 65) | (arr == 67) | (arr == 71) | (arr == 84); out = []; small = collections.Counter()
    for p in range(1, pmax + 1):
        if len(arr) <= 2 * p: break
        eq = (arr[:-p] == arr[p:]) & valid[:-p]
        d = np.diff(np.concatenate(([0], eq.astype(np.int8), [0]))); st = np.flatnonzero(d == 1); en = np.flatnonzero(d == -1)
        amin = max(IMPERFECT_ANCHOR_BP, IMPERFECT_ANCHOR_PERIODS * p) - p; k = (en - st) >= max(IMPERFECT_WEAK_MATCHES, p); st = st[k]; en = en[k]      # runs that may extend a chain
        if not len(st): continue
        brk = np.concatenate(([True], (st[1:] - en[:-1]) > p + IMPERFECT_GAP_SLACK)); first = np.flatnonzero(brk); last = np.concatenate((first[1:] - 1, [len(st) - 1]))
        cs = st[first]; ce = en[last]; span = ce - cs + p; cum = np.concatenate(([0], np.cumsum(eq))); match = cum[ce] - cum[cs]
        lon = np.maximum.reduceat(en - st, first); span = np.where(lon >= amin, span, 0)      # a chain needs at least one anchor
        small[p] += int(((span >= max(IMPERFECT_RESCUE_BP, min_per * p)) & (span < tract_min(p, min_bp, min_per))).sum())
        for j in np.flatnonzero(span >= tract_min(p, min_bp, min_per)).tolist():
            a, b = int(first[j]), int(last[j]) + 1; i = a + int(np.argmax(en[a:b] - st[a:b])); m = s[int(st[i]):int(st[i]) + p]
            if len(LC.strict_primitive(m)) != p: continue                      # a repeat of a shorter unit is found at its own period
            cm = sizerule.canonical(m)
            out.append(dict(start=int(cs[j]), end=int(ce[j]) + p, period=p, motif=cm, strand='+' if m in {cm[x:] + cm[:x] for x in range(p)} else '-', n_anchor=b - a, longest=int(lon[j]) + p,
                            identity=float(match[j]) / float(ce[j] - cs[j]), anchor_motif=m, anchor_start=int(st[i])))
    return out, small


def describe_chain(s, c):
    """alignment of one chain against the perfect repeat of its motif (edlib, infix): substitutions, inserted and deleted bases, phase state"""
    seq = s[c['start']:c['end']]; p = c['period']; n = len(seq)
    if c['n_anchor'] == 1 and c['identity'] >= 1.0: return dict(mismatch_count=0, insertion_bp=0, deletion_bp=0, phase_state='in_phase' if n % p == 0 else 'in_phase_terminal_partial_copy')
    import edlib, re
    off = (c['anchor_start'] - c['start']) % p; ref = c['anchor_motif'][(p - off) % p:] + c['anchor_motif'][:(p - off) % p]      # the motif in the phase of the first base of the chain
    a = edlib.align(seq, ref * (n // p + 4), mode='HW', task='path'); x = i_ = d_ = 0
    for k, op in re.findall(r'(\d+)([=XID])', a['cigar'] or ''):
        k = int(k)
        if op == 'X': x += k
        elif op == 'I': i_ += k
        elif op == 'D': d_ += k
    ph = 'phase_shift_by_indel' if (i_ - d_) % p else 'in_phase_with_indel' if i_ or d_ else 'in_phase' if n % p == 0 else 'in_phase_terminal_partial_copy'
    return dict(mismatch_count=x, insertion_bp=i_, deletion_bp=d_, phase_state=ph)


def imperfect_controls(pmax, seed=20261129, reps=20):
    """planted controls of the imperfect-tract detector (EW2 section 5). POS- cells: period x kind x span class, `reps` planted tracts each in
    random flanks: perfect, one substitution, one inserted base, one deleted base, three separated substitutions, distributed
    substitutions (one every max(4 units, 10 bp): no long exact run is left), terminal partial copy.
    recovered = ONE candidate of the planted motif covers >= 80 % of the planted span and runs at most 2 periods + 3 bp into either flank (a
    tract split in two is not recovered; the boundary error of the recovered ones is a column). NEG-: random sequence (uniform, and 70 % A+T) cut in 100-bp windows: called = a window that
    holds a candidate of that period. Returns rows (one per cell)."""
    import random
    R = random.Random(seed); rows = []; rs = lambda n, al='ACGT': ''.join(R.choice(al) for _ in range(n))
    def sub(t, i): return t[:i] + R.choice('ACGT'.replace(t[i], '')) + t[i + 1:]
    kinds = ('perfect', 'one_substitution', 'one_insertion', 'one_deletion', 'three_separated_substitutions', 'distributed_substitutions', 'terminal_partial_copy')
    for p in range(1, pmax + 1):
        for lo, hi, cls in ((max(12, 4 * p), max(19, 4 * p + 3), 'span at the minimum (12-19 bp or 4 periods)'), (max(20, 5 * p), max(39, 6 * p), 'span 20-39 bp'), (max(40, 7 * p), max(80, 9 * p), 'span 40-80 bp')):
            for kind in kinds:
                if (kind == 'three_separated_substitutions' and lo < 40) or (kind == 'distributed_substitutions' and lo < 20): continue      # these cells need a span that can hold them
                ok = split = found = 0; berr = []
                for _ in range(reps):
                    while True:
                        m = rs(p)
                        if len(LC.strict_primitive(m)) == p: break
                    n = R.randint(lo, hi); t = (m * (n // p + 2))[:n - n % p + (max(1, p // 2) if kind == 'terminal_partial_copy' and p > 1 else 0)]
                    mid = range(p + 1, len(t) - p - 1)
                    if kind == 'one_substitution' and mid: t = sub(t, R.choice(mid))
                    elif kind == 'one_insertion' and mid: i = R.choice(mid); t = t[:i] + R.choice('ACGT'.replace(t[i], '')) + t[i:]
                    elif kind == 'one_deletion' and mid: i = R.choice(mid); t = t[:i] + t[i + 1:]
                    elif kind == 'three_separated_substitutions' and len(t) >= 12:
                        for i in sorted({len(t) * q // 4 for q in (1, 2, 3)}): t = sub(t, i)
                    elif kind == 'distributed_substitutions':
                        for i in range(max(4 * p, 10) - 1, len(t) - p, max(4 * p, 10)): t = sub(t, i)
                    while True:
                        fl, fr = rs(60), rs(60)
                        if fl[-1] != t[p - 1] and fr[0] != t[len(t) - p] and not exact_tracts(fl, pmax) and not exact_tracts(fr, pmax): break
                    ch, _ = imperfect_chains(fl + t + fr, pmax); cm = sizerule.canonical(m)
                    hit = [c for c in ch if c['motif'] == cm and min(c['end'], 60 + len(t)) - max(c['start'], 60) > 0]
                    found += bool(hit); good = [c for c in hit if min(c['end'], 60 + len(t)) - max(c['start'], 60) >= 0.8 * len(t) and 60 - c['start'] <= 2 * p + 3 and c['end'] - 60 - len(t) <= 2 * p + 3]
                    ok += bool(good); split += len(hit) >= 2 and not good
                    if good: berr.append(max(abs(good[0]['start'] - 60), abs(good[0]['end'] - 60 - len(t))))
                rows.append(dict(control='POS', period_bp=p, kind=kind, span_class=cls, n=reps, recovered=ok, found_any=found, split_in_two=split, rate=round(ok / reps, 3), boundary_error_bp_median=float(np.median(berr)) if berr else ''))
        for name, al in (('NEG-random-uniform', 'ACGT'), ('NEG-random-AT70', 'AAAAAAATTTTTTTCCCGGG')):
            s = rs(100000, al); ch, _ = imperfect_chains(s, pmax); w = {c['start'] // 100 for c in ch if c['period'] == p and c['n_anchor'] >= 1}
            ex = {x // 100 for x, y, m_, sd in exact_tracts(s, pmax) if len(m_) == p}
            rows.append(dict(control=name, period_bp=p, kind='100-bp windows of random sequence with a candidate', span_class='', n=1000, recovered=len(w), found_any=len(w), split_in_two='', rate=round(len(w) / 1000, 4),
                             note=f'{len(ex)} of these windows hold an EXACT tract (the exact scan calls them too)'))
    return rows


def imperfect_cell_ok(rows):
    """{(period, span class): True when every POS- kind of that cell reaches MIN_POWER and both NEG- categories of the period stay <= MAX_FALSE}:
    the range in which a candidate is written SUPPORTED_IMPERFECT_TRACT (per cell, never pooled)"""
    import evidence_status as ES
    neg = collections.defaultdict(lambda: True); cell = collections.defaultdict(lambda: True)
    for r in rows:
        if r['control'] == 'POS': cell[(r['period_bp'], r['span_class'])] &= r['recovered'] / r['n'] >= ES.MIN_POWER
        else: neg[r['period_bp']] &= r['recovered'] / r['n'] <= ES.MAX_FALSE
    return {k: bool(v and neg[k[0]]) for k, v in cell.items()}


def span_class(n, p):
    return 'span at the minimum (12-19 bp or 4 periods)' if n < max(20, 5 * p) else 'span 20-39 bp' if n < max(40, 7 * p) else 'span 40-80 bp' if n <= max(80, 9 * p) else 'span above 80 bp'


def imperfect_validation(rows):
    """evidence_status.validate_cells on the control rows: every POS- cell >= 0.80, every NEG- category <= 0.05 (per period)"""
    import evidence_status as ES
    return ES.validate_cells([(f"period {r['period_bp']} bp | {r['kind']} | {r['span_class']}", r['recovered'], r['n']) for r in rows if r['control'] == 'POS'],
                             [(f"{r['control']} | period {r['period_bp']} bp", r['recovered'], r['n']) for r in rows if r['control'] != 'POS'])


def join_near(tr):
    """exact tracts of one motif closer than the point-change limit -> one row: [start, end, motif, strand, n_exact, exact_bp, longest]"""
    by = collections.defaultdict(list)
    for s, e, m, sd in tr: by[m].append((s, e, sd))
    out = []
    for m, v in by.items():
        lim = max(4, len(m) + 1); cur = None
        for s, e, sd in sorted(v):
            if cur and s - cur[1] <= lim:
                cur[5] += max(0, e - max(s, cur[1])); cur[1] = max(cur[1], e); cur[4] += 1; cur[6] = max(cur[6], e - s)
                if sd != cur[3]: cur[3] = 'mixed'
            else:
                cur = [s, e, m, sd, 1, e - s, e - s]; out.append(cur)
    return out


def circular_tract_motifs(cons, pmax, min_bp=12, min_per=4):
    """canonical motifs that form a tract PART in a class consensus read as a circle (tract shorter than the unit) -> {motif: longest tract}"""
    n = len(cons); found = {}
    for s, e, m, sd in exact_tracts(cons + cons, pmax, min_bp, min_per):
        L = e - s
        if L >= n or s >= n: continue                           # the whole unit is periodic (not a tract PART), or the second copy
        found[m] = max(found.get(m, 0), L)
    return found


def seed_id(G, chrom, s, e, motif): return f'{G}_S_{chrom}_{s}_{e}_{motif}'


def merge_seeds(G, INP):
    """overlapping input rows (>= 1 bp) of one motif on one chromosome -> merged seeds [dict(chrom, motif, start0, end, rows)], sorted;
    every input row gets seed_id"""
    INP.sort(key=lambda r: (r['chrom'], r['motif'], r['start0'], r['end'], r['seed_source'], str(r['source_row'])))
    groups = []; cur = None
    for r in INP:
        if cur and cur['chrom'] == r['chrom'] and cur['motif'] == r['motif'] and r['start0'] < cur['end']: cur['end'] = max(cur['end'], r['end']); cur['rows'].append(r)
        else: cur = dict(chrom=r['chrom'], motif=r['motif'], start0=r['start0'], end=r['end'], rows=[r]); groups.append(cur)
    groups.sort(key=lambda g: (g['chrom'], g['start0'], g['end'], g['motif']))
    for g in groups:
        g['seed_id'] = seed_id(G, g['chrom'], g['start0'], g['end'], g['motif'])
        for r in g['rows']: r['seed_id'] = g['seed_id']
    return groups


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--genome', required=True); ap.add_argument('--set', action='append', default=[], help='name=<step-03 folder>')
    ap.add_argument('--fork', default=''); ap.add_argument('--dest', default=''); ap.add_argument('--fasta', default='')
    ap.add_argument('--pad', type=int, default=500, help='bp scanned on each side of a step-02 interval (= PAD of the compound scan)')
    ap.add_argument('--min-tract-bp', type=int, default=12, help='with --min-periods: the tract definition of the compound scan, max(12, 4 x period)')
    ap.add_argument('--min-periods', type=int, default=4)
    ap.add_argument('--scan-merge-bp', type=int, default=2000, help='MERGE of the compound scan (only used to say what the OLD seed file made the scan read)')
    ap.add_argument('--old-seeds', default='', help='old seed file for the comparison (default <fork>/small_repeat_seeds.tsv)')
    CK.add_args(ap); LC.add_scope_args(ap); a = ap.parse_args(); G = a.genome; t0 = time.time(); MB, MP = a.min_tract_bp, a.min_periods
    run = None
    def runroot():
        nonlocal run
        if run is None: run = sc5.run_root()
        return run
    fork = a.fork or f'{runroot()}/fork/{G}'; dest = a.dest or fork; os.makedirs(dest, exist_ok=True); SRC = LC.Sources()
    if a.set: sets = [x.split('=', 1) for x in a.set]
    else:
        sets = []
        for n in ('existing', 'new'):
            d = f'{runroot()}/s03_pristine/{G}/{n}'
            if os.path.isdir(d): sets.append((n, d))
            else: SRC.add(G, f'step-03 set folder ({n})', d, state='absent', note='no --set given and the folder does not exist: this set is NOT read')
        sets = sets or sc5.set_dirs(G)
    scope = LC.Scope(a.chrom, a.region); act = sizerule.active()
    # EW1 (2026-11-29): ONE knob with the compound scan and gate gseeds (sizerule.e_motif_max: SATCHAIN_E_MOTIF_MAX_BP > settings e_motif_max_bp > size rule; before:
    # micro_motif_max of the size rule here). Tracts of 1..PMAX bp = e_tracts.tsv as before; PMAX+1..PTGT bp (the 7-9 bp of the 1-9 bp target) are DETECTED too and
    # written to e_tracts_not_validated.tsv and as seeds the scan lists as not scanned: explicit, never silent.
    PMAX = sizerule.e_motif_max(); PTGT = max(PMAX, sizerule.E_MOTIF_TARGET_MAX); IMPERFECT_SEEDS = str(sc5.switch('e_imperfect_seeds', 0) or 0) == '1'
    fa = LC.Fai(a.fasta or sc5.fasta(G))
    print(f'{G}: tracts and seeds of the E way; size rule {act}: motif length 1..{PMAX} bp (detected and listed as not validated: {PMAX + 1}..{PTGT} bp); tract >= max({MB} bp, {MP} periods); pad {a.pad} bp; scope: {scope.text()}', flush=True)

    # ---- tables
    state, ECL, ESEG = LC.load_evidence(fork, G, SRC)
    segidx = LC.Index()
    for r in ESEG: segidx.add(r['chrom'], r['start0'], r['end'], r)
    segidx.finish()
    seg_by_class = collections.defaultdict(list)
    for r in ESEG: seg_by_class[(r['set'], r['array_id'], r['monomer_class'])].append(r)
    large = {(r['set'], r['array_id']) for r in ESEG if r.get('size_bin_' + act) == 'satellite'}      # report column only
    arrays = []; cons = {}; blocks = []
    for sname, d in sets:
        p2 = os.path.join(d, '02_satellite_arrays.tsv')
        if not os.path.exists(p2): sys.exit(f'!! {p2} missing: the tract scan needs the step-02 intervals of set {sname}')
        n0 = len(arrays)
        for r in LC.rd(p2): arrays.append((sname, r['array_id'], r['chrom'], int(r['start_0based']), int(r['end'])))
        SRC.add(G, f'02_satellite_arrays ({sname})', p2, rows_in_file=len(arrays) - n0)
        pc = os.path.join(d, '03_array_consensus.tsv'); n0 = len(cons)
        for r in LC.rd(pc): cons[(sname, r['array_id'], r['monomer_class'])] = r['consensus_sequence'].upper()
        SRC.add(G, f'03_array_consensus ({sname})', pc, rows_in_file=len(cons) - n0)
        pa = os.path.join(d, '03_architecture.tsv'); n0 = len(blocks)
        for i, r in enumerate(LC.rd(pa), 1):
            if r.get('scope') == 'block': blocks.append((sname, r, i))
        SRC.add(G, f'03_architecture ({sname})', pa, rows_in_file=len(blocks) - n0, note='rows of scope = block' if os.path.exists(pa) else 'source block_03c has no rows for this set')
    aidx = LC.Index()
    for sname, aid, ch, s, e in arrays: aidx.add(ch, s, e, (sname, aid))
    aidx.finish()

    INP = []; CLS = collections.defaultdict(lambda: dict(src=set(), mot=set(), why=''))
    def add(source, motif, chrom, s, e, sets_, aids, classes, label, row_id, ckey=None, **kw):
        if e <= s or not motif: return
        if ckey is not None and not scope.has(chrom, s, e): CLS[ckey]['why'] = CLS[ckey]['why'] or 'outside the test restriction of this call'; return
        if not scope.has(chrom, s, e): return
        if ckey is not None: CLS[ckey]['src'].add(source); CLS[ckey]['mot'].add(motif)
        INP.append(dict(genome=G, set=sets_, array_id=aids, monomer_class=classes, chrom=chrom, start0=s, end=e, motif=motif, period_bp=len(motif) if motif != UNKNOWN else '', seed_source=source,
                        evidence_label=label, source_row=row_id, **kw))
    okseq = lambda q: bool(q) and not set(q) - set('ACGT')

    # ---- 1. motif_tract_segment
    for r in ESEG:
        k = (r['set'], r['array_id'], r['monomer_class']); ev = ECL.get(k) or {}
        m = (r.get('primitive_motif') or ev.get('primitive_motif') or '').upper(); note = ''
        if state == 'evidence':
            if r['evidence_label'] != 'motif_tract': continue
            if not m:
                c0 = cons.get(k, ''); m = fork_route.prim(c0) if okseq(c0) else ''
            if okseq(m) and len(LC.strict_primitive(m)) > PMAX:
                cm = (ev.get(f'consensus_motif_1to{PMAX}') or '').upper()
                if okseq(cm) and len(LC.strict_primitive(cm)) <= PMAX: note = f'motif of the consensus (consensus_motif_1to{PMAX}); primitive_motif of the class is {len(m)} bp'; m = cm
                else: note = f'primitive_motif of the class is {len(m)} bp and the evidence table names no motif <= {PMAX} bp (label by test R3)'
        else:
            try: ok = bool(m) and 0 < int(float(r['primitive_period_bp'])) <= PMAX
            except ValueError: ok = False
            if not ok: continue
        if not okseq(m): m = UNKNOWN; note = 'no primitive motif given, or letters other than A C G T'
        else: m = sizerule.canonical(LC.strict_primitive(m))
        add('motif_tract_segment', m, r['chrom'], r['start0'], r['end'], r['set'], r['array_id'], r['monomer_class'], r['evidence_label'], r.get('segment_id', ''), ckey=k, note=note, context_unit_bp=r.get('unit_bp', ''))
    # ---- 2. block_03c
    for sname, r, i in blocks:
        m = (r.get('primitive_motif') or '').upper()
        if not m: continue
        add('block_03c', sizerule.canonical(LC.strict_primitive(m)) if okseq(m) else UNKNOWN, r['chrom'], int(r['start_0based']), int(r['end']), sname, r['array_id'], '', '', f'03_architecture.tsv:{sname}:{i}',
            note='' if okseq(m) else f'03c motif {m}: letters other than A C G T (a run of N is not a tract)')
    # ---- 3. the direct scan: union of the padded intervals per chromosome, each window scanned once
    win = collections.defaultdict(list)
    for sname, aid, ch, s, e in arrays:
        if ch not in fa.idx: sys.exit(f'!! array {aid}: chromosome {ch} is not in {fa.path}.fai')
        if scope.has(ch, s - a.pad, e + a.pad): win[ch].append((max(0, s - a.pad), min(fa.length(ch), e + a.pad)))
    TR = []; TRX = []; IMP = []; imp_small = collections.Counter(); imp_neg = collections.Counter(); nwin = nbp = 0
    def where(ch, x, y):
        hit = aidx.q(ch, x, y)
        sg = max(segidx.q(ch, x, y), key=lambda z: (min(y, z[1]) - max(x, z[0]), -z[0]), default=None)
        ctx = 'pad_outside_array' if not hit else 'inside_array_outside_class_segments' if sg is None else f"inside_class_segment_{sg[2].get('size_bin_' + act) or 'unknown'}_unit"
        hs = sorted({h[2] for h in hit}) or sorted({h[2] for h in aidx.q(ch, x - a.pad, y + a.pad)})
        return hs, sg[2] if sg else None, ctx, 'yes' if any(h in large for h in hs) else 'no'
    # v5.0 checkpoint (2026-11-27): UNIT = chromosome of the direct scan (the numpy tract scan of every window); the tracts of a chromosome
    # are saved when it is done (<dest>/_checkpoint/e_seed_scan.jsonl) and taken back on a restart. Deterministic: same bytes.
    CPS = CK.Checkpoint(dest, 'e_seed_scan', dict(step='e_seed_tracts direct scan', genome=G, pmax=PMAX, ptgt=PTGT, imperfect=(IMPERFECT_ANCHOR_PERIODS, IMPERFECT_ANCHOR_BP, IMPERFECT_GAP_SLACK, IMPERFECT_WEAK_MATCHES), min_bp=MB, min_per=MP, pad=a.pad, scope=scope.text(), fasta=CK.stat_of(fa.path),
                                                  windows=hashlib.md5(repr(sorted((c, sorted(v)) for c, v in win.items())).encode()).hexdigest(),
                                                  code={f: CK.md5_of(os.path.join(os.path.dirname(os.path.abspath(__file__)), f)) for f in ('e_seed_tracts.py', 'layers_common.py', 'checkpoint.py')}),
                        fresh=True if a.fresh else None, quiet=False)
    for ch in sorted(win):
        merged = []
        for s, e in sorted(win[ch]):
            if merged and s <= merged[-1][1]: merged[-1][1] = max(merged[-1][1], e)
            else: merged.append([s, e])
        if CPS.done(ch): scanned = [(s, e, n, [tuple(t) for t in ex], chains, small, negc) for s, e, n, ex, chains, small, negc in CPS.get(ch)]
        else:
            scanned = []
            for s, e in merged:
                seq = fa.get(ch, s, e); chains, small = imperfect_chains(seq, PTGT, MB, MP)
                for c in chains: c.update(describe_chain(seq, c))
                # NEG- of the imperfect detector inside the run: the same window with its bases in shuffled order (composition kept), candidates counted per period
                sh = np.frombuffer(seq.encode('ascii', 'replace'), dtype=np.uint8).copy(); np.random.default_rng(CK.seed_of(f'{G}|{ch}|{s}|{e}', 20261129)).shuffle(sh)
                negc = collections.Counter(c['period'] for c in imperfect_chains(sh.tobytes().decode('ascii'), PTGT, MB, MP)[0] if not (c['n_anchor'] == 1 and c['identity'] >= 1.0))
                scanned.append((s, e, len(seq), exact_tracts(seq, PTGT, MB, MP), chains, sorted(small.items()), sorted(negc.items())))
            CPS.save(ch, scanned)
        for s, e, nseq, ex_all, chains, small, negc in scanned:
            nwin += 1; nbp += e - s; ex = [t for t in ex_all if len(t[2]) <= PMAX]; exx = [t for t in ex_all if len(t[2]) > PMAX]
            for p_, n_ in small: imp_small[p_] += n_
            for p_, n_ in negc: imp_neg[p_] += n_
            for t0_, t1_, m, sd in exx:      # EW1: 7-9 bp tracts: detected, not validated, never silent
                x, y = s + t0_, s + t1_; hs, sg, ctx, big = where(ch, x, y)
                TRX.append(dict(genome=G, set=';'.join(sorted({h[0] for h in hs})), array_id=';'.join(h[1] for h in hs), monomer_class=sg['monomer_class'] if sg else '', chrom=ch, start0=x, end=y,
                                tract_id=f'{G}_T_{ch}_{x}_{y}_{m}', motif=m, period_bp=len(m), bp=y - x, strand=sd, context=ctx, context_unit_bp=sg.get('unit_bp', '') if sg else '',
                                context_evidence_label=sg['evidence_label'] if sg else '', array_has_satellite_size_unit=big, at_window_edge='yes' if (t0_ == 0 and s > 0) or (t1_ == nseq and e < fa.length(ch)) else 'no',
                                scan_state='NOT_VALIDATED', evidence_status='NOT_TESTED',
                                status_reason=f'primitive motif of {len(m)} bp: above the scanned range 1-{PMAX} bp (e_motif_max_bp) and inside the 1-{PTGT} bp target of decision EW1; detected by the exact tract scan, '
                                              'listed as a seed the compound scan does not read; not a statement that no E organisation exists here'))
            for t0_, t1_, m, sd, nex, exbp, longest in join_near(exx):
                x, y = s + t0_, s + t1_; hs, sg, ctx, big = where(ch, x, y)
                add('tract_in_array', m, ch, x, y, ';'.join(sorted({h[0] for h in hs})), ';'.join(h[1] for h in hs), sg['monomer_class'] if sg else '', sg['evidence_label'] if sg else '',
                    f'{ch}:{x}-{y}', strand=sd, n_exact_tracts=nex, exact_tract_bp=exbp, tract_bp_max=longest, context=ctx, array_has_satellite_size_unit=big, context_unit_bp=sg.get('unit_bp', '') if sg else '',
                    note=f'motif of {len(m)} bp: above the scanned range 1-{PMAX} bp (EW1: detected, not validated)')
            for c in chains:                 # EW2: imperfect tract candidates (their own table; e_tracts.tsv stays the exact scan)
                x, y = s + c['start'], s + c['end']; hs, sg, ctx, big = where(ch, x, y); inside = [(s + a_, s + b_, m_) for a_, b_, m_, _ in ex_all if m_ == c['motif'] and a_ >= c['start'] and b_ <= c['end']]
                IMP.append(dict(genome=G, set=';'.join(sorted({h[0] for h in hs})), array_id=';'.join(h[1] for h in hs), monomer_class=sg['monomer_class'] if sg else '', chrom=ch, start0=x, end=y,
                                imperfect_tract_id=f"{G}_IT_{ch}_{x}_{y}_{c['motif']}", motif=c['motif'], primitive_period_bp=c['period'], observed_span_bp=y - x, approx_copy_count=round((y - x) / c['period'], 1),
                                approx_copy_count_method='observed span / period', periodic_identity=round(c['identity'], 4), mismatch_count=c['mismatch_count'], insertion_bp=c['insertion_bp'], deletion_bp=c['deletion_bp'],
                                phase_state=c['phase_state'], span_modulo_period=(y - x) % c['period'], exact_run_count=c['n_anchor'], longest_exact_run_bp=c['longest'], n_exact_tracts_inside=len(inside),
                                exact_tract_bp_inside=sum(b_ - a_ for a_, b_, _ in inside), exact_tract_ids=';'.join(f'{G}_T_{ch}_{a_}_{b_}_{m_}' for a_, b_, m_ in inside[:6]) + (f';...(+{len(inside) - 6})' if len(inside) > 6 else ''),
                                span_class=span_class(y - x, c['period']), strand=c['strand'], call_method=IMPERFECT_METHOD, context=ctx, context_unit_bp=sg.get('unit_bp', '') if sg else '',
                                at_window_edge='yes' if (c['start'] == 0 and s > 0) or (c['end'] == nseq and e < fa.length(ch)) else 'no', _exact=bool(c['n_anchor'] == 1 and c['identity'] >= 1.0)))
            for t0_, t1_, m, sd in ex:
                x, y = s + t0_, s + t1_; hs, sg, ctx, big = where(ch, x, y)
                TR.append(dict(genome=G, set=';'.join(sorted({h[0] for h in hs})), array_id=';'.join(h[1] for h in hs), monomer_class=sg['monomer_class'] if sg else '', chrom=ch, start0=x, end=y,
                               tract_id=f'{G}_T_{ch}_{x}_{y}_{m}', motif=m, period_bp=len(m), bp=y - x, strand=sd, context=ctx, context_unit_bp=sg.get('unit_bp', '') if sg else '',
                               context_evidence_label=sg['evidence_label'] if sg else '', array_has_satellite_size_unit=big,
                               at_window_edge='yes' if (t0_ == 0 and s > 0) or (t1_ == nseq and e < fa.length(ch)) else 'no'))
            for t0_, t1_, m, sd, nex, exbp, longest in join_near(ex):
                x, y = s + t0_, s + t1_; hs, sg, ctx, big = where(ch, x, y)
                add('tract_in_array', m, ch, x, y, ';'.join(sorted({h[0] for h in hs})), ';'.join(h[1] for h in hs), sg['monomer_class'] if sg else '', sg['evidence_label'] if sg else '',
                    f'{ch}:{x}-{y}', strand=sd, n_exact_tracts=nex, exact_tract_bp=exbp, tract_bp_max=longest, context=ctx, array_has_satellite_size_unit=big, context_unit_bp=sg.get('unit_bp', '') if sg else '')
    print(f'{G}: direct scan: {nwin} windows, {nbp / 1e6:.2f} Mb, {len(TR)} exact (motif)n tracts, {sum(r["bp"] for r in TR)} bp ({sum(1 for r in TR if r["at_window_edge"] == "yes")} cut by a window border); '
          f'{len(TRX)} exact tracts of {PMAX + 1}-{PTGT} bp motifs (not validated); {sum(1 for r in IMP if not r["_exact"])} imperfect tract candidates', flush=True)
    # ---- EW2: controls of the imperfect detector, written with every run; a candidate is SUPPORTED_IMPERFECT_TRACT only inside the cells (period x span class) whose controls pass
    import evidence_status as EST
    ICT = imperfect_controls(PTGT); IVAL = imperfect_validation(ICT); ICELL = imperfect_cell_ok(ICT)
    for r in IMP:
        cell = (r['primitive_period_bp'], r['span_class'] if r['span_class'] != 'span above 80 bp' else 'span 40-80 bp'); okc = ICELL.get(cell, False)
        if r.pop('_exact'): r.update(tract_category='EXACT_TRACT', evidence_status='SUPPORTED', confidence='exact', status_reason='one exact run: the tract of the exact scan (crosswalk in exact_tract_ids)' if r['n_exact_tracts_inside'] else 'one exact run')
        else: r.update(tract_category='SUPPORTED_IMPERFECT_TRACT' if okc else 'IMPERFECT_TRACT_CANDIDATE', evidence_status=EST.status(True, True, 'VALIDATED' if okc else 'PROVISIONAL'), confidence='controls of its cell pass' if okc else 'candidate',
                       status_reason=(f"planted controls of the cell period {cell[0]} bp | {cell[1]}: " + ('every kind >= 0.80 and NEG- <= 0.05' if okc else 'not all inside the limits (candidate only)') +
                                      '; a tract is not an E element and not a module; tolerances are PROPOSALS (decision EW2: calibration pending)'))
        if IMPERFECT_SEEDS and r['tract_category'] != 'EXACT_TRACT' and r['primitive_period_bp'] <= PMAX:      # optional seed source (settings e_imperfect_seeds = 1): the scan then also reads these regions
            add('imperfect_tract', r['motif'], r['chrom'], r['start0'], r['end'], r['set'], r['array_id'], r['monomer_class'], '', r['imperfect_tract_id'], context=r['context'],
                note=f"imperfect tract candidate ({r['tract_category']}); exact tract bp inside {r['exact_tract_bp_inside']} (flagged, not summed)", context_unit_bp=r['context_unit_bp'])
    # ---- 4 + 5. class-level seeds: short_period_class, compound_unit; and the row of every class
    for k in sorted(set(cons) | set(ECL)):
        sname, aid, cl = k; c = cons.get(k); ev = ECL.get(k) or {}; lab = ev.get('evidence_label', '')
        if c is None: CLS[k]['why'] = CLS[k]['why'] or 'no consensus row in 03_array_consensus.tsv (class known from the evidence table only)'; continue
        if not c or set(c) - set('ACGTN'): CLS[k]['why'] = CLS[k]['why'] or 'consensus empty or with letters other than A C G T N'; continue
        segs = seg_by_class.get(k, [])
        if not segs: CLS[k]['why'] = CLS[k]['why'] or 'no segment of this class in the segment table'; continue
        pu = fork_route.prim(c) if 'N' not in c else c; mots = {}
        if len(pu) <= PMAX:
            if state == 'evidence' and lab != 'motif_tract':       # finding 11: (motif)n consensus, another label
                m = sizerule.canonical(LC.strict_primitive(pu))
                for sg in segs: add('short_period_class', m, sg['chrom'], sg['start0'], sg['end'], sname, aid, cl, sg['evidence_label'], sg.get('segment_id', ''), ckey=k,
                                    note=f'consensus is ({pu})n; class label {lab or "none"}', context_unit_bp=len(c))
            if lab != 'compound_module': continue
        if lab == 'compound_module':
            pm = (ev.get('primitive_motif') or '').upper()
            if okseq(pm) and len(LC.strict_primitive(pm)) <= PMAX: mots[sizerule.canonical(LC.strict_primitive(pm))] = 'evidence primitive_motif'
        for m, L in circular_tract_motifs(c, PMAX, MB, MP).items(): mots.setdefault(m, f'consensus tract part {L} bp of {len(c)} bp')
        if not mots:
            CLS[k]['why'] = CLS[k]['why'] or 'consensus is not (motif)n and holds no (motif)n tract part: no class-level seed (exact tracts in its arrays are seeds through tract_in_array)'; continue
        for sg in segs:
            for m, why in sorted(mots.items()):
                add('compound_unit', m, sg['chrom'], sg['start0'], sg['end'], sname, aid, cl, sg['evidence_label'], sg.get('segment_id', ''), ckey=k,
                    note=why + ('; class label compound_module' if lab == 'compound_module' else ''), context_unit_bp=len(c))
    if state == 'fallback': print(f'{G}: FALLBACK mode: no class is labelled ({LC.NOT_COMPUTED}); the segments of a class = the route segments whose dominant class it is', flush=True)
    CR = []
    for k in sorted(set(cons) | set(ECL)):
        d = CLS[k]; c = cons.get(k) or ''; ev = ECL.get(k) or {}
        CR.append(dict(genome=G, set=k[0], array_id=k[1], monomer_class=k[2], unit_bp=len(c) or ev.get('unit_bp', ''), primitive_period_bp=len(fork_route.prim(c)) if okseq(c) else ev.get('primitive_period_bp', ''),
                       evidence_label=ev.get('evidence_label', ''), n_segments=len(seg_by_class.get(k, [])), seeded='yes' if d['src'] else 'no', seed_sources=';'.join(sorted(d['src'])), seed_motifs=';'.join(sorted(d['mot'])),
                       reason_not_seeded='' if d['src'] else d['why'] or 'no rule applied'))

    # ---- comparison with the old seed file
    oldp = a.old_seeds or os.path.join(fork, 'small_repeat_seeds.tsv'); old = collections.defaultdict(LC.Index); oldreg = collections.defaultdict(LC.Index); have_old = os.path.exists(oldp)
    OLD_MMAX = int(sc5.switch('e_motif_max_bp', PMAX) or PMAX)
    if have_old:
        byk = collections.defaultdict(list); n = 0
        for r in LC.rd(oldp):
            m = sizerule.canonical(sizerule.primitive(r['motif'].upper())); old[m].add(r['chrom'], int(r['start0']), int(r['end'])); n += 1
            if len(m) <= OLD_MMAX: byk[(m, r['chrom'])].append((int(r['start0']), int(r['end'])))
        for (m, ch), v in byk.items():
            cur = None
            for s, e in sorted(v):
                if cur and s - cur[1] <= a.scan_merge_bp: cur[1] = max(cur[1], e)
                else:
                    if cur: oldreg[m].add(ch, max(0, cur[0] - a.pad), cur[1] + a.pad)
                    cur = [s, e]
            if cur: oldreg[m].add(ch, max(0, cur[0] - a.pad), cur[1] + a.pad)
        SRC.add(G, 'small_repeat_seeds (old seed file, comparison only)', oldp, rows_in_file=n, note=f'old scan regions = seeds of motifs <= {OLD_MMAX} bp merged within {a.scan_merge_bp} bp, padded {a.pad} bp')
    else: SRC.add(G, 'small_repeat_seeds (old seed file, comparison only)', oldp, state='absent', note='columns old_seed_same_motif and in_old_scan_region = not_compared')
    def vs_old(m, ch, s, e):
        if not have_old: return 'not_compared', 'not_compared'
        return ('yes' if m in old and old[m].q(ch, s, e) else 'no'), ('yes' if m in oldreg and any(x[0] <= s and x[1] >= e for x in oldreg[m].q(ch, s, e)) else 'no')
    for r in INP: r['old_seed_same_motif'], r['in_old_scan_region'] = vs_old(r['motif'], r['chrom'], r['start0'], r['end'])

    # ---- merge, tables
    groups = merge_seeds(G, INP); sidx = collections.defaultdict(LC.Index)
    lst = lambda v, cap=12: ';'.join(v[:cap]) + (f';...(+{len(v) - cap})' if len(v) > cap else '')
    SEEDS = []
    for g in groups:
        rows = g['rows']; sidx[g['motif']].add(g['chrom'], g['start0'], g['end'], g['seed_id'])
        uniq = lambda k: sorted({x for r in rows for x in str(r.get(k) or '').split(';') if x})
        so, sr = vs_old(g['motif'], g['chrom'], g['start0'], g['end']); cnt = collections.Counter(r['seed_source'] for r in rows)
        SEEDS.append(dict(genome=G, set=';'.join(uniq('set')), array_id=lst(uniq('array_id')), monomer_class=lst(uniq('monomer_class')), chrom=g['chrom'], start0=g['start0'], end=g['end'], seed_id=g['seed_id'],
                          motif=g['motif'], period_bp=len(g['motif']) if g['motif'] != UNKNOWN else '', span_bp=g['end'] - g['start0'], seed_source=';'.join(sorted(cnt)), n_inputs=len(rows),
                          n_inputs_by_source=';'.join(f'{k}:{v}' for k, v in sorted(cnt.items())), evidence_label=';'.join(uniq('evidence_label')),
                          exact_tract_bp=sum(r['exact_tract_bp'] for r in rows if r['seed_source'] == 'tract_in_array'),
                          tract_bp_max=max((r['tract_bp_max'] for r in rows if r['seed_source'] == 'tract_in_array'), default=''),
                          array_has_satellite_size_unit=';'.join(uniq('array_has_satellite_size_unit')), old_seed_same_motif=so, in_old_scan_region=sr))
    for x in sidx.values(): x.finish()
    for r in TR + TRX + IMP:
        h = [z for z in sidx[r['motif']].q(r['chrom'], r['start0'], r['end']) if z[0] <= r['start0'] and z[1] >= r['end']] if r['motif'] in sidx else []
        r['seed_id'] = h[0][2] if h else ''
    head = [f'({G}; e_seed_tracts.py) size rule {act}, motif 1..{PMAX} bp, tract >= max({MB} bp, {MP} periods), pad {a.pad} bp; scope: {scope.text()}',
            f'evidence tables: {state}' + ('' if state == 'evidence' else f' (evidence_label = {LC.NOT_COMPUTED}: fork_evidence.py tables absent)')]
    TC = LC.KEY + ['tract_id', 'motif', 'period_bp', 'bp', 'strand', 'context', 'context_unit_bp', 'context_evidence_label', 'array_has_satellite_size_unit', 'at_window_edge', 'seed_id']
    TR.sort(key=lambda r: (r['chrom'], r['start0'], r['end'], r['motif']))
    LC.wr(os.path.join(dest, 'e_tracts.tsv'), TC, TR, ['e_tracts.tsv: every EXACT (motif)n tract of the direct scan = the layer motif_tract of the rejoin (bp of motif). A seed is not a tract.'] + head)
    # ---- copy-level parents (request of lane F5, decision CR5; 2026-11-29): the step-03 monomer copies each exact tract overlaps, with the copy id of step 03
    PL = LC.parent_copy_links(G, 'exact_tract', [(r['chrom'], r['start0'], r['end'], r['tract_id']) for r in TR + TRX], [(n_, d_) for n_, d_ in sets], os.path.join(dest, 'e_tract_parent_copies.tsv'),
                              ['e_tract_parent_copies.tsv: one row per exact (motif)n tract x step-03 monomer copy that overlap (>= 1 bp). feature_id = tract_id of e_tracts.tsv / e_tracts_not_validated.tsv; monomer_id = the copy id of 03_monomer_copies.tsv.',
                               'A tract outside every copy (spacer, pad) has no row. Offsets = genome strand, from the copy start: a link table, no alignment to the class consensus (unit columns need the profile lane).'] + head)
    SRC.add(G, 'copy-level parents of the tracts (03_monomer_copies of every set)', os.path.join(dest, 'e_tract_parent_copies.tsv'), rows_in_file=PL['links'], want_md5=False,
            note=f"{PL['features_with_parent']} of {PL['features']} tracts have a parent copy; sets read: {', '.join(PL['sets_read']) or 'none'}" + (f"; sets WITHOUT a copies table: {', '.join(PL['sets_absent'])}" if PL['sets_absent'] else ''))
    # ---- EW1 / EW2 (2026-11-29): the two added tract tables and the controls of the imperfect detector. e_tracts.tsv above is unchanged by them.
    TRX.sort(key=lambda r: (r['chrom'], r['start0'], r['end'], r['motif'])); IMP.sort(key=lambda r: (r['chrom'], r['start0'], r['end'], r['motif']))
    LC.wr(os.path.join(dest, 'e_tracts_not_validated.tsv'), TC + ['scan_state', 'evidence_status', 'status_reason'], TRX,
          [f'e_tracts_not_validated.tsv: EXACT tracts of primitive motifs of {PMAX + 1}-{PTGT} bp (decision EW1: detected, NOT scanned by the compound scan and NOT in the motif_tract layer until the 7-9 bp controls pass). Never to be read as absence.'] + head)
    LC.wr(os.path.join(dest, 'e_tracts_imperfect.tsv'), LC.KEY + IMP_COLS, IMP,
          ['e_tracts_imperfect.tsv: period-aware tract candidates that allow substitutions and small indels (decision EW2). A SEPARATE table: exact tracts stay in e_tracts.tsv; a row here that holds exact tracts names them',
           '(exact_tract_ids, exact_tract_bp_inside): the two tables are never added. EXACT_TRACT = one exact run; IMPERFECT_TRACT_CANDIDATE / SUPPORTED_IMPERFECT_TRACT by the planted controls of the cell (e_tracts_imperfect_controls.tsv).',
           f'method {IMPERFECT_METHOD}: anchor = exact stretch of >= {IMPERFECT_ANCHOR_PERIODS} periods and >= {IMPERFECT_ANCHOR_BP} bp; runs of >= max({IMPERFECT_WEAK_MATCHES}, period) matching lag positions chained at gaps <= period + {IMPERFECT_GAP_SLACK}; span >= max({MB} bp, {MP} periods). PROPOSAL values.',
           f'controls of this run: {IVAL["validation"]} over all cells ({IVAL["text"]})'] + head)
    for r in ICT: r['genome'] = G
    LC.wr(os.path.join(dest, 'e_tracts_imperfect_controls.tsv'), ['genome', 'control', 'period_bp', 'kind', 'span_class', 'n', 'recovered', 'rate', 'found_any', 'split_in_two', 'boundary_error_bp_median', 'note'], ICT,
          [f'planted controls of the imperfect tract detector ({IMPERFECT_METHOD}); per-cell rule: every POS- cell >= 0.80, every NEG- category <= 0.05: {IVAL["validation"]} ({IVAL["text"]})'])
    SC = LC.KEY + ['seed_id', 'motif', 'period_bp', 'span_bp', 'seed_source', 'n_inputs', 'n_inputs_by_source', 'evidence_label', 'exact_tract_bp', 'tract_bp_max', 'array_has_satellite_size_unit',
                   'old_seed_same_motif', 'in_old_scan_region']
    LC.wr(os.path.join(dest, 'e_seeds.tsv'), SC, SEEDS, ['e_seeds.tsv: SEEDS = regions the compound scan must read. span_bp is NOT bp of motif (exact_tract_bp is).'] + head)
    IC = LC.KEY + ['seed_id', 'motif', 'period_bp', 'seed_source', 'source_row', 'evidence_label', 'strand', 'n_exact_tracts', 'exact_tract_bp', 'tract_bp_max', 'context', 'context_unit_bp',
                   'array_has_satellite_size_unit', 'old_seed_same_motif', 'in_old_scan_region', 'note']
    INP.sort(key=lambda r: (r['chrom'], r['start0'], r['end'], r['motif'], r['seed_source'], str(r['source_row'])))
    LC.wr(os.path.join(dest, 'e_seed_inputs.tsv'), IC, INP, head)
    LC.wr(os.path.join(dest, 'e_seed_classes.tsv'), ['genome', 'set', 'array_id', 'monomer_class', 'unit_bp', 'primitive_period_bp', 'evidence_label', 'n_segments', 'seeded', 'seed_sources', 'seed_motifs', 'reason_not_seeded'], CR, head)

    # ---- summary
    SUM = []
    def srow(table, group, rows, key_bp, exact=None):
        c = collections.Counter(); bp = 0
        for r in rows:
            bp += key_bp(r); c['n'] += 1; c['old'] += r.get('old_seed_same_motif') == 'yes'; c['reg'] += r.get('in_old_scan_region') == 'yes'; c['new'] += r.get('in_old_scan_region') == 'no'
        nc = not have_old or (rows and 'in_old_scan_region' not in rows[0])
        SUM.append(dict(genome=G, table=table, group=group, rows=c['n'], span_bp=bp, exact_tract_bp='' if exact is None else exact, overlap_old_seed_same_motif='not_compared' if nc else c['old'],
                        inside_old_scan_region='not_compared' if nc else c['reg'], outside_old_scan_region_new='not_compared' if nc else c['new']))
    ibp = lambda r: r['end'] - r['start0']
    for s in SOURCES + (('imperfect_tract',) if IMPERFECT_SEEDS else ()): srow('seed inputs by seed_source', s, [r for r in INP if r['seed_source'] == s], ibp)
    T = [r for r in INP if r['seed_source'] == 'tract_in_array']
    for k in sorted({(r['array_has_satellite_size_unit'], r['context']) for r in T}):
        srow('tract_in_array by array_has_satellite_size_unit | context', ' | '.join(k), [r for r in T if (r['array_has_satellite_size_unit'], r['context']) == k], ibp)
    for k in sorted({r['period_bp'] for r in TR}): srow('exact tracts by period_bp', str(k), [r for r in TR if r['period_bp'] == k], ibp, sum(r['bp'] for r in TR if r['period_bp'] == k))
    srow('exact tracts', 'all', TR, ibp, sum(r['bp'] for r in TR))
    srow('exact tracts >= 20 bp (v4.9 template threshold)', '>= 20 bp', [r for r in TR if r['bp'] >= 20], ibp, sum(r['bp'] for r in TR if r['bp'] >= 20))
    srow('merged seeds', 'all', SEEDS, lambda r: r['span_bp'], sum(r['exact_tract_bp'] for r in SEEDS))
    for k, _ in collections.Counter(r['seed_source'] for r in SEEDS).most_common():
        srow('merged seeds by source combination', k, [r for r in SEEDS if r['seed_source'] == k], lambda r: r['span_bp'], sum(r['exact_tract_bp'] for r in SEEDS if r['seed_source'] == k))
    srow('merged seeds, motif unknown or longer than the micro motif max', f'> {PMAX} bp or unknown', [r for r in SEEDS if r['period_bp'] == '' or r['period_bp'] > PMAX], lambda r: r['span_bp'])
    cc = collections.Counter((r['seeded'], r['reason_not_seeded'].split(':')[0][:80]) for r in CR)
    for (sd, why), n in sorted(cc.items()): SUM.append(dict(genome=G, table='classes (e_seed_classes.tsv)', group=f'seeded {sd}' + (f': {why}' if why else ''), rows=n))
    # ---- EW1 / EW2 rows (added 2026-11-29, after every earlier row)
    for k in sorted({r['period_bp'] for r in TRX}): srow(f'exact tracts of motifs above the scanned range (NOT_VALIDATED, e_tracts_not_validated.tsv) by period_bp', str(k), [r for r in TRX if r['period_bp'] == k], ibp, sum(r['bp'] for r in TRX if r['period_bp'] == k))
    for cat in ('EXACT_TRACT', 'IMPERFECT_TRACT_CANDIDATE', 'SUPPORTED_IMPERFECT_TRACT'):
        for k in sorted({r['primitive_period_bp'] for r in IMP if r['tract_category'] == cat}):
            x = [r for r in IMP if r['tract_category'] == cat and r['primitive_period_bp'] == k]
            SUM.append(dict(genome=G, table=f'imperfect-scan rows by category and period (e_tracts_imperfect.tsv; never added to the exact tracts): {cat}', group=str(k), rows=len(x), span_bp=sum(r['observed_span_bp'] for r in x), exact_tract_bp=sum(r['exact_tract_bp_inside'] for r in x)))
    for k in range(1, PTGT + 1):
        x = [r for r in IMP if r['tract_category'] != 'EXACT_TRACT' and r['primitive_period_bp'] == k]
        SUM.append(dict(genome=G, table='imperfect candidates: observed, 20-bp sensitivity class, exploratory 8-bp class, and NEG- (the same windows base-shuffled)', group=f'period {k} bp', rows=len(x),
                        span_bp=sum(r['observed_span_bp'] for r in x), exact_tract_bp=f">= 20 bp: {sum(1 for r in x if r['observed_span_bp'] >= 20)}; chains of {IMPERFECT_RESCUE_BP}-{tract_min(k, MB, MP) - 1} bp (not written): {imp_small.get(k, 0)}; NEG- shuffled windows: {imp_neg.get(k, 0)}"))
    SUM.append(dict(genome=G, table='imperfect detector controls (per cell)', group=IVAL['validation'], rows=len(ICT), exact_tract_bp=IVAL['text']))
    LC.wr(os.path.join(dest, 'e_seeds_summary.tsv'), ['genome', 'table', 'group', 'rows', 'span_bp', 'exact_tract_bp', 'overlap_old_seed_same_motif', 'inside_old_scan_region', 'outside_old_scan_region_new'], SUM, head)
    SRC.add(G, 'genome FASTA (.fai)', fa.path + '.fai', rows_in_file=len(fa.idx), want_md5=False)
    SRC.write(os.path.join(dest, 'e_seeds_sources.tsv'))
    c = collections.Counter(r['seed_source'] for r in INP)
    print(f'{G}: {len(TR)} exact tracts; {len(INP)} seed rows (' + ', '.join(f'{k} {c[k]}' for k in SOURCES) + f') -> {len(SEEDS)} merged seeds (span {sum(r["span_bp"] for r in SEEDS)} bp, exact tract bp inside '
          f'{sum(r["exact_tract_bp"] for r in SEEDS)}); classes seeded {sum(1 for r in CR if r["seeded"] == "yes")} of {len(CR)}; {time.time() - t0:.0f} s; peak memory {LC.peak_mb()} MB; {dest}/e_seeds.tsv', flush=True)


if __name__ == '__main__':
    main()
