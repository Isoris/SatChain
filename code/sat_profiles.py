#!/usr/bin/env python3
"""sat_profiles.py (SatChain v5.0, 2026-11-27; NEW): conservation / variability PROFILES of every satDNA unit of the hierarchy, and
their comparisons at every level (author, 2026-11-27: "the variable versus less variable, a conservation score, and where it stretches
out ... summaries per satDNA, per family, in cross-species comparisons ... profiles of the diversity, divergence to consensus /
representative"; "for every copy of a same subfamily or V or level we have these ranges ... they are profiles"; "and comparisons").
Descriptive only: no mechanism and no rate is read from a divergence here.

UNITS   family, subfamily (V), letter (L) of the definitions (denovo_final: classes_families.tsv, family_representatives.fa,
        subfamilies.tsv / letters.tsv representatives = class consensus in support.tsv) and POOLED units without a coordinate system:
        all families of one evidence label (evidence_classes.tsv, label holding most copy bp of the family), of one unit-length bin,
        and the genome. A unit with fewer than MIN_COPIES usable copies, or a unit shorter than MIN_UNIT bp, is written NOT_TESTED with
        its count (never dropped). A subfamily (letter) whose classes are exactly those of its parent is the same set of copies: it is
        written once with same_as = parent, its numbers copied.
COPIES  step-03 copies (03_monomer_copies.tsv, both array sets) of the unit's classes, USABLE when strand_status = resolved (confident
        orientation; ambiguous and palindromic copies are not used), complete_or_truncated = complete, and copy length within
        [LEN_LO, LEN_HI] x unit length (others counted in copies_length_out_of_range). Per class at most POOL copies are kept while the
        table is streamed (the POOL lowest md5(set|monomer_id), so the kept set does not depend on row order).
SAMPLE  per unit at most CAP copies (CAP_LONG for units > LONG_BP), stratified: chromosomes in a seeded order, round robin over
        chromosomes, inside a chromosome round robin over arrays, inside an array copies by seeded priority; every seed = md5(unit id).
ALIGN   (MAFFT is not installed outside WSL on this machine, so no MSA program is used.) Star alignment to the unit representative:
        rotation and strand of each copy from edlib HW of the representative in the doubled copy, both strands (the strand used is
        written: step 03 orients copies to their CLASS consensus, which may sit on the other strand of the family representative);
        then parasail global alignment with affine gaps (match 2, mismatch -3, open 5, extend 2) of the rotated copy to the
        representative. Every representative column gets the copy's base or a deletion; bases of the copy between two columns are an
        INSERTION after the left column (an insertion before column 1 is written after the last column: the unit is circular).
        The copy is then aligned (same scoring, same rotation) to the unit CONSENSUS (below) for divergence to consensus.
PROFILE per representative column: representative base, consensus base (majority of A C G T gap), frequencies of A C G T N gap,
        divergence = 1 - frequency of the consensus base (gaps count as copies without that base), substitution divergence (among
        copies with a base), Shannon entropy over A C G T gap (bits), gap frequency, insertion frequency after the column, insertion
        lengths (median, max, the 5 most frequent lengths), coverage (copies aligned). CONSENSUS sequence = majority states, plus the
        modal insertion string after a column when insertion frequency > 0.5.
BLOCKS  (rules, all from the column profile; checked by the POS- controls)
        conserved_abs   >= MIN_CONS_RUN consecutive columns with divergence smoothed over SMOOTH columns <= CONS_DIV and each <= 2 CONS_DIV
        variable_abs    >= MIN_VAR_RUN consecutive columns with smoothed divergence >= VAR_DIV
        conserved_rel   >= MIN_CONS_RUN consecutive columns with smoothed divergence <= the unit's lower quartile of column divergence
                        (for units in which no column reaches CONS_DIV; written for every unit)
        indel hotspot   a column with insertion-after frequency >= HOT_FREQ (and >= HOT_MIN copies) = insertion; a column with gap
                        frequency >= HOT_FREQ (>= HOT_MIN copies) = deletion; neighbours within HOT_MERGE columns merged into one interval
                        (type insertion / deletion / mixed), with the peak frequency and the modal insertion length
COPY    divergence of every sampled copy to the consensus and to the representative: identity (matches / alignment columns),
        substitutions, transitions, transversions, insertion and deletion EVENTS (a run of gap columns = one event) and bp, Kimura
        2-parameter distance, and K2P with the RepeatMasker CpG rule (at a CpG of the consensus two transitions count as one, a single
        transition as 1/10). Distributions: min, q1, median, q3, max and the mode (1 % bin). LANDSCAPE: copies and bp per 1 % bin of
        K2P-CpG to consensus, per family, per evidence label and per genome; sampled numbers and numbers scaled to the copies in the genome.
LEVELS  each subfamily is profiled in its own coordinates and in its family's (coords = parent); each letter in its own and in its
        subfamily's. PARTITION (per parent with >= 2 tested children): per parent column total variability (1 - pooled frequency of the
        pooled majority state, children weighted by usable copies in the genome), within (weighted mean of each child's own
        divergence) and between = total - within; DEFINING columns = each tested child near-invariant (divergence <= FIX_DIV) and >= 2
        children with different states (these are the positions that separate the children).
PAIRS   one table, column `level`: subfamily_within_family and letter_within_subfamily (siblings, compared in the parent's columns),
        family_within_genome (families linked by the definitions: a class's second_family) and <level>[_<level>]_cross_species (every
        edge of the cross-species library, at family, subfamily and letter level, plus the named pairs; a unit written same_as its
        parent is compared with its parent's profile). Units: the two representatives are aligned (rotation and
        strand as above) and both profiles mapped on that alignment. Per aligned column: both_conserved (both <= CONS_DIV, same state),
        fixed_difference (both <= FIX_DIV, different states = diagnostic), variable_one (one >= VAR_DIV), both_variable, intermediate.
        Per pair: counts, shared conserved blocks, STRETCHES (columns of one representative with no partner in the other, and aligned
        columns whose gap or insertion frequency differs by >= 0.5) with the distance to each unit's own indel hotspots, Spearman and
        Pearson of the two divergence profiles, and the copy-divergence distributions compared (ranges, IQR overlap, KS D, Mann-Whitney P).
Commands
  controls --dest D                         POS- planted families, NEG- shuffled columns / random copies, POS- pair; writes
                                            sat_profiles_controls.tsv (method_validation read by the genome runs)
  genome   --genome G --copies-dir D03 --defs DEF --evidence EV --dest D [--families F ...] [--min-copies N] [--workers 2] [--fresh]
           D03 = folder holding existing/ and new/ 03_monomer_copies.tsv; checkpoint unit = family (code/checkpoint.py)
  robust   --genome G ... --families F ...      two disjoint samples of one family: correlation of the profiles
  pairs    --dest D --genomes Gar Mac --defs-dirs DEF_G DEF_M --edges <xsp library>/edges.tsv [--extra A:B ...]
Outputs (D): sat_profiles_units_<G>.tsv (every unit, every level, pooled rows), sat_profiles_family_<G>.tsv (family rows),
  sat_profiles_positions_<G>.tsv.gz, sat_profiles_copies_<G>.tsv.gz, sat_profiles_blocks_<G>.tsv, sat_profiles_landscape_<G>.tsv,
  sat_profiles_partition_<G>.tsv, sat_profiles_siblings_<G>.tsv, sat_profiles_consensus_<G>.fa, RUN_<G>.json;
  sat_profiles_pairs.tsv, sat_profiles_pair_columns.tsv.gz; sat_profiles_controls.tsv; sat_profiles_robust_<G>.tsv"""
import argparse, collections, csv, gzip, hashlib, io, json, math, os, random, sys, time
import numpy as np, edlib, parasail
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import checkpoint as ckp
csv.field_size_limit(1 << 30)
TAB = '\t'
CAP = 300; CAP_LONG = 100; LONG_BP = 1000; POOL = 300; MIN_COPIES = 30; MIN_UNIT = 10; LEN_LO = 0.5; LEN_HI = 2.0
CONS_DIV = 0.05; VAR_DIV = 0.20; FIX_DIV = 0.10; SMOOTH = 5; MIN_CONS_RUN = 8; MIN_VAR_RUN = 8      # MIN_VAR_RUN 5 -> 8 on 2026-11-27: with 5, 39 runs of 5-9 columns in 200 NEG- shuffles
HOT_FREQ = 0.10; HOT_MIN = 5; HOT_MERGE = 2; STRETCH_DIFF = 0.5; BG = 0.10
SCORE = dict(match=2, mismatch=-3, open=5, extend=2)
MAT = parasail.matrix_create('ACGTN', SCORE['match'], SCORE['mismatch'])
COMP = str.maketrans('ACGTNacgtn', 'TGCANtgcan'); BASES = 'ACGT'; STATES = 'ACGTN-'; CODE = {c: i for i, c in enumerate('ACGT')}
GAP = 5; NCODE = 4
METHOD = 'sat_profiles_v1 (star alignment edlib-rotation + parasail affine NW; blocks/hotspots rules of the docstring)'
VERSION = '2026-11-27'


def rc(s): return s.translate(COMP)[::-1]
def md5i(s): return int(hashlib.md5(s.encode()).hexdigest()[:12], 16)


# ----------------------------------------------------------------------------------------------------------------- alignment core
def orient(ref, s, only=None):
    """strand and rotation of copy s on ref: edlib HW of ref (or its first len(s) bases when 2 len(s) < len(ref)) in the doubled copy,
    both strands (or only the strand `only`). Returns (strand '+'/'-', rotated copy, rotation offset, edit distance)."""
    best = None
    for strand, q in (('+', s), ('-', rc(s))):
        if only and strand != only: continue
        r = ref if 2 * len(q) >= len(ref) else ref[:len(q)]
        a = edlib.align(r, q + q, mode='HW', task='locations')
        if a['editDistance'] < 0: continue
        if best is None or a['editDistance'] < best[3]: best = (strand, q, a['locations'][0][0] % len(q), a['editDistance'])
    strand, q, k, ed = best
    return strand, q[k:] + q[:k], k, ed


def nw(q, ref):
    """parasail global affine alignment, returns the CIGAR as a list of (n, op) with op in = X I D (I = base of q only, D = ref only)"""
    cig = parasail.nw_trace_striped_16(q, ref, SCORE['open'], SCORE['extend'], MAT).cigar.decode
    if isinstance(cig, bytes): cig = cig.decode()
    out = []; num = ''
    for ch in cig:
        if ch.isdigit(): num += ch
        else: out.append((int(num), ch)); num = ''
    return out


def walk(q, ref, cig):
    """codes (len ref: 0-3 base, 4 N, 5 gap), insertion strings after each ref column {col: str}, and copy statistics"""
    L = len(ref); codes = np.full(L, GAP, np.int8); ins = {}; i = j = 0
    st = dict(match=0, subs=0, ts=0, tv=0, ins_events=0, ins_bp=0, del_events=0, del_bp=0, cols=0)
    ts_at = np.zeros(L, bool); tv_at = np.zeros(L, bool); based = np.zeros(L, bool)
    for n, op in cig:
        st['cols'] += n
        if op in '=X':
            for _ in range(n):
                b = q[i]; c = CODE.get(b, NCODE); codes[j] = c; r = ref[j]
                if c < 4 and r in CODE:
                    based[j] = True
                    if b == r: st['match'] += 1
                    else:
                        st['subs'] += 1
                        if (b in 'AG') == (r in 'AG'): st['ts'] += 1; ts_at[j] = True
                        else: st['tv'] += 1; tv_at[j] = True
                i += 1; j += 1
        elif op == 'I':
            col = (j - 1) % L; ins[col] = ins.get(col, '') + q[i:i + n]; i += n; st['ins_events'] += 1; st['ins_bp'] += n
        elif op == 'D':
            j += n; st['del_events'] += 1; st['del_bp'] += n
    nb = int(based.sum()); st['compared'] = nb
    st['identity'] = st['match'] / st['cols'] if st['cols'] else float('nan')
    st['k2p'] = k2p(st['ts'], st['tv'], nb)
    # RepeatMasker CpG rule: at a CpG of the reference, two transitions count as one transition, one transition as 1/10
    ts_adj = float(st['ts'])
    for p in range(L - 1):
        if ref[p] == 'C' and ref[p + 1] == 'G':
            t = int(ts_at[p]) + int(ts_at[p + 1])
            if t == 2: ts_adj -= 1
            elif t == 1: ts_adj -= 0.9
    st['k2p_cpg'] = k2p(ts_adj, st['tv'], nb)
    return codes, ins, st


def k2p(ts, tv, n):
    if n <= 0: return float('nan')
    p = ts / n; q = tv / n; a = 1 - 2 * p - q; b = 1 - 2 * q
    if a <= 0 or b <= 0: return float('nan')            # saturated: written as NA
    return -0.5 * math.log(a) - 0.25 * math.log(b) + 0.0   # + 0.0: no '-0.0' in the tables


def align_copy(ref, s, rotated=None):
    if rotated is None: strand, q, k, _ = orient(ref, s)
    else: strand, q, k = rotated
    codes, ins, st = walk(q, ref, nw(q, ref))
    return dict(strand=strand, rot=k, q=q, codes=codes, ins=ins, st=st)


# ----------------------------------------------------------------------------------------------------------------- profile
def profile(ref, alns):
    """column profile of the aligned copies on ref (see docstring)"""
    L = len(ref); n = len(alns); M = np.array([a['codes'] for a in alns], np.int8) if n else np.zeros((0, L), np.int8)
    F = np.zeros((L, 6));
    for c in range(6): F[:, c] = (M == c).sum(0)
    insn = np.zeros(L); inslen = [collections.Counter() for _ in range(L)]; insstr = [collections.Counter() for _ in range(L)]
    for a in alns:
        for col, s in a['ins'].items(): insn[col] += 1; inslen[col][len(s)] += 1; insstr[col][s] += 1
    cov = F.sum(1); fr = F / np.maximum(cov[:, None], 1)
    st5 = np.concatenate([F[:, :4], F[:, 5:6]], 1)                       # A C G T gap
    cons_i = st5.argmax(1); cons = ''.join('ACGT-'[c] for c in cons_i)
    cons_f = st5[np.arange(L), cons_i] / np.maximum(cov, 1); div = 1 - cons_f
    nb = F[:, :4].sum(1); bmax = F[:, :4].max(1); sdiv = np.where(nb > 0, 1 - bmax / np.maximum(nb, 1), np.nan)
    p5 = st5 / np.maximum(st5.sum(1, keepdims=True), 1)
    with np.errstate(divide='ignore', invalid='ignore'): ent = -np.nansum(np.where(p5 > 0, p5 * np.log2(p5), 0), 1)
    insf = insn / max(n, 1)
    seq = []
    for j in range(L):
        if cons[j] != '-': seq.append(cons[j])
        if insf[j] > 0.5:
            ln = inslen[j].most_common(1)[0][0]; s = max((x for x in insstr[j].items() if len(x[0]) == ln), key=lambda x: (x[1], x[0]))[0]
            seq.append(s)
    return dict(L=L, n=n, ref=ref, F=F, fr=fr, cov=cov, cons=cons, div=div, sdiv=sdiv, ent=ent, gapf=fr[:, 5], insf=insf,
                inslen=inslen, consensus=''.join(seq))


def smooth(x, w=SMOOTH):
    k = np.ones(w) / w; pad = w // 2
    xp = np.concatenate([x[-pad:], x, x[:pad]]) if len(x) > w else np.pad(x, pad, mode='edge')   # circular unit
    return np.convolve(xp, k, mode='valid')[:len(x)]


def runs(mask, minlen):
    out = []; s = None
    for i, m in enumerate(list(mask) + [False]):
        if m and s is None: s = i
        elif not m and s is not None:
            if i - s >= minlen: out.append((s, i))
            s = None
    return out


def blocks(P):
    """intervals 0-based half-open on the representative: list of dict(type, start0, end, ...)"""
    div = P['div']; sm = smooth(div); out = []
    for s, e in runs((sm <= CONS_DIV) & (div <= 2 * CONS_DIV), MIN_CONS_RUN): out.append(dict(type='conserved_abs', start0=s, end=e, mean_div=float(div[s:e].mean())))
    for s, e in runs(sm >= VAR_DIV, MIN_VAR_RUN): out.append(dict(type='variable_abs', start0=s, end=e, mean_div=float(div[s:e].mean())))
    q1 = float(np.quantile(div, 0.25))
    for s, e in runs(sm <= q1, MIN_CONS_RUN): out.append(dict(type='conserved_rel', start0=s, end=e, mean_div=float(div[s:e].mean()), rule_value=round(q1, 4)))
    return out + hotspots(P)


def hotspots(P):
    n = P['n']; mn = max(HOT_MIN, 0)
    ins = [(j, 'insertion') for j in range(P['L']) if P['insf'][j] >= HOT_FREQ and P['insf'][j] * n >= mn]
    dele = [(j, 'deletion') for j in range(P['L']) if P['gapf'][j] >= HOT_FREQ and P['gapf'][j] * n >= mn]
    pts = sorted(ins + dele); out = []
    for j, t in pts:
        if out and j - out[-1]['end'] + 1 <= HOT_MERGE + 1 and j >= out[-1]['start0']:
            o = out[-1]; o['end'] = max(o['end'], j + 1); o['kinds'].add(t)
        else: out.append(dict(start0=j, end=j + 1, kinds={t}))
    res = []
    for o in out:
        s, e = o['start0'], o['end']; t = o['kinds'].pop() if len(o['kinds']) == 1 else 'mixed'
        lens = collections.Counter()
        for j in range(s, e): lens.update(P['inslen'][j])
        res.append(dict(type='hotspot_' + t, start0=s, end=e, peak_ins_freq=round(float(P['insf'][s:e].max()), 4),
                        peak_gap_freq=round(float(P['gapf'][s:e].max()), 4), modal_ins_len=(lens.most_common(1)[0][0] if lens else '')))
    return res


def qstats(x, prefix, nd=4):
    x = np.array([v for v in x if v is not None and v == v], float)
    if not len(x): return {f'{prefix}_{k}': '' for k in ('min', 'q1', 'median', 'q3', 'max')}
    q = np.quantile(x, [0, .25, .5, .75, 1])
    return {f'{prefix}_{k}': round(float(v), nd) for k, v in zip(('min', 'q1', 'median', 'q3', 'max'), q)}


def mode_bin(x):
    x = [v for v in x if v == v]
    if not x: return ''
    c = collections.Counter(int(v * 100) for v in x); return min(c, key=lambda b: (-c[b], b))


# ----------------------------------------------------------------------------------------------------------------- one unit
def stratified(pool, key, cap, exclude=()):
    """pool: list of copy tuples (uid, array, chrom, cls, set, seq); round robin chromosomes -> arrays -> copies, all seeded by key"""
    ex = set(exclude); byc = collections.defaultdict(lambda: collections.defaultdict(list))
    for c in pool:
        if c[0] not in ex: byc[c[2]][c[1]].append(c)
    order = sorted(byc, key=lambda ch: md5i(f'{key}|chr|{ch}'))
    queues = {}
    for ch in order:
        arrs = sorted(byc[ch], key=lambda a: md5i(f'{key}|arr|{a}'))
        queues[ch] = [collections.deque(sorted(byc[ch][a], key=lambda c: md5i(f'{key}|cp|{c[0]}'))) for a in arrs]
    ptr = {ch: 0 for ch in order}; out = []
    while len(out) < cap and order:
        nxt = []
        for ch in order:
            if len(out) >= cap: nxt.append(ch); continue
            qs = queues[ch]; tries = 0
            while tries < len(qs) and not qs[ptr[ch] % len(qs)]: ptr[ch] += 1; tries += 1
            if tries >= len(qs): continue
            out.append(qs[ptr[ch] % len(qs)].popleft()); ptr[ch] += 1; nxt.append(ch)
        order = [ch for ch in nxt if any(queues[ch])]
    return out


def run_unit(ref, sample, parent_ref=None):
    """aligns the sample to ref (own coordinates), builds the profile, the consensus, realigns to the consensus; optionally aligns the
    same copies to the parent's representative (parent coordinates). Returns dict."""
    alns = class_strand(ref, sample)
    P = profile(ref, alns); cons = P['consensus'] or ref
    stc = []
    for a in alns:
        o = orient(cons, a['q'])                   # the copy is already in rep frame; consensus may differ by indels: re-orient cheaply
        stc.append(walk(o[1], cons, nw(o[1], cons))[2])
    Pp = None
    if parent_ref is not None: Pp = profile(parent_ref, class_strand(parent_ref, sample))
    return dict(P=P, alns=alns, stc=stc, Pp=Pp)


def class_strand(ref, sample):
    """step 03 orients every copy to its CLASS consensus, so the strand of a copy on the representative is a property of its class:
    each copy is oriented on its own first; a class (array, class) with >= 3 sampled copies takes the strand of the majority of its
    copies, and the copies of the other strand are realigned on that strand (flag 'class_strand_forced')."""
    own = [orient(ref, c[5]) for c in sample]; vote = collections.defaultdict(collections.Counter)
    for c, o in zip(sample, own): vote[(c[1], c[3])][o[0]] += 1
    alns = []
    for c, o in zip(sample, own):
        v = vote[(c[1], c[3])]; forced = False
        if sum(v.values()) >= 3:
            maj = max(v, key=lambda s: (v[s], s == '+'))
            if o[0] != maj: o = orient(ref, c[5], only=maj); forced = True
        a = align_copy(ref, c[5], rotated=(o[0], o[1], o[2])); a['forced'] = forced; alns.append(a)
    return alns


def unit_summary(U, sample, extra):
    P = U['P']; div = P['div']; bl = blocks(P)
    k2c = [s['k2p_cpg'] for s in U['stc']]; idc = [s['identity'] for s in U['stc']]; idr = [a['st']['identity'] for a in U['alns']]
    k2r = [a['st']['k2p'] for a in U['alns']]
    ev = [s['ins_events'] + s['del_events'] for s in U['stc']]; ebp = [s['ins_bp'] + s['del_bp'] for s in U['stc']]
    sub100 = [100 * s['subs'] / max(s['compared'], 1) for s in U['stc']]
    lens = [len(c[5]) for c in sample]
    hs = [b for b in bl if b['type'].startswith('hotspot')]
    cb = [b for b in bl if b['type'] == 'conserved_abs']; vb = [b for b in bl if b['type'] == 'variable_abs']; rb = [b for b in bl if b['type'] == 'conserved_rel']
    r = dict(extra)
    r.update(sampled_copies=len(sample), sampled_arrays=len({c[1] for c in sample}), sampled_chromosomes=len({c[2] for c in sample}),
             strand_minus_vs_rep_share=round(sum(a['strand'] == '-' for a in U['alns']) / len(sample), 4),
             class_strand_forced_share=round(sum(a.get('forced', False) for a in U['alns']) / len(sample), 4))
    r.update(qstats(lens, 'copy_bp', 1)); r['copy_bp_cv'] = round(float(np.std(lens) / max(np.mean(lens), 1)), 4)
    r.update(qstats(k2c, 'k2p_cpg_to_consensus')); r['k2p_cpg_to_consensus_mode_bin_pct'] = mode_bin(k2c)
    r['k2p_cpg_saturated_copies'] = sum(1 for v in k2c if v != v)
    r.update(qstats(idc, 'identity_to_consensus')); r.update(qstats(idr, 'identity_to_rep')); r.update(qstats(k2r, 'k2p_to_rep'))
    r.update(qstats(sub100, 'subs_per_100bp_to_consensus', 2)); r.update(qstats(ev, 'indel_events_to_consensus', 1)); r.update(qstats(ebp, 'indel_bp_to_consensus', 1))
    r.update(qstats(div, 'column_divergence')); r['column_divergence_mean'] = round(float(div.mean()), 4)
    r['share_columns_conserved'] = round(float((div <= CONS_DIV).mean()), 4); r['share_columns_variable'] = round(float((div >= VAR_DIV).mean()), 4)
    r['conserved_blocks'] = len(cb); r['conserved_bp'] = sum(b['end'] - b['start0'] for b in cb)
    r['conserved_block_intervals'] = ';'.join(f"{b['start0'] + 1}-{b['end']}" for b in cb)
    r['variable_blocks'] = len(vb); r['variable_bp'] = sum(b['end'] - b['start0'] for b in vb)
    r['variable_block_intervals'] = ';'.join(f"{b['start0'] + 1}-{b['end']}" for b in vb)
    r['conserved_rel_blocks'] = len(rb); r['conserved_rel_bp'] = sum(b['end'] - b['start0'] for b in rb)
    r['indel_hotspots'] = len(hs)
    r['indel_hotspot_positions'] = ';'.join(f"{b['start0'] + 1}-{b['end']}:{b['type'][8:]}:{max(b['peak_ins_freq'], b['peak_gap_freq'])}" for b in hs)
    r['consensus_bp'] = len(U['P']['consensus']);
    o = orient(P['ref'], P['consensus']) if P['consensus'] else None
    r['consensus_identity_to_rep'] = round(1 - o[3] / max(len(P['ref']), 1), 4) if o else ''
    return r, bl


def pos_rows(G, level, uid, coords, P):
    out = []
    for j in range(P['L']):
        fr = P['fr'][j]; il = P['inslen'][j]; lens = sorted(il.elements())
        out.append([G, level, uid, coords, j + 1, P['ref'][j], P['cons'][j]] + [f'{x:.4f}' for x in fr] +
                   [f"{P['div'][j]:.4f}", '' if P['sdiv'][j] != P['sdiv'][j] else f"{P['sdiv'][j]:.4f}", f"{P['ent'][j]:.4f}",
                    f"{P['gapf'][j]:.4f}", f"{P['insf'][j]:.4f}", (lens[len(lens) // 2] if lens else ''), (max(lens) if lens else ''),
                    ';'.join(f'{k}:{v}' for k, v in sorted(il.items(), key=lambda kv: (-kv[1], kv[0]))[:5]), int(P['cov'][j])])
    return out


POS_COLS = ['genome', 'level', 'unit_id', 'coords', 'pos_1based', 'rep_base', 'consensus_state', 'freq_A', 'freq_C', 'freq_G', 'freq_T',
            'freq_N', 'freq_gap', 'divergence', 'substitution_divergence', 'entropy_bits', 'gap_freq', 'insertion_after_freq',
            'insertion_len_median', 'insertion_len_max', 'insertion_lengths_top5', 'coverage']
COPY_COLS = ['genome', 'level', 'unit_id', 'set', 'monomer_id', 'array_id', 'chrom', 'monomer_class', 'copy_bp', 'strand_vs_rep',
             'rotation_bp', 'identity_to_rep', 'k2p_to_rep', 'identity_to_consensus', 'subs_to_consensus', 'transitions', 'transversions',
             'ins_events', 'ins_bp', 'del_events', 'del_bp', 'k2p_to_consensus', 'k2p_cpg_to_consensus']


def copy_rows(G, level, uid, sample, U):
    out = []
    for c, a, s in zip(sample, U['alns'], U['stc']):
        f = lambda v: '' if v != v else round(v, 5)
        out.append([G, level, uid, c[4], c[0], c[1], c[2], c[3], len(c[5]), a['strand'], a['rot'], f(a['st']['identity']), f(a['st']['k2p']),
                    f(s['identity']), s['subs'], s['ts'], s['tv'], s['ins_events'], s['ins_bp'], s['del_events'], s['del_bp'], f(s['k2p']), f(s['k2p_cpg'])])
    return out


# ----------------------------------------------------------------------------------------------------------------- comparisons
def lite(P, kvals=None, hot=None, cblocks=None):
    """the part of a profile used by comparisons (also rebuilt from the written tables in the pairs stage)"""
    if hot is None:
        bl = blocks(P); hot = [(b['start0'], b['end']) for b in bl if b['type'].startswith('hotspot')]
        cblocks = [(b['start0'], b['end']) for b in bl if b['type'] == 'conserved_abs']
    return dict(L=P['L'], cons=P['cons'], div=np.asarray(P['div'], float), gapf=np.asarray(P['gapf'], float), insf=np.asarray(P['insf'], float),
                rep=P['ref'], hot=hot, cblocks=cblocks, k=[v for v in (kvals or []) if v is not None and v == v])


def col_class(da, db, ca, cb):
    if da <= FIX_DIV and db <= FIX_DIV and ca != cb: return 'fixed_difference'
    if da <= CONS_DIV and db <= CONS_DIV: return 'both_conserved'
    if da >= VAR_DIV and db >= VAR_DIV: return 'both_variable'
    if da >= VAR_DIV or db >= VAR_DIV: return 'variable_one'
    return 'intermediate'


def intervals(idx):
    idx = sorted(set(idx)); out = []
    for i in idx:
        if out and i == out[-1][1]: out[-1][1] = i + 1
        else: out.append([i, i + 1])
    return out


def near(iv, hot):
    """bp between interval iv and the nearest hotspot (0 = overlapping or touching); intervals 0-based half-open"""
    if not hot: return ''
    return min(max(0, h[0] - iv[1], iv[0] - h[1]) for h in hot)


def compare(A, B, cmap, level, ida, idb, ga, gb, extra=None):
    """cmap: list of (colA or None, colB or None) in alignment order. Returns (summary row, per-column rows)."""
    from scipy import stats
    cols = []; cnt = collections.Counter(); onlyA = []; onlyB = []; diffA = []; diffB = []; both = []
    for a, b in cmap:
        if a is None: onlyB.append(b); continue
        if b is None: onlyA.append(a); continue
        k = col_class(A['div'][a], B['div'][b], A['cons'][a], B['cons'][b]); cnt[k] += 1; both.append((a, b))
        if abs(A['gapf'][a] - B['gapf'][b]) >= STRETCH_DIFF or abs(A['insf'][a] - B['insf'][b]) >= STRETCH_DIFF: diffA.append(a); diffB.append(b)
        cols.append([level, ida, idb, a + 1, b + 1, A['cons'][a], B['cons'][b], round(float(A['div'][a]), 4), round(float(B['div'][b]), 4),
                     round(float(A['gapf'][a]), 4), round(float(B['gapf'][b]), 4), round(float(A['insf'][a]), 4), round(float(B['insf'][b]), 4), k])
    # shared conserved blocks: runs of aligned columns where both are <= CONS_DIV
    shared = []; cur = []; LB = B['L']
    adj = lambda b0, b1: (b1 - b0) % LB in (1, LB - 1)          # b may run backwards (other strand) and wrap (rotation)
    for a, b in both + [(None, None)]:
        if a is not None and A['div'][a] <= CONS_DIV and B['div'][b] <= CONS_DIV and (not cur or (a == cur[-1][0] + 1 and adj(cur[-1][1], b))): cur.append((a, b)); continue
        if len(cur) >= MIN_CONS_RUN: shared.append(cur)
        cur = [(a, b)] if (a is not None and A['div'][a] <= CONS_DIV and B['div'][b] <= CONS_DIV) else []
    da = np.array([A['div'][a] for a, b in both]); db = np.array([B['div'][b] for a, b in both])
    sp = stats.spearmanr(da, db)[0] if len(da) > 3 and da.std() > 0 and db.std() > 0 else float('nan')
    pe = float(np.corrcoef(da, db)[0, 1]) if len(da) > 3 and da.std() > 0 and db.std() > 0 else float('nan')
    sA = intervals(onlyA); sB = intervals(onlyB); dA = intervals(diffA); dB = intervals(diffB)
    fmt = lambda ivs, hot: ';'.join(f'{s + 1}-{e}' + (f'(hotspot_dist={near((s, e), hot)})' if hot else '(no_hotspot)') for s, e in ivs)
    # where does a stretch of one sit in the other? runs of consecutive alignment columns where the other has no column, written in
    # the own coordinates of the unit that carries them, '@after<k>' = the last column of the OTHER unit before the run (alignment order)
    def anchor(mine_first):
        out = []; run = []; prev = None
        for a, b in list(cmap) + [(-1, -1)]:
            m, o = (a, b) if mine_first else (b, a)
            if o is None and m is not None: run.append(m); continue
            if run: out.append(f'{min(run) + 1}-{max(run) + 1}@after{(prev + 1) if prev is not None else 0}'); run = []
            if o is not None and o != -1: prev = o
        return ';'.join(out)
    ka, kb = A['k'], B['k']; r = dict(level=level, genome_a=ga, unit_a=ida, genome_b=gb, unit_b=idb, length_a=A['L'], length_b=B['L'])
    if extra: r.update(extra)
    r.update(aligned_columns=len(both), **{f'cols_{k}': cnt[k] for k in ('both_conserved', 'fixed_difference', 'variable_one', 'both_variable', 'intermediate')})
    r['fixed_difference_positions_a'] = ';'.join(str(c[3]) for c in cols if c[-1] == 'fixed_difference')
    r['share_fixed_difference'] = round(cnt['fixed_difference'] / max(len(both), 1), 4)
    r['shared_conserved_blocks'] = len(shared)
    r['shared_conserved_intervals_a'] = ';'.join(f'{c[0][0] + 1}-{c[-1][0] + 1}' for c in shared)
    r['shared_conserved_intervals_b'] = ';'.join(f'{c[0][1] + 1}-{c[-1][1] + 1}' for c in shared)
    r['stretch_only_a'] = anchor(True); r['stretch_only_a_bp'] = len(onlyA); r['stretch_only_a_vs_own_hotspots'] = fmt(sA, A['hot'])
    r['stretch_only_b'] = anchor(False); r['stretch_only_b_bp'] = len(onlyB); r['stretch_only_b_vs_own_hotspots'] = fmt(sB, B['hot'])
    r['indel_frequency_difference_a'] = fmt(dA, A['hot']); r['indel_frequency_difference_b'] = fmt(dB, B['hot'])
    r['spearman_divergence'] = '' if sp != sp else round(float(sp), 4); r['pearson_divergence'] = '' if pe != pe else round(pe, 4)
    r['mean_divergence_a'] = round(float(da.mean()), 4) if len(da) else ''; r['mean_divergence_b'] = round(float(db.mean()), 4) if len(db) else ''
    for nm, k in (('a', ka), ('b', kb)): r.update(qstats(k, f'k2p_cpg_{nm}'))
    if len(ka) >= 5 and len(kb) >= 5:
        qa = np.quantile(ka, [.25, .75]); qb = np.quantile(kb, [.25, .75]); ov = max(0, min(qa[1], qb[1]) - max(qa[0], qb[0])); span = max(qa[1], qb[1]) - min(qa[0], qb[0])
        r['iqr_overlap'] = round(float(ov / span), 4) if span > 0 else 1.0
        r['range_overlap'] = 'yes' if min(max(ka), max(kb)) >= max(min(ka), min(kb)) else 'no'
        r['ks_D'] = round(float(stats.ks_2samp(ka, kb).statistic), 4)
        try: r['mannwhitney_p'] = float(f'{stats.mannwhitneyu(ka, kb).pvalue:.3g}')
        except ValueError: r['mannwhitney_p'] = ''
    else: r.update(iqr_overlap='', range_overlap='', ks_D='', mannwhitney_p='')
    return r, cols


PAIR_COLS = ['level', 'genome_a', 'unit_a', 'genome_b', 'unit_b', 'parent', 'link', 'rep_identity', 'rep_strand', 'length_a', 'length_b',
             'aligned_columns', 'cols_both_conserved', 'cols_fixed_difference', 'cols_variable_one', 'cols_both_variable', 'cols_intermediate',
             'share_fixed_difference', 'fixed_difference_positions_a', 'shared_conserved_blocks', 'shared_conserved_intervals_a',
             'shared_conserved_intervals_b', 'stretch_only_a', 'stretch_only_a_bp', 'stretch_only_a_vs_own_hotspots', 'stretch_only_b',
             'stretch_only_b_bp', 'stretch_only_b_vs_own_hotspots', 'indel_frequency_difference_a', 'indel_frequency_difference_b',
             'spearman_divergence', 'pearson_divergence', 'mean_divergence_a', 'mean_divergence_b'] + \
            [f'k2p_cpg_{x}_{k}' for x in 'ab' for k in ('min', 'q1', 'median', 'q3', 'max')] + ['iqr_overlap', 'range_overlap', 'ks_D', 'mannwhitney_p']
PCOL_COLS = ['level', 'unit_a', 'unit_b', 'pos_a', 'pos_b', 'state_a', 'state_b', 'div_a', 'div_b', 'gapf_a', 'gapf_b', 'insf_a', 'insf_b', 'column_class']


def rep_map(ra, rb):
    """align representative b onto a (rotation, strand), returns (cmap, identity, strand); cmap columns of b in b's own coordinates"""
    strand, q, k, _ = orient(ra, rb); Lb = len(rb); cig = nw(q, ra); i = j = 0; cmap = []; m = 0; cols = 0
    def bpos(i):   # position in the rotated (and maybe reverse-complemented) b -> b's own column
        p = (i + k) % Lb
        return p if strand == '+' else Lb - 1 - p
    for n, op in cig:
        cols += n
        for _ in range(n):
            if op in '=X': cmap.append((j, bpos(i))); m += op == '='; i += 1; j += 1
            elif op == 'I': cmap.append((None, bpos(i))); i += 1
            else: cmap.append((j, None)); j += 1
    return cmap, round(m / max(cols, 1), 4), strand


def flip(L, strand):
    """for a '-' mapping, b's own profile must be complemented when compared to a: returns a function on the lite profile"""
    return strand == '-'


def lite_rc_states(B):
    tr = str.maketrans('ACGT-', 'TGCA-'); B = dict(B); B['cons'] = B['cons'].translate(tr)
    # insertion after column j on the - strand is an insertion before j: shift by one column (circular)
    B['insf'] = np.roll(B['insf'], 1); return B


def partition(Ppar, children, weights):
    """children: {child id: profile in PARENT coordinates}; returns (row, defining columns list)"""
    L = Ppar['L']; ids = sorted(children); w = np.array([weights[c] for c in ids], float); w = w / w.sum()
    tot = np.zeros(L); within = np.zeros(L); defining = []
    for j in range(L):
        F = np.array([[children[c]['fr'][j][0], children[c]['fr'][j][1], children[c]['fr'][j][2], children[c]['fr'][j][3], children[c]['fr'][j][5]] for c in ids])
        pooled = (w[:, None] * F).sum(0); tot[j] = 1 - pooled.max(); within[j] = float((w * (1 - F.max(1))).sum())
        st = [('ACGT-'[F[i].argmax()], 1 - F[i].max()) for i in range(len(ids))]
        if all(d <= FIX_DIV for _, d in st) and len({s for s, _ in st}) >= 2: defining.append((j, ''.join(s for s, _ in st)))
    between = np.maximum(tot - within, 0); T = tot.sum()
    row = dict(children=len(ids), child_ids=';'.join(ids), columns=L, total_variability_sum=round(float(T), 3),
               within_sum=round(float(within.sum()), 3), between_sum=round(float(between.sum()), 3),
               share_between=round(float(between.sum() / T), 4) if T > 0 else '', share_within=round(float(within.sum() / T), 4) if T > 0 else '',
               defining_columns=len(defining), defining_positions=';'.join(f'{j + 1}:{s}' for j, s in defining),
               columns_between_gt_within=int((between > within).sum()))
    return row, defining


# ----------------------------------------------------------------------------------------------------------------- inputs
def read_fa(p):
    out = {}; name = None
    for l in open(p, encoding='utf-8'):
        l = l.rstrip('\r\n')
        if l.startswith('>'): name = l[1:].split()[0]; out[name] = []
        elif name: out[name].append(l.strip())
    return {k: ''.join(v).upper() for k, v in out.items()}


def rdt(p):
    with open(p, encoding='utf-8', newline='') as fh: return list(csv.DictReader((l for l in fh if not l.startswith('#')), delimiter=TAB))


def bp_bin(L):
    for lo, hi, nm in ((0, 10, '<10'), (10, 50, '10-49'), (50, 100, '50-99'), (100, 200, '100-199'), (200, 500, '200-499'), (500, 1000, '500-999')):
        if lo <= L < hi: return nm
    return '>=1000'


def gbp_bin(x):
    for t, nm in ((1e4, '<10kb'), (1e5, '10-100kb'), (1e6, '0.1-1Mb')):
        if x < t: return nm
    return '>=1Mb'


def load_defs(defs, evid):
    cls = [r for r in rdt(os.path.join(defs, 'classes_families.tsv')) if r['family'] not in ('unsupported', '')]
    sup = {r['array_id'] + '|' + r['monomer_class']: r['sequence'].upper() for r in rdt(os.path.join(defs, 'support.tsv'))}
    frep = read_fa(os.path.join(defs, 'family_representatives.fa'))
    fams = {r['family']: r for r in rdt(os.path.join(defs, 'families.tsv'))}
    subs = {r['subfamily']: r for r in rdt(os.path.join(defs, 'subfamilies.tsv'))}
    lets = {r['letter']: r for r in rdt(os.path.join(defs, 'letters.tsv'))}
    ev = {}
    if evid and os.path.exists(evid):
        for r in rdt(evid): ev[(r['array_id'], r['monomer_class'])] = (r['evidence_label'], r.get('size_bin_design', ''), float(r['copy_bp'] or 0))
    return cls, sup, frep, fams, subs, lets, ev


def sources(copies):
    """copies = a folder holding existing/ and new/ 03_monomer_copies.tsv (test tree layout), or a list of two tables
    [existing, new] (DAG layout: {out}/03_monomer_copies.tsv and {new}/03_monomer_copies.tsv)"""
    if isinstance(copies, (list, tuple)): return list(zip(('existing', 'new'), copies))
    return [(st, os.path.join(copies, st, '03_monomer_copies.tsv')) for st in ('existing', 'new')]


def stream_copies(copies_dir, keys, pool=POOL, retain=None):
    """keys: set of (array_id, monomer_class) counted; retain: subset whose copies are kept (None = all keys; empty = count only).
    Returns pools {key: [copy tuples (uid, array, chrom, class, set, seq)]}, counts {key: [usable, all, not_resolved, truncated]}.
    Kept per class: the POOL usable copies with the lowest md5(set|monomer_id) (independent of row order)."""
    import heapq
    retain = keys if retain is None else retain
    heaps = collections.defaultdict(list); cnt = collections.defaultdict(lambda: [0, 0, 0, 0]); I = sys.intern
    for st, p in sources(copies_dir):
        if not os.path.exists(p): continue
        with open(p, newline='') as fh:
            rd = csv.reader(fh, delimiter=TAB); h = next(rd); ix = {k: h.index(k) for k in h}
            ia, ic, im, ich, iss, ict, isq = (ix[k] for k in ('array_id', 'monomer_class', 'monomer_id', 'chrom', 'strand_status', 'complete_or_truncated', 'sequence'))
            for r in rd:
                k = (r[ia], r[ic])
                if k not in keys: continue
                c = cnt[k]; c[1] += 1
                if r[iss] != 'resolved': c[2] += 1; continue
                if r[ict] != 'complete': c[3] += 1; continue
                c[0] += 1
                if k not in retain: continue
                pr = -md5i(f'{st}|{r[im]}'); hp = heaps[k]
                if len(hp) < pool: heapq.heappush(hp, (pr, r[im], I(r[ia]), I(r[ich]), I(r[ic]), I(st), r[isq].upper()))
                elif pr > hp[0][0]: heapq.heapreplace(hp, (pr, r[im], I(r[ia]), I(r[ich]), I(r[ic]), I(st), r[isq].upper()))
    pools = {}
    for k in list(heaps):
        pools[k] = [(it[5] + '|' + it[1], it[2], it[3], it[4], it[5], it[6]) for it in sorted(heaps.pop(k), reverse=True)]
    return pools, dict(cnt)


def _wrap(j):
    r = family_job(j); r['family'] = j['family']; return r


# ----------------------------------------------------------------------------------------------------------------- one family (worker)
def family_job(job):
    """job = dict(G, family, rep, classes [(array, class, subfamily, letter, usable)], pools {(a,c): [...]}, subreps, letreps, meta).
    Returns everything the parent writes (rows as lists / dicts)."""
    t0 = time.time(); G = job['G']; f = job['family']; out = dict(units=[], pos=[], copies=[], blocks=[], part=[], sib=[], cons=[], kvals={}, land=[])
    def pool_of(clss): return [c for k in clss for c in job['pools'].get(k, [])]
    def cap_of(L): return CAP_LONG if L > LONG_BP else CAP
    def usable(clss): return sum(job['usable'].get(k, 0) for k in clss)
    def oor(c, L): return not (LEN_LO * L <= len(c[5]) <= LEN_HI * L)
    mem = collections.defaultdict(set); mem[('family', f)] = {(a, c) for a, c, *_ in job['classes']}
    for a, c, s, l in job['classes']: mem[('subfamily', s)].add((a, c)); mem[('letter', l)].add((a, c))
    parent = {}; reps = {('family', f): job['rep']}
    for a, c, s, l in job['classes']: parent[('subfamily', s)] = ('family', f); parent[('letter', l)] = ('subfamily', s)
    for s, r in job['subreps'].items(): reps[('subfamily', s)] = r
    for l, r in job['letreps'].items(): reps[('letter', l)] = r
    done = {}; inpar = {}
    order = [('family', f)] + sorted(k for k in mem if k[0] == 'subfamily') + sorted(k for k in mem if k[0] == 'letter')
    for key in order:
        lvl, uid = key; ref = reps.get(key, ''); clss = mem[key]; par = parent.get(key)
        meta = dict(genome=G, level=lvl, unit_id=uid, parent_id=par[1] if par else '', family=f, **job['meta'][key])
        meta.update(unit_bp=len(ref), unit_bp_bin=bp_bin(len(ref)), classes=len(clss), arrays=len({a for a, _ in clss}),
                    chromosomes=len({job['chrom'].get(k, '') for k in clss}), copies_usable_in_genome=usable(clss),
                    copies_not_resolved=sum(job['notres'].get(k, 0) for k in clss), copies_truncated=sum(job['trunc'].get(k, 0) for k in clss))
        if par and mem[par] == clss and reps.get(par) == ref and par in done:
            r = dict(done[par]); r.update(meta); r['same_as'] = par[1]; out['units'].append(r)
            done[key] = r; inpar[key] = None; continue
        meta['same_as'] = ''
        if not ref:
            out['units'].append(dict(meta, evidence_status='NOT_TESTED', status_reason='no representative sequence')); continue
        pool = [c for c in pool_of(clss) if not oor(c, len(ref))]; meta['copies_length_out_of_range_in_pool'] = len(pool_of(clss)) - len(pool)
        if len(ref) < MIN_UNIT or len(pool) < MIN_COPIES:
            nu = usable(clss)
            why = (f'unit {len(ref)} bp < {MIN_UNIT} bp (positions not defined)' if len(ref) < MIN_UNIT else
                   f'{nu} usable copies in the genome < {MIN_COPIES}' if nu < MIN_COPIES else
                   f'{len(pool)} usable copies within {LEN_LO}-{LEN_HI} x unit length < {MIN_COPIES}')
            out['units'].append(dict(meta, evidence_status='NOT_TESTED', status_reason=why)); continue
        sample = stratified(pool, f'{G}|{uid}', cap_of(len(ref)))
        pref = reps.get(par) if par else None
        U = run_unit(ref, sample, pref)
        r, bl = unit_summary(U, sample, meta); r['evidence_status'] = 'TESTED'; r['status_reason'] = ''
        out['units'].append(r); done[key] = r
        out['pos'] += pos_rows(G, lvl, uid, 'own', U['P'])
        if U['Pp'] is not None: out['pos'] += pos_rows(G, lvl, uid, f'parent:{par[1]}', U['Pp']); inpar[key] = U['Pp']
        out['copies'] += copy_rows(G, lvl, uid, sample, U)
        for b in bl: out['blocks'].append(dict(genome=G, level=lvl, unit_id=uid, coords='own', **{k: (v + 1 if k == 'start0' else v) for k, v in b.items()}))
        out['cons'].append((f'{uid} level={lvl} copies={len(sample)} rep_bp={len(ref)}', U['P']['consensus']))
        k2c = [s['k2p_cpg'] for s in U['stc']]; out['kvals'][uid] = [round(v, 5) if v == v else None for v in k2c]
        if lvl == 'family':
            wt = usable(clss) / len(sample); bps = [len(c[5]) for c in sample]
            hist = collections.defaultdict(lambda: [0, 0])
            for v, b in zip(k2c, bps):
                bn = 'NA' if v != v else min(int(v * 100), 100); hist[bn][0] += 1; hist[bn][1] += b
            out['land'] = [dict(bin=b, copies=v[0], bp=v[1], weight=wt) for b, v in sorted(hist.items(), key=lambda kv: (kv[0] == 'NA', kv[0] if kv[0] != 'NA' else 0))]
        U = None
    # partitions and sibling pairs, in parent coordinates
    for plev, clev in (('family', 'subfamily'), ('subfamily', 'letter')):
        for pkey in [k for k in order if k[0] == plev]:
            kids = [k for k in order if k[0] == clev and parent.get(k) == pkey and inpar.get(k) is not None]
            Pp = None
            if len(kids) < 2: continue
            prow, defn = partition(dict(L=len(reps[pkey])), {k[1]: inpar[k] for k in kids}, {k[1]: max(done[k]['copies_usable_in_genome'], 1) for k in kids})
            out['part'].append(dict(genome=G, parent_level=plev, parent_id=pkey[1], child_level=clev, **prow))
            for i in range(len(kids)):
                for j in range(i + 1, len(kids)):
                    a, b = kids[i], kids[j]
                    A = lite(inpar[a], out['kvals'].get(a[1])); B = lite(inpar[b], out['kvals'].get(b[1]))
                    cmap = [(x, x) for x in range(A['L'])]
                    r, _ = compare(A, B, cmap, f'{clev}_within_{plev}', a[1], b[1], G, G, dict(parent=pkey[1], link='siblings', rep_identity='', rep_strand=''))
                    out['sib'].append(r)
    out['seconds'] = round(time.time() - t0, 2)
    try:
        import psutil; out['rss_mb'] = round(psutil.Process().memory_info().rss / 1e6, 1)
    except Exception: out['rss_mb'] = ''
    return out


# ----------------------------------------------------------------------------------------------------------------- writers
def atomic_tsv(path, cols, rows, gz=False):
    tmp = path + '.tmp'
    if gz:
        with open(tmp, 'wb') as raw, gzip.GzipFile(filename='', mode='wb', fileobj=raw, mtime=0) as g, io.TextIOWrapper(g, encoding='utf-8', newline='') as fh:
            w = csv.writer(fh, delimiter=TAB, lineterminator='\n'); w.writerow(cols)
            for r in rows: w.writerow(r if isinstance(r, list) else [r.get(c, '') for c in cols])
    else:
        with open(tmp, 'w', encoding='utf-8', newline='') as fh:
            w = csv.writer(fh, delimiter=TAB, lineterminator='\n'); w.writerow(cols)
            for r in rows: w.writerow(r if isinstance(r, list) else [r.get(c, '') for c in cols])
    os.replace(tmp, path)


def cols_of(rows, first):
    seen = list(first)
    for r in rows:
        for k in r:
            if k not in seen: seen.append(k)
    return seen


def controls_validation(dest):
    p = os.path.join(dest, 'sat_profiles_controls.tsv')
    if not os.path.exists(p): return 'PROVISIONAL', 'controls not run'
    rows = rdt(p); bad = [r['control'] for r in rows if r['result'] != 'PASS']
    return ('VALIDATED', f'{len(rows)} controls PASS') if not bad else ('FAILED_VALIDATION', 'failed: ' + ','.join(bad))


UNIT_FIRST = ['genome', 'level', 'unit_id', 'parent_id', 'family', 'same_as', 'evidence_status', 'status_reason', 'method', 'method_validation',
              'evidence_label', 'evidence_label_share', 'size_bin_design', 'unit_bp', 'unit_bp_bin', 'genome_bp', 'genome_bp_bin', 'classes', 'arrays',
              'chromosomes', 'copies_usable_in_genome', 'copies_not_resolved', 'copies_truncated', 'copies_length_out_of_range_in_pool']


def cmd_genome(a):
    t0 = time.time(); G = a.genome; os.makedirs(a.dest, exist_ok=True)
    cls, sup, frep, fams, subs, lets, ev = load_defs(a.defs, a.evidence)
    byfam = collections.defaultdict(list)
    for r in cls: byfam[r['family']].append(r)
    keys = {(r['array_id'], r['monomer_class']) for r in cls}
    print(f'[{G}] {len(byfam)} families, {len(keys)} classes; pass 1: counting step-03 copies ...', flush=True)
    _, cnt = stream_copies(a.copies_dir, keys, retain=set())
    print(f'[{G}] pass 1 {time.time() - t0:.0f} s; classes with usable copies: {sum(1 for v in cnt.values() if v[0])}', flush=True)
    usable = {k: v[0] for k, v in cnt.items()}; notres = {k: v[2] for k, v in cnt.items()}; trunc = {k: v[3] for k, v in cnt.items()}
    fam_usable = {f: sum(usable.get((r['array_id'], r['monomer_class']), 0) for r in rs) for f, rs in byfam.items()}
    todo = sorted(byfam)
    if a.families: todo = [f for f in todo if f in set(a.families)]
    elif a.min_copies: todo = [f for f in todo if fam_usable[f] >= a.min_copies or f in set(a.always or [])]
    # pass 2 keeps sequences only for families that can be profiled (>= MIN_COPIES usable copies, representative >= MIN_UNIT bp);
    # the others still get their NOT_TESTED rows from the pass-1 counts
    need = {f for f in todo if fam_usable[f] >= MIN_COPIES and len(frep.get(f, '')) >= MIN_UNIT}
    retain = {(r['array_id'], r['monomer_class']) for f in need for r in byfam[f]}
    pools, _ = stream_copies(a.copies_dir, retain, retain=retain)
    print(f'[{G}] pass 2 {time.time() - t0:.0f} s; families to profile {len(need)} of {len(todo)} in scope; copies kept {sum(len(v) for v in pools.values())}', flush=True)
    mv, mvr = controls_validation(a.dest)
    inputs = [p for _, p in sources(a.copies_dir)]
    params = dict(version=VERSION, code=ckp.md5_of(os.path.abspath(__file__)), cap=CAP, pool=POOL, min=MIN_COPIES, todo=ckp.md5_of_list(todo) if hasattr(ckp, 'md5_of_list') else hashlib.md5('|'.join(todo).encode()).hexdigest(),
                  inputs=[ckp.stat_of(p) for p in inputs if os.path.exists(p)], defs=[ckp.md5_of(os.path.join(a.defs, x)) for x in ('classes_families.tsv', 'family_representatives.fa', 'subfamilies.tsv', 'letters.tsv')],
                  evidence=ckp.stat_of(a.evidence) if a.evidence and os.path.exists(a.evidence) else '', mv=mv)
    cp = ckp.Checkpoint(a.dest, f'sat_profiles_{G}', params, fresh=a.fresh)
    udir = os.path.join(a.dest, '_units', G); os.makedirs(udir, exist_ok=True)

    def meta_of(key, clss):
        lab = collections.Counter(); sb = collections.Counter()
        for k in clss:
            e = ev.get(k)
            if e: lab[e[0]] += e[2]; sb[e[1]] += e[2]
        tot = sum(lab.values()); lv, uid = key
        gbp = float((fams.get(uid) if lv == 'family' else subs.get(uid) if lv == 'subfamily' else lets.get(uid) or {}).get('confident_bp', 0) or 0)
        return dict(evidence_label=lab.most_common(1)[0][0] if lab else 'no_evidence_row', evidence_label_share=round(lab.most_common(1)[0][1] / tot, 3) if tot else '',
                    size_bin_design=sb.most_common(1)[0][0] if sb else '', genome_bp=int(gbp), genome_bp_bin=gbp_bin(gbp))

    def jobs():
        for f in todo:
            if cp.done(f): continue
            rs = byfam[f]; clss = [(r['array_id'], r['monomer_class'], r['subfamily'], r['letter']) for r in rs]; kk = [(x[0], x[1]) for x in clss]
            subreps = {s: sup.get(subs[s]['representative'], '') for s in {x[2] for x in clss} if s in subs}
            letreps = {l: sup.get(lets[l]['representative'], '') for l in {x[3] for x in clss} if l in lets}
            meta = {('family', f): meta_of(('family', f), set(kk))}
            for s in {x[2] for x in clss}: meta[('subfamily', s)] = meta_of(('subfamily', s), {(x[0], x[1]) for x in clss if x[2] == s})
            for l in {x[3] for x in clss}: meta[('letter', l)] = meta_of(('letter', l), {(x[0], x[1]) for x in clss if x[3] == l})
            yield dict(G=G, family=f, rep=frep.get(f, ''), classes=clss, pools={k: pools.get(k, []) for k in kk}, subreps=subreps, letreps=letreps,
                       usable={k: usable.get(k, 0) for k in kk}, notres={k: notres.get(k, 0) for k in kk}, trunc={k: trunc.get(k, 0) for k in kk},
                       chrom={(r['array_id'], r['monomer_class']): '' for r in rs}, meta=meta)

    # chromosome of a class = chromosome of its copies (one array = one chromosome)
    chrom_of = {k: v[0][2] for k, v in pools.items() if v}
    def jobs2():
        for j in jobs():
            j['chrom'] = {k: chrom_of.get(k, '') for k in j['chrom']}; yield j
    peak = 0; nnew = 0; stop_after = a.stop_after or 0
    def handle(res):
        nonlocal peak, nnew
        f = res['family']
        for nm, cols, key in (('pos', POS_COLS, 'pos'), ('copies', COPY_COLS, 'copies')):
            p = os.path.join(udir, f'{f}.{nm}.tsv'); tmp = p + '.tmp'
            with open(tmp, 'w', encoding='utf-8', newline='') as fh:
                w = csv.writer(fh, delimiter=TAB, lineterminator='\n')
                for r in res[key]: w.writerow(r)
            os.replace(tmp, p)
        keep = {k: res[k] for k in ('units', 'blocks', 'part', 'sib', 'cons', 'kvals', 'land', 'seconds', 'rss_mb')}; keep['family'] = f
        cp.save(f, keep); nnew += 1
        if isinstance(res.get('rss_mb'), float): peak = max(peak, res['rss_mb'])
    tlast = time.time()
    if a.workers > 1:
        from multiprocessing import Pool
        with Pool(a.workers, maxtasksperchild=50) as pl:          # at most 2 x workers families in flight (pools are pickled per task)
            it = iter(jobs2()); pending = collections.deque()
            def submit():
                try: j = next(it)
                except StopIteration: return False
                pending.append(pl.apply_async(_wrap, (j,))); return True
            for _ in range(2 * a.workers):
                if not submit(): break
            while pending:
                handle(pending.popleft().get()); submit()
                if stop_after and nnew >= stop_after: print('[stop-after] simulated interruption', flush=True); pl.terminate(); os._exit(3)
                if time.time() - tlast > 60: tlast = time.time(); print(f'[{G}] {len(cp)} families saved, {time.time() - t0:.0f} s', flush=True)
    else:
        for j in jobs2():
            handle(_wrap(j))
            if stop_after and nnew >= stop_after: print('[stop-after] simulated interruption', flush=True); os._exit(3)
            if time.time() - tlast > 60: tlast = time.time(); print(f'[{G}] {len(cp)} families saved, {time.time() - t0:.0f} s', flush=True)
    pools = None
    # --------------------------------------------------------------------------------------------------- final tables (sorted key order)
    units, blk, part, sib, cons, land_f, kv = [], [], [], [], [], [], {}
    secs = []
    for f in cp.keys():
        v = cp.get(f)
        for r in v['units']: r['method'] = METHOD; r['method_validation'] = mv
        for r in v['units']:
            if r.get('evidence_status') == 'TESTED': r['evidence_status'] = 'SUPPORTED' if mv == 'VALIDATED' else 'SUPPORTED_PROVISIONAL'; r['status_reason'] = f'profile measured; controls: {mvr}'
        units += v['units']; blk += v['blocks']; part += v['part']; sib += v['sib']; cons += v['cons']; secs.append((v['seconds'], f))
        fr = next((r for r in v['units'] if r['level'] == 'family'), None)
        if fr and fr.get('evidence_status', '').startswith('SUPPORTED'):
            kv[f] = (fr['evidence_label'], fr['unit_bp_bin'], v['kvals'].get(f, []), v['land'])
    # pooled units: per evidence label, per unit-length bin, genome (no coordinates; distributions over families and over copies)
    pooled = []
    def pool_row(kind, name, fams_):
        fr = [r for r in units if r['level'] == 'family' and r['unit_id'] in fams_ and r['evidence_status'].startswith('SUPPORTED')]
        allf = [r for r in units if r['level'] == 'family' and r['unit_id'] in fams_]
        r = dict(genome=G, level=f'pooled_{kind}', unit_id=f'{G}|{kind}={name}', parent_id='', family='', same_as='', method=METHOD, method_validation=mv,
                 evidence_status=('SUPPORTED' if mv == 'VALIDATED' else 'SUPPORTED_PROVISIONAL') if fr else 'NOT_TESTED',
                 status_reason=f'{len(fr)} profiled families of {len(allf)}' if fr else 'no profiled family', classes=sum(int(x['classes']) for x in allf),
                 copies_usable_in_genome=sum(int(x['copies_usable_in_genome']) for x in allf), genome_bp=sum(int(x.get('genome_bp') or 0) for x in allf))
        r['families'] = len(allf); r['families_profiled'] = len(fr)
        ks = [v for f in fams_ if f in kv for v in kv[f][2] if v is not None]; r.update(qstats(ks, 'k2p_cpg_to_consensus')); r['k2p_cpg_to_consensus_mode_bin_pct'] = mode_bin(ks)
        for col in ('k2p_cpg_to_consensus_median', 'column_divergence_mean', 'share_columns_conserved', 'share_columns_variable', 'indel_hotspots', 'unit_bp', 'copy_bp_cv'):
            r.update(qstats([float(x[col]) for x in fr if x.get(col) not in ('', None)], f'families_{col}'))
        return r
    labs = collections.defaultdict(set); bins = collections.defaultdict(set); allfam = set()
    for r in units:
        if r['level'] == 'family': labs[r['evidence_label']].add(r['unit_id']); bins[r['unit_bp_bin']].add(r['unit_id']); allfam.add(r['unit_id'])
    for k in sorted(labs): pooled.append(pool_row('evidence_label', k, labs[k]))
    for k in sorted(bins): pooled.append(pool_row('unit_bp_bin', k, bins[k]))
    pooled.append(pool_row('genome', 'all', allfam))
    # landscape: family, evidence label, genome; sampled and scaled to usable copies
    land = []; agg = collections.defaultdict(lambda: [0, 0, 0.0, 0.0])
    for f in sorted(kv):
        lab = kv[f][0]
        for h in kv[f][3]:
            land.append(dict(genome=G, scope='family', scope_id=f, bin_pct=h['bin'], copies_sampled=h['copies'], bp_sampled=h['bp'],
                             copies_scaled=round(h['copies'] * h['weight'], 1), bp_scaled=round(h['bp'] * h['weight'], 1)))
            for sc in (('evidence_label', lab), ('genome', 'all')):
                g = agg[(sc, h['bin'])]; g[0] += h['copies']; g[1] += h['bp']; g[2] += h['copies'] * h['weight']; g[3] += h['bp'] * h['weight']
    for (sc, b), g in sorted(agg.items(), key=lambda kv_: (kv_[0][0], kv_[0][1] == 'NA', kv_[0][1] if kv_[0][1] != 'NA' else 0)):
        land.append(dict(genome=G, scope=sc[0], scope_id=sc[1], bin_pct=b, copies_sampled=g[0], bp_sampled=g[1], copies_scaled=round(g[2], 1), bp_scaled=round(g[3], 1)))
    allu = units + pooled; ucols = cols_of(allu, UNIT_FIRST)
    atomic_tsv(os.path.join(a.dest, f'sat_profiles_units_{G}.tsv'), ucols, allu)
    atomic_tsv(os.path.join(a.dest, f'sat_profiles_family_{G}.tsv'), ucols, [r for r in units if r['level'] == 'family'])
    atomic_tsv(os.path.join(a.dest, f'sat_profiles_blocks_{G}.tsv'), cols_of(blk, ['genome', 'level', 'unit_id', 'coords', 'type', 'start0', 'end']), blk)
    atomic_tsv(os.path.join(a.dest, f'sat_profiles_partition_{G}.tsv'), cols_of(part, ['genome', 'parent_level', 'parent_id', 'child_level']), part)
    atomic_tsv(os.path.join(a.dest, f'sat_profiles_siblings_{G}.tsv'), PAIR_COLS, sib)
    atomic_tsv(os.path.join(a.dest, f'sat_profiles_landscape_{G}.tsv'), ['genome', 'scope', 'scope_id', 'bin_pct', 'copies_sampled', 'bp_sampled', 'copies_scaled', 'bp_scaled'], land)
    for nm, cols in (('positions', POS_COLS), ('copies', COPY_COLS)):
        def gen():
            for f in cp.keys():
                with open(os.path.join(udir, f'{f}.{"pos" if nm == "positions" else "copies"}.tsv'), encoding='utf-8', newline='') as fh:
                    for r in csv.reader(fh, delimiter=TAB): yield r
        atomic_tsv(os.path.join(a.dest, f'sat_profiles_{nm}_{G}.tsv.gz'), cols, gen(), gz=True)
    tmp = os.path.join(a.dest, f'sat_profiles_consensus_{G}.fa.tmp')
    with open(tmp, 'w', encoding='utf-8', newline='\n') as fh:
        for h, s in cons: fh.write(f'>{h}\n{s}\n')
    os.replace(tmp, tmp[:-4])
    cp.finish()
    try:
        import psutil; prss = round(psutil.Process().memory_info().rss / 1e6, 1)
    except Exception: prss = ''
    secs.sort(reverse=True)
    run = dict(genome=G, families_in_scope=len(todo), families_total=len(byfam), units_rows=len(units), new_this_call=nnew, seconds_total=round(time.time() - t0, 1),
               parent_rss_mb_end=prss, worker_rss_mb_peak=peak, slowest_families=secs[:10], method_validation=mv, min_copies=MIN_COPIES, cap=CAP,
               scope_rule=('families ' + ','.join(a.families)) if a.families else (f'families with >= {a.min_copies} usable copies + {a.always}' if a.min_copies else 'all families'),
               family_usable_copies_hist={b: sum(1 for v in fam_usable.values() if lo <= v < hi) for b, lo, hi in (('0', 0, 1), ('1-29', 1, 30), ('30-49', 30, 50), ('50-299', 50, 300), ('>=300', 300, 1 << 60))})
    json.dump(run, open(os.path.join(a.dest, f'RUN_{G}.json'), 'w'), indent=1)
    print(f'[{G}] done: {len(todo)} families, {len(units)} unit rows, {time.time() - t0:.0f} s', flush=True)


# ----------------------------------------------------------------------------------------------------------------- pairs stage
def load_lite(dest, G, wanted):
    """profiles (own coordinates) of the units in wanted (any level), from the written tables. A unit written same_as its parent
    takes the parent's profile (the same copies and representative)."""
    alias = {}
    for r in rdt(os.path.join(dest, f'sat_profiles_units_{G}.tsv')):
        if r.get('same_as'): alias[r['unit_id']] = r['same_as']
    def root(u):
        while u in alias: u = alias[u]
        return u
    want0 = set(wanted); wanted = {root(u) for u in want0}
    prof = collections.defaultdict(lambda: dict(cons=[], div=[], gapf=[], insf=[], rep=[]))
    with gzip.open(os.path.join(dest, f'sat_profiles_positions_{G}.tsv.gz'), 'rt', encoding='utf-8', newline='') as fh:
        rd = csv.reader(fh, delimiter=TAB); h = next(rd); ix = {k: i for i, k in enumerate(h)}
        for r in rd:
            if r[ix['coords']] != 'own' or r[ix['unit_id']] not in wanted: continue
            p = prof[r[ix['unit_id']]]; p['cons'].append(r[ix['consensus_state']]); p['div'].append(float(r[ix['divergence']]))
            p['gapf'].append(float(r[ix['gap_freq']])); p['insf'].append(float(r[ix['insertion_after_freq']])); p['rep'].append(r[ix['rep_base']])
    hot = collections.defaultdict(list); cb = collections.defaultdict(list)
    for b in rdt(os.path.join(dest, f'sat_profiles_blocks_{G}.tsv')):
        if b['unit_id'] not in wanted: continue
        iv = (int(b['start0']) - 1, int(b['end']))
        if b['type'].startswith('hotspot'): hot[b['unit_id']].append(iv)
        elif b['type'] == 'conserved_abs': cb[b['unit_id']].append(iv)
    ks = collections.defaultdict(list)
    with gzip.open(os.path.join(dest, f'sat_profiles_copies_{G}.tsv.gz'), 'rt', encoding='utf-8', newline='') as fh:
        rd = csv.reader(fh, delimiter=TAB); h = next(rd); ix = {k: i for i, k in enumerate(h)}
        for r in rd:
            if r[ix['unit_id']] in wanted and r[ix['k2p_cpg_to_consensus']] != '': ks[r[ix['unit_id']]].append(float(r[ix['k2p_cpg_to_consensus']]))
    out = {}
    for f, p in prof.items():
        out[f] = dict(L=len(p['div']), cons=''.join(p['cons']), div=np.array(p['div']), gapf=np.array(p['gapf']), insf=np.array(p['insf']), rep=''.join(p['rep']),
                      hot=sorted(hot[f]), cblocks=sorted(cb[f]), k=ks[f])
    return {u: out[root(u)] for u in want0 if root(u) in out}


def level_of(u):
    """family / subfamily / letter from the name (<family>.V<n>.L<nn>)"""
    n = u.count('.'); return 'family' if n == 0 else 'subfamily' if n == 1 else 'letter'


NAMED = [('Gar', 'GarSat03', 'Mac', 'MacSat03'), ('Gar', 'GarSat04', 'Mac', 'MacSat06'), ('Gar', 'GarSat04', 'Mac', 'MacSat20001'), ('Mac', 'MacSat03', 'Gar', 'GarSat115'),
         # the 213-bp MacSat03 monomer of the author's comparison is the representative of letter MacSat03.V1.L06 (226 bp GarSat03 = its family
         # representative = letter GarSat03.V1.L01)
         ('Gar', 'GarSat03', 'Mac', 'MacSat03.V1.L06'), ('Gar', 'GarSat03.V1.L01', 'Mac', 'MacSat03.V1.L06')]


def pair_families(A, B, ida, idb, ga, gb, level, link):
    cmap, ident, strand = rep_map(A['rep'], B['rep'])
    if strand == '-': B = lite_rc_states(B)
    r, cols = compare(A, B, cmap, level, ida, idb, ga, gb, dict(parent='', link=link, rep_identity=ident, rep_strand=strand))
    return r, cols


def cmd_pairs(a):
    t0 = time.time(); want = collections.defaultdict(set); pairs = []
    def lvl(la, lb, cross):
        return (la if la == lb else f'{la}_{lb}') + ('_cross_species' if cross else '_within_genome')
    for ga, fa, gb, fb in NAMED: pairs.append((ga, fa, gb, fb, lvl(level_of(fa), level_of(fb), ga != gb), 'named'))
    for x in a.extra or []:
        p, q = x.split(':'); pairs.append((p[:3], p, q[:3], q, lvl(level_of(p), level_of(q), p[:3] != q[:3]), 'extra'))
    if a.edges and os.path.exists(a.edges):     # every edge of the cross-species library, at every level (family, subfamily, letter)
        for r in rdt(a.edges):
            if r['genome_a'] in a.genomes and r['genome_b'] in a.genomes:
                pairs.append((r['genome_a'], r['id_a'], r['genome_b'], r['id_b'], lvl(r['level_a'], r['level_b'], r['genome_a'] != r['genome_b']), f"xsp:{r['edge_type']}"))
    for G, D in zip(a.genomes, a.defs_dirs or []):
        seen = set()
        for r in rdt(os.path.join(D, 'classes_families.tsv')):
            f, s = r['family'], r.get('second_family', '')
            if f in ('', 'unsupported') or s in ('', 'unsupported', 'NA', f): continue
            k = tuple(sorted((f, s)))
            if k not in seen: seen.add(k); pairs.append((G, k[0], G, k[1], 'family_within_genome', 'definitions:second_family'))
    ded = {}
    for p in pairs:
        k = (p[0], p[1], p[2], p[3]); k2 = (p[2], p[3], p[0], p[1])
        if k in ded or k2 in ded: (ded.get(k) or ded.get(k2))[5].add(p[5]); continue
        ded[k] = [p[0], p[1], p[2], p[3], p[4], {p[5]}]
    for v in ded.values(): want[v[0]].add(v[1]); want[v[2]].add(v[3])
    prof = {G: load_lite(a.dest, G, want[G]) for G in a.genomes}
    rows, crows = [], []
    for k in sorted(ded):
        ga, fa, gb, fb, lvl, links = ded[k]; link = ';'.join(sorted(links))
        A = prof.get(ga, {}).get(fa); B = prof.get(gb, {}).get(fb)
        if A is None or B is None:
            rows.append(dict(level=lvl, genome_a=ga, unit_a=fa, genome_b=gb, unit_b=fb, link=link, parent='',
                             rep_identity='NOT_TESTED: ' + ' and '.join(x for x, y in ((fa, A), (fb, B)) if y is None) + ' not profiled')); continue
        r, cols = pair_families(A, B, fa, fb, ga, gb, lvl, link); rows.append(r); crows += cols
    for G in a.genomes:
        p = os.path.join(a.dest, f'sat_profiles_siblings_{G}.tsv')
        if os.path.exists(p): rows += rdt(p)
    order = {'family_cross_species': 0, 'family_within_genome': 1, 'subfamily_within_family': 2, 'letter_within_subfamily': 3}
    rows.sort(key=lambda r: (order.get(r['level'], 4), r['level'], r['genome_a'], r['unit_a'], r['genome_b'], r['unit_b']))
    atomic_tsv(os.path.join(a.dest, 'sat_profiles_pairs.tsv'), PAIR_COLS, rows)
    atomic_tsv(os.path.join(a.dest, 'sat_profiles_pair_columns.tsv.gz'), PCOL_COLS, crows, gz=True)
    print(f'pairs: {len(rows)} rows ({collections.Counter(r["level"] for r in rows)}), {time.time() - t0:.0f} s', flush=True)


# ----------------------------------------------------------------------------------------------------------------- controls
def mutate(s, rate, rnd, protect=None):
    out = []
    for i, c in enumerate(s):
        r = rate(i) if callable(rate) else rate
        out.append(rnd.choice([b for b in BASES if b != c]) if rnd.random() < r else c)
    return ''.join(out)


def planted(seed=7, n=200, L=200):
    """POS- family: conserved block 21-60 (rate 0.005), variable block 101-140 (rate 0.30), background BG = 0.10; insertion of 6 bp
    after column 150 in 40 % of copies; deletion of columns 171-174 in 30 % of copies; random rotation; half the copies reverse-complemented"""
    rnd = random.Random(seed); ref = ''.join(rnd.choice(BASES) for _ in range(L))
    rate = lambda i: 0.005 if 20 <= i < 60 else 0.30 if 100 <= i < 140 else BG
    copies = []
    for k in range(n):
        s = list(mutate(ref, rate, rnd))
        if rnd.random() < 0.3: s[170:174] = ['', '', '', '']
        if rnd.random() < 0.4: s[149] = s[149] + ''.join(rnd.choice(BASES) for _ in range(6))
        s = ''.join(s); r = rnd.randrange(len(s)); s = s[r:] + s[:r]; flip_ = rnd.random() < 0.5
        if flip_: s = rc(s)
        copies.append((f'c{k}', f'a{k % 7}', f'chr{k % 3}', 'C02' if flip_ else 'C01', 'pos', s))   # step 03: one class = one orientation
    return ref, copies


def jacc(a, b):
    sa = set(range(*a)); sb = set(range(*b)); return len(sa & sb) / max(len(sa | sb), 1)


def cmd_controls(a):
    os.makedirs(a.dest, exist_ok=True); rows = []
    def add(name, ok, obs, exp): rows.append(dict(control=name, result='PASS' if ok else 'FAIL', observed=obs, expected=exp)); print(rows[-1], flush=True)
    ref, copies = planted()
    U = run_unit(ref, copies); bl = blocks(U['P'])
    cb = [(b['start0'], b['end']) for b in bl if b['type'] == 'conserved_abs']; vb = [(b['start0'], b['end']) for b in bl if b['type'] == 'variable_abs']
    hs = [(b['start0'], b['end'], b['type'], b['modal_ins_len']) for b in bl if b['type'].startswith('hotspot')]
    bestc = max((jacc(x, (20, 60)) for x in cb), default=0); bestv = max((jacc(x, (100, 140)) for x in vb), default=0)
    add('POS-conserved_block_21-60', bestc >= 0.8, f'blocks {[(s + 1, e) for s, e in cb]} best Jaccard {bestc:.2f}', 'Jaccard >= 0.8 with 21-60')
    add('POS-variable_block_101-140', bestv >= 0.8, f'blocks {[(s + 1, e) for s, e in vb]} best Jaccard {bestv:.2f}', 'Jaccard >= 0.8 with 101-140')
    insok = [h for h in hs if h[2] == 'hotspot_insertion' and h[0] <= 151 and h[1] >= 148 and h[3] == 6]
    delok = [h for h in hs if h[2] == 'hotspot_deletion' and h[0] <= 171 and h[1] >= 172]
    add('POS-insertion_hotspot_after_150_len6', bool(insok), f'hotspots {[(h[0] + 1, h[1], h[2], h[3]) for h in hs]}', 'insertion hotspot covering 149-151, modal length 6')
    add('POS-deletion_hotspot_171-174', bool(delok), f'hotspots {[(h[0] + 1, h[1], h[2]) for h in hs]}', 'deletion hotspot overlapping 171-174')
    other = [h for h in hs if not (145 <= h[0] <= 152 or 166 <= h[0] <= 176)]
    add('POS-no_extra_hotspots', not other, f'extra {[(h[0] + 1, h[1], h[2]) for h in other]}', 'none outside the planted ones')
    k = [s['k2p_cpg'] for s in U['stc']]; exp = 0.0
    lens = [(40, 0.005), (40, 0.30), (120, BG)]; p = sum(n * r for n, r in lens) / 200
    exp = -0.75 * math.log(1 - 4 / 3 * p)      # JC expectation for uniform substitutions (K2P equals JC when ts:tv = 1:2)
    med = float(np.median([x for x in k if x == x]))
    add('POS-copy_divergence_median', abs(med - exp) <= 0.25 * exp, f'median K2P-CpG to consensus {med:.4f}', f'about {exp:.4f} (JC of the planted rates; +-25 %)')
    add('POS-consensus_equals_ref', orient(ref, U['P']['consensus'])[3] <= 2, f'edit distance {orient(ref, U["P"]["consensus"])[3]}', '<= 2')
    # NEG- shuffled columns: the same column divergences in a random order -> conserved / variable blocks should vanish (or be short)
    rnd = np.random.default_rng(11); hits = 0; R = 50
    for rep in range(R):
        P2 = dict(U['P']); perm = rnd.permutation(P2['L']); P2['div'] = U['P']['div'][perm]; P2['gapf'] = U['P']['gapf'][perm] * 0; P2['insf'] = U['P']['insf'][perm] * 0
        b2 = [b for b in blocks(P2) if b['type'] in ('conserved_abs', 'variable_abs')]; hits += bool(b2)
    add('NEG-shuffled_columns_blocks', hits / R <= 0.05, f'{hits}/{R} shuffles with any abs block', '<= 5 % of shuffles')
    # NEG- random copies (no family): no conserved block, identity near the random level
    rr = random.Random(5); neg = [(f'n{i}', 'a', 'c', 'C', 'neg', ''.join(rr.choice(BASES) for _ in range(200))) for i in range(60)]
    Un = run_unit(ref, neg); bn = [b for b in blocks(Un['P']) if b['type'] == 'conserved_abs']
    add('NEG-random_copies_no_conserved_block', not bn, f'{len(bn)} conserved blocks; median identity to rep {np.median([x["st"]["identity"] for x in Un["alns"]]):.2f}', 'no conserved block')
    # NEG- uniform family (every column at rate BG, nothing planted): no absolute block, no hotspot; relative blocks are counted (INFO)
    ru = random.Random(13); uni = []
    for kk in range(200):
        s = mutate(ref, BG, ru); r = ru.randrange(len(s)); uni.append((f'u{kk}', f'a{kk % 7}', 'chr1', 'C01', 'neg', s[r:] + s[:r]))
    bu = blocks(run_unit(ref, uni)['P'])
    ab = [b for b in bu if b['type'] in ('conserved_abs', 'variable_abs') or b['type'].startswith('hotspot')]
    add('NEG-uniform_family_no_abs_block_no_hotspot', not ab, f'{[(b["type"], b["start0"] + 1, b["end"]) for b in ab]}; conserved_rel blocks (rule = lower quartile, expected in noise): '
        f'{sum(b["type"] == "conserved_rel" for b in bu)}', 'none')
    # POS- pair: B = A with 13 bp inserted after column 120 and 6 fixed differences at 30,35,40,45,50,55 (inside the conserved block)
    rb = list(ref); fixed = [29, 34, 39, 44, 49, 54]
    for i in fixed: rb[i] = 'A' if ref[i] != 'A' else 'C'
    ins13 = 'GATTACAGATTAC'; rb = ''.join(rb[:120]) + ins13 + ''.join(rb[120:])
    rnd2 = random.Random(9); copiesB = []
    for kk in range(150):
        s = mutate(rb, lambda i: 0.005 if 20 <= i < 60 else 0.30 if 100 <= i < 120 or 133 <= i < 153 else 0.05, rnd2); r = rnd2.randrange(len(s)); s = s[r:] + s[:r]
        copiesB.append((f'b{kk}', f'a{kk % 5}', 'chr1', 'C02' if kk % 2 else 'C01', 'pos', rc(s) if kk % 2 else s))
    UB = run_unit(rb, copiesB)
    A = lite(U['P'], [s['k2p_cpg'] for s in U['stc']]); B = lite(UB['P'], [s['k2p_cpg'] for s in UB['stc']])
    rbr = rc(rb); Lr = len(rbr); rbr = rbr[50:] + rbr[:50]          # the pair stage must undo strand and rotation of the other representative
    UBr = run_unit(rbr, copiesB); Br = lite(UBr['P'], [s['k2p_cpg'] for s in UBr['stc']])
    r, cols = pair_families(A, Br, 'POS-A', 'POS-B', 'ctl', 'ctl', 'family_cross_species', 'control')
    fx = {int(x) for x in r['fixed_difference_positions_a'].split(';') if x}
    add('POS-pair_fixed_differences', set(i + 1 for i in fixed) <= fx and len(fx - set(i + 1 for i in fixed)) <= 1, f'fixed at {sorted(fx)}', f'{[i + 1 for i in fixed]} (<= 1 extra)')
    # an insertion can sit at several equivalent places (the inserted bases repeat the bases beside it): every k with
    # base[:k] + 13 bp + base[k:] == B is a correct anchor
    base = ''.join(rb[:120]) + ''.join(rb[133:]); okk = {k for k in range(100, 140) if base[:k] + rb[k:k + 13] + base[k:] == rb}
    sb = r['stretch_only_b']; got = int(sb.split('@after')[1]) if '@after' in sb and ';' not in sb else -1
    ok = r['stretch_only_b_bp'] == 13 and got in okk
    add('POS-pair_13bp_stretch_after_120', ok, f'only-B: {sb} ({r["stretch_only_b_bp"]} bp), strand {r["rep_strand"]}; equivalent anchors {sorted(okk)}', '13 bp in B, anchored at one of the equivalent positions')
    add('POS-pair_shared_conserved', r['shared_conserved_blocks'] >= 1, f"{r['shared_conserved_intervals_a']}", '>= 1 shared conserved block in 21-60')
    atomic_tsv(os.path.join(a.dest, 'sat_profiles_controls.tsv'), ['control', 'result', 'observed', 'expected'], rows)
    print('controls:', collections.Counter(r['result'] for r in rows), flush=True)
    return rows


def cmd_robust(a):
    """two disjoint samples of each named family: Spearman of the column divergence, block Jaccard, median copy divergence"""
    from scipy import stats
    cls, sup, frep, fams, subs, lets, ev = load_defs(a.defs, a.evidence); rows = []
    keys = {(r['array_id'], r['monomer_class']) for r in cls if r['family'] in set(a.families)}
    pools, _ = stream_copies(a.copies_dir, keys)
    for f in a.families:
        ref = frep[f]; pool = [c for r in cls if r['family'] == f for c in pools.get((r['array_id'], r['monomer_class']), []) if LEN_LO * len(ref) <= len(c[5]) <= LEN_HI * len(ref)]
        s1 = stratified(pool, f'{a.genome}|{f}', CAP); s2 = stratified(pool, f'{a.genome}|{f}|B', CAP, exclude=[c[0] for c in s1])
        if len(s2) < MIN_COPIES: rows.append(dict(genome=a.genome, family=f, result='NOT_TESTED', note=f'second sample {len(s2)} < {MIN_COPIES}')); continue
        U1 = run_unit(ref, s1); U2 = run_unit(ref, s2); b1 = blocks(U1['P']); b2 = blocks(U2['P'])
        def cov(bl, t):
            m = np.zeros(len(ref), bool)
            for b in bl:
                if b['type'] == t: m[b['start0']:b['end']] = True
            return m
        jc = {}
        for t in ('conserved_abs', 'variable_abs', 'conserved_rel'):
            x, y = cov(b1, t), cov(b2, t); jc[t] = round(float((x & y).sum() / max((x | y).sum(), 1)), 3) if (x | y).any() else ''
        h1 = {(b['start0']) for b in b1 if b['type'].startswith('hot')}; h2 = {(b['start0']) for b in b2 if b['type'].startswith('hot')}
        sp = stats.spearmanr(U1['P']['div'], U2['P']['div'])[0]
        k1 = np.nanmedian([s['k2p_cpg'] for s in U1['stc']]); k2 = np.nanmedian([s['k2p_cpg'] for s in U2['stc']])
        rows.append(dict(genome=a.genome, family=f, sample1=len(s1), sample2=len(s2), spearman_column_divergence=round(float(sp), 4),
                         pearson_column_divergence=round(float(np.corrcoef(U1['P']['div'], U2['P']['div'])[0, 1]), 4),
                         jaccard_conserved_abs=jc['conserved_abs'], jaccard_variable_abs=jc['variable_abs'], jaccard_conserved_rel=jc['conserved_rel'],
                         hotspots_1=len(h1), hotspots_2=len(h2), hotspots_shared_within2=sum(1 for x in h1 if any(abs(x - y) <= 2 for y in h2)),
                         median_k2p_cpg_1=round(float(k1), 4), median_k2p_cpg_2=round(float(k2), 4), result='PASS' if sp >= 0.8 else 'LOW'))
        print(rows[-1], flush=True)
    atomic_tsv(os.path.join(a.dest, f'sat_profiles_robust_{a.genome}.tsv'), cols_of(rows, ['genome', 'family', 'result']), rows)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); sp = ap.add_subparsers(dest='cmd', required=True)
    c = sp.add_parser('controls'); c.add_argument('--dest', required=True)
    g = sp.add_parser('genome'); r = sp.add_parser('robust')
    for x in (g, r):
        x.add_argument('--genome', required=True); x.add_argument('--copies-dir', default=''); x.add_argument('--copies-files', nargs=2, metavar=('EXISTING', 'NEW'))
        x.add_argument('--defs', required=True)
        x.add_argument('--evidence', default=''); x.add_argument('--dest', required=True); x.add_argument('--families', nargs='*')
    g.add_argument('--min-copies', type=int, default=0); g.add_argument('--always', nargs='*', default=[]); g.add_argument('--workers', type=int, default=2)
    g.add_argument('--stop-after', type=int, default=0, help='test only: exit after N new families (simulated interruption)'); ckp.add_args(g)
    p = sp.add_parser('pairs'); p.add_argument('--dest', required=True); p.add_argument('--genomes', nargs='+', default=['Gar', 'Mac'])
    p.add_argument('--defs-dirs', nargs='*'); p.add_argument('--edges', default=''); p.add_argument('--extra', nargs='*')
    a = ap.parse_args(argv)
    if a.cmd in ('genome', 'robust'):
        if a.copies_files: a.copies_dir = list(a.copies_files)
        elif not a.copies_dir: sys.exit('--copies-dir or --copies-files is needed')
    if a.cmd == 'genome' and a.workers > 2: sys.exit('at most 2 worker processes (shared machine)')
    {'controls': cmd_controls, 'genome': cmd_genome, 'pairs': cmd_pairs, 'robust': cmd_robust}[a.cmd](a)


if __name__ == '__main__':
    main()
