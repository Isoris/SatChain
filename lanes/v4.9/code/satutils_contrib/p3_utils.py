"""p3_utils.py (2026-11-17, contributor: pattern 3 'one spacer backbone'): reusable functions for COMPOSITE repeat units
(satellite block + spacer). Functions only, no project paths. Needs numpy and edlib.

Detectors (each returns rows with the shared detector columns first):
  scan_satellite_blocks   where the satellite is, read from the sequence with the monomer as ruler (not from catalogue run ends)
  read_junction           where the satellite stops / resumes at one side of a spacer: base, monomer position, common frame
  junction_pair           stop + resume of one spacer -> bases missing or duplicated at the site
  segment_parts           cut a set of spacers into ordered PARTS (pan-spacer library, breakpoints), de novo
  find_part_occurrences   every part in every spacer, both strands, with an empirical null
  insertion_site_overlap  filled site vs empty site of a part present in some spacers only: bases duplicated (target-site
                          duplication candidate) or missing at the site
Helpers: rotate_to, frame_map, majority_consensus, seed_chains, kmer_index, detector_row.
Self-test: python -E -P code/satutils_contrib/p3_utils.py"""
import collections, random
import numpy as np, edlib

_COMP = str.maketrans('ACGTNacgtn', 'TGCANtgcan')
def rc(s):
    """reverse complement (kept local so that the file runs alone; same as satutils.seq.rc)."""
    return s.translate(_COMP)[::-1]
def _cigar(cig):
    num = ''
    for ch in cig:
        if ch.isdigit(): num += ch
        else: yield int(num), ch; num = ''
def _hw(q, t):
    """q as infix of t: (identity over alignment columns, t_start, t_end_exclusive)."""
    if not q or not t: return 0.0, 0, 0
    r = edlib.align(q, t, mode='HW', task='path')
    cols = sum(n for n, _ in _cigar(r['cigar'])); a, b = r['locations'][0]
    return 1 - r['editDistance'] / max(1, cols), a, b + 1
def _fold(x, L):
    x %= L
    return x - L if x > L / 2 else x
def detector_row(detector, genome='', locus='', chrom='', start0='', end='', item='', count='', frequency='', confidence='', evidence=None, **own):
    """one row of a detector table: the shared columns in the agreed order, evidence as 'key=value;key=value', then own columns."""
    ev = ';'.join(f'{k}={v}' for k, v in (evidence or {}).items())
    d = dict(detector=detector, genome=genome, locus=locus, chrom=chrom, start0=start0, end=end, item=item, count=count, frequency=frequency, confidence=confidence, evidence=ev)
    d.update(own); return d

# ---------------------------------------------------------------- rulers and the common frame
def rotate_to(master, seq):
    """Rotate and orient seq (a monomer, or a multiple of it) so that it starts where master starts.
    Returns (rotated sequence, identity of master at its best place in the tiled seq, strand +1 / -1)."""
    best = None
    for o, t in ((1, seq), (-1, rc(seq))):
        idn, a, b = _hw(master, t * 3 if len(t) < 2 * len(master) else t * 2)
        if best is None or idn > best[0]: best = (idn, t, a % len(t), o)
    idn, t, a, o = best
    return t[a:] + t[:a], idn, o
def frame_map(master, ruler):
    """Explicit coordinate map of a locus monomer (ruler, already rotated with rotate_to; may be k x master) onto the master.
    Returns (list with the 1-based master position of every ruler base; a ruler base without partner takes the position of the
    previous master base, identity of the global alignment)."""
    k = max(1, int(round(len(ruler) / len(master)))); M = master * k
    r = edlib.align(ruler, M, mode='NW', task='path'); qi = ti = 0; m = [0] * len(ruler)
    for n, op in _cigar(r['cigar']):
        for _ in range(n):
            if op in '=X': m[qi] = ti % len(master) + 1; qi += 1; ti += 1
            elif op == 'I': m[qi] = (ti - 1) % len(master) + 1; qi += 1
            else: ti += 1
    return m, 1 - r['editDistance'] / max(len(ruler), len(M))

# ---------------------------------------------------------------- detector 1: satellite blocks from the sequence
def scan_satellite_blocks(seq, rulers, win=60, step=30, max_edits=12, hole=300, min_block=600, offset=0, genome='', locus='', chrom=''):
    """DETECTOR 'satellite_block'. Finds the stretches of seq that are the satellite, using the monomer(s) as ruler.
    seq: DNA string; rulers: list of monomer sequences (all in one orientation = '+'); offset: genome coordinate of seq[0].
    Method: windows of `win` bp every `step` bp; edit distance of the window to the tiled ruler on both strands (edlib infix;
    random DNA gives about 25 of 60); a window is satellite when <= max_edits (default 12 of 60 = 80 % identity); windows of one
    strand closer than `hole` bp are joined; blocks shorter than min_block are dropped, then same-strand neighbours <= hole apart
    are joined again. Returns (rows, profile) : rows = detector rows, one per block (item = 'block+' / 'block-', count = bp,
    frequency = share of seq, confidence = 1 - mean edits / win inside the block, own columns block_index, strand); profile =
    numpy array (n windows, 2) of edit distances (+, -)."""
    T = [t * (win // len(t) + 3) for r_ in rulers for t in (r_, rc(r_))]; n = max(0, (len(seq) - win) // step + 1); ed = np.full((n, 2), win, int)
    for i in range(n):
        W = seq[i * step:i * step + win]
        if 'N' in W: continue
        for q, t in enumerate(T):
            d = edlib.align(W, t, mode='HW', task='distance', k=2 * max_edits)['editDistance']
            if 0 <= d < ed[i, q % 2]: ed[i, q % 2] = d
    st = np.where(ed.min(1) <= max_edits, np.where(ed[:, 0] <= ed[:, 1], 1, -1), 0) if n else np.zeros(0, int); blocks = []
    for i in np.nonzero(st)[0]:
        p = i * step
        if blocks and blocks[-1][2] == st[i] and p - blocks[-1][1] <= hole: blocks[-1][1] = p + win
        else: blocks.append([p, p + win, int(st[i])])
    blocks = [b for b in blocks if b[1] - b[0] >= min_block]; mb = []
    for b in blocks:
        if mb and mb[-1][2] == b[2] and b[0] - mb[-1][1] <= hole: mb[-1][1] = b[1]
        else: mb.append(b)
    rows = []
    for i, (a, b, s) in enumerate(mb):
        w = ed[a // step:max(a // step + 1, (b - win) // step + 1), 0 if s == 1 else 1]
        rows.append(detector_row('satellite_block', genome, locus, chrom, offset + a, offset + b, 'block+' if s == 1 else 'block-', b - a, round((b - a) / max(1, len(seq)), 4), round(1 - float(w.mean()) / win, 3),
                                 dict(win=win, step=step, max_edits=max_edits, hole=hole, min_block=min_block), block_index=i + 1, strand='+' if s == 1 else '-'))
    return rows, ed

# ---------------------------------------------------------------- detector 2: junction of satellite and spacer
def read_junction(S, rulers, maps=None, lam=3.0, anchor=300, max_anchor_edits=75):
    """DETECTOR core 'junction'. S = sequence read FROM INSIDE a satellite block TOWARDS and across the spacer (take >= 300 bp of
    satellite, then as much spacer as is at hand). rulers = list of monomer sequences of the locus, oriented in the common frame
    (rotate_to); maps = list of frame_map lists (optional) to report the position in the common (master) frame.
    Method: the ruler and orientation are chosen on the first `anchor` bp (fewest edits; more than max_anchor_edits = no satellite,
    returns None). The satellite ends at the prefix length c of S that maximises c - lam x edit distance(S[:c], tiled ruler) (edlib
    infix, gapped; lam = 3 means break-even at 33 % mismatch: degenerate monomers are followed, random DNA at ~42 % is not); S is
    walked in 600-bp windows with 300-bp steps; when the reading stops and the satellite goes on within 400 bp (150 bp at <= 25 %
    divergence, same orientation) it is taken up again ('breaks' counts these). Precision about +- 10 bp when the last monomers are degenerate.
    ARRAY END: last position up to which every one-monomer window stays <= max(0.12, level of the first 400 bp + 0.08) divergent.
    Returns dict: hom (number of bases of S that are satellite homology), phase (1-based ruler position of the last such base),
    master (the same in the common frame, if maps), o (+1 = S runs along the ruler: the position is a STOP; -1 = S runs against
    it: the position is a RESUME), ruler (index), L, arr (array end, bases of S), arr_phase, array_div, dm_bp (degenerate monomers
    between array end and homology end), dm_div."""
    best = None
    for ri, rul in enumerate(rulers):
        L = len(rul)
        for o, t in ((1, rul), (-1, rc(rul))):
            d = edlib.align(S[:anchor], t * (anchor // L + 3), mode='HW', task='distance')['editDistance']
            if best is None or d < best[0]: best = (d, ri, rul, o, t)
    d0, ri, rul, o, t = best; L = len(rul)
    if d0 > max_anchor_edits: return None
    T = t * (600 // L + 3); cur = 0; hom = None
    for it in range(60):
        W = S[cur:cur + 600]
        if len(W) < 100: break
        sc = lambda c: c - lam * edlib.align(W[:c], T, mode='HW', task='distance')['editDistance']
        cs = list(range(30, len(W) + 1, 6)); c0 = cs[int(np.argmax([sc(c) for c in cs]))]
        s, c = max(((sc(c), c) for c in range(max(20, c0 - 8), min(len(W), c0 + 8) + 1)), key=lambda x: (x[0], -x[1]))
        if c >= len(W) - 15 and len(W) == 600: cur += 300; continue
        hom = cur + c; break
    if hom is None: return None
    # the walk stops at any discontinuity (an indel of tens of bp, a short foreign piece); if the satellite goes on within 400 bp
    # (150 bp at <= 25 % divergence from the tiled ruler, same orientation) the reading is taken up again there
    breaks = 0
    for rep in range(40):
        nxt = None
        for j in range(hom + 10, min(hom + 400, len(S) - 150), 10):
            if edlib.align(S[j:j + 150], T, mode='HW', task='distance')['editDistance'] <= 37: nxt = j; break
        if nxt is None: break
        cur = nxt; h2 = None
        for it in range(40):
            W = S[cur:cur + 600]
            if len(W) < 100: break
            sc = lambda c: c - lam * edlib.align(W[:c], T, mode='HW', task='distance')['editDistance']
            cs = list(range(30, len(W) + 1, 6)); c0 = cs[int(np.argmax([sc(c) for c in cs]))]
            s_, c = max(((sc(c), c) for c in range(max(20, c0 - 8), min(len(W), c0 + 8) + 1)), key=lambda x: (x[0], -x[1]))
            if c >= len(W) - 15 and len(W) == 600: cur += 300; continue
            h2 = cur + c; break
        if h2 is None or h2 <= hom: break
        hom = h2; breaks += 1
    r = edlib.align(S[max(0, hom - 300):hom], t * (300 // L + 3), mode='HW', task='locations'); e = min(e % L for _, e in r['locations']); p = (e + 1) if o == 1 else (L - e)
    base = edlib.align(S[:400], t * (400 // L + 3), mode='HW', task='distance')['editDistance'] / max(1, min(400, len(S))); thr = max(0.12, base + 0.08); arr = 0
    for i in range(0, max(1, hom - L + 1), 10):
        if edlib.align(S[i:i + L], t * 4, mode='HW', task='distance')['editDistance'] / L <= thr: arr = i + L
        else: break
    arr = min(arr, hom); dm = S[arr:hom]; dmd = edlib.align(dm, t * (len(dm) // L + 3), mode='HW', task='distance')['editDistance'] / len(dm) if len(dm) >= 30 else None; pa = None
    if arr >= 100:
        r2 = edlib.align(S[max(0, arr - 300):arr], t * (300 // L + 3), mode='HW', task='locations'); e2 = min(e % L for _, e in r2['locations']); pa = (e2 + 1) if o == 1 else (L - e2)
    mp = maps[ri] if maps else None
    return dict(hom=hom, phase=p, master=mp[p - 1] if mp else None, o=o, ruler=ri, L=L, arr=arr, arr_phase=pa, arr_master=mp[pa - 1] if (mp and pa) else None, array_div=round(base, 4), dm_bp=hom - arr, dm_div=None if dmd is None else round(dmd, 3), breaks=breaks)
def junction_pair(E, rulers, maps=None, lam=3.0, genome='', locus='', chrom='', offset=0, master_len=None):
    """DETECTOR 'junction'. E = one extended spacer: satellite flank (>= 300 bp) + spacer + satellite flank (>= 300 bp), with the
    left flank on the + strand of the rulers. Reads both sides with read_junction and returns one detector row:
    item = 'stop<p>/resume<q>' in the locus's own ruler; own columns stop, resume, missing = (resume - stop - 1) mod L folded to
    (-L/2, L/2] (0 = the spacer sits between two neighbouring bases of one monomer; +k = k monomer bases absent; -k = k bases present
    on both sides), stop_master, resume_master, nonsat_start, nonsat_end (in E), dm_left_bp, dm_right_bp.
    confidence: 'clear' when both sides have < 30 bp of degenerate monomers, else 'weak' (the end of homology is then +- 10 bp or
    worse). count = non-satellite bp. Returns None when a flank is not satellite or the flanks are on opposite strands."""
    Ls = read_junction(E, rulers, maps, lam); Rs = read_junction(rc(E), rulers, maps, lam)
    if Ls is None or Rs is None or Ls['o'] != 1 or Rs['o'] != -1 or Ls['L'] != Rs['L'] or Ls['hom'] + Rs['hom'] >= len(E): return None
    L = Ls['L']; hl = Ls['hom']; hr = len(E) - Rs['hom']; miss = _fold(Rs['phase'] - Ls['phase'] - 1, L)
    return detector_row('junction', genome, locus, chrom, offset + hl, offset + hr, f"stop{Ls['phase']}/resume{Rs['phase']}", hr - hl, '', 'clear' if max(Ls['dm_bp'], Rs['dm_bp']) < 30 else 'weak',
                        dict(lam=lam, ruler_bp=L, array_div_left=Ls['array_div'], array_div_right=Rs['array_div'], dm_left_bp=Ls['dm_bp'], dm_right_bp=Rs['dm_bp']),
                        stop=Ls['phase'], resume=Rs['phase'], missing=miss, stop_master=Ls['master'], resume_master=Rs['master'],
                        missing_master_frame=_fold(Rs['master'] - Ls['master'] - 1, master_len) if (maps and master_len) else '', nonsat_start=hl, nonsat_end=hr, dm_left_bp=Ls['dm_bp'], dm_right_bp=Rs['dm_bp'])

# ---------------------------------------------------------------- consensus of the copies of one unit part
def majority_consensus(members, trim=150):
    """Consensus of near-identical sequences whose ends are not exactly in register (e.g. the spacers of one locus with flanks).
    The medoid (member of median length) without `trim` bp at each end is aligned inside every member (edlib infix, path); each
    medoid column takes the majority base or is dropped when the majority has a gap; an insertion enters when > 50 % of the
    members carry one at that place. With < 3 members the trimmed medoid is returned."""
    lens = sorted((len(s), i) for i, s in enumerate(members)); med = members[lens[len(lens) // 2][1]]; Q = med[trim:len(med) - trim] if trim else med
    if len(members) < 3: return Q
    votes = [collections.Counter() for _ in Q]; insv = collections.defaultdict(collections.Counter)
    for s in members:
        r = edlib.align(Q, s, mode='HW', task='path'); ti = r['locations'][0][0]; qi = 0
        for n, op in _cigar(r['cigar']):
            if op in '=X':
                for _ in range(n): votes[qi][s[ti]] += 1; qi += 1; ti += 1
            elif op == 'I':
                for _ in range(n): votes[qi]['-'] += 1; qi += 1
            else: insv[qi - 1][s[ti:ti + n]] += 1; ti += n
    out = []
    for i in range(len(Q)):
        b = votes[i].most_common(1)[0][0]
        if b != '-': out.append(b)
        if i in insv and sum(insv[i].values()) > len(members) / 2: out.append(insv[i].most_common(1)[0][0])
    return ''.join(out)

# ---------------------------------------------------------------- collinear chains of exact k-mers (no BLAST)
def kmer_index(t, k=13):
    """dict k-mer -> list of start positions in t (k-mers with N left out)."""
    d = collections.defaultdict(list)
    for i in range(len(t) - k + 1):
        w = t[i:i + k]
        if 'N' not in w: d[w].append(i)
    return d
def seed_chains(q, t, k=13, tidx=None, maxocc=30, band=40, maxgap=600, minseeds=6, minspan=120):
    """Homologous segments of q and t without an aligner: exact k-mers shared by q and t (k-mers occurring > maxocc times in t are
    ignored) are chained when they follow each other within maxgap bp of q on nearly the same diagonal (drift <= band bp between
    consecutive seeds, so indels are followed). A chain needs >= minseeds seeds and >= minspan bp. Both strands of q are tried.
    Returns list of (q0, q1, t0, t1, strand, seeds) with q coordinates on q itself (strand -1 = rc(q) matches t).
    Sensitivity: k = 13 needs about >= 85 % local identity; use k = 10-11 for older copies and verify with an alignment."""
    tidx = tidx or kmer_index(t, k); out = []; Lq = len(q)
    for strand, qq in ((1, q), (-1, rc(q))):
        seeds = []
        for i in range(len(qq) - k + 1):
            h = tidx.get(qq[i:i + k])
            if h and len(h) <= maxocc: seeds.extend((i, j) for j in h)
        seeds.sort(); act = []; done = []
        for qi, tj in seeds:
            dg = tj - qi; best = None
            for c in act:
                if qi - c[1] <= maxgap and abs(dg - c[4]) <= band and tj >= c[3] - k and qi >= c[1]:
                    if best is None or abs(dg - c[4]) < abs(dg - best[4]): best = c
            if best is None: act.append([qi, qi, tj, tj, dg, 1])
            else: best[1] = qi; best[3] = max(best[3], tj); best[4] = dg; best[5] += 1
            if len(act) > 300:
                keep = []
                for c in act: (keep if qi - c[1] <= maxgap else done).append(c)
                act = keep
        for c in done + act:
            if c[5] >= minseeds and c[1] + k - c[0] >= minspan:
                a, b = c[0], c[1] + k
                out.append((a, b, c[2], c[3] + k, 1, c[5]) if strand == 1 else (Lq - b, Lq - a, c[2], c[3] + k, -1, c[5]))
    return out

# ---------------------------------------------------------------- detector 3: parts of a set of spacers
def _uncovered(L, ivs, minlen):
    out = []; p = 0
    for a, b in sorted(ivs):
        if a - p >= minlen: out.append((p, a))
        p = max(p, b)
    if L - p >= minlen: out.append((p, L))
    return out
def segment_parts(seqs, order=None, k=13, min_new=150, cluster=60, min_part=100, end_tol=40):
    """DETECTOR core 'spacer_part' (definition step). Cuts a set of related sequences (spacers of different loci) into PARTS
    without any annotation. seqs: dict name -> sequence; order: names in the order they enter (default: longest first).
    1. pan library: each sequence is chained (seed_chains) on the library; stretches >= min_new bp without a chain become new
       library entries, so every sequence is held once;
    2. breakpoints: all sequences are chained on the library again; chain ends that are not the end of the sequence itself (within
       end_tol bp) are breakpoints; breakpoints within `cluster` bp are one cut; pieces < min_part bp join a neighbour.
    Returns (parts: dict part id -> sequence, info: list of dicts part, bp, library_entry, source, source_start, source_end,
    n_breakpoint_reads). Part ids P001... follow the library order. Breakpoint precision is that of the seed chains (tens of bp):
    refine a breakpoint of interest with insertion_site_overlap."""
    order = order or sorted(seqs, key=lambda n: -len(seqs[n])); lib = {}; lidx = {}; src = {}
    for n in order:
        q = seqs[n]; cov = []
        for ln, t in lib.items(): cov += [(c[0], c[1]) for c in seed_chains(q, t, k, lidx[ln])]
        added = []
        for a, b in _uncovered(len(q), cov, min_new):
            seg = q[a:b]; cov2 = []
            for ln in added: cov2 += [(c[0], c[1]) for c in seed_chains(seg, lib[ln], k, lidx[ln])]
            for x, y in _uncovered(len(seg), cov2, min_new):
                ln = f'LIB{len(lib) + 1:03d}'; lib[ln] = seg[x:y]; lidx[ln] = kmer_index(seg[x:y], k); src[ln] = (n, a + x, a + y); added.append(ln)
    bp = collections.defaultdict(list)
    for n in order:
        q = seqs[n]
        for ln, t in lib.items():
            for a, b, c, d, s, m in seed_chains(q, t, k, lidx[ln]):
                lo_end = (a <= end_tol) if s == 1 else (b >= len(q) - end_tol); hi_end = (b >= len(q) - end_tol) if s == 1 else (a <= end_tol)
                if not lo_end and c > cluster: bp[ln].append(c)
                if not hi_end and d < len(t) - cluster: bp[ln].append(d)
    parts = {}; info = []
    for ln, t in lib.items():
        cl = []
        for x in sorted(bp[ln]):
            if cl and x - cl[-1][-1] <= cluster: cl[-1].append(x)
            else: cl.append([x])
        cuts = sorted(set([0] + [int(np.median(c)) for c in cl] + [len(t)])); changed = True
        while changed and len(cuts) > 2:
            changed = False
            for i in range(len(cuts) - 1):
                if cuts[i + 1] - cuts[i] < min_part:
                    if i == 0: del cuts[1]
                    elif i == len(cuts) - 2: del cuts[i]
                    else: del cuts[i + 1 if (cuts[i + 2] - cuts[i + 1]) < (cuts[i] - cuts[i - 1]) else i]
                    changed = True; break
        for a, b in zip(cuts, cuts[1:]):
            pid = f'P{len(parts) + 1:03d}'; parts[pid] = t[a:b]
            info.append(dict(part=pid, bp=b - a, library_entry=ln, source=src[ln][0], source_start=src[ln][1] + a, source_end=src[ln][1] + b, n_breakpoint_reads=len(bp[ln])))
    return parts, info
def find_part_occurrences(parts, seqs, min_identity=0.70, null_margin=0.10, min_shared_kmers=4, max_copies=12, genome='', loci=None):
    """DETECTOR 'spacer_part'. Every part in every sequence, both strands. A part is aligned as an infix (edlib) of a sequence when
    they share >= min_shared_kmers 10-mers; the copy is kept when identity >= max(min_identity, identity of the SHUFFLED part in
    the same sequence + null_margin); the place is masked and the search repeated (up to max_copies). Of overlapping copies
    (>= 50 %) the one with the larger identity x length stays. Returns detector rows (locus = sequence name or loci[name];
    start0 / end = place in the sequence; item = part id; count = part bp; frequency = number of sequences that carry the part /
    all sequences; confidence = identity - null identity; own columns part, strand, identity, null_identity, seq_name)."""
    k10 = lambda s: {s[i:i + 10] for i in range(len(s) - 9) if 'N' not in s[i:i + 10]}
    ks = {n: (k10(s), k10(rc(s))) for n, s in seqs.items()}; occ = []
    for pid, P in parts.items():
        pk = k10(P); x = list(P); random.Random(3).shuffle(x); sh = ''.join(x)
        for n, q in seqs.items():
            for s in (1, -1):
                if len(pk & ks[n][0 if s == 1 else 1]) < min_shared_kmers: continue
                t = q if s == 1 else rc(q); null = _hw(sh, t)[0]; thr = max(min_identity, null + null_margin); tm = t
                for it in range(max_copies):
                    idn, a, b = _hw(P, tm)
                    if idn < thr or b - a < 0.5 * len(P): break
                    qa, qb = (a, b) if s == 1 else (len(q) - b, len(q) - a); occ.append((n, pid, qa, qb, '+' if s == 1 else '-', idn, null, len(P))); tm = tm[:a] + 'N' * (b - a) + tm[b:]
    occ.sort(key=lambda o: (o[0], -o[5] * o[7])); keep = []; taken = collections.defaultdict(list)
    for o in occ:
        if sum(max(0, min(o[3], b) - max(o[2], a)) for a, b in taken[o[0]]) >= 0.5 * (o[3] - o[2]): continue
        keep.append(o); taken[o[0]].append((o[2], o[3]))
    nseq = collections.defaultdict(set)
    for o in keep: nseq[o[1]].add(o[0])
    keep.sort(key=lambda o: (o[0], o[2]))
    return [detector_row('spacer_part', genome, (loci or {}).get(n, n), '', a, b, pid, L, round(len(nseq[pid]) / len(seqs), 3), round(idn - null, 3), dict(identity=round(idn, 4), null_identity=round(null, 3), strand=s),
                         part=pid, strand=s, identity=round(idn, 4), null_identity=round(null, 3), seq_name=n) for n, pid, a, b, s, idn, null, L in keep]

# ---------------------------------------------------------------- detector 4: filled site vs empty site
def _reach(W, T, lam=4.0):
    """longest prefix of W that follows T (W[:c] as infix of T), c maximising c - lam x edits. returns (c, end index in T)"""
    best = (0, 0, 0)
    for c in range(10, len(W) + 1, 2):
        r = edlib.align(W[:c], T, mode='HW', task='locations'); s = c - lam * r['editDistance']
        if s > best[0]: best = (s, c, r['locations'][0][1] + 1)
    return best[1], best[2]
def insertion_site_overlap(empty, filled, x_start, x_end, pad=500, slack=100, lam=4.0, genome='', locus='', item=''):
    """DETECTOR 'nested_insertion' (site test). A part X is present in some sequences (filled) and absent in others (empty).
    empty  = the empty-site sequence spanning the place (200-600 bp, the place roughly in the middle);
    filled = a sequence that carries X at about filled[x_start:x_end] (boundaries may be off by up to `slack` bp).
    The empty site is followed into the filled sequence from its left end (inside filled[x_start - pad : x_start + slack]) and from
    its right end (inside filled[x_end - slack : x_end + pad]); 'followed' = prefix maximising length - lam x edits (break-even
    25 %). The two reaches give the exact boundaries of X in the filled sequence and
      overlap > 0  : that many bases of the empty site are present on BOTH sides of X = target-site duplication candidate
                     (insertion of X; typical TSD 2-20 bp);
      overlap = 0  : clean; overlap < 0 : that many bases of the empty site are missing at the filled site (deletion with the
                     insertion, or X is the older state and the 'empty' site is a deletion).
    Chance microhomology moves each reach by 1-2 bp. Returns a detector row: start0 / end = exact place of X in the filled
    sequence, count = overlap bp, confidence 'clear' when both reaches are >= 40 bp, own columns overlap, insert_bp,
    empty_left_reach, empty_right_reach, tsd (the duplicated bases, when 1-60 bp)."""
    f0 = max(0, x_start - pad); FL = filled[f0:x_start + slack]; g0 = max(0, x_end - slack); FR = filled[g0:x_end + pad]
    cL, eL = _reach(empty, FL, lam); r = edlib.align(empty[:cL], FL, mode='HW', task='locations') if cL else None; fl_end = f0 + (r['locations'][0][1] + 1 if r else 0)
    cR, eR = _reach(rc(empty), rc(FR), lam); r2 = edlib.align(empty[len(empty) - cR:], FR, mode='HW', task='locations') if cR else None; fr_start = g0 + (r2['locations'][0][0] if r2 else 0)
    ov = cL + cR - len(empty)
    return detector_row('nested_insertion', genome, locus, '', fl_end, fr_start, item, ov, '', 'clear' if min(cL, cR) >= 40 else 'weak', dict(lam=lam, pad=pad, slack=slack),
                        overlap=ov, insert_bp=fr_start - fl_end, empty_left_reach=cL, empty_right_reach=cR, tsd=empty[len(empty) - cR:cL] if 0 < ov <= 60 else '')

if __name__ == '__main__':
    R = random.Random(1); rnd = lambda n: ''.join(R.choice('ACGT') for _ in range(n))
    def mut(s, rate):
        return ''.join((R.choice('ACGT') if R.random() < rate else ch) for ch in s)
    mono = rnd(220); sp = rnd(3000)
    # array, spacer after monomer position 70, array resumes at position 91 (20 bases missing)
    left = ''.join(mut(mono, 0.02) for _ in range(6)) + mono[:70]; right = mono[90:] + ''.join(mut(mono, 0.02) for _ in range(6)); E = left + sp + right
    rows, prof = scan_satellite_blocks(E, [mono]); assert len(rows) == 2 and rows[0]['strand'] == '+', rows
    assert abs(rows[0]['end'] - len(left)) <= 60 and abs(rows[1]['start0'] - (len(left) + len(sp))) <= 60, rows
    j = junction_pair(E, [mono], maps=[list(range(1, 221))], master_len=220)
    assert j is not None and abs(j['stop'] - 70) <= 3 and abs(j['resume'] - 91) <= 3 and abs(j['missing'] - 20) <= 4, j
    assert abs(j['nonsat_start'] - len(left)) <= 3 and abs(j['nonsat_end'] - len(left) - len(sp)) <= 3, j
    # the same on the other strand of the ruler: orientation is found, stop and resume keep their meaning after rc
    j2 = junction_pair(E, [rc(mono)]); assert j2 is None                                # left flank is '-' for this ruler: by contract None
    j3 = junction_pair(rc(E), [rc(mono)]); assert j3 is not None and abs(j3['missing'] - 20) <= 4, j3
    # rotate_to / frame_map
    rot, idn, o = rotate_to(mono, rc(mono[50:] + mono[:50])); assert rot == mono and o == -1 and idn == 1.0
    m, idn = frame_map(mono, mono[:100] + mono[103:]); assert m[0] == 1 and m[-1] == 220 and m[100] == 104
    # consensus
    cons = majority_consensus([rnd(R.randint(0, 20)) + mut(sp, 0.01) + rnd(R.randint(0, 20)) for _ in range(9)], trim=0)
    assert _hw(cons, sp)[0] > 0.995, _hw(cons, sp)[0]
    # parts: A B C in one spacer, A X B C in another, C only in a third -> X must come out as a part of its own
    A, B, C, X = rnd(900), rnd(700), rnd(800), rnd(1200); seqs = {'s1': A + X + B + C, 's2': mut(A + B + C, 0.03), 's3': rnd(400) + mut(C, 0.03) + rnd(400)}
    parts, info = segment_parts(seqs); occ = find_part_occurrences(parts, seqs)
    xs = [p for p, s in parts.items() if _hw(s, X)[0] > 0.95 and abs(len(s) - len(X)) <= 150]; assert len(xs) == 1, [(p, len(s)) for p, s in parts.items()]
    assert {o['seq_name'] for o in occ if o['part'] == xs[0]} == {'s1'}, [(o['seq_name'], o['part']) for o in occ]
    cs = [p for p, s in parts.items() if _hw(s, C)[0] > 0.95 and abs(len(s) - len(C)) <= 150]; assert cs and {o['seq_name'] for o in occ if o['part'] == cs[0]} == {'s1', 's2', 's3'}
    # insertion site: empty = L + tsd + Rr ; filled = L + tsd + X + tsd + Rr -> overlap 8; boundaries of X given 30 bp off
    Lf, Rr, tsd = rnd(250), rnd(250), 'ACGTTGCA'; F = Lf + tsd + X + tsd + Rr; d = insertion_site_overlap(Lf + tsd + Rr, F, len(Lf) + 8 + 30, len(Lf) + 8 + len(X) - 30)
    assert 6 <= d['overlap'] <= 10 and abs(d['insert_bp'] - len(X)) <= 12, d
    d0 = insertion_site_overlap(Lf + Rr, Lf + X + Rr, len(Lf) - 20, len(Lf) + len(X) + 20); assert abs(d0['overlap']) <= 2 and abs(d0['insert_bp'] - len(X)) <= 3, d0
    dm = insertion_site_overlap(Lf + Rr, Lf[:-12] + X + Rr, len(Lf) - 12, len(Lf) - 12 + len(X)); assert -15 <= dm['overlap'] <= -9, dm
    print('p3_utils self-test: 14 checks passed')
