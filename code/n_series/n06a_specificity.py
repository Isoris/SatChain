"""n06a_specificity.py (stage n06a; 2026-12-17, lane WL139): ANALYTIC specificity of every E entry (N06a of the N-series spec).
How specific is the reference sequence of an entry: how often would that exact sequence occur by chance, in the genome and in the
places where an E copy can be called? Closed forms only; nothing is permuted or simulated here.
Per entry (grain: per-genome entry; the joint entry id is a column when the joint library is given):
  length                    reference_bp, length class = the length bins of the scan (e_compound_scan LBINS)
  exact-match probability   P that one window of the same length equals the reference, under
                              uniform        4^-L (a toy reference row, not a background)
                              iid            product of base frequencies (genome-wide composition | host-tract composition)
                              markov1        order-1 Markov chain: f(s1) x product T(s[i-1] -> s[i]) (genome-wide | trained on the host
                                             tracts of the entry's motif, in the motif reading; maximum likelihood, NO pseudocount: a
                                             transition never seen in the host tracts gives P = 0 and is counted in host_markov1_unseen_transitions)
  eligible search space     genome: windows of length L without N, both strands; host: host-tract bp of the motif (inventory
                            eligible_opportunities, minus L-1 per tract) and SLOTS (short interruptions of the motif: all, and those of length L)
  expected chance matches   search space x probability. Genome-wide: windows x (P(s) + P(reverse complement)), once when s is its own
                            reverse complement. Slots: slots of length L x P(s) (a slot has one length, so one window).
  complexity                DUST score (triplets, as sdust: sum c(c-1)/2 / (L-3)), linguistic complexity (distinct k-mers / possible
                            k-mers, summed over k = 1..L), base entropy (bits), best short period and its periodicity share
  distance to host motif    minimum edits (and substitutions only) to a PURE host-motif string of the same length: over every phase
                            of the motif (min_*), and in the phase that continues the left host tract (modal host_phase of the copies)
What this is NOT: no test, no P value, no statement of independence, selection or origin. The reference of an entry is a consensus
chosen after clustering, so observed / expected ratios are DESCRIPTIVE (N06b emergence and N06c retention stay REVIEW_REQUIRED).
Outputs (<out>/n_series/n06a): N06a_entry_specificity.tsv, N06a_by_length_class.tsv, N06a_background_models.tsv,
N06a_search_space.tsv, N06a_reference_rows.tsv, CHECKS.tsv, analysis_registry.tsv, results.tsv, null_contracts.json
usage: python -B -P -X utf8 code/n_series/n06a_specificity.py --run <run root> [--out <root>] [--inventory <dir>] [--joint <dir>]
           --genomes Gar Mac --fasta Gar=<fa> Mac=<fa>"""
import argparse, collections, math, os, sys, time
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np, edlib
from satutils.io import Fasta
from n_series.common import rc, read_tsv, write_tsv, check_row, CHECK_COLUMNS, scan_namespace, input_manifest, git_commit
from n_series import contract as CT

SUB = 'n_series/n06a'; VERSION = 'N06A_v1 (2026-12-17)'; BASES = 'ACGT'
_LUT = np.full(256, 4, np.uint8)
for _i, _c in enumerate(BASES): _LUT[ord(_c)] = _i; _LUT[ord(_c.lower())] = _i


# ------------------------------------------------------------------------------------------------ pure functions (closed forms; tests/test_n_series.py)
def p_uniform(s): return 4.0 ** -len(s)


def p_iid(s, f):
    """f = {base: frequency}; product over the bases of s (0.0 when s holds a base outside f)"""
    p = 1.0
    for c in s: p *= f.get(c, 0.0)
    return p


def p_markov1(s, f, T):
    """order-1 chain: f(s[0]) x product T[(a, b)] over consecutive bases; T rows sum to 1 (or are absent = never seen: probability 0).
    -> (probability, number of transitions of s that T does not hold)"""
    if not s: return 1.0, 0
    p = f.get(s[0], 0.0); unseen = 0
    for a, b in zip(s, s[1:]):
        t = T.get((a, b), 0.0); unseen += t == 0.0; p *= t
    return p, unseen


def model_from_counts(mono, di):
    """mono = {base: count}, di = {(a, b): count} -> (f, T) by maximum likelihood, no pseudocount"""
    n = sum(mono.get(b, 0) for b in BASES); f = {b: mono.get(b, 0) / n for b in BASES} if n else {b: 0.0 for b in BASES}; T = {}
    for a in BASES:
        r = sum(di.get((a, b), 0) for b in BASES)
        for b in BASES:
            if r and di.get((a, b), 0): T[(a, b)] = di[(a, b)] / r
    return f, T


def counts_of(seq_bytes):
    """mono and dinucleotide counts of a byte string over ACGT (case free); a pair that touches another character (N, separator) is not counted"""
    a = _LUT[np.frombuffer(seq_bytes, np.uint8)]; m = np.bincount(a, minlength=5); d = np.bincount(a[:-1] * np.uint8(5) + a[1:], minlength=25) if len(a) > 1 else np.zeros(25, np.int64)      # uint8 arithmetic (max 24): no 8-byte copy of a chromosome
    return {BASES[i]: int(m[i]) for i in range(4)}, {(BASES[i], BASES[j]): int(d[i * 5 + j]) for i in range(4) for j in range(4)}


def acgt_runs(seq_bytes):
    """lengths of the maximal runs of A/C/G/T (the callable stretches between N) as a numpy array"""
    ok = (_LUT[np.frombuffer(seq_bytes, np.uint8)] < 4).astype(np.int8); e = np.diff(np.concatenate(([0], ok, [0])))
    return (np.flatnonzero(e == -1) - np.flatnonzero(e == 1)).astype(np.int64)


def windows(run_lengths, L):
    """number of windows of length L inside runs of these lengths: sum max(0, n - L + 1)"""
    r = np.asarray(run_lengths, np.int64); return int(np.clip(r - L + 1, 0, None).sum())


def expected_both_strands(n_windows, p_fwd, p_rev, self_rc):
    """expected windows equal to s on either strand: n x (P(s) + P(rc s)); a sequence that is its own reverse complement is counted once"""
    return n_windows * (p_fwd if self_rc else p_fwd + p_rev)


def dust(s):
    """DUST score of the whole sequence (sdust): sum over triplets c(c-1)/2, divided by L - 3; '' when L < 4. A homopolymer of L gives (L-2)/2."""
    L = len(s)
    if L < 4: return ''
    c = collections.Counter(s[i:i + 3] for i in range(L - 2)); return sum(v * (v - 1) / 2 for v in c.values()) / (L - 3)


def linguistic_complexity(s):
    """distinct k-mers / possible k-mers, summed over k = 1..L (possible = min(4^k, L - k + 1)); 1.0 = every k-mer new"""
    L = len(s); num = den = 0
    for k in range(1, L + 1): num += len({s[i:i + k] for i in range(L - k + 1)}); den += min(4 ** k, L - k + 1)
    return num / den if den else ''


def entropy_bits(s):
    c = collections.Counter(s); n = len(s); return -sum(v / n * math.log2(v / n) for v in c.values()) if n else ''


def best_period(s, pmax=6):
    """(p, share of positions with s[i] == s[i+p]) for the best p <= pmax (smallest p on ties); ('', '') when L < 2"""
    best = ('', '')
    for p in range(1, min(pmax, len(s) - 1) + 1):
        sh = sum(s[i] == s[i + p] for i in range(len(s) - p)) / (len(s) - p)
        if best[0] == '' or sh > best[1] + 1e-12: best = (p, sh)
    return best


def motif_string(motif, phase, L):
    """the pure tract of `motif` read from rotation `phase`, L bases"""
    p = len(motif); r = motif[phase % p:] + motif[:phase % p]; return (r * (L // p + 1))[:L]


def motif_distance(s, motif, phase=None):
    """edits from s to a pure host-motif string of the SAME length. phase None: the minimum over every phase of the motif ->
    dict(min_edit, min_edit_phase, min_hamming, min_hamming_phase); phase k: the string that starts at rotation k -> dict(edit, hamming)."""
    L = len(s)
    def one(k):
        t = motif_string(motif, k, L); return edlib.align(s, t, mode='NW')['editDistance'], sum(a != b for a, b in zip(s, t))
    if phase is not None:
        e, h = one(phase); return dict(edit=e, hamming=h)
    res = [one(k) + (k,) for k in range(len(motif))]; e = min(res, key=lambda x: (x[0], x[2])); h = min(res, key=lambda x: (x[1], x[2]))
    return dict(min_edit=e[0], min_edit_phase=e[2], min_hamming=h[1], min_hamming_phase=h[2])


def length_class(L, bins):
    """the scan's length bins as a label: (5, 9, 13, 21, 41) -> '05-08', '09-12', '13-20', '21-40'; below the first bin '<05'"""
    if L < bins[0]: return f'<{bins[0]:02d}'
    for lo, hi in zip(bins, bins[1:]):
        if lo <= L < hi: return f'{lo:02d}-{hi - 1:02d}'
    return f'>={bins[-1]:02d}'


# ------------------------------------------------------------------------------------------------ backgrounds from the data
def genome_background(fasta_path, log=print):
    """-> (mono, di, sorted run lengths of ACGT, total bp, records). One record at a time (peak memory about 8 x the longest record)."""
    mono = collections.Counter(); di = collections.Counter(); runs = []; tot = 0; n = 0
    with open(fasta_path, 'rb') as fh:
        for l in open(fasta_path + '.fai'):
            name, ln, off, lb, lw = l.split('\t')[:5]; ln, off, lb, lw = int(ln), int(off), int(lb), int(lw)
            fh.seek(off); raw = fh.read(ln + (ln // lb + 1) * (lw - lb)).replace(b'\n', b'').replace(b'\r', b'')[:ln]
            m, d = counts_of(raw); mono.update(m); di.update(d); runs.append(acgt_runs(raw)); tot += ln; n += 1
    return dict(mono), dict(di), np.sort(np.concatenate(runs)) if runs else np.zeros(0, np.int64), tot, n


def host_segments(compounds, interruptions, boundaries):
    """{motif: [(chrom, start0, end)]}: every compound block minus its short interruptions and its module junctions = the host tracts
    (point changes stay inside, as in the inventory's host_tract_bp_est)"""
    cut = collections.defaultdict(list)
    for r in interruptions: cut[(r['motif'], r['block'])].append((int(r['start0']), int(r['end'])))
    for r in boundaries: cut[(r['motif'], r['block'])].append((int(r['start0']), int(r['end'])))
    seg = collections.defaultdict(list)
    for r in compounds:
        a, b = int(r['start0']), int(r['end']); pos = a
        for x, y in sorted(cut.get((r['motif'], r['block']), ())):
            if x > pos: seg[r['motif']].append((r['chrom'], pos, x))
            pos = max(pos, y)
        if b > pos: seg[r['motif']].append((r['chrom'], pos, b))
    return seg


def host_background(fa, motif, segs):
    """mono / di counts of the host tracts of one motif IN THE MOTIF READING: a segment is reverse-complemented when the rotations of the
    reverse-complement motif occur in it more often than those of the motif (a motif that is its own reverse complement: as read).
    -> (mono, di, bp, segments, segments read on the - strand)"""
    p = len(motif); rp = {(motif * 2)[k:k + p] for k in range(p)}; rm = {rc(x) for x in rp}; parts = []; nrc = 0; bp = 0
    for ch, a, b in segs:
        s = fa.get(ch, a, b); bp += len(s)
        if rp != rm and sum(s.count(x) for x in rm) > sum(s.count(x) for x in rp): s = rc(s); nrc += 1
        parts.append(s)
    m, d = counts_of('N'.join(parts).encode()) if parts else ({b: 0 for b in BASES}, {})
    return m, d, bp, len(parts), nrc


# ------------------------------------------------------------------------------------------------ the stage
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--run', required=True); ap.add_argument('--out', default=''); ap.add_argument('--out-dir', default=''); ap.add_argument('--inventory', default=''); ap.add_argument('--joint', default='')
    ap.add_argument('--genomes', nargs='+', required=True); ap.add_argument('--fasta', nargs='+', required=True)
    a = ap.parse_args(argv); t0 = time.time(); log = lambda *x: print(f'[{time.time() - t0:7.1f}s]', *x, flush=True)
    run = a.run.replace('\\', '/').rstrip('/'); root = (a.out or run).replace('\\', '/').rstrip('/'); o = (a.out_dir or f'{root}/{SUB}').replace('\\', '/'); os.makedirs(o, exist_ok=True)
    inv = (a.inventory or f'{root}/n_series/n00_inventory').replace('\\', '/'); jdir = (a.joint or f'{root}/epath/joint_library').replace('\\', '/'); fasta = dict(x.split('=', 1) for x in a.fasta)
    ns = scan_namespace(); LB = ns['LBINS']; cmp_dir = f'{run}/epath/compounds'
    entries = read_tsv(f'{inv}/E_entries.tsv'); bym = {(r['haplotype'], r['host_motif']): r for r in read_tsv(f'{inv}/eligible_opportunities_by_motif.tsv')}
    tracts = collections.Counter()
    for r in read_tsv(f'{inv}/eligible_opportunities_by_block.tsv.gz'): tracts[(r['haplotype'], r['host_motif'])] += int(r['tracts'])
    phase = collections.defaultdict(collections.Counter)
    for r in read_tsv(f'{inv}/E_copies.tsv.gz'):
        if r['host_phase'] != '': phase[(r['haplotype'], r['entry_id'])][int(r['host_phase'])] += 1
    jof = {(r['genome'], r['entry_id']): r['joint_id'] for r in read_tsv(f'{jdir}/E_joint_crosswalk.tsv')} if os.path.exists(f'{jdir}/E_joint_crosswalk.tsv') else {}
    inputs = [f'{inv}/E_entries.tsv', f'{inv}/E_copies.tsv.gz', f'{inv}/eligible_opportunities_by_motif.tsv', f'{inv}/eligible_opportunities_by_block.tsv.gz', f'{jdir}/E_joint_crosswalk.tsv']
    OUT, BG, SP, checks = [], [], [], []
    for G in a.genomes:
        ents = [e for e in entries if e['haplotype'] == G]
        mono, di, runs, tot, nrec = genome_background(fasta[G], log); fg, Tg = model_from_counts(mono, di); n_acgt = sum(mono.values()); log(G, 'genome background:', nrec, 'records', tot, 'bp', n_acgt, 'ACGT')
        BG.append(dict(genome=G, scope='genome', host_motif='', bp=tot, bp_ACGT=n_acgt, segments=len(runs), segments_reverse_complemented='', **{f'f_{b}': round(fg[b], 6) for b in BASES},
                       **{f'T_{x}{y}': round(Tg.get((x, y), 0.0), 6) for x in BASES for y in BASES}, note='+ strand of the FASTA; N and pairs touching N not counted'))
        comp = read_tsv(f'{cmp_dir}/{G}_compounds.tsv'); ints = read_tsv(f'{cmp_dir}/{G}_interruptions.tsv'); mb = read_tsv(f'{cmp_dir}/{G}_module_boundaries.tsv')
        inputs += [f'{cmp_dir}/{G}_{t}.tsv' for t in ('compounds', 'interruptions', 'module_boundaries')] + [fasta[G] + '.fai']
        slot_len = collections.Counter((r['motif'], int(r['end']) - int(r['start0'])) for r in ints); slot_all = collections.Counter(r['motif'] for r in ints)
        segs = host_segments(comp, ints, mb); fa = Fasta(fasta[G]); host = {}; motifs = sorted({e['host_motif'] for e in ents})
        for m in motifs:
            hm, hd, bp, nseg, nrc = host_background(fa, m, segs.get(m, [])); fh_, Th = model_from_counts(hm, hd); host[m] = (fh_, Th, bp, nseg)
            inv_bp = int(bym[(G, m)]['host_tract_bp_est']) if (G, m) in bym else ''
            BG.append(dict(genome=G, scope='host_tract', host_motif=m, bp=bp, bp_ACGT=sum(hm.values()), segments=nseg, segments_reverse_complemented=nrc, **{f'f_{b}': round(fh_[b], 6) for b in BASES},
                           **{f'T_{x}{y}': round(Th.get((x, y), 0.0), 6) for x in BASES for y in BASES}, note=f'motif reading; inventory host_tract_bp_est {inv_bp}'))
            checks.append((G, m, bp, inv_bp))
        log(G, 'host backgrounds:', len(motifs), 'motifs')
        wcache = {}
        for e in ents:
            s = e['reference_sequence'].upper(); L = len(s); m = e['host_motif']; r_ = rc(s); self_rc = r_ == s; fh_, Th, hbp, nseg = host[m]
            if L not in wcache: wcache[L] = windows(runs, L)
            nw = wcache[L]; pu = p_uniform(s); pig = p_iid(s, fg); pmg, _ = p_markov1(s, fg, Tg); pig_r = p_iid(r_, fg); pmg_r, _ = p_markov1(r_, fg, Tg)
            pih = p_iid(s, fh_); pmh, unseen = p_markov1(s, fh_, Th)
            ntr = tracts.get((G, m), 0); hb = int(bym[(G, m)]['host_tract_bp_est']) if (G, m) in bym else 0; nh = max(0, hb - (L - 1) * ntr)
            sl_all = int(bym[(G, m)]['eligible_slots']) if (G, m) in bym else slot_all.get(m, 0); sl_L = slot_len.get((m, L), 0)
            md = motif_distance(s, m); ph = phase.get((G, e['entry_id'])); k_mod, n_mod = (ph.most_common(1)[0] if ph else ('', 0)); n_ph = sum(ph.values()) if ph else 0
            if ph: k_mod = min(k for k, v in ph.items() if v == n_mod)      # ties: the smallest phase
            inph = motif_distance(s, m, k_mod) if ph else dict(edit='', hamming='')
            bp_, bs = best_period(s); nex = int(e['copies_identical_sequence_to_reference']); ecp = int(e['copies_rows'])
            eg_i = expected_both_strands(nw, pig, pig_r, self_rc); eg_m = expected_both_strands(nw, pmg, pmg_r, self_rc); es_i = sl_L * pig; es_m = sl_L * pmg
            OUT.append(dict(entry_id=e['entry_id'], haplotype=G, joint_id=jof.get((G, e['entry_id']), ''), library_id=e['library_id'], host_motif=m, entry_state=e['entry_state'], reference_sequence=s, reference_bp=L,
                            length_class=length_class(L, LB), copies=ecp, copies_identical_sequence_to_reference=nex, is_own_reverse_complement=self_rc,
                            p_exact_uniform=pu, p_exact_iid_genome=pig, p_exact_markov1_genome=pmg, p_exact_iid_host=pih, p_exact_markov1_host=pmh, host_markov1_unseen_transitions=unseen,
                            search_genome_windows_per_strand=nw, search_host_tract_positions=nh, search_slots_of_motif=sl_all, search_slots_same_length=sl_L,
                            expected_genome_uniform=expected_both_strands(nw, pu, pu, self_rc), expected_genome_iid=eg_i, expected_genome_markov1=eg_m,
                            expected_host_tract_iid=nh * pih, expected_host_tract_markov1=nh * pmh,
                            expected_slots_uniform=sl_L * pu, expected_slots_iid_genome=es_i, expected_slots_markov1_genome=es_m, expected_slots_iid_host=sl_L * pih, expected_slots_markov1_host=sl_L * pmh,
                            observed_exact_over_expected_slots_markov1_genome=(nex / es_m) if es_m > 0 else '',
                            dust_score=dust(s), linguistic_complexity=linguistic_complexity(s), base_entropy_bits=entropy_bits(s), best_period_bp=bp_, periodicity_share=bs,
                            motif_min_edit=md['min_edit'], motif_min_edit_phase=md['min_edit_phase'], motif_min_hamming=md['min_hamming'], motif_min_hamming_phase=md['min_hamming_phase'],
                            motif_min_edit_per_bp=md['min_edit'] / L, host_phase_modal=k_mod, host_phase_modal_share=(n_mod / n_ph) if n_ph else '', copies_with_host_phase=n_ph,
                            motif_edit_in_host_phase=inph['edit'], motif_hamming_in_host_phase=inph['hamming']))
        for L in sorted(wcache): SP.append(dict(genome=G, space='genome windows without N, per strand', host_motif='', length_bp=L, value=wcache[L], source=f'{os.path.basename(fasta[G])}: sum over ACGT runs of max(0, n - L + 1)'))
        for m in motifs:
            if (G, m) in bym:
                SP.append(dict(genome=G, space='host tract bp', host_motif=m, length_bp='', value=bym[(G, m)]['host_tract_bp_est'], source='inventory eligible_opportunities_by_motif.host_tract_bp_est'))
                SP.append(dict(genome=G, space='host tracts', host_motif=m, length_bp='', value=tracts[(G, m)], source='inventory eligible_opportunities_by_block.tracts (sum)'))
                SP.append(dict(genome=G, space='eligible slots', host_motif=m, length_bp='', value=bym[(G, m)]['eligible_slots'], source='inventory eligible_opportunities_by_motif.eligible_slots'))
            for (mm, L), v in sorted(slot_len.items()):
                if mm == m: SP.append(dict(genome=G, space='eligible slots of this length', host_motif=m, length_bp=L, value=v, source=f'{G}_interruptions.tsv'))
    fmt = lambda v: f'{v:.6g}' if isinstance(v, float) else v
    cols = list(OUT[0].keys())
    write_tsv(f'{o}/N06a_entry_specificity.tsv', [{k: fmt(v) for k, v in r.items()} for r in OUT], cols,
              comments=[f'{VERSION}: analytic specificity per E entry. Closed forms; no permutation. expected_* = search space x probability. DESCRIPTIVE: no test, no P value; N06b / N06c are REVIEW_REQUIRED.',
                        'host models are maximum likelihood without a pseudocount: p_exact_markov1_host = 0 means the reference needs a transition never seen in the host tracts (count: host_markov1_unseen_transitions).'])
    # ---- by genome x length class
    def med(v): v = sorted(v); return v[len(v) // 2] if len(v) % 2 else (v[len(v) // 2 - 1] + v[len(v) // 2]) / 2
    SUM = []; keys = ['expected_genome_uniform', 'expected_genome_iid', 'expected_genome_markov1', 'expected_host_tract_iid', 'expected_host_tract_markov1', 'expected_slots_uniform', 'expected_slots_iid_genome', 'expected_slots_markov1_genome',
                      'expected_slots_iid_host', 'expected_slots_markov1_host']
    for G in a.genomes:
        for lc in sorted({r['length_class'] for r in OUT if r['haplotype'] == G}) + ['ALL']:
            rs = [r for r in OUT if r['haplotype'] == G and (lc == 'ALL' or r['length_class'] == lc)]
            d = dict(genome=G, length_class=lc, entries=len(rs), copies=sum(r['copies'] for r in rs), copies_identical_to_reference=sum(r['copies_identical_sequence_to_reference'] for r in rs))
            for k in keys: d[k + '_median'] = fmt(float(med([r[k] for r in rs]))); d[k + '_sum'] = fmt(float(sum(r[k] for r in rs)))
            d.update(entries_expected_genome_iid_ge1=sum(r['expected_genome_iid'] >= 1 for r in rs), entries_expected_genome_markov1_ge1=sum(r['expected_genome_markov1'] >= 1 for r in rs),
                     entries_expected_slots_markov1_genome_ge1=sum(r['expected_slots_markov1_genome'] >= 1 for r in rs), entries_host_markov1_zero=sum(r['p_exact_markov1_host'] == 0 for r in rs),
                     motif_min_edit_median=med([r['motif_min_edit'] for r in rs]), motif_min_edit_per_bp_median=fmt(float(med([r['motif_min_edit_per_bp'] for r in rs]))),
                     dust_median=fmt(float(med([r['dust_score'] for r in rs if r['dust_score'] != ''] or [0]))), linguistic_complexity_median=fmt(float(med([r['linguistic_complexity'] for r in rs]))))
            SUM.append(d)
    write_tsv(f'{o}/N06a_by_length_class.tsv', SUM, list(SUM[0].keys()), comments=[f'{VERSION}: entries by genome and length class (length bins of the scan: {LB}). _sum = expected chance matches summed over the entries of the class; _median = per entry.'])
    write_tsv(f'{o}/N06a_background_models.tsv', BG, list(BG[0].keys()))
    write_tsv(f'{o}/N06a_search_space.tsv', SP, ['genome', 'space', 'host_motif', 'length_bp', 'value', 'source'])
    REF = [dict(length_bp=L, p_exact_uniform=fmt(4.0 ** -L), expected_per_Gb_per_strand_uniform=fmt(1e9 * 4.0 ** -L), expected_per_Gb_both_strands_uniform=fmt(2e9 * 4.0 ** -L)) for L in range(5, 41)]
    write_tsv(f'{o}/N06a_reference_rows.tsv', REF, list(REF[0].keys()), comments=['the 4^-L toy model: a reference row only (uniform, independent bases; one specified sequence). Not a background of this genome.'])
    # ---- checks (closure and closed forms on the data)
    C = [check_row('entries_all_present', 'all', len(entries), abs(len(entries) - len(OUT)) if set(a.genomes) >= {e['haplotype'] for e in entries} else 0, 'one row per entry of the inventory (for the genomes of this call)'),
         check_row('probabilities_in_unit_interval', 'all', len(OUT) * 5, sum(not (0.0 <= r[k] <= 1.0) for r in OUT for k in ('p_exact_uniform', 'p_exact_iid_genome', 'p_exact_markov1_genome', 'p_exact_iid_host', 'p_exact_markov1_host')), ''),
         check_row('uniform_closed_form', 'all', len(OUT), sum(abs(r['p_exact_uniform'] - 0.25 ** r['reference_bp']) > 1e-300 for r in OUT), 'p_exact_uniform = 4^-L'),
         check_row('expected_is_space_times_probability', 'all', len(OUT), sum(not math.isclose(r['expected_slots_iid_genome'], r['search_slots_same_length'] * r['p_exact_iid_genome'], rel_tol=1e-12, abs_tol=0.0) for r in OUT), 'slots'),
         check_row('motif_distance_bounds', 'all', len(OUT), sum(not (0 <= r['motif_min_edit'] <= r['motif_min_hamming'] <= r['reference_bp']) for r in OUT), '0 <= min edit <= min substitutions <= length'),
         check_row('in_phase_not_below_minimum', 'all', sum(r['motif_edit_in_host_phase'] != '' for r in OUT), sum(r['motif_edit_in_host_phase'] != '' and r['motif_edit_in_host_phase'] < r['motif_min_edit'] for r in OUT), 'edits in the host phase >= minimum over phases'),
         check_row('slots_same_length_cover_exact_copies', 'all', len(OUT), sum(r['copies_identical_sequence_to_reference'] > r['search_slots_same_length'] for r in OUT), 'copies identical to the reference <= slots of that length and motif (each is one such slot)')]
    for G, m, bp, inv_bp in checks:
        if inv_bp != '' and bp != inv_bp: C.append(check_row('host_tract_bp_equals_inventory', G, 1, 1, f'{m}: {bp} bp extracted, inventory host_tract_bp_est {inv_bp}'))
    C.append(check_row('host_tract_bp_equals_inventory', 'all', len(checks), sum(1 for _, _, bp, ib in checks if ib != '' and bp != ib), 'bp of the host tracts read for the Markov model = host_tract_bp_est of the inventory, per genome x motif'))
    write_tsv(f'{o}/CHECKS.tsv', C, CHECK_COLUMNS)
    # ---- result contract
    man, mh = input_manifest(inputs); write_tsv(f'{o}/source_manifest.tsv', man, ['path', 'md5', 'bytes']); commit = git_commit()
    base = dict(analysis_id='N06A_SPECIFICITY', question_id='N06a', method_version=VERSION, commit=commit, input_manifest_hash=mh, grain='entry (per genome)', eligibility='ELIGIBLE', eligibility_reason='every entry of the inventory',
                conditioning='host motif, haplotype, reference length', exchangeability_unit='', tail='', seed='', tie_policy='', p='', q='', test_family='none (no test)', selection_replay='not applicable: no selection is tested; the reference is a post-clustering consensus (stated limitation)',
                power_calibration='', uncertainty='', exact_support_or_B='analytic (closed form); no replicate', status='COMPUTED', checker_status='',
                limitations='descriptive; exact matches only (no approximate matching, no overlap correction); background models are stationary; host models have no pseudocount; no statement of independence, emergence or selection (N06b / N06c REVIEW_REQUIRED)')
    REG = [CT.row(**{k: v for k, v in dict(base, estimand_id='exact-match probability and expected chance matches of the entry reference', null_id='BG_UNIFORM;BG_IID;BG_MARKOV1', null_version='1', object_id='all entries', denominator_id='entries', denominator_value=len(OUT),
                                           preserved_features='base composition (iid); base composition + dinucleotide transitions (markov1)', destroyed_features='everything above order 1', score='P(exact match) x search space',
                                           evidence_path=f'{o}/N06a_entry_specificity.tsv').items() if k != 'result_id'})]
    RES = []
    for d in SUM:
        for model, k, den, dv in (('BG_UNIFORM', 'expected_genome_uniform', 'genome windows (both strands)', ''), ('BG_IID', 'expected_genome_iid', 'genome windows (both strands)', ''), ('BG_MARKOV1', 'expected_genome_markov1', 'genome windows (both strands)', ''),
                                  ('BG_IID', 'expected_slots_iid_genome', 'eligible slots of the same length and motif', ''), ('BG_MARKOV1', 'expected_slots_markov1_genome', 'eligible slots of the same length and motif', ''),
                                  ('BG_IID_HOST', 'expected_host_tract_iid', 'host-tract positions of the motif', ''), ('BG_MARKOV1_HOST', 'expected_host_tract_markov1', 'host-tract positions of the motif', '')):
            RES.append(CT.row(**dict(base, result_id=f"N06A|{d['genome']}|{d['length_class']}|{k}", estimand_id=f'{k}: expected exact chance matches, summed over the entries of the class (median per entry in effect)', null_id=model, null_version='1',
                                     object_id=f"{d['genome']} entries of {d['length_class']} bp", denominator_id=den, denominator_value=d['entries'], preserved_features='see null_contracts.json', destroyed_features='see null_contracts.json',
                                     score='sum of expected chance matches', observed=d['copies_identical_to_reference'] if 'slots' in k else '', expected=d[k + '_sum'], effect=d[k + '_median'], evidence_path=f'{o}/N06a_by_length_class.tsv')))
    stmt = 'the exact reference sequence of an E entry occurs in the search space as often as the background model gives'
    NUL = {}
    for nid, typ, pres in (('BG_UNIFORM', 'analytic_reference_model', ['length']), ('BG_IID', 'analytic_composition_model', ['length', 'genome base composition']), ('BG_MARKOV1', 'analytic_markov1_model', ['length', 'genome base composition', 'genome dinucleotide transitions']),
                           ('BG_IID_HOST', 'analytic_composition_model', ['length', 'host-tract base composition of the motif']), ('BG_MARKOV1_HOST', 'analytic_markov1_model', ['length', 'host-tract composition and transitions of the motif (no pseudocount)'])):
        NUL.update(CT.null_contract(nid, 'N06A_SPECIFICITY', stmt, 'expected number of exact matches = search space x P(sequence | model)', typ, ['every dependence above the order of the model'], pres, 'window (genome) / slot / host-tract position',
                                    note='a reference model for a description, not a null of a tested claim: no P value is derived (status proposed; N06b / N06c review)'))
    CT.write_stage(o, REG, RES, NUL)
    for c in C: print(c['check'], c['genome'], c['n_tested'], c['n_fail'], c['result'])
    nf = sum(c['result'] == 'FAIL' for c in C); log('done; FAIL rows:', nf, '->', o)
    return 1 if nf else 0


if __name__ == '__main__':
    sys.exit(main())
