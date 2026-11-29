#!/usr/bin/env python3
"""sat_profiles_scoring.py (SatChain v5.0, 2026-11-29; NEW, lane F2): decision PR4, the alignment-scoring workflow of the copy profiles.
PR4 does NOT pick a gap penalty: it asks for (1) complete scoring schemes compared on planted controls with every other choice held
fixed, (2) an exception queue with diagnostics for the copies a scheme cannot settle, (3) recorded per-copy review decisions, (4) receipts.
This file is that workflow around code/sat_profiles.py (same orientation, same aligner, same walk); it selects no scheme.

A scheme = match / mismatch / gap open / gap extend, written 'open/extend' with match 2, mismatch -3 (e.g. 5/2 = sat_profiles today,
16/1 = the v4.8 indel-pattern work), or in full 'match,mismatch,open,extend'.

Commands
  calibrate --dest D [--schemes 5/2 16/1 8/1] [--reps 10] [--copies 40]
      planted families with a KNOWN alignment: unit length 24 / 60 / 200 / 600 bp x substitutions 5 / 15 % x one indel design (none, 2-bp
      deletion, 15-bp insertion (6 bp in the 24-bp unit), 1-bp deletion inside a homopolymer run of 6). Strand and rotation are computed
      once per copy (sat_profiles.orient_all) and shared by every scheme; each scheme is run raw and left-normalised.
      alignment_calibration_cells.tsv   per scheme x normalisation x cell: POS- copies whose planted indel is recovered as ONE event of
                                        the planted type and length at an equivalent position; NEG- copies without a planted indel that
                                        get any indel event; identity error against the planted truth; seconds
      alignment_calibration_summary.md  per scheme: the per-cell rule (evidence_status.validate_cells: every POS- cell >= 0.80, every NEG-
                                        category <= 0.05), weakest cell, worst category. Reported; NOTHING is selected or frozen here.
  review --genome G --copies-dir D03 | --copies-files E N --defs DEF --dest D --families F ... [--schemes ...] [--overrides TSV] [--max-diagnostics 50]
      a run-time step on real families (not part of the coding phase): per sampled copy and scheme
      alignment_bulk_metrics.tsv        identity, substitutions, indel events and bp, largest gap, rotation, equivalent rotations, strand tie
      alignment_review_queue.tsv        one row per copy: flags, priority, status AUTO_PASS | AMBIGUOUS | UNRESOLVED | REVIEWED_PASS
      diagnostics/<unit>/<copy>.txt, .svg   base-level alignments of the queued copies under every scheme (text and a small figure)
      alignment_review_receipts/RECEIPT_<unit>_<date>.md   schemes, aligner version, code and input checksums, counts, overrides applied
Flags: phase_ambiguous (several equally good rotations or a strand tie: scoring cannot settle it -> AMBIGUOUS, never forced),
  scheme_discordance (identity differs by >= ID_DIFF, or the indel events differ, between schemes), abnormal_cigar (indel events >
  max(3, 5 % of the unit) or one gap > 30 % of the unit), identity_outlier (below Q1 - 3 IQR of the unit under the default scheme).
REVIEWED_PASS exists only through --overrides (copy_id, unit_id, decision, scheme, reason, reviewer, date): a recorded per-copy decision
that never changes the scheme of any other copy. All thresholds here are PROPOSALS."""
import argparse, collections, csv, datetime, hashlib, os, random, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, parasail
import sat_profiles as SP
TAB = '\t'; ID_DIFF = 0.03; DEFAULT_SCHEMES = ('5/2', '16/1', '8/1')
STATUS = ('AUTO_PASS', 'REVIEWED_PASS', 'AMBIGUOUS', 'UNRESOLVED')


def scheme(txt):
    p = [float(x) for x in txt.replace('/', ',').split(',')]
    if len(p) == 2: p = [2, -3] + p
    if len(p) != 4: sys.exit(f'!! scheme {txt}: give open/extend or match,mismatch,open,extend')
    return dict(match=int(p[0]), mismatch=int(p[1]), open=int(p[2]), extend=int(p[3]))


def events(cig):
    """indel events of a CIGAR in reference columns: [(type 'I'|'D', ref column before the event (0-based; I = inserted after it), length)]"""
    out = []; j = 0
    for n, op in cig:
        if op in '=X': j += n
        elif op == 'I': out.append(('I', j - 1, n))
        else: out.append(('D', j, n)); j += n
    return out


def align(q, ref, sc, left):
    cig = SP.nw(q, ref, score=sc, left=left); _, _, st = SP.walk(q, ref, cig); ev = events(cig)
    return dict(cig=cig, identity=st['identity'], subs=st['subs'], ins_events=st['ins_events'], del_events=st['del_events'], indel_bp=st['ins_bp'] + st['del_bp'],
                largest_gap=max((e[2] for e in ev), default=0), events=ev)


def equivalent(ev, truth, ref_or_q, tol=None):
    """is event ev the planted one? same type and length, and a position the sequence cannot distinguish from the planted position:
    within the run in which shifting the gap leaves the sequences unchanged (computed on the string that carries the gapped bases)"""
    if ev[0] != truth[0] or ev[2] != truth[2]: return False
    a, b = sorted((ev[1], truth[1])); s = ref_or_q; n = ev[2]
    if a == b: return True
    if truth[0] == 'D': return all(s[x] == s[x + n] for x in range(a, b) if x + n < len(s))      # shifting a deletion by one keeps the copy when ref[x] == ref[x + n]
    return abs(a - b) <= n + 1 if tol is None else abs(a - b) <= tol


# ----------------------------------------------------------------------------------------------------------------- calibration (planted)
DESIGNS = ('none', 'deletion 2 bp', 'insertion long', 'deletion 1 bp in homopolymer')


def plant_family(L, sub, design, n, rnd):
    """returns ref, [(copy string rotated / flipped, truth event or None)]"""
    ref = ''.join(rnd.choice('ACGT') for _ in range(L)); at = L // 2
    if design.endswith('homopolymer'): ref = ref[:at] + 'A' * 6 + ref[at + 6:]; ref = ref[:at - 1] + 'C' + ref[at:at + 6] + 'G' + ref[at + 7:]
    out = []
    for _ in range(n):
        s = list(SP.mutate(ref, sub, rnd)); tr = None
        if design.endswith('homopolymer'):
            s[at:at + 6] = list('AAAAAA'); del s[at]; tr = ('D', at, 1)
        elif design == 'deletion 2 bp': del s[at:at + 2]; tr = ('D', at, 2)
        elif design == 'insertion long':
            k = 6 if L < 60 else 15; s[at:at] = [rnd.choice('ACGT') for _ in range(k)]; tr = ('I', at - 1, k)
        s = ''.join(s); r = rnd.randrange(len(s)); s = s[r:] + s[:r]
        out.append((SP.rc(s) if rnd.random() < 0.5 else s, tr))
    return ref, out


def calibrate(schemes, reps=10, ncopies=40, lengths=(24, 60, 200, 600), subs=(0.05, 0.15), seed=20261129):
    rows = []; T = collections.defaultdict(lambda: collections.defaultdict(float))
    for L in lengths:
        for sub in subs:
            for design in DESIGNS:
                for rp in range(reps):
                    rnd = random.Random(f'{seed}|{L}|{sub}|{design}|{rp}'); ref, fam = plant_family(L, sub, design, ncopies, rnd)
                    for s, tr in fam:
                        strand, q, k, _, rots, tie = SP.orient_all(ref, s); q = q[k:] + q[:k]       # ONE orientation, shared by every scheme (PR4 audit item 3)
                        for name, sc in schemes.items():
                            for left in (False, True):
                                t0 = time.perf_counter(); a = align(q, ref, sc, left); dt = time.perf_counter() - t0
                                c = T[(name, 'left-normalised' if left else 'raw', L, sub, design)]; c['copies'] += 1; c['seconds'] += dt
                                c['phase_ambiguous'] += len(rots) > 1 or tie
                                if tr is None: c['neg_n'] += 1; c['neg_called'] += bool(a['events'])
                                else:
                                    ok = len(a['events']) == 1 and equivalent(a['events'][0], tr, ref)
                                    c['pos_n'] += 1; c['pos_rec'] += ok; c['exact_position'] += len(a['events']) == 1 and a['events'][0] == tr
                                c['events'] += len(a['events'])
    for (name, norm, L, sub, design), c in sorted(T.items()):
        rows.append(dict(scheme=name, normalisation=norm, unit_bp=L, substitutions_pct=round(100 * sub), design=design, copies=int(c['copies']), kind='NEG' if design == 'none' else 'POS',
                         recovered_or_called=int(c['neg_called'] if design == 'none' else c['pos_rec']), n=int(c['neg_n'] if design == 'none' else c['pos_n']),
                         exact_planted_position=int(c['exact_position']) if design != 'none' else '', indel_events_per_copy=round(c['events'] / c['copies'], 3),
                         copies_phase_ambiguous=int(c['phase_ambiguous']), seconds_per_1000_copies=round(1000 * c['seconds'] / c['copies'], 3)))
    return rows


def calibration_summary(rows):
    import evidence_status as ES
    out = []
    for key in sorted({(r['scheme'], r['normalisation']) for r in rows}):
        rs = [r for r in rows if (r['scheme'], r['normalisation']) == key]
        V = ES.validate_cells([(f"POS- {r['unit_bp']} bp, {r['substitutions_pct']} %, {r['design']}", r['recovered_or_called'], r['n']) for r in rs if r['kind'] == 'POS'],
                              [(f"NEG- {r['unit_bp']} bp, {r['substitutions_pct']} %, no indel planted: any indel event", r['recovered_or_called'], r['n']) for r in rs if r['kind'] == 'NEG'])
        out.append(dict(scheme=key[0], normalisation=key[1], validation=V['validation'], text=V['text'], failing=len(V['failing']), failing_cells=' | '.join(V['failing']),
                        exact_position_share=round(sum(r['exact_planted_position'] or 0 for r in rs) / max(1, sum(r['n'] for r in rs if r['kind'] == 'POS')), 3),
                        seconds_per_1000_copies=round(float(np.mean([r['seconds_per_1000_copies'] for r in rs])), 3)))
    return out


def cmd_calibrate(a):
    os.makedirs(a.dest, exist_ok=True); sch = {x: scheme(x) for x in (a.schemes or DEFAULT_SCHEMES)}; t0 = time.time()
    rows = calibrate(sch, reps=a.reps, ncopies=a.copies); SP.atomic_tsv(os.path.join(a.dest, 'alignment_calibration_cells.tsv'), list(rows[0]), rows)
    S = calibration_summary(rows)
    with open(os.path.join(a.dest, 'alignment_calibration_summary.md'), 'w', encoding='utf-8', newline='\n') as fh:
        fh.write(f'# Alignment scoring calibration (decision PR4), {datetime.date.today()}\n\nPlanted families only; no real copy was read. No scheme is selected or frozen by this table.\n'
                 f'Aligner: parasail {parasail.__version__} nw_trace_striped_16; code md5 {SP.ckp.md5_of(os.path.abspath(__file__))} / sat_profiles {SP.ckp.md5_of(SP.__file__)}; '
                 f'{a.reps} families x {a.copies} copies per cell; orientation shared by all schemes; {time.time() - t0:.0f} s.\n\n'
                 '| scheme (open/extend, match 2, mismatch -3) | gaps | per-cell validation | failing cells | planted indel at the exact planted position | s per 1000 copies |\n|---|---|---|---|---|---|\n')
        for r in S: fh.write(f"| {r['scheme']} | {r['normalisation']} | {r['validation']} ({r['text']}) | {r['failing']} | {r['exact_position_share']} | {r['seconds_per_1000_copies']} |\n")
        fh.write('\nPOS- cell = unit length x substitutions x planted indel: copies in which the planted indel comes back as one event of that type and length at an equivalent position (>= 0.80 needed in every cell).\n'
                 'NEG- category = unit length x substitutions without a planted indel: copies with any indel event (<= 0.05 allowed in every category).\n\nFailing cells per scheme:\n')
        for r in S: fh.write(f"- {r['scheme']} {r['normalisation']}: {r['failing_cells'] or 'none'}\n")
    for r in S: print(r['scheme'], r['normalisation'], r['validation'], '|', r['text'], '| failing', r['failing'], flush=True)
    return rows, S


# ----------------------------------------------------------------------------------------------------------------- review of one unit
MCOLS = ['genome', 'unit_id', 'copy_id', 'array_id', 'chrom', 'copy_bp', 'unit_bp', 'scheme', 'strand_vs_rep', 'rotation_bp', 'n_equivalent_rotations', 'strand_tie', 'identity',
         'substitutions', 'ins_events', 'del_events', 'indel_bp', 'largest_gap_bp', 'events']
QCOLS = ['genome', 'unit_id', 'copy_id', 'array_id', 'chrom', 'flags', 'priority', 'status', 'identity_by_scheme', 'events_by_scheme', 'alternatives', 'override_reason', 'reviewer', 'diagnostic']


def review_unit(G, uid, ref, sample, schemes, overrides=None):
    """sample = copy tuples of sat_profiles (uid, array, chrom, class, set, sequence). Returns (metric rows, queue rows, alignments for diagnostics)."""
    M, Q, D = [], [], {}; names = list(schemes); base = names[0]; per = []
    for c in sample:
        strand, q, k, _, rots, tie = SP.orient_all(ref, c[5]); q = q[k:] + q[:k]; al = {n: align(q, ref, sc, SP.LEFT_NORM) for n, sc in schemes.items()}; per.append((c, strand, k, rots, tie, q, al))
        for n in names:
            a = al[n]; M.append(dict(genome=G, unit_id=uid, copy_id=c[0], array_id=c[1], chrom=c[2], copy_bp=len(c[5]), unit_bp=len(ref), scheme=n, strand_vs_rep=strand, rotation_bp=k,
                                     n_equivalent_rotations=len(rots), strand_tie='yes' if tie else 'no', identity=round(a['identity'], 5), substitutions=a['subs'], ins_events=a['ins_events'],
                                     del_events=a['del_events'], indel_bp=a['indel_bp'], largest_gap_bp=a['largest_gap'], events=';'.join(f'{t}{p + 1}:{ln}' for t, p, ln in a['events'])))
    ids = np.array([x[6][base]['identity'] for x in per]) if per else np.array([]); q1, q3 = (np.quantile(ids, [.25, .75]) if len(ids) else (0, 0)); lo = q1 - 3 * (q3 - q1)
    for c, strand, k, rots, tie, q, al in per:
        fl = []; L = len(ref)
        if len(rots) > 1 or tie: fl.append('phase_ambiguous')
        if max(a['identity'] for a in al.values()) - min(a['identity'] for a in al.values()) >= ID_DIFF or len({tuple(a['events']) for a in al.values()}) > 1: fl.append('scheme_discordance')
        if any(a['ins_events'] + a['del_events'] > max(3, 0.05 * L) or a['largest_gap'] > 0.3 * L for a in al.values()): fl.append('abnormal_cigar')
        if al[base]['identity'] < lo: fl.append('identity_outlier')
        ov = (overrides or {}).get((uid, c[0]))
        st = ov['decision'] if ov and ov['decision'] in STATUS else 'AUTO_PASS' if not fl else 'AMBIGUOUS' if fl == ['phase_ambiguous'] else 'UNRESOLVED'
        Q.append(dict(genome=G, unit_id=uid, copy_id=c[0], array_id=c[1], chrom=c[2], flags=';'.join(fl), priority=len(fl), status=st,
                      identity_by_scheme=';'.join(f'{n}={al[n]["identity"]:.4f}' for n in names), events_by_scheme=' | '.join(f'{n}: ' + (','.join(f'{t}{p + 1}:{ln}' for t, p, ln in al[n]['events']) or 'none') for n in names),
                      alternatives=f'{len(rots)} equivalent rotations {rots[:10]}' + ('; strand tie' if tie else ''), override_reason=ov['reason'] if ov else '', reviewer=ov['reviewer'] if ov else '', diagnostic=''))
        if fl: D[c[0]] = (q, al)
    return M, Q, D


def view(q, ref, cig):
    i = j = 0; a = b = m = ''
    for n, op in cig:
        if op in '=X': a += q[i:i + n]; b += ref[j:j + n]; m += ('|' if op == '=' else '.') * n; i += n; j += n
        elif op == 'I': a += q[i:i + n]; b += '-' * n; m += ' ' * n; i += n
        else: a += '-' * n; b += ref[j:j + n]; m += ' ' * n; j += n
    return a, m, b


def diagnostics(folder, uid, cid, ref, q, al):
    """a text view (80 columns) and a small SVG: one row per scheme; grey = match, red = mismatch, blue = base of the copy only, orange = base of the unit only"""
    os.makedirs(folder, exist_ok=True); safe = ''.join(ch if ch.isalnum() or ch in '._-' else '_' for ch in cid); txt = [f'unit {uid}   copy {cid}   (copy rotated to the unit; top = copy, bottom = unit representative)']
    svg = []; W = 4; H = 14; y = 18; wmax = 0; col = {'|': '#bdbdbd', '.': '#d62728'}
    for n, a in al.items():
        s1, mid, s2 = view(q, ref, a['cig']); txt.append(f'\nscheme {n}: identity {a["identity"]:.4f}, indel events {len(a["events"])}')
        for o in range(0, len(mid), 80): txt += [s1[o:o + 80], mid[o:o + 80], s2[o:o + 80], '']
        svg.append(f'<text x="2" y="{y - 4}" font-size="10" font-family="monospace">scheme {n}: identity {a["identity"]:.4f}, {len(a["events"])} indel events</text>')
        for x, (c1, mm, c2) in enumerate(zip(s1, mid, s2)):
            fill = col.get(mm) or ('#1f77b4' if c2 == '-' else '#ff7f0e'); svg.append(f'<rect x="{2 + x * W}" y="{y}" width="{W}" height="{H}" fill="{fill}"/>')
        wmax = max(wmax, len(mid)); y += H + 22
    open(os.path.join(folder, safe + '.txt'), 'w', encoding='utf-8', newline='\n').write('\n'.join(txt) + '\n')
    open(os.path.join(folder, safe + '.svg'), 'w', encoding='utf-8', newline='\n').write(f'<svg xmlns="http://www.w3.org/2000/svg" width="{max(420, 4 + wmax * W)}" height="{y}">' + ''.join(svg) + '</svg>\n')
    return os.path.join(os.path.basename(folder), safe + '.txt')


def write_review(dest, G, uid, ref, sample, schemes, overrides=None, max_diag=50, inputs=()):
    M, Q, D = review_unit(G, uid, ref, sample, schemes, overrides); dd = os.path.join(dest, 'diagnostics', uid); n = 0
    for r in sorted(Q, key=lambda r: (-r['priority'], r['copy_id'])):
        if r['copy_id'] in D and n < max_diag: r['diagnostic'] = diagnostics(dd, uid, r['copy_id'], ref, *D[r['copy_id']]); n += 1
    rd_ = os.path.join(dest, 'alignment_review_receipts'); os.makedirs(rd_, exist_ok=True); c = collections.Counter(r['status'] for r in Q); fl = collections.Counter(f for r in Q for f in r['flags'].split(';') if f)
    with open(os.path.join(rd_, f'RECEIPT_{uid}_{datetime.date.today()}.md'), 'w', encoding='utf-8', newline='\n') as fh:
        fh.write(f'# Alignment review receipt: {G} {uid}, {datetime.date.today()}\n\n- schemes compared (first = default): {", ".join(f"{k} = {v}" for k, v in schemes.items())}; left-normalised: {SP.LEFT_NORM}\n'
                 f'- aligner: parasail {parasail.__version__} nw_trace_striped_16; orientation: sat_profiles.orient_all (edlib HW), shared by all schemes\n'
                 f'- code md5: sat_profiles_scoring {SP.ckp.md5_of(os.path.abspath(__file__))}, sat_profiles {SP.ckp.md5_of(SP.__file__)}\n- inputs: {"; ".join(inputs) or "fixture (no file)"}\n'
                 f'- unit: {len(ref)} bp, md5 {hashlib.md5(ref.encode()).hexdigest()}; copies reviewed {len(Q)}\n- status: {dict(c)}\n- flags: {dict(fl)}\n- diagnostics written: {n} (cap {max_diag})\n'
                 f'- overrides applied: {sum(1 for r in Q if r["override_reason"])} (per copy; no override changes the scheme of another copy)\n\n## Review actions (to be filled by the reviewing agent or person)\n\n'
                 '| copy_id | what was inspected | alternative tried | decision | evidence before / after |\n|---|---|---|---|---|\n')
    return M, Q


def read_overrides(p):
    if not p: return {}
    with open(p, encoding='utf-8', newline='') as fh: return {(r['unit_id'], r['copy_id']): r for r in csv.DictReader(fh, delimiter=TAB)}


def cmd_review(a):
    os.makedirs(a.dest, exist_ok=True); sch = {x: scheme(x) for x in (a.schemes or DEFAULT_SCHEMES)}; ov = read_overrides(a.overrides)
    cd = list(a.copies_files) if a.copies_files else a.copies_dir
    cls, sup, frep, fams, subs, lets, ev = SP.load_defs(a.defs, ''); keys = {(r['array_id'], r['monomer_class']) for r in cls if r['family'] in set(a.families)}
    pools, _ = SP.stream_copies(cd, keys); M, Q = [], []; inputs = [f'{p}: {SP.ckp.stat_of(p)}' for _, p in SP.sources(cd) if os.path.exists(p)]
    for f in a.families:
        ref = frep[f]; pool = [c for r in cls if r['family'] == f for c in pools.get((r['array_id'], r['monomer_class']), []) if SP.LEN_LO * len(ref) <= len(c[5]) <= SP.LEN_HI * len(ref)]
        sample = SP.stratified(pool, f'{a.genome}|{f}', SP.CAP_LONG if len(ref) > SP.LONG_BP else SP.CAP)
        m, q = write_review(a.dest, a.genome, f, ref, sample, sch, ov, a.max_diagnostics, inputs); M += m; Q += q
        print(f, dict(collections.Counter(r['status'] for r in q)), flush=True)
    SP.atomic_tsv(os.path.join(a.dest, 'alignment_bulk_metrics.tsv'), MCOLS, M); SP.atomic_tsv(os.path.join(a.dest, 'alignment_review_queue.tsv'), QCOLS, Q)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); sp = ap.add_subparsers(dest='cmd', required=True)
    c = sp.add_parser('calibrate'); c.add_argument('--dest', required=True); c.add_argument('--schemes', nargs='*'); c.add_argument('--reps', type=int, default=10); c.add_argument('--copies', type=int, default=40)
    r = sp.add_parser('review'); r.add_argument('--genome', required=True); r.add_argument('--copies-dir', default=''); r.add_argument('--copies-files', nargs=2); r.add_argument('--defs', required=True)
    r.add_argument('--dest', required=True); r.add_argument('--families', nargs='+', required=True); r.add_argument('--schemes', nargs='*'); r.add_argument('--overrides', default=''); r.add_argument('--max-diagnostics', type=int, default=50)
    a = ap.parse_args(argv)
    if a.cmd == 'review' and not (a.copies_dir or a.copies_files): sys.exit('--copies-dir or --copies-files is needed')
    {'calibrate': cmd_calibrate, 'review': cmd_review}[a.cmd](a)


if __name__ == '__main__':
    main()
