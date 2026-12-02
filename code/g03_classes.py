#!/usr/bin/env python3
"""g03_classes.py (lane L20, 2026-12-02; PROPOSAL, not part of the SatChain tree): the baseline comparison of gate g03 keyed BY
GENOMIC COORDINATES, with every difference classified, recorded and explained by rule, or marked UNEXPLAINED. No check of the
present gate (code/gates_v50.py g03) is dropped: each one is repeated on the coordinate match (see PROPOSAL_gate_g03_v2_2026-12-02.md).

1 ARRAY CLASSES (run against baseline, same set; coordinates chrom, start_0based, end of the 02 tables)
  unchanged            identical coordinates
  boundary_modified    one run array and one baseline array, each the other's largest overlap, reciprocal overlap >= --min-reciprocal
                       (0.5) measured on the part of both arrays OUTSIDE the masked intervals; shift of start / end and the raw
                       reciprocal overlap are written, and whether the baseline array reaches into a masked interval
  new                  run array that overlaps no non-identical baseline array (an overlap with an UNCHANGED baseline array, which the
                       02 tables allow, is written in its own column)
  removed              baseline array without a run array (mask_relation: inside / partial / outside the masked intervals)
  split                one baseline array, two or more run arrays
  merged               two or more baseline arrays, one run array
  unresolved_overlap   any other overlap pattern (one-to-one below the reciprocal cut, or several-to-several): never forced into a class
  Groups are the connected components of the 'largest overlap' links (each non-identical array points to the array of the other table
  it overlaps most); other overlaps are listed in the column partners.
2 CHECKS on unchanged and boundary_modified arrays, keyed by the coordinate match
  input02    the 02 fields step 03 reads (period_mode_bp, array_length_bp) equal the baseline row                 [new in v2]
  status     an array that is not DECOMPOSED has the status of its baseline array (the gate's rule); other status changes are recorded
  tiles      per array: order-free hash of the tile set + copy number equal the baseline (the gate's scan_copies), in the gate's
             groups: seeded (array in the seed table of the run) / decision_changed (unit-reduction rows differ) / strict (neither)
  pilot      (set sat) the frozen pilot arrays, matched by coordinates, reproduce tiles and reduction rows
3 EXPLANATIONS, by rule only (column rule; verdict EXPLAINED / ALLOWED_BY_GROUP / UNEXPLAINED)
  masked_interval          the baseline array lies in or reaches into an interval that is N in this assembly version   {data version}
  scan57_stream_shift      (sets whose 02 rows come from scan 57) the array lies on the masked chromosome or on a later one in FASTA
                           order AND at least one scan-57 window under it has other values than in the baseline scan: step 57 draws
                           its shuffles from ONE seeded stream in file order and draws nothing for windows that are > 50 % N, so the
                           null of every window scanned after the masked interval changes     {data version} through a {definition}
                           For a period_mode_bp difference the rule needs the direct link: the run period is the best lag of a
                           changed run window under the array and the baseline period the best lag of a changed baseline window.
                           For a membership difference (new / removed / split / merged) it is location + changed windows only.
  input_row_differs        tiles / status of a strict array whose 02 input row differs: explained when the input difference is
  other_set_array_changed  the array overlaps an array of the other set (main set, for the new set) that is not 'unchanged' AND whose
                           own differences are all EXPLAINED; an overlap with an array whose change is unexplained explains nothing
  group seeded / decision_changed   the present gate does not require identical tile sets there: ALLOWED_BY_GROUP (recorded, not
                           explained array by array)
  anything else            UNEXPLAINED
PASS RULE (stated, for the summary): a set passes when it has no UNEXPLAINED difference. Nothing is waived: a rule either applies to
the data of that array or the row stays UNEXPLAINED.

Reads only. Defaults are resolved from the SatChain config (no argument needed for the run of record of 2026-12-01):
  python -B -X utf8 g03_classes.py [--run-root D:/...] [--genomes-toml F:/data/SatChain/config/genomes_v102.toml] [--genome Gar Mac]
         [--set sat new] [--out RESULTS] [--date 2026-12-02] [--no-rule scan57_stream_shift] [--min-reciprocal 0.5]
Outputs: G03_CLASSES_<G>_<set>_<date>.tsv, G03_DIFFERENCES_<date>.tsv, G03_CLASSES_summary_<date>.txt
The copies tables are streamed (one pass each, one process); memory is a few numbers per array."""
import sys, os, csv, glob, hashlib, collections, argparse, datetime
sys.dont_write_bytecode = True
try: import tomllib
except ImportError: tomllib = None
csv.field_size_limit(1 << 30)

TREE_DEFAULT = 'F:/data/SatChain'
RUN_DEFAULT = 'D:/satchain_v5.0_run_v1.0.2_2026-12-01'          # the run of record this proposal was written for
TILE = ('chrom', 'genomic_start_0based', 'genomic_end', 'strand', 'monomer_class')     # = gates_v50.TILE
INPUT_FIELDS = ('period_mode_bp', 'array_length_bp')            # what 03_monomer_copies.py reads from a 02 row besides the coordinates
SETNAME = {'sat': 'existing', 'new': 'new'}
CLASSES = ('unchanged', 'boundary_modified', 'new', 'removed', 'split', 'merged', 'unresolved_overlap')
RULES = ('masked_interval', 'scan57_stream_shift', 'other_set_array_changed')
CLASS_COLS = ['genome', 'set', 'class', 'row_of', 'array_id_run', 'array_id_baseline', 'chrom', 'start_run', 'end_run', 'start_baseline', 'end_baseline',
              'shift_start_bp', 'shift_end_bp', 'overlap_bp', 'reciprocal_overlap', 'reciprocal_overlap_outside_mask', 'baseline_bp_in_mask', 'mask_relation',
              'partners', 'overlaps_unchanged_array', 'other_set_overlap', 'group', 'status_run', 'status_baseline', 'input_fields_differ', 'identical_tiles',
              'copies_baseline', 'copies_run', 'conf_bp_baseline', 'conf_bp_run', 'n_differences', 'rules', 'verdict']
DIFF_COLS = ['genome', 'set', 'kind', 'group', 'array_id_run', 'array_id_baseline', 'chrom', 'start_run', 'end_run', 'start_baseline', 'end_baseline',
             'detail', 'rule', 'explanation', 'cause', 'verdict']


# ------------------------------------------------------------------------------------------------------------ tables (as the gate reads them)
def rd(p):
    with open(p, newline='', encoding='utf-8') as fh:
        return list(csv.DictReader((l for l in fh if not l.startswith('#')), delimiter='\t'))


def scan_copies(p, keep=None):
    """per array: order-free hash of the tile set, copies, confident bp (complete and >= 80 %), totals: the function of gates_v50.py,
    plus (keep = set of array ids) the tiles of those arrays as tuples, for the comparison on a common interval"""
    H = collections.defaultdict(int); N = collections.Counter(); CB = collections.Counter(); tot = collections.Counter(); T = collections.defaultdict(list)
    with open(p, newline='', encoding='utf-8') as fh:
        it = csv.reader(fh, delimiter='\t'); h = next(it); ix = [h.index(c) for c in TILE]
        ia, ii, il, ik = (h.index(c) for c in ('array_id', 'best_alignment_identity', 'observed_length_bp', 'complete_or_truncated'))
        for r in it:
            a = r[ia]; k = '\t'.join(r[i] for i in ix)
            H[a] = (H[a] + int.from_bytes(hashlib.blake2b(k.encode(), digest_size=8).digest(), 'little')) & 0xFFFFFFFFFFFFFFFF
            N[a] += 1; tot['copies'] += 1
            if keep and a in keep: T[a].append(tuple(r[i] for i in ix))
            try: v = float(r[ii]); L = int(r[il])
            except ValueError: continue
            if v >= 80 and r[ik] == 'complete': tot['conf'] += 1; tot['conf_bp'] += L; CB[a] += L
    return H, N, CB, tot, T


def red_sig(p):
    s = collections.defaultdict(list); c = collections.Counter()
    if os.path.exists(p):
        for r in rd(p):
            c[r['decision']] += 1; s[r['array_id']].append((r['parent_class'], r['decision'], r['n_subunits'], r.get('subunit_bp', '')))
    return {a: tuple(sorted(v)) for a, v in s.items()}, c


# ------------------------------------------------------------------------------------------------------------ masked intervals
def load_mask(paths):
    """BED files -> {chrom: [(start, end, name), ...]} merged over the files (0-based half-open)"""
    raw = collections.defaultdict(list)
    for p in paths:
        if not p or not os.path.isfile(p): continue
        for l in open(p, encoding='utf-8'):
            if l.startswith(('#', 'track', 'browser')) or not l.strip(): continue
            f = l.rstrip('\n').split('\t'); raw[f[0]].append((int(f[1]), int(f[2]), f[3] if len(f) > 3 else os.path.basename(p)))
    out = {}
    for c, v in raw.items():
        m = []
        for s, e, n in sorted(v):
            if m and s <= m[-1][1]: m[-1] = (m[-1][0], max(m[-1][1], e), m[-1][2])
            else: m.append((s, e, n))
        out[c] = m
    return out


def masked_bp(mask, c, s, e): return sum(max(0, min(e, me) - max(s, ms)) for ms, me, _ in mask.get(c, ()))


def clip(mask, c, s, e):
    """the parts of [s, e) outside the masked intervals"""
    seg = [(s, e)]
    for ms, me, _ in mask.get(c, ()):
        nxt = []
        for a, b in seg:
            if me <= a or ms >= b: nxt.append((a, b)); continue
            if a < ms: nxt.append((a, ms))
            if me < b: nxt.append((me, b))
        seg = nxt
    return seg


def mask_relation(mask, c, s, e):
    b = masked_bp(mask, c, s, e)
    return 'outside' if b == 0 else 'inside' if b >= e - s else 'partial'


def ovl(s1, e1, s2, e2): return max(0, min(e1, e2) - max(s1, s2))


# ------------------------------------------------------------------------------------------------------------ 1 array classes
def classify(A, B, mask=None, min_rec=0.5):
    """A = 02 rows of the run, B = 02 rows of the baseline -> (rows, pairs)
    rows: one dict per array of the run, plus one per baseline array without a one-to-one counterpart (CLASS_COLS subset)
    pairs: [(run id, baseline id, class)] for unchanged and boundary_modified arrays (the arrays the checks are made on)"""
    mask = mask or {}
    a = [(r['array_id'], r['chrom'], int(r['start_0based']), int(r['end'])) for r in A]
    b = [(r['array_id'], r['chrom'], int(r['start_0based']), int(r['end'])) for r in B]
    rows = []; pairs = []
    def row(cls, of, x=None, y=None, **kw):
        d = dict.fromkeys(CLASS_COLS, ''); d.update({'class': cls, 'row_of': of})
        if x: d.update(array_id_run=x[0], chrom=x[1], start_run=x[2], end_run=x[3])
        if y: d.update(array_id_baseline=y[0], chrom=y[1], start_baseline=y[2], end_baseline=y[3], baseline_bp_in_mask=masked_bp(mask, *y[1:]), mask_relation=mask_relation(mask, *y[1:]))
        d.update(kw); rows.append(d); return d
    # identical coordinates (arrays with the same coordinates inside one table are matched in table order)
    kb = collections.defaultdict(list)
    for y in b: kb[y[1:]].append(y)
    ra, used = [], set(); exact_b = collections.defaultdict(list); exact_a = collections.defaultdict(list)
    for x in a:
        if kb.get(x[1:]):
            y = kb[x[1:]].pop(0); used.add(y[0]); pairs.append((x[0], y[0], 'unchanged')); exact_b[y[1]].append(y); exact_a[x[1]].append(x)
            row('unchanged', 'both', x, y, shift_start_bp=0, shift_end_bp=0, overlap_bp=x[3] - x[2], reciprocal_overlap='1.000', reciprocal_overlap_outside_mask='1.000')
        else: ra.append(x)
    rb = [y for y in b if y[0] not in used]
    # largest-overlap links among the non-identical arrays
    byc_a = collections.defaultdict(list); byc_b = collections.defaultdict(list)
    for x in ra: byc_a[x[1]].append(x)
    for y in rb: byc_b[y[1]].append(y)
    O = collections.defaultdict(dict)                        # ('a', id) -> {('b', id): bp}
    for c in set(byc_a) & set(byc_b):
        for x in byc_a[c]:
            for y in byc_b[c]:
                o = ovl(x[2], x[3], y[2], y[3])
                if o > 0: O[('a', x[0])][('b', y[0])] = o; O[('b', y[0])][('a', x[0])] = o
    par = {}
    def find(k):
        while par.setdefault(k, k) != k: par[k] = par[par[k]]; k = par[k]
        return k
    A_ = {x[0]: x for x in ra}; B_ = {y[0]: y for y in rb}
    for k in [('a', i) for i in A_] + [('b', i) for i in B_]:
        find(k)
        if O.get(k):
            best = sorted(O[k].items(), key=lambda t: (-t[1], t[0][1]))[0][0]; par[find(k)] = find(best)
    comp = collections.defaultdict(lambda: ([], []))
    for i in A_: comp[find(('a', i))][0].append(A_[i])
    for i in B_: comp[find(('b', i))][1].append(B_[i])
    def unchanged_overlaps(z, table):                         # an unmatched array against the exact-matched arrays of the other table
        return ','.join(w[0] for w in table.get(z[1], ()) if ovl(z[2], z[3], w[2], w[3]) > 0)
    def partners(k): return ','.join(f'{t[1]}:{bp}' for t, bp in sorted(O.get(k, {}).items(), key=lambda t: -t[1]))
    for xs, ys in sorted(comp.values(), key=lambda t: ((t[0] or t[1])[0][1], (t[0] or t[1])[0][2])):
        xs.sort(key=lambda t: t[2]); ys.sort(key=lambda t: t[2])
        if len(xs) == 1 and not ys:
            row('new', 'run', xs[0], overlaps_unchanged_array=unchanged_overlaps(xs[0], exact_b))
        elif len(ys) == 1 and not xs:
            row('removed', 'baseline', None, ys[0], overlaps_unchanged_array=unchanged_overlaps(ys[0], exact_a))
        elif len(xs) == 1 and len(ys) == 1:
            x, y = xs[0], ys[0]; o = ovl(x[2], x[3], y[2], y[3]); rec = o / max(x[3] - x[2], y[3] - y[2])
            sx, sy = clip(mask, *x[1:]), clip(mask, *y[1:]); lx, ly = sum(q - p for p, q in sx), sum(q - p for p, q in sy)
            oc = sum(ovl(p, q, u, v) for p, q in sx for u, v in sy); recc = oc / max(lx, ly) if max(lx, ly) else 0.0
            cls = 'boundary_modified' if recc >= min_rec else 'unresolved_overlap'
            row(cls, 'both', x, y, shift_start_bp=x[2] - y[2], shift_end_bp=x[3] - y[3], overlap_bp=o, reciprocal_overlap=f'{rec:.3f}', reciprocal_overlap_outside_mask=f'{recc:.3f}',
                partners=partners(('a', x[0])))
            if cls == 'boundary_modified': pairs.append((x[0], y[0], cls))
        else:
            cls = 'split' if len(ys) == 1 and len(xs) >= 2 else 'merged' if len(xs) == 1 and len(ys) >= 2 else 'unresolved_overlap'
            for x in xs: row(cls, 'run', x, None, array_id_baseline=','.join(y[0] for y in ys), partners=partners(('a', x[0])), overlap_bp=sum(O.get(('a', x[0]), {}).values()))
            for y in ys: row(cls, 'baseline', None, y, array_id_run=','.join(x[0] for x in xs), partners=partners(('b', y[0])), overlap_bp=sum(O.get(('b', y[0]), {}).values()))
    return rows, pairs


# ------------------------------------------------------------------------------------------------------------ scan-57 windows (evidence of the stream rule)
def scan_windows(path, want):
    """want = {chrom: [(s, e), ...]} -> {(chrom, s, e): {(scale, ws, we): (max_excess, best_lag)}}; one streamed pass"""
    W = collections.defaultdict(dict)
    if not want: return W
    with open(path, encoding='utf-8') as fh:
        next(fh)
        for l in fh:
            f = l.rstrip('\n').split('\t')
            if f[0] not in want: continue
            s, e = int(f[2]), int(f[3])
            for ks, ke in want[f[0]]:
                if s < ke and e > ks: W[(f[0], ks, ke)][(f[1], s, e)] = (f[5], f[6])
    return W


class Explainer:
    """the rules of section 3. rules = the names switched on; order = {chrom: index in FASTA order}; scan_run / scan_prev = scan-57
    tables of the run and of the baseline (both needed for the window evidence; without them scan57_stream_shift is not applied)"""
    def __init__(self, mask, rules=RULES, order=None, scan_run=None, scan_prev=None):
        self.mask, self.rules, self.order = mask or {}, set(rules), order or {}
        self.scan_run = scan_run if scan_run and os.path.isfile(scan_run) else None; self.scan_prev = scan_prev if scan_prev and os.path.isfile(scan_prev) else None
        self.win = {}
        idx = [(self.order[c], s) for c, v in self.mask.items() if c in self.order for s, e, n in v]
        self.first = min(idx) if idx else None               # (chromosome index, start) of the first masked base in FASTA order

    def in_zone(self, c):
        """scanned after the masked interval: the masked chromosome (its large-scale windows are all scanned after its small-scale
        ones) or a later chromosome"""
        return self.first is not None and c in self.order and self.order[c] >= self.first[0]

    def load_windows(self, intervals):
        want = collections.defaultdict(list)
        for c, s, e in set(intervals):
            if self.in_zone(c) and (c, s, e) not in self.win: want[c].append((s, e))
        if not want or not (self.scan_run and self.scan_prev): return
        wr, wp = scan_windows(self.scan_run, want), scan_windows(self.scan_prev, want)
        for c, v in want.items():
            for s, e in v:
                a, b = wr.get((c, s, e), {}), wp.get((c, s, e), {}); keys = set(a) | set(b)
                ch = [k for k in keys if a.get(k) != b.get(k)]
                self.win[(c, s, e)] = (len(keys), len(ch), sum(1 for k in ch if a.get(k, ('', ''))[1] != b.get(k, ('', ''))[1]),
                                       {a[k][1]: k for k in ch if k in a}, {b[k][1]: k for k in ch if k in b})      # n, changed, best lag changed, lag -> changed window (run / baseline)

    def locate(self, st, source_scan, intervals_base, intervals_all, other_changed='', period=None):
        """rule for a difference located on the genome -> (rule, explanation, cause, verdict). period = (baseline, run) for a
        period_mode_bp difference: the stream rule then needs the direct link (58 takes the unit of a region from the best lag of
        its maximum-excess window): the run period is the best lag of a CHANGED run window under the array and the baseline period the
        best lag of a changed baseline window"""
        if 'masked_interval' in self.rules:
            hit = [(c, s, e, n) for c, s, e in intervals_base for ms, me, n in self.mask.get(c, ()) if ovl(s, e, ms, me) > 0]
            if hit:
                c, s, e, n = hit[0]; rel = mask_relation(self.mask, c, s, e)
                return ('masked_interval', f'baseline array {c}:{s}-{e} lies {"inside" if rel == "inside" else "partly in"} the masked interval {n} '
                        f'({masked_bp(self.mask, c, s, e)} of {e - s} bp): N in this assembly version', '{data version}', 'EXPLAINED')
        if 'other_set_array_changed' in self.rules and other_changed:
            return ('other_set_array_changed', f'overlaps an array of the other set whose own change is EXPLAINED: {other_changed}', 'as for that array', 'EXPLAINED')
        if 'scan57_stream_shift' in self.rules and source_scan and intervals_all and all(self.in_zone(c) for c, s, e in intervals_all):
            ev = [self.win.get(k) for k in dict.fromkeys(intervals_all)]        # an unchanged array gives the same interval twice (run, baseline)
            if all(v is not None and v[1] > 0 for v in ev):
                n, d, dl = sum(v[0] for v in ev), sum(v[1] for v in ev), sum(v[2] for v in ev)
                if period is None:
                    return ('scan57_stream_shift', f'scan-57 windows under the array with other values than in the baseline scan: {d} of {n} ({dl} with another best lag); shuffle stream of step 57 shifted from the '
                            f'masked interval on; candidate region, unit lag or tier of 58 / 58b follow (location + changed windows: not a per-array proof of the membership change)', '{data version} through {definition}', 'EXPLAINED')
                kr = next((v[3][str(period[1])] for v in ev if str(period[1]) in v[3]), None); kb = next((v[4][str(period[0])] for v in ev if str(period[0]) in v[4]), None)
                if kr is not None and kb is not None:
                    return ('scan57_stream_shift', f'the period is the best lag of a scan-57 window whose values changed: baseline {period[0]} bp = window {kb[0]} {kb[1]}-{kb[2]} of the baseline scan, run {period[1]} bp = '
                            f'window {kr[0]} {kr[1]}-{kr[2]} of the run scan ({d} of {n} windows under the array changed; shuffle stream of step 57 shifted from the masked interval on)', '{data version} through {definition}', 'EXPLAINED')
        return ('none', 'UNEXPLAINED', 'not established', 'UNEXPLAINED')


# ------------------------------------------------------------------------------------------------------------ 2 + 3 one set
def compare_set(G, st, D, D9, mask=None, seeds=None, rerun=None, pilot_dir=None, explainer=None, min_rec=0.5, other=None, log=print):
    """the baseline comparison of one genome and set. D = step-03 folder of the run, D9 = of the baseline.
    other = (class rows of the other set) or None, for the column other_set_overlap.
    -> dict(rows, diffs, counts, checks, totals, totals_base, decisions, decisions_base, pairs)"""
    mask = mask or {}; seeds = seeds or set(); rerun = rerun or set(); ex = explainer or Explainer(mask)
    A = rd(os.path.join(D, '02_satellite_arrays.tsv')); B = rd(os.path.join(D9, '02_satellite_arrays.tsv'))
    rows, pairs = classify(A, B, mask, min_rec)
    for r in rows: r['genome'], r['set'] = G, st
    ra = {r['array_id']: r for r in A}; rb = {r['array_id']: r for r in B}
    source_scan = bool(A) and str(A[0].get('source', '')).startswith('scan57')
    byrun = {r['array_id_run']: r for r in rows if r['row_of'] in ('both', 'run')}
    # other set: overlaps with arrays of the other set that are not unchanged
    if other:
        oth = collections.defaultdict(list)
        for o in other:
            if o['class'] == 'unchanged': continue
            for s_, e_, i_ in ((o['start_run'], o['end_run'], o['array_id_run']), (o['start_baseline'], o['end_baseline'], o['array_id_baseline'])):
                if s_ != '': oth[o['chrom']].append((int(s_), int(e_), f"{i_}({o['class']};{o['verdict']})"))
        for r in rows:
            if r['class'] == 'unchanged': continue
            iv = [(int(r[a_]), int(r[b_])) for a_, b_ in (('start_run', 'end_run'), ('start_baseline', 'end_baseline')) if r[a_] != '']
            r['other_set_overlap'] = ','.join(sorted({n for s_, e_, n in oth.get(r['chrom'], ()) for p, q in iv if ovl(p, q, s_, e_) > 0}))
            r['_other_explained'] = ','.join(n for n in r['other_set_overlap'].split(',') if n.endswith(';EXPLAINED)'))
    S = {r['array_id']: r['status'] for r in rd(os.path.join(D, '03_array_status.tsv'))}; S9 = {r['array_id']: r['status'] for r in rd(os.path.join(D9, '03_array_status.tsv'))}
    sig, dc = red_sig(os.path.join(D, '03_unit_reduction.tsv')); sig9, dc9 = red_sig(os.path.join(D9, '03_unit_reduction.tsv'))
    bm = [(x, y) for x, y, c in pairs if c == 'boundary_modified']
    H, N, CB, tot, T = scan_copies(os.path.join(D, '03_monomer_copies.tsv'), keep={x for x, y in bm})
    H9, N9, CB9, tot9, T9 = scan_copies(os.path.join(D9, '03_monomer_copies.tsv'), keep={y for x, y in bm})
    diffs = []
    def diff(kind, r, detail, group=''):
        d = dict.fromkeys(DIFF_COLS, ''); d.update(genome=G, set=st, kind=kind, group=group, detail=detail)
        for k in ('array_id_run', 'array_id_baseline', 'chrom', 'start_run', 'end_run', 'start_baseline', 'end_baseline'): d[k] = r[k]
        d['_row'] = r; diffs.append(d); return d
    # --- class differences (one row per array that is not unchanged)
    for r in rows:
        if r['class'] == 'unchanged': continue
        if r['class'] == 'boundary_modified':
            det = (f"start {r['shift_start_bp']:+d} bp, end {r['shift_end_bp']:+d} bp; reciprocal overlap {r['reciprocal_overlap']} ({r['reciprocal_overlap_outside_mask']} outside the masked intervals); "
                   f"baseline bp in a masked interval {r['baseline_bp_in_mask']}")
        elif r['class'] == 'new':
            det = 'no baseline array overlaps it' + (f"; it overlaps the unchanged baseline array(s) {r['overlaps_unchanged_array']}" if r['overlaps_unchanged_array'] else '')
        elif r['class'] == 'removed':
            det = f"no run array overlaps it; masked interval: {r['mask_relation']}" + (f"; it overlaps the unchanged run array(s) {r['overlaps_unchanged_array']}" if r['overlaps_unchanged_array'] else '')
        else:
            det = f"{r['row_of']} array of a {r['class']} group; overlaps (id:bp) {r['partners']}" + (f"; reciprocal overlap {r['reciprocal_overlap']}" if r['reciprocal_overlap'] else '')
        diff('class:' + r['class'], r, det)
    # --- checks on the matched arrays
    cat = collections.Counter(); arr_rows = []; nonid = collections.Counter(); st_odd = []
    for x, y, cls in pairs:
        r = byrun[x]; fd = [f for f in INPUT_FIELDS if f in ra[x] and f in rb[y] and ra[x][f] != rb[y][f] and not (f == 'array_length_bp' and cls == 'boundary_modified')]
        for f in set(ra[x]) & set(rb[y]):
            if ra[x][f] != rb[y][f] and f not in ('array_id', 'chrom', 'start_0based', 'end'): nonid[f] += 1
        r['input_fields_differ'] = ';'.join(f'{f}:{rb[y][f]}->{ra[x][f]}' for f in fd)
        grp = 'rerun_list' if x in rerun else 'seeded' if x in seeds else 'decision_changed' if sig.get(x) != sig9.get(y) else 'strict'
        same = H.get(x) == H9.get(y) and N.get(x, 0) == N9.get(y, 0)
        r.update(group=grp, status_run=S.get(x, 'MISSING'), status_baseline=S9.get(y, 'MISSING'), identical_tiles=int(same), copies_baseline=N9.get(y, 0), copies_run=N.get(x, 0), conf_bp_baseline=CB9.get(y, 0), conf_bp_run=CB.get(x, 0))
        cat[(grp, same)] += 1; arr_rows.append((x, grp, y, cls, int(same), N9.get(y, 0), N.get(x, 0), CB9.get(y, 0), CB.get(x, 0)))
        for f in fd:
            d_ = diff('input02:' + f, r, f'{f} baseline {rb[y][f]} -> run {ra[x][f]} (step 03 reads this field)', grp)
            if f == 'period_mode_bp': d_['_period'] = (rb[y][f], ra[x][f])
        if S.get(x) != S9.get(y):
            gate = S.get(x) != 'DECOMPOSED'
            if gate: st_odd.append(x)
            diff('status' if gate else 'status_now_DECOMPOSED', r, f'status baseline {S9.get(y, "MISSING")} -> run {S.get(x, "MISSING")}' + ('' if gate else ' (the present gate accepts DECOMPOSED)'), grp)
        if not same:
            det = f'copies baseline {N9.get(y, 0)} -> run {N.get(x, 0)}; confident bp {CB9.get(y, 0)} -> {CB.get(x, 0)}'
            if cls == 'boundary_modified':
                lo, hi = max(int(r['start_run']), int(r['start_baseline'])), min(int(r['end_run']), int(r['end_baseline']))
                inside = lambda t: {q for q in t if int(q[1]) >= lo and int(q[2]) <= hi}
                tx, ty = inside(T.get(x, ())), inside(T9.get(y, ()))
                det += f'; tiles inside the common interval {lo}-{hi}: shared {len(tx & ty)}, only baseline {len(ty - tx)}, only run {len(tx - ty)}'
            if grp == 'decision_changed': det += f'; reduction rows baseline {len(sig9.get(y, ()))} ({",".join(sorted({t[1] for t in sig9.get(y, ())})) or "none"}) -> run {len(sig.get(x, ()))} ({",".join(sorted({t[1] for t in sig.get(x, ())})) or "none"})'
            diff('tiles', r, det, grp)
    # --- pilot arrays (frozen pilot: baseline ids; matched by coordinates)
    pilot = []
    if pilot_dir and os.path.isdir(pilot_dir):
        kk = collections.defaultdict(list)
        for r in A: kk[(r['chrom'], r['start_0based'], r['end'])].append(r['array_id'])
        Hp, Np, _, _, _ = scan_copies(os.path.join(pilot_dir, '03_monomer_copies.tsv')); sigp, _ = red_sig(os.path.join(pilot_dir, '03_unit_reduction.tsv'))
        for p in rd(os.path.join(pilot_dir, '02_satellite_arrays.tsv')):
            x = (kk.get((p['chrom'], p['start_0based'], p['end'])) or [None])[0]; c, s, e = p['chrom'], int(p['start_0based']), int(p['end'])
            ok = x is not None and H.get(x) == Hp.get(p['array_id']) and N.get(x) == Np.get(p['array_id']) and sig.get(x) == sigp.get(p['array_id'])
            pilot.append((p['array_id'], x or '', c, s, e, ok))
            if not ok:
                fake = dict.fromkeys(CLASS_COLS, ''); fake.update(array_id_run=x or '', array_id_baseline=p['array_id'], chrom=c, start_baseline=s, end_baseline=e, start_run=s if x else '', end_run=e if x else '')
                d = diff('pilot', fake, 'no run array at the coordinates of the pilot array' if x is None else f'copies pilot {Np.get(p["array_id"])} -> run {N.get(x)}; tiles equal {H.get(x) == Hp.get(p["array_id"])}; reduction rows equal {sig.get(x) == sigp.get(p["array_id"])}')
                d['_row'] = None
    # --- explanations
    def ivs(d, which):
        out = []
        if which in ('base', 'all') and d['start_baseline'] != '': out.append((d['chrom'], int(d['start_baseline']), int(d['end_baseline'])))
        if which in ('run', 'all') and d['start_run'] != '': out.append((d['chrom'], int(d['start_run']), int(d['end_run'])))
        return out
    if source_scan: ex.load_windows([k for d in diffs if d['kind'].startswith(('class:', 'input02:')) for k in ivs(d, 'all')])
    upstream = {}                                             # run id -> verdict tuple of its input02 difference(s)
    for d in diffs:
        r = d['_row']; oc = r.get('_other_explained', '') if r else ''
        if d['kind'].startswith('class:') or d['kind'].startswith('input02:') or d['kind'] == 'pilot':
            v = ex.locate(st, source_scan and d['kind'] != 'pilot', ivs(d, 'base'), ivs(d, 'all'), oc, d.get('_period'))
            d['rule'], d['explanation'], d['cause'], d['verdict'] = v
            if d['kind'].startswith('input02:'):
                prev = upstream.get(d['array_id_run'])
                upstream[d['array_id_run']] = v if prev is None or v[3] == 'UNEXPLAINED' else prev
    for d in diffs:
        if d['verdict']: continue
        r = d['_row']; up = upstream.get(d['array_id_run']); cls_d = next((q for q in diffs if q['_row'] is r and q['kind'].startswith('class:')), None)
        if cls_d is not None:                                # boundary_modified: the interval itself changed
            d['rule'] = 'interval_changed -> ' + cls_d['rule']; d['cause'] = cls_d['cause']; d['verdict'] = cls_d['verdict']
            d['explanation'] = 'the interval of the array changed (class boundary_modified), so the tables are not expected to be equal; the interval change: ' + cls_d['explanation']
        elif up is not None:
            d['rule'] = 'input_row_differs -> ' + up[0]; d['cause'] = up[2]; d['verdict'] = up[3]
            d['explanation'] = f"the 02 input row of step 03 differs ({r['input_fields_differ']}); the input difference: {up[1]}"
        elif d['kind'] == 'status_now_DECOMPOSED':
            d['rule'] = 'present gate rule'; d['verdict'] = 'ALLOWED_BY_GROUP'; d['cause'] = 'not examined'; d['explanation'] = 'DECOMPOSED in this run: accepted by the present gate (g03_status_vs_prev tests only arrays that are not DECOMPOSED)'
        elif d['kind'] == 'tiles' and d['group'] in ('seeded', 'decision_changed', 'rerun_list'):
            d['rule'] = 'group ' + d['group']; d['verdict'] = 'ALLOWED_BY_GROUP'; d['cause'] = '{definition} at group level; not examined array by array'
            d['explanation'] = {'seeded': 'the array has detector seed units in the seed table of this run (re-keyed by coordinates): the present gate does not require the baseline tile set',
                                'decision_changed': 'the unit-reduction rows of the array differ from the baseline: the present gate does not require the baseline tile set',
                                'rerun_list': 'the array is in the rerun list of the baseline table'}[d['group']]
        else:
            d['rule'] = 'none'; d['explanation'] = 'UNEXPLAINED'; d['cause'] = 'not established'; d['verdict'] = 'UNEXPLAINED'
    rank = {'UNEXPLAINED': 3, 'ALLOWED_BY_GROUP': 2, 'EXPLAINED': 1}
    per = collections.defaultdict(list)
    for d in diffs:
        if d['_row'] is not None: per[id(d['_row'])].append(d)
    for r in rows:
        ds = per.get(id(r), [])
        r['n_differences'] = len(ds); r['rules'] = ' | '.join(sorted({d['rule'] for d in ds})); r['verdict'] = max((d['verdict'] for d in ds), key=lambda v: rank[v]) if ds else 'NO_DIFFERENCE'
    counts = collections.Counter(r['class'] for r in rows if r['row_of'] in ('both', 'run')); counts_b = collections.Counter(r['class'] for r in rows if r['row_of'] == 'baseline')
    unexp = lambda kinds: [d for d in diffs if d['verdict'] == 'UNEXPLAINED' and d['kind'].split(':')[0] in kinds]
    checks = collections.OrderedDict()
    checks['g03_input02'] = (not unexp(('class', 'input02')), f"arrays by coordinates: {dict((c, counts[c]) for c in CLASSES if counts[c])} | baseline-side rows {dict((c, counts_b[c]) for c in CLASSES if counts_b[c])}; "
                             f"input-field differences {sum(1 for d in diffs if d['kind'].startswith('input02:'))}; UNEXPLAINED {len(unexp(('class', 'input02')))}")
    checks['g03_status_vs_prev'] = (not unexp(('status',)), f"matched arrays not DECOMPOSED with another status than the baseline: {len(st_odd)}; UNEXPLAINED {len(unexp(('status',)))}")
    strict_bad = [d for d in diffs if d['kind'] == 'tiles' and d['group'] == 'strict']
    checks['g03_confinement'] = (not unexp(('tiles',)), f"strict arrays with another tile set than the baseline: {len(strict_bad)}; all tile differences {sum(1 for d in diffs if d['kind'] == 'tiles')}; UNEXPLAINED {len(unexp(('tiles',)))}")
    if pilot_dir:
        ptxt = ', '.join(a_ + ' = ' + (x_ or 'none') + (' reproduces' if ok_ else ' DIFFERENT') for a_, x_, c_, s_, e_, ok_ in pilot) or 'pilot folder without arrays'
        checks['g03_pilot_frozen2'] = (bool(pilot) and not unexp(('pilot',)), 'pilot arrays (baseline id = run id, matched by coordinates; tiles + reduction rows): ' + ptxt)
    checks['g03_applied_le_prev'] = (dc['applied'] <= dc9['applied'], f"applied {dc['applied']} <= baseline {dc9['applied']} (a count: not keyed by array)")
    for d in diffs: d.pop('_row', None); d.pop('_period', None)
    return dict(rows=rows, diffs=diffs, counts=counts, counts_base=counts_b, checks=checks, totals=tot, totals_base=tot9, decisions=dc, decisions_base=dc9, pairs=pairs,
                tiles=cat, arrays=arr_rows, nonid_fields=nonid, pilot=pilot, n_run=len(A), n_base=len(B), id_changed=sum(1 for x, y, c in pairs if c == 'unchanged' and x != y), conf_low=[x for x, y, c in pairs if CB9.get(y, 0) > 0 and CB.get(x, 0) < 0.98 * CB9[y]])


# ------------------------------------------------------------------------------------------------------------ defaults from the config
def load_config(tree, genomes_toml, run_root):
    if tomllib is None: raise SystemExit('Python >= 3.11 (tomllib) is needed to read the config')
    with open(genomes_toml, 'rb') as fh: C = tomllib.load(fh)
    sp = os.path.join(tree, 'config', 'settings.toml'); S = {}
    if os.path.isfile(sp):
        with open(sp, 'rb') as fh: S = tomllib.load(fh)
    def exp(v): return str(v).replace('\\', '/').replace('{run}', run_root).replace('{root}', tree)
    return C, S, exp


def resolve(G, C, S, exp, run_root):
    """every path of one genome, from its [genome.<G>] table (and [paths] assembly_exclude_bed of settings.toml)"""
    g = C['genome'][G]; B = g.get('baseline', {}); prefix = g.get('prefix', 'fClaHyb_' + G); R = {}
    for st in ('sat', 'new'):
        d = os.path.join(run_root, 's03_pristine', G, SETNAME[st])
        if not os.path.isdir(d): d = os.path.join(run_root, 'out', f'{prefix}_satellites') if st == 'sat' else os.path.join(run_root, f'new03_{G}')
        pt = exp(B['prev_tree']) if B.get('prev_tree') else None
        R[st] = (d, (os.path.join(pt, 'out', f"{B.get('prev_prefix', prefix)}_satellites") if st == 'sat' else os.path.join(pt, f'new03_{G}')) if pt else None)
    R['seeds'] = exp(g['seeds']) if g.get('seeds') else None
    R['pilot'] = os.path.join(exp(B['pilot']), G) if B.get('pilot') else None
    src = exp(g.get('source_fasta') or g.get('fasta') or '')
    R['mask'] = sorted(glob.glob(os.path.join(os.path.dirname(src), 'MASK_INTERVALS*.bed'))) if src else []
    xb = S.get('paths', {}).get('assembly_exclude_bed')
    if xb: R['mask'].append(exp(xb))
    R['fai'] = next((p for p in (src + '.fai', exp(g.get('fasta', '')) + '.fai') if os.path.isfile(p)), None)
    R['scan_run'] = os.path.join(run_root, 'scan57', f'scan57_{G}_job0.tsv')
    R['scan_prev'] = exp(g['scan57_pinned']) if g.get('scan57_pinned') else (os.path.join(exp(B['old_tree']), 'scan57', f'scan57_{G}_job0.tsv') if B.get('old_tree') else None)
    R['rerun'] = exp(B['rerun_list']) if B.get('rerun_list') else None
    R['baseline'] = B
    return R


def fasta_order(fai):
    return {l.split('\t')[0]: i for i, l in enumerate(open(fai, encoding='utf-8'))} if fai and os.path.isfile(fai) else {}


def gate_setup(sc5, G, run_root, P=lambda p: p):
    """for code/gates_v50.py g03 (v2): masked intervals, FASTA order, scan tables and the explanation rules that are ON, from the
    config the gate already reads. NO key of [genome.<G>] is needed (a value change there marks every finished unit of the genome
    stale): masks = settings.toml [inputs_excluding] exclude + [paths] assembly_exclude_bed (both exist since 2026-11-29); the
    baseline scan = [inputs_excluding] scan. New, optional section [g03_classes]:
        min_reciprocal_overlap = 0.5
        explain = [{ rule = "scan57_stream_shift", reason = "...", evidence = "...", by = "author", date = "..." }]
    masked_interval and other_set_array_changed are always on (they are read from the data of the array); scan57_stream_shift is on
    only when [g03_classes] explain names it WITH a reason (an entry without rule or reason raises, as [gates] accept does)."""
    S = sc5.settings(); X = S.get('g03_classes', {}); IE = S.get('inputs_excluding', {}); g = sc5.config()['genome'][G]
    beds = [P(sc5._expand(p, G)) for p in X.get('mask_beds', IE.get('exclude', []))]
    xb = S.get('paths', {}).get('assembly_exclude_bed')
    if xb and P(sc5._expand(xb)) not in beds: beds.append(P(sc5._expand(xb)))
    fai = next((p for p in (P(sc5._expand(g[k], G)) + '.fai' for k in ('fasta', 'source_fasta') if g.get(k)) if os.path.isfile(p)), None); order = fasta_order(fai)
    mask = load_mask(beds)
    if order: mask = {c: v for c, v in mask.items() if c in order}
    rules = ['masked_interval', 'other_set_array_changed']; why = {}
    for e in X.get('explain', []):
        if not isinstance(e, dict) or e.get('rule') not in RULES or not str(e.get('reason', '')).strip():
            raise ValueError(f'settings.toml [g03_classes] explain: every entry needs a rule of {RULES} and a reason, got {e!r}')
        if G in e.get('genomes', [G]) and e['rule'] not in rules: rules.append(e['rule'])
        why[e['rule']] = '; '.join(f'{k} {e[k]}' for k in ('reason', 'evidence', 'by', 'date') if e.get(k))
    sp = X.get('scan57_prev', IE.get('scan', {}))
    scan_prev = P(sc5._expand(sp[G], G)) if isinstance(sp, dict) and sp.get(G) else None
    scan_run = P(os.path.join(run_root, 'scan57', f'scan57_{G}_job0.tsv'))
    return dict(mask=mask, order=order, rules=rules, why=why, beds=beds, fai=fai, min_rec=float(X.get('min_reciprocal_overlap', 0.5)),
                explainer=Explainer(mask, rules, order, scan_run, scan_prev), scan_run=scan_run, scan_prev=scan_prev)


def write_tsv(path, cols, rows):
    with open(path, 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(cols)
        for r in rows: w.writerow([r.get(c, '') for c in cols])


def main(argv=None):
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser(description='g03 baseline comparison by coordinates, with classes and explanations (lane L20 proposal)')
    ap.add_argument('--tree', default=TREE_DEFAULT, help='SatChain tree (read only: config)'); ap.add_argument('--genomes-toml', default=None)
    ap.add_argument('--run-root', default=os.environ.get('SATCHAIN_ROOT') or RUN_DEFAULT); ap.add_argument('--genome', nargs='*', default=None); ap.add_argument('--set', nargs='*', default=['sat', 'new'], choices=['sat', 'new'])
    ap.add_argument('--out', default=os.path.join(os.path.dirname(here), 'RESULTS')); ap.add_argument('--date', default=datetime.date.today().isoformat())
    ap.add_argument('--min-reciprocal', type=float, default=0.5); ap.add_argument('--no-rule', nargs='*', default=[], choices=RULES, help='switch an explanation rule off (its rows become UNEXPLAINED)')
    ap.add_argument('--mask-bed', nargs='*', default=None, help='masked intervals (default: MASK_INTERVALS*.bed beside source_fasta + settings.toml [paths] assembly_exclude_bed)')
    a = ap.parse_args(argv); run = a.run_root.replace('\\', '/'); tree = a.tree.replace('\\', '/')
    gt = a.genomes_toml or os.path.join(tree, 'config', 'genomes_v102.toml'); C, S, exp = load_config(tree, gt, run)
    genomes = a.genome or [g for g, v in C['genome'].items() if v.get('use', True) and v.get('baseline', {}).get('prev_tree')]
    rules = [r for r in RULES if r not in a.no_rule]; os.makedirs(a.out, exist_ok=True); out = []; alld = []; verdict = {}
    def say(s=''): print(s, flush=True); out.append(s)
    say(f'g03_classes.py {datetime.datetime.now():%Y-%m-%d %H:%M}  run {run} | config {gt}\nrules on: {", ".join(rules)} | reciprocal overlap cut {a.min_reciprocal}')
    say('PASS RULE: a set passes when no difference is UNEXPLAINED. EXPLAINED = a rule applies to the data of that array; ALLOWED_BY_GROUP = tile difference of a seeded / decision_changed array '
        '(not required to be identical by the present gate; recorded, not explained array by array). Not repeated here: the checks of g03 that use no baseline key (switches, seed md5, status complete, no floor rows, 03c).')
    for G in genomes:
        R = resolve(G, C, S, exp, run); mask = load_mask(a.mask_bed if a.mask_bed is not None else R['mask']); order = fasta_order(R['fai'])
        say(f'\n##### {G}: masked intervals ' + '; '.join(f'{c}:{s}-{e}' for c, v in mask.items() for s, e, n in v if c in order or not order) + f' | FASTA order from {R["fai"]}')
        seeds = {r['array_id'] for r in rd(R['seeds'])} if R['seeds'] and os.path.isfile(R['seeds']) else set()
        rerun = {l.strip() for l in open(R['rerun'])} if R['rerun'] and os.path.isfile(R['rerun']) else set()
        ex = Explainer({c: v for c, v in mask.items()}, rules, order, R['scan_run'], R['scan_prev'])
        if 'scan57_stream_shift' in rules and not (ex.scan_run and ex.scan_prev): say(f'   NOTE scan57_stream_shift cannot be applied: scan tables missing ({R["scan_run"]}, {R["scan_prev"]})')
        prev_rows = None; tot = collections.Counter()
        for st in [s for s in ('sat', 'new') if s in a.set]:
            D, D9 = R[st]
            if not D9: say(f'== {G} {st}: no baseline in the config: nothing compared'); continue
            res = compare_set(G, st, D, D9, mask, seeds, rerun, R['pilot'] if st == 'sat' else None, ex, a.min_reciprocal, other=prev_rows)
            if prev_rows is None: prev_rows = res['rows']
            tot.update(res['totals']); alld += res['diffs']
            write_tsv(os.path.join(a.out, f'G03_CLASSES_{G}_{st}_{a.date}.tsv'), CLASS_COLS, res['rows'])
            c, cb = res['counts'], res['counts_base']
            say(f'\n== {G} {st}: {res["n_run"]} arrays in the run, {res["n_base"]} in the baseline ({D9})')
            say('   classes (arrays of the run): ' + ', '.join(f'{k} {c[k]}' for k in CLASSES) + f' | unchanged arrays whose id changed: {res["id_changed"]}')
            say('   baseline arrays without a one-to-one counterpart: ' + (', '.join(f'{k} {cb[k]}' for k in CLASSES if cb[k]) or 'none'))
            rem = collections.Counter(r['mask_relation'] for r in res['rows'] if r['class'] == 'removed'); say(f'   removed arrays by masked interval: inside {rem["inside"]}, partial {rem["partial"]}, outside {rem["outside"]}')
            say('   02 fields that differ among matched arrays (all fields): ' + (', '.join(f'{k} {v}' for k, v in sorted(res['nonid_fields'].items())) or 'none'))
            for grp in ('strict', 'decision_changed', 'seeded', 'rerun_list'): say(f'   tiles, {grp}: identical {res["tiles"][(grp, True)]} | different {res["tiles"][(grp, False)]}')
            say(f'   totals: copies {res["totals"]["copies"]:,} (baseline {res["totals_base"]["copies"]:,}); confident bp {res["totals"]["conf_bp"]:,} ({res["totals_base"]["conf_bp"]:,}); arrays with confident bp < 0.98 x baseline {len(res["conf_low"])}')
            dv = collections.Counter((d['kind'], d['group'], d['rule'], d['verdict']) for d in res['diffs'])
            say('   differences (kind | group | rule | verdict : n)')
            for k, v in sorted(dv.items()): say(f'      {k[0]} | {k[1] or "-"} | {k[2]} | {k[3]} : {v}')
            ok = True
            for item, (good, txt) in res['checks'].items(): say(f'   {"PASS" if good else "FAIL"}  {item}  {txt}'); ok = ok and good
            un = [d for d in res['diffs'] if d['verdict'] == 'UNEXPLAINED']
            for d in un[:20]: say(f'      UNEXPLAINED {d["kind"]} {d["group"]} run {d["array_id_run"] or "-"} baseline {d["array_id_baseline"] or "-"} {d["chrom"]}:{d["start_run"] or d["start_baseline"]}-{d["end_run"] or d["end_baseline"]} {d["detail"][:160]}')
            verdict[(G, st)] = ok; say(f'   => {G} {st} under the stated pass rule: {"PASS" if ok else "FAIL"} ({len(un)} UNEXPLAINED of {len(res["diffs"])} differences)')
        B = R['baseline']
        if 'copies_old' in B and tot['copies']:
            g1 = B['copies_old'] <= tot['copies'] <= B['copies_prev']; g2 = tot['conf_bp'] >= B['confbp_old']
            say(f'   NOTE gate g03all (counts, not keyed by array; not changed by this proposal): copies of both sets {tot["copies"]:,} between {B["copies_old"]:,} and {B["copies_prev"]:,}: {"PASS" if g1 else "FAIL"}; '
                f'confident bp {tot["conf_bp"]:,} >= {B["confbp_old"]:,}: {"PASS" if g2 else "FAIL"}')
    write_tsv(os.path.join(a.out, f'G03_DIFFERENCES_{a.date}.tsv'), DIFF_COLS, alld)
    say('\n##### OVERALL: ' + '; '.join(f'{G} {st} {"PASS" if v else "FAIL"}' for (G, st), v in verdict.items()))
    vc = collections.Counter((d['genome'], d['set'], d['verdict']) for d in alld); say('differences by verdict: ' + '; '.join(f'{k[0]} {k[1]} {k[2]} {v}' for k, v in sorted(vc.items())))
    with open(os.path.join(a.out, f'G03_CLASSES_summary_{a.date}.txt'), 'w', encoding='utf-8', newline='\n') as fh: fh.write('\n'.join(out) + '\n')
    return 0 if all(verdict.values()) else 1


if __name__ == '__main__':
    sys.exit(main())
