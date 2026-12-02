#!/usr/bin/env python3
"""g03_classes.py (SatChain v5.0, gate g03 v3, 2026-12-02; lane L21): the checks of gate g03 in two groups, and the gate state.

A  STRUCTURAL VALIDATION (mandatory; a failed item = FAIL, the run stops). The run judged on its own tables, plus the reproducibility
   of step 03 where its input is the same (a property of the run, not a comparison of results):
     g03s_02_table        02 ids unique; coordinates inside the chromosome (FASTA index); array_length_bp = end - start; no array
                          overlaps a masked interval
     g03s_status_rows     every 02 array has exactly one status row and every status row an 02 array
     g03s_status_rule     each status agrees with the input row by the rules of 03_monomer_copies.py: SKIPPED_BELOW_MIN_ARRAY_BP <=>
                          length < --min-array-bp (from SWITCHES); SKIPPED_FEWER_THAN_THREE_PERIODS => min(length, 150,000) <
                          3 x period; DECOMPOSED => neither; INVALID_PERIOD_OR_INTERVAL => period <= 0
     g03s_copies          copies only for DECOMPOSED arrays and every DECOMPOSED array has copies; every tile on the chromosome of
                          its array, inside the array, inside the chromosome, outside the masked intervals; monomer_index unique
                          per array; the rows of an array contiguous; every tile class has a consensus row
     g03s_reproducible    strict arrays (no seed unit, same unit-reduction rows) whose input fields (coordinates, period_mode_bp,
                          array_length_bp: all that step 03 reads of a 02 row) equal the baseline have the baseline tile set
                          (hash + copy number, as gates_v50.scan_copies) and status. Step 03 has no random number generator.
     g03_pilot_frozen2    the frozen pilot arrays, matched by coordinates, reproduce tiles + reduction rows (a rerun control)
     (gates_v50.py)       g03_switches, g03_seed_md5, g03_status, g03_no_floor, g03_03c, g03_primitive_present: unchanged
B  REGRESSION COMPARISON with the baseline run (by COORDINATES; ids are renumbered by a masked interval). Every array gets a class:
   unchanged / boundary_modified / new / removed / split / merged / unresolved_overlap (classify(), as in v2). Every difference gets
   ONE explanation by a rule that is TESTED on the data of that array, or UNEXPLAINED:
     mask            the masked bases account for it: a removed baseline array lies inside the masked intervals, or at least half of it does and its
                     unmasked part is at most edge_bp long and touches a masked interval; a boundary_modified pair where the run array lies
                     inside the baseline array, holds no masked base, and each piece it lost is at least half masked, its unmasked part
                     at most edge_bp long and touching a masked interval. (v2 explained ANY difference of an array with 1 masked bp.)
     mask_cf         (sets with a counterfactual) the baseline arrays at the position overlap a masked interval and the hybrid
                     rerun (no stream shift) gives at that position exactly the run's arrays: the masked sequence alone gives it
     counterfactual  (sets with a counterfactual: the scan-57 new sets) the control rerun H0 (58 > 58b > 58c on the run's scan)
                     reproduces the run 02 table EXACTLY (every row, every field, ids included), and the hybrid rerun H1 (every scan
                     window the mask does not touch takes the baseline-scan row) has at the position of the difference exactly the
                     baseline arrays (every field but array_id): the difference is the shifted shuffle stream of step 57
                     {data version} through a {definition}. If H0 differs from the run table at all, the rule explains nothing.
     seeding         tile difference of an array with detector seed units in the run seed table AND a seed class (D..) in its run
                     tiles: the seed entered the result; the baseline ran without seeds {definition}. Without a D class: unexplained.
     reduction       tile difference of an array whose APPLIED unit reductions (parent classes) differ from the baseline's
                     {execution version: unit-reduction rules of step 03}. Other reduction-label changes: unexplained.
     follows         a tile / status difference of an array whose own input-field or class difference is explained, and whose
                     status agrees with its row (g03s_status_rule): the same verdict
   REMOVED from v2: scan57_stream_shift (a zone rule: location + one changed window) and other_set_array_changed (explained arrays
   outside the mask through an overlap). An entry in [g03_classes] explain raises.
   The status of EVERY run array without a one-to-one baseline array is tested (status_unmatched rows).
   Numeric bound: g03_applied_le_prev (count of applied reductions <= baseline): exceeded = a review row.
C  STATE of a set: FAIL (a structural item failed) / REVIEW_REQUIRED (structural passes; at least one UNEXPLAINED row, not accepted) /
   PASS_WITH_WARNINGS (structural passes; every difference explained by a tested rule, or the review rows accepted by digest) /
   PASS (no difference). review_digest() = sha256 of the sorted UNEXPLAINED rows: an acceptance names the digest and the row count,
   so it can never cover a row that was not in the reviewed table (gates_v50.py reads config/gate_review_accept.toml)."""
import sys, os, re, csv, json, hashlib, collections
sys.dont_write_bytecode = True
csv.field_size_limit(1 << 30)

TILE = ('chrom', 'genomic_start_0based', 'genomic_end', 'strand', 'monomer_class')     # = gates_v50.TILE
INPUT_FIELDS = ('period_mode_bp', 'array_length_bp')            # what 03_monomer_copies.py reads from a 02 row besides the coordinates
MAX_BOOT_BP = 150000                                             # 03_monomer_copies.py line 98
STATES = ('PASS', 'PASS_WITH_WARNINGS', 'REVIEW_REQUIRED', 'FAIL')
EXIT = {'PASS': 0, 'PASS_WITH_WARNINGS': 0, 'REVIEW_REQUIRED': 12, 'FAIL': 1}
CLASSES = ('unchanged', 'boundary_modified', 'new', 'removed', 'split', 'merged', 'unresolved_overlap')
RULES = ('mask', 'mask_cf', 'counterfactual', 'seeding', 'reduction', 'follows')
RETIRED_RULES = ('scan57_stream_shift', 'other_set_array_changed')
EDGE_BP = 5000
CLASS_COLS = ['genome', 'set', 'class', 'row_of', 'array_id_run', 'array_id_baseline', 'chrom', 'start_run', 'end_run', 'start_baseline', 'end_baseline',
              'shift_start_bp', 'shift_end_bp', 'overlap_bp', 'reciprocal_overlap', 'reciprocal_overlap_outside_mask', 'baseline_bp_in_mask', 'mask_relation',
              'partners', 'overlaps_unchanged_array', 'group', 'status_run', 'status_baseline', 'input_fields_differ', 'identical_tiles',
              'copies_baseline', 'copies_run', 'conf_bp_baseline', 'conf_bp_run', 'n_differences', 'rules', 'verdict']
DIFF_COLS = ['genome', 'set', 'kind', 'group', 'array_id_run', 'array_id_baseline', 'chrom', 'start_run', 'end_run', 'start_baseline', 'end_baseline',
             'detail', 'rule', 'explanation', 'cause', 'evidence', 'verdict']


# ------------------------------------------------------------------------------------------------------------ tables
def rd(p):
    with open(p, newline='', encoding='utf-8') as fh:
        return list(csv.DictReader((l for l in fh if not l.startswith('#')), delimiter='\t'))


def scan_copies(p, keep=None, arrays=None, mask=None, L=None):
    """ONE streamed pass over a copies table. Per array: order-free hash of the tile set, copies, confident bp (complete and >= 80 %),
    the set of tile classes; totals (= gates_v50.scan_copies). keep = array ids whose tiles are returned as tuples. arrays = {id: 02
    row} (+ mask, L = chromosome lengths) switches on the structural counters of g03s_copies."""
    H = collections.defaultdict(int); N = collections.Counter(); CB = collections.Counter(); tot = collections.Counter(); T = collections.defaultdict(list)
    CL = collections.defaultdict(set); bad = collections.Counter(); ex = collections.defaultdict(set); done, cur, idx = set(), None, set()
    mask = mask or {}
    def flag(k, a): bad[k] += 1; (len(ex[k]) < 5) and ex[k].add(a)
    with open(p, newline='', encoding='utf-8') as fh:
        it = csv.reader(fh, delimiter='\t'); h = next(it); ix = [h.index(c) for c in TILE]
        ia, ii, il, ik = (h.index(c) for c in ('array_id', 'best_alignment_identity', 'observed_length_bp', 'complete_or_truncated'))
        im = h.index('monomer_index') if 'monomer_index' in h else None
        ic, isx, iex, icl = ix[0], ix[1], ix[2], ix[4]
        for r in it:
            a = r[ia]; k = '\t'.join(r[i] for i in ix)
            H[a] = (H[a] + int.from_bytes(hashlib.blake2b(k.encode(), digest_size=8).digest(), 'little')) & 0xFFFFFFFFFFFFFFFF
            N[a] += 1; tot['copies'] += 1; CL[a].add(r[icl])
            if keep and a in keep: T[a].append(tuple(r[i] for i in ix))
            if arrays is not None:
                if a != cur:
                    if a in done: flag('rows_of_an_array_not_contiguous', a)
                    if cur is not None: done.add(cur)
                    cur, idx = a, set()
                if im is not None:
                    if r[im] in idx: flag('monomer_index_repeated', a)
                    idx.add(r[im])
                x = arrays.get(a)
                if x is None: flag('copies_of_an_array_not_in_02', a)
                else:
                    try: s, e = int(r[isx]), int(r[iex])
                    except ValueError: flag('tile_coordinates_not_integer', a); s = e = None
                    if s is not None:
                        if r[ic] != x['chrom']: flag('tile_on_another_chromosome', a)
                        if s < int(x['start_0based']) or e > int(x['end']): flag('tile_outside_its_array', a)
                        if L is not None and (s < 0 or e <= s or e > L.get(r[ic], -1)): flag('tile_outside_chromosome_or_empty', a)
                        if any(s < me and e > ms for ms, me, _ in mask.get(r[ic], ())): flag('tile_in_a_masked_interval', a)
            try: v = float(r[ii]); Lb = int(r[il])
            except ValueError: continue
            if v >= 80 and r[ik] == 'complete': tot['conf'] += 1; tot['conf_bp'] += Lb; CB[a] += Lb
    return dict(H=H, N=N, CB=CB, tot=tot, T=T, CL=CL, bad=bad, ex={k: sorted(v) for k, v in ex.items()})


def red_sig(p):
    s = collections.defaultdict(list); c = collections.Counter()
    if os.path.exists(p):
        for r in rd(p):
            c[r['decision']] += 1; s[r['array_id']].append((r['parent_class'], r['decision'], r['n_subunits'], r.get('subunit_bp', '')))
    return {a: tuple(sorted(v)) for a, v in s.items()}, c


def applied(sig): return {t[0] for t in sig if t[1] == 'applied'}


# ------------------------------------------------------------------------------------------------------------ masked intervals
def load_mask(paths):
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
    seg = [(s, e)] if e > s else []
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


def edge_pieces_ok(mask, c, pieces, edge_bp):
    """each given segment is at least half masked, and its unmasked pieces are at most edge_bp long and touch a masked interval"""
    ends = {x for ms, me, _ in mask.get(c, ()) for x in (ms, me)}
    for s, e in pieces:
        if e > s and 2 * masked_bp(mask, c, s, e) < e - s: return False          # a few masked bases do not account for a larger unmasked loss
        for a, b in clip(mask, c, s, e):
            if b - a > edge_bp or not (a in ends or b in ends): return False
    return True


# ------------------------------------------------------------------------------------------------------------ classes (as v2)
def classify(A, B, mask=None, min_rec=0.5):
    """A = 02 rows of the run, B = of the baseline -> (rows, pairs); pairs = [(run id, baseline id, class)] for unchanged and
    boundary_modified arrays. Each row carries _grp_run / _grp_base: the arrays of its overlap group (the footprint of a difference)."""
    mask = mask or {}
    a = [(r['array_id'], r['chrom'], int(r['start_0based']), int(r['end'])) for r in A]
    b = [(r['array_id'], r['chrom'], int(r['start_0based']), int(r['end'])) for r in B]
    rows = []; pairs = []
    def row(cls, of, x=None, y=None, gx=None, gy=None, **kw):
        d = dict.fromkeys(CLASS_COLS, ''); d.update({'class': cls, 'row_of': of})
        if x: d.update(array_id_run=x[0], chrom=x[1], start_run=x[2], end_run=x[3])
        if y: d.update(array_id_baseline=y[0], chrom=y[1], start_baseline=y[2], end_baseline=y[3], baseline_bp_in_mask=masked_bp(mask, *y[1:]), mask_relation=mask_relation(mask, *y[1:]))
        d.update(kw); d['_grp_run'] = list(gx) if gx is not None else ([x] if x else []); d['_grp_base'] = list(gy) if gy is not None else ([y] if y else [])
        rows.append(d); return d
    kb = collections.defaultdict(list)
    for y in b: kb[y[1:]].append(y)
    ra, used = [], set(); exact_b = collections.defaultdict(list); exact_a = collections.defaultdict(list)
    for x in a:
        if kb.get(x[1:]):
            y = kb[x[1:]].pop(0); used.add(y[0]); pairs.append((x[0], y[0], 'unchanged')); exact_b[y[1]].append(y); exact_a[x[1]].append(x)
            row('unchanged', 'both', x, y, shift_start_bp=0, shift_end_bp=0, overlap_bp=x[3] - x[2], reciprocal_overlap='1.000', reciprocal_overlap_outside_mask='1.000')
        else: ra.append(x)
    rb = [y for y in b if y[0] not in used]
    byc_a = collections.defaultdict(list); byc_b = collections.defaultdict(list)
    for x in ra: byc_a[x[1]].append(x)
    for y in rb: byc_b[y[1]].append(y)
    O = collections.defaultdict(dict)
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
    def unchanged_overlaps(z, table): return ','.join(w[0] for w in table.get(z[1], ()) if ovl(z[2], z[3], w[2], w[3]) > 0)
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
            for x in xs: row(cls, 'run', x, None, xs, ys, array_id_baseline=','.join(y[0] for y in ys), partners=partners(('a', x[0])), overlap_bp=sum(O.get(('a', x[0]), {}).values()))
            for y in ys: row(cls, 'baseline', None, y, xs, ys, array_id_run=','.join(x[0] for x in xs), partners=partners(('b', y[0])), overlap_bp=sum(O.get(('b', y[0]), {}).values()))
    return rows, pairs


# ------------------------------------------------------------------------------------------------------------ counterfactual
def _key(r): return tuple(sorted((k, v) for k, v in r.items() if k != 'array_id'))


def index_rows(rows):
    ix = collections.defaultdict(list)
    for r in rows: ix[r['chrom']].append(r)
    return ix


def rows_at(index, c, ivs):
    return sorted(_key(r) for r in index.get(c, ()) if any(ovl(int(r['start_0based']), int(r['end']), s, e) for s, e in ivs))


class Counterfactual:
    """H0 / H1 02 tables written by code/g03_counterfactual.py. ok = H0 equals the run 02 table exactly (rows, order, every field)."""
    def __init__(self, folder, run_rows, set_name='new', run_root=None, genome=None):
        self.folder = (folder or '').replace('\\', '/'); self.ok = False; self.why = 'no counterfactual for this set (02 rows not from scan 57)'; self.idx = {}; self.manifest = {}
        if set_name != 'new': return
        if not folder: self.why = 'no counterfactual folder configured'; return
        h0p, h1p, mp = (os.path.join(folder, f) for f in ('H0_02_new.tsv', 'H1_02_new.tsv', 'MANIFEST.json'))
        if not (os.path.isfile(h0p) and os.path.isfile(h1p)): self.why = f'counterfactual tables missing in {folder}'; return
        H0 = rd(h0p); H1 = rd(h1p)
        if os.path.isfile(mp): self.manifest = json.load(open(mp, encoding='utf-8'))
        if [tuple(sorted(r.items())) for r in H0] != [tuple(sorted(r.items())) for r in run_rows]:
            n = sum(1 for p, q in zip(H0, run_rows) if p != q) + abs(len(H0) - len(run_rows))
            self.why = f'H0 (58 > 58b > 58c rerun on the run scan) differs from the run 02 table in {n} rows: the run table is not what its scan gives; the counterfactual rule explains nothing'
            return
        M = self.manifest; rp = M.get('replay_run') or {}; rb_ = M.get('replay_baseline')
        if rp.get('different') != 0 or not rp.get('windows'): self.why = f'scan-57 replay of the run scan missing or different ({rp}): the run scan is not shown to be what step 57 gives'; return
        if not isinstance(rb_, dict) or rb_.get('different') != 0 or not rb_.get('windows'): self.why = f'scan-57 replay of the baseline scan missing or different ({rb_})'; return
        for k, p in (('H0', h0p), ('H1', h1p)):
            if (M.get('outputs') or {}).get(k, {}).get('sha256') != hashlib.sha256(open(p, 'rb').read()).hexdigest(): self.why = f'{k} is not the file of MANIFEST.json'; return
        sc_ = os.path.join(run_root, 'scan57', f'scan57_{genome}_job0.tsv') if run_root else None
        if sc_ and (hashlib.sha256(open(sc_, "rb").read()).hexdigest() if os.path.isfile(sc_) else "missing") != (M.get('inputs') or {}).get('scan_run', {}).get('sha256'): self.why = 'the run scan changed after the counterfactual was made'; return
        self.ok = True; self.why = f'replay: {rp["windows"]} run and {rb_["windows"]} baseline scan windows recomputed, 0 different; H0 = run 02 table ({len(H0)} rows, every field, ids included); H1 {len(H1)} rows'; self.idx = index_rows(H1)

    def at(self, c, ivs): return rows_at(self.idx, c, ivs)


# ------------------------------------------------------------------------------------------------------------ one set
def status_rule(row, status, min_bp):
    """None when the status agrees with the 02 row by the rules of 03_monomer_copies.py, else the reason"""
    n = int(row['end']) - int(row['start_0based']); p = int(row['period_mode_bp']); L = int(row['array_length_bp'])
    few = p > 0 and min(n, MAX_BOOT_BP) < 3 * p
    if status == 'SKIPPED_BELOW_MIN_ARRAY_BP': return None if L < min_bp else f'length {L} >= --min-array-bp {min_bp}'
    if L < min_bp: return f'length {L} < --min-array-bp {min_bp} but status {status}'
    if status == 'INVALID_PERIOD_OR_INTERVAL': return None if (p <= 0 or n <= 0) else f'period {p} > 0'
    if status == 'SKIPPED_FEWER_THAN_THREE_PERIODS': return None if few else f'{min(n, MAX_BOOT_BP)} bp >= 3 x period {p}'
    if status == 'DECOMPOSED' and few: return f'DECOMPOSED although {min(n, MAX_BOOT_BP)} bp < 3 x period {p}'
    return None


def compare_set(G, st, D, D9, mask=None, seeds=None, pilot_dir=None, cf_dir=None, fai_len=None, min_array_bp=5000, edge_bp=EDGE_BP, min_rec=0.5, run_root=None):
    """structural validation + regression comparison of one genome and set. D = step-03 folder of the run, D9 = of the baseline (None:
    structural only). -> dict(structural, rows, diffs, checks, state, review, digest, totals, totals_base, copies_delta, ...)"""
    mask = mask or {}; seeds = seeds or set()
    A = rd(os.path.join(D, '02_satellite_arrays.tsv')); ra = {r['array_id']: r for r in A}
    Srows = rd(os.path.join(D, '03_array_status.tsv')); S = {r['array_id']: r['status'] for r in Srows}; nS = collections.Counter(r['array_id'] for r in Srows)
    sig, dc = red_sig(os.path.join(D, '03_unit_reduction.tsv'))
    B = rd(os.path.join(D9, '02_satellite_arrays.tsv')) if D9 else []; rb = {r['array_id']: r for r in B}
    rows, pairs = classify(A, B, mask, min_rec) if D9 else ([], [])
    for r in rows: r['genome'], r['set'] = G, st
    bm = [(x, y) for x, y, c in pairs if c == 'boundary_modified']
    C = scan_copies(os.path.join(D, '03_monomer_copies.tsv'), keep={x for x, y in bm}, arrays=ra, mask=mask, L=fai_len)
    H, N, CB, tot, T, CL = C['H'], C['N'], C['CB'], C['tot'], C['T'], C['CL']
    cons = collections.defaultdict(set)
    for r in rd(os.path.join(D, '03_array_consensus.tsv')): cons[r['array_id']].add(r['monomer_class'])
    # ================================================================ A structural
    sc = collections.OrderedDict()
    ids = [r['array_id'] for r in A]; dup = [x for x, n in collections.Counter(ids).items() if n > 1]
    outc = [r['array_id'] for r in A if fai_len is not None and (r['chrom'] not in fai_len or int(r['start_0based']) < 0 or int(r['end']) > fai_len[r['chrom']] or int(r['end']) <= int(r['start_0based']))]
    lenb = [r['array_id'] for r in A if int(r['array_length_bp']) != int(r['end']) - int(r['start_0based'])]
    inm = [r['array_id'] for r in A if masked_bp(mask, r['chrom'], int(r['start_0based']), int(r['end']))]
    sc['g03s_02_table'] = (not (dup or outc or lenb or inm) and fai_len is not None, f'{len(A)} arrays: duplicated ids {len(dup)} {dup[:5]}; outside the chromosome ' + (f'{len(outc)} {outc[:5]}' if fai_len is not None else 'NOT TESTED: no FASTA index')
                           + f'; array_length_bp != end - start {len(lenb)} {lenb[:5]}; overlapping a masked interval {len(inm)} {inm[:5]}')
    nost = [x for x in ids if x not in S]; multi = [x for x, n in nS.items() if n > 1]; orphan = [x for x in S if x not in ra]
    sc['g03s_status_rows'] = (not (nost or multi or orphan), f'02 arrays without a status row {len(nost)} {nost[:5]}; with several {len(multi)} {multi[:5]}; status rows without a 02 array {len(orphan)} {orphan[:5]}')
    srule = [(x, w) for x in ids if x in S for w in [status_rule(ra[x], S[x], min_array_bp)] if w]
    sc['g03s_status_rule'] = (not srule, f'statuses that disagree with their input row (min-array-bp {min_array_bp}, 3 periods within {MAX_BOOT_BP:,} bp): {len(srule)} {srule[:4]}')
    withc_notdec = [a for a in N if S.get(a) != 'DECOMPOSED']; dec_noc = [a for a, s in S.items() if s == 'DECOMPOSED' and not N.get(a)]
    nocons = [a for a in CL if CL[a] - cons.get(a, set())]; bad = dict(C['bad'])
    sc['g03s_copies'] = (not (withc_notdec or dec_noc or nocons or bad), f'{tot["copies"]:,} copies: arrays with copies but not DECOMPOSED {len(withc_notdec)} {withc_notdec[:5]}; DECOMPOSED without copies {len(dec_noc)} {dec_noc[:5]}; '
                         f'tile classes without a consensus row {len(nocons)} {nocons[:5]}; ' + ('; '.join(f'{k} {v} {C["ex"].get(k, [])}' for k, v in sorted(bad.items())) or 'every tile on its chromosome, inside its array and the chromosome, outside the masked intervals; monomer_index unique; rows contiguous'))
    diffs = []; checks = collections.OrderedDict()
    res = dict(structural=sc, rows=rows, diffs=diffs, checks=checks, totals=tot, totals_base=collections.Counter(), decisions=dc, decisions_base=collections.Counter(), pairs=pairs,
               n_run=len(A), n_base=len(B), pilot=[], copies_delta={}, tiles=collections.Counter(), arrays=[], review=[], digest='', counts=collections.Counter(),
               counts_base=collections.Counter(), id_changed=0, conf_low=[], cf_note='no baseline')
    if not D9:
        res['state'] = 'PASS' if all(v[0] for v in sc.values()) else 'FAIL'; return res
    # ================================================================ B regression
    S9 = {r['array_id']: r['status'] for r in rd(os.path.join(D9, '03_array_status.tsv'))}
    sig9, dc9 = red_sig(os.path.join(D9, '03_unit_reduction.tsv'))
    C9 = scan_copies(os.path.join(D9, '03_monomer_copies.tsv'), keep={y for x, y in bm})
    H9, N9, CB9, tot9, T9 = C9['H'], C9['N'], C9['CB'], C9['tot'], C9['T']
    res.update(totals_base=tot9, decisions_base=dc9)
    byrun = {r['array_id_run']: r for r in rows if r['row_of'] in ('both', 'run')}
    cf = Counterfactual(cf_dir, A, st, run_root, G); idx_run, idx_base = index_rows(A), index_rows(B)
    def diff(kind, r, detail, group=''):
        d = dict.fromkeys(DIFF_COLS, ''); d.update(genome=G, set=st, kind=kind, group=group, detail=detail)
        for k in ('array_id_run', 'array_id_baseline', 'chrom', 'start_run', 'end_run', 'start_baseline', 'end_baseline'): d[k] = r[k]
        d['_row'] = r; diffs.append(d); return d
    for r in rows:
        if r['class'] == 'unchanged': continue
        if r['class'] == 'boundary_modified':
            det = f"start {r['shift_start_bp']:+d} bp, end {r['shift_end_bp']:+d} bp; reciprocal overlap {r['reciprocal_overlap']} ({r['reciprocal_overlap_outside_mask']} outside the masked intervals); baseline bp in a masked interval {r['baseline_bp_in_mask']}"
        elif r['class'] == 'new': det = 'no baseline array overlaps it' + (f"; it overlaps the unchanged baseline array(s) {r['overlaps_unchanged_array']}" if r['overlaps_unchanged_array'] else '')
        elif r['class'] == 'removed': det = f"no run array overlaps it; masked interval: {r['mask_relation']}" + (f"; it overlaps the unchanged run array(s) {r['overlaps_unchanged_array']}" if r['overlaps_unchanged_array'] else '')
        else: det = f"{r['row_of']} array of a {r['class']} group; overlaps (id:bp) {r['partners']}" + (f"; reciprocal overlap {r['reciprocal_overlap']}" if r['reciprocal_overlap'] else '')
        diff('class:' + r['class'], r, det)
        x = r['array_id_run']
        if r['class'] != 'boundary_modified' and r['row_of'] in ('run', 'both') and x in ra and S.get(x) != 'DECOMPOSED':
            diff('status_unmatched', r, f'run array without a one-to-one baseline array has status {S.get(x, "MISSING")} (input row: {ra[x]["array_length_bp"]} bp, period {ra[x]["period_mode_bp"]})')
    cat = collections.Counter(); arr_rows = []; nonrepro = []; delta = collections.Counter(); n_tested = 0
    for x, y, cls in pairs:
        r = byrun[x]; fd = [f for f in INPUT_FIELDS if ra[x].get(f) != rb[y].get(f) and not (f == 'array_length_bp' and cls == 'boundary_modified')]
        r['input_fields_differ'] = ';'.join(f'{f}:{rb[y][f]}->{ra[x][f]}' for f in fd)
        grp = 'seeded' if x in seeds else 'decision_changed' if sig.get(x) != sig9.get(y) else 'strict'
        same = H.get(x) == H9.get(y) and N.get(x, 0) == N9.get(y, 0)
        r.update(group=grp, status_run=S.get(x, 'MISSING'), status_baseline=S9.get(y, 'MISSING'), identical_tiles=int(same), copies_baseline=N9.get(y, 0), copies_run=N.get(x, 0), conf_bp_baseline=CB9.get(y, 0), conf_bp_run=CB.get(x, 0))
        cat[(grp, same)] += 1; delta[grp] += N.get(x, 0) - N9.get(y, 0)
        arr_rows.append((x, grp, y, cls, int(same), N9.get(y, 0), N.get(x, 0), CB9.get(y, 0), CB.get(x, 0)))
        if grp == 'strict' and cls == 'unchanged' and not fd:
            n_tested += 1
            if not same or S.get(x) != S9.get(y): nonrepro.append(f'{x}={y} copies {N9.get(y, 0)}->{N.get(x, 0)} status {S9.get(y)}->{S.get(x)}')
            continue                                                         # structural (g03s_reproducible), not a regression row
        for f in fd: diff('input02:' + f, r, f'{f} baseline {rb[y][f]} -> run {ra[x][f]} (step 03 reads this field)', grp)
        if S.get(x) != S9.get(y): diff('status', r, f'status baseline {S9.get(y, "MISSING")} -> run {S.get(x, "MISSING")}', grp)
        if not same:
            det = f'copies baseline {N9.get(y, 0)} -> run {N.get(x, 0)}; confident bp {CB9.get(y, 0)} -> {CB.get(x, 0)}'
            if cls == 'boundary_modified':
                lo, hi = max(int(r['start_run']), int(r['start_baseline'])), min(int(r['end_run']), int(r['end_baseline']))
                inside = lambda t: {q for q in t if int(q[1]) >= lo and int(q[2]) <= hi}
                tx, ty = inside(T.get(x, ())), inside(T9.get(y, ()))
                det += f'; tiles inside the common interval {lo}-{hi}: shared {len(tx & ty)}, only baseline {len(ty - tx)}, only run {len(tx - ty)}'
            if grp == 'seeded': det += f'; seed classes (D..) in the run tiles: {",".join(sorted(k for k in CL.get(x, ()) if k.startswith("D"))) or "none"}'
            if grp == 'decision_changed': det += f'; applied reductions baseline {sorted(applied(sig9.get(y, ())))} -> run {sorted(applied(sig.get(x, ())))}'
            diff('tiles', r, det, grp)
    delta['unmatched_run_arrays'] = sum(N.get(x, 0) for x in ra) - sum(N.get(x, 0) for x, y, c in pairs)
    delta['unmatched_baseline_arrays'] = -(sum(N9.get(y, 0) for y in rb) - sum(N9.get(y, 0) for x, y, c in pairs))
    res['copies_delta'] = dict(delta)
    sc['g03s_reproducible'] = (not nonrepro, f'strict arrays with identical input fields tested {n_tested}; with another tile set or status than the baseline: {len(nonrepro)} {nonrepro[:5]}')
    if pilot_dir and os.path.isdir(pilot_dir):
        kk = collections.defaultdict(list)
        for r in A: kk[(r['chrom'], r['start_0based'], r['end'])].append(r['array_id'])
        Cp = scan_copies(os.path.join(pilot_dir, '03_monomer_copies.tsv')); sigp, _ = red_sig(os.path.join(pilot_dir, '03_unit_reduction.tsv'))
        for p in rd(os.path.join(pilot_dir, '02_satellite_arrays.tsv')):
            x = (kk.get((p['chrom'], p['start_0based'], p['end'])) or [None])[0]
            ok = x is not None and H.get(x) == Cp['H'].get(p['array_id']) and N.get(x) == Cp['N'].get(p['array_id']) and sig.get(x) == sigp.get(p['array_id'])
            res['pilot'].append((p['array_id'], x or '', p['chrom'], int(p['start_0based']), int(p['end']), ok))
        ptxt = ', '.join(a_ + ' = ' + (x_ or 'none') + (' reproduces' if ok_ else ' DIFFERENT') for a_, x_, c_, s_, e_, ok_ in res['pilot']) or 'pilot folder without arrays'
        sc['g03_pilot_frozen2'] = (bool(res['pilot']) and all(t[5] for t in res['pilot']), 'pilot arrays (baseline id = run id, matched by coordinates; tiles + reduction rows): ' + ptxt)
    # ---------------------------------------------------------------- explanations
    def footprint(d):
        r = d['_row']; out = [(x[2], x[3]) for x in r['_grp_run']] + [(y[2], y[3]) for y in r['_grp_base']]
        for a_, b_ in (('start_run', 'end_run'), ('start_baseline', 'end_baseline')):
            if d[a_] != '' and (int(d[a_]), int(d[b_])) not in out: out.append((int(d[a_]), int(d[b_])))
        return out
    def explain_located(d):
        r = d['_row']; c = d['chrom']; fp = footprint(d); kind = d['kind']
        base_here, run_here = rows_at(idx_base, c, fp), rows_at(idx_run, c, fp)
        bmask = [y for y in r['_grp_base'] if masked_bp(mask, c, y[2], y[3])]
        span = f'{c}:{min(s for s, e in fp)}-{max(e for s, e in fp)}'
        if kind == 'class:removed':
            y = r['_grp_base'][0]
            if r['mask_relation'] == 'inside' or (r['mask_relation'] == 'partial' and edge_pieces_ok(mask, c, [(y[2], y[3])], edge_bp)):
                return ('mask', f'baseline array {c}:{y[2]}-{y[3]} lies {r["mask_relation"]} in the masked interval ({masked_bp(mask, c, y[2], y[3])} of {y[3] - y[2]} bp masked; '
                        f'an unmasked piece, if any, is <= {edge_bp} bp at the mask edge)', '{data version}', f'masked-interval BED; baseline 02 row {y[0]}')
        if kind == 'class:boundary_modified':
            x, y = r['_grp_run'][0], r['_grp_base'][0]
            if bmask and x[2] >= y[2] and x[3] <= y[3] and not masked_bp(mask, c, x[2], x[3]) and edge_pieces_ok(mask, c, [(y[2], x[2]), (x[3], y[3])], edge_bp):
                return ('mask', f'run array {x[2]}-{x[3]} = baseline array {y[2]}-{y[3]} without its {masked_bp(mask, c, y[2], y[3])} masked bp and at most {edge_bp} bp at the mask edge',
                        '{data version}', f'masked-interval BED; 02 rows {x[0]} / {y[0]}')
        if cf.ok:
            h1 = cf.at(c, fp)
            if bmask and h1 == run_here and h1 != base_here:
                return ('mask_cf', f'the hybrid rerun without the stream shift gives at {span} exactly the run arrays ({len(run_here)}); the baseline arrays there overlap the masked interval',
                        '{data version}', f'{cf.folder}/H1_02_new.tsv at {span}')
            if h1 == base_here and base_here != run_here:
                return ('counterfactual', f'H0 = run table; the hybrid rerun (no stream shift) gives at {span} exactly the baseline arrays ({len(base_here)}, every field but the id): '
                        'the shuffle stream of step 57 shifted by the masked interval', '{data version} through {definition}', f'{cf.folder}/H1_02_new.tsv at {span}')
        return None
    lead = {}
    for d in diffs:
        if d['kind'].startswith(('class:', 'input02:')):
            v = explain_located(d)
            if v: d['rule'], d['explanation'], d['cause'], d['evidence'] = v; d['verdict'] = 'EXPLAINED'
            else:
                d['rule'], d['cause'], d['evidence'], d['verdict'] = 'none', 'not established', '', 'UNEXPLAINED'
                d['explanation'] = 'no tested rule applies' + (f' ({cf.why})' if st == 'new' and not cf.ok else '')
            if id(d['_row']) not in lead or d['verdict'] == 'UNEXPLAINED': lead[id(d['_row'])] = d
    for d in diffs:
        if d['verdict']: continue
        r = d['_row']; up = lead.get(id(r)); x = d['array_id_run']
        srule = status_rule(ra[x], S.get(x, ''), min_array_bp) if x in ra else 'no run row'
        if up is not None:
            ok = up['verdict'] == 'EXPLAINED' and (d['kind'] == 'tiles' or srule is None)
            d['rule'] = 'follows ' + up['rule']; d['cause'] = up['cause']; d['evidence'] = up['evidence']; d['verdict'] = 'EXPLAINED' if ok else 'UNEXPLAINED'
            d['explanation'] = f'follows the {up["kind"]} difference of this array ({up["verdict"]})' + ('' if d['kind'] == 'tiles' else f'; status agrees with the input row: {"yes" if srule is None else srule}')
        elif d['kind'] == 'tiles' and d['group'] == 'seeded' and any(k.startswith('D') for k in CL.get(x, ())) and not any(k.startswith('D') for k in C9['CL'].get(d['array_id_baseline'], ())):
            d['rule'] = 'seeding'; d['verdict'] = 'EXPLAINED'; d['cause'] = '{definition}: the baseline ran without detector seeds'
            d['evidence'] = f'seed table of the run; run tiles of {x} carry {",".join(sorted(k for k in CL[x] if k.startswith("D")))}'
            d['explanation'] = 'detector seed units in the run seed table and a seed class (D..) in the run tiles of the array, none in the baseline tiles: the seed entered the result'
        elif d['kind'] == 'tiles' and d['group'] == 'decision_changed' and applied(sig.get(x, ())) != applied(sig9.get(d['array_id_baseline'], ())):
            d['rule'] = 'reduction'; d['verdict'] = 'EXPLAINED'; d['cause'] = '{execution version}: unit-reduction rules of step 03'; d['evidence'] = '03_unit_reduction.tsv of run and baseline'
            d['explanation'] = 'the applied unit reductions of the array differ from the baseline (an applied reduction replaces a class by its sub-unit classes)'
        else:
            d['rule'] = 'none'; d['verdict'] = 'UNEXPLAINED'; d['cause'] = 'not established'
            d['explanation'] = {'seeded': 'seeded array without a seed class (D..) in its run tiles: the seed cannot be shown to have entered the result',
                                'decision_changed': 'reduction rows differ but the applied reductions are the same: the tile difference is not accounted for'}.get(d['group'], 'no tested rule applies') \
                if d['kind'] == 'tiles' else 'status changed with the same input row' if d['kind'] == 'status' else 'no tested rule applies'
    if dc['applied'] > dc9['applied']:
        d = dict.fromkeys(DIFF_COLS, ''); d.update(genome=G, set=st, kind='bound:g03_applied_le_prev', detail=f'applied {dc["applied"]} > baseline {dc9["applied"]}', rule='none',
                                                   explanation='numeric bound of the regression group exceeded', cause='not established', verdict='UNEXPLAINED'); d['_row'] = None; diffs.append(d)
    rank = {'UNEXPLAINED': 2, 'EXPLAINED': 1}; per = collections.defaultdict(list)
    for d in diffs:
        if d.get('_row') is not None: per[id(d['_row'])].append(d)
    for r in rows:
        ds = per.get(id(r), []); r['n_differences'] = len(ds); r['rules'] = ' | '.join(sorted({d['rule'] for d in ds}))
        r['verdict'] = max((d['verdict'] for d in ds), key=lambda v: rank[v]) if ds else 'NO_DIFFERENCE'
    counts = collections.Counter(r['class'] for r in rows if r['row_of'] in ('both', 'run')); counts_b = collections.Counter(r['class'] for r in rows if r['row_of'] == 'baseline')
    unexp = lambda kinds: [d for d in diffs if d['verdict'] == 'UNEXPLAINED' and d['kind'].split(':')[0] in kinds]
    checks['g03_input02'] = (not unexp(('class', 'input02')), f"arrays by coordinates: {dict((c, counts[c]) for c in CLASSES if counts[c])} | baseline side {dict((c, counts_b[c]) for c in CLASSES if counts_b[c])}; "
                             f"input-field differences {sum(1 for d in diffs if d['kind'].startswith('input02:'))}; UNEXPLAINED {len(unexp(('class', 'input02')))}")
    checks['g03_status_vs_prev'] = (not unexp(('status', 'status_unmatched')), f"status differences (matched arrays and run arrays without a one-to-one baseline array) {sum(1 for d in diffs if d['kind'] in ('status', 'status_unmatched'))}; UNEXPLAINED {len(unexp(('status', 'status_unmatched')))}")
    checks['g03_confinement'] = (not unexp(('tiles',)), f"tile differences of matched arrays outside g03s_reproducible {sum(1 for d in diffs if d['kind'] == 'tiles')}; UNEXPLAINED {len(unexp(('tiles',)))}")
    checks['g03_applied_le_prev'] = (not unexp(('bound',)), f'applied {dc["applied"]} <= baseline {dc9["applied"]} (a count)')
    for d in diffs: d.pop('_row', None)
    for r in rows: r.pop('_grp_run', None); r.pop('_grp_base', None)
    review = [d for d in diffs if d['verdict'] == 'UNEXPLAINED']
    state = 'FAIL' if not all(v[0] for v in sc.values()) else 'REVIEW_REQUIRED' if review else 'PASS_WITH_WARNINGS' if diffs else 'PASS'
    res.update(state=state, review=review, digest=review_digest(review), counts=counts, counts_base=counts_b, tiles=cat, arrays=arr_rows, cf_note=cf.why,
               id_changed=sum(1 for x, y, c in pairs if c == 'unchanged' and x != y), conf_low=[x for x, y, c in pairs if CB9.get(y, 0) > 0 and CB.get(x, 0) < 0.98 * CB9[y]])
    return res


def review_digest(rows):
    """sha256 over the sorted UNEXPLAINED rows (kind, ids, coordinates, detail): an acceptance names this digest and the row count"""
    keys = sorted('\t'.join(str(d.get(k, '')) for k in ('genome', 'set', 'kind', 'group', 'array_id_run', 'array_id_baseline', 'chrom', 'start_run', 'end_run', 'start_baseline', 'end_baseline', 'detail')) for d in rows)
    return ('sha256:' + hashlib.sha256('\n'.join(keys).encode('utf-8')).hexdigest()) if keys else ''


def write_tsv(path, cols, rows):
    with open(path, 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(cols)
        for r in rows: w.writerow([r.get(c, '') for c in cols])


def fasta_lengths(fai):
    if not fai or not os.path.isfile(fai): return None
    return {l.split('\t')[0]: int(l.split('\t')[1]) for l in open(fai, encoding='utf-8')}


def min_array_bp_of(switches_text, default=5000):
    m = re.search(r'--min-array-bp\s+(\d+)', switches_text or '')
    return int(m.group(1)) if m else default


def gate_setup(sc5, G, run_root, P=lambda p: p):
    """for gates_v50.py g03: masked intervals ([inputs_excluding] exclude + [paths] assembly_exclude_bed, or [g03_classes] mask_beds),
    FASTA lengths, counterfactual folder ([g03_classes] counterfactual_dir, default {run}/g03cf/{g}), edge_bp. [g03_classes] explain
    is retired: an entry raises, nothing is switched on by configuration."""
    S = sc5.settings(); X = S.get('g03_classes', {}); IE = S.get('inputs_excluding', {}); g = sc5.config()['genome'][G]
    for e in X.get('explain', []) or []:
        raise ValueError(f'settings.toml [g03_classes] explain is retired in g03 v3 (rules {RETIRED_RULES} were removed; explanations are tested per array): {e!r}')
    beds = [P(sc5._expand(p, G)) for p in X.get('mask_beds', IE.get('exclude', []))]
    xb = S.get('paths', {}).get('assembly_exclude_bed')
    if xb and P(sc5._expand(xb)) not in beds: beds.append(P(sc5._expand(xb)))
    fai = next((p for p in (P(sc5._expand(g[k], G)) + '.fai' for k in ('fasta', 'source_fasta') if g.get(k)) if os.path.isfile(p)), None)
    L = fasta_lengths(fai); mask = load_mask(beds)
    if L: mask = {c: v for c, v in mask.items() if c in L}
    cfd = str(X.get('counterfactual_dir', '{run}/g03cf/{g}')).replace('{run}', run_root).replace('{g}', G)
    return dict(mask=mask, beds=beds, fai=fai, L=L, cf_dir=P(cfd), edge_bp=int(X.get('edge_bp', EDGE_BP)), min_rec=float(X.get('min_reciprocal_overlap', 0.5)))
