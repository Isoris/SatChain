#!/usr/bin/env python3
"""e_measures.py (SatChain v5.0, 2026-11-27): THE THREE E-LINE MEASUREMENTS, kept separate, each with its own evidence status
(code/evidence_status.py: observed / evidence_status / status_reason / method / method_validation). Author's rule: a negative result of
a later measurement never erases an earlier observation; a negative periodicity result never erases recurrent E elements and never
implies that no module exists.

1 E-ELEMENT RECURRENCE (method E_REC_v1 = the element call of the compound scan). observed = >= 3 homologous E copies (one element of
  <G>_elements.tsv); counted with its copies, blocks, chromosomes and variant patterns. Status: SUPPORTED when the scan called the
  element above chance (status 'element': copies above the chance threshold of base-shuffled interruptions, genome-wide or in one block)
  AND the motif's controls of that call passed in this run (<G>_controls.tsv: POS- young synthetic element recovered >= 80 % of 60 copies,
  NEG- shuffled interruptions above chance <= 5 % of their clusters; no shuffled cluster at all = 0 false calls). Otherwise the copies
  stay observed and the status is UNRESOLVED with the reason (control failed, or copies not above chance: the power of the element call
  for a family of that size is not measured). 2-copy clusters (joint-test candidates): observed = no, NOT_TESTED.
2 E-MODULE RECURRENCE (method E_MODREC_v1, NEW). A recurring (motif)n-E unit with the tract length FREE: irregular spacing, variable
  tract lengths and partial modules (missing E copies) allowed. Unit = one E family in one compound-scan block with >= 3 copies.
  Statistics on the consecutive E-to-next-E start distances (low = the E copies recur at a concentrated distance, tract length free):
  CV, and the FOLDED CV (each distance divided by round(distance / median), so a distance across a missing copy counts as one module).
  NEG- null (NULL_N draws): the same E copies (their lengths, in random order) and the same total tract bp between the first and the
  last copy, split at random among the gaps with every gap >= the scanner's minimum tract max(12, 4 x period) (E copies scattered at
  random inside the same span). P_D = 2 x min(P_CV, P_fCV), capped at 1 (Bonferroni over the two statistics). Call: P_D <= P_CUT and BH q (per genome,
  over all tested units) <= Q_CUT. Reported beside it, NOT used in the call: order adjacency O = share of consecutive copies of the family
  with no other interruption of the block between them, against the block's interruption tokens in shuffled order (ORD_N draws);
  'pure' when every interruption of the block belongs to the family (no null exists).
  Calibration (sequence level, the scanner's own tract / interruption / clustering code): POS- planted modules, 1 or 3 elements per
  module, planted copies n = 3 / 4 / 6 / 10 / 20, tract jitter 0 / +-2 / +-5 / +-10 motif units around 16 units, no loss or 25 % of the
  E copies lost (partial modules); NEG- E copies scattered at random among random inserts in a (motif)n tract; NEG- (motif)n with random
  inserts only. Power per cell = share of planted arrays whose family passes P_D <= P_CUT. method_validation = VALIDATED when the pooled
  POS- cells n 10 / 20, jitter 0-5, no loss reach MIN_POWER and the NEG- call rate is <= MAX_FALSE (evidence_status.method_validation).
  A unit that does not pass: NOT_DETECTED_WITH_VALIDATED_POWER when the power of its own conservative cell (planted n = the largest
  planted n <= its copies, jitter +-10, 25 % loss, 1 element) is >= MIN_POWER (a statement about modules of that size and jitter, never
  'no module'); else UNRESOLVED. Below 3 copies: NOT_TESTED.
3 MODULE PERIODICITY (method E_MODPER_v1 = module_test.test_unit of the E library, UNCHANGED: regular spacing, tolerance max(4 bp, 5 %)).
  Reported only for units whose module recurrence is SUPPORTED / SUPPORTED_PROVISIONAL; every other unit gets NOT_TESTED with that reason
  (its raw periodic result stays in the columns periodic_*). module_support -> SUPPORTED (VALIDATED method) / SUPPORTED_PROVISIONAL;
  module_call_not_shift_stable -> UNRESOLVED; no_module_support -> NOT_DETECTED_WITH_VALIDATED_POWER when the periodic test recovers
  >= MIN_POWER of the planted regular modules (jitter 0, no loss) of the unit's copy-number cell, else UNRESOLVED. The same planted arrays
  calibrate it (call: P_module <= 0.05 and shift-robust share >= 0.95; no BH for a single control array).

Outputs (in the E library folder, --elib): E_measures_family.tsv (one row per E element), E_measures_block.tsv (one row per block x
element with >= 2 copies), E_modrec_controls.tsv (every planted array), E_modrec_power.tsv (power per cell, both tests), and ADDED
COLUMNS (removed and rewritten on a rerun) in E_library.tsv (E_element and compound_module rows: the three statuses of the family) and
E_modules_tested.tsv (the three statuses of the unit); MANIFEST.tsv rewritten with the new md5 and the four new files.
Checkpoints (code/checkpoint.py): controls per cell, real units per genome x motif; seeds per unit from its key.
usage: e_measures.py [--genomes G ...] [--compounds DIR] [--elib DIR] [--reps 25] [--fresh]

DECISIONS EW7 / EW8 (2026-11-28), state of this file on 2026-11-29:
  The EW8 decision file says the irregular-module detector is 'not yet built'. That sentence is OUT OF DATE: measurement 2 above
  (E_MODREC_v1, 2026-11-27) IS the irregular module-recurrence test the decision asks for (tract length free, partial modules, planted
  regular and irregular POS- cells, NEG- scattered copies and random inserts), kept apart from the regular-spacing test (measurement 3,
  module_test.py unchanged). Its validation follows the per-cell rule (evidence_status.validate_cells: every reference POS- cell and every
  NEG- control type alone; author 2026-11-29). What this file does NOT measure: the recurrence of an ARRANGEMENT of several elements
  between blocks / loci / genomes (module copies compared with each other). That measurement is the compound-module conservation lane
  (code/cmc_run.py + code/module_order.py, owned by the coordinator, stages cmc_run / cmc_validate / cmc_terminal); it is not repeated here.
  ADDED columns in E_measures_block.tsv (EW7: order and variant position stay separate evidence columns, read from the calibrated
  catalogue of the block when stage e_catalogue has run, else NOT_TESTED): block_order_status, block_variant_position_status,
  block_stability_status, block_guided_status, block_class_catalogue. No status of this file reads them.
AUTHOR FOLLOW-UP 2026-11-29 (second session), added outputs in the E library folder:
  E_promoted.tsv                 the only rows a final catalogue may copy (SUPPORTED by a method VALIDATED per cell); promotion_state / promotion_reason
                                 in E_library.tsv (promotion(), promoted_rows(); gate gpromote of gates_layers.py recomputes every validation)
  E_module_axes.tsv              EW7: one row per module (block), five evidence axes apart, the rule in force recomputed, the OR rule reported
  E_axes_validation.tsv          control cells of the order axis (planted token strings)
  E_periodicity_grid.tsv, E_periodicity_validation.tsv   EW8: per-cell grid of the regular-spacing test (each null apart; two- and three-null
                                 rules) and of module recurrence. From now on a method is VALIDATED only when the sequence-level reference cells
                                 AND every cell of its stated range on the grid pass. --grid-reps 0 (no grid table): both methods are at most PROVISIONAL
                                 (round F1c, validations_in_force(); the sequence-level reading alone is written in the header text, never in force).
DRAWS (author rule 2026-11-29: no schedule above 499 draws without a stated reason). NULL_N = 2000 and ORD_N = 500 here, and NULL_N = 1000 /
  ROB_N = 200 in module_test.py, are kept, for this reason: every draw is one row of a numpy matrix (all draws of a unit in one vectorised
  call: milliseconds per unit; stage e_measures and stage e_library took minutes in the genome-wide test tree, 3.6 min for e_library), and
  the planted control tables of E_MODREC_v1 were computed with these schedules; lowering them would move every control value for no gain
  in time. The slow, python-loop schedules of the E way (order and variant tests of e_compound_scan.py) ARE capped at 499 + tail."""
import argparse, collections, json, os, random, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import sc5, layers_common as LC, evidence_status as ES, module_test as EM, checkpoint as CK, module_order as MO

M_EREC, M_MREC, M_MPER = 'E_REC_v1', 'E_MODREC_v1', 'E_MODPER_v1'
NULL_N, ORD_N, P_CUT, Q_CUT = 2000, 500, 0.01, 0.05
NS, JITTER, LOSS, NEL = (3, 4, 6, 10, 20), (0, 2, 5, 10), (0.0, 0.25), (1, 3)
T0, MOTIF = 16, 'AC'
ADDED = ['e_recurrence_status', 'e_recurrence_reason', 'module_recurrence_status', 'module_recurrence_reason', 'module_periodicity_status', 'module_periodicity_reason',
         'measures_methods', 'promotion_state', 'promotion_reason',
         'evidence_label_promoted']      # round F1e: E_library.tsv only (promoted_library_label)
NSTAT = 7      # the first NSTAT names of ADDED are copied from the family / unit row; the two promotion columns are computed (promotion())
PROMO_COLS = ['genome', 'object_type', 'object_id', 'library_id', 'motif', 'axis', 'evidence_status', 'method', 'method_key', 'method_validation', 'source_table', 'source_status_column']
SUP = ('SUPPORTED', 'SUPPORTED_PROVISIONAL')


# ------------------------------------------------------------------ the module-recurrence statistic
def cv(D):
    """coefficient of variation of the E-to-next-E distances, per row"""
    D = np.atleast_2d(np.asarray(D, float)); return D.std(axis=1) / D.mean(axis=1)


def fcv(D):
    """FOLDED coefficient of variation: each distance divided by k = round(distance / median distance) (k >= 1), so a distance that
    spans a missing copy (partial module: about 2 x) counts as a module length; then the coefficient of variation"""
    D = np.atleast_2d(np.asarray(D, float)); med = np.median(D, axis=1)[:, None]; k = np.maximum(1, np.rint(D / med)); F = D / k
    return F.std(axis=1) / F.mean(axis=1)


def modrec_test(x, L, rng, N=NULL_N, gmin=12, others=()):
    """x = sorted copy starts, L = copy lengths (same order), gmin = shortest possible gap between two interruptions (the scanner's
    minimum tract, max(12, 4 x period): two interruptions closer than that are one), others = (start, length) of the OTHER interruptions
    of the block between the first and the last copy (other elements, unclustered interruptions).
    Distances = consecutive E-to-next-E start distances. Two statistics, low = concentrated: CV (catches irregular tract lengths when
    no copy is missing) and folded CV (catches partial modules). NULL (N draws) = 'keep the E copies and the tract bp, shuffle their
    order': every interruption of the span (the copies AND the others, with their lengths) in random order, the total tract bp of the
    span split at random among the gaps with every gap >= gmin. P_D = min(P_CV, P_fCV) x 2 (Bonferroni over the two statistics), <= 1.
    Returns CV, fCV, their null medians, P_D, median distance"""
    x = np.asarray(x, np.int64); L = np.asarray(L, np.int64); n = len(x)
    oth = sorted((int(s), int(l)) for s, l in others if x[0] < int(s) < x[-1])
    items = sorted([(int(a), int(b), 1) for a, b in zip(x, L)] + [(s, l, 0) for s, l in oth])
    S = np.array([s for s, _, _ in items], float); Ln = np.array([l for _, l, _ in items], float); isF = np.array([f for _, _, f in items], bool); M = len(items)
    gaps = (S[1:] - (S[:-1] + Ln[:-1])).clip(min=0); T = float(gaps.sum()); m = float(min(gmin, gaps.min()))   # the observed minimum caps gmin
    d = np.diff(x).astype(float)
    G = m + rng.dirichlet(np.ones(M - 1), size=N) * max(0.0, T - m * (M - 1))
    order = np.argsort(rng.random((N, M)), axis=1); Lr = Ln[order]; Fr = isF[order]
    st = np.concatenate([np.zeros((N, 1)), np.cumsum(Lr[:, :-1] + G, axis=1)], axis=1)
    Dn = np.diff(st[Fr].reshape(N, n), axis=1)
    c0, f0 = float(cv(d)[0]), float(fcv(d)[0]); cn, fn = cv(Dn), fcv(Dn)
    pc = (1 + int((cn <= c0 + 1e-12).sum())) / (N + 1); pf = (1 + int((fn <= f0 + 1e-12).sum())) / (N + 1)
    return dict(CV=round(c0, 4), CV_null_median=round(float(np.median(cn)), 4), fCV=round(f0, 4), fCV_null_median=round(float(np.median(fn)), 4),
                P_CV=round(pc, 5), P_fCV=round(pf, 5), P_D=round(min(1.0, 2 * min(pc, pf)), 5), E_to_E_median_bp=float(np.median(d)))


def order_test(tokens, fam, rng, N=ORD_N):
    """share of consecutive copies of 'fam' with no other interruption between them, against the tokens in shuffled order"""
    t = np.asarray([1 if x == fam else 0 for x in tokens], np.int8); n = int(t.sum())
    if n < 2: return '', '', '', 'fewer than 2 copies among the tokens'
    if n == len(t): return 1.0, '', '', 'pure: every interruption of the block is a copy of this family (no null)'
    obs = float(((t[1:] == 1) & (t[:-1] == 1)).sum()) / (n - 1)
    N = N if len(t) <= 5000 else 200
    P = rng.permuted(np.tile(t, (N, 1)), axis=1); nul = ((P[:, 1:] == 1) & (P[:, :-1] == 1)).sum(axis=1) / (n - 1)
    return round(obs, 4), round(float(nul.mean()), 4), round((1 + int((nul >= obs - 1e-12).sum())) / (N + 1), 4), ''


# ------------------------------------------------------------------ synthetic controls through the scanner's own code
def _scanner():
    import c4_common as C4
    return C4.scanner(), C4


def _rseq(r, n): return ''.join(r.choice('ACGT') for _ in range(n))
def _mut(r, s, rate): return ''.join(r.choice('ACGT'.replace(c, '')) if r.random() < rate else c for c in s)


def _calls(S, C4, s, r):
    """scanner on one synthetic sequence -> (interruptions [(block, start, end, seq)], blocks [(start, end)])"""
    p, rots, rrots, mt = C4.motif_sets(MOTIF); POINT = max(4, p + 1)
    tr, cand, jx, bl = S['run_breaks'](s, p, rots, rrots, mt); ints = []; spans = []
    for b, (blk, bnd) in enumerate(bl):
        spans.append((blk[0][0], blk[-1][1]))
        for x, y in zip(blk, blk[1:]):
            g0, g1 = x[1], y[0]
            if g1 - g0 <= POINT or g1 - g0 > S['LONG']: continue
            st = '+' if x[2] + y[2] > 0 else '-' if x[2] + y[2] < 0 else 'mixed'; q = s[g0:g1]
            ints.append((b, g0, g1, C4.sq.rc(q) if st == '-' else q))
    return ints, spans


def _test_family(S, C4, ints, spans, r, want=None):
    """cluster the interruptions (scanner rule, >= 3 copies); take the family with most copies in one block (or the family holding most of
    the planted coordinates 'want'); run both tests on its copies in that block"""
    if len(ints) < 3: return dict(family_found='no', reason='fewer than 3 interruptions')
    fams = S['cluster']([q for _, _, _, q in ints], 3)
    if not fams: return dict(family_found='no', reason='no cluster of >= 3 copies')
    best = None
    for f in fams:
        byb = collections.Counter(ints[i][0] for i in f[1]); b, c = byb.most_common(1)[0]
        hit = sum(1 for i in f[1] if want and any(abs(ints[i][1] - w) <= 3 for w in want)) if want else c
        if best is None or (hit, c) > best[0]: best = ((hit, c), f, b)
    _, f, b = best; mem = sorted((ints[i][1], ints[i][2]) for i in f[1] if ints[i][0] == b)
    if len(mem) < 3: return dict(family_found='yes', copies=len(mem), reason='fewer than 3 copies in one block')
    x = [a for a, _ in mem]; L = [e - a for a, e in mem]; rng = np.random.default_rng(r.randrange(1 << 30))
    fset = set(f[1]); oth = [(ints[i][1], ints[i][2] - ints[i][1]) for i in range(len(ints)) if ints[i][0] == b and i not in fset]
    mr = modrec_test(x, L, rng, others=oth)
    lo, hi = spans[b]; t = EM.test_unit(np.array(x), lo, hi, len(MOTIF), rng)
    return dict(family_found='yes', copies=len(mem), CV=mr['CV'], fCV=mr['fCV'], P_D=mr['P_D'], modrec_call='yes' if mr['P_D'] <= P_CUT else 'no',
                P_periodic=round(t['P_module'], 4), periodic_robust=round(t['robust_share'], 3), periodic_call='yes' if t['P_module'] <= 0.05 and t['robust_share'] >= EM.ROB_MIN else 'no', reason='')


def pos_array(r, n, j, loss, nel):
    E = [_rseq(r, r.randint(15, 25)) for _ in range(nel)]; s = _rseq(r, 300) + MOTIF * 20; want = []
    for c in range(n):
        for k in range(nel):
            t = T0 + (r.randint(-j, j) if j else 0)
            if loss and r.random() < loss: s += MOTIF * t; continue
            if k == 0: want.append(len(s))
            s += _mut(r, E[k], 0.02) + MOTIF * t
    return s + _rseq(r, 300), want


def neg_array(r, n, kind):
    """NEG- scattered: n copies of one E + n random inserts at random places of a (motif)n tract of the POS- array's length;
    NEG- inserts: 2n random inserts only"""
    Lt = n * (2 * T0 + 20) + 200; E = _rseq(r, r.randint(15, 25)); items = []
    if kind == 'scattered': items += [_mut(r, E, 0.02) for _ in range(n)] + [_rseq(r, r.randint(10, 30)) for _ in range(n)]
    else: items += [_rseq(r, r.randint(10, 30)) for _ in range(2 * n)]
    r.shuffle(items)
    slack = max(0, Lt - 80 - 14 * len(items))                               # random places (uniform spacings), >= 14 bp of motif between two inserts
    cut = sorted(r.randrange(0, slack // 2 + 1) * 2 for _ in items); pos = [40 + c + 14 * i for i, c in enumerate(cut)]
    Lt = max(Lt, pos[-1] + 40)
    bg = MOTIF * (Lt // 2); s = _rseq(r, 300); prev = 0; want = []
    for p_, it in zip(pos, items):
        s += bg[prev:p_]
        if kind == 'scattered' and it[:5] and _close(it, E): want.append(len(s))
        s += it; prev = p_
    return s + bg[prev:] + _rseq(r, 300), want


def _close(a, b): return abs(len(a) - len(b)) <= 2 and sum(x != y for x, y in zip(a, b)) <= 0.2 * len(b)


def controls(dest, reps, fresh):
    S, C4 = _scanner()
    cells = [('POS', n, j, l, e) for e in NEL for n in NS for j in JITTER for l in LOSS] + [(k, n, '', '', '') for k in ('NEG-scattered', 'NEG-inserts') for n in NS]
    cp = CK.Checkpoint(dest, 'e_modrec_controls', dict(reps=reps, cells=cells, null=NULL_N, pcut=P_CUT, t0=T0, motif=MOTIF,
                       code={f: CK.md5_of(os.path.join(HERE, f)) for f in ('e_measures.py', 'module_test.py', 'e_compound_scan.py', 'c4_common.py', 'checkpoint.py')}), fresh=fresh)
    t0 = time.time()
    for c in cells:
        key = '|'.join(str(x) for x in c)
        if cp.done(key): continue
        rows = []
        for rep in range(reps if c[0] == 'POS' else 2 * reps):
            r = random.Random(CK.seed_of(f'{key}|{rep}'))
            s, want = pos_array(r, c[1], c[2], c[3], c[4]) if c[0] == 'POS' else neg_array(r, c[1], 'scattered' if c[0] == 'NEG-scattered' else 'inserts')
            ints, spans = _calls(S, C4, s, r); res = _test_family(S, C4, ints, spans, r, want if c[0] != 'NEG-inserts' else None)
            rows.append(dict(control=c[0], planted_copies=c[1], jitter_units=c[2], loss=c[3], elements_per_module=c[4], replicate=rep, planted_E_copies=len(want), **res))
        cp.save(key, rows); print(f'controls {key}: {len(rows)} arrays, module recurrence called {sum(1 for x in rows if x.get("modrec_call") == "yes")}, '
                                 f'periodic called {sum(1 for x in rows if x.get("periodic_call") == "yes")} ({time.time() - t0:.0f}s)', flush=True)
    rows = [x for c in cells for x in cp.get('|'.join(str(y) for y in c))]
    cp.finish(); return rows


def power_tables(rows):
    cell = collections.defaultdict(list)
    for x in rows: cell[(x['control'], x['planted_copies'], x['jitter_units'], x['loss'], x['elements_per_module'])].append(x)
    P = []
    for k, v in cell.items():
        P.append(dict(control=k[0], planted_copies=k[1], jitter_units=k[2], loss=k[3], elements_per_module=k[4], arrays=len(v), family_found=sum(1 for x in v if x.get('family_found') == 'yes'),
                      modrec_called=sum(1 for x in v if x.get('modrec_call') == 'yes'), modrec_rate=round(sum(1 for x in v if x.get('modrec_call') == 'yes') / len(v), 3),
                      periodic_called=sum(1 for x in v if x.get('periodic_call') == 'yes'), periodic_rate=round(sum(1 for x in v if x.get('periodic_call') == 'yes') / len(v), 3),
                      median_copies_found=float(np.median([x.get('copies', 0) or 0 for x in v]))))
    P.sort(key=lambda d: (d['control'], str(d['elements_per_module']), d['planted_copies'], str(d['jitter_units']), str(d['loss'])))
    pw = {(d['control'], d['planted_copies'], d['jitter_units'], d['loss'], d['elements_per_module']): d for d in P}
    pos = lambda f: [x for x in rows if x['control'] == 'POS' and f(x)]; neg = [x for x in rows if x['control'] != 'POS']
    ref_m = pos(lambda x: x['planted_copies'] in (10, 20) and x['jitter_units'] in (0, 2, 5) and x['loss'] == 0.0)
    ref_p = pos(lambda x: x['planted_copies'] in (10, 20) and x['jitter_units'] == 0 and x['loss'] == 0.0)
    cl = lambda x: f"n={x['planted_copies']} jitter={x['jitter_units']} loss={x['loss']} elements={x['elements_per_module']}"
    VC = dict(modrec=ES.validate_cells([(cl(x), x.get('modrec_call') == 'yes', 1) for x in ref_m], [(x['control'], x.get('modrec_call') == 'yes', 1) for x in neg]),
              periodic=ES.validate_cells([(cl(x), x.get('periodic_call') == 'yes', 1) for x in ref_p], [(x['control'], x.get('periodic_call') == 'yes', 1) for x in neg]))
    val = {k: v['validation'] for k, v in VC.items()}                     # per-cell rule (author, 2026-11-29): every reference cell and every NEG- control type on its own
    val['text'] = (f"{M_MREC}: POS- reference cells (n 10/20, jitter 0-5, no loss) {sum(1 for x in ref_m if x.get('modrec_call') == 'yes')}/{len(ref_m)}, NEG- {sum(1 for x in neg if x.get('modrec_call') == 'yes')}/{len(neg)} -> {val['modrec']} (per cell: {VC['modrec']['text']}); "
                   f"{M_MPER}: POS- regular cells (n 10/20, jitter 0, no loss) {sum(1 for x in ref_p if x.get('periodic_call') == 'yes')}/{len(ref_p)}, NEG- {sum(1 for x in neg if x.get('periodic_call') == 'yes')}/{len(neg)} -> {val['periodic']} (per cell: {VC['periodic']['text']})")
    return P, pw, val


def nbin(c):
    b = [n for n in NS if n <= c]
    return b[-1] if b else None


# ------------------------------------------------------------------ the real units
def e_rec(el, ctl):
    c = int(el['copies'])
    if c < 3: return 'no', 'NOT_TESTED', f'{c} copies genome-wide: below the 3-copy minimum of an element (kept: joint-test candidate)', 'PROVISIONAL'
    pos = ctl.get('POS_young_recovered_of_60', ''); ns, nsc = ctl.get('NEG_shuffled_above_chance', ''), ctl.get('NEG_shuffled_clusters', '')
    if pos == '' or ns == '' or nsc == '': val, vtxt = 'PROVISIONAL', 'motif controls absent'
    else:
        ok = int(pos) / 60 >= ES.MIN_POWER and (int(nsc) == 0 or int(ns) / int(nsc) <= ES.MAX_FALSE)
        val = 'VALIDATED' if ok else 'FAILED_VALIDATION'; vtxt = f'motif controls: POS- young {pos}/60 recovered, NEG- shuffled above chance {ns} of {nsc} clusters'
    if el['status'] == 'element':
        if val == 'VALIDATED': return 'yes', 'SUPPORTED', f'{c} copies above the chance threshold ({el["chance_threshold_copies"]}); {vtxt}', val
        return 'yes', 'UNRESOLVED', f'{c} copies above the chance threshold, but the call is not validated for this motif ({vtxt}); copies kept as observed', val
    return 'yes', 'UNRESOLVED', f'{c} copies, not above the chance threshold ({el["chance_threshold_copies"]}); power of the element call for a family of this size not measured; copies kept as observed; {vtxt}', val


def real_units(G, Cdir, Ldir, dest, fresh):
    P_ = lambda n: os.path.join(Cdir, f'{G}_{n}.tsv')
    cop = LC.rd(P_('element_copies')); ints = LC.rd(P_('interruptions')); cm = LC.rd(P_('cluster_members'))
    lab = {(r['chrom'], r['start0'], r['end']): r['element'] for r in cm}
    tok = collections.defaultdict(list)
    for r in ints: tok[(r['motif'], r['block'])].append((int(r['start0']), lab.get((r['chrom'], r['start0'], r['end']), 'u'), int(r['end']) - int(r['start0'])))
    units = collections.defaultdict(list)
    for r in cop: units[(r['motif'], r['block'], r['element'])].append(r)
    cp = CK.Checkpoint(dest, f'e_modrec_{G}', dict(genome=G, null=NULL_N, ordn=ORD_N, inputs={n: CK.md5_of(P_(n)) for n in ('element_copies', 'interruptions', 'cluster_members')},
                       code={f: CK.md5_of(os.path.join(HERE, f)) for f in ('e_measures.py', 'checkpoint.py')}), fresh=fresh)
    bym = collections.defaultdict(list)
    for k in sorted(units, key=lambda k: (k[0], int(k[1]), k[2])): bym[k[0]].append(k)
    t0 = time.time()
    for motif, ks in sorted(bym.items()):
        if cp.done(motif): continue
        rows = []
        for k in ks:
            v = sorted(units[k], key=lambda r: int(r['start0'])); x = [int(r['start0']) for r in v]; L = [int(r['end']) - int(r['start0']) for r in v]
            row = dict(motif=k[0], block=k[1], element=k[2], copies_in_block=len(v), chrom=v[0]['chrom'], first_start0=x[0], last_end=int(v[-1]['end']))
            if len(v) >= 3:
                rng = np.random.default_rng(CK.seed_of(f'{G}|{k[0]}|{k[1]}|{k[2]}'))
                tk = sorted(tok.get((k[0], k[1]), [])); oth = [(s, l) for s, lb, l in tk if lb != k[2]]
                mr = modrec_test(x, L, rng, gmin=max(12, 4 * len(k[0])), others=oth); d = np.diff(x)
                t = [lb for _, lb, _ in tk]; O, On, PO, onote = order_test(t, k[2], rng)
                row.update(mr, E_to_E_min_bp=int(d.min()), E_to_E_max_bp=int(d.max()), tract_bp_median=float(np.median(d - np.array(L[:-1]))),
                           tokens_in_block=len(t), order_adjacency=O, order_adjacency_null_mean=On, P_order=PO, order_note=onote)
            rows.append(row)
        cp.save(motif, rows); print(f'{G} ({motif})n: {len(rows)} block x element units, {sum(1 for r in rows if "P_D" in r)} tested ({time.time() - t0:.0f}s)', flush=True)
    out = [r for m in sorted(bym) for r in cp.get(m)]; cp.finish(); return out


# ------------------------------------------------------------------ EW8 (author follow-up 2026-11-29): periodicity as a MEASUREMENT, per-cell grid
# Statistic level: the planted object is the list of E start positions (no sequence, no scanner), so the grid measures the two tests
# themselves over motif length, E spacing (tract length), copy number and tract-length variation. The sequence-level controls of
# controls() (motif AC, tract 16 units, through the scanner) stay as they are.
# COST (measured 2026-11-29 on the shared machine, other workers running): one replicate = one module_test.test_unit call with the min-gap
# null (3 x 1000 draws + 200 shifts; its phase null permutes the residues in a python loop of 1000) + one modrec_test call (2000 draws)
# = 77 ms. Budget of a statistical step: under 20 min. So the DEFAULT grid is SAMPLED and says which cells it covers:
#   GRID (default)   motif 1 / 2 / 3 / 6 bp x tract 4 / 6 / 16 / 40 units x copies 3 / 6 / 10 / 20 x jitter 0 / 2 / 5 (+ 25 % loss at jitter 0 and 5)
#                    = 320 POS- + 128 NEG- cells x 20 arrays = 8,960 replicates = about 11.5 min. NOT covered: motif 4 bp, copies 4, jitter 1 and 10.
#   GRID_FULL (--grid-full)  adds them: 700 POS- + 200 NEG- cells; at 40 arrays 36,000 replicates = about 46 min (above the budget: on request only).
#   GRID_QUICK (--grid-quick, tests)  motif 2 / 6 bp x tract 4 / 16 units x copies 10 x jitter 0 / 5: 8 POS- + 8 NEG- cells.
# With 20 arrays a rate moves in steps of 0.05: a NEG- cell passes with at most 1 call of 20.
# PROPOSAL (not approved, round F1c): the three grids below (which motif lengths, tract lengths, copy numbers, jitters and loss shares are planted) and the
# default of 20 arrays per cell (--grid-reps) are choices of the coding lane, not of a decision file. They stay here (not moved to settings now).
GRID =dict(P=(1, 2, 3, 6), TRACT=(4, 6, 16, 40), N=(3, 6, 10, 20), JIT=(0, 2, 5), LOSS=(0.0, 0.25))
GRID_FULL = dict(P=(1, 2, 3, 4, 6), TRACT=(4, 6, 16, 40), N=(3, 4, 6, 10, 20), JIT=(0, 1, 2, 5, 10), LOSS=(0.0, 0.25))
GRID_QUICK = dict(P=(2, 6), TRACT=(4, 16), N=(10,), JIT=(0, 5), LOSS=(0.0,))
# PROPOSAL (not approved): the STATED RANGE of each method on the grid = its reference cells of record (controls(): planted n 10 / 20, no loss;
# periodicity jitter 0; module recurrence jitter 0-5), now asked at EVERY motif length and EVERY tract length of the grid. Other cells are REPORTED.
PER_RANGE = dict(copies_min=10, jitter=(0,), loss=(0.0,))
MREC_RANGE = dict(copies_min=10, jitter=(0, 1, 2, 5), loss=(0.0,))
GRID_NAMES = {'sampled': GRID, 'full': GRID_FULL, 'quick': GRID_QUICK}
M_MPER3 = 'E_MODPER_v1_three_nulls'      # REPORTED alternative: the same test read against the uniform, phase AND min-gap nulls (module_test.test_unit(min_gap=)); never a status of record
GRID_COLS = ['control', 'motif_bp', 'tract_units', 'tract_bp', 'planted_copies', 'jitter_units', 'loss', 'arrays', 'pass_NEG_uniform_null', 'pass_NEG_phase_null', 'pass_NEG_mingap_null',
             'periodic_called_two_nulls', 'periodic_rate_two_nulls', 'periodic_called_three_nulls', 'periodic_rate_three_nulls', 'modrec_called', 'modrec_rate',
             'in_stated_range_periodicity', 'in_stated_range_module_recurrence', 'free_tract_bp_of_NEG', 'note']


def grid_array(rng, kind, p, tract_units, n, jit, loss):
    """one planted list of E starts. POS: E copies of one length separated by tracts of (tract_units +- jit) motif units, never below the
    scanner's minimum tract max(12, 4 x period); loss = share of the inner copies removed (partial modules). NEG-mingap: the same number of E
    copies and the same total tract bp, every tract >= the minimum, the rest split at random (E copies at random places: the hard negative
    of check FE1; where the tract is AT the minimum nothing is free and the placement is forced regular). NEG-uniform: starts uniform in the
    same span (the null of record itself). -> (starts, E length, minimum tract bp, free tract bp)"""
    mint = max(12, 4 * p); Le = int(rng.integers(15, 26)); tb = max(mint, tract_units * p); free = (n - 1) * (tb - mint)
    if kind == 'POS':
        t = np.maximum(mint, (tract_units + (rng.integers(-jit, jit + 1, size=n - 1) if jit else np.zeros(n - 1, int))) * p); x = np.concatenate([[0], np.cumsum(Le + t)])
        if loss:
            keep = [0] + [i for i in range(1, n - 1) if rng.random() >= loss] + [n - 1]
            if len(keep) >= 3: x = x[keep]
    elif kind == 'NEG-mingap': x = np.concatenate([[0], np.cumsum(Le + mint + rng.dirichlet(np.ones(n - 1)) * free)])
    else: x = np.sort(rng.choice((n - 1) * (Le + tb) + 1, size=n, replace=False))
    return np.asarray(x).astype(np.int64), Le, mint, free


def grid_replicate(rng, kind, p, tract_units, n, jit, loss):
    x, Le, mint, free = grid_array(rng, kind, p, tract_units, n, jit, loss); M0 = float(np.median(np.diff(x)))
    t = EM.test_unit(x, int(x[0] - max(M0, 1)), int(x[-1] + max(M0, 1)) + 1, p, rng, min_gap=Le + mint)      # lo / hi as stage e_library sets them
    mr = modrec_test(x, [Le] * len(x), rng, gmin=mint)
    return (int(t['P_uniform'] <= EM.ALPHA), int(t['P_phase'] <= EM.ALPHA), int(t['P_mingap'] <= EM.ALPHA), int(t['P_module'] <= EM.ALPHA and t['robust_share'] >= EM.ROB_MIN),
            int(t['P_module_mingap'] <= EM.ALPHA and t['robust_share_mingap'] >= EM.ROB_MIN), int(mr['P_D'] <= P_CUT), free)


def periodicity_grid(dest, reps, which='sampled', fresh=None):
    """the grid of both tests -> (rows of E_periodicity_grid.tsv, rows of E_periodicity_validation.tsv in the cell form, seconds).
    Calls of one array: periodicity = P_module <= 0.05 and shift-robust share >= 0.95 (no BH for a single array), under the two nulls of
    record and under three nulls; module recurrence = P_D <= P_CUT. Checkpoint unit = motif length."""
    g = GRID_NAMES[which]; t0 = time.time()
    cells = {p: [('POS', p, tr, n, j, l) for tr in g['TRACT'] for n in g['N'] for j in g['JIT'] for l in g['LOSS'] if not (l and j not in (0, 5))] +
                [(k, p, tr, n, 0, 0.0) for k in ('NEG-uniform', 'NEG-mingap') for tr in g['TRACT'] for n in g['N']] for p in g['P']}
    cp = CK.Checkpoint(dest, 'e_periodicity_grid', dict(reps=reps, grid=g, null=NULL_N, pcut=P_CUT, code={f: CK.md5_of(os.path.join(HERE, f)) for f in ('e_measures.py', 'module_test.py', 'checkpoint.py')}), fresh=fresh)
    for p in g['P']:
        if cp.done(str(p)): continue
        rows = []
        for c in cells[p]:
            acc = np.zeros(6, int); free = 0
            for k in range(reps):
                r = grid_replicate(np.random.default_rng(CK.seed_of('grid|' + '|'.join(str(v) for v in c) + f'|{k}')), *c); acc += r[:6]; free = r[6]
            inP = c[0] != 'POS' or (c[3] >= PER_RANGE['copies_min'] and c[4] in PER_RANGE['jitter'] and c[5] in PER_RANGE['loss'])
            inM = c[0] != 'POS' or (c[3] >= MREC_RANGE['copies_min'] and c[4] in MREC_RANGE['jitter'] and c[5] in MREC_RANGE['loss'])
            rows.append(dict(control=c[0], motif_bp=c[1], tract_units=c[2], tract_bp=max(max(12, 4 * c[1]), c[2] * c[1]), planted_copies=c[3], jitter_units=c[4] if c[0] == 'POS' else '', loss=c[5] if c[0] == 'POS' else '', arrays=reps,
                             pass_NEG_uniform_null=int(acc[0]), pass_NEG_phase_null=int(acc[1]), pass_NEG_mingap_null=int(acc[2]), periodic_called_two_nulls=int(acc[3]), periodic_rate_two_nulls=round(acc[3] / reps, 3),
                             periodic_called_three_nulls=int(acc[4]), periodic_rate_three_nulls=round(acc[4] / reps, 3), modrec_called=int(acc[5]), modrec_rate=round(acc[5] / reps, 3),
                             in_stated_range_periodicity='yes' if inP else 'reported', in_stated_range_module_recurrence='yes' if inM else 'reported', free_tract_bp_of_NEG=free if c[0] == 'NEG-mingap' else '',
                             note='tract at the scanner minimum: placement forced regular, nothing free' if c[0] == 'NEG-mingap' and free == 0 else ''))
        cp.save(str(p), rows); print(f'periodicity grid, motif {p} bp: {len(rows)} cells x {reps} arrays ({time.time() - t0:.0f}s)', flush=True)
    R = [x for p in g['P'] for x in cp.get(str(p))]; cp.finish()
    lab = lambda r: f"motif {r['motif_bp']} bp | tract {r['tract_units']} units ({r['tract_bp']} bp) | copies {r['planted_copies']}" + (f" | jitter +-{r['jitter_units']} | loss {r['loss']}" if r['control'] == 'POS' else '')
    V = []
    for meth, col, rng_ in ((M_MPER, 'periodic_called_two_nulls', 'in_stated_range_periodicity'), (M_MPER3, 'periodic_called_three_nulls', 'in_stated_range_periodicity'), (M_MREC, 'modrec_called', 'in_stated_range_module_recurrence')):
        V += LC.cell_rows(meth, '', 'synthetic', [(('POS' if r[rng_] == 'yes' else 'REPORTED') if r['control'] == 'POS' else 'NEG', (lab(r) if r['control'] == 'POS' else f"{r['control']} | {lab(r)}"), r[col], r['arrays']) for r in R],
                          counted='planted E start positions (statistic level; e_measures.periodicity_grid)')
    return R, V, time.time() - t0


_WORST = {'VALIDATED': 0, 'PROVISIONAL': 1, 'FAILED_VALIDATION': 2}
def worst(*v): return max(v, key=lambda z: _WORST[z])


GRID_ABSENT = 'statistic-level grid not run (--grid-reps 0; E_periodicity_validation.tsv absent): the method is at most PROVISIONAL, nothing of it is promoted'
GRID_DEFAULT, GRID_DEFAULT_REPS = 'sampled', 20      # PROPOSAL (round F1e, not approved): the grid design and the arrays per cell a grid needs to VALIDATE a method (see grid_design_ok)


def grid_design_cells(which):
    """{method: {(kind, cell label)}} of grid design `which`, as periodicity_grid() writes them to E_periodicity_validation.tsv (kind POS = a planted cell of
    the stated range of the method, REPORTED = a planted cell outside it, NEG = a NEG- cell). main() checks every grid it writes against this, and gate
    gpromote uses it to see that a grid table holds the whole default design."""
    g = GRID_NAMES[which]; out = {}
    for meth, rg in ((M_MPER, PER_RANGE), (M_MPER3, PER_RANGE), (M_MREC, MREC_RANGE)):
        S_ = set()
        for p in g['P']:
            for tr in g['TRACT']:
                for n in g['N']:
                    lab = f"motif {p} bp | tract {tr} units ({max(max(12, 4 * p), tr * p)} bp) | copies {n}"
                    for k in ('NEG-uniform', 'NEG-mingap'): S_.add(('NEG', f'{k} | {lab}'))
                    for j in g['JIT']:
                        for l in g['LOSS']:
                            if l and j not in (0, 5): continue
                            S_.add(('POS' if n >= rg['copies_min'] and j in rg['jitter'] and l in rg['loss'] else 'REPORTED', f'{lab} | jitter +-{j} | loss {l}'))
        out[meth] = S_
    return out


def grid_design_ok(which, reps):
    """PROPOSAL (round F1e; review round 2, defeat D3: a grid of any size validated a method). Until the author states the ranges, a grid VALIDATES a method only
    when it is the whole default design or more (design 'sampled' or 'full') with at least GRID_DEFAULT_REPS arrays per cell. --grid-quick and fewer arrays
    per cell are test settings: the method is then at most PROVISIONAL. This is a rule of the coding lane, not an approved threshold. -> (ok, reason)"""
    if which not in ('sampled', 'full'): return False, f"grid design '{which}' is not the default design '{GRID_DEFAULT}' (or the full one): at most PROVISIONAL (PROPOSAL rule grid_design_ok)"
    if reps < GRID_DEFAULT_REPS: return False, f'{reps} arrays per cell < {GRID_DEFAULT_REPS} (GRID_DEFAULT_REPS, PROPOSAL): at most PROVISIONAL'
    return True, f"design '{which}', {reps} arrays per cell"


def validations_in_force(seq_modrec, seq_periodic, gval, design_ok=True):
    """validation IN FORCE of E_MODREC_v1 and E_MODPER_v1 (2026-11-29, round F1c; review finding AUTH.F1FU.I010 no. 1).
    seq_* = the validation on the sequence-level reference cells (controls()); gval = {(method, key): validation} of the statistic-level grid
    (LC.cells_validation of E_periodicity_validation.tsv), or None / empty when the grid was not run. A method is VALIDATED only when BOTH
    control sets validate it. WITHOUT the grid table it is at most PROVISIONAL (before: the sequence-level cells alone could validate it, so
    modules were promoted on --grid-reps 0). Gate gpromote applies the same rule to the tables it finds (gates_layers.run_methods).
    -> (module recurrence, periodicity)"""
    # round F1e (review round 2): D2 the grid validation of a method = the WORST over every method_key of its rows (a failing cell under any key blocks it; before,
    # only key '' was read); D3 design_ok = grid_design_ok(): a grid that is not the whole default design caps the method at PROVISIONAL.
    g = gval or {}
    gv = lambda meth: worst(*([v for (m, k), v in g.items() if m == meth] or ['PROVISIONAL']), *([] if design_ok else ['PROVISIONAL']))
    return worst(seq_modrec, gv(M_MREC)), worst(seq_periodic, gv(M_MPER))


def promoted_library_label(row, f, state):
    """round F1e (review round 2: e_library.py writes evidence_label compound_module from the raw module_support result of the regular-spacing test). The observed
    label stays; this is the label a catalogue or a report may show for a row of E_library.tsv: the label itself when it rests on no test (motif_tract,
    not_applicable, unresolved); compound_module only when the entry is PROMOTED and the regular-spacing result is SUPPORTED by a VALIDATED method (family row f)."""
    lab = row.get('evidence_label', '')
    if lab not in LC.PROMOTION_CHECKED_LABELS: return lab
    if f and state == 'PROMOTED' and f.get('module_periodicity_status') == 'SUPPORTED' and f.get('method_validation_module_periodicity') == 'VALIDATED': return lab
    return (f"not_promoted ({lab}: regular-spacing module test {f.get('module_periodicity_status', 'NOT_TESTED')}, method {f.get('method_validation_module_periodicity', 'PROVISIONAL')}; library entry {state})" if f
            else f'not_promoted ({lab}: no row in E_measures_family.tsv; library entry {state})')


FA_TOKENS = ('promotion_state=', 'evidence_label_promoted=')
def fasta_promotion(path, lib):
    """E_library.fa (written by e_library.py with the observed status in the header): the promotion state and the promoted label of every entry are ADDED to its
    header line (tokens promotion_state=, evidence_label_promoted=; older tokens of the same name are replaced; sequence lines untouched). -> headers changed"""
    if not os.path.exists(path): return 0
    st = {r['library_id']: r for r in lib}; out = []; n = 0
    for l in open(path, encoding='utf-8'):
        if l.startswith('>'):
            f = [x for x in l.rstrip('\n').split(' ') if not x.startswith(FA_TOKENS)]; r = st.get(f[0][1:])
            if r is not None: f += [f"promotion_state={r.get('promotion_state', '')}", 'evidence_label_promoted=' + (r.get('evidence_label_promoted', '') or '').replace(' ', '_')]; n += 1
            l = ' '.join(f) + '\n'
        out.append(l)
    with open(path, 'w', encoding='utf-8', newline='\n') as fh: fh.writelines(out)
    return n


# ------------------------------------------------------------------ EW7 (author follow-up 2026-11-29): ONE evidence table per module, five axes apart
# 'Module' = one compound-scan block (motif, block). Each axis has its own statistic, P or count, and status; none reads another.
#   1 ORDER                through module_order.order_recurrence (the one ordered-token engine) on the token string of the block. TOKENS: every short
#                          interruption of the block in genomic order = one token of kind E named by its element (cluster_members; an interruption in no
#                          cluster gets its own name, so it can match nothing); between two consecutive interruptions one token of kind tract named by the
#                          motif; consecutive tokens of one label are collapsed (MO.collapse). The tract token is the dominant label, so the order null
#                          keeps the tracts in place and permutes the interruptions among their positions (MO 'slot' null). A block with one element
#                          alternating with the tract has no other order: NOT_TESTED (uninformative), never a negative. Blocks above AXES_MAX_TOKENS: NOT_TESTED.
#                          The calibrated order test of the scan (the order_pass of the class rule) stands beside it in order_scan_*.
#   2 VARIANT POSITION     the calibrated variant-position test of the scan (catalogue): P, status; no P = NOT_TESTED (uninformative), as before.
#   3 E-ELEMENT RECURRENCE count of elements with >= 2 copies in the block, how many are SUPPORTED, largest copy number; status = best of them.
#   4 MODULE RECURRENCE    E_MODREC_v1 over the block x element units: units tested / supported, best P_D, q, CV; status = best of them.
#   5 RECONSTRUCTION RELIABILITY  sweep stability score and guided-method agreement (catalogue): one status from the two (no planted control set: never SUPPORTED).
# RULE IN FORCE (unchanged, decision EW7): CONFIRMED = order_pass AND variant_pass AND stable AND guided_agree, recomputed here from the four yes / no
# columns of this table by rule_from_axes(); it must equal the class of the catalogue (column rule_in_force_equals_catalogue; test EW7c).
# OR RULE: class_or_rule_reported = what (order_pass OR variant_pass) AND stable AND guided_agree would give. REPORTED ONLY: nothing reads it.
# Its behaviour on controls (recovery on planted POS-, false calls on NEG-) is calibration/rule_comparison.tsv (c4_calib_summary.py), copied to the header.
AXES_MAX_TOKENS = 400      # PROPOSAL: a longer token string is NOT_TESTED on the order axis (self-alignment is quadratic: about 2 s at 400 tokens with 199 order-null draws)
M_ORDER = MO.METHOD
AX_COLS = ['genome', 'motif', 'block', 'chrom', 'start0', 'end', 'in_catalogue',
           'order_tokens', 'order_labels', 'order_score', 'order_null_median', 'order_P', 'order_draws', 'order_null', 'order_block_pairs', 'order_block_labels', 'order_status', 'order_reason', 'order_method', 'order_method_validation',
           'order_scan_test', 'order_scan_P', 'order_scan_status',
           'variant_position_test', 'variant_position_P', 'variant_position_status', 'variant_position_reason',
           'e_recurrence_elements', 'e_recurrence_elements_supported', 'e_recurrence_copies_max', 'e_recurrence_status', 'e_recurrence_reason',
           'module_recurrence_units_tested', 'module_recurrence_units_supported', 'module_recurrence_best_P_D', 'module_recurrence_best_q_D', 'module_recurrence_best_CV', 'module_recurrence_status', 'module_recurrence_reason',
           'reconstruction_stability_score', 'reconstruction_guided_boundary_recall', 'reconstruction_guided_boundary_precision', 'reconstruction_guided_element_recall', 'reconstruction_reliability_status', 'reconstruction_reliability_reason',
           'order_pass', 'variant_pass', 'stable', 'guided_agree', 'module_source', 'junction_boundaries', 'class_catalogue', 'class_rule_in_force', 'rule_in_force_equals_catalogue', 'class_or_rule_reported', 'or_rule_would_change_class', 'promoted_class']


def block_tokens(ints, motif):
    """ints = [(start0, end, element name or '')] of ONE block -> collapsed MO tokens (see the header: E tokens with tract tokens between them)"""
    toks = []; prev = None
    for s_, e_, lab in sorted(ints):
        if prev is not None and s_ > prev: toks.append(MO.Token('tract', motif, '', prev, s_, '', '', 1))
        toks.append(MO.Token('E', lab or f'unclustered@{s_}', '', s_, e_, '', '', 1)); prev = e_
    return MO.collapse(toks)


def order_axis(x, rng, validation, max_tokens=AXES_MAX_TOKENS):
    """order axis of one token string x (labels) -> dict of the order_* columns of AX_COLS"""
    n = len(x); base = dict(order_tokens=n, order_labels=len(set(x)), order_score='', order_null_median='', order_P='', order_draws=0, order_null='', order_block_pairs='', order_block_labels='', order_method=M_ORDER, order_method_validation=validation)
    if n > max_tokens: return dict(base, order_status='NOT_TESTED', order_reason=f'{n} tokens > {max_tokens} (AXES_MAX_TOKENS, PROPOSAL): outside the range of the order axis')
    r = MO.order_recurrence(x, rng)
    base.update(order_score=r['score'], order_null_median=r['null_median'], order_P=round(r['p'], 5) if r['p'] != '' else '', order_draws=r['n_draws'], order_null=r['null'], order_block_pairs=r['n_pairs'], order_block_labels=r['n_pair_labels'])
    if not r['tested']: return dict(base, order_status='NOT_TESTED', order_reason=r['reason'] + (' (UNINFORMATIVE for order, not a negative)' if r['null_degenerate'] == 1 else ''))
    return dict(base, order_status=ES.status(True, r['passed'], validation, None), order_reason=('repeated block of tokens in the same order: ' + MO.CRITERION) if r['passed'] else r['reason'] + '; power of the order axis in this cell not measured')


def order_controls(reps, quick=False, seed=1):
    """planted token strings of module_order.control_records (POS- copied module order; NEG- same composition in random order; NEG- one family
    inserted independently) -> validation cells of the order axis in the cell form. POS- cells of the design range of module_order.DESIGN
    count; the others are REPORTED."""
    acc = collections.OrderedDict()
    for r in MO.control_records(reps=reps, quick=quick, seed=seed):
        kind = 'NEG' if r['role'] == 'NEG' else 'POS' if r['design'] else 'REPORTED'; cell = r['case'] if kind == 'NEG' else f"{r['cell'][0]} block copies | {r['cell'][4]}"
        a = acc.setdefault((kind, cell), [0, 0]); a[0] += r['call'][MO.METHOD]; a[1] += 1
    return LC.cell_rows(M_ORDER, '', 'synthetic', [(k, c, v[0], v[1]) for (k, c), v in acc.items()], counted='planted token strings (module_order.control_records)')


def rule_from_axes(r):
    """the class rule IN FORCE (c4_catalogue.py, unchanged) recomputed from the yes / no columns of one row, and the OR variant (reported only).
    -> (class of the rule in force, class the OR rule would give)"""
    yn = lambda c: r.get(c) == 'yes'; op, vp, sb, ga = yn('order_pass'), yn('variant_pass'), yn('stable'), yn('guided_agree')
    jmod = r.get('module_source') == 'junction' and int(r.get('junction_boundaries') or 0) >= 2 and sb and ga
    low = 'CANDIDATE' if op or vp or jmod else 'UNRESOLVED'
    return ('CONFIRMED' if op and vp and sb and ga else low), ('CONFIRMED' if (op or vp) and sb and ga else low)


def reliability(ss, sg):
    S = (ss or 'NOT_TESTED', sg or 'NOT_TESTED')
    if S == ('NOT_TESTED', 'NOT_TESTED'): return 'NOT_TESTED'
    if 'UNRESOLVED' in S or 'NOT_DETECTED_WITH_VALIDATED_POWER' in S: return 'UNRESOLVED'
    return 'SUPPORTED' if S == ('SUPPORTED', 'SUPPORTED') else 'SUPPORTED_PROVISIONAL'


def axes_rows(G, CATG, U, ORD, cmp_):
    """rows of E_module_axes.tsv for genome G. CATG = {(motif, block): catalogue row}; U = block x element units of E_measures_block.tsv;
    ORD = {(motif, block): order_axis dict}; cmp_ = {(motif, block): compounds row}"""
    byb = collections.defaultdict(list)
    for u in U: byb[(u['motif'], str(u['block']))].append(u)
    out = []
    for k in sorted(set(byb) | set(CATG) | set(ORD), key=lambda k: (k[0], int(k[1]))):
        ca = CATG.get(k) or {}; us = byb.get(k, []); b = cmp_.get(k, {})
        why = dict(x.split(': ', 1) for x in (ca.get('axis_status_reasons') or '').split(' | ') if ': ' in x)
        row = dict(genome=G, motif=k[0], block=k[1], chrom=ca.get('chrom') or b.get('chrom', ''), start0=ca.get('start0') or b.get('start0', ''), end=ca.get('end') or b.get('end', ''), in_catalogue='yes' if ca else 'no')
        row.update(ORD.get(k) or dict(order_tokens=0, order_labels=0, order_draws=0, order_status='NOT_TESTED', order_reason='no short interruption in this block', order_method=M_ORDER, order_method_validation=''))
        notin = 'block not in the calibrated catalogue (stage e_catalogue not run, or the block is not of class compound)'
        row.update(order_scan_test=ca.get('order_test', ''), order_scan_P=ca.get('P_order', ''), order_scan_status=ca.get('order_status') or 'NOT_TESTED',
                   variant_position_test=ca.get('variant_test', ''), variant_position_P=ca.get('P_variant', ''), variant_position_status=ca.get('variant_position_status') or 'NOT_TESTED', variant_position_reason=why.get('variant_position', notin))
        sup = [u for u in us if u.get('e_recurrence_status') == 'SUPPORTED']
        row.update(e_recurrence_elements=len(us), e_recurrence_elements_supported=len(sup), e_recurrence_copies_max=max((int(u['copies_in_block']) for u in us), default=0),
                   e_recurrence_status=best_status({u.get('e_recurrence_status', 'NOT_TESTED') for u in us}) if us else 'NOT_TESTED',
                   e_recurrence_reason=f'{len(sup)} of {len(us)} elements with >= 2 copies in the block are SUPPORTED genome-wide' if us else 'no element with >= 2 copies in this block')
        T = [u for u in us if u.get('module_recurrence_status', 'NOT_TESTED') != 'NOT_TESTED']; bu = min(T, key=lambda u: (float(u['P_D']), -int(u['copies_in_block']))) if T else None
        row.update(module_recurrence_units_tested=len(T), module_recurrence_units_supported=sum(1 for u in T if u['module_recurrence_status'] in SUP), module_recurrence_best_P_D=bu['P_D'] if bu else '', module_recurrence_best_q_D=bu.get('q_D', '') if bu else '',
                   module_recurrence_best_CV=bu['CV'] if bu else '', module_recurrence_status=best_status({u['module_recurrence_status'] for u in T}) if T else 'NOT_TESTED',
                   module_recurrence_reason=(f"best unit {bu['element']} ({bu['copies_in_block']} copies)" if bu else 'no unit with >= 3 copies in this block'))
        ss, sg = ca.get('stability_status') or 'NOT_TESTED', ca.get('guided_status') or 'NOT_TESTED'
        row.update(reconstruction_stability_score=ca.get('stability_score', ''), reconstruction_guided_boundary_recall=ca.get('guided_boundary_recall', ''), reconstruction_guided_boundary_precision=ca.get('guided_boundary_precision', ''),
                   reconstruction_guided_element_recall=ca.get('guided_element_recall', ''), reconstruction_reliability_status=reliability(ss, sg),
                   reconstruction_reliability_reason=(f"stability {ss}: {why.get('stability', '')} | guided {sg}: {why.get('guided', '')}" if ca else notin))
        row.update(order_pass=ca.get('order_pass', ''), variant_pass=ca.get('variant_pass', ''), stable=ca.get('stable', ''), guided_agree=ca.get('guided_agree', ''), module_source=ca.get('module_source', ''),
                   junction_boundaries=len([x for x in (ca.get('module_boundaries') or '').split(' / ') if x.strip()]) if ca.get('module_source') == 'junction' else 0, class_catalogue=ca.get('class', ''), promoted_class=ca.get('promoted_class', ''))
        if ca:
            cls, orc = rule_from_axes(row); row.update(class_rule_in_force=cls, rule_in_force_equals_catalogue='yes' if cls == ca.get('class') else 'NO', class_or_rule_reported=orc, or_rule_would_change_class='yes' if orc != cls else 'no')
        else: row.update(class_rule_in_force='', rule_in_force_equals_catalogue='', class_or_rule_reported='', or_rule_would_change_class='')
        out.append(row)
    return out


def order_of_blocks(G, Cdir, dest, validation, fresh):
    """order axis of every block of genome G that holds a short interruption -> {(motif, block): order_axis dict}. Checkpoint unit = motif; seed per block from its key."""
    P_ = lambda n: os.path.join(Cdir, f'{G}_{n}.tsv'); lab = {(r['chrom'], r['start0'], r['end']): r['element'] for r in LC.rd(P_('cluster_members'))}
    by = collections.defaultdict(lambda: collections.defaultdict(list))
    for r in LC.rd(P_('interruptions')): by[r['motif']][r['block']].append((int(r['start0']), int(r['end']), lab.get((r['chrom'], r['start0'], r['end']), '')))
    cp = CK.Checkpoint(dest, f'e_order_axis_{G}', dict(genome=G, validation=validation, th=MO.TH, cap=AXES_MAX_TOKENS, inputs={n: CK.md5_of(P_(n)) for n in ('interruptions', 'cluster_members')},
                       code={f: CK.md5_of(os.path.join(HERE, f)) for f in ('e_measures.py', 'module_order.py', 'checkpoint.py')}), fresh=fresh)
    t0 = time.time()
    for motif in sorted(by):
        if cp.done(motif): continue
        rows = [dict(order_axis([MO.label(t) for t in block_tokens(v, motif)], random.Random(CK.seed_of(f'{G}|{motif}|{b}|order_axis')), validation), block=b) for b, v in sorted(by[motif].items(), key=lambda kv: int(kv[0]))]
        cp.save(motif, rows); print(f'{G} ({motif})n: order axis of {len(rows)} blocks ({time.time() - t0:.0f}s)', flush=True)
    out = {(m, r['block']): {k: v for k, v in r.items() if k != 'block'} for m in sorted(by) for r in cp.get(m)}; cp.finish(); return out


def promotion(entry_type, f, ext_val):
    """promotion_state of one row of E_library.tsv (2026-11-29, author: no failed or unvalidated evidence in the authoritative catalogue).
    f = the family row of E_measures_family.tsv (None for a primitive motif); ext_val = {motif length: validation} of the 7-9 bp extension.
    PROMOTED = the entry belongs to the E library OF RECORD: an E_element whose E-element recurrence is SUPPORTED by a VALIDATED method; a
    compound_module that needs this AND module recurrence SUPPORTED by a VALIDATED method; a motif of 7-9 bp also needs the extension of its
    length VALIDATED. Everything else stays in the table as NOT_PROMOTED with the reason (an observation is never erased); a primitive motif
    is OBSERVATION_ONLY (a motif that was scanned: no test). Gate gpromote recomputes all of this from the control cells."""
    if entry_type == 'primitive_motif': return 'OBSERVATION_ONLY', 'a scanned primitive motif: no evidence test applies'
    if f is None: return 'NOT_PROMOTED', 'no row in E_measures_family.tsv'
    why = []
    if f['e_recurrence_status'] != 'SUPPORTED' or f['method_validation_e_recurrence'] != 'VALIDATED': why.append(f"E-element recurrence {f['e_recurrence_status']} (method {f['method_validation_e_recurrence']})")
    if entry_type == 'compound_module' and (f['module_recurrence_status'] != 'SUPPORTED' or f['method_validation_module_recurrence'] != 'VALIDATED'):
        why.append(f"module recurrence {f['module_recurrence_status']} (method {f['method_validation_module_recurrence']})")
    L = len(f['motif'])
    if 7 <= L <= 9 and ext_val.get(str(L)) != 'VALIDATED': why.append(f"motif of {L} bp: extension scan {ext_val.get(str(L), 'PROVISIONAL (no control cells)')}")
    return ('NOT_PROMOTED', '; '.join(why)) if why else ('PROMOTED', 'SUPPORTED by methods VALIDATED per cell in this run')


def promoted_rows(FAM, BLK, ext_val):
    """E_promoted.tsv: one row per object x evidence axis that is SUPPORTED by a VALIDATED method (family level and block-unit level).
    ext_val = {genome: {motif length: validation}}. Nothing else is ever written here; the table may be empty."""
    out = []; ext = lambda g, m: not (7 <= len(m) <= 9) or ext_val.get(g, {}).get(str(len(m))) == 'VALIDATED'
    AX = (('e_recurrence', M_EREC, 'method_validation_e_recurrence', True), ('module_recurrence', M_MREC, 'method_validation_module_recurrence', False), ('module_periodicity', M_MPER, 'method_validation_module_periodicity', False))
    for tab, rows, typ, oid in (('E_measures_family.tsv', FAM, 'E_family', lambda r: r['element']), ('E_measures_block.tsv', BLK, 'block_unit', lambda r: f"{r['element']}|b{r['block']}")):
        for r in rows:
            for ax, meth, vcol, bymotif in AX:
                if vcol not in r or r.get(ax + '_status') != 'SUPPORTED' or r[vcol] != 'VALIDATED' or not ext(r['genome'], r['motif']): continue
                out.append(dict(genome=r['genome'], object_type=typ, object_id=oid(r), library_id=r.get('library_id', ''), motif=r['motif'], axis=ax, evidence_status='SUPPORTED', method=meth, method_key=r['motif'] if bymotif else '',
                                method_validation='VALIDATED', source_table=tab, source_status_column=ax + '_status'))
    return out


def best_status(st):
    for s in ('SUPPORTED', 'SUPPORTED_PROVISIONAL', 'UNRESOLVED', 'NOT_DETECTED_WITH_VALIDATED_POWER', 'NOT_TESTED'):
        if s in st: return s
    return 'NOT_TESTED'


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); ap.add_argument('--genomes', nargs='*'); ap.add_argument('--compounds', default=''); ap.add_argument('--elib', default='')
    ap.add_argument('--reps', type=int, default=25, help='planted arrays per POS- cell (NEG- cells: 2 x)')
    ap.add_argument('--grid-reps', type=int, default=20, help='EW8 periodicity grid: planted arrays per cell (0 = skip the grid: E_MODREC_v1 and E_MODPER_v1 are then at most PROVISIONAL and no module is promoted; the sequence-level reading is kept in the header text)')
    ap.add_argument('--grid-quick', action='store_true', help='small grid (tests): 8 POS- and 8 NEG- cells'); ap.add_argument('--grid-full', action='store_true', help='every cell (about 46 min at 40 arrays: above the 20-min budget, on request)'); ap.add_argument('--axes-reps', type=int, default=10, help='EW7 order axis: planted token strings per cell (0 = no control cells: the order axis is then PROVISIONAL)')
    ap.add_argument('--axes-full', action='store_true', help='order axis: the full planted grid of module_order.py (36 cells; tens of minutes) instead of the sampled one (interruption types 3 / 5, block copies 4 / 6, loss 0 / 10 %: about 3 min at 10 strings per cell)'); CK.add_args(ap); a = ap.parse_args()
    R = sc5.run_root(); Cdir = a.compounds or f'{R}/epath/compounds'; Ldir = a.elib or f'{R}/epath/library'; GEN = a.genomes or sc5.genomes(); fresh = True if a.fresh else None
    t0 = time.time()
    crow = controls(Ldir, a.reps, fresh); PW, pw, val = power_tables(crow); print(val['text'], flush=True)
    # EW8 (2026-11-29): the statistic-level grid. A method is VALIDATED only when the sequence-level reference cells AND every cell of its stated range on the grid pass (worst of the two);
    # --grid-reps 0 skips the grid and removes its tables: both methods are then at most PROVISIONAL (validations_in_force; round F1c).
    GRIDT = ('E_periodicity_grid.tsv', 'E_periodicity_validation.tsv'); val['modrec_sequence_controls'], val['periodic_sequence_controls'] = val['modrec'], val['periodic']
    if a.grid_reps:
        gwhich = 'quick' if a.grid_quick else 'full' if a.grid_full else 'sampled'; gg = GRID_NAMES[gwhich]
        GR, GV, gsec = periodicity_grid(Ldir, a.grid_reps, gwhich, fresh); gval = LC.cells_validation(GV)
        dok, dwhy = grid_design_ok(gwhich, a.grid_reps); want_ = grid_design_cells(gwhich); got_ = collections.defaultdict(set)
        for r_ in GV: got_[r_['method']].add((r_['kind'], r_['cell']))
        if dict(got_) != want_: sys.exit(f'!! periodicity grid: the cells written differ from grid_design_cells({gwhich!r}) ({ {m: len(v) for m, v in got_.items()} } / { {m: len(v) for m, v in want_.items()} }): the gate could not recognise the design')
        gtxt = (f"statistic-level grid ({gwhich}: motif {gg['P']} bp x tract {gg['TRACT']} units x copies {gg['N']} x jitter {gg['JIT']} x loss {gg['LOSS']} (loss only at jitter 0 and 5); cells outside these values are NOT covered; "
                f"{a.grid_reps} arrays per cell, {gsec:.0f} s): " + '; '.join(f'{m} {v}' for (m, _), v in sorted(gval.items())))
        val['modrec'], val['periodic'] = validations_in_force(val['modrec'], val['periodic'], gval, dok)
        gtxt += f" || grid_design={gwhich}; arrays_per_cell={a.grid_reps}; cells_per_method={len(want_[M_MREC])}; validating_design={'yes' if dok else 'no'} ({dwhy})"
        val['text'] += f" || {gtxt} || in force: {M_MREC} {val['modrec']}, {M_MPER} {val['periodic']} (sequence-level controls AND grid; {M_MPER3} is reported only)"; print(gtxt, flush=True)
        LC.wr(os.path.join(Ldir, GRIDT[0]), GRID_COLS, GR, ['EW8: periodicity as a measurement. One row per cell (never pooled): sensitivity (POS) and false calls (NEG) of the regular-spacing test under each null and under the two / three null rules, and of the module-recurrence test.', gtxt,
              f'stated ranges (PROPOSAL): periodicity {PER_RANGE}; module recurrence {MREC_RANGE}; statistic level: planted E start positions, no sequence'])
        LC.wr(os.path.join(Ldir, GRIDT[1]), LC.CELL_COLS, GV, [gtxt, 'cells of the stated range are POS, the other planted cells REPORTED; every NEG- cell counts alone'])
    else:
        GR, GV = [], []
        for f_ in GRIDT:
            if os.path.exists(os.path.join(Ldir, f_)): os.remove(os.path.join(Ldir, f_))
        # round F1c: no grid table = no validation in force above PROVISIONAL (the sequence-level reading stays in the text and in E_modrec_power.tsv)
        val['modrec'], val['periodic'] = validations_in_force(val['modrec'], val['periodic'], None)
        val['text'] += f" || {GRID_ABSENT} || in force: {M_MREC} {val['modrec']}, {M_MPER} {val['periodic']} (sequence-level controls alone: {val['modrec_sequence_controls']}, {val['periodic_sequence_controls']})"; print(GRID_ABSENT, flush=True)
    # EW7 (2026-11-29): control cells of the order axis (planted token strings)
    OV = order_controls(a.axes_reps, not a.axes_full) if a.axes_reps else []; oval = LC.cells_validation(OV).get((M_ORDER, ''), 'PROVISIONAL')
    if OV: LC.wr(os.path.join(Ldir, 'E_axes_validation.tsv'), LC.CELL_COLS, OV, [f'order axis of E_module_axes.tsv ({M_ORDER} on E-block token strings): planted control cells, validation {oval}', 'grid ' + ('FULL (module_order.GRID)' if a.axes_full else 'SAMPLED (module_order.QUICK_GRID: interruption types 3 / 5, block copies 4 / 6, 0 / 10 % of members lost; block copies 3 and 10, 8 types and 25 % loss are NOT covered)') + f'; {a.axes_reps} strings per cell'])
    elif os.path.exists(os.path.join(Ldir, 'E_axes_validation.tsv')): os.remove(os.path.join(Ldir, 'E_axes_validation.tsv'))
    LC.wr(os.path.join(Ldir, 'E_modrec_controls.tsv'), ['control', 'planted_copies', 'jitter_units', 'loss', 'elements_per_module', 'replicate', 'planted_E_copies', 'family_found', 'copies', 'CV', 'fCV', 'P_D', 'modrec_call',
          'P_periodic', 'periodic_robust', 'periodic_call', 'reason'], crow, [f'{M_MREC} controls (e_measures.py): planted arrays through the scanner code; modrec_call = P_D <= {P_CUT}; periodic_call = module_test P <= 0.05 and shift-robust >= 0.95', val['text']])
    LC.wr(os.path.join(Ldir, 'E_modrec_power.tsv'), list(PW[0]), PW, [val['text']])
    lib = LC.rd(os.path.join(Ldir, 'E_library.tsv')); mods = LC.rd(os.path.join(Ldir, 'E_modules_tested.tsv'))
    lid = {(r['genome'], r['scan_name']): r['library_id'] for r in lib if r['entry_type'] == 'E_element'}
    per = {(r['genome'], r['E_scan_name'], r['block']): r for r in mods}
    FAM, BLK, AXR = [], [], []
    CATB = {(r['genome'], r['motif'], r['block']): r for r in LC.rd(os.path.join(Cdir, 'catalogue', 'catalogue_all.tsv'))}      # optional: empty when the catalogue stage has not run
    for G in GEN:
        if not os.path.exists(os.path.join(Cdir, f'{G}_elements.tsv')): print(f'{G}: no compound scan tables: skipped', flush=True); continue
        els = LC.rd(os.path.join(Cdir, f'{G}_elements.tsv')); ctl = {r['motif']: r for r in LC.rd(os.path.join(Cdir, f'{G}_controls.tsv'))}
        cop = LC.rd(os.path.join(Cdir, f'{G}_element_copies.tsv')); cmp_ = {(r['motif'], r['block']): r for r in LC.rd(os.path.join(Cdir, f'{G}_compounds.tsv'))}
        U = real_units(G, Cdir, Ldir, Ldir, fresh)
        T = [u for u in U if 'P_D' in u]; q = EM.bh([u['P_D'] for u in T]) if T else []
        for u, qq in zip(T, q): u['q_D'] = round(float(qq), 5)
        erec = {}
        for el in els: erec[el['element']] = e_rec(el, ctl.get(el['motif'], {}))
        for u in U:
            ob, es, er, ev = erec.get(u['element'], ('no', 'NOT_TESTED', 'element not in the elements table', 'PROVISIONAL')); c = u['copies_in_block']
            u.update(genome=G, library_id=lid.get((G, u['element']), ''), observed_e_recurrence=ob, e_recurrence_status=es, observed_module_recurrence='yes' if c >= 3 else 'no')
            if c < 3: ms, mr, cell, cpow = 'NOT_TESTED', f'{c} copies in the block: the test needs >= 3', '', ''
            else:
                passed = u['P_D'] <= P_CUT and u['q_D'] <= Q_CUT; nb = nbin(c); cellk = ('POS', nb, 10, 0.25, 1); cpow = pw[cellk]['modrec_rate'] if nb and cellk in pw else None
                cell = f'planted n {nb}, jitter +-10 units, 25 % loss, 1 element' if nb else 'none (below the smallest planted cell)'
                ms = ES.status(True, passed, val['modrec'], cpow)
                mr = (f"CV {u['CV']} (null median {u['CV_null_median']}), folded CV {u['fCV']} (null median {u['fCV_null_median']}), P_D {u['P_D']}, q {u['q_D']}: " + ('E-to-next-E distance concentrated against E copies scattered at random in the same span' if passed else
                      f"not concentrated at P <= {P_CUT} and q <= {Q_CUT}") + f"; cell {cell}, power {cpow if cpow is not None else 'unknown'}" + ('' if passed or ms != 'NOT_DETECTED_WITH_VALIDATED_POWER' else
                      ' (not detected for modules of this size with tract jitter up to +-10 units; this is not a statement that no module exists)'))
            pr = per.get((G, u['element'], u['block']), {}); u.update(module_recurrence_status=ms, module_recurrence_reason=mr, modrec_cell=cell, modrec_cell_power=cpow if cpow is not None else '',
                                                                    method_module_recurrence=M_MREC, method_validation_module_recurrence=val['modrec'],
                                                                    periodic_test_result=pr.get('test_result', 'absent from E_modules_tested'), periodic_P_module=pr.get('P_module', ''), periodic_q=pr.get('q_BH_genome', ''),
                                                                    periodic_shift_robust_share=pr.get('shift_robust_share', ''), periodic_module_period_bp=pr.get('module_period_bp', ''), module_id=pr.get('module_id', ''))
            if ms not in SUP: ps, prr = 'NOT_TESTED', f'periodicity is reported only for units with module recurrence SUPPORTED (this unit: {ms}); raw periodic result in periodic_test_result'
            else:
                tr = pr.get('test_result', ''); nb = nbin(c); kk = ('POS', nb, 0, 0.0, 1); ppow = pw[kk]['periodic_rate'] if nb and kk in pw else None
                if tr == 'module_support': ps = 'SUPPORTED' if val['periodic'] == 'VALIDATED' else 'SUPPORTED_PROVISIONAL'
                elif tr == 'no_module_support': ps = ES.status(True, False, val['periodic'], ppow)
                elif tr == 'module_call_not_shift_stable': ps = 'UNRESOLVED'
                else: ps = 'NOT_TESTED'
                prr = (f"module_test: {tr or 'no row'} (P {pr.get('P_module', '')}, q {pr.get('q_BH_genome', '')}, shift-robust {pr.get('shift_robust_share', '')}, period {pr.get('module_period_bp', '')} bp); "
                       f"power on planted regular modules of cell n {nb}: {ppow if ppow is not None else 'unknown'}. Periodicity only: module recurrence and the E copies stay as they are")
            u.update(module_periodicity_status=ps, module_periodicity_reason=prr, method_module_periodicity=M_MPER, method_validation_module_periodicity=val['periodic'], e_recurrence_reason=erec.get(u['element'], ('', '', ''))[2])
            blk = cmp_.get((u['motif'], u['block']), {}); u.update(block_start0=blk.get('start0', ''), block_end=blk.get('end', ''), block_class=blk.get('class', ''))
            ca = CATB.get((G, u['motif'], u['block']))      # EW7: the separate order / variant-position axes of the block, as the calibrated catalogue wrote them
            for src_, dst_ in (('order_status', 'block_order_status'), ('variant_position_status', 'block_variant_position_status'), ('stability_status', 'block_stability_status'), ('guided_status', 'block_guided_status'), ('class', 'block_class_catalogue')):
                u[dst_] = (ca.get(src_) or 'NOT_TESTED') if ca else ('NOT_TESTED' if dst_ != 'block_class_catalogue' else 'not_in_catalogue (stage e_catalogue not run, or the block is not of class compound)')
        BLK += U
        AXR += axes_rows(G, {(m_, b_): r_ for (g_, m_, b_), r_ in CATB.items() if g_ == G}, U, order_of_blocks(G, Cdir, Ldir, oval, fresh), cmp_)
        byel = collections.defaultdict(list)
        for u in U: byel[u['element']].append(u)
        cpe = collections.defaultdict(list)
        for r in cop: cpe[r['element']].append(r)
        for el in els:
            e = el['element']; ob, es, er, ev = erec[e]; us = byel.get(e, []); cc = cpe.get(e, []); tested = [u for u in us if u['module_recurrence_status'] != 'NOT_TESTED']
            msx = best_status({u['module_recurrence_status'] for u in us}); sup = [u for u in us if u['module_recurrence_status'] in SUP]
            psx = best_status({u['module_periodicity_status'] for u in sup}) if sup else 'NOT_TESTED'
            bestu = min(tested, key=lambda u: (u['P_D'], -u['copies_in_block'])) if tested else None
            FAM.append(dict(genome=G, motif=el['motif'], element=e, library_id=lid.get((G, e), ''), copies=int(el['copies']), reference_bp=el['reference_bp'], reference_sequence=el['reference_sequence'],
                            blocks=len({r['block'] for r in cc}), blocks_with_3plus_copies=sum(1 for u in us if u['copies_in_block'] >= 3), chromosomes=el['chromosomes'],
                            median_divergence_pct=el['median_divergence_pct_element_columns'], share_identical=el['share_identical'], variant_patterns=len({r['variants_position_ref>alt (negative = motif side before the element, >length = after)'] for r in cc}),
                            scan_status=el['status'], observed_e_recurrence=ob, e_recurrence_status=es, e_recurrence_reason=er, method_e_recurrence=M_EREC, method_validation_e_recurrence=ev,
                            observed_module_recurrence='yes' if tested else 'no', module_units_tested=len(tested), module_units_supported=len(sup),
                            module_units_not_detected=sum(1 for u in us if u['module_recurrence_status'] == 'NOT_DETECTED_WITH_VALIDATED_POWER'), module_units_unresolved=sum(1 for u in us if u['module_recurrence_status'] == 'UNRESOLVED'),
                            module_recurrence_status=msx, module_recurrence_reason=(f"{len(sup)} of {len(tested)} tested block units supported" + (f"; best block {bestu['block']} ({bestu['copies_in_block']} copies, CV {bestu['CV']}, folded CV {bestu['fCV']}, P_D {bestu['P_D']}, q {bestu['q_D']})" if bestu else '')) if tested else 'no block with >= 3 copies of this element',
                            method_module_recurrence=M_MREC, method_validation_module_recurrence=val['modrec'],
                            module_periodicity_status=psx, module_periodicity_reason=(f"over the {len(sup)} block units with module recurrence: " + '; '.join(f'{k} {v}' for k, v in collections.Counter(u['module_periodicity_status'] for u in sup).most_common())) if sup else 'reported only for modules with recurrence: none',
                            periodic_units_module_support_any=sum(1 for u in us if u['periodic_test_result'] == 'module_support'), method_module_periodicity=M_MPER, method_validation_module_periodicity=val['periodic']))
        print(f'{G}: {len(FAM) - sum(1 for f in FAM if f["genome"] != G)} families, {len(U)} block units; ' + ' | '.join(f'{k}: ' + ', '.join(f'{a} {b}' for a, b in collections.Counter(f[k] for f in FAM if f['genome'] == G).most_common())
              for k in ('e_recurrence_status', 'module_recurrence_status', 'module_periodicity_status')), flush=True)
    FC = ['genome', 'motif', 'element', 'library_id', 'copies', 'reference_bp', 'reference_sequence', 'blocks', 'blocks_with_3plus_copies', 'chromosomes', 'median_divergence_pct', 'share_identical', 'variant_patterns', 'scan_status',
          'observed_e_recurrence', 'e_recurrence_status', 'e_recurrence_reason', 'method_e_recurrence', 'method_validation_e_recurrence',
          'observed_module_recurrence', 'module_units_tested', 'module_units_supported', 'module_units_not_detected', 'module_units_unresolved', 'module_recurrence_status', 'module_recurrence_reason', 'method_module_recurrence', 'method_validation_module_recurrence',
          'module_periodicity_status', 'module_periodicity_reason', 'periodic_units_module_support_any', 'method_module_periodicity', 'method_validation_module_periodicity']
    BC = ['genome', 'motif', 'block', 'chrom', 'block_start0', 'block_end', 'block_class', 'element', 'library_id', 'module_id', 'copies_in_block', 'first_start0', 'last_end', 'E_to_E_median_bp', 'E_to_E_min_bp', 'E_to_E_max_bp', 'tract_bp_median',
          'CV', 'CV_null_median', 'fCV', 'fCV_null_median', 'P_CV', 'P_fCV', 'P_D', 'q_D', 'tokens_in_block', 'order_adjacency', 'order_adjacency_null_mean', 'P_order', 'order_note',
          'observed_e_recurrence', 'e_recurrence_status', 'e_recurrence_reason', 'observed_module_recurrence', 'module_recurrence_status', 'module_recurrence_reason', 'modrec_cell', 'modrec_cell_power', 'method_module_recurrence', 'method_validation_module_recurrence',
          'periodic_test_result', 'periodic_P_module', 'periodic_q', 'periodic_shift_robust_share', 'periodic_module_period_bp', 'module_periodicity_status', 'module_periodicity_reason', 'method_module_periodicity', 'method_validation_module_periodicity',
          'block_order_status', 'block_variant_position_status', 'block_stability_status', 'block_guided_status', 'block_class_catalogue']      # EW7 (added 2026-11-29)
    head = [f'e_measures.py: three separate E-line measurements, each with its own evidence status (evidence_status.py). A negative module or periodicity status never removes an E element or its copies.', val['text']]
    LC.wr(os.path.join(Ldir, 'E_measures_family.tsv'), FC, FAM, head); LC.wr(os.path.join(Ldir, 'E_measures_block.tsv'), BC, BLK, head)
    rcp = os.path.join(Cdir, 'calibration', 'rule_comparison.tsv'); RC_ = LC.rd(rcp)
    orl = ['OR rule on controls (calibration/rule_comparison.tsv, c4_calib_summary.py): ' + ('; '.join(f"{r['calibration_genome']} {r['rule'].split(' (')[0]} | {r['control']} {r['cell']}: {r['called']}/{r['n']}" for r in RC_ if 'AND' in r['rule'] or ' OR ' in r['rule']) if RC_ else 'table absent (stage e_calibrate_pos / calibration summary not run)')]
    nbad = sum(1 for r in AXR if r['rule_in_force_equals_catalogue'] == 'NO')
    if nbad: sys.exit(f'!! E_module_axes: the rule in force recomputed from the axis columns differs from the catalogue class for {nbad} blocks: the table is not written')
    LC.wr(os.path.join(Ldir, 'E_module_axes.tsv'), AX_COLS, AXR, ['E_module_axes.tsv (e_measures.py, decision EW7): one row per module (compound-scan block), FIVE evidence axes apart: order, variant position, E-element recurrence, module recurrence, reconstruction reliability.',
          'Order tokens: every short interruption of the block = token E:<element> (unclustered = its own name), one token tract:<motif> between two interruptions, consecutive equal labels collapsed; statistic = module_order.order_recurrence (self-alignment against the composition-preserving order null).',
          f'order axis validation in this run: {oval} (E_axes_validation.tsv). The class rule IN FORCE is unchanged: CONFIRMED = order_pass AND variant_pass AND stable AND guided_agree (order_pass = the calibrated order test of the scan, order_scan_*); class_rule_in_force is recomputed from these columns and equals class_catalogue for every row.',
          'class_or_rule_reported is REPORTED ONLY: no class, status or promotion reads it.'] + orl)
    # ---- added columns in the E library tables (removed first, so a rerun does not stack them)
    fam = {(f['genome'], f['element']): f for f in FAM}; meth = f'{M_EREC};{M_MREC};{M_MPER}'
    # 7-9 bp extension (EW1): its own validation cells per motif length, written by the scan when the extension is on; absent = not validated
    _extv = {k: v for (m, k), v in LC.cells_validation(LC.rd(os.path.join(Cdir, 'ext79_validation.tsv'))).items() if m == 'E_EXT79_v1'}; EXTV = {G: _extv for G in GEN}      # written by c4_ext79_controls.py (synthetic: one table for every genome)
    PRO = promoted_rows(FAM, BLK, EXTV)
    LC.wr(os.path.join(Ldir, 'E_promoted.tsv'), PROMO_COLS, PRO, ['E_promoted.tsv (e_measures.py): the ONLY rows of the E line that may be copied into a final catalogue: evidence SUPPORTED by a method VALIDATED per cell in this run.',
          'An empty table is a valid result. Everything else stays in E_measures_*.tsv / E_library.tsv (promotion_state NOT_PROMOTED). Gate gpromote recomputes every validation from the control cells.'])
    def addcols(path, rows, getter, promo=False):
        hdr = [l.rstrip('\n') for l in open(path, encoding='utf-8') if l.startswith('#')]; cols = [c for c in LC.header(path) if c not in ADDED]
        for r in rows:
            for c in ADDED: r.pop(c, None)
            f = getter(r)
            if f: r.update({c: f.get(c, '') for c in ADDED[:NSTAT - 1]}, measures_methods=meth)
            if promo:
                f_ = fam.get((r['genome'], r.get('scan_name', ''))) if r['entry_type'] != 'primitive_motif' else None
                r['promotion_state'], r['promotion_reason'] = promotion(r['entry_type'], f_, EXTV.get(r['genome'], {})); r['evidence_label_promoted'] = promoted_library_label(r, f_, r['promotion_state'])
        LC.wr(path, cols + (ADDED if promo else ADDED[:NSTAT]), rows,[h[2:] if h.startswith('# ') else h[1:] for h in hdr if 'e_measures.py' not in h] + ['added columns (e_measures.py): ' + ', '.join(ADDED) + ' = the three E-line statuses (family level here)' + ('; promotion_state PROMOTED = the E library of record (promotion() in e_measures.py; gate gpromote)' if promo else '')])
    addcols(os.path.join(Ldir, 'E_library.tsv'), lib, lambda r: fam.get((r['genome'], r.get('scan_name', ''))) if r['entry_type'] in ('E_element', 'compound_module') else None, promo=True)
    nfa = fasta_promotion(os.path.join(Ldir, 'E_library.fa'), lib)      # round F1e: the FASTA headers carry the promotion state and the promoted label beside the observed status
    unit = {(u['genome'], u['element'], u['block']): u for u in BLK}
    mods = LC.rd(os.path.join(Ldir, 'E_modules_tested.tsv'))
    addcols(os.path.join(Ldir, 'E_modules_tested.tsv'), mods, lambda r: unit.get((r['genome'], r['E_scan_name'], r['block'])))
    man = [r for r in LC.rd(os.path.join(Ldir, 'MANIFEST.tsv')) if r['file'] not in ('E_measures_family.tsv', 'E_measures_block.tsv', 'E_modrec_controls.tsv', 'E_modrec_power.tsv', 'E_promoted.tsv', 'E_module_axes.tsv', 'E_axes_validation.tsv', 'E_periodicity_grid.tsv', 'E_periodicity_validation.tsv')]
    ver = man[0]['version'] if man else 'unversioned'
    for m in man: m['md5'] = LC.md5(os.path.join(Ldir, m['file']))
    for f, n in (('E_measures_family.tsv', len(FAM)), ('E_measures_block.tsv', len(BLK)), ('E_modrec_controls.tsv', len(crow)), ('E_modrec_power.tsv', len(PW)), ('E_promoted.tsv', len(PRO)), ('E_module_axes.tsv', len(AXR))) + ((('E_axes_validation.tsv', len(OV)),) if OV else ()) + ((('E_periodicity_grid.tsv', len(GR)), ('E_periodicity_validation.tsv', len(GV))) if GV else ()):
        man.append(dict(file=f, rows=n, md5=LC.md5(os.path.join(Ldir, f)), source_stage='e_measures', library='E', version=ver))
    LC.wr(os.path.join(Ldir, 'MANIFEST.tsv'), LC.MANIFEST_COLS, man)
    print(f'-> {Ldir}: E_measures_family.tsv ({len(FAM)}), E_measures_block.tsv ({len(BLK)}), E_modrec_controls.tsv, E_modrec_power.tsv; columns added to E_library.tsv and E_modules_tested.tsv; '
          f'{time.time() - t0:.0f} s; peak memory {LC.peak_mb()} MB', flush=True)


if __name__ == '__main__':
    main()
