"""amb_rule.py (SatChain v5.0, 2026-11-25): the ambiguity rule, stated once for every level where a cut or a number of groups is chosen
(family cut, subfamily k, letter cut, sequence clusters, architecture classes, cross-species links). Spec: docs/SPEC_ambiguity_ablation_v5.0.md.
Pure functions, no paths, no species names. Report-only: nothing here changes a definition table.

THE RULE
  inputs     candidate partitions ordered from broad to fine (each has an id, e.g. k), the primary score of each candidate (e.g. the
             silhouette), the candidate chosen by the production rule, and (optional) the choice of the production rule in independent
             resamples of the copies.
  1 detect   AMBIGUOUS when >= 2 candidates have a primary score within TOL_EQ of the best one, or when the production rule picks its
             modal candidate in < SEL_MIN of the resamples. Failure mode: 'poor_separation' when the best score is < SEP_MIN (low,
             similar scores), else 'unstable_selection' (high scores for several candidates, or a choice that moves with the sample).
  2 test     each candidate is tested, from broad to fine, as a refinement of the last accepted partition, against a SECOND source of
             evidence that the primary score did not use (the caller gives the tests; each returns support / no_support / against /
             not_computable / no_conflict / not_applicable).
  3 promote  a finer partition is accepted only when no test is 'against', every REQUIRED test is 'support' and >= N_EVID_MIN of the
             other tests are 'support'.
  4 keep     otherwise the broader partition stays and the finer candidates are reported as unresolved.
  decision   resolved_primary (not ambiguous: the production choice stands) / resolved_second_evidence (>= 1 refinement accepted) /
             unresolved_kept_broad (no refinement accepted). Under poor_separation the starting partition is the unsplit object
             (a positive score alone does not make a group); under unstable_selection it is the broadest candidate (unless a
             required test fails for it, a veto test is against it, or the production outcome is the unsplit object: then the
             unsplit object).
Never 'smallest k on a plateau' and never 'largest k': the answer depends on the second evidence only.

EVERY THRESHOLD BELOW IS A PROPOSAL FOR THE AUTHOR (named, with its default, in DEFAULTS).
usage: python -B -P -X utf8 amb_rule.py     (self-test with NEG- and POS- controls; prints the checks)"""
import collections
import numpy as np

DEFAULTS = dict(
    TOL_EQ=0.05,          # two candidates are 'nearly equivalent' when their primary scores differ by <= this
    SEP_MIN=0.50,         # best primary score below this = poor separation (0.5 = the 'clear' limit of denovo_final.py)
    SEL_MIN=0.80,         # the production rule must pick its modal candidate in >= this share of the resamples
    CAND_MIN_SHARE=0.10,  # a candidate picked in >= this share of the resamples is tested even if its score is not near the best
    STAB_MIN=0.80,        # median agreement (adjusted Rand index) between independent half-samples needed for 'support'
    FIX=0.80,             # fixed difference: a character carried by >= FIX of one group and <= 1 - FIX of the other
    MINOR=0.02,           # a group holding less than this share of the copies is a minor group (not tested, not counted)
    MIN_GROUP=8,          # ... or fewer than this number of copies
    ARR_MIN=2,            # a group must be present in >= this number of units (arrays, loci)
    MIN_IN_UNIT=5,        # ... with >= this number of copies in each
    N_EVID_MIN=2,         # number of non-required tests that must be 'support' to accept a refinement
    PURITY_MIN=0.80,      # share of the copies that sit in the main group of their lower-level unit (class); below = 'against'
    NEG_N=200)            # label shuffles of the NEG- control
STATES = ('support', 'no_support', 'against', 'not_computable', 'no_conflict', 'not_applicable')
DECISIONS = ('resolved_primary', 'resolved_second_evidence', 'unresolved_kept_broad')


def pars(**over):
    p = dict(DEFAULTS); p.update(over); return p


def ari(a, b):
    """adjusted Rand index of two labelings of the same items (1 = same partition, about 0 = unrelated)"""
    a = np.asarray(a); b = np.asarray(b); n = len(a)
    if n < 2: return float('nan')
    _, ia = np.unique(a, return_inverse=True); _, ib = np.unique(b, return_inverse=True)
    C = np.zeros((ia.max() + 1, ib.max() + 1), np.int64); np.add.at(C, (ia, ib), 1)
    c2 = lambda x: x * (x - 1) / 2.0
    s = c2(C).sum(); sa = c2(C.sum(1)).sum(); sb = c2(C.sum(0)).sum(); e = sa * sb / c2(n); m = (sa + sb) / 2
    return 1.0 if m == e else float((s - e) / (m - e))


def near_equivalent(scores, tol):
    """ids of the candidates whose score is within tol of the best one (sorted); scores = {id: score}"""
    if not scores: return []
    b = max(scores.values()); return sorted(k for k, v in scores.items() if v >= b - tol - 1e-12)


def detect(scores, primary, resample_choices=None, p=None):
    """step 1. scores {id: primary score}; primary = id chosen by the production rule; resample_choices = the production choice in
    each independent resample (None = not done). Returns dict(ambiguous, trigger, failure_mode, near_equivalent, candidates,
    modal_choice, modal_share, selection_changes_with_sample, best_score)."""
    p = p or DEFAULTS; ne = near_equivalent(scores, p['TOL_EQ']); best = max(scores.values()) if scores else float('nan')
    cand = set(ne) | ({primary} if primary in scores else set()); modal = None; share = float('nan'); moves = False
    if resample_choices:
        c = collections.Counter(resample_choices); modal, m = c.most_common(1)[0]; share = m / len(resample_choices); moves = share < p['SEL_MIN']
        if moves: cand |= {k for k, v in c.items() if v / len(resample_choices) >= p['CAND_MIN_SHARE'] and k in scores}
    trig = [t for t, on in (('near-equivalent scores', len(ne) > 1), ('choice changes with the sample', moves)) if on]
    amb = bool(trig)
    mode = 'none' if not amb else ('poor_separation' if best < p['SEP_MIN'] else 'unstable_selection')
    return dict(ambiguous=amb, trigger='; '.join(trig) or 'none', failure_mode=mode, near_equivalent=ne, candidates=sorted(cand), modal_choice=modal,
                modal_share=share, selection_changes_with_sample=moves, best_score=best)


def major_groups(labels, p=None):
    """labels of the groups that are not minor (>= MINOR of the items and >= MIN_GROUP items)"""
    p = p or DEFAULTS; labels = np.asarray(labels); n = len(labels); c = collections.Counter(labels.tolist())
    return sorted(a for a, v in c.items() if v >= max(p['MINOR'] * n, p['MIN_GROUP']))


def new_splits(broad, fine, p=None):
    """the splits that the fine partition adds to the broad one: [(parent label, [child labels])] for every broad group that holds
    >= 2 major groups of the fine partition (a child belongs to the broad group holding most of its items). broad = None: one group."""
    p = p or DEFAULTS; fine = np.asarray(fine); broad = np.zeros(len(fine), int) if broad is None else np.asarray(broad); par = collections.defaultdict(list)
    for a in major_groups(fine, p):
        v, c = np.unique(broad[fine == a], return_counts=True); par[v[c.argmax()].item()].append(a)
    return sorted((k, v) for k, v in par.items() if len(v) >= 2)


def _pairs_fixed(fine, C, splits, fix):
    """for every pair of sister groups: the columns of C (items x binary characters) fixed between them"""
    out = []
    for parent, ch in splits:
        f = {a: C[fine == a].mean(0) if C.shape[1] else np.zeros(0) for a in ch}
        for i, a in enumerate(ch):
            for b in ch[i + 1:]:
                hit = np.where(((f[a] >= fix) & (f[b] <= 1 - fix)) | ((f[b] >= fix) & (f[a] <= 1 - fix)))[0]
                out.append((parent, a, b, hit.tolist()))
    return out


def ev_characters(broad, fine, C, names=None, p=None, seed=0):
    """SECOND EVIDENCE: independently coded binary characters (one column = ONE event, whatever its length in bp: an indel of 30 bp
    is one character; or the minor base of one held-out substitution column). 'support' when every pair of sister groups made by
    the refinement has >= 1 fixed character; 'no_support' otherwise; 'not_computable' without characters or without a new split.
    NEG- control: the fine labels are shuffled inside each broad group NEG_N times; neg_share = share of shuffles that reach 'support'."""
    p = p or DEFAULTS; fine = np.asarray(fine); C = np.asarray(C, float).reshape(len(fine), -1); sp = new_splits(broad, fine, p)
    if not sp or C.shape[1] == 0: return dict(state='not_computable', pairs=0, separated=0, detail='no new split' if not sp else 'no independent character', neg_share=float('nan'))
    pf = _pairs_fixed(fine, C, sp, p['FIX']); sep = sum(1 for x in pf if x[3]); nm = (lambda j: names[j]) if names is not None else str
    det = '; '.join(f"{a}|{b}: {','.join(nm(j) for j in h[:3]) or 'none'}" for _, a, b, h in pf[:6])
    rng = np.random.default_rng(seed); br = np.zeros(len(fine), int) if broad is None else np.asarray(broad); hit = 0
    for _ in range(p['NEG_N']):
        sh = fine.copy()
        for g in np.unique(br):
            ix = np.where(br == g)[0]; sh[ix] = fine[rng.permutation(ix)]
        q = _pairs_fixed(sh, C, new_splits(br, sh, p), p['FIX']); hit += bool(q) and all(x[3] for x in q)
    return dict(state='support' if sep == len(pf) else 'no_support', pairs=len(pf), separated=sep, detail=det, neg_share=hit / p['NEG_N'])


def ev_recurrence(broad, fine, units, p=None):
    """SECOND EVIDENCE: distribution across units (arrays, loci). 'support' when every group made by the refinement holds
    >= MIN_IN_UNIT items in >= ARR_MIN units; 'not_computable' when the items of a split parent sit in < ARR_MIN units."""
    p = p or DEFAULTS; fine = np.asarray(fine); units = np.asarray(units); sp = new_splits(broad, fine, p)
    if not sp: return dict(state='not_computable', detail='no new split', min_units=0)
    br = np.zeros(len(fine), int) if broad is None else np.asarray(broad); nu = []; few = False
    for parent, ch in sp:
        if len(set(units[np.isin(fine, ch)].tolist())) < p['ARR_MIN']: few = True
        for a in ch:
            c = collections.Counter(units[fine == a].tolist()); nu.append((a, sum(1 for v in c.values() if v >= p['MIN_IN_UNIT'])))
    mn = min(v for _, v in nu); det = '; '.join(f'{a}: {v}' for a, v in nu[:8])
    if few: return dict(state='not_computable', detail='one unit only; ' + det, min_units=mn)
    return dict(state='support' if mn >= p['ARR_MIN'] else 'no_support', detail=det, min_units=mn)


def ev_stability(values, p=None):
    """SECOND EVIDENCE: reproducibility across independent resamples. values = agreement (ARI) of the candidate partition between
    independent half-samples. 'support' when the median is >= STAB_MIN."""
    p = p or DEFAULTS; v = np.array([x for x in values if x == x], float)
    if not len(v): return dict(state='not_computable', median=float('nan'), q1=float('nan'), q3=float('nan'), n=0, detail='no resample')
    q1, md, q3 = np.percentile(v, [25, 50, 75])
    return dict(state='support' if md >= p['STAB_MIN'] else 'no_support', median=float(md), q1=float(q1), q3=float(q3), n=len(v), detail=f'median ARI {md:.2f} (IQR {q1:.2f}-{q3:.2f}, n = {len(v)})')


def ev_nesting(fine, lower, p=None):
    """VETO: do the groups cut across the lower-level units (classes)? share of the items that sit in the main group of their unit;
    'against' below PURITY_MIN (groups alternating inside units are not groups of this level), else 'no_conflict'."""
    p = p or DEFAULTS; fine = np.asarray(fine); by = collections.defaultdict(collections.Counter)
    for a, u in zip(fine.tolist(), lower): by[u][a] += 1
    good = sum(c.most_common(1)[0][1] for c in by.values()); pur = good / max(1, len(fine))
    return dict(state='no_conflict' if pur >= p['PURITY_MIN'] else 'against', purity=pur, detail=f'{pur:.2f} of the copies in the main group of their class')


def combine(ev, required=(), p=None):
    """step 3: is the refinement accepted? ev = {test name: result dict with 'state'}"""
    p = p or DEFAULTS; st = {k: v['state'] for k, v in ev.items()}
    if any(s == 'against' for s in st.values()): return False, 'against: ' + ', '.join(k for k, s in st.items() if s == 'against')
    miss = [k for k in required if st.get(k) != 'support']
    if miss: return False, 'required test not met: ' + ', '.join(f'{k} ({st.get(k, "absent")})' for k in miss)
    n = sum(1 for k, s in st.items() if k not in required and s == 'support')
    if n < p['N_EVID_MIN']: return False, f'{n} supporting test(s), {p["N_EVID_MIN"]} needed'
    return True, f'{n} supporting tests' + (' + ' + ', '.join(required) if required else '')


def decide(scores, primary, evaluate, resample_choices=None, required=(), unsplit=1, p=None, start=None):
    """the whole rule. evaluate(broad_id, fine_id) -> {test name: result dict}; ids must sort from broad to fine; `unsplit` = the id
    of the undivided object. Returns the detect() dict + steps, recommended, decision, unresolved.
    STARTING PARTITION: `start` when the caller gives one (e.g. the unsplit object when the production outcome is unsplit: nothing
    finer than the production outcome is accepted without second evidence); else the unsplit object under poor_separation; else the
    broadest candidate, kept on its primary score when every REQUIRED test is 'support' and no veto test is 'against' (otherwise
    the unsplit object, and the candidates are then tested from there)."""
    p = p or DEFAULTS; d = detect(scores, primary, resample_choices, p); d.update(steps=[], primary=primary, unresolved=[])
    if not d['ambiguous']: d.update(recommended=primary, decision='resolved_primary'); return d
    cand = [k for k in d['candidates'] if k != unsplit]; promoted = False
    if start is not None: acc = start
    elif d['failure_mode'] == 'poor_separation' or not cand: acc = unsplit
    else:
        acc = cand[0]; ev = evaluate(unsplit, acc); veto = [k for k, v in ev.items() if v['state'] == 'against']; miss = [k for k in required if ev.get(k, {}).get('state') != 'support']
        why = ('starting partition: broadest candidate, kept on the primary score (required test met, no veto; other tests shown for information)' if not (veto or miss) else
               'starting partition not kept: ' + '; '.join(x for x in ('against ' + ', '.join(veto) if veto else '', 'required test not met ' + ', '.join(miss) if miss else '') if x))
        d['steps'].append(dict(broad=unsplit, fine=acc, accepted=not (veto or miss), start=True, evidence=ev, why=why))
        if veto or miss: d['unresolved'].append(acc); cand = cand[1:]; acc = unsplit
    base = acc
    for k in cand:
        if k == acc: continue
        ev = evaluate(acc, k); ok, why = combine(ev, required, p); d['steps'].append(dict(broad=acc, fine=k, accepted=ok, why=why, evidence=ev))
        if ok: acc = k; promoted = True
        else: d['unresolved'].append(k)
    d.update(recommended=acc, base=base, decision='resolved_second_evidence' if promoted else 'unresolved_kept_broad'); return d


def text_of(ev):
    """one short string per test result"""
    return {k: f"{v['state']} ({v.get('detail', '')})" for k, v in ev.items()}


# ----------------------------------------------------------------------------------------------------------------------- self-test
def _synthetic(seed=3, n=600, n_units=6, confined=False):
    """POS- synthetic known answer: groups A | B1 | B2 (B1 and B2 nested in B), all present in every unit (or B2 confined to one
    unit); 6 binary characters: 0-1 fixed A vs B, 2-3 fixed B1 vs B2, 4-5 noise."""
    rng = np.random.default_rng(seed); units = np.arange(n) % n_units; g3 = rng.integers(0, 3, n)
    if confined: g3 = np.where(g3 == 2, 1, g3); g3[(units == 0) & (g3 == 1)] = 2
    g2 = np.minimum(g3, 1); C = (rng.random((n, 6)) < 0.03).astype(int)
    C[g2 == 1, 0] = 1 - C[g2 == 1, 0]; C[g2 == 1, 1] = 1 - C[g2 == 1, 1]; C[g3 == 2, 2] = 1 - C[g3 == 2, 2]; C[g3 == 2, 3] = 1 - C[g3 == 2, 3]
    return dict(units=units, g2=g2, g3=g3, C=C, rng=rng)


def selftest():
    p = pars(); ok = []; S = _synthetic()
    def chk(name, cond, shown): ok.append(bool(cond)); print(f"  {'PASS' if cond else 'FAIL'}  {name}: {shown}")
    rng = np.random.default_rng(5); a = rng.integers(0, 3, 500)
    chk('ARI of a partition with itself', ari(a, a) == 1.0, ari(a, a))
    chk('NEG-shuffled labels: ARI near 0', abs(ari(a, rng.permutation(a))) < 0.05, round(ari(a, rng.permutation(a)), 3))
    lab = lambda S_, fine_rand=False: {1: np.zeros(len(S_['g2']), int), 2: S_['g2'], 3: (np.where(S_['g2'] == 1, 1 + S_['rng'].integers(0, 2, len(S_['g2'])), 0) if fine_rand else S_['g3'])}
    def run(S_, scores, primary, choices, stab, fine_rand=False):
        L = lab(S_, fine_rand)
        def ev(b, f):
            return dict(resampling=ev_stability(stab[f], p), events=ev_characters(L[b], L[f], S_['C'][:, :4:2], p=p),
                        substitutions=ev_characters(L[b], L[f], S_['C'][:, 1:4:2], p=p), arrays=ev_recurrence(L[b], L[f], S_['units'], p))
        return decide(scores, primary, ev, choices, required=('resampling',), unsplit=1, p=p)
    hi = {2: [0.95] * 10, 3: [0.93] * 10}; lo = {2: [0.95] * 10, 3: [0.31, 0.2, 0.4, 0.1] * 3}
    d = run(S, {2: 0.40, 3: 0.85, 4: 0.50}, 3, [3] * 20, hi)
    chk('POS-single peak: production choice stands', d['decision'] == 'resolved_primary' and d['recommended'] == 3, (d['decision'], d['recommended']))
    d = run(S, {2: 0.90, 3: 0.89, 4: 0.60}, 3, [2] * 9 + [3] * 11, hi)
    chk('POS-nested groups, flat high scores: finer partition promoted', d['decision'] == 'resolved_second_evidence' and d['recommended'] == 3 and d['failure_mode'] == 'unstable_selection', (d['decision'], d['recommended'], d['failure_mode']))
    d = run(S, {2: 0.90, 3: 0.89, 4: 0.60}, 3, [2] * 9 + [3] * 11, lo, fine_rand=True)
    chk('NEG-random finer labels, flat high scores: broad kept', d['decision'] == 'unresolved_kept_broad' and d['recommended'] == 2 and d['unresolved'] == [3], (d['decision'], d['recommended'], d['unresolved']))
    Sn = _synthetic(seed=4); Sn['g2'] = Sn['rng'].permutation(Sn['g2']); Sn['g3'] = Sn['rng'].permutation(Sn['g3'])
    d = run(Sn, {2: 0.33, 3: 0.32, 4: 0.20}, 3, [2] * 10 + [3] * 10, {2: [0.05] * 10, 3: [0.02] * 10})
    chk('NEG-shuffled labels, low similar scores: poor separation, unsplit kept', d['decision'] == 'unresolved_kept_broad' and d['recommended'] == 1 and d['failure_mode'] == 'poor_separation', (d['decision'], d['recommended'], d['failure_mode']))
    d = run(S, {2: 0.36, 3: 0.20}, 2, [2] * 12 + [1] * 8, hi)
    chk('POS-low score but supported split: promoted from unsplit to 2', d['decision'] == 'resolved_second_evidence' and d['recommended'] == 2 and d['failure_mode'] == 'poor_separation', (d['decision'], d['recommended'], d['failure_mode']))
    Sc = _synthetic(seed=6, confined=True); d = run(Sc, {2: 0.90, 3: 0.89}, 3, [2] * 9 + [3] * 11, hi)
    st = d['steps'][-1]['evidence']['arrays']['state']
    chk('NEG-group confined to one unit: array test fails', st == 'no_support', st)
    e = ev_characters(S['g2'], lab(S, True)[3], S['C'][:, :4], p=p)
    chk('NEG-random finer labels: no fixed character, NEG share 0', e['state'] == 'no_support' and e['neg_share'] == 0, (e['state'], e['neg_share']))
    e = ev_nesting(S['g3'], S['rng'].integers(0, 40, len(S['g3'])), p)
    chk('NEG-groups cutting across classes: veto', e['state'] == 'against', (e['state'], round(e['purity'], 2)))
    print(f'amb_rule self-test: {sum(ok)} of {len(ok)} checks passed'); return all(ok)


if __name__ == '__main__':
    import sys
    sys.exit(0 if selftest() else 1)
