"""lengthfirst_utils.py (2026-11-17, 'length first' subfamily step of denovo_final.py; switch SATCHAIN_LENGTHFIRST=1).
Contributor file of satutils_contrib (functions only, no project paths, sequence only: no annotation, no BLAST, no library).
It joins three tested pieces and adds nothing new to them:
  p4_utils   insertion-keeping affine alignment (orient / gaps / row_from), indel events (call_events), length classes
  p4_relate_definitions.py   the rule 'indel-driven column' (classify) and the label of a sibling pair (pairs): ported here as
             functions because that file is a script (it runs on import); the rules and thresholds are unchanged
  p1_utils   sub-units of a unit (period_scan / call_period) and the phase test (phase_test, slot_columns)

What is here
  prepare(ref, copies)        one family: copies on the representative (nothing dropped), called events, masked matrix, event characters
  class_row(P, s)             a class consensus on the same columns (masked columns empty, event characters carried / not carried)
  classify_columns            which variable columns are indel-driven (inside a deletion / next to an event of the same copies)
  positional_groups           the positional split rule on a given matrix (used for the check 'groups before masking')
  pair_label(P, i1, i2)       what separates two groups of copies: substitutions only / length + substitutions / length only /
                              no fixed difference
  length_forms(P, idx)        length classes of a group of copies with the events that make them
  subunits(ref), phase_pair   is the unit n x a shorter period; are two groups the same unit read k sub-units later
TERMS. Called event = a gap of the same kind, place and length carried by >= min_carriers copies and >= min_share of the copies.
Length event = called event >= max(3 bp, 2 % of the unit). Event character = one column per length event: 1 carried, 0 not carried.
Masked column = column of the representative taken out before linked positions are searched (see mask)."""
import sys, os, collections
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from satutils import positions as PO
from satutils_contrib import p4_utils as P4, p1_utils as P1
W = 10; R2EV = 0.5; DELSHARE = 0.05; FIX = 0.8; SUBMAX = 1; MING = 8
MERGE = ('length only', 'same sequence, shifted', 'no fixed difference')
def length_threshold(L):
    """shortest event (bp) that counts as a length event: max(3 bp, 2 % of the unit)"""
    return max(3, 0.02 * L)
def event_matrix(events, n):
    """copies x events, True = the copy carries the event"""
    E = np.zeros((n, len(events)), bool)
    for j, e in enumerate(events): E[e['carriers'], j] = True
    return E
def event_distance(e, c, L):
    """distance (bp, circular) of column c (0-based) to an event; 0 = inside a deletion"""
    r = e['r']; l = e['length']
    d = (0 if r <= c < r + l else min(abs(c - r), abs(c - (r + l - 1)))) if e['kind'] == 'D' else min(abs(c - (r - 1)), abs(c - r))
    return min(d, L - d)
def classify_columns(M, E, events, cols, L, w=W, r2ev=R2EV):
    """class of each column in cols (rule of p4_relate_definitions.classify): the copies that differ from the majority state of
    the column are compared with the carriers of every called event; among the events with r2 >= r2ev the nearest one is taken.
      inside_deletion       the column lies inside that deletion
      next_to_indel         <= w bp from it
      with_indel_elsewhere  further away (a substitution of the same lineage)
      substitution          no event with the same copies
    Output {col: (class, event name, r2, distance)}. Thresholds: w 10 bp, r2ev 0.5."""
    n = M.shape[0]; res = {}; Ef = E.astype(np.float32); se = Ef.sum(0); ve = se / n * (1 - se / n)
    for c in cols:
        col = M[:, c]; cb = np.bincount(col[col < 5], minlength=5); maj = cb.argmax(); a = (col != maj).astype(np.float32); sa = a.sum(); va = sa / n * (1 - sa / n)
        best = (0.0, None, 10 ** 9)
        if va > 0 and E.shape[1]:
            cov = (a @ Ef) / n - sa / n * se / n
            with np.errstate(invalid='ignore', divide='ignore'): r2 = np.where(ve > 0, cov ** 2 / (va * ve), 0.0)
            for j in np.where(r2 >= r2ev)[0]:
                d = event_distance(events[j], c, L)
                if d < best[2] or (d == best[2] and r2[j] > best[0]): best = (float(r2[j]), events[j], d)
        r2b, e, d = best
        if e is not None and d == 0 and e['kind'] == 'D': k = 'inside_deletion'
        elif e is not None and d <= w: k = 'next_to_indel'
        elif e is not None: k = 'with_indel_elsewhere'
        else: k = 'substitution'
        res[c] = (k, e['name'] if e is not None else '', round(r2b, 3), d if e is not None else '')
    return res
def mask(M, E, events, L, w=W, r2ev=R2EV, del_share=DELSHARE):
    """masked copy of M (masked columns = 4 in every copy) and {column: reason}. Masked: variable columns that are inside a called
    deletion or within w bp of a called event carried by the copies that differ there (r2 >= r2ev), and every column inside a called
    deletion carried by >= del_share (5 %) of the copies. Columns variable only under the unit-cost alignment need no mask here:
    M comes from the affine alignment, where they are not variable."""
    n = M.shape[0]; cand = PO.variable_positions(M); cl = classify_columns(M, E, events, cand, L, w, r2ev); Mc = M.copy(); why = {}
    for c in cand:
        if cl[c][0] in ('inside_deletion', 'next_to_indel'): Mc[:, c] = 4; why[c] = (cl[c][0], cl[c][1])
    for j, e in enumerate(events):
        if e['kind'] == 'D' and len(e['carriers']) >= del_share * n:
            for c in range(e['r'], e['r'] + e['length']):
                Mc[:, c] = 4; why.setdefault(c, ('inside_called_deletion', e['name']))
    return Mc, why, cl
def prepare(ref, copies, w=W, min_carriers=P4.MINCAR, min_share=P4.MINSHARE):
    """one family. Inputs: representative, copies as stored (any strand / rotation). Output dict:
    ref, L, units (copies on the strand and rotation of the representative, nothing dropped), lengths, gaps, M (rows on the
    representative, 4 = base missing, 5 = N), events (CALLED events only, dicts of p4_utils.call_events), E (copies x events),
    length_events (indices of the length events), Mc (masked M), masked {column: reason}, column_class (class of every variable
    column), Mx = Mc + one column per length event (1 carried / 0 not): the matrix the linked positions are searched in."""
    res = P4.call_events(ref, copies, min_carriers=min_carriers, min_share=min_share); L = len(res['ref']); n = len(copies)
    ev = [e for e in res['events'] if e['called']]; E = event_matrix(ev, n); thr = length_threshold(L)
    le = [j for j, e in enumerate(ev) if e['length'] >= thr]; Mc, why, cl = mask(res['M'], E, ev, L, w)
    Mx = np.concatenate([Mc, E[:, le].astype(np.int8)], axis=1) if le else Mc
    return dict(ref=res['ref'], L=L, units=res['units'], lengths=np.array([len(u) for u in res['units']]), gaps=res['gaps'], M=res['M'], events=ev, E=E,
                length_events=le, Mc=Mc, masked=why, column_class=cl, Mx=Mx, w=w)
def prepare_restricted(ref, copies, project, w=W, min_carriers=P4.MINCAR, min_share=P4.MINSHARE):
    """RESTRICTED length first (SATCHAIN_LENGTHFIRST=2): the copy matrix is the OLD projection (project = denovo_final.project, unit
    cost, its own rotation rule); the insertion-keeping affine alignment is used ONLY to call the indel events and to measure the copy
    lengths. Masked on the old matrix: variable columns inside a called deletion or within w bp of a called event carried by the copies
    that differ there (r2 >= 0.5); every column inside a called deletion carried by >= 5 % of the copies; and 'shift-only' columns
    (variable in the old matrix but not in the affine one: made by how the unit-cost alignment placed a gap). Each length event is one
    added character. Same output keys as prepare (M = old matrix, Ma = affine matrix), plus project."""
    res = P4.call_events(ref, copies, min_carriers=min_carriers, min_share=min_share); L = len(res['ref']); n = len(copies)
    ev = [e for e in res['events'] if e['called']]; E = event_matrix(ev, n); thr = length_threshold(L); le = [j for j, e in enumerate(ev) if e['length'] >= thr]
    Mo = np.array([project(ref, s) for s in copies]); Mc, why, cl = mask(Mo, E, ev, L, w)
    va = set(PO.variable_positions(res['M']))
    for c in PO.variable_positions(Mo):
        if c not in va and c not in why: Mc[:, c] = 4; why[c] = ('shift_only', ''); cl[c] = ('shift_only', '', 0.0, '')
    Mx = np.concatenate([Mc, E[:, le].astype(np.int8)], axis=1) if le else Mc
    return dict(ref=res['ref'], L=L, units=res['units'], lengths=np.array([len(u) for u in res['units']]), gaps=res['gaps'], M=Mo, Ma=res['M'], events=ev, E=E,
                length_events=le, Mc=Mc, masked=why, column_class=cl, Mx=Mx, w=w, project=project)
def carries(gap_list, q, e, L):
    """does a gap list (p4_utils.gaps of an oriented sequence q) hold event e? Same tolerances as the merge of call_events."""
    hl = e['length']; hr = 0 if (e['kind'] == 'I' and e['r'] == L) else e['r']
    for k, r, i, l in gap_list:
        if k != e['kind']: continue
        r = 0 if (k == 'I' and r == L) else r; dr = abs(hr - r); dr = min(dr, L - dr)
        if hl < 5:
            if l != hl or dr > 1: continue
        else:
            if abs(l - hl) > max(1, round(0.1 * hl)) or dr > max(2, round(0.1 * hl)): continue
            if k == 'I' and P4.ident(e['sequence'], q[i:i + l]) < 0.8: continue
        return True
    return False
def class_row(P, s):
    """a class consensus on the columns of P['Mx']"""
    ref = P['ref']; q = P4.orient(ref, P4.clean(s)); ev = P4.gaps(ref, q); row = (P['project'](ref, s) if P.get('project') else P4.row_from(ref, q, ev)).copy()
    if P['masked']: row[sorted(P['masked'])] = 4
    ch = np.array([int(carries(ev, q, P['events'][j], P['L'])) for j in P['length_events']], np.int8)
    return np.concatenate([row, ch]) if len(ch) else row
def positional_groups(M, keep, null, kmax=12, minsil=0.30, minor=0.02):
    """the positional split rule of denovo_final.py (top level) on matrix M and its linked columns `keep` (rule as ported in
    p4_relate_definitions.split): average linkage on the share of differing linked columns, k = 2..kmax, finest k within 0.02 of
    the best silhouette, kept when silhouette >= minsil and >= 2 groups hold >= minor of the copies (>= 5 copies).
    Output dict(status, silhouette, k, labels (0 = minor group))."""
    from scipy.cluster.hierarchy import linkage, fcluster
    from scipy.spatial.distance import squareform
    from sklearn.metrics import silhouette_score
    n = M.shape[0]; out = dict(status='no linked positions', silhouette='NA', k=1, labels=np.ones(n, int))
    if len(keep) < 3 or len(keep) <= 2 * null: return out
    K = M[:, keep]; ok = K < 4; Dm = np.zeros((n, n), np.float32)
    for i in range(n):
        both = ok[i] & ok; Dm[i] = ((K[i] != K) & both).sum(1) / np.maximum(both.sum(1), 1)
    Dm = (Dm + Dm.T) / 2; np.fill_diagonal(Dm, 0); Z = linkage(squareform(Dm, checks=False), 'average'); sc = []
    for k in range(2, kmax + 1):
        lab = fcluster(Z, k, 'maxclust')
        if len(set(lab)) > 1: sc.append((float(silhouette_score(Dm, lab, metric='precomputed')), k, lab))
    if not sc: return out
    b = max(sc, key=lambda x: x[0]); b = max((x for x in sc if x[0] >= b[0] - 0.02), key=lambda x: x[1]); out['silhouette'] = round(b[0], 3)
    size = collections.Counter(b[2]); major = [a for a, v in size.most_common() if v >= max(minor * n, 5)]
    if b[0] < minsil or len(major) < 2: out['status'] = 'silhouette below threshold'; return out
    nm = {a: i + 1 for i, a in enumerate(major)}; out.update(status='split', k=len(major), labels=np.array([nm.get(a, 0) for a in b[2]])); return out
def pair_label(P, i1, i2, fix=FIX, submax=SUBMAX, min_group=MING):
    """what separates two groups of copies (index arrays into the copies of P). Rule of p4_relate_definitions (pairs):
    fixed event = called event carried by >= fix (80 %) of one group and <= 20 % of the other; length evidence = a fixed LENGTH event,
    or median copy lengths >= max(3 bp, 2 % of the unit) apart with >= 80 % of one group and <= 20 % of the other beyond the half-way
    length; substitution differences = positions where the two group consensuses differ on the masked matrix.
    category: 'length only' (length evidence, <= submax (1) substitution differences), 'length + substitutions',
    'substitutions only', 'no fixed difference'; 'not labelled (fewer than 8 sampled copies)' when a group is smaller than min_group."""
    i1 = np.asarray(i1, int); i2 = np.asarray(i2, int); L = P['L']; thr = length_threshold(L); E = P['E']; ln = P['lengths']
    out = dict(copies_1=len(i1), copies_2=len(i2), median_length_1='NA', median_length_2='NA', fixed_events='none', fixed_length_events='none', net_length_of_fixed_events_bp=0,
               substitution_differences='NA', length_evidence='none', category='not labelled (fewer than 8 sampled copies)')
    if len(i1) < min_group or len(i2) < min_group: return out
    fx = []
    for j, e in enumerate(P['events']):
        f1 = E[i1, j].mean(); f2 = E[i2, j].mean()
        if (f1 >= fix and f2 <= 1 - fix) or (f2 >= fix and f1 <= 1 - fix): fx.append((e, 1 if f2 > f1 else -1))
    net = sum(s * e['length'] * (1 if e['kind'] == 'I' else -1) for e, s in fx); big = [e for e, s in fx if e['length'] >= thr]
    c1 = PO.consensus(P['Mc'][i1]); c2 = PO.consensus(P['Mc'][i2]); sd = int(((c1 != c2) & (c1 < 4) & (c2 < 4)).sum())
    m1, m2 = int(np.median(ln[i1])), int(np.median(ln[i2])); dm = m2 - m1; sep = False
    if abs(dm) >= thr:
        far2 = np.mean((ln[i2] - m1) * np.sign(dm) >= abs(dm) / 2); far1 = np.mean((ln[i1] - m1) * np.sign(dm) >= abs(dm) / 2); sep = bool(far2 >= fix and far1 <= 1 - fix)
    cat = ('length only' if sd <= submax else 'length + substitutions') if (big or sep) else ('substitutions only' if sd > 0 else 'no fixed difference')
    out.update(median_length_1=m1, median_length_2=m2, fixed_events=';'.join(e['name'] for e, s in fx) or 'none', fixed_length_events=';'.join(f"{e['name']}[{e['type']}]" for e in big) or 'none',
               net_length_of_fixed_events_bp=net, substitution_differences=sd, length_evidence='fixed event' if big else ('lengths apart, no single fixed event' if sep else 'none'), category=cat)
    return out
def length_forms(P, idx, fix=FIX, min_share=0.05, min_n=8):
    """LENGTH FORMS of a group of copies. (1) Its length classes (p4_utils.length_classes: modes >= max(3 bp, 2 %) apart holding
    >= min_share (5 %) of the copies and >= min_n (8) copies). (2) Copies outside every class (an insertion of variable size has no
    mode): chained when consecutive lengths are < max(3 bp, 2 % of the unit) apart; a chain with >= 5 % of the copies and >= 8
    copies is a form 'of variable length' (form length = its median). Output: list of dicts, the form with most copies first
    (= main form): form_length_bp, length_range_bp, kind ('length class' / 'variable length'), copies, share, events_carried
    (called length events carried by >= 80 % of the copies of the form), difference_to_main_form (events fixed between this form
    and the main one, '+' carried by this form only / '-' by the main form only; 'no single event' when none is fixed)."""
    idx = np.asarray(idx, int)
    if not len(idx): return []
    ln = P['lengths'][idx]; md = P4.length_classes(ln, min_share=min_share, min_n=min_n); lb = P4.assign_length_class(ln, md); E = P['E']; thr = length_threshold(P['L']); out = []
    forms = [(int(m), idx[lb == c], 'length class') for c, m in enumerate(md) if (lb == c).any()]
    rest = np.where(lb < 0)[0]
    if len(rest):
        o = rest[np.argsort(ln[rest], kind='stable')]; run = [o[0]]
        for x in list(o[1:]) + [None]:
            if x is not None and ln[x] - ln[run[-1]] < thr: run.append(x); continue
            if len(run) >= max(min_n, min_share * len(idx)): forms.append((int(np.median(ln[run])), idx[np.array(run)], 'variable length'))
            run = [x]
    forms.sort(key=lambda f: -len(f[1])); ev = [(j, e) for j, e in enumerate(P['events']) if e['length'] >= thr]; main = forms[0][1]
    for x, (m, ix, kind) in enumerate(forms):
        car = [e['name'] for j, e in ev if E[ix, j].mean() >= fix]; dif = []
        if x:
            for j, e in ev:
                a, b = E[ix, j].mean(), E[main, j].mean()
                if a >= fix and b <= 1 - fix: dif.append('+' + e['name'])
                elif b >= fix and a <= 1 - fix: dif.append('-' + e['name'])
        out.append(dict(form_length_bp=m, length_range_bp=f"{int(P['lengths'][ix].min())}-{int(P['lengths'][ix].max())}", kind=kind, copies=int(len(ix)), share=round(len(ix) / len(idx), 3), events_carried=';'.join(car) or 'none',
                        difference_to_main_form='main form' if not x else (';'.join(dif) or 'no single event'), difference_to_main_bp=int(m - forms[0][0])))
    return out
def subunits(ref, t_mult=0.80):
    """is the unit n x a shorter period? (p1_utils.period_scan / call_period, threshold t_mult 0.80, no chance cap: it is used only
    to ask the phase test, which is strict on its own). Output (n, boundaries) or (1, None)."""
    if 'N' in ref: return 1, None
    sc = P1.period_scan(ref); n = P1.call_period(sc, len(ref), t_mult)
    return (n, sc[n][1]) if n > 1 else (1, None)
def cons_string(M):
    """consensus of rows as a string on the unit positions ('-' where fewer than half of the copies, or < 3, have a base)"""
    return ''.join('ACGT'[np.bincount(col[col < 4], minlength=4).argmax()] if (col < 4).sum() >= max(3, 0.5 * len(col)) else '-' for col in M.T)
def phase_pair(ref, b, M1, M2):
    """are two groups of copies (rows on the unit positions) the same unit read k sub-units later? p1_utils.phase_test on their
    consensuses (artefact when the shifted reading leaves <= max(1, 2 %) differences, <= 0.34 x the differences in place, which are
    >= 2). Output dict(D0, k, Dk, compared, artefact)."""
    return P1.phase_test(cons_string(M1), cons_string(M2), P1.slot_columns(ref, b), len(b) - 1)
if __name__ == '__main__':
    import random
    rg = random.Random(5); ref = ''.join(rg.choice('ACGT') for _ in range(200)); rot = lambda s, k: s[k:] + s[:k]
    def mut(s, pos): return ''.join(('A' if c != 'A' else 'C') if i in pos else c for i, c in enumerate(s))
    def noise(s):
        i = rg.randrange(len(s)); return s[:i] + rg.choice('ACGT') + s[i + 1:]
    sub = mut(ref, {20, 55, 90, 150, 170, 190}); dele = ref[:100] + ref[140:]
    copies = [rot(noise(ref), rg.randrange(200)) for _ in range(60)] + [rot(noise(dele), rg.randrange(160)) for _ in range(30)] + [P4.rc(rot(noise(sub), rg.randrange(200))) for _ in range(30)]
    P = prepare(ref, copies); assert P['Mx'].shape == (120, 201) and len(P['length_events']) == 1 and P['events'][P['length_events'][0]]['name'] == 'D101-40', [e['name'] for e in P['events']]
    assert all(100 <= c < 140 for c in P['masked']) and len(P['masked']) == 40 and (P['lengths'][60:90] == 160).all()
    cand, keep = PO.linked_positions(P['Mx']); assert sorted(keep) == [20, 55, 90, 150, 170, 190], keep           # the deletion alone is one character: not linked with >= 2 others
    cand0, keep0 = PO.linked_positions(P['M']); assert keep0 == sorted(keep0) and set(keep) == set(keep0)       # (gaps are not bases, so the unmasked affine matrix has no deletion columns either)
    A, Bx, C = np.arange(60), np.arange(60, 90), np.arange(90, 120)
    assert pair_label(P, A, Bx)['category'] == 'length only' and pair_label(P, A, C)['category'] == 'substitutions only' and pair_label(P, Bx, C)['category'] == 'length + substitutions'
    assert pair_label(P, A[:30], A[30:])['category'] == 'no fixed difference' and pair_label(P, A, C[:5])['category'].startswith('not labelled')
    f = length_forms(P, np.arange(90)); assert [x['form_length_bp'] for x in f] == [200, 160] and f[1]['difference_to_main_form'] == '+D101-40' and f[1]['copies'] == 30, f
    P2 = dict(P, lengths=np.array([200] * 60 + list(range(250, 310, 2)) + [200] * 30)); f2 = length_forms(P2, np.arange(120)); assert len(f2) == 2 and f2[1]['kind'] == 'variable length' and f2[1]['copies'] == 30 and f2[1]['length_range_bp'] == '250-308', f2
    r = class_row(P, rot(dele, 33)); assert r[200] == 1 and (r[100:140] == 4).all() and class_row(P, sub)[200] == 0
    mono = ''.join(rg.choice('ACGT') for _ in range(60)); m2 = mut(mono, {10, 30, 50}); unit = mono + m2; n, b = subunits(unit); assert n == 2 and b == [0, 60, 120], (n, b)
    M1 = np.array([[P4.B[c] for c in unit]] * 10, np.int8); M2 = np.array([[P4.B[c] for c in m2 + mono]] * 10, np.int8); t = phase_pair(unit, b, M1, M2)
    assert t['artefact'] and t['D0'] == 6 and t['Dk'] == 0 and not phase_pair(unit, b, M1, np.array([[P4.B[c] for c in mut(unit, {5, 70})]] * 10, np.int8))['artefact']
    import edlib
    def uproj(ref, s):
        best = None
        for q in (s, P4.rc(s)):
            al = edlib.align(ref, q + q, mode='HW', task='locations')
            if best is None or al['editDistance'] < best[0]: best = (al['editDistance'], q, al['locations'][0][0] % len(q))
        _, q, k = best; q = q[k:] + q[:k]; row = np.full(len(ref), 4, np.int8); i = j = 0; num = ''
        for ch in edlib.align(q, ref, mode='NW', task='path')['cigar']:
            if ch.isdigit(): num += ch; continue
            m = int(num); num = ''
            if ch in '=X':
                for _ in range(m): row[j] = P4.B.get(q[i], 4); i += 1; j += 1
            elif ch == 'I': i += m
            else: j += m
        return row
    R = prepare_restricted(ref, copies, uproj); assert R['Mx'].shape == (120, 201) and len(R['length_events']) == 1 and all(100 <= c < 140 or R['masked'][c][0] == 'shift_only' for c in R['masked'])
    assert sorted(PO.linked_positions(R['Mx'])[1]) == [20, 55, 90, 150, 170, 190] and pair_label(R, A, Bx)['category'] == 'length only' and class_row(R, rot(dele, 33))[200] == 1
    print('lengthfirst_utils self-test passed: 15 checks')
