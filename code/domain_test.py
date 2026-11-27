"""domain_test.py (2026-11-23): Sat03 vs AC-rich sequence domains on a common bp axis, per Sat03-dominated locus (Mac; Gar comparison).
v4.9 coordinates; v4.9b pending. Observation + classification only; no mechanism, territory or ancestry is inferred.
Input: RESULTS/MULTISCALE_FEATURES_v49_2026-11-23.tsv.gz (one table; mst_build_table.py). usage: python -I domain_test.py (no arguments)

SEGMENTS (per locus window = locus span +-20 kb)
  S = catalogue runs of family MacSat03 / GarSat03 (layer RUN; all arrays in the window).
  A = (AC)n dinucleotide tracts >= 20 bp from the genome sequence scan (layer ACSEQ, motif AC = AC/CA/GT/TG). (AG)n is reported, not used.
MEASURES
  inside_share      = A bp overlapping S runs / A bp (within-run overlap); n_A_inside = A tracts with >= 50 % of their bp inside S.
  order             = S runs and the A tracts NOT inside S, sorted by start; a domain = maximal stretch of consecutive same-class segments.
  transitions       = number of S<->A class switches along that order; transitions_per_kb = transitions / (last end - first start) kb.
  domain lengths    = span (first start .. last end) of each S and A domain; medians reported.
  nn distance       = per A tract outside S, bp to the nearest S run edge (median); per S run, bp to the nearest A tract (median).
  orientation       = A tract strand ((AC)n '+' / (GT)n '-' on the reference) x strand of the nearest S run; share '+' (same relative reading).
  A spacing reg.    = share of A-domain start-to-start spacings within +-25 % of their median (same tolerance as the P class rule).
  E                 = provisional v4 E calls in the window: share inside S runs / inside A-domain spans / elsewhere; median bp to the nearest
                      S|A domain boundary (boundary = facing edges of two consecutive domains of different class).
CLASS RULE (first that fires; stated before looking at the controls)
  no AC-rich domain : < 3 A tracts or < 200 A bp in the window
  intermixed        : inside_share >= 0.5
  alternating       : >= 3 A domains and transitions >= 5        (regular when A spacing regularity >= 0.7)
  adjacent-domains  : 1 <= transitions <= 4
CONTROLS
  orientation test: two-sided exact binomial of the same-reading share against 0.5 (the NEG- keeps strands, so it does not test this).
  class_specific_vs_NEG = yes when < 5 % of NEG- permutations get the same class; interpretation_vs_NEG lists the measures outside NEG-
       (two-sided empirical P <= 0.05; P floor 1/201 = 0.005).
  NEG- local relocation (200 per locus, seed 20261123): S runs fixed; every A tract keeps its length and strand and is placed uniformly at
       random in the same window without overlapping the other relocated tracts (class abundance, segment lengths, locus, strand kept).
       Reported: null mean and 2.5-97.5 % of inside_share, transitions, nA domains, median nn distance; two-sided empirical P; share of
       permutations called each class by the same rule.
  POS- synthetic loci (50 each, Mac Sat03 run lengths and Mac (AC)n tract lengths resampled): adjacent (Sat03 block then AC block),
       alternating (Sat03 runs separated by ~10-kb interruptions each holding an AC cluster), intermixed (AC tracts inside Sat03 runs);
       plus noisy versions with 10 % of the A tracts placed at random. Reported: share called each class."""
import os, sys, collections, random, bisect
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from mst_common import *

FLANK = 20000; NPERM = 200; NPOS = 50
CLASSES = ['adjacent-domains', 'alternating', 'intermixed', 'no AC-rich domain']


def inside_bp(a, b, S):
    return sum(max(0, min(b, y) - max(a, x)) for x, y, _ in S if x < b and y > a)


def measure(S, A, E=None):
    """S = [(start, end, strand)], A = [(start, end, strand)] -> dict of measures + class"""
    S = sorted(S); A = sorted(A); m = {}
    Abp = sum(b - a for a, b, _ in A); ins = sum(inside_bp(a, b, S) for a, b, _ in A)
    m['n_S'] = len(S); m['S_bp'] = sum(b - a for a, b, _ in S); m['n_A'] = len(A); m['A_bp'] = Abp
    m['inside_share'] = round(ins / Abp, 3) if Abp else 0.0
    outA = [x for x in A if inside_bp(x[0], x[1], S) < 0.5 * (x[1] - x[0])]; m['n_A_inside'] = len(A) - len(outA)
    seg = sorted([(a, b, 'S', s) for a, b, s in S] + [(a, b, 'A', s) for a, b, s in outA])
    doms = []
    for a, b, c, s in seg:
        if doms and doms[-1][2] == c: doms[-1][1] = max(doms[-1][1], b); doms[-1][3] += 1
        else: doms.append([a, b, c, 1])
    m['transitions'] = max(0, len(doms) - 1)
    span = (seg[-1][1] - seg[0][0]) / 1e3 if seg else 0
    m['transitions_per_kb'] = round(m['transitions'] / span, 4) if span else 0.0
    m['n_S_domains'] = sum(1 for d in doms if d[2] == 'S'); m['n_A_domains'] = sum(1 for d in doms if d[2] == 'A')
    m['S_domain_bp_median'] = int(np.median([d[1] - d[0] for d in doms if d[2] == 'S'])) if m['n_S_domains'] else ''
    m['A_domain_bp_median'] = int(np.median([d[1] - d[0] for d in doms if d[2] == 'A'])) if m['n_A_domains'] else ''
    m['A_domain_bp_max'] = max([d[1] - d[0] for d in doms if d[2] == 'A'], default='')
    st = [d[0] for d in doms if d[2] == 'A']; sp = np.diff(st)
    if len(sp) >= 2:
        med = float(np.median(sp)); m['A_domain_spacing_median'] = int(med); m['A_spacing_regularity'] = round(float(np.mean(np.abs(sp - med) <= 0.25 * med)), 3)
    else: m['A_domain_spacing_median'] = ''; m['A_spacing_regularity'] = ''
    se = sorted([x for a, b, _ in S for x in (a, b)])
    def near_S(a, b):
        if not S: return None, '.'
        best = min(S, key=lambda r: 0 if (r[0] < b and r[1] > a) else min(abs(a - r[1]), abs(r[0] - b)))
        d = 0 if (best[0] < b and best[1] > a) else min(abs(a - best[1]), abs(best[0] - b)); return d, best[2]
    nn = [near_S(a, b)[0] for a, b, _ in outA]; m['A_to_S_nn_median'] = int(np.median(nn)) if nn else ''
    if A:
        Ast = sorted(x for a, b, _ in A for x in (a, b))
        dS = []
        for a, b, _ in S:
            i = bisect.bisect_left(Ast, a); c = [abs(Ast[j] - a) for j in (i - 1, i) if 0 <= j < len(Ast)] + [abs(Ast[j] - b) for j in (bisect.bisect_left(Ast, b) - 1, bisect.bisect_left(Ast, b)) if 0 <= j < len(Ast)]
            dS.append(0 if any(x < b and y > a for x, y, _ in A) else min(c))
        m['S_to_A_nn_median'] = int(np.median(dS)) if dS else ''
    else: m['S_to_A_nn_median'] = ''
    rel = []
    for a, b, s in A:
        _, ss = near_S(a, b)
        if s in '+-' and ss in '+-': rel.append(s == ss)
    m['A_same_orientation_share'] = round(float(np.mean(rel)), 3) if rel else ''
    m['A_orientation_n'] = len(rel); m['A_orientation_binom_P'] = binom2(sum(rel), len(rel)) if rel else ''
    m['class'] = classify(m)
    if E is not None:
        bnd = []
        for i in range(len(doms) - 1): bnd += [doms[i][1], doms[i + 1][0]]
        cnt = collections.Counter(); db = []
        for a, b, st_ in E:
            mid = (a + b) // 2
            if any(x <= mid < y for x, y, _ in S): cnt['in_S'] += 1
            elif any(d[0] <= mid < d[1] for d in doms if d[2] == 'A'): cnt['in_A_domain'] += 1
            else: cnt['elsewhere'] += 1
            if bnd: db.append(min(abs(mid - x) for x in bnd))
        m['n_E'] = len(E); m['E_in_S'] = cnt['in_S']; m['E_in_A_domain'] = cnt['in_A_domain']; m['E_elsewhere'] = cnt['elsewhere']
        m['E_to_boundary_median'] = int(np.median(db)) if db else ''
    return m


def binom2(k, n):
    """two-sided exact binomial P against 0.5"""
    from math import comb
    pk = [comb(n, i) / 2 ** n for i in range(n + 1)]; return round(min(1.0, sum(p for p in pk if p <= pk[k] * (1 + 1e-9))), 6)


def classify(m):
    if m['n_A'] < 3 or m['A_bp'] < 200: return 'no AC-rich domain'
    if m['inside_share'] >= 0.5: return 'intermixed'
    if m['n_A_domains'] >= 3 and m['transitions'] >= 5: return 'alternating'
    if 1 <= m['transitions'] <= 4: return 'adjacent-domains'
    return 'no AC-rich domain'


def relocate(A, lo, hi, rng):
    out = []; occ = []
    for a, b, s in sorted(A, key=lambda x: -(x[1] - x[0])):
        L = b - a
        for _ in range(200):
            x = rng.randrange(lo, max(lo + 1, hi - L))
            if not any(x < q and x + L > p for p, q in occ): break
        occ.append((x, x + L)); out.append((x, x + L, s))
    return out


def synth(kind, rng, Slens, Alens, noise=0.0):
    nS = 20; nA = 150; S = []; A = []
    sl = [rng.choice(Slens) for _ in range(nS)]; al = [rng.choice(Alens) for _ in range(nA)]
    if kind == 'adjacent':
        x = 0
        for L in sl: S.append((x, x + L, '+')); x += L + 1000
        x += 5000
        for L in al: A.append((x, x + L, '+')); x += L + rng.randrange(20, 300)
    elif kind == 'alternating':
        x = 0; per = nA // nS
        for i, L in enumerate(sl):
            S.append((x, x + L, '+')); x += L; y = x + 500
            for L2 in al[i * per:(i + 1) * per]: A.append((y, y + L2, '+')); y += L2 + rng.randrange(20, 300)
            x += 10000
    else:
        x = 0
        for L in sl: S.append((x, x + L, '+')); x += L + 10000
        for L2 in al:
            r = rng.choice(S); p = rng.randrange(r[0], max(r[0] + 1, r[1] - L2)); A.append((p, p + L2, '+'))
    if noise:
        hi = max(max(b for _, b, _ in S), max(b for _, b, _ in A)); k = int(noise * len(A)); rng.shuffle(A)
        A = A[k:] + [(p, p + (b - a), s) for (a, b, s) in A[:k] for p in [rng.randrange(0, hi)]]
    return S, A


def main():
    T = collections.defaultdict(list)
    for r in read_tsv(TABLE):
        if r['layer'] in ('LOCUS', 'RUN', 'ACSEQ', 'E'): r['start0'] = int(r['start0']); r['end'] = int(r['end']); T[(r['species'], r['layer'])].append(r)
    rng = random.Random(SEED); allrows = {}; Slens = []; Alens = []
    for G in ('Mac', 'Gar'):
        rows = []
        for L in sorted([r for r in T[(G, 'LOCUS')] if is_sat03(r['family'])], key=lambda r: (lgkey(r['chrom']), r['start0'])):
            c = L['chrom']; lo, hi = L['start0'] - FLANK, L['end'] + FLANK
            S = [(r['start0'], r['end'], r['strand']) for r in T[(G, 'RUN')] if r['chrom'] == c and is_sat03(r['family']) and r['end'] > lo and r['start0'] < hi]
            acs = [r for r in T[(G, 'ACSEQ')] if r['chrom'] == c and r['end'] > lo and r['start0'] < hi]
            A = [(r['start0'], r['end'], r['strand']) for r in acs if r['family'] == 'AC']
            E = [(r['start0'], r['end'], r['status']) for r in T[(G, 'E')] if r['chrom'] == c and r['end'] > lo and r['start0'] < hi]
            m = measure(S, A, E)
            if G == 'Mac': Slens += [b - a for a, b, _ in S]; Alens += [b - a for a, b, _ in A]
            nulls = collections.defaultdict(list); ncls = collections.Counter()
            for _ in range(NPERM):
                q = measure(S, relocate(A, lo, hi, rng)); ncls[q['class']] += 1
                for k in ('inside_share', 'transitions', 'n_A_domains', 'A_to_S_nn_median'):
                    if q[k] != '': nulls[k].append(float(q[k]))
            row = dict(species=G, locus_id=L['label'], chrom=c, start0=L['start0'], end=L['end'], window=f'{lo}-{hi}', arch_class=L['status'], domain_class=m['class'])
            row.update({k: v for k, v in m.items() if k != 'class'})
            row['n_AG_tracts'] = sum(1 for r in acs if r['family'] == 'AG'); row['AG_bp'] = sum(r['end'] - r['start0'] for r in acs if r['family'] == 'AG')
            row['E_module_support'] = sum(1 for e in E if e[2] == E_STATUS_ORDER[0])
            for k in ('inside_share', 'transitions', 'n_A_domains', 'A_to_S_nn_median'):
                v = np.array(nulls[k]); o = m[k]
                if len(v) and o != '':
                    mu = v.mean(); p = (1 + np.sum(np.abs(v - mu) >= abs(float(o) - mu))) / (len(v) + 1)
                    row[f'NEG_{k}_mean'] = round(float(mu), 3); row[f'NEG_{k}_95'] = f'{np.percentile(v, 2.5):.3g}-{np.percentile(v, 97.5):.3g}'; row[f'NEG_{k}_P'] = round(float(p), 4)
                else: row[f'NEG_{k}_mean'] = row[f'NEG_{k}_95'] = row[f'NEG_{k}_P'] = ''
            row['NEG_class_shares'] = ';'.join(f'{k}:{ncls[k] / NPERM:.2f}' for k in CLASSES if ncls[k])
            same = ncls[m['class']] / NPERM; row['NEG_same_class_share'] = round(same, 3); row['class_specific_vs_NEG'] = 'yes' if same < 0.05 else 'no'
            def side(k, lo_hi):
                o, mu, P = m[k], row[f'NEG_{k}_mean'], row[f'NEG_{k}_P']
                if o == '' or mu == '' or P > 0.05: return None
                return lo_hi[0] if float(o) < mu else lo_hi[1]
            notes = []
            x = side('inside_share', ('AC tracts excluded from Sat03 runs (inside share below NEG-)', 'AC tracts enriched inside Sat03 runs'))
            if x: notes.append(x)
            x = side('A_to_S_nn_median', ('AC tracts closer to Sat03 run edges than NEG-', 'AC tracts farther from Sat03 runs than NEG-'))
            if x: notes.append(x)
            x = side('transitions', ('fewer S/A transitions than NEG-', 'more S/A transitions than NEG-'))
            notes.append(x if x else 'S/A transition count not different from NEG- (given the fixed Sat03 run layout)')
            if m['A_orientation_binom_P'] != '' and m['A_orientation_binom_P'] <= 0.05:
                notes.append(f"AC tract orientation coupled to the nearest Sat03 run (same-reading share {m['A_same_orientation_share']}, binomial P {m['A_orientation_binom_P']:.2g})")
            if not E: notes.append('no provisional v4 E call in the window')
            row['interpretation_vs_NEG'] = '; '.join(notes)
            rows.append(row); print(G, L['label'], L['status'], m['class'], m['n_A'], m['inside_share'], m['transitions'], row['NEG_class_shares'], flush=True)
        allrows[G] = rows
        write_tsv(f'{RES}/DOMAINS_{G}_2026-11-23.tsv', rows, comments=[f'DOMAINS_{G}_2026-11-23 ({STAMP}); Sat03 (S) vs (AC)n (A) domains per {G}Sat03-dominated locus; definitions and class rule: code/domain_test.py docstring.',
                                                                    f'NEG- = A tracts relocated uniformly in the window ({NPERM} per locus, seed {SEED}); E = provisional v4 calls. Observation only: no mechanism, territory or ancestry.'])
    # POS- controls
    prng = random.Random(SEED + 1); ctl = []
    for kind in ('adjacent', 'alternating', 'intermixed'):
        for noise in (0.0, 0.1):
            cl = collections.Counter(measure(*synth(kind, prng, Slens, Alens, noise))['class'] for _ in range(NPOS))
            exp = {'adjacent': 'adjacent-domains', 'alternating': 'alternating', 'intermixed': 'intermixed'}[kind]
            ctl.append(dict(control=f'POS-{kind}' + (' (10 % noise)' if noise else ''), n=NPOS, expected=exp, recall=round(cl[exp] / NPOS, 2), **{k: cl[k] for k in CLASSES}))
    for G in ('Mac', 'Gar'):
        agg = collections.Counter()
        for r in allrows[G]:
            for kv in r['NEG_class_shares'].split(';'):
                if kv: k, v = kv.split(':'); agg[k] += float(v) * NPERM
        n = sum(agg.values())
        ctl.append(dict(control=f'NEG-relocation {G} (all loci pooled)', n=int(n), expected='(null)', recall='', **{k: int(agg[k]) for k in CLASSES}))
        obs = collections.Counter(r['domain_class'] for r in allrows[G])
        ctl.append(dict(control=f'OBSERVED {G}', n=len(allrows[G]), expected='', recall='', **{k: obs[k] for k in CLASSES}))
    write_tsv(f'{RES}/DOMAIN_CONTROLS_2026-11-23.tsv', ctl, ['control', 'n', 'expected', 'recall'] + CLASSES,
              comments=[f'DOMAIN_CONTROLS_2026-11-23 ({STAMP}): POS- synthetic loci ({NPOS} each, Mac Sat03 run lengths + Mac (AC)n tract lengths), NEG- local relocation pooled over loci, and observed class counts.'])
    for r in ctl: print(r)


if __name__ == '__main__':
    main()
