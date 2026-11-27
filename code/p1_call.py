"""p1_call.py (2026-11-17, pattern 1 'hidden multiples', step 2): thresholds, sweep, calls and the sub-unit catalogue.
Reads scan_raw_<G>.tsv / null_raw_<G>.tsv (p1_scan.py).
THRESHOLD T_MULT: a unit is n x p when its adjacent sub-unit identity A_n >= T(p) = max(T_MULT, 99th percentile of the
  dinucleotide-shuffle null of A_n in the sub-unit-length stratum of p). The shortest period = the LARGEST n that passes.
SWEEP: T_MULT 0.50 .. 0.95; per value: units called (complex classes), their confident bp, the share of the two nulls called by the
  same rule (false calls), and two discriminators that do not use A_n: (a) PARTNER = sub-unit 1 is >= the family threshold of its
  length (thresholds.tsv of the de novo build) identical to a supported class consensus of sub-unit length in the same genome;
  (b) LAG = the array of the class has, in the step-03 lag scan of its own genome sequence, a shortest near-best lag (lag_unit_bp)
  within 10 % of p or of a multiple of p below the unit (period seen in the array itself, no consensus involved).
CALLS at T_MULT = TM (default 0.80): slot identity matrix (all pairs, global alignment), hor_order k = smallest divisor of n such
  that all sub-units k slots apart are >= T_PLAIN (default 0.95) identical: k = 1 plain multiple (the monomer tiled n at a time),
  k = n higher-order unit of n diverged sub-units, 1 < k < n = n / k copies of a k-sub-unit higher-order unit. (The final label also
  uses the copies: p1_merge.py.)
SUB-UNIT CATALOGUE: every slot of every called unit against all supported complex class consensuses (circular, both strands,
  length ratio >= 0.7): best class, its family, identity, strand, second-best other family.
Outputs: thresholds_null.tsv, sweep_T_MULT.tsv, calls_<G>.tsv, subunit_catalogue_<G>.tsv
usage: p1_call.py [TM=0.80] [T_PLAIN=0.95]"""
import sys, os, csv, bisect, collections, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p1_common as c
TM = float(sys.argv[1]) if len(sys.argv) > 1 else 0.80; TP = float(sys.argv[2]) if len(sys.argv) > 2 else 0.95
SWEEP = [round(0.50 + 0.05 * i, 2) for i in range(10)]; t0 = time.time()
FSTRATA = ((8, 30), (30, 45), (45, 80), (80, 200), (200, 600), (600, 5000))
def fstr(n):
    for a, b in FSTRATA:
        if a <= n < b: return f'{a}-{b - 1}'
    return 'other'
thr_rows = []; sweep_rows = []
for G in ('Gar', 'Mac'):
    cls = {r['key']: r for r in c.load_classes(G)}
    FT = {r['length_stratum']: float(r['family_threshold']) / 100 for r in csv.DictReader(open(f'{c.DEF}/{G}/thresholds.tsv'), delimiter='\t')}
    fthr = lambda L: FT.get(fstr(L), 0.75 if L >= 80 else max(FT.values()))
    raw = list(csv.DictReader(open(f'{c.OUT}/scan_raw_{G}.tsv'), delimiter='\t'))
    # ---- null thresholds per sub-unit-length stratum
    nul = collections.defaultdict(list); nseq = collections.defaultdict(dict)        # nseq[(null, class, rep)][n] = A
    for r in csv.DictReader(open(f'{c.OUT}/null_raw_{G}.tsv'), delimiter='\t'):
        if r['sequence_type'] != 'complex': continue
        p = int(r['unit_bp']) / int(r['n']); a = float(r['A'])
        nul[(r['null'], c.pstratum(p))].append(a); nseq[(r['null'], r['class'], r['replicate'])][int(r['n'])] = (a, p)
    q99 = {}
    for (nm, st), v in sorted(nul.items()):
        v = np.array(v); q99[(nm, st)] = float(np.quantile(v, 0.99))
        thr_rows.append(f'{G}\t{nm}\t{st}\t{len(v)}\t{np.median(v):.3f}\t{np.quantile(v, 0.95):.3f}\t{np.quantile(v, 0.99):.3f}\t{np.quantile(v, 0.999):.3f}\t{v.max():.3f}')
    cap = {st: np.ceil(100 * max(q99.get(('shuffle2', st), 0), q99.get(('shuffle1', st), 0))) / 100 for st in {k[1] for k in q99}}
    T = lambda p, tm: max(tm, cap.get(c.pstratum(p), 1.0))
    def call(An, L, tm):
        """An: {n: A}; -> largest n passing, or 0"""
        best = 0
        for n, a in An.items():
            if a >= T(L / n, tm) and n > best: best = n
        return best
    # ---- lag evidence + step-02 period per array
    lag = {}; per02 = {}
    for d in (f'{c.V}/out/fClaHyb_{G}_satellites', f'{c.V}/new03_{G}'):
        for r in csv.DictReader(open(d + '/03_array_status.tsv'), delimiter='\t'): lag[r['array_id']] = r
        for r in csv.DictReader(open(d + '/02_satellite_arrays.tsv'), delimiter='\t'): per02[r['array_id']] = r
    def lag_ok(aid, p, L):
        try: lu = float(lag[aid]['lag_unit_bp'])
        except (KeyError, ValueError): return None
        if p < 30: return None                      # step-03 lag scan starts at 30 bp
        return int(any(abs(lu - m * p) <= 0.10 * m * p for m in range(1, 9) if m * p < 0.9 * L))
    # ---- partner search (cached): targets = supported complex classes, sorted by length
    tg = sorted((r for r in cls.values() if r['sequence_type'] == 'complex'), key=lambda r: len(r['sequence'])); tl = [len(r['sequence']) for r in tg]
    cache = {}
    def partners(key, seg, L):
        """best class per family for one sub-unit; targets within the 0.7 length band of the sub-unit and shorter than 0.7 x the unit"""
        ck = (key, seg)
        if ck in cache: return cache[ck]
        n = len(seg); lo = bisect.bisect_left(tl, 0.7 * n); hi = bisect.bisect_right(tl, min(n / 0.7, 0.7 * L)); best = {}
        for j in range(lo, hi):
            t = tg[j]
            if t['key'] == key: continue
            v, sd = c.circ_id(seg, t['sequence'], 0.55)
            if v > best.get(t['family'], (0,))[0]: best[t['family']] = (v, t['key'], sd, len(t['sequence']))
        cache[ck] = sorted(((v, f, k, sd, tlen) for f, (v, k, sd, tlen) in best.items()), reverse=True)[:3]
        return cache[ck]
    A = {}; cut = {}
    for r in raw:
        A[r['class']] = {n: float(r[f'A{n}']) for n in c.NS if r[f'A{n}'] != 'NA'}
        cut[r['class']] = {n: [int(x) for x in r[f'cut{n}'].split(',')] for n in c.NS if r[f'cut{n}'] != 'NA'}
    cx = [r for r in raw if r['sequence_type'] == 'complex']; nnull = collections.Counter(k[0] for k in nseq)
    # ---- sweep
    for tm in SWEEP:
        called = [(r, call(A[r['class']], int(r['unit_bp']), tm)) for r in cx]; called = [(r, n) for r, n in called if n]
        fc = {nm: sum(1 for (m, _, _), An in nseq.items() if m == nm and any(a >= T(p, tm) for a, p in An.values())) / max(1, nnull[nm]) for nm in ('shuffle1', 'shuffle2')}
        npart = nlag = nlagt = 0
        for r, n in called:
            k = r['class']; s = cls[k]['sequence']; b = cut[k][n]; seg = s[b[0]:b[1]]; pr = partners(k, seg, len(s))
            if pr and pr[0][0] >= fthr(len(seg)): npart += 1
            lo_ = lag_ok(k.split('|')[0], len(s) / n, len(s))
            if lo_ is not None: nlagt += 1; nlag += lo_
        bp = sum(int(r['good_bp']) for r, _ in called)
        nc = sum(1 for r in cx if any(a >= tm for a in A[r['class']].values()))
        fnc = {nm: sum(1 for (m, _, _), An in nseq.items() if m == nm and any(a >= tm for a, p in An.values())) / max(1, nnull[nm]) for nm in ('shuffle1', 'shuffle2')}
        sweep_rows.append(f"{G}\t{tm:.2f}\t{len(cx)}\t{len(called)}\t{bp}\t{fc['shuffle1']:.4f}\t{fc['shuffle2']:.4f}\t{fc['shuffle2'] * len(cx) / max(1, len(called)):.3f}\t"
                          f"{npart}\t{npart / max(1, len(called)):.3f}\t{nlagt}\t{nlag}\t{nlag / max(1, nlagt):.3f}\t{nc}\t{fnc['shuffle1']:.4f}\t{fnc['shuffle2']:.4f}")
        print(G, 'sweep', tm, len(called), f'{time.time() - t0:.0f} s', flush=True)
    # ---- calls at TM and the sub-unit catalogue
    with open(f'{c.OUT}/calls_{G}.tsv', 'w', newline='\n') as fh, open(f'{c.OUT}/subunit_catalogue_{G}.tsv', 'w', newline='\n') as fs:
        fh.write('class\tarray_id\tfamily\tsubfamily\tletter\tsequence_type\tis_family_representative\tunit_bp\tgood_bp\tn\tsubunit_bp\tA_n\tthreshold_used\tboundaries\t'
                 'slot_identity_min\tslot_identity_mean\tslot_identity_max\thor_order\tslot_identities\ttract_motif_bp\ttract_bp\tA_all\t'
                 'best_monomer_family\tbest_monomer_class\tbest_monomer_unit_bp\tsubunit_identity_to_it_mean\tsubunit_identity_to_it_min\tfamily_threshold_at_subunit_length\tslots_matching\tfamilies_matched\t'
                 'step02_period_bp\tstep02_primitive_period_bp\tstep02_period_status\tstep03_seed_period_bp\tstep03_lag_best_bp\tstep03_lag_unit_bp\tlag_supports_subunit\tclass_kind\n')
        fs.write('class\tfamily\tn\tslot\tstart0\tend\tlength_bp\tbest_class\tbest_family\tidentity\tstrand\tbest_class_unit_bp\tfamily_threshold\tsame_family_call\tsecond_family\tsecond_identity\tsequence\n')
        reps = {r['representative'] for r in csv.DictReader(open(f'{c.DEF}/{G}/families.tsv'), delimiter='\t')}
        for r in raw:
            k = r['class']; R = cls[k]; s = R['sequence']; L = len(s); aid = k.split('|')[0]
            n = call(A[k], L, TM) if r['sequence_type'] == 'complex' else 0
            p2 = per02.get(aid, {}); l3 = lag.get(aid, {})
            tail = f"{p2.get('period_mode_bp', 'NA')}\t{p2.get('primitive_period_bp', 'NA')}\t{p2.get('period_mode_status', 'NA')}\t{l3.get('seed_period_bp', 'NA')}\t{l3.get('lag_best_bp', 'NA')}\t{l3.get('lag_unit_bp', 'NA')}"
            base = f"{k}\t{aid}\t{R['family']}\t{R['subfamily']}\t{R['letter']}\t{r['sequence_type']}\t{int(k in reps)}\t{L}\t{R['good_bp']}"
            aall = ';'.join(f'{m}:{a:.3f}' for m, a in A[k].items())
            if not n:
                fh.write(f"{base}\t1\t{L}\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\t{r['tract_motif_bp']}\t{r['tract_bp']}\t{aall}\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\t{tail}\tNA\t{R['kind']}\n"); continue
            b = cut[k][n]; seg, M = c.slot_matrix(s, b); off = M[np.triu_indices(n, 1)]; hor = n
            for kk in range(1, n):
                if n % kk == 0 and all(M[i, (i + kk) % n] >= TP for i in range(n)): hor = kk; break
            hits = collections.Counter(); ids = collections.defaultdict(list); bestc = {}
            for i, sg in enumerate(seg):
                pr = partners(k, sg, L); th = fthr(len(sg))
                if pr:
                    v, f, tk, sd, tlen = pr[0]; ok = int(v >= th); sec = pr[1] if len(pr) > 1 else (0, 'none')
                    if ok: hits[f] += 1
                    ids[f].append(v); bestc.setdefault(f, (tk, tlen))
                    fs.write(f"{k}\t{R['family']}\t{n}\t{i + 1}\t{b[i]}\t{b[i + 1]}\t{len(sg)}\t{tk}\t{f}\t{v:.3f}\t{sd}\t{tlen}\t{th:.2f}\t{ok}\t{sec[1]}\t{sec[0]:.3f}\t{sg}\n")
                else: fs.write(f"{k}\t{R['family']}\t{n}\t{i + 1}\t{b[i]}\t{b[i + 1]}\t{len(sg)}\tnone\tnone\t0\t.\t0\t{th:.2f}\t0\tnone\t0\t{sg}\n")
            if ids:
                f = max(ids, key=lambda f: (hits[f], len(ids[f]), np.mean(ids[f])))
                mono = f"{f}\t{bestc[f][0]}\t{bestc[f][1]}\t{np.mean(ids[f]):.3f}\t{np.min(ids[f]):.3f}\t{fthr(L / n):.2f}\t{hits[f]}\t{';'.join(f'{a}:{b_}' for a, b_ in hits.most_common()) or 'none'}"
            else: mono = f'none\tnone\t0\t0\t0\t{fthr(L / n):.2f}\t0\tnone'
            lo_ = lag_ok(aid, L / n, L)
            fh.write(f"{base}\t{n}\t{L / n:.1f}\t{A[k][n]:.3f}\t{T(L / n, TM):.2f}\t{','.join(map(str, b))}\t{off.min():.3f}\t{off.mean():.3f}\t{off.max():.3f}\t{hor}\t"
                     f"{';'.join(f'{i + 1}-{j + 1}:{M[i, j]:.3f}' for i in range(n) for j in range(i + 1, n))}\t{r['tract_motif_bp']}\t{r['tract_bp']}\t{aall}\t{mono}\t{tail}\t{'NA' if lo_ is None else lo_}\t{R['kind']}\n")
    print(G, 'calls written', f'{time.time() - t0:.0f} s', flush=True)
with open(f'{c.OUT}/thresholds_null.tsv', 'w', newline='\n') as fh:
    fh.write('genome\tnull\tsubunit_length_stratum_bp\tn_values\tmedian_A\tq95\tq99\tq999\tmax\n' + '\n'.join(thr_rows) + '\n')
with open(f'{c.OUT}/sweep_T_MULT.tsv', 'w', newline='\n') as fh:
    fh.write('genome\tT_MULT\tcomplex_classes\tunits_called\tconfident_bp_called\tnull_shuffle1_called_share\tnull_shuffle2_called_share\texpected_false_share_of_calls\t'
             'with_partner\tpartner_share\tlag_testable\tlag_supported\tlag_share\tunits_called_without_null_cap\tnull_shuffle1_called_share_without_cap\tnull_shuffle2_called_share_without_cap\n' + '\n'.join(sweep_rows) + '\n')
