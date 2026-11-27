"""epm_scales_v2.py (2026-11-23, revision v2) - four nested scales per SAT-E association:
SAT family -> SAT monomer period (independent of E) -> primitive motif + minimal primitive period -> tract length (motif copies n, bp)
-> E family -> E-to-E module period. Reads the v1 lane outputs (E_PERIOD_TABLE, MODULE_TEST_RUNS) + SatChain step-03 / family files.
Writes RESULTS/SAT_E_SCALES_v2_2026-11-23.tsv, RESULTS/E_MINIMAL_PERIOD_v2_2026-11-23.tsv.gz, RESULTS/_scales_v2.pkl.gz (figure input).
usage: python -I epm_scales_v2.py

Definitions
  minimal_primitive_period_bp = length of the primitive motif (smallest unit whose repetition gives the motif: (A)n = 1, (AC)n = 2,
      (ACAC)n -> AC = 2). Local units > 12 bp are re-read from the genome (majority unit at the fitted lag) and reduced the same way.
      The fitted lag is kept in host_local_period_bp (lag_period_bp in this table).
  SAT monomer period (independent of E): named SAT family -> length of the family representative consensus
      (out/fClaHyb_<G>_satellites/04_satellite_family_consensuses.fa) and the nomenclature unit_bp_median; per run -> the step-03 monomer
      class with most bp inside the run (03_monomer_copies.tsv, its consensus_length_bp). Generic SatMicro / SatLowC hosts:
      'none (microsatellite bucket)' (the run-level step-03 class is still listed in its own column). The E module period is never used.
  tract n = intervening tract bp (end-to-start, consecutive copies of the same E family in the run, start-to-start <= 3 x module period)
      / minimal primitive period of the run's modal motif.
  module period = median start-to-start (MODULE_TEST_RUNS M); S = share of distances on k x M (k 1-3); module_call from v1 test.
  module_vs_monomer: 'equal' when |M - P| <= 0.05 P; 'divides (P = k x M)' when k = round(P / M) >= 2 and |k M - P| <= 0.05 P;
      'multiple (M = k x P)' likewise with M > P; else 'unrelated'; 'no monomer' when P is absent. Reported only, nothing inferred.
"""
import os, sys, pickle, gzip, collections, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from epm_common import *
t0 = time.time()
def log(*a): print(f'[{time.time() - t0:6.1f}s]', *a, flush=True)
NOM = f'{V9}/run/runs_of_record/satellite_family_nomenclature.tsv'


def generic(f): return 'SatMicro_' in f or 'SatLowC_' in f


def base_arr(a): return a.split('~')[0]


def relation(M, P):
    if not P or not M or M != M: return 'no monomer'
    if abs(M - P) <= 0.05 * P: return 'equal'
    if P > M:
        k = round(P / M)
        if k >= 2 and abs(k * M - P) <= 0.05 * P: return f'divides (P = {k} x M)'
    else:
        k = round(M / P)
        if k >= 2 and abs(k * P - M) <= 0.05 * M: return f'multiple (M = {k} x P)'
    return 'unrelated'


def fasta_lengths(path):
    out = {}; name = None; L = 0
    for l in open(path, encoding='utf-8'):
        if l.startswith('>'):
            if name: out[name] = L
            name = l[1:].split()[0]; L = 0
        else: L += len(l.strip())
    if name: out[name] = L
    return out


def q(v, p): return float(np.percentile(v, p)) if len(v) else float('nan')


def main():
    rows = read_tsv(f'{RES}/E_PERIOD_TABLE_2026-11-23.tsv.gz'); log('copies', len(rows))
    units = {(u['species'], u['SAT_run'], u['E_family'], u['direct_run_overlap']): u for u in read_tsv(f'{RES}/MODULE_TEST_RUNS_2026-11-23.tsv')}
    nom = {r['family']: r for r in read_tsv(NOM)}
    famlen = {}
    for G in GENOMES: famlen.update(fasta_lengths(f'{STEP03.format(G=G)}/04_satellite_family_consensuses.fa'))
    # ---- minimal primitive period per copy (re-read > 12-bp local units) ----
    need = collections.defaultdict(list)
    for r in rows:
        m = r['host_primitive_motif']
        if m.endswith('-bp unit'): need[(r['species'], r['LG'])].append(r)
        r['minimal_motif'] = m if (m and m != 'none' and not m.endswith('unit')) else ''
    log('copies with local unit > 12 bp:', sum(len(v) for v in need.values()))
    seqcache = {}
    for (G, c), lst in sorted(need.items()):
        sb = Fai(G).chrom(c); a_all = encode(sb); L = len(a_all)
        em = np.zeros(L, bool)
        for r in rows:
            if r['species'] == G and r['LG'] == c: em[int(r['E_start']):int(r['E_end'])] = True
        for r in lst:
            s, e = int(r['E_start']), int(r['E_end']); p = int(r['host_local_period_bp'])
            w0, w1 = max(0, s - WIN), min(L, e + WIN)
            u = unit_consensus(a_all[w0:w1], ~em[w0:w1], p); pr = primitive(u)
            r['minimal_motif'] = canon(pr) if len(pr) <= 12 else f'{len(pr)}-bp unit'
            r['_unit_seq'] = u
        del sb, a_all, em
    for r in rows:
        m = r['minimal_motif']
        r['minimal_primitive_period_bp'] = (len(m) if m and not m.endswith('unit') else (int(m.split('-')[0]) if m else ''))
    write_tsv(f'{RES}/E_MINIMAL_PERIOD_v2_2026-11-23.tsv.gz',
              [dict(species=r['species'], LG=r['LG'], E_start=r['E_start'], E_end=r['E_end'], E_family=r['E_family'], SAT_run=r['SAT_run'],
                    host_primitive_motif_v1=r['host_primitive_motif'], lag_period_bp=r['host_local_period_bp'], minimal_motif=r['minimal_motif'],
                    minimal_primitive_period_bp=r['minimal_primitive_period_bp']) for r in rows],
              comments=[f'E_MINIMAL_PERIOD_v2_2026-11-23 ({STAMP}). minimal_primitive_period_bp = length of the primitive motif; lag_period_bp = '
                        'fitted lag of v1 (kept for reference). Local units > 12 bp re-read from the genome and reduced to their primitive.'])
    log('minimal periods done')
    # ---- run-level step-03 dominant class (all E-bearing arrays) ----
    cat = {G: {r['run_id']: r for r in read_tsv(CAT59.format(G=G))} for G in GENOMES}
    runs_of_arr = collections.defaultdict(set)
    for r in rows: runs_of_arr[(r['species'], base_arr(r['SAT_array']))].add(r['SAT_run'])
    runiv = {}
    for (G, a), rs in runs_of_arr.items():
        runiv[(G, a)] = [(cat[G][x]['chrom'], int(cat[G][x]['start0']), int(cat[G][x]['end']), x) for x in rs if x in cat[G]]
    clen = {}; tally = collections.defaultdict(collections.Counter); mono100 = collections.defaultdict(list)
    for G in GENOMES:
        for r in read_tsv(f'{STEP03.format(G=G)}/03_array_consensus.tsv'):
            if (G, r['array_id']) in runiv: clen[(G, r['array_id'], r['monomer_class'])] = int(r['consensus_length_bp'])
        with open(f'{STEP03.format(G=G)}/03_monomer_copies.tsv', encoding='utf-8') as fh:
            h = fh.readline().rstrip('\n').split('\t'); ix = {k: i for i, k in enumerate(h)}
            ia, i0, i1, im = ix['array_id'], ix['genomic_start_0based'], ix['genomic_end'], ix['monomer_class']
            for line in fh:
                f = line.split('\t', im + 2)
                iv = runiv.get((G, f[ia]))
                if not iv: continue
                s0, s1 = int(f[i0]), int(f[i1]); cl = f[im]; L = clen.get((G, f[ia], cl), 0)
                for chrom, a0, a1, run in iv:
                    o = min(s1, a1) - max(s0, a0)
                    if o > 0:
                        tally[(G, run)][(cl, L)] += o
                        if L >= 100: mono100[(G, run)].append((s0, s1, cl, L))
        log(G, 'step-03 streamed')
    run_mono = {}
    for k, c in tally.items():
        (cl, L), bp = c.most_common(1)[0]; tot = sum(c.values())
        run_mono[k] = dict(cls=cl, L=L, share=bp / tot, ge100_bp=sum(v for (cc, LL), v in c.items() if LL >= 100))
    # ---- associations ----
    grp = collections.defaultdict(list)
    for r in rows: grp[(r['species'], r['SAT_run'], r['E_family'], r['direct_run_overlap'])].append(r)
    out = []
    for (G, run, fam, d), g in grp.items():
        g.sort(key=lambda r: int(r['E_start'])); sf = g[0]['SAT_family']
        mot = collections.Counter(r['minimal_motif'] for r in g if r['minimal_motif']).most_common(1)
        mot = mot[0][0] if mot else 'none'
        p = len(mot) if mot != 'none' and not mot.endswith('unit') else (int(mot.split('-')[0]) if mot != 'none' else None)
        lagp = collections.Counter(r['host_local_period_bp'] for r in g if r['host_local_period_bp']).most_common(1)
        u = units.get((G, run, fam, d))
        x = np.array([int(r['E_start']) for r in g]); xe = np.array([int(r['E_end']) for r in g])
        dd = np.diff(x); M = float(u['module_length_start_to_start_median']) if u else (float(np.median(dd)) if len(dd) else float('nan'))
        tr = np.array([x[i + 1] - xe[i] for i in range(len(x) - 1) if M == M and dd[i] <= 3 * M], float)
        n = tr / p if (p and len(tr)) else np.array([])
        rm = run_mono.get((G, run), {})
        if generic(sf): fam_mono, nom_u = 'none (microsatellite bucket)', ''
        else: fam_mono, nom_u = famlen.get(sf, ''), nom.get(sf, {}).get('unit_bp_median', '')
        run_P = rm.get('L', '')
        P_ind = run_P if (not generic(sf) and run_P) else (fam_mono if isinstance(fam_mono, int) else '')
        out.append(dict(level='SAT_run', species=G, SAT_family=sf, SAT_run=run, SAT_array=g[0]['SAT_array'], LG=g[0]['LG'],
                        direct_run_overlap=d, sat_family_representative_bp=fam_mono, sat_family_nomenclature_unit_bp=nom_u,
                        run_step03_dominant_class=rm.get('cls', ''), run_step03_dominant_class_bp=run_P,
                        run_step03_dominant_class_bp_share=round(rm['share'], 3) if rm else '', run_step03_bp_in_classes_ge100=rm.get('ge100_bp', ''),
                        sat_monomer_period_bp=P_ind if P_ind != '' else ('none (microsatellite bucket)' if generic(sf) else 'none'),
                        primitive_motif=mot, minimal_primitive_period_bp=p or '', lag_period_bp_modal=lagp[0][0] if lagp else '',
                        tract_pairs=len(tr), tract_n_median=round(float(np.median(n)), 1) if len(n) else '',
                        tract_n_IQR=f'{q(n, 25):.1f}-{q(n, 75):.1f}' if len(n) else '', tract_bp_median=float(np.median(tr)) if len(tr) else '',
                        E_family=fam, E_copies=len(g), E_length_median=float(np.median(xe - x)),
                        module_period_bp=round(M, 1) if M == M else '', module_S=u['S_obs'] if u else '',
                        module_call=u['module_call'] if u else 'not tested (< 3 copies)', module_P=u['P_module'] if u else '', module_q=u['q_BH'] if u else '',
                        module_vs_monomer=relation(M, P_ind if isinstance(P_ind, (int, float)) and P_ind else None),
                        module_vs_monomer_ge100=relation(M, P_ind) if isinstance(P_ind, (int, float)) and P_ind and P_ind >= 100 else 'no monomer >= 100 bp',
                        nested_periodicity_verdict=g[0]['nested_periodicity_verdict']))
    log('run rows', len(out))
    # family-level rows
    fg = collections.defaultdict(list)
    for o in out: fg[(o['species'], o['SAT_family'], o['E_family'], o['direct_run_overlap'])].append(o)
    frows = []
    for (G, sf, fam, d), lst in fg.items():
        ns = [float(o['tract_n_median']) for o in lst if o['tract_n_median'] != '']
        sup = [o for o in lst if o['module_call'] == 'module support']
        Ms = [float(o['module_period_bp']) for o in (sup or [o for o in lst if o['module_call'] != 'not tested (< 3 copies)'])]
        Mmed = float(np.median(Ms)) if Ms else float('nan')
        P = lst[0]['sat_family_representative_bp']
        mot = collections.Counter(o['primitive_motif'] for o in lst).most_common(1)[0][0]
        frows.append(dict(level='SAT_family', species=G, SAT_family=sf, SAT_run=f'{len(lst)} runs', SAT_array='', LG='', direct_run_overlap=d,
                          sat_family_representative_bp=P, sat_family_nomenclature_unit_bp=lst[0]['sat_family_nomenclature_unit_bp'],
                          sat_monomer_period_bp=P if isinstance(P, int) else P, primitive_motif=mot,
                          minimal_primitive_period_bp=collections.Counter(o['minimal_primitive_period_bp'] for o in lst).most_common(1)[0][0],
                          tract_pairs=sum(o['tract_pairs'] for o in lst), tract_n_median=round(float(np.median(ns)), 1) if ns else '',
                          tract_n_IQR=f'{q(ns, 25):.1f}-{q(ns, 75):.1f}' if ns else '', E_family=fam, E_copies=sum(o['E_copies'] for o in lst),
                          E_length_median=float(np.median([o['E_length_median'] for o in lst])),
                          module_period_bp=round(Mmed, 1) if Mmed == Mmed else '',
                          module_call=f"{len(sup)} of {sum(o['module_call'] != 'not tested (< 3 copies)' for o in lst)} tested runs with module support",
                          module_vs_monomer=relation(Mmed, P if isinstance(P, int) else None),
                          module_vs_monomer_ge100=relation(Mmed, P) if isinstance(P, int) and P >= 100 else 'no monomer >= 100 bp',
                          nested_periodicity_verdict=lst[0]['nested_periodicity_verdict']))
    allr = sorted(frows, key=lambda r: (r['species'], -r['E_copies'])) + sorted(out, key=lambda r: (r['species'], r['SAT_family'], -r['E_copies']))
    cols = list(out[0].keys())
    write_tsv(f'{RES}/SAT_E_SCALES_v2_2026-11-23.tsv', allr, cols, comments=[
        f'SAT_E_SCALES_v2_2026-11-23 ({STAMP}). One row per SAT family x E family (level SAT_family) and per SAT run x E family (level SAT_run); '
        'direct / proximity-only kept apart.',
        'Nested scales: SAT family -> SAT monomer period (independent of E: family representative consensus length from 04_satellite_family_consensuses.fa; '
        'per run the step-03 class with most bp in the run; generic SatMicro/SatLowC = none (microsatellite bucket)) -> primitive motif + minimal primitive '
        'period (length of the primitive motif; fitted lag in lag_period_bp_modal) -> tract n = end-to-start tract bp / minimal period (pairs with '
        'start-to-start <= 3 x module period) -> E family -> module period (median start-to-start, S = share on k x M, module_call from MODULE_TEST_RUNS).',
        'module_vs_monomer: equal / divides (P = k x M) / multiple (M = k x P) within 5 % / unrelated / no monomer. Reported only; no mechanism is inferred. '
        'The satellite family is classified from its tandem organisation only.'])
    with gzip.open(f'{RES}/_scales_v2.pkl.gz', 'wb') as fh:
        pickle.dump(dict(out=out, frows=frows, mono100={k: v for k, v in mono100.items()}, run_mono=run_mono), fh, protocol=4)
    # report numbers
    for lvl, R in (('SAT_run', out), ('SAT_family', frows)):
        ind = [r for r in R if isinstance(r['sat_monomer_period_bp'], (int, float))]
        ge = [r for r in ind if r['sat_monomer_period_bp'] >= 100]
        print(lvl, 'rows', len(R), 'with independent monomer', len(ind), '>=100 bp', len(ge),
              collections.Counter(r['module_vs_monomer_ge100'] for r in ge))
        print('  >=100 & module support:', [(r['SAT_run'], r['SAT_family'], r['E_family'], r['module_period_bp'], r['sat_monomer_period_bp'], r['module_vs_monomer']) for r in ge if r['module_call'] == 'module support'])
    gen_ge = [r for r in out if generic(r['SAT_family']) and isinstance(r['run_step03_dominant_class_bp'], int) and r['run_step03_dominant_class_bp'] >= 100]
    print('generic-bucket runs whose dominant step-03 class >= 100 bp:', len(gen_ge), 'with support', sum(r['module_call'] == 'module support' for r in gen_ge))
    for fam in ('Mac_AC_E71', 'Mac_AC_E90', 'Mac_AC_E17', 'Mac_AC_E7', 'Mac_AC_E20'):
        ns = [float(r['tract_n_median']) for r in out if r['E_family'] == fam and r['tract_n_median'] != '' and r['direct_run_overlap'] == 'yes']
        allp = []
        print(fam, 'runs', len([r for r in out if r['E_family'] == fam]), 'run medians n: median', np.median(ns) if ns else '', 'IQR', f'{q(ns,25):.1f}-{q(ns,75):.1f}' if ns else '',
              'top', sorted([(r['E_copies'], r['SAT_run'], r['primitive_motif'], r['tract_n_median'], r['tract_n_IQR'], r['tract_bp_median'], r['module_period_bp'], r['module_call']) for r in out if r['E_family'] == fam], reverse=True)[:2])
    log('done')


if __name__ == '__main__':
    main()
