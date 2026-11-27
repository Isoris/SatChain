#!/usr/bin/env python3
"""tiled_runs_flag.py (2026-11-17): annotation layer on a finished SatChain catalogue: which catalogue runs are tandem, and which are
"tiled" (a unique or long-unit sequence that step 03 covered once with several different monomer classes).

IT NEVER FEEDS THE DEFINITIONS. It reads the catalogue (cat59/59_catalogue_<G>.tsv) and the step-03 copy tables, and writes its own
tables. Families, subfamilies and the catalogue itself are not changed; the numbers file only gets NEW rows, behind the switch
SATCHAIN_TILEDFLAG=1 of regenerate_numbers_v48.py (default 0 = numbers file unchanged).

run_kind of every catalogue run (the measurement is tandem_share() of satutils_contrib/arch_utils.py, imported, not copied):
  tandem run                             tandem share > 0.34 (share of adjacent confident copies that repeat the same family on the same
                                         strand; confident = identity >= --min-identity, default 80; adjacent = next start within 10 bp)
  run of a higher-order unit             tandem share <= 0.34 and copies / distinct families >= 1.5 (the same string of families repeated)
  tiled segment of a long tandem unit    tandem share <= 0.34, copies / distinct families < 1.5, AND a period at the locus (below)
  tiled segment, not tandem              the same, WITHOUT a period at the locus (measured: no period; or not measurable: fewer than
                                         --period-min-n segments, column period_status says which)
  not assessed (fewer than 3 copies)     fewer than 3 confident copies or no adjacent pair: kept as it is, never removed from a total
MEASURED CRITERION long tandem unit vs unique segment: a long-unit tandem repeat puts the same tiled segment at a fixed step along the
locus; a unique segment does not. For every (locus, family) the start positions of its tiled segments are given to period_strength()
(arch_utils): period P and strength R (1 = perfectly periodic). A period is accepted when n >= --period-min-n (4), R >= --period-min-r
(0.5) and R is larger than in at least 95 % of --perm (200) random placements of the same number of positions over the same span
(p <= 0.05; with few positions a high R arises by chance, so R alone is not used). Other tiled segments of the same locus that lie inside
the periodic stretch (+- one period) take the period of the locus (period_status 'period of the locus'). Column locus_has_tandem_run
says whether the locus also holds tandem runs (yes = the long unit is a composite unit around a satellite block; no = a long-unit
tandem repeat on its own).
SWEEP of the tandem-share cut (0.34): tiled_cut_sweep.tsv, with a discriminator that uses neither the cut nor any family label: the
median share of 9-mers that adjacent confident copies of a run have in common (adjacent_copy_similarity; kmer_codes / kmer_containment
of arch_utils, both orientations). Tandem copies share sequence; the pieces of a tiled segment do not (dissimilar = below 0.10).
LABEL-FREE CHECK of every tiled segment (column label_free_check): 'confirmed' when its adjacent copies are dissimilar (below 0.10),
'contradicted' when they share sequence (a short tandem run whose copies were given to several related families looks tiled to the
family-based measure). The run_kind stays the call of the detector; the totals are given both ways (all 'tiled segment, not tandem'
runs removed / only the confirmed ones removed), and the confirmed column is the cautious one.

Outputs (in --out, default <run>/tiled_flag; never in code/):
  tiled_runs_per_run.tsv        every catalogue run: measurements, call, period evidence, run_kind
  tiled_families.tsv            every satellite family: runs and bp per run_kind; exists_only_as (families that exist ONLY as tiled segments)
  tiled_totals.tsv              per genome: satellite runs / Mb / families with all runs, without 'tiled segment, not tandem' runs (all, and
                                only those confirmed by the label-free check), and without any tiled segment
  tiled_run_kind_counts.tsv     runs and bp per run_kind, element class and genome
  tiled_cut_sweep.tsv           the sweep of the cut against the label-free discriminator; tiled_cut_sweep_bins.tsv = the two measures crossed
  tiled_period_groups.tsv       the period test per (locus, family)
  detector_tiled_runs.tsv       detector-table schema (detect_tiled_runs of arch_utils)
  tiled_numbers_rows.tsv        the rows regenerate_numbers_v48.py appends when SATCHAIN_TILEDFLAG=1
  PROVENANCE.txt
usage: python -E -P tiled_runs_flag.py            (no argument: newest run folder under the project folder = the parent of code/)
       [--project DIR] [--run DIR] [--copies PATTERN,PATTERN] [--out DIR] [--tags Gar,Mac] [--min-identity 80] [--period-min-n 4]
       [--period-min-r 0.5] [--perm 200] [--sweep 0.1,0.2,0.25,0.3,0.34,0.4,0.5,0.6] [--kmer 9] [--sim-pairs 60] [--seed 1]
"""
import sys, os, csv, glob, bisect, argparse, collections, datetime
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, 'satutils_contrib'))
from arch_utils import tandem_share, detect_tiled_runs, period_strength, kmer_codes, kmer_containment, DETECTOR_COLUMNS   # noqa: E402
csv.field_size_limit(1 << 30)

K_TANDEM, K_HOR, K_LONG, K_NOT, K_FEW = ('tandem run', 'run of a higher-order unit', 'tiled segment of a long tandem unit', 'tiled segment, not tandem',
                                         'not assessed (fewer than 3 copies)')
KINDS = (K_TANDEM, K_HOR, K_LONG, K_NOT, K_FEW)
CALL2KIND = {'tandem': K_TANDEM, 'higher-order run': K_HOR, 'too few copies': K_FEW}
NOFAM = ('', 'NA', 'none', 'unassigned', 'unsupported')
COMP = bytes.maketrans(b'ACGTacgt', b'TGCAtgca')


def log(*a): print(*a, flush=True)


def rd(p): return list(csv.DictReader(open(p, newline=''), delimiter='\t'))


def wr(p, rows, cols):
    with open(p, 'w', newline='') as fh:
        w = csv.DictWriter(fh, cols, delimiter='\t', lineterminator='\n', extrasaction='ignore'); w.writeheader(); w.writerows(rows)
    log('  written', p, f'({len(rows)} rows)')


def mb(x): return f'{x / 1e6:.2f}'


def find_run(project):
    """newest folder directly under the project folder that holds cat59/59_catalogue_<G>.tsv (newest = latest catalogue file)"""
    c = []
    for d in sorted(os.listdir(project)):
        f = glob.glob(os.path.join(project, d, 'cat59', '59_catalogue_*.tsv'))
        if f: c.append((max(os.path.getmtime(x) for x in f), os.path.join(project, d)))
    if not c: raise SystemExit(f'no run folder (with cat59/59_catalogue_<G>.tsv) under {project}; give --run')
    c.sort(); log('run folders found under the project folder (oldest first):')
    for t, d in c: log('   ', datetime.datetime.fromtimestamp(t).strftime('%Y-%m-%d %H:%M'), d)
    return c[-1][1]


def load_catalogue(p):
    cat = rd(p)
    for r in cat:
        r['start0'] = int(r['start0']); r['end'] = int(r['end']); r['bpi'] = int(r['bp'])
        aid = r.get('array_id_v46') or ''
        r['aid'] = aid if aid not in ('', 'na', 'none') else r['array_id'].split('~g')[0]
        r['fam'] = r.get('family_v46') or r['family']
    return cat


def stream_copies(paths, cat, a):
    """per run: confident copies whose midpoint lies in the run (same array), in file order; label-free similarity of adjacent copies"""
    by = collections.defaultdict(list)
    for r in cat: by[r['chrom']].append(r)
    idx = {}
    for c, v in by.items(): v.sort(key=lambda r: r['start0']); idx[c] = ([r['start0'] for r in v], v)
    acc = {}; fid = {}; k = a.kmer
    for p in paths:
        if not os.path.exists(p): log('  MISSING copy table (skipped):', p); continue
        n = used = unsorted = 0
        with open(p, newline='') as fh:
            h = fh.readline().rstrip('\n').split('\t'); ix = {q: i for i, q in enumerate(h)}
            iA, iC, iS, iE, iT, iM, iI, iF = (ix[q] for q in ('array_id', 'chrom', 'genomic_start_0based', 'genomic_end', 'strand', 'monomer_class', 'best_alignment_identity', 'family_id'))
            iQ = ix.get('sequence')
            for l in fh:
                f = l.rstrip('\n').split('\t'); n += 1
                if f[iC] not in idx: continue
                try: idt = float(f[iI])
                except ValueError: continue
                if idt < a.min_identity: continue
                s, e = int(f[iS]), int(f[iE]); mid = (s + e) // 2; st, v = idx[f[iC]]; i = bisect.bisect_right(st, mid) - 1
                if i < 0: continue
                r = v[i]
                if mid >= r['end'] or r['aid'] != f[iA]: continue
                A = acc.get(r['run_id'])
                if A is None: A = acc[r['run_id']] = dict(cp=[], prev=None, sim=[])
                fam = f[iF]
                # the family of a copy = the family_id the chain wrote on it; a copy without a family counts as its own monomer class
                key = fam if (fam not in NOFAM and not fam.startswith('new:')) else 'class:' + f[iM]
                A['cp'].append((s, e, fid.setdefault(key, len(fid)), f[iT])); used += 1
                if iQ is None: continue
                pv = A['prev']
                if pv is not None and s < pv[2]: unsorted += 1
                cur = None
                if pv is not None and 0 <= s - pv[0] <= a.max_gap and len(A['sim']) < a.sim_pairs:
                    q = f[iQ].encode(); cur = kmer_codes(q, k); rv = kmer_codes(q.translate(COMP)[::-1], k)
                    if len(cur) and len(pv[1]): A['sim'].append(max(kmer_containment(cur, pv[1]), kmer_containment(rv, pv[1])))
                if len(A['sim']) < a.sim_pairs:
                    if cur is None: cur = kmer_codes(f[iQ].encode(), k)
                    A['prev'] = (e, cur, s)
                else: A['prev'] = (e, pv[1] if pv else None, s)
        log(f'  {os.path.basename(os.path.dirname(p))}: {n} copies read, {used} confident copies inside catalogue runs' + (f', {unsorted} out of order (sorted before use)' if unsorted else ''))
    return acc


def period_groups(G, runs, a, rng):
    """period test per (locus, family) on the start positions of the tiled segments; returns ({run_id: evidence}, table rows)"""
    grp = collections.defaultdict(list)
    for r in runs:
        if r['call'] == 'tiled segment': grp[(r['aid'], r['fam'])].append(r)
    rows = []; per = {}
    for (aid, fam), v in sorted(grp.items()):
        xs = sorted(r['start0'] for r in v); d = dict(genome=G, locus=aid, family=fam, chrom=v[0]['chrom'], n_segments=len(xs), first_start0=xs[0], last_start0=xs[-1], period_bp='', period_R='', period_p='', median_step_bp='', period='not measurable')
        if len(xs) >= a.period_min_n and xs[-1] > xs[0]:
            p = period_strength(xs)
            if p:
                nul = []
                for _ in range(a.perm):
                    q = period_strength(sorted(rng.uniform(xs[0], xs[-1], len(xs))))
                    nul.append(q['R'] if q else 0.0)
                pv = (1 + sum(x >= p['R'] for x in nul)) / (a.perm + 1)
                d.update(period_bp=int(round(p['P'])), period_R=round(p['R'], 3), period_p=round(pv, 4), median_step_bp=int(p['median_step']), period='yes' if (p['R'] >= a.period_min_r and pv <= 0.05) else 'no')
        rows.append(d); per[(aid, fam)] = d
    best = {}                                                            # locus -> its periodic family with the most segments
    for (aid, fam), d in per.items():
        if d['period'] == 'yes' and (aid not in best or d['n_segments'] > best[aid]['n_segments']): best[aid] = d
    ev = {}
    for (aid, fam), v in grp.items():
        d = per[(aid, fam)]; b = best.get(aid)
        for r in v:
            if d['period'] == 'yes': ev[r['run_id']] = dict(status='period measured on this family', P=d['period_bp'], R=d['period_R'], p=d['period_p'], n=d['n_segments'], basis=fam)
            elif b and b['first_start0'] - b['period_bp'] <= r['start0'] <= b['last_start0'] + b['period_bp']:
                ev[r['run_id']] = dict(status='period of the locus', P=b['period_bp'], R=b['period_R'], p=b['period_p'], n=b['n_segments'], basis=b['family'])
            elif d['period'] == 'no': ev[r['run_id']] = dict(status='no period (measured)', P=d['period_bp'], R=d['period_R'], p=d['period_p'], n=d['n_segments'], basis=fam)
            else: ev[r['run_id']] = dict(status=f'not measurable (fewer than {a.period_min_n} segments of the family at the locus)', P='', R='', p='', n=d['n_segments'], basis=fam)
    return ev, rows


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--project', default=os.path.dirname(HERE), help='project folder (default: the parent of the folder holding this script)')
    ap.add_argument('--run', default='', help='finished chain run folder (default: the newest under the project folder)')
    ap.add_argument('--copies', default='', help='comma-separated step-03 copy tables, {G} = genome tag (default: <project>/out/fClaHyb_{G}_satellites/03_monomer_copies.tsv,<project>/new03_{G}/03_monomer_copies.tsv)')
    ap.add_argument('--out', default='', help='output folder (default: <run>/tiled_flag)')
    ap.add_argument('--tags', default='', help='genome tags (default: every 59_catalogue_<G>.tsv of the run)')
    ap.add_argument('--min-identity', type=float, default=80.0); ap.add_argument('--max-gap', type=int, default=10)
    ap.add_argument('--period-min-n', type=int, default=4); ap.add_argument('--period-min-r', type=float, default=0.5); ap.add_argument('--perm', type=int, default=200)
    ap.add_argument('--sweep', default='0.1,0.2,0.25,0.3,0.34,0.4,0.5,0.6'); ap.add_argument('--kmer', type=int, default=9); ap.add_argument('--sim-pairs', type=int, default=60)
    ap.add_argument('--sim-cut', type=float, default=0.10); ap.add_argument('--seed', type=int, default=1)
    a = ap.parse_args()
    project = os.path.abspath(a.project); run = os.path.abspath(a.run) if a.run else find_run(project)
    out = os.path.abspath(a.out) if a.out else os.path.join(run, 'tiled_flag')
    if (os.path.normcase(out) + os.sep).startswith(os.path.normcase(HERE) + os.sep): raise SystemExit('results are never written into the code folder; give another --out')
    cop = a.copies or ','.join((os.path.join(project, 'out', 'fClaHyb_{G}_satellites', '03_monomer_copies.tsv'), os.path.join(project, 'new03_{G}', '03_monomer_copies.tsv')))
    tags = a.tags.split(',') if a.tags else sorted(os.path.basename(p)[len('59_catalogue_'):-4] for p in glob.glob(os.path.join(run, 'cat59', '59_catalogue_*.tsv')))
    log('tiled_runs_flag.py'); log('  project folder:', project); log('  run folder PICKED:', run); log('  copy tables:', cop); log('  output folder:', out); log('  genomes:', ', '.join(tags))
    os.makedirs(out, exist_ok=True); rng = np.random.RandomState(a.seed); cuts = [float(x) for x in a.sweep.split(',')]
    RUNS, FAM, TOT, CNT, SW, BIN, PER, DET, NUM = [], [], [], [], [], [], [], [], collections.OrderedDict()
    def put(key, G, v, src): NUM.setdefault(key, {})[G] = v; NUM[key]['source'] = src
    for G in tags:
        log(f'== {G}'); cat = load_catalogue(os.path.join(run, 'cat59', f'59_catalogue_{G}.tsv')); acc = stream_copies([p.replace('{G}', G) for p in cop.split(',')], cat, a)
        for r in cat:
            A = acc.pop(r['run_id'], None); cp = sorted(A['cp']) if A else []; t = tandem_share(cp, a.max_gap)
            pairs = sum(1 for x, y in zip(cp, cp[1:]) if 0 <= y[0] - x[1] <= a.max_gap)
            r.update(copies_used=len(cp), adjacent_pairs=pairs, tandem_share='' if t['tandem_share'] is None else round(t['tandem_share'], 3), ts=t['tandem_share'], n_copy_families=t['n_families'] if cp else 0,
                     passes=round(t['passes'], 2) if cp else '', pas=t['passes'], call=t['call'], sim=float(np.median(A['sim'])) if (A and A['sim']) else None, n_similarity_pairs=len(A['sim']) if A else 0, cp=cp)
            r['adjacent_copy_similarity'] = '' if r['sim'] is None else round(r['sim'], 3)
        byl = collections.defaultdict(list)
        for r in cat: byl[r['aid']].append(r)
        for aid, v in byl.items():                                       # detector table (schema of satutils): the function of arch_utils, per locus
            for d in detect_tiled_runs([dict(start0=r['start0'], end=r['end'], name=r['run_id'], copies=r['cp']) for r in v], G, aid, v[0]['chrom']):
                d['family'] = next(r['fam'] for r in v if r['run_id'] == d['item']); DET.append(d)
        ev, prow = period_groups(G, cat, a, rng); PER += prow
        tand = {aid for aid, v in byl.items() if any(r['call'] == 'tandem' for r in v)}
        for r in cat:
            e = ev.get(r['run_id'])
            if r['call'] == 'tiled segment': r['run_kind'] = K_LONG if e['status'].startswith('period') else K_NOT
            else: r['run_kind'] = CALL2KIND[r['call']]
            r.update(genome=G, locus=r['aid'], family_of_record=r['fam'], period_status=e['status'] if e else '', period_bp=e['P'] if e else '', period_R=e['R'] if e else '', period_p=e['p'] if e else '',
                     period_n_segments=e['n'] if e else '', period_family=e['basis'] if e else '', locus_has_tandem_run='yes' if r['aid'] in tand else 'no',
                     in_satellite_total_after_flag=('no' if r['run_kind'] == K_NOT else 'yes') if r['element_class'] == 'satellite' else 'na'); del r['cp']
            r['label_free_check'] = '' if r['call'] != 'tiled segment' else ('no adjacent pair' if r['sim'] is None else ('confirmed (adjacent copies dissimilar)' if r['sim'] < a.sim_cut else 'contradicted (adjacent copies share sequence)'))
            r['conf'] = r['run_kind'] == K_NOT and r['label_free_check'].startswith('confirmed')
            r['in_satellite_total_after_flag_confirmed_only'] = ('no' if r['conf'] else 'yes') if r['element_class'] == 'satellite' else 'na'
        RUNS += cat
        # ---- counts per run_kind and element class
        for cls in ('satellite', 'gene_array', 'unresolved'):
            v = [r for r in cat if r['element_class'].split(':')[0] == cls]
            for kd in KINDS:
                w = [r for r in v if r['run_kind'] == kd]; CNT.append(dict(genome=G, element_class=cls, run_kind=kd, runs=len(w), bp=sum(r['bpi'] for r in w), Mb=mb(sum(r['bpi'] for r in w)), share_of_class_bp=round(sum(r['bpi'] for r in w) / max(1, sum(r['bpi'] for r in v)), 4)))
        sat = [r for r in cat if r['element_class'] == 'satellite']
        # ---- families
        byf = collections.defaultdict(list)
        for r in sat: byf[r['fam']].append(r)
        only = {}; onlyc = {}
        for fam, v in byf.items():
            ks = {r['run_kind'] for r in v}; big = max(v, key=lambda r: r['bpi'])
            o = K_NOT if ks == {K_NOT} else (K_LONG if ks == {K_LONG} else ('tiled segments (both kinds)' if ks == {K_NOT, K_LONG} else ''))
            only[fam] = o; onlyc[fam] = bool(v) and all(r['conf'] for r in v); d = dict(genome=G, family=fam, name_v46=v[0].get('name_v46', ''), unit_class=collections.Counter(r['unit_class'] for r in v).most_common(1)[0][0], unit_bp_median=int(np.median([int(r['unit_bp']) for r in v])),
                                    n_runs=len(v), bp=sum(r['bpi'] for r in v), exists_only_as=o, all_runs_confirmed_label_free=('yes' if onlyc[fam] else 'no') if o == K_NOT else '', n_loci=len({r['aid'] for r in v}), loci=';'.join(sorted({r['aid'] for r in v})[:6]),
                                    largest_run=f"{big['chrom']}:{big['start0']}-{big['end']}", largest_run_id=big['run_id'], largest_run_bp=big['bpi'])
            for kd in KINDS: w = [r for r in v if r['run_kind'] == kd]; d['runs: ' + kd] = len(w); d['bp: ' + kd] = sum(r['bpi'] for r in w)
            FAM.append(d)
        # ---- totals with / without
        keep1 = [r for r in sat if r['run_kind'] != K_NOT]; keep2 = [r for r in keep1 if r['run_kind'] != K_LONG]; keepc = [r for r in sat if not r['conf']]
        def T(name, f, kind='Mb'):
            x, y, z, yc = f(sat), f(keep1), f(keep2), f(keepc); fm = mb if kind == 'Mb' else str
            TOT.append(dict(genome=G, measure=name, all_runs=fm(x), without_tiled_segments_not_tandem=fm(y), difference=fm(x - y), without_tiled_segments_not_tandem_confirmed_only=fm(yc), difference_confirmed_only=fm(x - yc), without_any_tiled_segment=fm(z), difference_any=fm(x - z)))
            return fm(y), fm(yc)
        bp = lambda v: sum(r['bpi'] for r in v)
        T('satellite runs (n)', len, 'n'); s1 = T('satellite families Mb', bp); s2 = T('satellite Mb, unit >= 100 bp', lambda v: bp([r for r in v if r['unit_class'] == 'satellite']))
        s3 = T('minisatellite Mb (7-99 bp)', lambda v: bp([r for r in v if r['unit_class'] == 'mini'])); s4 = T('satellite families (n)', lambda v: len({r['fam'] for r in v}), 'n')
        src = 'tiled_flag/tiled_totals.tsv (tiled_runs_flag.py; annotation layer, the catalogue is unchanged)'
        put('tiled flag: satellite runs (n / Mb) by run_kind', G, '; '.join(f"{kd}:{sum(1 for r in sat if r['run_kind'] == kd)}/{mb(bp([r for r in sat if r['run_kind'] == kd]))}" for kd in KINDS), 'tiled_flag/tiled_run_kind_counts.tsv')
        W = ' without tiled segments, not tandem (all / only those confirmed by the label-free check)'
        put('tiled flag: satellite families Mb' + W, G, ' / '.join(s1), src); put('tiled flag: satellite Mb, unit >= 100 bp,' + W, G, ' / '.join(s2), src)
        put('tiled flag: minisatellite Mb (7-99 bp)' + W, G, ' / '.join(s3), src); put('tiled flag: satellite families (n)' + W, G, ' / '.join(s4), src)
        for o, lab in ((K_NOT, 'tiled segments, not tandem'), (K_LONG, 'tiled segments of a long tandem unit')):
            f = [x for x, y in only.items() if y == o]; put(f'tiled flag: families that exist only as {lab} (n / Mb)', G, f"{len(f)} / {mb(sum(bp(byf[x]) for x in f))}", 'tiled_flag/tiled_families.tsv exists_only_as')
        f = [x for x, y in only.items() if y == K_NOT and onlyc[x]]; put('tiled flag: families that exist only as tiled segments, not tandem, every run confirmed by the label-free check (n / Mb)', G, f"{len(f)} / {mb(sum(bp(byf[x]) for x in f))}", 'tiled_flag/tiled_families.tsv all_runs_confirmed_label_free')
        # ---- sweep of the cut against the label-free discriminator
        ass = [r for r in sat if r['call'] != 'too few copies' and r['sim'] is not None]
        for c in cuts:
            non = [r for r in ass if r['ts'] <= c]; tan = [r for r in ass if r['ts'] > c]; nd = sum(r['sim'] < a.sim_cut for r in non); td = sum(r['sim'] < a.sim_cut for r in tan)
            alld = nd + td; alls = len(ass) - alld; sens = nd / alld if alld else float('nan'); spec = (len(tan) - td) / alls if alls else float('nan')
            SW.append(dict(genome=G, tandem_share_cut=c, default_cut='yes' if abs(c - 0.34) < 1e-9 else '', runs_assessed=len(ass), runs_at_or_below_cut=len(non), bp_at_or_below_cut=bp(non), of_which_tiled_segment=sum(r['pas'] < 1.5 for r in non),
                           below_cut_adjacent_copies_dissimilar=nd, below_cut_share_dissimilar=round(nd / len(non), 3) if non else '', above_cut_adjacent_copies_dissimilar=td, above_cut_share_dissimilar=round(td / len(tan), 4) if tan else '',
                           dissimilar_runs_found_below_cut=round(sens, 3), similar_runs_kept_above_cut=round(spec, 4), youden_J=round(sens + spec - 1, 3), agreement=round((nd + len(tan) - td) / max(1, len(ass)), 4)))
        eb = [0, 0.0001, 0.1, 0.2, 0.34, 0.5, 0.75, 1.0001]; lb = ['0', '0-0.1', '0.1-0.2', '0.2-0.34', '0.34-0.5', '0.5-0.75', '0.75-1']
        for i, l in enumerate(lb):
            v = [r for r in ass if eb[i] <= r['ts'] < eb[i + 1]]; sv = [r['sim'] for r in v]
            BIN.append(dict(genome=G, tandem_share_bin=l, runs=len(v), bp=bp(v), adjacent_copy_similarity_median=round(float(np.median(sv)), 3) if sv else '', q10=round(float(np.percentile(sv, 10)), 3) if sv else '', q90=round(float(np.percentile(sv, 90)), 3) if sv else '',
                            runs_dissimilar=sum(x < a.sim_cut for x in sv), share_dissimilar=round(sum(x < a.sim_cut for x in sv) / len(sv), 3) if sv else ''))
        log(f'  {G}: satellite runs by run_kind:', '; '.join(f"{kd}: {sum(1 for r in sat if r['run_kind'] == kd)} runs, {mb(bp([r for r in sat if r['run_kind'] == kd]))} Mb" for kd in KINDS))
    RC = ['genome', 'run_id', 'chrom', 'start0', 'end', 'bp', 'locus', 'family_of_record', 'name_v46', 'element_class', 'unit_class', 'unit_bp', 'n_conf', 'copies_used', 'adjacent_pairs', 'tandem_share', 'n_copy_families', 'passes', 'call',
          'adjacent_copy_similarity', 'n_similarity_pairs', 'period_status', 'period_bp', 'period_R', 'period_p', 'period_n_segments', 'period_family', 'locus_has_tandem_run', 'run_kind', 'label_free_check', 'in_satellite_total_after_flag', 'in_satellite_total_after_flag_confirmed_only']
    wr(os.path.join(out, 'tiled_runs_per_run.tsv'), RUNS, RC)
    FAM.sort(key=lambda d: (d['genome'], d['exists_only_as'] == '', -d['bp']))
    wr(os.path.join(out, 'tiled_families.tsv'), FAM, ['genome', 'family', 'name_v46', 'unit_class', 'unit_bp_median', 'n_runs', 'bp', 'exists_only_as', 'all_runs_confirmed_label_free', 'n_loci', 'loci', 'largest_run', 'largest_run_id', 'largest_run_bp'] + [p + kd for kd in KINDS for p in ('runs: ', 'bp: ')])
    wr(os.path.join(out, 'tiled_totals.tsv'), TOT, list(TOT[0].keys())); wr(os.path.join(out, 'tiled_run_kind_counts.tsv'), CNT, list(CNT[0].keys()))
    wr(os.path.join(out, 'tiled_cut_sweep.tsv'), SW, list(SW[0].keys())); wr(os.path.join(out, 'tiled_cut_sweep_bins.tsv'), BIN, list(BIN[0].keys()))
    wr(os.path.join(out, 'tiled_period_groups.tsv'), PER, list(PER[0].keys()) if PER else ['genome'])
    wr(os.path.join(out, 'detector_tiled_runs.tsv'), DET, DETECTOR_COLUMNS + ['family'])
    with open(os.path.join(out, 'tiled_numbers_rows.tsv'), 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(['key'] + tags + ['source'])
        for k, d in NUM.items(): w.writerow([k] + [d.get(g, '') for g in tags] + [d['source']])
    with open(os.path.join(out, 'PROVENANCE.txt'), 'w', newline='\n') as fh:
        fh.write(f"tiled_runs_flag.py {datetime.datetime.now():%Y-%m-%d %H:%M}\nrun dir: {run}\ncopies: {cop}\ngenomes: {' '.join(tags)}\n"
                 f"parameters: min_identity={a.min_identity} max_gap={a.max_gap} tandem_share_cut=0.34 (arch_utils.tandem_share) min_passes_higher_order=1.5 period_min_n={a.period_min_n} period_min_r={a.period_min_r} "
                 f"perm={a.perm} seed={a.seed} kmer={a.kmer} sim_pairs={a.sim_pairs} sim_cut={a.sim_cut} sweep={a.sweep}\nannotation layer: the catalogue, the families and the subfamilies are not changed\n")
    log('done:', out)


if __name__ == '__main__':
    main()
