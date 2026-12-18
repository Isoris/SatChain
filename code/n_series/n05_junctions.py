"""n05_junctions.py (stage n05; 2026-12-18, lane WL139): N05-A matched natural junction sets, with the approved fallback N05-C (descriptive)
when fewer than 50 sets match. Contract: n04_n06_contract.py. The 47-bp junction and the 80-bp shared interval are ONE observation.
Order of work inside the stage: covariates, calipers and balance first; the junction identities are computed after the gate is decided.
usage: python -B -P -X utf8 code/n_series/n05_junctions.py --run <run root> --inventory <n00_inventory> --out-dir <dir> --fasta Gar=... Mac=... [--focal Mac_AC:39649]"""
import argparse, bisect, collections, itertools, json, os, sys, time
import edlib, numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from satutils.io import Fasta
from satutils.seq import rc
from n_series import copy_groups as CG, n04_n06_contract as K
from n_series.common import CHECK_COLUMNS, check_row, log_to, read_tsv, write_tsv
from n_series.n04_order import p_upper, rng_of
from n_series.n06a_specificity import linguistic_complexity
VERSION = 'N05_v1 (2026-12-18)'


def identity(a, b, both=False):
    d = min(edlib.align(x, b, mode='NW')['editDistance'] for x in ((a, rc(a)) if both else (a,)))
    return 100 * (1 - d / max(len(a), len(b)))


def min_identity(seqs, both=False): return min(identity(a, b, both) for a, b in itertools.combinations(seqs, 2))


def shared_extent(fa, js, cap=400):
    """bases left and right of the junctions at which every member still has the same base -> (left, right)"""
    L = [fa.get(j['chrom'], j['s'] - cap, j['s'])[::-1] for j in js]; R = [fa.get(j['chrom'], j['e'], j['e'] + cap) for j in js]
    run = lambda S: next((k for k, c in enumerate(zip(*S)) if len(set(c)) > 1), min(map(len, S)))
    return run(L), run(R)


def covariates(js):
    n = [j['e'] - j['s'] for j in js]; q = ''.join(j['seq'] for j in js)
    same = lambda k: int(all(j[k] for j in js) and len({j[k] for j in js}) == 1)
    return dict(junctions=len(js), length_median=float(np.median(n)), gc=sum(c in 'GC' for c in q) / len(q),
                complexity=float(np.mean([linguistic_complexity(j['seq']) for j in js])), same_left_entry=same('left'), same_right_entry=same('right'))


def calipers(f, x, length=K.N05_LEN, gc=K.N05_GC, cx=K.N05_COMPLEXITY, copies=K.N05_COPIES, flank=True, motif=True):
    """failed calipers of set x against the focal set f ('' = matched)"""
    bad = []
    if motif and x['host_motif'] != f['host_motif']: bad.append('host motif')
    if x['junctions'] < copies: bad.append('junctions')
    if abs(x['length_median'] / f['length_median'] - 1) > length: bad.append('length')
    if abs(x['gc'] - f['gc']) > gc: bad.append('GC')
    if abs(x['complexity'] - f['complexity']) > cx: bad.append('complexity')
    if flank and (x['same_left_entry'], x['same_right_entry']) != (f['same_left_entry'], f['same_right_entry']): bad.append('flank entries')
    return ';'.join(bad)


def calibration(reps=4000):
    """rank test on exchangeable natural sets: false-call rate, smallest P, power for a fully identical focal set. share_fully_identical = share
    of the natural sets that are fully identical themselves (the scan only selects junctions that are >= 90 % alike, so such ties exist)"""
    out = []
    for n in (5, 10, 20, 50, 200):
        for t in (0.0, 0.1, 0.3, 0.6):
            r = rng_of('n05sim', n, t); draw = lambda m: np.where(r.random(m) < t, 100.0, r.uniform(90, 100, m)); fc = pw = 0
            for _ in range(reps): v = draw(n + 1); fc += p_upper(v[0], v[1:]) <= K.ALPHA; pw += p_upper(100.0, v[1:]) <= K.ALPHA
            out.append(dict(natural_sets=n, share_fully_identical=t, simulations=reps, smallest_P=round(1 / (n + 1), 4), false_call_rate=round(fc / reps, 4),
                            power_identical_focal=round(pw / reps, 4), power_label='power >= 0.8' if pw / reps >= 0.8 else 'insufficient power'))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--run', required=True); ap.add_argument('--inventory', required=True); ap.add_argument('--out-dir', required=True); ap.add_argument('--fasta', nargs='+', required=True); ap.add_argument('--focal', default='Mac_AC:39649')
    CG.add_args(ap); a = ap.parse_args(argv); lab = CG.label_of(a); o = a.out_dir.replace('\\', '/'); os.makedirs(o, exist_ok=True); log = log_to(time.time())
    fa = {k: Fasta(v) for k, v in (x.split('=', 1) for x in a.fasta)}
    by = collections.defaultdict(list)
    for r in CG.load_copies(a.inventory, a.copy_groups):
        if r['token']: by[r['run_id']].append((r['start0'], r['end'], r['token']))
    for v in by.values(): v.sort()
    sets = collections.defaultdict(list); nj = bad = 0
    for G in fa:
        for r in read_tsv(f'{a.run}/epath/compounds/{G}_module_boundaries.tsv'):
            run = f"{G}_{r['motif']}:{r['block']}"; s, e = int(r['start0']), int(r['end']); cp = by.get(run, []); i = bisect.bisect_left([c[0] for c in cp], s)
            nj += 1; bad += fa[G].get(r['chrom'], s, e) != r['sequence']
            sets[(G, r['motif'], r['junction_group'])].append(dict(chrom=r['chrom'], s=s, e=e, seq=r['sequence'], run=run, left=cp[i - 1][2] if i else '', right=cp[i][2] if i < len(cp) else '', inv=r['inverted_match'] == 'yes'))
    S = []; single = 0
    for (G, m, g), js in sorted(sets.items()):
        js.sort(key=lambda j: (j['chrom'], j['s']))
        if len(js) < 2: single += 1; continue        # the other members of the group were rejected by the module guard
        S.append(dict(annotation=lab, set_id=g, haplotype=G, host_motif=m, chrom=js[0]['chrom'], start0=js[0]['s'], end=js[-1]['e'], runs=';'.join(sorted({j['run'] for j in js})), js=js, focal=int(any(j['run'] == a.focal for j in js)), **covariates(js)))
    foc = [s for s in S if s['focal']]
    if len(foc) != 1: sys.exit(f'!! one focal set expected, found {len(foc)}')
    F = foc[0]
    for s in S: s['failed_calipers'] = '' if s['focal'] else calipers(F, s)
    nat = [s for s in S if not s['focal']]; matched = [s for s in nat if not s['failed_calipers']]; inference = len(matched) >= K.N05_MIN_SETS
    log('natural sets', len(nat), '; matched', len(matched), '; inference', inference)
    CALI = [('contract', {}), ('flank state free', dict(flank=False)), ('>= 4 junctions, flank state free', dict(flank=False, copies=4)), ('>= 3 junctions, flank state free', dict(flank=False, copies=3)),
            ('>= 2 junctions, flank state free', dict(flank=False, copies=2)), ('any length, GC and complexity, flank state free', dict(flank=False, length=99, gc=9, cx=9)),
            ('any host motif, flank state free', dict(flank=False, motif=False)), ('any host motif, length, GC and complexity, flank state free', dict(flank=False, motif=False, length=99, gc=9, cx=9))]
    LAD = [dict(calipers=n, matched_sets=sum(not calipers(F, s, **kw) for s in nat), used_for_the_gate='yes' if n == 'contract' else 'no') for n, kw in CALI]
    cov = ['junctions', 'length_median', 'gc', 'complexity', 'same_left_entry', 'same_right_entry']; hm = F['host_motif']; BAL = []
    for n, v in (('all natural sets', nat), (f'natural sets, host {hm}', [s for s in nat if s['host_motif'] == hm]), ('matched sets', matched)):
        for c in cov:
            x = np.array([s[c] for s in v], float); sd = x.std(ddof=1) if len(x) > 1 else 0
            BAL.append(dict(pool=n, sets=len(v), covariate=c, focal=round(F[c], 4), pool_mean=round(x.mean(), 4) if len(x) else '', pool_sd=round(sd, 4) if len(x) > 1 else '', standardised_difference=round((F[c] - x.mean()) / sd, 3) if sd > 0 else ''))
    # ---------------- scores, after the gate
    for s in S:
        js = s['js']; inv = any(j['inv'] for j in js); s['inverted_members'] = int(inv)
        s['min_pairwise_identity'] = round(min_identity([j['seq'] for j in js], inv), 2)
        s['min_pairwise_identity_first5'] = round(min_identity([j['seq'] for j in js[:K.N05_COPIES]], inv), 2) if len(js) >= K.N05_COPIES else ''
        x = shared_extent(fa[s['haplotype']], js) if len({j['seq'] for j in js}) == 1 else ('', '')
        s['identical_left_bp'], s['identical_right_bp'] = x; s['identical_interval_bp'] = len(js[0]['seq']) + x[0] + x[1] if x[0] != '' else ''
    P = p_upper(F['min_pairwise_identity_first5'], np.array([s['min_pairwise_identity_first5'] for s in matched])) if inference else ''
    DES = []
    for n, v in (('matched sets', matched), (f'host {hm}, >= 5 junctions', [s for s in nat if s['host_motif'] == hm and s['junctions'] >= 5]), (f'host {hm}, >= 3 junctions', [s for s in nat if s['host_motif'] == hm and s['junctions'] >= 3]),
                 ('any host, >= 5 junctions', [s for s in nat if s['junctions'] >= 5]), ('any host, >= 2 junctions', nat)):
        DES.append(dict(pool=n, sets=len(v), fully_identical=sum(s['min_pairwise_identity'] == 100 for s in v), median_min_identity=round(float(np.median([s['min_pairwise_identity'] for s in v])), 2) if v else '',
                        identical_interval_at_least_focal=sum(s['identical_interval_bp'] != '' and F['identical_interval_bp'] != '' and s['identical_interval_bp'] >= F['identical_interval_bp'] for s in v)))
    cols = ['annotation', 'set_id', 'haplotype', 'host_motif', 'chrom', 'start0', 'end', 'runs', 'focal'] + cov + ['failed_calipers', 'min_pairwise_identity', 'min_pairwise_identity_first5', 'inverted_members', 'identical_left_bp', 'identical_right_bp', 'identical_interval_bp']
    CALB = calibration(); J = [dict(chrom=j['chrom'], start0=j['s'], end=j['e'], sequence=j['seq'], entry_left=j['left'], entry_right=j['right']) for j in F['js']]
    T = [('N05_junction_sets.tsv', S, cols), ('N05_matched_controls.tsv', matched, cols), ('N05_caliper_counts.tsv', LAD, list(LAD[0])), ('N05_balance.tsv', BAL, list(BAL[0])), ('N05_calibration.tsv', CALB, list(CALB[0])), ('N05_description.tsv', DES, list(DES[0])), ('N05_focal_junctions.tsv', J, list(J[0]))]
    for n, rows, c in T: write_tsv(f'{o}/{n}', rows, c)
    wrong = sum(len(read_tsv(f'{o}/{n}')) != len(rows) for n, rows, _ in T)
    CK = [check_row('junction_sequence_reextracted', 'all', nj, bad, 'FASTA slice equals the table'), check_row('junctions_close', 'all', nj, abs(nj - single - sum(len(s['js']) for s in S)), f'in sets of >= 2 + {single} alone (the rest of the group failed the module guard)'),
          check_row('files_reopened_row_counts', 'all', len(T), wrong, ''), check_row('focal_five_junctions_47bp', 'Mac', 1, int((F['junctions'], F['length_median']) != (5, 47.0)), '')]
    write_tsv(f'{o}/CHECKS.tsv', CK, CHECK_COLUMNS)
    with open(f'{o}/N05_SUMMARY.json', 'w', encoding='utf-8', newline='\n') as fh:
        json.dump(dict(version=VERSION, **CG.provenance(a), natural_sets=len(nat), matched_sets=len(matched), state='INFERENCE (N05-A)' if inference else f'DESCRIPTIVE (N05-C): fewer than {K.N05_MIN_SETS} matched sets', P=P, focal={k: F[k] for k in cols}), fh, indent=1)
    for c in CK: print(c['check'], c['n_tested'], c['n_fail'], c['result'])
    log('done'); return int(any(c['result'] == 'FAIL' for c in CK))


if __name__ == '__main__':
    sys.exit(main())
