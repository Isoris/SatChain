"""eh_periodic_units.py (2026-11-23) - Part B: periodic / minisatellite-like unit layer for the E families with nested verdict
'periodic variant of host / minisatellite unit' (E_NESTED_PERIODICITY_2026-11-23.tsv). Rules: RESULTS/PREDECLARATION_E71_array_test_2026-11-23.txt.
Inputs (read-only): ../E_period_modules_2026-11-23/RESULTS/E_NESTED_PERIODICITY_2026-11-23.tsv, E_PERIOD_TABLE_2026-11-23.tsv.gz; genome FASTA.
Outputs: RESULTS/PERIODIC_UNIT_LAYER_2026-11-23.tsv (one row per family), RESULTS/PERIODIC_UNIT_ARRAYS_2026-11-23.tsv (family x array),
RESULTS/_periodic_copies.tsv.gz (per copy, for figures). usage: python -I -B code/eh_periodic_units.py
"""
import os, sys, collections
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from eh_common import *

PER_MIN, EXCESS, EXT_CAP = 0.8, 0.05, 500
PRIORITY = ('Mac_AG_E2', 'Mac_AC_E6', 'Mac_AC_E12')


def lagid(s, p):
    L = len(s)
    if L < 2 * p: return float('nan')
    return sum(1 for i in range(L - p) if s[i] == s[i + p]) / (L - p)


def divisors(p):
    return [d for d in range(1, p) if p % d == 0]


def unit_of(s, p):
    out = []
    for ph in range(p):
        c = collections.Counter(s[ph::p]); out.append(c.most_common(1)[0][0] if c else 'N')
    return ''.join(out)


def host_reading(u, host):
    """best host-motif phase reading of unit u (both strands); returns (mismatches, diagnostic column list)"""
    best = (len(u) + 1, [])
    if not host: return best
    for x in (host, rc(host)):
        h = len(x)
        for k in range(h):
            per = ((x[k:] + x[:k]) * (len(u) // h + 2))[:len(u)]
            diag = [i for i, (a, b) in enumerate(zip(u, per)) if a != b]
            if len(diag) < best[0]: best = (len(diag), diag)
    return best


def extend(chrom, s0, e0, u, diag, p, step):
    """extend from copy [s0, e0) in p-bp blocks (step +1 right / -1 left); unit phase anchored at s0"""
    ext = 0
    while ext < EXT_CAP:
        if step > 0: a = e0 + ext; b = a + p
        else: b = s0 - ext; a = b - p
        if a < 0 or b > len(chrom): break
        blk = chrom[a:b]
        exp = ''.join(u[(i - s0) % p] for i in range(a, b))
        ident = sum(1 for x, y in zip(blk, exp) if x == y) / p
        dpos = [i for i in range(a, b) if (i - s0) % p in diag]
        dok = sum(1 for i in dpos if chrom[i] == exp[i - a]) / len(dpos) if dpos else 0.0
        if ident >= PER_MIN and dok >= 0.5: ext += p
        else: break
    return ext


def main():
    nested = [r for r in read_tsv(f'{EPM}/E_NESTED_PERIODICITY_2026-11-23.tsv')
              if r['nested_periodicity_verdict'] == 'periodic variant of host / minisatellite unit']
    fams = {r['E_family']: r for r in nested}
    print('periodic-variant families:', len(fams))
    rows = [r for r in read_tsv(f'{EPM}/E_PERIOD_TABLE_2026-11-23.tsv.gz') if r['E_family'] in fams]
    print('copies:', len(rows))
    bylg = collections.defaultdict(list)
    for r in rows: bylg[(r['species'], r['LG'])].append(r)
    percopy = []
    for (G, lg), lst in sorted(bylg.items()):
        chrom = Fai(G).chrom(lg).decode()   # genome + strand, upper case
        for r in lst:
            f = fams[r['E_family']]
            p = int(f['best_period_3_12']) if f['best_period_3_12'] and f['best_period_lag_id'] and float(f['best_period_lag_id']) >= PER_MIN else None
            host = f['modal_measured_host_motif'] if f['modal_measured_host_motif'] not in ('', 'none') and len(f['modal_measured_host_motif']) <= 12 \
                and not f['modal_measured_host_motif'].endswith('unit') else f['block_motif']
            s0, e0 = int(r['E_start']), int(r['E_end']); seq = chrom[s0:e0]
            d = dict(species=G, E_family=r['E_family'], LG=lg, SAT_array=r['SAT_array'], direct_run_overlap=r['direct_run_overlap'],
                     E_start=s0, E_end=e0, strand=r['strand'], copy_bp=e0 - s0, period_bp=p or '', host_motif=host)
            if not p or len(seq) < 2 * p:
                d.update(testable=0, lagid_p='', host_div_max='', raw_ge08=0, supports=0, supports_pm2=0, unit='', diag_cols='', ext_left=0, ext_right=0, span_bp=e0 - s0, extends=0)
                percopy.append(d); continue
            lp = lagid(seq, p); hd = [x for x in divisors(p) + ([len(host)] if len(host) < p else []) if x < p]
            hm = max((lagid(seq, x) for x in hd), default=0.0); hm = 0.0 if hm != hm else hm
            sup = int(lp >= PER_MIN and lp >= hm + EXCESS)
            sens = 0   # sensitivity only (not used in status): any period q in p-2..p+2 passes the same rule
            for q in range(max(3, p - 2), p + 3):
                if len(seq) < 2 * q: continue
                hq = [x for x in divisors(q) + ([len(host)] if len(host) < q else []) if x < q]
                mq = max((lagid(seq, x) for x in hq), default=0.0); mq = 0.0 if mq != mq else mq
                if lagid(seq, q) >= PER_MIN and lagid(seq, q) >= mq + EXCESS: sens = 1; break
            u = unit_of(seq, p); nmm, diag = host_reading(u, host)
            el = er = 0
            if sup and diag:
                el = extend(chrom, s0, e0, u, set(diag), p, -1); er = extend(chrom, s0, e0, u, set(diag), p, +1)
            uo = u if r['strand'] != '-' else rc(u)
            d.update(testable=1, lagid_p=round(lp, 3), host_div_max=round(hm, 3), raw_ge08=int(lp >= PER_MIN), supports=sup, supports_pm2=sens, unit=uo,
                     diag_cols=len(diag), ext_left=el, ext_right=er, span_bp=e0 - s0 + el + er, extends=int(sup and el + er >= p))
            percopy.append(d)
        print(G, lg, len(lst), flush=True)
    write_tsv(f'{RES}/_periodic_copies.tsv.gz', percopy, comments=[f'per-copy periodic-unit check ({STAMP}); code/eh_periodic_units.py'])
    # family x array
    fa = collections.defaultdict(lambda: collections.Counter())
    for d in percopy:
        c = fa[(d['species'], d['E_family'], d['SAT_array'])]; c['copies'] += 1; c['tested'] += d['testable']; c['support'] += d['supports']
        c['extends'] += d['extends']
    arr_rows = [dict(species=k[0], old_E_id_alias=k[1], SAT_array=k[2], copies=v['copies'], copies_tested=v['tested'], copies_supporting=v['support'],
                     support_share=round(v['support'] / v['tested'], 3) if v['tested'] else '', copies_extending_into_flank=v['extends'])
                for k, v in sorted(fa.items(), key=lambda kv: (kv[0][0], kv[0][1], -kv[1]['copies']))]
    write_tsv(f'{RES}/PERIODIC_UNIT_ARRAYS_2026-11-23.tsv', arr_rows, comments=[
        f'PERIODIC_UNIT_ARRAYS_2026-11-23 ({STAMP}). Family x SAT array copy support for the family period (rules in PREDECLARATION_E71_array_test_2026-11-23.txt, part B).'])
    out = []
    for fam, f in fams.items():
        cps = [d for d in percopy if d['E_family'] == fam]; G = f['species']
        tested = [d for d in cps if d['testable']]; sup = [d for d in tested if d['supports']]
        p = cps[0]['period_bp'] if cps else ''
        arrs = [v for k, v in fa.items() if k[1] == fam]
        arr_ge2 = [v for v in arrs if v['tested'] >= 2]; arr_ok = [v for v in arr_ge2 if v['support'] / v['tested'] >= 0.5]
        units = collections.Counter(canon(d['unit']) for d in sup if d['unit'])
        uc = units.most_common(1)[0][0] if units else ''
        host = cps[0]['host_motif'] if cps else f['block_motif']
        ndiag = min(host_reading(uc, h)[0] for h in {host, f['block_motif']} if h) if uc else ''   # unit = host when either the measured host motif or the block motif reads it without a diagnostic column
        share = len(sup) / len(tested) if tested else 0.0
        ref_sup = 'yes' if p and float(f['best_period_lag_id'] or 0) >= PER_MIN else 'no'
        if not p: status, reason = 'NOT SUPPORTED', 'phase variant of host motif: no period 3-12 >= 0.8 (' + f['verdict_detail'] + ')'
        elif uc and ndiag == 0: status, reason = 'NOT SUPPORTED', f'unit = host motif {host} (no diagnostic column)'
        elif not tested: status, reason = 'NOT SUPPORTED', 'no copy long enough (>= 2 x period)'
        elif share < 0.5: status, reason = 'NOT SUPPORTED', f'copy support {share:.2f} < 0.50 (reference alone does not count)'
        elif len(arr_ok) < 3: status, reason = 'NOT SUPPORTED', f'{len(arr_ok)} array(s) with >= 2 tested copies and >= 50 % support (< 3)'
        else: status, reason = 'PROVISIONAL', f'copy support {share:.2f}; {len(arr_ok)} arrays with >= 50 % support'
        spans = [d['span_bp'] for d in sup]; ext = [d['ext_left'] + d['ext_right'] for d in sup]
        top = sorted(((k[2], v) for k, v in fa.items() if k[1] == fam), key=lambda kv: -kv[1]['tested'])[:12]
        out.append(dict(species=G, old_E_id_alias=fam, proposed_layer='periodic / minisatellite-like unit', nested_verdict_detail=f['verdict_detail'],
                        period_bp=p, host_motif=host, unit_consensus=uc, unit_diagnostic_columns=ndiag, reference_consensus=f['reference'],
                        reference_period_lag_identity=f['best_period_lag_id'], reference_supports=ref_sup,
                        copies_total=len(cps), copies_tested=len(tested), copies_supporting=len(sup), copy_support_share=round(share, 3),
                        copies_lagid_ge08_raw=sum(d['raw_ge08'] for d in tested),
                        copies_supporting_any_period_pm2_sensitivity=sum(d['supports_pm2'] for d in tested),
                        copies_supporting_direct=sum(1 for d in sup if d['direct_run_overlap'] == 'yes'),
                        arrays_total=len(arrs), arrays_with_ge2_tested=len(arr_ge2), arrays_supporting=len(arr_ok),
                        arrays_with_any_supporting_copy=sum(1 for v in arrs if v['support']),
                        per_array_support_top12=';'.join(f"{a}:{v['support']}/{v['tested']}" for a, v in top),
                        E_call_bp_median=float(np.median([d['copy_bp'] for d in cps])) if cps else '',
                        periodic_span_bp_median=float(np.median(spans)) if spans else '', flank_extension_bp_median=float(np.median(ext)) if ext else '',
                        share_supporting_copies_extending=round(sum(d['extends'] for d in sup) / len(sup), 3) if sup else '',
                        status=status, status_reason=reason, E_homology_edges_between_loci='none (periodic unit; not an E family edge)'))
    out.sort(key=lambda r: (r['old_E_id_alias'] not in PRIORITY, r['status'] != 'PROVISIONAL', r['species'], -r['copies_total']))
    write_tsv(f'{RES}/PERIODIC_UNIT_LAYER_2026-11-23.tsv', out, comments=[
        f'PERIODIC_UNIT_LAYER_2026-11-23 ({STAMP}). Families with nested verdict "periodic variant of host / minisatellite unit"; old E id kept as alias.',
        'copy supports the period p when lag identity at p >= 0.8 and >= 0.05 above the best lag identity at proper divisors of p / host motif length '
        '(host (AC)n alone does not count); copies < 2p untestable. PROVISIONAL = >= 50 % of tested copies support p and >= 3 SAT arrays with >= 2 tested '
        'copies and >= 50 % support; else NOT SUPPORTED. periodic_span = copy + flank extension in p-bp blocks (>= 0.8 identity to the copy unit and '
        '>= half of the diagnostic columns). copies_supporting_any_period_pm2_sensitivity = same rule at any period p-2..p+2 (sensitivity, not used for status). These units give no E homology edges between loci. Gar = C. gariepinus, Mac = C. macrocephalus.'])
    c = collections.Counter((r['species'], r['status']) for r in out); print(c)
    for r in out[:3]: print({k: r[k] for k in ('old_E_id_alias', 'period_bp', 'unit_consensus', 'copies_tested', 'copies_supporting', 'copy_support_share',
                                                'arrays_supporting', 'arrays_with_ge2_tested', 'periodic_span_bp_median', 'E_call_bp_median', 'share_supporting_copies_extending', 'status', 'status_reason')})


if __name__ == '__main__':
    main()
