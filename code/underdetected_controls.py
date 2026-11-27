#!/usr/bin/env python3
"""underdetected_controls.py (2026-11-20, diagnostic) POS- / NEG- controls of underdetected_detector.py.

  POS-synthetic  random units of 21, 50, 150, 400 bp (8 replicates each), every copy mutated independently at 5 / 10 / 15 % (80 %
                 substitutions, 10 % 1-bp deletions, 10 % insertions of 1-3 bp), copies = max(8, ceil(2,000 / unit)), inserted in the middle of a random 30-kb
                 genome window (both haplotypes alternately). Detected = a stretch covering >= 50 % of the insert with primitive
                 period within 5 % of the unit; wrong_period = covered but period off.
  POS-real       v4.9 catalogue runs of MacSat03 (225 bp), MacSat168 (641 bp), GarSat03, GarSat05 (up to 15 runs each, >= 2 kb):
                 share of run bp covered by stretches whose period is the unit, a divisor or a multiple (+-5 %)
                 (covered_frac; detected = >= 0.5) and by stretches of any period (covered_any_period).
  NEG-genome     150 random 30-kb windows per haplotype (N share < 1 %): stretches per Mb by class, and the share of their bp inside
                 a v4.8 or v4.9 run (real tandem repeats the pipeline also found).
  NEG-shuffled   the same windows, bases shuffled: stretches per Mb (false positives of the detector itself).
Output: <out dir>/controls.tsv (one row per test item) and controls_summary.tsv.
usage: python -E -P underdetected_controls.py <out dir>
"""
import sys, os, csv, math, collections
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
import underdetected_detector as U
from satutils import io
V8 = 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15'; V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'
rng = np.random.default_rng(20261120)


def mutate(unit, rate):
    s = []
    for b in unit:
        r = rng.random()
        if r < rate * 0.8: s.append('ACGT'[(('ACGT'.index(b)) + rng.integers(1, 4)) % 4])
        elif r < rate * 0.9: pass                                                  # deletion (1 bp; longer ones below)
        elif r < rate: s.append(b); s.append(''.join(rng.choice(list('ACGT'), rng.integers(1, 4))))
        else: s.append(b)
    return ''.join(s)


def runs_of(path):
    d = collections.defaultdict(list)
    for r in csv.DictReader(open(path), delimiter='\t'): d[r['chrom']].append((int(r['start0']), int(r['end'])))
    return {c: U_merge(v) for c, v in d.items()}


def U_merge(v):
    m = []
    for s, e in sorted(v):
        if m and s <= m[-1][1]: m[-1][1] = max(m[-1][1], e)
        else: m.append([s, e])
    return m


def cov(iv, s, e):
    return sum(max(0, min(e, b) - max(s, a)) for a, b in iv if b > s and a < e)


def rand_windows(fa, n, W=30000):
    chroms = [(c, v[0]) for c, v in fa.idx.items() if v[0] > 1_000_000]; tot = sum(l for _, l in chroms); out = []
    while len(out) < n:
        x = rng.integers(0, tot)
        for c, l in chroms:
            if x < l: break
            x -= l
        x = min(x, l - W); s = fa.get(c, x, x + W)
        if s.count('N') < 0.01 * W: out.append((c, int(x), s))
    return out


def main():
    od = sys.argv[1]; os.makedirs(od, exist_ok=True); rows = []
    FA = {G: io.Fasta(U.FASTA.format(G=G)) for G in ('Gar', 'Mac')}
    RUNS = {G: [runs_of(f'{V}/run/cat59/59_catalogue_{G}.tsv') for V in (V8, V9)] for G in ('Gar', 'Mac')}
    bg = {G: rand_windows(FA[G], 150) for G in ('Gar', 'Mac')}
    # NEG-genome / NEG-shuffled
    for G in ('Gar', 'Mac'):
        for c, x, s in bg[G]:
            for kind, seq in (('NEG-genome', s), ('NEG-shuffled', ''.join(rng.permutation(list(s))))):
                res = U.detect(U.to_codes(seq), 0)
                inrun = sum(max(cov(RUNS[G][0].get(c, []), x + r['start'], x + r['end']), cov(RUNS[G][1].get(c, []), x + r['start'], x + r['end'])) for r in res) if kind == 'NEG-genome' else 0
                byc = collections.Counter(); bpc = collections.Counter()
                for r in res: byc[r['unit_class']] += 1; bpc[r['unit_class']] += r['length']
                rows.append(dict(group=kind, haplotype=G, item=f'{c}:{x}', unit_bp='NA', mutation='NA', length=len(s), n_calls=len(res),
                                 calls_micro=byc['micro_1-9'], calls_mini=byc['mini_10-99'], calls_sat=byc['satellite_100plus'],
                                 call_bp=sum(bpc.values()), call_bp_in_run=inrun, detected='NA', period_found='NA', covered_frac='NA', covered_any_period='NA'))
        print('neg done', G, flush=True)
    # POS-synthetic
    k = 0
    for unit in (21, 50, 150, 400):
        for mut in (0.05, 0.10, 0.15):
            for rep in range(8):
                G = ('Gar', 'Mac')[k % 2]; c, x, s = bg[G][k % 150]; k += 1
                u = ''.join(rng.choice(list('ACGT'), unit)); n = max(8, math.ceil(2000 / unit))
                arr = ''.join(mutate(u, mut) for _ in range(n)); s0 = 15000 - len(arr) // 2; seq = s[:s0] + arr + s[s0 + len(arr):]
                res = U.detect(U.to_codes(seq), 0); ins = (s0, s0 + len(arr))
                best = None
                for r in res:
                    o = max(0, min(ins[1], r['end']) - max(ins[0], r['start']))
                    if o > 0 and (best is None or o > best[0]): best = (o, r)
                cf = sum(max(0, min(ins[1], r['end']) - max(ins[0], r['start'])) for r in res) / len(arr)
                ok = best is not None and cf >= 0.5 and abs(best[1]['primitive_bp'] - unit) <= 0.05 * unit
                rows.append(dict(group='POS-synthetic', haplotype=G, item=f'unit{unit}_mut{int(mut * 100)}_rep{rep}', unit_bp=unit, mutation=mut,
                                 length=len(arr), n_calls=len(res), calls_micro='NA', calls_mini='NA', calls_sat='NA', call_bp='NA', call_bp_in_run='NA',
                                 detected='yes' if ok else ('wrong_period' if best and cf >= 0.5 else 'no'),
                                 period_found=best[1]['primitive_bp'] if best else 'NA', covered_frac=round(cf, 3), covered_any_period='NA'))
    print('pos synthetic done', flush=True)
    # POS-real
    want = {'Mac': ('MacSat03', 'MacSat168'), 'Gar': ('GarSat03', 'GarSat05')}
    for G, fams in want.items():
        cat = list(csv.DictReader(open(f'{V9}/run/cat59/59_catalogue_{G}.tsv'), delimiter='\t'))
        for fam in fams:
            rr = [r for r in cat if r['family'] == fam and int(r['bp']) >= 2000][:15]
            for r in rr:
                c, s, e, ub = r['chrom'], int(r['start0']), int(r['end']), int(r['unit_bp'])
                res = U.detect(U.to_codes(FA[G].get(c, s - 3000, e + 3000)), s - 3000)
                good = [q for q in res if any(abs(q[key] * m - ub) <= 0.05 * ub or abs(q[key] - ub * m) <= 0.05 * ub * m
                                                for key in ('primitive_bp', 'period_bp') for m in (1, 2, 3, 4))]
                cf = sum(max(0, min(e, q['end']) - max(s, q['start'])) for q in good) / (e - s)
                cfa = sum(max(0, min(e, q['end']) - max(s, q['start'])) for q in res) / (e - s)
                per = collections.Counter(q['primitive_bp'] for q in res for _ in range(max(1, q['length'] // 100))).most_common(1)
                rows.append(dict(group='POS-real', haplotype=G, item=f"{fam}|{r['run_id']}", unit_bp=ub, mutation='NA', length=e - s, n_calls=len(res),
                                 calls_micro='NA', calls_mini='NA', calls_sat='NA', call_bp='NA', call_bp_in_run='NA',
                                 detected='yes' if cf >= 0.5 else ('wrong_period' if cfa >= 0.5 else 'no'), period_found=per[0][0] if per else 'NA', covered_frac=round(cf, 3),
                                 covered_any_period=round(cfa, 3)))
    print('pos real done', flush=True)
    io.write_table(os.path.join(od, 'controls.tsv'), rows)
    # summary
    S = []
    for grp in ('NEG-shuffled', 'NEG-genome'):
        x = [r for r in rows if r['group'] == grp]; mb = sum(r['length'] for r in x) / 1e6
        S.append(dict(group=grp, subset='all', n_items=len(x), detected_or_calls=sum(r['n_calls'] for r in x), rate=f"{sum(r['n_calls'] for r in x) / mb:.2f} calls/Mb",
                      note=f"micro {sum(r['calls_micro'] for r in x)}, mini {sum(r['calls_mini'] for r in x)}, sat {sum(r['calls_sat'] for r in x)}; "
                           f"{sum(r['call_bp'] for r in x)} bp called, {sum(r['call_bp_in_run'] for r in x)} bp of it inside a v4.8/v4.9 run"))
    for grp in ('POS-synthetic',):
        for unit in (21, 50, 150, 400):
            for mut in (0.05, 0.10, 0.15):
                x = [r for r in rows if r['group'] == grp and r['unit_bp'] == unit and r['mutation'] == mut]
                d = sum(r['detected'] == 'yes' for r in x)
                S.append(dict(group=grp, subset=f'unit {unit} bp, {int(mut * 100)} % mutated', n_items=len(x), detected_or_calls=d, rate=f'{d / len(x):.2f} sensitivity',
                              note='periods found: ' + ','.join(str(r['period_found']) for r in x)))
    for G, fams in want.items():
        for fam in fams:
            x = [r for r in rows if r['group'] == 'POS-real' and r['item'].startswith(fam + '|')]
            if not x: continue
            d = sum(r['detected'] == 'yes' for r in x)
            S.append(dict(group='POS-real', subset=fam, n_items=len(x), detected_or_calls=d, rate=f'{d / len(x):.2f} sensitivity',
                          note=f"median covered at the unit period {np.median([r['covered_frac'] for r in x]):.2f}, at any period {np.median([r['covered_any_period'] for r in x]):.2f}; unit {x[0]['unit_bp']}; periods found " + ','.join(str(r['period_found']) for r in x)))
    io.write_table(os.path.join(od, 'controls_summary.tsv'), S)
    for s in S: print(s)


if __name__ == '__main__':
    main()
