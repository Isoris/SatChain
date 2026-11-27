"""inspect_monomer_checks.py (plot inspection 2026-11-17; reads denovo_final tables only, writes to plot_inspection_2026-11-17/checks)
A edge / clustering of linked positions; C sub-period scan of representatives; E between-array share of variation (Fst-like, label shuffle);
F runs of variants along arrays (shuffle); H close pairs of variable positions."""
import csv, os, sys, random, collections
import numpy as np, edlib
V = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))).replace(os.sep, '/')   # v4.9 copy 2026-11-18: root = parent of code/ (was the v4.8 tree); O = V + '/plot_inspection_2026-11-17/checks'; os.makedirs(O, exist_ok=True)
random.seed(1); rng = np.random.default_rng(1)
comp = str.maketrans('ACGT', 'TGCA'); rc = lambda s: s.translate(comp)[::-1]; B = dict(A=0, C=1, G=2, T=3)
def project(ref, s):
    best = None
    for q in (s, rc(s)):
        a = edlib.align(ref[:min(len(ref), len(q))], q + q, mode='HW', task='locations')
        if best is None or a['editDistance'] < best[0]: best = (a['editDistance'], q, a['locations'][0][0] % len(q))
    _, q, k = best; q = q[k:] + q[:k]
    cig = edlib.align(q, ref, mode='NW', task='path')['cigar']; row = np.full(len(ref), 4, np.int8); i = j = 0; num = ''
    for ch in cig:
        if ch.isdigit(): num += ch; continue
        n = int(num); num = ''
        if ch in '=X':
            for _ in range(n): row[j] = B.get(q[i], 4); i += 1; j += 1
        elif ch == 'I': i += n
        elif ch == 'D': j += n
    return row
if __name__ == '__main__':
  for G in ('Gar', 'Mac'):
    D = f'{V}/denovo_final_2026-11-17/{G}'
    fams = {r['family']: r for r in csv.DictReader(open(f'{D}/families.tsv'), delimiter='\t')}
    seqs = {r['array_id'] + '|' + r['monomer_class']: r['sequence'] for r in csv.DictReader(open(f'{D}/support.tsv'), delimiter='\t')}
    dp = collections.defaultdict(list)
    for r in csv.DictReader(open(f'{D}/diagnostic_positions.tsv'), delimiter='\t'): dp[r['family']].append(int(r['rep_position_1based']))
    cop = collections.defaultdict(list)
    for r in csv.DictReader(open(f'{D}/sampled_copies.tsv'), delimiter='\t'): cop[r['family']].append(r)
    var = {}
    for r in csv.DictReader(open(f'{D}/copy_variants.tsv'), delimiter='\t'): var[(r['chrom'], r['start0'])] = r['variant']
    gal = set(x[:-4] for x in os.listdir(f'{D}/gallery/png'))
    # ---- A: linked positions along the unit
    with open(f'{O}/A_linked_position_clustering_{G}.tsv', 'w', newline='\n') as fh:
        fh.write('family\tunit_bp\tn_linked\tfirst10pct\tlast10pct\tedge10pct_share\tspan_share\tnull_span_share_mean\tp_span_as_small\tlargest_window_20pct_share\tp_window\tpositions\n')
        for f, p in dp.items():
            L = int(fams[f]['rep_length_bp']); n = len(p)
            if n < 3: continue
            p = sorted(p); a = np.array(p)
            f10 = (a <= 0.1 * L).sum(); l10 = (a > 0.9 * L).sum()
            def stat(x):
                x = np.sort(x); span = (x[-1] - x[0]) / L
                w = max(((x >= s) & (x < s + 0.2 * L)).sum() for s in x) / len(x); return span, w
            sp, w = stat(a); ns = []; nw = []
            for _ in range(1000):
                x = rng.choice(np.arange(1, L + 1), n, replace=False); s_, w_ = stat(x); ns.append(s_); nw.append(w_)
            fh.write(f"{f}\t{L}\t{n}\t{f10}\t{l10}\t{(f10 + l10) / n:.3f}\t{sp:.3f}\t{np.mean(ns):.3f}\t{(np.array(ns) <= sp).mean():.4f}\t{w:.3f}\t{(np.array(nw) >= w).mean():.4f}\t{','.join(map(str, p))}\n")
    # ---- C: sub-period scan of representatives of complex families with unit >= 24 bp
    with open(f'{O}/C_subperiod_scan_{G}.tsv', 'w', newline='\n') as fh:
        fh.write('family\tin_gallery\tunit_bp\tconfident_bp\tbest_division\tsubunit_bp\tidentity_at_shift\tidentity_div2\tidentity_div3\tidentity_div4\n')
        for f, F in fams.items():
            if F['sequence_type'] != 'complex' or F['representative'] not in seqs: continue
            s = seqs[F['representative']]; L = len(s)
            if L < 24 or (int(F['confident_bp']) < 3000 and f not in gal): continue
            ids = {}
            for k in (2, 3, 4):
                sh = round(L / k); t = s[sh:] + s[:sh]
                ids[k] = 1 - edlib.align(s, t, mode='NW', task='distance')['editDistance'] / L
            b = max(ids, key=ids.get)
            fh.write(f"{f}\t{int(f in gal)}\t{L}\t{F['confident_bp']}\t{b}\t{round(L / b)}\t{ids[b]:.3f}\t{ids[2]:.3f}\t{ids[3]:.3f}\t{ids[4]:.3f}\n")
    # ---- E, F, H on gallery families
    fe = open(f'{O}/E_between_array_share_{G}.tsv', 'w', newline='\n'); fe.write('family\tunit_bp\tcopies\tarrays\tvariable_positions\tbetween_array_share\tnull_mean\tnull_max\tregime\n')
    ff = open(f'{O}/F_variant_runs_along_array_{G}.tsv', 'w', newline='\n'); ff.write('family\tarray\tcopies_sampled\tvariants\tmajor_share\truns\tnull_runs_mean\tnull_runs_sd\tz\treading\n')
    fh_ = open(f'{O}/H_close_pairs_{G}.tsv', 'w', newline='\n'); fh_.write('family\tunit_bp\tvariable_positions\tpairs_within_3bp\tpairs_at_half_unit\tpositions\n')
    for f in sorted(gal, key=lambda f: -int(fams[f]['confident_bp'])):
        rows = cop.get(f, [])
        if not rows: continue
        ref = seqs[fams[f]['representative']]; L = len(ref)
        M = np.array([project(ref, r['sequence']) for r in rows]); arr = np.array([r['array_id'] for r in rows])
        cols = []
        for c in range(L):
            col = M[:, c]; ok = col < 4
            if ok.mean() < 0.8: continue
            cnt = np.bincount(col[ok], minlength=4); o = np.argsort(-cnt)
            if cnt[o[1]] / ok.sum() >= 0.10: cols.append(c)
        P = [c + 1 for c in cols]
        close = sum(1 for i in range(len(P)) for j in range(i + 1, len(P)) if P[j] - P[i] <= 3)
        half = sum(1 for i in range(len(P)) for j in range(i + 1, len(P)) if abs((P[j] - P[i]) - L / 2) <= 1)
        fh_.write(f"{f}\t{L}\t{len(P)}\t{close}\t{half}\t{','.join(map(str, P))}\n")
        ua = sorted(set(arr))
        if len(ua) >= 2 and cols:
            def share(lab):
                num = den = 0
                for c in cols:
                    col = M[:, c]; ok = col < 4; x = col[ok]; l_ = lab[ok]
                    pt = np.bincount(x, minlength=4) / len(x); ht = 1 - (pt ** 2).sum()
                    hw = 0
                    for a_ in set(l_):
                        y = x[l_ == a_]; p_ = np.bincount(y, minlength=4) / len(y); hw += len(y) / len(x) * (1 - (p_ ** 2).sum())
                    num += ht - hw; den += ht
                return num / den if den else float('nan')
            obs = share(arr); nul = [share(rng.permutation(arr)) for _ in range(100)]
            reg = 'array-private' if obs >= 0.6 else ('shared across arrays' if obs <= 0.25 else 'mixed')
            fe.write(f"{f}\t{L}\t{len(rows)}\t{len(ua)}\t{len(cols)}\t{obs:.3f}\t{np.mean(nul):.3f}\t{np.max(nul):.3f}\t{reg}\n")
        by = collections.defaultdict(list)
        for r in rows:
            v = var.get((r['chrom'], r['start0']))
            if v: by[r['array_id']].append((int(r['start0']), v))
        for a_, lst in by.items():
            if len(lst) < 40: continue
            lst.sort(); x = [v for _, v in lst]; cnt = collections.Counter(x)
            if len(cnt) < 2 or cnt.most_common(1)[0][1] / len(x) > 0.9: continue
            runs = lambda y: 1 + sum(1 for i in range(1, len(y)) if y[i] != y[i - 1])
            ob = runs(x); nu = []
            for _ in range(1000): y = x[:]; random.shuffle(y); nu.append(runs(y))
            m, sd = np.mean(nu), np.std(nu); z = (ob - m) / sd if sd else 0
            rd = 'domains (fewer runs than shuffled)' if z < -3 else ('alternating (more runs)' if z > 3 else 'interleaved like shuffled')
            ff.write(f"{f}\t{a_}\t{len(x)}\t{len(cnt)}\t{cnt.most_common(1)[0][1] / len(x):.2f}\t{ob}\t{m:.1f}\t{sd:.1f}\t{z:.1f}\t{rd}\n")
    fe.close(); ff.close(); fh_.close()
    print(G, 'done')
