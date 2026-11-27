"""p9_rates.py (2026-11-17, pattern 9; reads P9_variation_regimes/collect, families_<G>.tsv, positions_<G>.tsv and the letter trees).
NEW CHANGES = single-copy changes: a base carried by exactly one copy of its array (group = (subfamily, array)) and different from the
consensus of the copy's own version (unplaced copies: the array's main base). All stored copies of every array are used (no cap).
  rates      per array: unique-in-array events per copy and position (depends on the number of copies) and the exact rarefied rate at
             DEPTHS copies (p9_utils.rarefied_single_copy_rate), plus the stricter unique-in-family count; per (array, version) cell
             with >= MINCELL copies; per position (pooled over arrays); per family.
  LOCATION vs SEQUENCE
    cells    relative rate of a cell (rate at depth 50 / exposure-weighted family mean - 1); covariance between cells of the SAME VERSION
             (consensus >= 98.5 % identical, satutils.versions.global_versions) in DIFFERENT arrays = sequence part; covariance between
             DIFFERENT versions in the SAME array = array (location) part; both as share of the cell-to-cell variance left after
             removing Poisson noise; interval = bootstrap over arrays, p = labels permuted between the cells of a family.
    cen/arm  arrays inside vs outside a candidate centromere interval within one subfamily: ratio of depth-100 rates
             (stratified, bootstrap over arrays inside strata, labels permuted inside strata).
    run end  copies at the end of a run of touching copies (first / last copy; runs >= 8 copies) vs copies >= 3 from an end, and the
             outer 10 % vs the middle 50 % of an array: Mantel-Haenszel rate ratio over arrays for single-copy changes and for
             recurrent differences from the version consensus.
    position Poisson two-way table (array x position) per family: deviance removed by the array term and by the position term per
             degree of freedom (1 = nothing), dispersion of the per-position counts, correlation of the per-position rates between two
             halves of the arrays.
  SPECTRUM   12 types per available base, transitions / transversions, GC>AT vs AT>GC, CpG effect for: single-copy changes, the
             stricter unique-in-family ones, rare shared bases inside an array (2 copies .. 5 %; one event each; main base = ancestral),
             array main base differing from the family main base (one event per position and base), and the rooted letter-tree
             branches (direction from the other species); per genome, per regime, bootstrap over arrays (trees: over families).
Outputs (P9 folder): arrays_rates_<G>.tsv, cells_<G>.tsv, position_rates_<G>.tsv, family_rates_<G>.tsv, tests_location_sequence.tsv,
spectrum.tsv, spectrum_context.tsv, detector_single_copy_rate.tsv
usage: p9_rates.py"""
import sys, os, csv, collections, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from satutils_contrib import p9_utils as U
from satutils.versions import call_versions, global_versions, ABC
csv.field_size_limit(1 << 30)
R = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); P9 = f'{R}/patterns_2026-11-17/P9_variation_regimes'
MINCOP = 100; MINGRP = 50; MINCELL = 50; DEPTHS = (50, 100, 200, 400, 800); RUNMIN = 8; RARE = 0.05; NB = 1000; t0 = time.time()
f4 = lambda x: 'NA' if x is None or x != x else f'{x:.4g}'
def rows(p): return list(csv.DictReader(open(p), delimiter='\t'))
def wr(p, rs):
    keys = []
    for r in rs:
        for k in r:
            if k not in keys: keys.append(k)
    with open(p, 'w', newline='\n') as fh:
        fh.write('\t'.join(keys) + '\n'); [fh.write('\t'.join(str(r.get(k, 'NA')) for k in keys) + '\n') for r in rs]
def spec_vec(): return dict(c=np.zeros((4, 4)), av=np.zeros(4), cpg=0.0, cav=0.0, nav=0.0)
def spec_add(a, b):
    a['c'] += b['c']; a['av'] += b['av']; a['cpg'] += b['cpg']; a['cav'] += b['cav']; a['nav'] += b['nav']
def spec_sum(v):
    return U.spectrum_summary({(i, j): v['c'][i, j] for i in range(4) for j in range(4) if i != j}, v['av'], v['cpg'], v['cav'], v['nav'])
def spec_boot(units, seed=1):
    """units = list of spec_vec (arrays or families). Summary of the pooled spectrum + bootstrap 2.5-97.5 % over units"""
    tot = spec_vec(); [spec_add(tot, u) for u in units]; s = spec_sum(tot); rng = np.random.default_rng(seed); bs = collections.defaultdict(list)
    if len(units) >= 5:
        C = np.array([u['c'] for u in units]); A = np.array([u['av'] for u in units]); X = np.array([[u['cpg'], u['cav'], u['nav']] for u in units])
        for _ in range(NB):
            i = rng.integers(0, len(units), len(units)); b = spec_sum(dict(c=C[i].sum(0), av=A[i].sum(0), cpg=X[i, 0].sum(), cav=X[i, 1].sum(), nav=X[i, 2].sum()))
            for k in ('ts_tv', 'gc_at_bias', 'cpg_effect', 'equilibrium_gc'):
                if k in b and b[k] == b[k]: bs[k].append(b[k])
    for k in ('ts_tv', 'gc_at_bias', 'cpg_effect', 'equilibrium_gc'):
        s[k + '_lo'], s[k + '_hi'] = (np.percentile(bs[k], [2.5, 97.5]) if len(bs[k]) > 50 else (float('nan'), float('nan')))
    return s, tot
ARR = []; CELL = []; PR = []; FR = []; TEST = []; SPEC = []; CTX = []; DET = []
for G in ('Gar', 'Mac'):
    fams = [(r['family'], int(r['unit_bp']), r['representative_sequence']) for r in rows(f'{P9}/collect/{G}/families_collected.tsv') if int(r['copies_stored']) >= MINCOP]
    regime = {r['family']: r['regime'] for r in rows(f'{P9}/families_{G}.tsv')}; plabel = {(r['family'], int(r['position_1based'])): r['label'] for r in rows(f'{P9}/positions_{G}.tsv')}
    SP = collections.defaultdict(list)       # (class, scope) -> list of unit spectra
    grows = []; cells = []; endc = []; excl = collections.Counter(); hot = collections.defaultdict(lambda: [0.0, 0])
    for F, L, ref in fams:
        M = np.load(f'{P9}/collect/{G}/{F}.npy'); allr = rows(f'{P9}/collect/{G}/{F}.meta.tsv'); st = [r for r in allr if int(r['row']) >= 0]
        for r in allr:
            if int(r['run_len']) >= RUNMIN:
                d = min(int(r['run_pos']), int(r['run_len']) - 1 - int(r['run_pos'])); k = 'end' if d == 0 else 'interior' if d >= 3 else 'near'; excl[(k, 'all')] += 1; excl[(k, 'not eligible')] += r['eligible'] == '0'
        valid = (M < 4).mean(0) >= 0.8; vi = np.where(valid)[0]; Lv = len(vi)
        if Lv < 5: continue
        Mv = M[:, vi]; famC = np.stack([(Mv == b).sum(0) for b in range(4)], 1); fmaj = famC.argmax(1); refv = np.array([U.BS.index(c) if c in U.BS else 4 for c in ref])[vi]
        adj = np.diff(vi, prepend=-9) == 1; adjn = np.diff(vi, append=10 ** 9) == 1        # neighbours inside the valid set
        gid = collections.defaultdict(list)
        for i, r in enumerate(st): gid[(r['subfamily'], r['array'])].append(i)
        E = []; NX = []; cons = {}; fam_spec = spec_vec(); fixed_seen = set(); fgroups = []
        for (sf, a), ii in sorted(gid.items()):
            if len(ii) < MINGRP: continue
            ii = np.array(ii); X = Mv[ii]; n = len(ii); C = np.stack([(X == b).sum(0) for b in range(4)], 1); nj = C.sum(1); mj = C.argmax(1); rr = U.rarefied_single_copy_rate(C, DEPTHS)
            lab = call_versions(X, absorb=True)[0]; refm = np.repeat(mj[None, :], n, 0).astype(np.int8); vcons = {}
            for v in sorted(set(lab.tolist()) - {-1}):
                w = lab == v; cv = np.stack([(X[w] == b).sum(0) for b in range(4)], 1); c_ = np.where(cv.sum(1) > 0, cv.argmax(1), mj).astype(np.int8); refm[w] = c_; vcons[v] = c_
            ev, per = U.single_copy_events(X, refm); okc = (X < 4) & (refm < 4); expo = okc.sum(1); recur = ((X != refm) & okc).sum(1) - per
            famev = int(((famC == 1) & (C == 1)).sum()); meta = [st[i] for i in ii]; chrom = meta[0]['chrom']; s0 = min(int(r['start0']) for r in meta); e0 = max(int(r['end']) for r in meta); cen = float(np.mean([int(r['cen']) for r in meta]))
            # spectra of this group
            def avail(sv, cons_, w):
                for b in range(4): sv['av'][b] += w[cons_ == b].sum()
                nx = np.append(cons_[1:], 4); pv = np.append(4, cons_[:-1]); cp = ((cons_ == 1) & (nx == 2) & adjn) | ((cons_ == 2) & (pv == 1) & adj); sv['cav'] += w[cp].sum(); sv['nav'] += w[((cons_ == 1) | (cons_ == 2)) & ~cp].sum()
            s_new = spec_vec(); avail(s_new, mj, nj.astype(float)); s_str = spec_vec(); avail(s_str, mj, nj.astype(float)); ecount = np.zeros(Lv)
            for (i, j, fr, to, bb, ba) in ev:
                ecount[j] += 1; iscpg = (fr == 1 and to == 3 and ba == 2 and adjn[j]) or (fr == 2 and to == 0 and bb == 1 and adj[j])
                for sv, use in ((s_new, True), (s_str, famC[j, to] == 1)):
                    if use: sv['c'][fr, to] += 1; sv['cpg'] += iscpg
            s_rare = spec_vec(); avail(s_rare, mj, np.ones(Lv)); nxc = np.append(mj[1:], 4); pvc = np.append(4, mj[:-1])
            for j in range(Lv):
                for b in range(4):
                    if b != mj[j] and 2 <= C[j, b] <= max(2, RARE * nj[j]):
                        s_rare['c'][mj[j], b] += 1; s_rare['cpg'] += (mj[j] == 1 and b == 3 and nxc[j] == 2 and adjn[j]) or (mj[j] == 2 and b == 0 and pvc[j] == 1 and adj[j])
            s_fix = spec_vec()
            for j in np.where((mj != fmaj) & (nj > 0))[0]:
                if (int(j), int(mj[j])) in fixed_seen: continue
                fixed_seen.add((int(j), int(mj[j]))); s_fix['c'][fmaj[j], mj[j]] += 1; s_fix['cpg'] += (fmaj[j] == 1 and mj[j] == 3 and j + 1 < Lv and fmaj[j + 1] == 2 and adjn[j]) or (fmaj[j] == 2 and mj[j] == 0 and j and fmaj[j - 1] == 1 and adj[j])
            rg = regime.get(F, 'NA')
            for cl, sv in (('new: single copy in its array', s_new), ('new, strict: single copy in the family', s_str), ('rare shared in an array (2 copies to 5 %)', s_rare)):
                SP[(cl, 'all')].append(sv); SP[(cl, 'regime: ' + rg)].append(sv)
                if F in ('GarSat03', 'GarSat04', 'MacSat03', 'MacSat06'): SP[(cl, 'family: ' + F)].append(sv)
            fgroups.append((s_fix, s_new)); E.append(ecount); NX.append(nj.astype(float))
            # run ends and array edges
            dd = np.array([min(int(r['run_pos']), int(r['run_len']) - 1 - int(r['run_pos'])) if int(r['run_len']) >= RUNMIN else -1 for r in meta]); rel = np.array([int(r['array_idx']) / max(1, int(r['array_copies']) - 1) for r in meta]); big = int(meta[0]['array_copies']) >= 40
            w_end = dd == 0; w_int = dd >= 3; w_out = big & ((rel < 0.1) | (rel > 0.9)); w_core = big & (rel >= 0.25) & (rel <= 0.75)
            endc.append(dict(family=F, group=f'{sf}|{a}', e_end=per[w_end].sum(), x_end=expo[w_end].sum(), e_int=per[w_int].sum(), x_int=expo[w_int].sum(), r_end=recur[w_end].sum(), r_int=recur[w_int].sum(),
                             e_out=per[w_out].sum(), x_out=expo[w_out].sum(), e_core=per[w_core].sum(), x_core=expo[w_core].sum(), r_out=recur[w_out].sum(), r_core=recur[w_core].sum(), n_end=int(w_end.sum()), n_int=int(w_int.sum())))
            row = dict(genome=G, family=F, subfamily=sf, array=a, chrom=chrom, start0=s0, end=e0, copies=n, positions_read=Lv, share_in_candidate_centromere=round(cen, 3), place='candidate centromere' if cen >= 0.5 else 'arm', versions=len(vcons), unplaced_share=round(float((lab < 0).mean()), 3),
                       single_copy_events=len(ev), exposure_copy_positions=int(expo.sum()), rate_all_copies=f4(len(ev) / max(1, expo.sum())), unique_in_family_events=famev, rate_unique_in_family=f4(famev / max(1, expo.sum())))
            for d in DEPTHS: row[f'rate_at_{d}_copies'] = f4(rr[f'rate_{d}']); row[f'unique_part_at_{d}'] = f4(rr[f'unique_part_{d}'])
            row['recurrent_differences_per_copy_position'] = f4(recur.sum() / max(1, expo.sum())); row['regime_of_family'] = rg; ARR.append(row); grows.append(row)
            DET.append(U.detector_row('single_copy_rate', G, a, chrom, s0, e0, item='single-copy changes', count=len(ev), frequency=f4(rr['rate_100'] if rr['rate_100'] == rr['rate_100'] else rr['rate_50']), confidence='clear' if len(ev) >= 20 else 'weak',
                                      evidence=dict(frequency_is='changes per copy and position at 100 copies (50 when fewer)', copies=n, positions=Lv, rate_all_copies=f4(len(ev) / max(1, expo.sum())), unique_in_family=famev, rate_50=f4(rr['rate_50']), rate_400=f4(rr['rate_400'])), family=F, subfamily=sf, place=row['place']))
            # cells = versions of this array
            for v, c_ in vcons.items():
                w = lab == v
                if w.sum() < MINCELL: continue
                Cc = np.stack([(X[w] == b).sum(0) for b in range(4)], 1); rc = U.rarefied_single_copy_rate(Cc, (50,)); key = (f'{sf}|{a}', ABC[v] if v < len(ABC) else f'v{v}'); cons[key] = c_
                cells.append(dict(genome=G, family=F, subfamily=sf, array=a, group=key[0], version=key[1], copies=int(w.sum()), positions_read=Lv, place=row['place'], events_unique_in_cell=rc['full_events'], rate_at_50_copies=rc['rate_50'], rate_all_copies=rc['full_rate']))
        if not E: continue
        if cons:
            gv = global_versions(cons, 0.985)
            for c in cells:
                if c['family'] == F and 'global_version' not in c: c['global_version'] = f"{F}:g{gv[(c['group'], c['version'])]}"
        E = np.array(E); NX = np.array(NX); K = E.sum(); pk = E.sum(0); px = NX.sum(0); fam_new = spec_vec(); [spec_add(fam_new, g[1]) for g in fgroups]; fx = spec_vec(); [spec_add(fx, g[0]) for g in fgroups]
        for b in range(4): fx['av'][b] = (fmaj == b).sum()
        nxf = np.append(fmaj[1:], 4); pvf = np.append(4, fmaj[:-1]); cpf = ((fmaj == 1) & (nxf == 2) & adjn) | ((fmaj == 2) & (pvf == 1) & adj); fx['cav'] = cpf.sum(); fx['nav'] = (((fmaj == 1) | (fmaj == 2)) & ~cpf).sum()
        SP[('array main base differs from the family main base', 'all')].append(fx); SP[('array main base differs from the family main base', 'regime: ' + regime.get(F, 'NA'))].append(fx)
        # per position and family level
        fr = dict(genome=G, family=F, unit_bp=L, positions_read=Lv, groups=len(E), copies=int(NX.max(1).sum()), single_copy_events=int(K), rate_all_copies=f4(K / max(1, NX.sum())), regime=regime.get(F, 'NA'))
        gr = [g for g in grows if g['family'] == F]
        for d in (50, 100, 400):
            v = np.array([float(g[f'rate_at_{d}_copies']) for g in gr if g[f'rate_at_{d}_copies'] != 'NA'])
            fr[f'rate_at_{d}_median'] = f4(float(np.median(v)) if len(v) else float('nan')); fr[f'rate_at_{d}_min'] = f4(float(v.min()) if len(v) else float('nan')); fr[f'rate_at_{d}_max'] = f4(float(v.max()) if len(v) else float('nan')); fr[f'arrays_at_{d}'] = len(v)
        mu = K * px / max(1, px.sum()); rng = np.random.default_rng(5)
        if K >= 30:
            di = float(((pk - mu) ** 2 / np.maximum(mu, 1e-12)).sum() / max(1, Lv - 1)); sim = rng.multinomial(int(K), px / px.sum(), 300); ds = ((sim - mu) ** 2 / np.maximum(mu, 1e-12)).sum(1) / max(1, Lv - 1)
            fr['position_dispersion_index'] = f4(di); fr['position_dispersion_p'] = f4(float((1 + (ds >= di).sum()) / 301))
            lam = E.sum(1, keepdims=True) / np.maximum(NX.sum(1, keepdims=True), 1); m0 = NX * K / NX.sum(); ma = NX * lam; al = np.ones(Lv)
            for _ in range(30):
                al = pk / np.maximum((NX * lam).sum(0), 1e-12); lam = E.sum(1, keepdims=True) / np.maximum((NX * al).sum(1, keepdims=True), 1e-12)
            mp = NX * lam * al
            def dev(m_):
                with np.errstate(divide='ignore', invalid='ignore'): return float(2 * (np.where(E > 0, E * np.log(E / np.maximum(m_, 1e-300)), 0) - (E - m_)).sum())
            d0, da, dp = dev(m0), dev(ma), dev(mp); fr['deviance_null'] = f4(d0); fr['array_term_deviance_per_df'] = f4((d0 - da) / (len(E) - 1) if len(E) > 1 else float('nan')); fr['position_term_deviance_per_df'] = f4((da - dp) / max(1, Lv - 1))
            fr['array_term_share_of_deviance'] = f4((d0 - da) / d0 if d0 > 0 else float('nan')); fr['position_term_share_of_deviance'] = f4((da - dp) / d0 if d0 > 0 else float('nan'))
            if len(E) >= 2:
                o = np.argsort(-E.sum(1)); h1 = o[0::2]; h2 = o[1::2]
                if E[h1].sum() >= 50 and E[h2].sum() >= 50:
                    from scipy.stats import spearmanr
                    r1 = E[h1].sum(0) / np.maximum(NX[h1].sum(0), 1); r2 = E[h2].sum(0) / np.maximum(NX[h2].sum(0), 1); fr['position_rate_correlation_between_array_halves'] = f4(float(spearmanr(r1, r2)[0])); fr['events_in_halves'] = f'{int(E[h1].sum())};{int(E[h2].sum())}'
        FR.append(fr)
        hom = np.zeros(len(ref), bool); i = 0
        while i < len(ref):
            j = i
            while j < len(ref) and ref[j] == ref[i]: j += 1
            if j - i >= 4: hom[i:j] = True
            i = j
        mean_rate = K / max(1, px.sum())
        for q, j in enumerate(vi):
            rate = pk[q] / max(1, px[q]); cg = bool(cpf[q]); lb = plabel.get((F, int(j) + 1), 'NA')
            PR.append(dict(genome=G, family=F, position_1based=int(j) + 1, main_base=U.BS[fmaj[q]], copies_read=int(px[q]), single_copy_events=int(pk[q]), rate=f4(rate), relative_rate=f4(rate / mean_rate if mean_rate > 0 else float('nan')), in_CpG=int(cg), in_homopolymer_run_ge4=int(hom[j]), label=lb))
            if K >= 100:
                for key in ('base ' + U.BS[fmaj[q]], 'CpG C or G' if cg else ('other C or G' if fmaj[q] in (1, 2) else 'A or T'), 'homopolymer run >= 4' if hom[j] else 'outside homopolymer runs', 'label: ' + lb):
                    hot[key][0] += pk[q]; hot[key][1] += mu[q]
        print(G, F, 'groups', len(E), 'events', int(K), f'{(time.time() - t0) / 60:.1f} min', flush=True)
    wr(f'{P9}/arrays_rates_{G}.tsv', grows); wr(f'{P9}/cells_{G}.tsv', [c for c in cells]); wr(f'{P9}/position_rates_{G}.tsv', [r for r in PR if r['genome'] == G]); wr(f'{P9}/family_rates_{G}.tsv', [r for r in FR if r['genome'] == G])
    for key, (o, e) in sorted(hot.items()): CTX.append(dict(genome=G, context=key, single_copy_events=int(o), expected_if_even=round(e, 1), relative_rate=f4(o / e if e > 0 else float('nan')), lo=f4((o - 1.96 * o ** 0.5) / e if e > 0 else float('nan')), hi=f4((o + 1.96 * o ** 0.5) / e if e > 0 else float('nan')), note='families with >= 100 events; expected = events spread by exposure; interval = Poisson'))
    # ---------------- tests
    def T(test, scope, est, lo, hi, p, n, note): TEST.append(dict(genome=G, test=test, scope=scope, estimate=f4(est), lo=f4(lo), hi=f4(hi), p=f4(p), n=n, note=note))
    # (a) cells: sequence vs array
    for scope in ['all families'] + [f for f in ('GarSat03', 'GarSat04', 'MacSat03', 'MacSat06', 'MacSat20001')]:
        cs = [c for c in cells if c['rate_at_50_copies'] == c['rate_at_50_copies'] and (scope == 'all families' or c['family'] == scope)]; byf = collections.defaultdict(list)
        for c in cs: byf[c['family']].append(c)
        d = []; fam_ = []; grp = []; ver = []; noise = []
        for f, v in byf.items():
            if len(v) < 2: continue
            w = np.array([c['copies'] * c['positions_read'] for c in v], float); r = np.array([c['rate_at_50_copies'] for c in v]); mn = (r * w).sum() / w.sum()
            if mn <= 0: continue
            d += list(r / mn - 1); noise += list(r / w / mn ** 2); fam_ += [f] * len(v); grp += [c['group'] for c in v]; ver += [c['global_version'] for c in v]
        d = np.array(d); noise = np.array(noise); fam_ = np.array(fam_); grp = np.array(grp); ver = np.array(ver); n = len(d)
        if n < 6: continue
        samef = fam_[:, None] == fam_[None, :]; iu = np.triu(np.ones((n, n), bool), 1)
        def comp(grp_, ver_, w=None):
            sg = grp_[:, None] == grp_[None, :]; sv = ver_[:, None] == ver_[None, :]; pr = d[:, None] * d[None, :]; W = np.ones((n, n)) if w is None else w[:, None] * w[None, :]
            a = iu & samef & sg & ~sv; s = iu & samef & sv & ~sg; ww = np.ones(n) if w is None else w
            vt = float(((d ** 2 - noise) * ww).sum() / max(ww.sum(), 1e-9))
            return (float((pr * W)[a].sum() / W[a].sum()) if W[a].sum() > 0 else float('nan'), float((pr * W)[s].sum() / W[s].sum()) if W[s].sum() > 0 else float('nan'), vt, int(a.sum()), int(s.sum()))
        va, vs, vt, na, ns = comp(grp, ver); rng = np.random.default_rng(3); ug = sorted(set(grp.tolist())); gi = np.array([ug.index(g) for g in grp]); ba = []; bs_ = []
        for _ in range(NB):
            w = np.bincount(rng.integers(0, len(ug), len(ug)), minlength=len(ug))[gi].astype(float); x = comp(grp, ver, w)
            if x[2] > 0: ba.append(x[0] / x[2]); bs_.append(x[1] / x[2])
        pa = []; ps = []
        for _ in range(NB):
            g2 = grp.copy(); v2 = ver.copy()
            for f in set(fam_.tolist()):
                i = np.where(fam_ == f)[0]; g2[i] = grp[rng.permutation(i)]; v2[i] = ver[rng.permutation(i)]
            pa.append(comp(g2, ver)[0]); ps.append(comp(grp, v2)[1])
        T('cells: total variance of the relative rate after removing Poisson noise', scope, vt, None, None, None, n, 'cells = versions of an array with >= 50 copies; rate at 50 copies relative to the family mean')
        if na: T('cells: ARRAY part (different versions, same array), share of the variance', scope, va / vt if vt > 0 else float('nan'), *(np.nanpercentile(ba, [2.5, 97.5]) if len(ba) > 50 else (None, None)), (1 + (np.nan_to_num(np.array(pa), nan=-9) >= va).sum()) / (NB + 1), na, f'pairs of cells; covariance {va:.4g}; interval = bootstrap over arrays; p = array labels permuted inside families')
        if ns: T('cells: SEQUENCE part (same version, different arrays), share of the variance', scope, vs / vt if vt > 0 else float('nan'), *(np.nanpercentile(bs_, [2.5, 97.5]) if len(bs_) > 50 else (None, None)), (1 + (np.nan_to_num(np.array(ps), nan=-9) >= vs).sum()) / (NB + 1), ns, f'pairs of cells; covariance {vs:.4g}; interval = bootstrap over arrays; p = version labels permuted inside families')
    # (b) cen vs arm inside subfamilies
    for key, nm in (('subfamily', 'inside one subfamily'), ('family', 'inside one family')):
        for scope in ['all families', 'GarSat03', 'GarSat04', 'MacSat03', 'MacSat06']:
            for measure in ('rate_at_100_copies', 'rate_unique_in_family'):
                st_ = collections.defaultdict(list)
                for g in grows:
                    if g[measure] == 'NA' or (scope != 'all families' and g['family'] != scope) or g['copies'] < 100: continue
                    st_[g[key]].append((g['place'] == 'candidate centromere', float(g[measure]), g['exposure_copy_positions']))
                st_ = {k: v for k, v in st_.items() if len({x[0] for x in v}) == 2}
                if not st_: continue
                def ratio(S):
                    num = den = 0.0
                    for v in S:
                        c = [(r, x) for z, r, x in v if z]; a = [(r, x) for z, r, x in v if not z]
                        if not c or not a: continue
                        rc = sum(r * x for r, x in c) / sum(x for _, x in c); ra = sum(r * x for r, x in a) / sum(x for _, x in a); w = min(sum(x for _, x in c), sum(x for _, x in a)); num += w * rc; den += w * ra
                    return num / den if den > 0 else float('nan')
                obs = ratio(st_.values()); rng = np.random.default_rng(4); bs_ = []; pm = []
                for _ in range(NB):
                    bs_.append(ratio([[v[i] for i in rng.integers(0, len(v), len(v))] for v in st_.values()]))
                    S = []
                    for v in st_.values():
                        z = rng.permutation([x[0] for x in v]); S.append([(bool(z[i]), v[i][1], v[i][2]) for i in range(len(v))])
                    pm.append(ratio(S))
                pm = np.array(pm); pm = pm[np.isfinite(pm) & (pm > 0)]; p = (1 + (np.abs(np.log(pm)) >= abs(np.log(obs))).sum()) / (len(pm) + 1) if obs > 0 and len(pm) else float('nan')
                nc = sum(1 for v in st_.values() for x in v if x[0]); na_ = sum(1 for v in st_.values() for x in v if not x[0])
                T(f'candidate centromere / arm arrays, ratio of {measure} ({nm})', scope, obs, *(np.nanpercentile(bs_, [2.5, 97.5]) if np.isfinite(bs_).sum() > 50 else (None, None)), p, f'{len(st_)} strata; {nc} candidate centromere + {na_} arm arrays', 'arrays >= 100 copies; weighted by the smaller exposure of each stratum; interval = bootstrap over arrays inside strata; p = place permuted inside strata (two-sided)')
    # (c) run ends and array edges
    for scope in ['all families', 'GarSat03', 'GarSat04', 'MacSat03', 'MacSat06', 'MacSat168']:
        ec = [e for e in endc if scope == 'all families' or e['family'] == scope]
        if not ec: continue
        for nm, a, xa, b, xb, note in (('run-end copy / interior copy (>= 3 from an end), single-copy changes', 'e_end', 'x_end', 'e_int', 'x_int', 'runs of >= 8 touching copies'), ('run-end copy / interior copy, recurrent differences from the version consensus', 'r_end', 'x_end', 'r_int', 'x_int', 'runs of >= 8 touching copies'),
                                       ('outer 10 % / middle 50 % of the array, single-copy changes', 'e_out', 'x_out', 'e_core', 'x_core', 'arrays of >= 40 copies'), ('outer 10 % / middle 50 % of the array, recurrent differences from the version consensus', 'r_out', 'x_out', 'r_core', 'x_core', 'arrays of >= 40 copies')):
            m = U.mh_rate_ratio([e[a] for e in ec], [e[xa] for e in ec], [e[b] for e in ec], [e[xb] for e in ec], NB, 6)
            T(nm, scope, m['rr'], m['lo'], m['hi'], None, f"{m['strata']} arrays; events {m['events_a']} / {m['events_b']}", note + '; Mantel-Haenszel over arrays, interval = bootstrap over arrays')
    for k in ('end', 'near', 'interior'):
        if excl[(k, 'all')]: T(f'copies not eligible (truncated or step-03 identity < 85), share: {k}', 'all families', excl[(k, 'not eligible')] / excl[(k, 'all')], None, None, None, excl[(k, 'all')], 'run position of all copies of the family classes; not eligible copies are not in any rate')
    # (d) per-family position / array terms summary
    for col, nm in (('array_term_deviance_per_df', 'array term: deviance per degree of freedom (1 = no array effect)'), ('position_term_deviance_per_df', 'position term: deviance per degree of freedom (1 = no position effect)'), ('position_dispersion_index', 'dispersion of per-position counts (1 = even)'), ('position_rate_correlation_between_array_halves', 'per-position rate: Spearman correlation between two halves of the arrays')):
        v = np.array([float(r[col]) for r in FR if r['genome'] == G and r.get(col, 'NA') != 'NA'])
        if len(v): T(nm, 'families (median, min-max in lo / hi)', float(np.median(v)), float(v.min()), float(v.max()), None, len(v), 'one value per family with >= 30 single-copy events')
    # ---------------- spectrum
    for (cl, scope), units in sorted(SP.items()):
        s, tot = spec_boot(units)
        if s['events'] < 30: continue
        row = dict(genome=G, change_class=cl, scope=scope, units=len(units), unit='array' if 'family main' not in cl else 'family'); row.update({k: (f4(v) if isinstance(v, float) else v) for k, v in s.items()}); row['cpg_events'] = int(tot['cpg']); SPEC.append(row)
    # letter trees
    tdir = f'{R}/letter_trees_2026-11-17/{G}'; subs = [r for r in rows(f'{tdir}/substitutions.tsv') if r['rooted'] == 'yes']; refs = {f: r for f, _, r in fams}
    try: refs.update({r['family']: r['representative_sequence'] for r in rows(f'{P9}/collect/{G}/families_collected.tsv')})
    except Exception: pass
    multi = collections.Counter((r['family'], r['position_1based']) for r in subs); fam_units = collections.defaultdict(spec_vec); fam_units1 = collections.defaultdict(spec_vec)
    for r in subs:
        f = r['family']; a, b = r['ancestral'], r['derived']
        if a not in U.BS or b not in U.BS or f not in refs: continue
        j = int(r['position_1based']) - 1; rf = refs[f]; cg = (a == 'C' and b == 'T' and j + 1 < len(rf) and rf[j + 1] == 'G') or (a == 'G' and b == 'A' and j and rf[j - 1] == 'C')
        for d_, use in ((fam_units, True), (fam_units1, multi[(f, r['position_1based'])] == 1)):
            if use: d_[f]['c'][U.BS.index(a), U.BS.index(b)] += 1; d_[f]['cpg'] += cg
    for d_ in (fam_units, fam_units1):
        for f, sv in d_.items():
            rf = refs[f]
            for b in range(4): sv['av'][b] = rf.count(U.BS[b])
            cp = sum(1 for j in range(len(rf)) if (rf[j] == 'C' and j + 1 < len(rf) and rf[j + 1] == 'G') or (rf[j] == 'G' and j and rf[j - 1] == 'C')); sv['cav'] = cp; sv['nav'] = rf.count('C') + rf.count('G') - cp
    npos = len(multi); nmulti = sum(1 for v in multi.values() if v > 1)
    for nm, d_ in (('letter-tree branches (rooted, direction from the other species)', fam_units), ('letter-tree branches, positions changed once only (no repeated change / mixing)', fam_units1)):
        if not d_: continue
        s, tot = spec_boot(list(d_.values())); row = dict(genome=G, change_class=nm, scope='all', units=len(d_), unit='family'); row.update({k: (f4(v) if isinstance(v, float) else v) for k, v in s.items()}); row['cpg_events'] = int(tot['cpg']); SPEC.append(row)
    T('letter trees: share of changed positions that change on >= 2 branches (repeated change or mixing of versions)', 'rooted families', nmulti / max(1, npos), None, None, None, npos, 'a single tree is not a valid history for these positions; spectrum also given without them')
    print(G, 'tests and spectrum done', f'{(time.time() - t0) / 60:.1f} min', flush=True)
wr(f'{P9}/tests_location_sequence.tsv', TEST); wr(f'{P9}/spectrum.tsv', SPEC); wr(f'{P9}/spectrum_context.tsv', CTX); wr(f'{P9}/detector_single_copy_rate.tsv', DET); print('done', f'{(time.time() - t0) / 60:.1f} min')
