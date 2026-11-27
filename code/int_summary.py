"""int_summary.py (2026-11-21) - Micro_AC / LowC_AC integration lane, step 2: answers to questions 1-3 with numbers.

Reads LINKS_microAC_TE_E_2026-11-21.tsv and work/ tables written by int_links.py (read-only on all SatChain outputs).
Locus = occurrences (or compound blocks) of one family / word on one chromosome chained at <= 10 kb (same rule as H4);
all counts are DISTINCT LOCI, not raw occurrences.
Q1 E families in Micro_AC / LowC_AC substrate (E occurrence direct_overlap, interruption or immediate_adjacency to an AC run):
   loci per family, contexts (AC family, run architecture class, step-02 array class in architecture_v49, other satellite families
   in the same array, TE classes overlapping the E, H4 flank substrate).
Q2 E x TE pairing: TE family whose fragment covers the E midpoint. Observed loci per (E family, TE family) vs a matched random-
   position expectation (NEG-): each E locus is moved as a block (offsets kept) to a random anchor on the same chromosome inside
   the same stratum (inside AC runs if the locus sits in a run, else in the non-run part of the AC context windows), 200 replicates.
   Evidence beyond incidental: not low-information, >= 3 loci, empirical P <= 0.01 (BH q < 0.05), obs/exp >= 3, E fully inside the
   TE fragment in >= 50 % of occurrences, TE fragment not itself simple sequence (median primitive tract share < 0.5 and median
   fraction in AC runs < 0.5).
Q3 compounds_v4 blocks linked to AC runs: word = element_order with copy counts dropped and consecutive repeats collapsed; words with
   >= 2 distinct elements; loci = blocks of one word > 10 kb apart. Shared TE association = >= 2 loci of the word share a TE family
   overlapping the block; NEG- = TE-family sets permuted among loci (1000x).
Outputs: SUMMARY_microAC_TE_E_integration_2026-11-21.txt, Q1_Efamilies_microAC_2026-11-21.tsv, Q2_E_TE_pairings_microAC_2026-11-21.tsv,
         Q3_shared_words_microAC_2026-11-21.tsv, MISSING_connections_microAC_2026-11-21.tsv, work/examples_microAC_2026-11-21.tsv
Run: python -E -P int_summary.py
"""
import collections, re, math
import numpy as np, pandas as pd

ROOT = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'
OUT = ROOT + '/extras/integration_microAC_2026-11-21'
WORK = OUT + '/work'
D = '2026-11-21'
LOCUS = 10000
NREP = 200
rng = np.random.default_rng(20261121)
SUBSTR = {'direct_overlap', 'interruption', 'immediate_adjacency'}

def bh(p):
    p = np.asarray(p, float); n = len(p)
    if n == 0:
        return p
    o = np.argsort(p); q = p[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]; out = np.empty(n); out[o] = np.minimum(q, 1); return out

def cluster(df, keys, s='start0', e='end'):
    """locus ids: rows of the same keys chained at <= 10 kb"""
    df = df.sort_values(keys + [s]).copy(); lid = np.zeros(len(df), int); k = -1; prev = None; pe = -10**12
    for i, (kk, a, b) in enumerate(zip(df[keys].itertuples(index=False, name=None), df[s].values, df[e].values)):
        if kk != prev or a - pe > LOCUS:
            k += 1; pe = b
        else:
            pe = max(pe, b)
        prev = kk; lid[i] = k
    df['locus'] = lid
    return df

def main():
    L = pd.read_csv(f'{OUT}/LINKS_microAC_TE_E_{D}.tsv', sep='\t', comment='#', low_memory=False)
    ea = pd.read_csv(ROOT + '/extras/e_survey_2026-11-20/element_answers.tsv', sep='\t')
    out = []; q1rows = []; q2rows = []; q3rows = []; miss = []; examples = []
    for G in ('Gar', 'Mac'):
        out.append(f'\n===== {G} ({"C. gariepinus" if G == "Gar" else "C. macrocephalus"}) =====')
        acr = pd.read_csv(f'{WORK}/acruns_{G}.tsv', sep='\t')
        cat = pd.read_csv(f'{ROOT}/run/cat59/59_catalogue_{G}.tsv', sep='\t', usecols=['run_id', 'array_id', 'family', 'chrom', 'start0', 'end'])
        arrfam = cat[~cat.family.isin(acr.family.unique())].groupby('array_id').family.apply(lambda x: ','.join(sorted(set(x))))
        occ = pd.read_csv(f'{WORK}/occ_{G}.tsv', sep='\t', keep_default_na=False)
        te = pd.read_csv(f'{WORK}/te_{G}.tsv', sep='\t', keep_default_na=False)
        tecls = te.drop_duplicates('family').set_index('family')['class'].to_dict()
        archarr = L[(L.species == G)].drop_duplicates('array_id').set_index('array_id').arch_class_array_v49.to_dict()
        eaG = ea[ea.genome == G].set_index('element')
        occ = cluster(occ, ['element', 'chrom'])
        occ['gl'] = occ.element + '|' + occ.locus.astype(str)
        sub = occ[occ.rel.isin(SUBSTR)]
        out.append(f'AC runs {len(acr)}; E occurrences in AC context (<= 5 kb or same array) {len(occ)} in {occ.gl.nunique()} loci; '
                   f'in AC substrate (overlap/interruption/adjacency) {len(sub)} occurrences, {sub.gl.nunique()} loci, {sub.element.nunique()} families')
        # ---------- Q1
        rows = []
        for el, g in sub.groupby('element'):
            loci = g.gl.nunique()
            lo = g.groupby('gl').agg(rel=('rel', lambda x: x.mode()[0]), fam=('run_family', lambda x: x.mode()[0]),
                                     arch=('arch_run', lambda x: x.mode()[0]), arr=('array_id', 'first'),
                                     tef=('TE_fam_overlap', lambda x: ','.join(sorted({t for v in x for t in v.split(',') if t}))),
                                     subs=('substrate', lambda x: x.mode()[0]), chrom=('chrom', 'first'))
            lo['arrcls'] = lo.arr.map(lambda a: archarr.get(a, 'NA').split(':')[0])
            lo['othersat'] = lo.arr.map(lambda a: 'yes' if a in arrfam.index else 'no')
            lo['tecls'] = lo.tef.map(lambda v: ','.join(sorted({tecls.get(t, 'NA') for t in v.split(',') if t})) or 'no_TE')
            def cnt(s):
                c = collections.Counter(); [c.update(set(str(v).split(','))) for v in s]; return c
            ctecls = cnt(lo.tecls); carch = collections.Counter(lo.arch); cfam = collections.Counter(lo.fam)
            tot = int(eaG.loc[el, 'loci_10kb']) if el in eaG.index else -1
            rows.append({'genome': G, 'element': el, 'length': eaG.loc[el, 'length'] if el in eaG.index else 'NA',
                         'low_information': eaG.loc[el, 'low_information'] if el in eaG.index else 'NA',
                         'loci_in_AC_substrate': loci, 'loci_genome_wide': tot, 'share_of_genome_loci': round(loci / tot, 3) if tot > 0 else 'NA',
                         'chromosomes': lo.chrom.nunique(),
                         'loci_by_relationship': ';'.join(f'{k}:{v}' for k, v in collections.Counter(lo.rel).most_common()),
                         'loci_by_AC_family': ';'.join(f'{k}:{v}' for k, v in cfam.most_common()),
                         'loci_by_run_arch_class': ';'.join(f'{k}:{v}' for k, v in carch.most_common()),
                         'loci_by_array_arch_v49': ';'.join(f'{k}:{v}' for k, v in collections.Counter(lo.arrcls).most_common()),
                         'loci_in_array_with_other_sat_family': int((lo.othersat == 'yes').sum()),
                         'loci_by_TE_class_overlapping_E': ';'.join(f'{k}:{v}' for k, v in ctecls.most_common(6)),
                         'loci_with_TE_overlap': int((lo.tef != '').sum()),
                         'loci_by_H4_substrate': ';'.join(f'{k}:{v}' for k, v in collections.Counter(lo.subs).most_common(4)),
                         'n_run_arch_classes_ge3_loci': sum(1 for v in carch.values() if v >= 3),
                         'n_TE_classes_ge3_loci': sum(1 for k, v in ctecls.items() if v >= 3 and k != 'no_TE'),
                         'several_contexts': 'yes' if (sum(1 for v in carch.values() if v >= 3) >= 2 or
                                                       sum(1 for k, v in ctecls.items() if v >= 3 and k != 'no_TE') >= 2) else 'no'})
        q1 = pd.DataFrame(rows).sort_values('loci_in_AC_substrate', ascending=False); q1rows.append(q1)
        rec = q1[q1.loci_in_AC_substrate >= 3]
        nl_ = rec[rec.low_information.astype(str) == 'False']
        out.append(f'Q1 families with >= 3 AC-substrate loci: {len(rec)} of {len(q1)} ({len(nl_)} not low-information); '
                   f'in several contexts (>= 2 run classes or >= 2 TE classes with >= 3 loci each): {(rec.several_contexts == "yes").sum()} '
                   f'(not low-information: {(nl_.several_contexts == "yes").sum()}); loci of not-low-info families {int(nl_.loci_in_AC_substrate.sum())}')
        for _, r in rec.head(8).iterrows():
            out.append(f"  {r.element} ({r.length} bp, low_info {r.low_information}): {r.loci_in_AC_substrate} loci / {r.loci_genome_wide} genome-wide "
                       f"({r.share_of_genome_loci}), {r.chromosomes} chr; run classes {r.loci_by_run_arch_class}; TE {r.loci_by_TE_class_overlapping_E}")
        hi = rec[rec.low_information.astype(str) == 'False'].head(6)
        for _, r in hi.iterrows():
            out.append(f"  [not low-info] {r.element} ({r.length} bp): {r.loci_in_AC_substrate} loci ({r.share_of_genome_loci} of genome loci); "
                       f"AC fam {r.loci_by_AC_family}; run classes {r.loci_by_run_arch_class}; TE {r.loci_by_TE_class_overlapping_E}")
        # ---------- Q2 random expectation
        win = pd.read_csv(f'{WORK}/windows_{G}.tsv', sep='\t', header=None, names=['chrom', 's', 'e'])
        labs = {}; famid = {f: i for i, f in enumerate(sorted(te.family.unique()))}; fams = sorted(famid, key=famid.get)
        paint = {}
        for c, w in win.groupby('chrom'):
            ws = w.s.values; we = w.e.values; off = np.concatenate(([0], np.cumsum(we - ws)))
            arr = np.full(off[-1], -1, np.int32)
            t = te[te.chrom == c]; t = t.assign(ln=t.end - t.start0).sort_values('ln', ascending=False)
            for a, b, f in zip(t.start0.values, t.end.values, t.family.values):
                k0 = np.searchsorted(ws, a, 'right') - 1; k1 = np.searchsorted(ws, b - 1, 'right') - 1
                for k in range(max(k0, 0), k1 + 1):
                    x = max(a, ws[k]); y = min(b, we[k])
                    if y > x:
                        arr[off[k] + x - ws[k]: off[k] + y - ws[k]] = famid[f]
            r = acr[acr.chrom == c]
            runs = np.array(sorted(zip(r.start0, r.end))) if len(r) else np.zeros((0, 2), int)
            # complement of runs inside windows
            comp = []
            for a, b in zip(ws, we):
                cur = a
                for x, y in runs[(runs[:, 1] > a) & (runs[:, 0] < b)] if len(runs) else []:
                    if x > cur:
                        comp.append((cur, x))
                    cur = max(cur, y)
                if cur < b:
                    comp.append((cur, b))
            paint[c] = (ws, we, off, arr, runs, np.array(comp) if comp else np.zeros((0, 2), int))

        def look(c, pos):
            ws, we, off, arr, _, _ = paint[c]
            k = np.searchsorted(ws, pos, 'right') - 1
            ok = (k >= 0) & (pos < we[np.clip(k, 0, None)])
            res = np.full(len(pos), -1, np.int32)
            res[ok] = arr[off[k[ok]] + pos[ok] - ws[k[ok]]]
            return res

        def sample(iv, n):
            if len(iv) == 0:
                return np.full(n, -10**9)
            ln = iv[:, 1] - iv[:, 0]; cum = np.cumsum(ln); u = rng.integers(0, cum[-1], n)
            k = np.searchsorted(cum, u, 'right'); return iv[k, 0] + (u - np.concatenate(([0], cum))[k])

        occ['mid'] = (occ.start0 + occ.end) // 2
        obs = collections.Counter(); exp = collections.defaultdict(lambda: np.zeros(NREP))
        occ['te_mid'] = -1
        for c, g in occ.groupby('chrom'):
            if c not in paint:
                continue
            occ.loc[g.index, 'te_mid'] = look(c, g.mid.values)
        for (el, gl), g in occ[occ.te_mid >= 0].groupby(['element', 'gl']):
            for f in set(g.te_mid):
                obs[(el, fams[f])] += 1
        for c, g in occ.groupby('chrom'):
            if c not in paint:
                continue
            _, _, _, _, runs, comp = paint[c]
            loc = g.groupby('gl').agg(el=('element', 'first'), s0=('start0', 'min'), inrun=('rel', lambda x: (x == 'direct_overlap').mean() >= 0.5))
            offs = (g.mid - g.gl.map(loc.s0)).values; gi = g.gl.map({k: i for i, k in enumerate(loc.index)}).values
            elv = loc.el.values
            for rep in range(NREP):
                anc = np.where(loc.inrun.values, sample(runs, len(loc)), sample(comp, len(loc)))
                lab = look(c, anc[gi] + offs)
                m = lab >= 0
                if m.any():
                    pr = set(zip(gi[m], lab[m]))
                    for i, f in pr:
                        exp[(elv[i], fams[f])][rep] += 1
        # evidence from LINKS E~TE direct-overlap rows
        et = L[(L.species == G) & (L.link == 'E~TE') & (L.relationship_type == 'direct_overlap')].copy()
        def inside(row):
            n = 0; tot = 0
            for p in str(row.E_positions_ordered).split(';'):
                m = re.match(r'(\d+)-(\d+)', p)
                if not m:
                    continue
                a, b = int(m.group(1)), int(m.group(2)); tot += 1
                n += (a >= row.partner_start0 and b <= row.partner_end)
            return pd.Series({'n_in': n, 'n_tot': tot})
        et[['n_in', 'n_tot']] = et.apply(inside, axis=1)
        et['TE_primitive_tract_share'] = pd.to_numeric(et.TE_primitive_tract_share, errors='coerce')
        ev = et.groupby(['E_family', 'TE_family']).agg(fragments=('TE_name', 'size'), TE_class=('TE_class', lambda x: x.mode()[0]),
                                                      med_TE_len=('TE_len', 'median'), med_frac_TE_covered_by_E=('TE_frac_covered_by_E', 'median'),
                                                      med_TE_frac_in_AC=('TE_frac_in_AC_runs', 'median'), med_TE_prim_share=('TE_primitive_tract_share', 'median'),
                                                      n_in=('n_in', 'sum'), n_tot=('n_tot', 'sum'))
        rows = []
        for (el, f), o in obs.items():
            e = exp[(el, f)] if (el, f) in exp else np.zeros(NREP)
            pe = (1 + (e >= o).sum()) / (NREP + 1)
            info = eaG.loc[el] if el in eaG.index else None
            evr = ev.loc[(el, f)] if (el, f) in ev.index else None
            rows.append({'genome': G, 'element': el, 'element_length': info['length'] if info is not None else 'NA',
                         'low_information': info['low_information'] if info is not None else 'NA', 'TE_family': f,
                         'TE_class': tecls.get(f, 'NA'), 'loci_observed': o, 'loci_expected_random': round(e.mean(), 2),
                         'obs_over_exp': round(o / max(e.mean(), 1 / NREP), 2), 'P_empirical': round(pe, 4),
                         'share_E_fully_inside_TE': round(evr.n_in / max(evr.n_tot, 1), 2) if evr is not None else 'NA',
                         'median_frac_TE_covered_by_E': round(evr.med_frac_TE_covered_by_E, 4) if evr is not None else 'NA',
                         'median_TE_len': evr.med_TE_len if evr is not None else 'NA',
                         'median_TE_frac_in_AC_runs': evr.med_TE_frac_in_AC if evr is not None else 'NA',
                         'median_TE_primitive_tract_share': evr.med_TE_prim_share if evr is not None else 'NA'})
        q2 = pd.DataFrame(rows)
        q2['q_BH'] = 1.0
        m = q2.loci_observed >= 2
        q2.loc[m, 'q_BH'] = bh(q2.loc[m, 'P_empirical']).round(4)
        def verdict(r):
            if r.loci_observed < 3:
                return 'too_few_loci'
            if not (r.q_BH < 0.05 and r.obs_over_exp >= 3):
                return 'not_above_random'
            if str(r.low_information) == 'True':
                return 'recurrent_low_information_element'
            try:
                simple = float(r.median_TE_primitive_tract_share) >= 0.5 or float(r.median_TE_frac_in_AC_runs) >= 0.5
            except Exception:
                simple = True
            if simple:
                return 'recurrent_TE_fragment_is_simple_sequence'
            if r.share_E_fully_inside_TE == 'NA' or float(r.share_E_fully_inside_TE) < 0.5:
                return 'recurrent_E_only_partly_in_TE'
            return 'supported_E_in_TE'
        q2['verdict'] = q2.apply(verdict, axis=1)
        q2 = q2.sort_values(['verdict', 'loci_observed'], ascending=[True, False]); q2rows.append(q2)
        out.append(f'Q2 E x TE pairings (E midpoint in TE fragment): {len(q2)} pairings, {int((q2.loci_observed >= 3).sum())} with >= 3 loci; '
                   f'E loci with any TE at midpoint {occ[occ.te_mid >= 0].gl.nunique()} of {occ.gl.nunique()}')
        out.append('  verdicts: ' + '; '.join(f'{k} {v}' for k, v in q2.verdict.value_counts().items()))
        for _, r in q2[q2.verdict.str.startswith('supported') | q2.verdict.str.startswith('recurrent')].sort_values('loci_observed', ascending=False).head(10).iterrows():
            out.append(f'  {r.element} ({r.element_length} bp, low_info {r.low_information}) x {r.TE_family} [{r.TE_class}]: {r.loci_observed} loci vs '
                       f'{r.loci_expected_random} random (x{r.obs_over_exp}, q {r.q_BH}); E inside TE {r.share_E_fully_inside_TE}; '
                       f'frac TE covered {r.median_frac_TE_covered_by_E}; TE len {r.median_TE_len}; TE in AC {r.median_TE_frac_in_AC_runs}; '
                       f'TE prim {r.median_TE_primitive_tract_share} -> {r.verdict}')
        # ---------- Q3 shared words
        bl = pd.read_csv(f'{WORK}/blocks_{G}.tsv', sep='\t', keep_default_na=False)
        def word(s):
            t = [re.sub(r'x\d+$', '', x) for x in str(s).split()]
            w = [x for i, x in enumerate(t) if i == 0 or x != t[i - 1]]
            return ' '.join(w)
        bl['w'] = bl.motif + ':' + bl.word.map(word)
        bl['nd'] = bl.word.map(lambda s: len({re.sub(r'x\d+$', '', x) for x in str(s).split()}))
        bl['eset'] = bl.motif + ':' + bl.word.map(lambda s: ' '.join(sorted({re.sub(r'x\d+$', '', x) for x in str(s).split()})))
        bw = bl[bl.nd >= 2].copy(); bw['TE_all'] = bw.TE_families_overlapping
        out.append(f'Q3 compounds_v4 blocks linked to AC runs: {len(bl)} ({bl.rel.value_counts().to_dict()}); with >= 2 distinct elements {len(bw)}; '
                   f'classes {bw["class"].value_counts().to_dict()}')
        # TE families that look like the array itself (EDTA labels simple/satellite arrays as TE): median fraction of their linked
        # fragments inside AC runs >= 0.5 or median primitive tract share >= 0.5 (where measured)
        rt = L[(L.species == G) & (L.link == 'run~TE')]
        fr = rt.groupby('TE_family').TE_frac_in_AC_runs.median()
        ps = pd.to_numeric(te.prim_share, errors='coerce'); psm = te.assign(ps=ps).groupby('family').ps.median()
        arraylike = set(fr[fr >= 0.5].index) | set(psm[psm >= 0.5].index)
        out.append(f'  TE families flagged array-like (median fragment share in AC runs >= 0.5 or primitive tract share >= 0.5): {len(arraylike)}')
        res = {}
        for (lev, key), tef in [(x, y) for x in (('exact_word', 'w'), ('element_set', 'eset')) for y in ('all_TE', 'non_array_TE')]:
            bw['TE_families_overlapping'] = bw.TE_all if tef == 'all_TE' else bw.TE_all.map(lambda v: ','.join(t for t in v.split(',') if t and t not in arraylike))
            lev = lev + '|' + tef
            b = cluster(bw.rename(columns={key: 'K'}), ['K', 'chrom']).rename(columns={'K': key})
            b['gl'] = b.chrom + '|' + b.locus.astype(str)
            lo = b.groupby([key, 'gl']).agg(tes=('TE_families_overlapping', lambda x: set(t for v in x for t in v.split(',') if t)),
                                            arch=('arch_run', 'first'), fam=('family', 'first'), cls=('class', 'first'),
                                            chrom=('chrom', 'first'), s=('start0', 'min'), e=('end', 'max')).reset_index()
            nl = lo.groupby(key).gl.nunique()
            shared = nl[nl >= 2].index
            def nshare(tesets, keys):
                n = 0; per = {}
                for k, idx in keys.items():
                    c = collections.Counter(t for i in idx for t in tesets[i])
                    best = max(c.values()) if c else 0
                    per[k] = best; n += best >= 2
                return n, per
            keys = {k: lo.index[lo[key] == k].tolist() for k in shared}
            tesets = lo.tes.tolist()
            nobs, per = nshare(tesets, keys)
            null = []
            for _ in range(1000):
                perm = list(rng.permutation(len(tesets))); null.append(nshare([tesets[i] for i in perm], keys)[0])
            null = np.array(null)
            res[lev] = (len(shared), int(nl[nl >= 2].sum()), nobs, null.mean(), (1 + (null >= nobs).sum()) / 1001)
            out.append(f'  {lev}: words at >= 2 independent loci {len(shared)} ({int(nl[nl >= 2].sum())} loci); words whose loci share a TE family '
                       f'{nobs} (NEG- permuted TE sets {null.mean():.1f}, P {res[lev][4]:.3f})')
            for k in shared:
                sub_ = lo[lo[key] == k]
                c = collections.Counter(t for v in sub_.tes for t in v)
                topte = ';'.join(f'{t}:{n}' for t, n in c.most_common(3))
                q3rows.append({'genome': G, 'level': lev, 'word': k, 'loci': len(sub_), 'chromosomes': sub_.chrom.nunique(),
                               'v4_classes': ';'.join(f'{a}:{b}' for a, b in collections.Counter(sub_.cls).items()),
                               'AC_families': ';'.join(f'{a}:{b}' for a, b in collections.Counter(sub_.fam).items()),
                               'run_arch_classes': ';'.join(f'{a}:{b}' for a, b in collections.Counter(sub_.arch).items()),
                               'top_TE_families_loci': topte, 'max_loci_sharing_one_TE_family': per[k],
                               'TE_classes': ';'.join(sorted({tecls.get(t, 'NA') for v in sub_.tes for t in v})),
                               'loci_coordinates': ';'.join(f'{a}:{s}-{e}' for a, s, e in zip(sub_.chrom, sub_.s, sub_.e))[:600]})
        # ---------- missing connections
        nin = (acr.array_id.isin([a for a, v in archarr.items() if not str(v).startswith('array_not')])).sum()
        miss += [
            (G, 'AC runs whose step-02 array is in architecture_v49/loci.tsv (array class, graph features)', f'{nin} of {len(acr)}'),
            (G, 'AC runs in ARCHITECTURE_AUDIT.tsv (run class)', f'{(acr.arch_run != "not_in_audit").sum()} of {len(acr)}'),
            (G, 'interruption links without a 59e_interruptions row (gap label)',
             str(int(((L.species == G) & (L.relationship_type == 'interruption') & (L.gap_label_59e == 'no_59e_row')).sum()))),
            (G, 'E occurrences in scope with a compounds_v4 block (via H4 v4xref; E-survey names are compounds_v2 library names, no v2->v4 id map exists)',
             f'{(occ.v4_block != "").sum()} of {len(occ)}'),
            (G, 'E occurrences in scope without an H4 locus', str(int((occ.H4_locus.astype(str) == "NA").sum()))),
            (G, 'compounds_v4 blocks linked to AC runs whose word could be matched to E-survey families by name', '0 (names not shared; coordinate bridge only)'),
        ]
        # ---------- examples for the figure
        sup = q2[q2.verdict == 'supported_E_in_TE']
        examples.append((G, 'q2', (sup.iloc[0].element + '|' + sup.iloc[0].TE_family) if len(sup) else ''))
        q3d = pd.DataFrame([r for r in q3rows if r['genome'] == G and r['level'] == 'exact_word|non_array_TE'])
        if len(q3d):
            q3d = q3d.sort_values(['max_loci_sharing_one_TE_family', 'loci'], ascending=False)
            examples.append((G, 'q3', q3d.iloc[0].word + '|' + q3d.iloc[0].loci_coordinates))
    miss += [('both', 'E-survey elements Gar vs Mac', 'same element names scanned in both genomes (shared), but compounds_v4 element names are per genome and motif (Gar_AC_E2 != Mac_AC_E2)'),
             ('both', 'EDTA TE family ids', 'per-genome EDTA libraries (TE_00001808 in Gar is not TE_00001808 in Mac); cross-species TE matching not possible by name'),
             ('both', 'architecture_v49 graph TE nodes (TE_xxxx)', 'same EDTA Name base as TE_family here (suffix _INT/_LTR dropped); graph nodes exist only for arrays in architecture_v49/loci.tsv'),
             ('both', 'sequence homology', 'not computed: links are coordinate relations only (overlap / interruption / adjacency / wider region)')]
    pd.concat(q1rows).to_csv(f'{OUT}/Q1_Efamilies_microAC_{D}.tsv', sep='\t', index=False)
    pd.concat(q2rows).to_csv(f'{OUT}/Q2_E_TE_pairings_microAC_{D}.tsv', sep='\t', index=False)
    pd.DataFrame(q3rows).to_csv(f'{OUT}/Q3_shared_words_microAC_{D}.tsv', sep='\t', index=False)
    pd.DataFrame(miss, columns=['genome', 'connection', 'status']).to_csv(f'{OUT}/MISSING_connections_microAC_{D}.tsv', sep='\t', index=False)
    pd.DataFrame(examples, columns=['genome', 'kind', 'key']).to_csv(f'{WORK}/examples_microAC_{D}.tsv', sep='\t', index=False)
    with open(f'{WORK}/summary_numbers_{D}.txt', 'w') as f:
        f.write('\n'.join(out) + '\n')
    print('\n'.join(out))

if __name__ == '__main__':
    main()
