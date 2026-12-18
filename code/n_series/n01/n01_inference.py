"""n01_inference.py (stage n01_inference; 2026-12-17): N01 CONDITIONAL inference, only where a test is eligible. Every table names
its null, what the null preserves and destroys, the declared test family, the smallest attainable P and the power state.
A test that is not called is 'insufficient power' unless its power for the declared effect is >= 0.8; it is never 'negative'.
READS the canonical inventory. WRITES <out>/n_series/n01/inference/ :
  n01_pair_association.tsv.gz        pair of entries x stratum, block grain: fixed-margin (curveball) null N01A_CURVEBALL_v1
  n01_pair_association_locus.tsv.gz  the same at locus grain (sensitivity: blocks of one locus are not independent)
  n01_pair_association_called.tsv    the called pairs (q <= 0.05 at block grain) with the locus-grain result beside them
  n01_composition_recurrence.tsv     recurrence of entry sets against the same null (beyond entry frequencies and block sizes ONLY)
  n01_transition_tests.tsv           directed adjacency A -> B against N01B_SEGMENT_MULTISET_PERM_v1 (self-transitions: own family)
  n01_direction_tests.tsv            direction A -> B against B -> A: exact sign test over loci (N01B_DIRECTION_SIGN_LOCUS_v1)
  n01_triplet_tests.tsv              ordered triplets against N01C_EULER_FIRST_ORDER_v1 (multiset AND first-order transitions preserved)
  n01_strata_support.tsv             per stratum and test: family size, B, smallest attainable P, operating cut, calls, power states
  n01_null_contracts.json            the null contracts
FAMILIES (declared before the data are read; none depends on the observed statistic):
  pair        both entries above chance (entry_state element) and each in >= --min-occ units of the stratum; upper and lower tail are two families
  transition  A != B, both above chance, sum over segments of min(n_A, n_B) >= --min-occ;  self: sum over mixed segments of (n_A - 1) >= --min-occ
  direction   both above chance, >= 6 loci with n(A->B) != n(B->A) (the smallest two-sided P is then 0.031)
  triplet     all entries above chance, sum over segments of min(n_AB, n_BC) >= 3 and a null that can vary
Multiplicity (CALL RULE, 2026-12-18): single-step max-T inside one family of one stratum = family-wise error 0.05 with the search replayed (the largest
reference score over the whole family in every null table; upper and lower tail separately). BH q of the Monte Carlo P is reported beside it but
is NOT the call rule: with P floor 1/(B+1) above alpha/m (families of hundreds to thousands of tests) BH can call a lone strong test only when
many tests sit at the floor (tests/test_n_net.py NET04: a planted pair had P at the floor and q 0.30, max-T P 0.005).
Power: the smallest count whose reference score passes the max-T critical score, against the declared effect.
usage: python -B -P -X utf8 code/n_series/n01/n01_inference.py --inv <inventory> --out <root> [--B 1999] [--B-triplet 999] [--seed 20261217] [--min-occ 5]"""
import argparse, collections, gc, gzip, hashlib, itertools, json, os, sys, time, zlib
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE, os.path.join(os.path.dirname(HERE), 'graphs')]
import numpy as np
import n01_core as K
from net_common import load_inventory, write_tsv, write_json, bh, fnum, manifest_hash, inventory_paths, entry_set_label

SUB = 'n_series/n01/inference'
ALPHA = 0.05
NULLS = {
    'N01A_CURVEBALL_v1': dict(version='1', generator='curveball trades on the unit x entry incidence table; serial Besag-Clifford sampling',
        preserves=['number of distinct entries of every unit (block size)', 'occupancy of every entry (number of units)', 'stratum = haplotype x host motif'],
        destroys=['which entries share a unit (pairwise and higher association)', 'composition recurrence'],
        not_modelled=['copy multiplicity inside a unit', 'nesting of blocks in loci (see the locus-grain table)'], exchangeability_unit='unit (block; locus in the sensitivity table)',
        support='Monte Carlo, P = (b + 1) / (B + 1); valid for any thinning (serial method)'),
    'N01B_SEGMENT_MULTISET_PERM_v1': dict(version='1', generator='uniform permutation of the tokens inside every oriented segment (independent exact draws)',
        preserves=['multiset of every segment (composition with multiplicity)', 'segment length and boundaries', 'strand of the segment'],
        destroys=['adjacency', 'order', 'direction'], not_modelled=['gap length between copies'], exchangeability_unit='copy position inside one oriented segment',
        support='Monte Carlo, P = (b + 1) / (B + 1); expectation analytic: sum over segments of n_a n_b / n'),
    'N01C_EULER_FIRST_ORDER_v1': dict(version='1', generator='uniform draw among the orders of a segment with the same directed transition counts (Altschul-Erickson)',
        preserves=['multiset of every segment', 'first and last token', 'every first-order transition count of every segment'],
        destroys=['order beyond first order (which transitions follow each other)'], not_modelled=['gap length'], exchangeability_unit='order of the transitions inside one oriented segment',
        support='Monte Carlo, P = (b + 1) / (B + 1)'),
    'N01B_DIRECTION_SIGN_LOCUS_v1': dict(version='1', generator='none: exact binomial sign test at 0.5 over loci',
        preserves=['unordered adjacency of the two entries in every locus', 'number of informative loci'], destroys=['direction'],
        not_modelled=['size of the count difference inside a locus'], exchangeability_unit='locus', support='exact (binomial)'),
    'NOT_USED_whole_token_shuffle': dict(version='e_compound_scan v5.0.2', generator='permutation of the whole token string of a block',
        note='not used for N01: it breaks the composition of module copies (WL139 WL04 U-N08-06, 0.58-0.67 false order calls at 8 copies)')}


class Ckpt:
    """one file per finished family, so that a stopped run resumes. Every family has its own seed (base seed + offset of the grain + 1000 x index of the
    stratum in the sorted list), so no family depends on the ones before it: a resumed run and an uninterrupted run give identical tables.
    A file is used only when its key (input manifest, md5 of the two code files, B, seed, thresholds) and the sha256 of its body are right;
    it is written to a temporary name, flushed to the disk, renamed and read back (drive E: lost writes on 12 and 17 Dec 2026)"""
    def __init__(self, folder, key, log):
        self.d = folder; self.key = key; self.log = log; self.used = self.made = 0; os.makedirs(folder, exist_ok=True)

    def read(self, name):
        p = os.path.join(self.d, name + '.json.gz')
        try:
            with gzip.open(p, 'rt', encoding='utf-8') as fh: head, body = fh.read().split('\n', 1)
        except (OSError, EOFError, ValueError, zlib.error): return None
        if head != self.key + ' ' + hashlib.sha256(body.encode()).hexdigest(): return None
        return json.loads(body)

    def run(self, name, fn):
        got = self.read(name)
        if got is not None: self.used += 1; self.log(f'  {name}: resumed from the checkpoint'); return got
        body = json.dumps(fn()); p = os.path.join(self.d, name + '.json.gz'); tmp = p + '.tmp'
        with open(tmp, 'wb') as raw:
            with gzip.GzipFile('', 'wb', fileobj=raw, mtime=0) as z: z.write((self.key + ' ' + hashlib.sha256(body.encode()).hexdigest() + '\n' + body).encode())
            raw.flush(); os.fsync(raw.fileno())
        os.replace(tmp, p); got = self.read(name)
        if got is None: raise OSError(f'checkpoint {p} does not read back')
        self.made += 1; return got


def pair_tables(units, ent, grain, B, seed, min_occ, log, ck, strata=None):
    """units = {stratum: {unit: Counter}}; returns (rows, support rows, recurrence rows)"""
    out = ([], [], [])
    for si, s in enumerate(sorted(units)):
        if strata and s not in strata: continue          # the index si (so the seed) does not depend on the filter
        for a, b in zip(out, ck.run(f'pair_{grain}_{s[0]}_{s[1]}', lambda: pair_family(si, s, units[s], ent, grain, B, seed, min_occ, log))): a += b
    return out


def pair_family(si, s, U, ent, grain, B, seed, min_occ, log):
    rows, sup, rec = [], [], []
    ids = sorted({e for c in U.values() for e in c}); ix = {e: i for i, e in enumerate(ids)}
    tab = [set(ix[e] for e in U[u]) for u in sorted(U)]; occ = collections.Counter(i for r in tab for i in r)
    elig = sorted(i for i in occ if occ[i] >= min_occ and ent[ids[i]]['entry_state'] == 'element')
    base = dict(haplotype=s[0], host_motif=s[1], grain=grain, null_id='N01A_CURVEBALL_v1')
    if len(elig) < 2 or sum(1 for r in tab if len(r) >= 2) < 2:
        sup.append(dict(base, test='pair association', family_size=0, eligibility='INELIGIBLE', reason=f'fewer than 2 entries above chance in >= {min_occ} {grain}s, or fewer than 2 {grain}s with 2 entries',
                        units=len(tab), entries=len(ids))); return rows, sup, rec
    t0 = time.time(); R = K.pair_association(tab, len(ids), elig, B=B, seed=seed + 1000 * si, state_stat=K.recurrence_stat)
    m = len(R['obs']); pu = R['p_upper'].tolist(); pl = R['p_lower'].tolist(); qu = bh(pu); ql = bh(pl)
    cut_u = K.operating_cut(pu, qu, m); n = R['N']; minp = 1 / (B + 1)
    nstate = collections.Counter()
    for k in range(m):
        a, b = int(R['pairs'][k, 0]), int(R['pairs'][k, 1]); na, nb = occ[a], occ[b]; small = min(na, nb)
        mdc = int(R['mdc_maxT'][k]) if R['mdc_maxT'][k] >= 0 else None; pw = K.power_shared_fraction(small, mdc)
        up = R['p_maxT'][k] <= ALPHA; lo = R['p_maxT_lower'][k] <= ALPHA          # CALL RULE: family-wise max-T (search replay), see CALL_RULE
        state = 'associated (called)' if up else 'under-represented (called)' if lo else K.power_state(False, pw)
        nstate[state] += 1
        rows.append(dict(base, entry_a=ids[a], entry_b=ids[b], units_both=int(R['obs'][k]), units_a=na, units_b=nb, denominator_units=n,
                         expected_null=fnum(float(R['null_mean'][k])), null_sd=fnum(float(R['null_sd'][k])),
                         obs_over_exp=fnum(float(R['obs'][k] / R['null_mean'][k])) if R['null_mean'][k] > 0 else '',
                         expected_hg_marginal=fnum(na * nb / n), p_upper=fnum(pu[k]), q_upper=fnum(qu[k]), p_lower=fnum(pl[k]), q_lower=fnum(ql[k]),
                         p_maxT_search_replay=fnum(float(R['p_maxT'][k])), p_maxT_lower=fnum(float(R['p_maxT_lower'][k])), min_attainable_p=fnum(minp),
                         maxT_critical_score=fnum(R['maxT_crit']), hg_score_observed=fnum(float(R['hg_T'][k])),
                         min_detectable_units_both=mdc if mdc is not None else 'not attainable', power_half_shared=fnum(pw), call=state))
    fam = f'{s[0]}|{s[1]}|{grain}|pair'
    sup.append(dict(base, test='pair association', family_id=fam, family_size=m, eligibility='ELIGIBLE', units=len(tab), entries=len(ids), entries_in_family=len(elig), B=B, thin_trades=R['thin'],
                    seed=seed + 1000 * si, min_attainable_p=fnum(minp), bh_first_step=fnum(ALPHA / m), single_call_attainable='yes' if minp <= ALPHA / m else 'no for BH on the Monte Carlo P (floor 1/(B+1) above alpha/m); calls use max-T',
                    operating_cut=f'max-T critical score {R["maxT_crit"]:.3f} (-log10 hypergeometric tail)', called_upper=int((R['p_maxT'] <= ALPHA).sum()), called_lower=int((R['p_maxT_lower'] <= ALPHA).sum()),
                    called_maxT=int((R['p_maxT'] <= ALPHA).sum()), called_bh_mc=sum(1 for x in qu if x <= ALPHA), called_bh_mc_lower=sum(1 for x in ql if x <= ALPHA), not_called_powered=nstate['not called, power >= 0.8 for the declared effect'],
                    insufficient_power=nstate['insufficient power'], declared_effect='the two entries share half of the units of the rarer one'))
    so, sn = R['state_obs'], R['state_null']
    for j, name in enumerate(K.RECURRENCE_NAMES):
        pu1 = (int((sn[:, j] >= so[j]).sum()) + 1) / (B + 1); pl1 = (int((sn[:, j] <= so[j]).sum()) + 1) / (B + 1)
        rec.append(dict(base, statistic=name, observed=int(so[j]), expected_null=fnum(float(sn[:, j].mean())), null_sd=fnum(float(sn[:, j].std())),
                        null_q025=fnum(float(np.quantile(sn[:, j], 0.025))), null_q975=fnum(float(np.quantile(sn[:, j], 0.975))),
                        p_upper=fnum(pu1), p_lower=fnum(pl1), B=B, min_attainable_p=fnum(minp),
                        scope='recurrence beyond entry frequencies and unit sizes; pairwise association is NOT preserved by this null, so this is not a test of subsets beyond pairs'))
    log(f'  pair {grain} {s}: {len(tab)} units, family {m}, called up {sup[-1]["called_upper"]} / low {sup[-1]["called_lower"]}, {time.time() - t0:.0f} s')
    return rows, sup, rec


def transition_tables(segs, ent, B, Bt, seed, min_occ, log, ck, strata=None):
    by = collections.defaultdict(list)
    for g in segs: by[g['stratum']].append(g)
    out = ([], [], [], [])
    for si, s in enumerate(sorted(by)):
        if strata and s not in strata: continue
        for a, b in zip(out, ck.run(f'order_{s[0]}_{s[1]}', lambda: transition_family(si, s, by[s], ent, B, Bt, seed, min_occ, log))): a += b
    return out


def transition_family(si, s, segs, ent, B, Bt, seed, min_occ, log):
    trows, drows, prow, sup = [], [], [], []
    S = [g for g in segs if len(g['toks']) >= 2]; ids = sorted({t for g in S for t in g['toks']}); ix = {e: i for i, e in enumerate(ids)}; n = len(ids)
    el = [ent[e]['entry_state'] == 'element' for e in ids]; seqs = [np.array([ix[t] for t in g['toks']], dtype=np.int64) for g in S]
    base = dict(haplotype=s[0], host_motif=s[1])
    # ---- families (from preserved quantities only)
    cmax = collections.Counter(); smax = collections.Counter()
    for q in seqs:
        c = collections.Counter(q.tolist())
        if len(c) < 2: continue
        for a in c: smax[a] += c[a] - 1
        for a, b in itertools.permutations(c, 2): cmax[(a, b)] += min(c[a], c[b])
    het = sorted(p for p, v in cmax.items() if v >= min_occ and el[p[0]] and el[p[1]]); slf = sorted(a for a, v in smax.items() if v >= min_occ and el[a])
    fam = het + [(a, a) for a in slf]
    if fam:
        t0 = time.time(); codes = [a * n + b for a, b in fam]; obs, null = K.segment_perm_null(seqs, n, codes, B=B, seed=seed + 1000 * si)
        E = K.expected_transitions(seqs, n); lam = np.array([E[a, b] for a, b in fam]); pu = K.mc_p(obs, null, 'upper'); pl = K.mc_p(obs, null, 'lower')
        To = K.poisson_T(obs, lam); Lo = K.poisson_Tlow(obs, lam); nh = len(het); minp = 1 / (B + 1)
        for name, sl in (('transition', slice(0, nh)), ('self-transition', slice(nh, len(fam)))):
            m = sl.stop - sl.start
            if not m: continue
            p_u = pu[sl].tolist(); p_l = pl[sl].tolist(); qu = bh(p_u); ql = bh(p_l); Tm = K.null_max(null[:, sl], lam[sl], K.poisson_T); pmx = K.maxT_p(To[sl], Tm); pml = K.maxT_p(Lo[sl], K.null_max(null[:, sl], lam[sl], K.poisson_Tlow))
            crit = K.maxT_crit(Tm); cut = crit; ns = collections.Counter()
            for k in range(m):
                a, b = fam[sl.start + k]; cm = cmax[(a, b)] if a != b else smax[a]; mu = float(null[:, sl.start + k].mean())
                mdc = K.mdc_poisson(float(lam[sl.start + k]), crit, cm); pw = K.power_shared_fraction(cm, mdc)
                state = 'enriched (called)' if pmx[k] <= ALPHA else 'depleted (called)' if pml[k] <= ALPHA else K.power_state(False, pw); ns[state] += 1
                trows.append(dict(base, family=name, null_id='N01B_SEGMENT_MULTISET_PERM_v1', from_entry=ids[a], to_entry=ids[b], observed=int(obs[sl.start + k]),
                                  expected_analytic=fnum(float(lam[sl.start + k])), expected_null_mc=fnum(mu), null_sd=fnum(float(null[:, sl.start + k].std())),
                                  obs_over_exp=fnum(float(obs[sl.start + k] / lam[sl.start + k])) if lam[sl.start + k] > 0 else '', max_attainable=cm,
                                  p_upper=fnum(p_u[k]), q_upper=fnum(qu[k]), p_lower=fnum(p_l[k]), q_lower=fnum(ql[k]), p_maxT_search_replay=fnum(float(pmx[k])),
                                  p_maxT_lower=fnum(float(pml[k])), min_attainable_p=fnum(minp), maxT_critical_score=fnum(cut), score_observed=fnum(float(To[sl.start + k])), min_detectable_count=mdc if mdc is not None else 'not attainable',
                                  power_half_adjacent=fnum(pw), call=state))
            sup.append(dict(base, grain='oriented segment', null_id='N01B_SEGMENT_MULTISET_PERM_v1', test=name, family_id=f'{s[0]}|{s[1]}|{name}', family_size=m, eligibility='ELIGIBLE', units=len(S), entries=n, B=B,
                            seed=seed + 1000 * si, min_attainable_p=fnum(minp), bh_first_step=fnum(ALPHA / m), single_call_attainable='yes' if minp <= ALPHA / m else 'no for BH on the Monte Carlo P; calls use max-T',
                            operating_cut=f'max-T critical score {cut:.3f} (-log10 Poisson tail at the null mean)', called_upper=int((pmx <= ALPHA).sum()), called_lower=int((pml <= ALPHA).sum()),
                            called_maxT=int((pmx <= ALPHA).sum()), called_bh_mc=sum(1 for x in qu if x <= ALPHA), called_bh_mc_lower=sum(1 for x in ql if x <= ALPHA),
                            not_called_powered=ns['not called, power >= 0.8 for the declared effect'], insufficient_power=ns['insufficient power'],
                            declared_effect='B follows A (or A itself) at half of the attainable places'))
        log(f'  transition {s}: {len(S)} segments, family {nh} + {len(fam) - nh} self, {time.time() - t0:.0f} s')
    else:
        sup.append(dict(base, grain='oriented segment', null_id='N01B_SEGMENT_MULTISET_PERM_v1', test='transition', family_size=0, eligibility='INELIGIBLE',
                        reason=f'no directed pair with >= {min_occ} attainable adjacencies', units=len(S), entries=n))
    # ---- direction: exact sign test over loci
    dif = collections.defaultdict(collections.Counter); tot = collections.Counter()
    for g in S:
        t = g['toks']
        for i in range(len(t) - 1):
            if t[i] != t[i + 1]:
                a, b = sorted((t[i], t[i + 1])); dif[(a, b)][g['locus_id']] += 1 if t[i] == a else -1; tot[(t[i], t[i + 1])] += 1
    dfam = []
    for (a, b), d in sorted(dif.items()):
        pos = sum(1 for v in d.values() if v > 0); neg = sum(1 for v in d.values() if v < 0)
        if ent[a]['entry_state'] == 'element' and ent[b]['entry_state'] == 'element': dfam.append((a, b, pos, neg, len(d)))
    test = [x for x in dfam if x[2] + x[3] >= 6]; ps = [K.sign_test(x[2], x[3])[0] for x in test]; qs = bh(ps); cut = K.operating_cut(ps, qs, len(test)); ns = collections.Counter()
    for x, p, q in zip(test, ps, qs):
        a, b, pos, neg, nl = x; pw = K.sign_test_power(pos + neg, cut); mp = min(1.0, 2 * 0.5 ** (pos + neg))
        state = 'directional (called)' if q <= ALPHA else K.power_state(False, pw, mp, cut); ns[state.split(' (the')[0]] += 1
        drows.append(dict(base, null_id='N01B_DIRECTION_SIGN_LOCUS_v1', entry_a=a, entry_b=b, n_a_to_b=tot[(a, b)], n_b_to_a=tot[(b, a)], loci_adjacent=nl, loci_more_a_to_b=pos,
                          loci_more_b_to_a=neg, loci_tied=nl - pos - neg, p_exact_two_sided=fnum(p), q=fnum(q), min_attainable_p=fnum(mp), operating_cut=fnum(cut),
                          power_share_0_9=fnum(pw), eligibility='ELIGIBLE', call=state))
    for a, b, pos, neg, nl in dfam:
        if pos + neg < 6:
            drows.append(dict(base, null_id='N01B_DIRECTION_SIGN_LOCUS_v1', entry_a=a, entry_b=b, n_a_to_b=tot[(a, b)], n_b_to_a=tot[(b, a)], loci_adjacent=nl, loci_more_a_to_b=pos,
                              loci_more_b_to_a=neg, loci_tied=nl - pos - neg, min_attainable_p=fnum(min(1.0, 2 * 0.5 ** (pos + neg))), eligibility='INELIGIBLE: fewer than 6 informative loci',
                              call='insufficient power (the smallest attainable P is above the cut)'))
    sup.append(dict(base, grain='locus', null_id='N01B_DIRECTION_SIGN_LOCUS_v1', test='direction', family_id=f'{s[0]}|{s[1]}|direction', family_size=len(test), eligibility='ELIGIBLE' if test else 'INELIGIBLE',
                    reason='' if test else 'no pair with >= 6 informative loci', units=len({g['locus_id'] for g in S}), entries=n, B='exact',
                    min_attainable_p=fnum(min([2 * 0.5 ** (x[2] + x[3]) for x in test])) if test else '', bh_first_step=fnum(ALPHA / len(test)) if test else '', operating_cut=fnum(cut) if test else '',
                    called_upper=sum(1 for q in qs if q <= ALPHA), not_called_powered=ns['not called, power >= 0.8 for the declared effect'],
                    insufficient_power=ns['insufficient power'] + sum(1 for x in dfam if x[2] + x[3] < 6), declared_effect='one direction in 0.9 of the informative loci'))
    # ---- triplets against the first-order (Euler) null
    L = [q.tolist() for q in seqs if len(q) >= 3]; tmax = collections.Counter()
    for q in L:
        tr = collections.Counter(zip(q, q[1:]))
        for (a, b), nab in tr.items():
            for (b2, c), nbc in tr.items():
                if b2 == b: tmax[(a, b, c)] += min(nab, nbc) if (a, b) != (b, c) else nab - 1
    tf = sorted(t for t, v in tmax.items() if v >= 3 and all(el[x] for x in t))
    if tf:
        t0 = time.time(); obs, null, nfree = K.euler_null(L, tf, B=Bt, seed=seed + 1000 * si + 7); sd = null.std(axis=0); ok = sd > 0
        pu = K.mc_p(obs, null, 'upper'); pl = K.mc_p(obs, null, 'lower'); mu = null.mean(axis=0); idx = np.nonzero(ok)[0]
        p_u = pu[idx].tolist(); p_l = pl[idx].tolist(); qu = bh(p_u); ql = bh(p_l); cut = K.operating_cut(p_u, qu, len(idx)); minp = 1 / (Bt + 1)
        Tn3 = K.null_max(null[:, idx], mu[idx], K.poisson_T); pmx = K.maxT_p(K.poisson_T(obs[idx], mu[idx]), Tn3) if len(idx) else np.zeros(0)
        pml = K.maxT_p(K.poisson_Tlow(obs[idx], mu[idx]), K.null_max(null[:, idx], mu[idx], K.poisson_Tlow)) if len(idx) else np.zeros(0); cut = K.maxT_crit(Tn3) if len(idx) else 0.0
        pos = {int(k): j for j, k in enumerate(idx)}; ns = collections.Counter()
        for k, t in enumerate(tf):
            row = dict(base, null_id='N01C_EULER_FIRST_ORDER_v1', entry_1=ids[t[0]], entry_2=ids[t[1]], entry_3=ids[t[2]], distinct_entries=len(set(t)), observed=int(obs[k]),
                       expected_null=fnum(float(mu[k])), null_sd=fnum(float(sd[k])), max_attainable=int(tmax[t]))
            if k in pos:
                j = pos[k]; mdc = K.mdc_poisson(float(mu[k]), cut, tmax[t]); pw = K.power_shared_fraction(tmax[t], mdc)
                state = 'enriched (called)' if pmx[j] <= ALPHA else 'depleted (called)' if pml[j] <= ALPHA else K.power_state(False, pw); ns[state] += 1
                row.update(p_maxT_lower=fnum(float(pml[j])), eligibility='ELIGIBLE', p_upper=fnum(p_u[j]), q_upper=fnum(qu[j]), p_lower=fnum(p_l[j]), q_lower=fnum(ql[j]), p_maxT_search_replay=fnum(float(pmx[j])),
                           min_attainable_p=fnum(minp), operating_cut_upper=f'max-T critical score {cut:.3f}', min_detectable_count=mdc if mdc is not None else 'not attainable', power_half=fnum(pw), call=state)
            else:
                row.update(eligibility='UNASSESSABLE: the null cannot vary (the transitions of the segments fix this triplet count)', call='UNASSESSABLE')
            prow.append(row)
        sup.append(dict(base, grain='oriented segment', null_id='N01C_EULER_FIRST_ORDER_v1', test='triplet', family_id=f'{s[0]}|{s[1]}|triplet', family_size=len(idx), eligibility='ELIGIBLE' if len(idx) else 'UNASSESSABLE',
                        reason=f'{len(tf) - len(idx)} triplets UNASSESSABLE (null cannot vary); {nfree} of {len(L)} segments have more than one order under the null', units=len(L), entries=n, B=Bt,
                        seed=seed + 1000 * si + 7, min_attainable_p=fnum(minp), bh_first_step=fnum(ALPHA / len(idx)) if len(idx) else '', operating_cut=f'max-T critical score {cut:.3f}' if len(idx) else '',
                        called_upper=int((pmx <= ALPHA).sum()), called_lower=int((pml <= ALPHA).sum()), called_bh_mc=sum(1 for x in qu if x <= ALPHA), called_bh_mc_lower=sum(1 for x in ql if x <= ALPHA), called_maxT=int((np.asarray(pmx) <= ALPHA).sum()) if len(idx) else 0,
                        not_called_powered=ns['not called, power >= 0.8 for the declared effect'], insufficient_power=ns['insufficient power'],
                        declared_effect='the triplet at half of the attainable places'))
        log(f'  triplet {s}: family {len(tf)} ({len(idx)} assessable), {nfree} free segments, {time.time() - t0:.0f} s')
    else:
        sup.append(dict(base, grain='oriented segment', null_id='N01C_EULER_FIRST_ORDER_v1', test='triplet', family_size=0, eligibility='INELIGIBLE', reason='no triplet with >= 3 attainable places', units=len(L), entries=n))
    return trows, drows, prow, sup


def build(inv, out_dir, B=1999, Bt=999, seed=20261217, min_occ=5, log=print, strata=None, tokens='', neutral=False):
    """neutral: copies without a token stay in their chain as one neutral token (apply_tokens); only the order tests are run"""
    D = load_inventory(inv, need=('copies', 'entries'), tokens=tokens, neutral=neutral); copies = D['copies']; ent = {e['entry_id']: e for e in D['entries']}
    h, _ = manifest_hash(inventory_paths(inv, tokens)); note = [f'stage n01_inference; tokens = {entry_set_label(inv, tokens)}; input manifest {h}; B {B} (triplets {Bt}); seed {seed}; alpha {ALPHA}; BH inside one family of one stratum'] + (['SENSITIVITY (order tests only): copies without a token kept in their chain as one neutral token, never tested'] if neutral else [])
    code = ''.join(open(os.path.join(HERE, f), encoding='utf-8').read().replace('\r\n', '\n') for f in ('n01_core.py', 'n01_inference.py'))
    ck = Ckpt(os.path.join(out_dir, '_checkpoint'), hashlib.sha256(f'{h}|{B}|{Bt}|{seed}|{min_occ}|{ALPHA}|{neutral}|{code}'.encode()).hexdigest(), log)
    uB, uL = ({}, {}) if neutral else (K.unit_incidence(copies, 'block'), K.unit_incidence(copies, 'locus')); segs, _ = K.oriented_segments(copies)
    for g in segs: del g['copies']
    del copies, D, _; gc.collect()                                            # the copy table is not needed any more (RAM)
    rb, sb, rec_b = pair_tables(uB, ent, 'block', B, seed, min_occ, log, ck, strata)
    rl, sl, rec_l = pair_tables(uL, ent, 'locus', B, seed + 500000, min_occ, log, ck, strata)
    loc = {(r['haplotype'], r['host_motif'], r['entry_a'], r['entry_b']): r for r in rl}
    called = []
    for r in rb:
        if r['call'].endswith('(called)'):
            l = loc.get((r['haplotype'], r['host_motif'], r['entry_a'], r['entry_b']))
            called.append(dict(r, locus_units_both=l['units_both'] if l else '', locus_expected_null=l['expected_null'] if l else '', locus_p_upper=l['p_upper'] if l else '',
                               locus_q_upper=l['q_upper'] if l else '', locus_p_lower=l['p_lower'] if l else '', locus_call=l['call'] if l else 'not in the locus family (an entry in fewer loci than the floor)'))
    tr, dr, tp, st = transition_tables(segs, ent, B, Bt, seed + 900000, min_occ, log, ck, strata)
    pc = list(rb[0]) if rb else ['haplotype']
    write_tsv(f'{out_dir}/n01_pair_association.tsv.gz', rb, pc); write_tsv(f'{out_dir}/n01_pair_association_locus.tsv.gz', rl, pc)
    write_tsv(f'{out_dir}/n01_pair_association_called.tsv', called, pc + ['locus_units_both', 'locus_expected_null', 'locus_p_upper', 'locus_q_upper', 'locus_p_lower', 'locus_call'], note)
    rec = rec_b + rec_l
    if rec: write_tsv(f'{out_dir}/n01_composition_recurrence.tsv', rec, list(rec[0]), note)
    if tr: write_tsv(f'{out_dir}/n01_transition_tests.tsv', tr, list(tr[0]), note)
    dc = ['haplotype', 'host_motif', 'null_id', 'entry_a', 'entry_b', 'n_a_to_b', 'n_b_to_a', 'loci_adjacent', 'loci_more_a_to_b', 'loci_more_b_to_a', 'loci_tied', 'eligibility', 'p_exact_two_sided', 'q',
          'min_attainable_p', 'operating_cut', 'power_share_0_9', 'call']
    write_tsv(f'{out_dir}/n01_direction_tests.tsv', dr, dc, note)
    tc = ['haplotype', 'host_motif', 'null_id', 'entry_1', 'entry_2', 'entry_3', 'distinct_entries', 'observed', 'expected_null', 'null_sd', 'max_attainable', 'eligibility', 'p_upper', 'q_upper', 'p_lower', 'q_lower',
          'p_maxT_search_replay', 'p_maxT_lower', 'min_attainable_p', 'operating_cut_upper', 'min_detectable_count', 'power_half', 'call']
    write_tsv(f'{out_dir}/n01_triplet_tests.tsv', tp, tc, note)
    sc = ['haplotype', 'host_motif', 'grain', 'test', 'null_id', 'family_id', 'family_size', 'eligibility', 'reason', 'units', 'entries', 'entries_in_family', 'B', 'thin_trades', 'seed', 'min_attainable_p',
          'bh_first_step', 'single_call_attainable', 'operating_cut', 'called_upper', 'called_lower', 'called_maxT', 'called_bh_mc', 'called_bh_mc_lower', 'not_called_powered', 'insufficient_power', 'declared_effect']
    write_tsv(f'{out_dir}/n01_strata_support.tsv', sb + sl + st, sc, note)
    write_json(f'{out_dir}/n01_null_contracts.json', dict(nulls=NULLS, alpha=ALPHA, B=B, B_triplet=Bt, seed=seed, min_occ=min_occ, input_manifest_hash=h, entry_set=entry_set_label(inv, tokens),
                                                          multiplicity='CALL RULE: single-step max-T (FWER 0.05, search replay) inside one family of one stratum; BH q of the MC P reported, not used for calls',
                                                          power_rule='not called and power < 0.8 for the declared effect = insufficient power, never negative'))
    log(f'n01_inference: families resumed {ck.used}, computed {ck.made}; pair rows {len(rb)} block / {len(rl)} locus, called {len(called)}; transitions {len(tr)}; direction {len(dr)}; triplets {len(tp)}')


if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('--inv', required=True); ap.add_argument('--out', required=True); ap.add_argument('--out-dir', default='')
    ap.add_argument('--B', type=int, default=1999); ap.add_argument('--B-triplet', type=int, default=999); ap.add_argument('--seed', type=int, default=20261217)
    ap.add_argument('--neutral-unassigned', action='store_true', help='sensitivity of the order tests: copies without a token stay in the chain as one neutral token; no pair test')
    ap.add_argument('--token-label', default='', help='name of the copy groups, written in the outputs')
    ap.add_argument('--copy-tokens', default='', help='TSV copy_id, token_id, token_state, token_reference_bp: groups used in place of the library entries (empty token_id = copy left out)')
    ap.add_argument('--min-occ', type=int, default=5); A = ap.parse_args(); t0 = time.time()
    import net_common; net_common.TOKEN_LABEL = A.token_label
    build(A.inv, A.out_dir or os.path.join(A.out, SUB), A.B, A.B_triplet, A.seed, A.min_occ, log=lambda *a: print(*a, flush=True), tokens=A.copy_tokens, neutral=A.neutral_unassigned); print(f'done in {time.time() - t0:.0f} s')
