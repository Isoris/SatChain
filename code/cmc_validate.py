"""cmc_validate.py (SatChain v5.0; NEW 2026-11-29): CONTROLS and SENSITIVITY SWEEP of the compound-module conservation analysis
(cmc_run.py; spec section 9, decisions addendum v1.1). Uses the functions of cmc_run.py unchanged: the same pair rule, matching and
measurements as the run of record. Writes into <out> only.

CONTROLS (POS- / NEG-, synthetic copies of REAL modules; base = used modules with >= MIN_TOK tokens, fixed seed):
  POS-exact        the module copied to another chromosome                      expected: pair accepted, order 1
  POS-loss20       20 % of its tokens removed                                   expected: accepted, order 1 (order is conditional)
  POS-div5         5 % substitutions in every element sequence                  expected: accepted, order 1
  POS-swap         one pair of neighbouring tokens exchanged                    expected: order just below 1 (1 - 1 / pairs)
  NEG-shuffled     same tokens, random order                                    expected: accepted (homology is order-free),
                                                                                order near 0.5, P of the order shuffle not small
  NEG-reversed     same tokens, reverse order, strands unchanged                expected: order 0
  NEG-unrelated    same number of tokens, elements drawn at random among the element copies of the genome and motif
                                                                                expected: pair NOT accepted
  NEG-labels       genome-wide: element identities permuted among all tokens of one genome and motif (module sizes and element
                   frequencies kept), pairs proposed again                      expected: few accepted pairs; order near 0.5
Reported per control: n, share accepted by the pair rule, and among accepted pairs with >= 4 resolved shared tokens the median
order, the share with order >= 0.9 and the share with P(order shuffle) <= 0.05.

SWEEP: one threshold at a time around the default (MIN_SHARED, MIN_DICE, MIN_W, LC_MAX, UBIQ) plus the two extreme corners. Per
setting and per physical scale: pairs, homology groups, pairs with >= 4 resolved shared tokens, their median order, how many
reach order >= 0.9 and P <= 0.05; groups holding both genomes. Discriminator (author rule: a sweep needs one): the NEG-labels
count of accepted pairs under the same setting, so that a looser setting can be read against its own false-pair rate.
Distance: order of same-chromosome pairs by distance between the two arrays (bins).
usage: cmc_validate.py [--genomes Gar Mac] [--compounds DIR] [--out DIR] [--exclude-bed BED] [--n-base 300] [--skip-sweep]"""
import argparse, collections, copy, os, random, statistics, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sc5, layers_common as LC, checkpoint as CK, cmc_metrics as C, cmc_run as R

SEED = 1; MIN_TOK = 5; N_PERM = 200; STRATA = ('within_array', 'between_arrays_same_chromosome', 'between_chromosomes', 'between_species')


def f(x): return '' if x is None else (f'{x:.3f}' if isinstance(x, float) else str(x))


def synth(base, sid, toks, chrom='SYN', keep_order_ids=None):
    """a synthetic module made of token dicts (el, seq, strand, copies) in the given order, on chromosome `chrom`."""
    ids = [f'{sid}|{i}' for i in range(len(toks))]
    m = dict(id=sid, genome=base['genome'], species=base['species'], motif=base['motif'], block='syn', chrom=chrom, start0=0, end=1, unit_source='synthetic', turned=0,
             path=ids, strands=[t['strand'] for t in toks], tracts=[20] * (len(toks) - 1), occ=dict(zip(ids, toks)), flags=[], full=1, array_id=sid, n_occ=len(toks))
    return m


def mutate(s, rate, rng):
    return ''.join(rng.choice([b for b in 'ACGT' if b != c]) if rng.random() < rate else c for c in s)


def variants(base, pool, rng):
    """the control copies of one base module: {control name: synthetic module}."""
    t = [dict(base['occ'][i]) for i in base['path']]; t = [dict(x, strand=s) for x, s in zip(t, base['strands'])]; n = len(t); out = {}
    out['POS-exact'] = synth(base, base['id'] + '#exact', copy.deepcopy(t))
    drop = set(rng.sample(range(n), max(1, round(0.2 * n)))); out['POS-loss20'] = synth(base, base['id'] + '#loss', [copy.deepcopy(x) for i, x in enumerate(t) if i not in drop])
    out['POS-div5'] = synth(base, base['id'] + '#div', [dict(x, seq=mutate(x['seq'], 0.05, rng)) for x in t])
    k = rng.randrange(n - 1); sw = copy.deepcopy(t); sw[k], sw[k + 1] = sw[k + 1], sw[k]; out['POS-swap'] = synth(base, base['id'] + '#swap', sw)
    sh = copy.deepcopy(t); rng.shuffle(sh); out['NEG-shuffled'] = synth(base, base['id'] + '#shuf', sh)
    out['NEG-reversed'] = synth(base, base['id'] + '#rev', copy.deepcopy(t)[::-1])
    out['NEG-unrelated'] = synth(base, base['id'] + '#unrel', [dict(rng.choice(pool), strand=1) for _ in range(n)])
    return out


def summarise(rows):
    """rows = (accepted, record or None). -> n, accepted share, and order statistics among accepted pairs with >= 4 resolved tokens."""
    n = len(rows); acc = [r for a, r in rows if a]; ev = [r for r in acc if r is not None and (r['m_resolved'] or 0) >= 4 and r['S_order'] is not None]
    o = [r['S_order'] for r in ev]; pv = [r['P_order_shuffle'] for r in ev if r['P_order_shuffle'] is not None]
    return dict(n=n, accepted=len(acc), accepted_share=f(len(acc) / n if n else None), pairs_4plus_resolved=len(ev), order_median=f(statistics.median(o) if o else None),
                order_ge_0_9=sum(1 for v in o if v >= 0.9), order_ge_0_9_share=f(sum(1 for v in o if v >= 0.9) / len(o) if o else None),
                P_le_0_05=sum(1 for v in pv if v <= 0.05), P_le_0_05_share=f(sum(1 for v in pv if v <= 0.05) / len(pv) if pv else None))


def label_shuffle(MOD, rng):
    """NEG-labels: inside each genome and motif, the (element, sequence, copies) of all tokens that carry an element are permuted
    among those tokens. Module sizes, positions, strands and element frequencies are kept; co-occurrence in a module is destroyed."""
    M2 = {k: dict(m, occ={i: dict(o) for i, o in m['occ'].items()}) for k, m in MOD.items()}
    by = collections.defaultdict(list)
    for k in sorted(M2):
        for i in M2[k]['path']:
            if M2[k]['occ'][i]['el']: by[(M2[k]['genome'], M2[k]['motif'])].append((k, i))
    for key in sorted(by):
        slots = by[key]; vals = [(M2[k]['occ'][i]['el'], M2[k]['occ'][i]['seq'], M2[k]['occ'][i].get('copies', 1)) for k, i in slots]; rng.shuffle(vals)
        for (k, i), (e, s, c) in zip(slots, vals): M2[k]['occ'][i].update(el=e, seq=s, copies=c)
    return M2


def run_setting(MOD, EL, grp, lcv, ubv, P, cache, measure_pairs=True):
    """the whole pairing (and measuring) under parameters P. Returns per-stratum statistics."""
    why = R.eligibility(EL, lcv, ubv, P); R.prepare(MOD, grp, why, P); pairs, comp, members, _ = R.propose(MOD, P)
    out = dict(used_modules=sum(m['use'] for m in MOD.values()), eligible_elements=sum(1 for v in why.values() if not v), pairs=len(pairs), homology_groups=len(comp),
               groups_both_genomes=sum(1 for ms in members.values() if len({MOD[x]['genome'] for x in ms}) > 1), strata={}, records=[])
    if not measure_pairs: return out
    root_of = {x: r for r, ms in members.items() for x in ms}; lim = collections.Counter()
    for (x, y) in sorted(pairs):
        g = root_of[x]; lim[g] += 1
        if lim[g] > 2000: continue
        r, _, _, _ = R.measure(MOD[x], MOD[y], P, cache, n_perm=N_PERM); r['group'] = g; r['anchor_cut'] = 'anchor_cut' in (MOD[x]['unit_source'], MOD[y]['unit_source']); r['full'] = MOD[x]['full'] and MOD[y]['full']
        out['records'].append(r)
    for st in STRATA:
        rs = [r for r in out['records'] if r['stratum'] == st and r['full'] and not r['anchor_cut']]; ev = [r for r in rs if (r['m_resolved'] or 0) >= 4 and r['S_order'] is not None]
        o = [r['S_order'] for r in ev]
        out['strata'][st] = dict(pairs=len(rs), groups=len({r['group'] for r in rs}), pairs_4plus_resolved=len(ev), groups_4plus=len({r['group'] for r in ev}), order_median=statistics.median(o) if o else None,
                                 order_ge_0_9=sum(1 for v in o if v >= 0.9), P_le_0_05=sum(1 for r in ev if r['P_order_shuffle'] is not None and r['P_order_shuffle'] <= 0.05))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--genomes', nargs='*'); ap.add_argument('--compounds', default=''); ap.add_argument('--out', default=''); ap.add_argument('--exclude-bed', default='')
    ap.add_argument('--n-base', type=int, default=300); ap.add_argument('--skip-sweep', action='store_true')
    a = ap.parse_args(); RR = sc5.run_root(); CD = a.compounds or f'{RR}/epath/compounds'; OUT = a.out or f'{RR}/epath/module_conservation_validation'; os.makedirs(OUT, exist_ok=True)
    GEN = a.genomes or sc5.genomes(); SRC = LC.Sources(RR); excl = LC.Index()
    if a.exclude_bed:
        for ln in open(a.exclude_bed, encoding='utf-8'):
            if ln.strip() and not ln.startswith('#'): c, s, e = ln.split('\t')[:3]; excl.add(c, int(s), int(e))
    excl.finish()
    MOD, EL, miss = R.load_all(GEN, CD, SRC, excl); grp, xlink, lcv, ubv = R.element_groups(EL, MOD); P0 = R.params(); cache = {}
    why = R.eligibility(EL, lcv, ubv, P0); R.prepare(MOD, grp, why, P0)

    # ---- controls on synthetic copies of real modules
    rng = random.Random(SEED); base = sorted(k for k, m in MOD.items() if m['use'] and len(m['path']) >= MIN_TOK); rng.shuffle(base); base = sorted(base[:a.n_base])
    pool = collections.defaultdict(list)
    for m in MOD.values():
        for o in m['occ'].values():
            if o['el']: pool[(m['genome'], m['motif'])].append(dict(el=o['el'], seq=o['seq'], copies=o.get('copies', 1), s=0, e=0))
    res = collections.defaultdict(list); swap_dev = []
    for k in base:
        B = MOD[k]; vs = variants(B, pool[(B['genome'], B['motif'])], random.Random(CK.seed_of(k, SEED)))
        tmp = dict(vs); R.prepare({v['id']: v for v in tmp.values()}, grp, why, P0)
        for name, V in vs.items():
            ok, n, dice = R.pair_rule(B, V, P0); r = R.measure(B, V, P0, cache, n_perm=N_PERM)[0] if ok else None; res[name].append((ok, r))
            if name == 'POS-swap' and r is not None and r['m_resolved'] == len(B['path']) and r['N_order_pairs']: swap_dev.append(abs(r['S_order'] - (1 - 1 / r['N_order_pairs'])))
    crow = []
    for name in ('POS-exact', 'POS-loss20', 'POS-div5', 'POS-swap', 'NEG-shuffled', 'NEG-reversed', 'NEG-unrelated'):
        d = dict(control=name, base_modules=len(base)); d.update(summarise(res[name])); crow.append(d)
    # ---- NEG-labels, genome-wide, three draws
    obs = run_setting(MOD, EL, grp, lcv, ubv, P0, cache)
    for rep in range(3):
        M2 = label_shuffle(MOD, random.Random(CK.seed_of(f'labels{rep}', SEED))); s = run_setting(M2, EL, grp, lcv, ubv, P0, cache)
        rs = [(True, r) for r in s['records'] if r['full'] and not r['anchor_cut']]
        d = dict(control=f'NEG-labels draw {rep + 1} (accepted pairs {s["pairs"]} vs {obs["pairs"]} observed; groups {s["homology_groups"]} vs {obs["homology_groups"]})', base_modules=s['used_modules']); d.update(summarise(rs)); crow.append(d)
    rs = [(True, r) for r in obs['records'] if r['full'] and not r['anchor_cut']]
    d = dict(control='OBSERVED (all scales, full modules, no anchor_cut)', base_modules=obs['used_modules']); d.update(summarise(rs)); crow.append(d)
    LC.wr(os.path.join(OUT, 'cmc_controls.tsv'), list(crow[0]), crow, comments=[f'# base = used modules with >= {MIN_TOK} tokens, {len(base)} drawn with seed {SEED}; order statistics among accepted pairs with >= 4 resolved shared tokens',
                                                                               f'# POS-swap: mean absolute difference from the expected order (fully resolved pairs, n = {len(swap_dev)}) = {f(statistics.mean(swap_dev) if swap_dev else None)}'])
    # ---- distance (same chromosome, observed)
    R.prepare(MOD, grp, why, P0); drow = []
    bins = [(0, 10_000), (10_000, 100_000), (100_000, 1_000_000), (1_000_000, 10_000_000), (10_000_000, 10 ** 12)]
    for lo, hi in bins:
        ev = [r for r in obs['records'] if r['stratum'] == 'between_arrays_same_chromosome' and r['full'] and not r['anchor_cut'] and r['distance_bp'] is not None and lo <= r['distance_bp'] < hi]
        e4 = [r for r in ev if (r['m_resolved'] or 0) >= 4 and r['S_order'] is not None]; o = [r['S_order'] for r in e4]
        drow.append(dict(distance_bin_bp=f'{lo}-{hi if hi < 10 ** 12 else "more"}', pairs=len(ev), groups=len({r['group'] for r in ev}), pairs_4plus_resolved=len(e4), groups_4plus=len({r['group'] for r in e4}),
                         order_median=f(statistics.median(o) if o else None), order_ge_0_9=sum(1 for v in o if v >= 0.9), P_le_0_05=sum(1 for r in e4 if r['P_order_shuffle'] is not None and r['P_order_shuffle'] <= 0.05)))
    LC.wr(os.path.join(OUT, 'cmc_order_by_distance.tsv'), list(drow[0]), drow, comments=['# observed pairs on one chromosome, different arrays; distance = gap between the two modules'])

    # ---- sweep
    if not a.skip_sweep:
        grid = [('default', {})]
        for k, vals in (('MIN_SHARED', (2, 4, 5)), ('MIN_DICE', (0.3, 0.7)), ('MIN_W', (0.7, 0.9)), ('LC_MAX', (0.9, 1.01)), ('UBIQ', (0.05, 0.25, 1.01))): grid += [(f'{k}={v}', {k: v}) for v in vals]
        grid += [('loosest: MIN_SHARED=2, MIN_DICE=0.3, MIN_W=0.7, LC_MAX=1.01, UBIQ=1.01', dict(MIN_SHARED=2, MIN_DICE=0.3, MIN_W=0.7, LC_MAX=1.01, UBIQ=1.01)),
                 ('strictest: MIN_SHARED=5, MIN_DICE=0.7, MIN_W=0.9', dict(MIN_SHARED=5, MIN_DICE=0.7, MIN_W=0.9))]
        srow = []; cp = CK.Checkpoint(OUT, 'cmc_sweep', dict(seed=SEED, n_perm=N_PERM, code={n: CK.md5_of(os.path.join(os.path.dirname(os.path.abspath(__file__)), n)) for n in ('cmc_run.py', 'cmc_metrics.py', 'cmc_validate.py')},
                                                             inputs={f'{G}_{n}': CK.md5_of(os.path.join(CD, f'{G}_{n}.tsv')) for G in GEN for n in ('elements', 'element_copies', 'interruptions', 'compounds', 'tests')}))
        for name, over in grid:
            if not cp.done(name):
                P = R.params(**over); s = run_setting(MOD, EL, grp, lcv, ubv, P, cache)
                M2 = label_shuffle(MOD, random.Random(CK.seed_of('labels0', SEED))); neg = run_setting(M2, EL, grp, lcv, ubv, P, cache)
                rows = []
                for st in STRATA:
                    d = dict(setting=name, stratum=st, used_modules=s['used_modules'], eligible_elements=s['eligible_elements'], accepted_pairs_all=s['pairs'], NEG_labels_accepted_pairs_all=neg['pairs'],
                             homology_groups_all=s['homology_groups'], groups_both_genomes=s['groups_both_genomes'])
                    d.update({k: f(v) for k, v in s['strata'][st].items()}); d.update({'NEG_labels_' + k: f(v) for k, v in neg['strata'][st].items() if k in ('pairs', 'pairs_4plus_resolved', 'order_median', 'order_ge_0_9', 'P_le_0_05')}); rows.append(d)
                cp.save(name, rows); print('  sweep', name, 'pairs', s['pairs'], 'NEG', neg['pairs'], flush=True)
            srow += cp.get(name)
        cp.finish(); order_ = {n: i for i, (n, _) in enumerate(grid)}; srow.sort(key=lambda d: (order_[d['setting']], STRATA.index(d['stratum'])))
        LC.wr(os.path.join(OUT, 'cmc_sweep.tsv'), list(srow[0]), srow, comments=['# one threshold at a time around the default, plus two corners; per-stratum columns: full modules, no anchor_cut units',
                                                                                '# discriminator: NEG_labels_* = the same setting after permuting element identities inside each genome and motif (one draw)'])
        R.prepare(MOD, grp, why, P0)
    print('\n'.join('\t'.join(str(d[c]) for c in ('control', 'n', 'accepted_share', 'pairs_4plus_resolved', 'order_median', 'order_ge_0_9_share', 'P_le_0_05_share')) for d in crow))


if __name__ == '__main__': main()
