"""n01_descriptors.py (stage n01_descriptors; 2026-12-17): N01 EXACT descriptors of the E elements: who occurs with whom, in which
order, with which composition and spacing. Counts only: no draw, no P value except the analytic hypergeometric reference of a pair.
READS the canonical inventory (stage n00_inventory / WL139 WL01): E_copies, E_runs, E_chains, E_chain_links, eligible opportunities.
WRITES <out>/n_series/n01/ :
  n01_singles.tsv             entry: occupancy (blocks, chains, loci, chromosomes) and multiplicity (copies per occupied block)
  n01_block_composition.tsv   block: entries, copies, set signature, multiset signature (composition WITH multiplicity)
  n01_pairs.tsv               unordered pair of entries: blocks holding both, margins, denominator, hypergeometric expectation from the
                              margins (analytic; entry frequencies only, block sizes NOT conditioned: the conditional test is n01_inference)
  n01_transition_links.tsv.gz every pair of consecutive copies of a chain with its class (oriented / excluded) and gap
  n01_transitions.tsv         directed adjacency A -> B along oriented segments; self-transitions are flagged and kept apart;
                              spacing (gap bp) and orientation (strand) per transition; expectation under the segment-multiset permutation
  n01_gapped.tsv              gapped patterns A .. B at k = 1..K copies apart in a segment
  n01_compositions.tsv        recurrence of every multiset signature (block grain and chain grain)
  n01_set_signatures.tsv      recurrence of every entry set, with its numbers of distinct multisets and distinct orders (composition is
                              compared without conflating it with order)
  n01_triplets.tsv            ordered consecutive triplets;  n01_subsets.tsv  unordered 3-subsets of the entry sets of blocks
  n01_counterexamples.tsv     representative counterexamples of each product
  n01_denominators.tsv        every denominator and its closure;  n01_pooled.tsv  per genome and pooled totals
usage: python -B -P -X utf8 code/n_series/n01/n01_descriptors.py --inv <inventory folder> --out <root> [--gap-k 4]"""
import argparse, collections, itertools, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE, os.path.join(os.path.dirname(HERE), 'graphs')]
import numpy as np
import n01_core as K
from net_common import load_inventory, write_tsv, quantiles, fnum, manifest_hash, inventory_paths, entry_set_label

SUB = 'n_series/n01'
TOP = 30          # counterexamples: objects per product and stratum


def build(inv, out_dir, gap_k=4, log=print, tokens=''):
    from scipy.stats import hypergeom
    D = load_inventory(inv, need=('copies', 'entries', 'runs', 'opp_block'), tokens=tokens)
    copies = D['copies']; ent = {e['entry_id']: e for e in D['entries']}; runs = {r['run_id']: r for r in D['runs']}
    blk = K.unit_incidence(copies, 'block'); loc = K.unit_incidence(copies, 'locus'); chn = K.unit_incidence(copies, 'chain')
    elig = collections.Counter((o['haplotype'], o['host_motif']) for o in D['opp_block'] if o['eligibility'] == 'eligible')
    allblocks = collections.Counter((o['haplotype'], o['host_motif']) for o in D['opp_block'])
    segs, links = K.oriented_segments(copies)
    strata = sorted(blk); den = []; pooled = collections.defaultdict(collections.Counter)

    def add_den(s, name, value, definition):
        den.append(dict(haplotype=s[0], host_motif=s[1], denominator_id=name, value=value, definition=definition))

    # ---------------------------------------------------------------- singles + block composition
    singles, comp_rows = [], []
    chroms_of = collections.defaultdict(set); loci_of = collections.defaultdict(set); chains_of = collections.defaultdict(set); mixed_of = collections.Counter()
    for c in copies:
        chroms_of[c['entry_id']].add(c['chrom']); loci_of[c['entry_id']].add(c['locus_id']); chains_of[c['entry_id']].add(c['chain_id'])
        mixed_of[c['entry_id']] += c['strand'] == 'mixed'
    occ_blocks = collections.defaultdict(dict)
    for s in strata:
        for u, cnt in blk[s].items():
            for e, n in cnt.items(): occ_blocks[e][u] = n
            r = runs[u]
            comp_rows.append(dict(run_id=u, haplotype=s[0], host_motif=s[1], chrom=r['chrom'], start0=r['start0'], end=r['end'], locus_id=r['locus_id'],
                                  block_class=r['block_class'], n_copies=sum(cnt.values()), n_entries=len(cnt),
                                  set_signature=K.set_signature(cnt), multiset_signature=K.multiset_signature(cnt)))
    for e in sorted(ent, key=lambda x: (ent[x]['haplotype'], ent[x]['host_motif'], -sum(occ_blocks[x].values()), x)):
        s = (ent[e]['haplotype'], ent[e]['host_motif']); m = sorted(occ_blocks[e].values()); nb = len(m)
        singles.append(dict(entry_id=e, haplotype=s[0], host_motif=s[1], entry_state=ent[e]['entry_state'], reference_bp=ent[e]['reference_bp'],
                            copies=sum(m), blocks_occupied=nb, chains=len(chains_of[e]), loci=len(loci_of[e]), chromosomes=len(chroms_of[e]),
                            stratum_blocks_with_E=len(blk[s]), stratum_blocks_eligible=elig[s], occupancy_share_of_E_blocks=fnum(nb / len(blk[s])),
                            occupancy_share_of_eligible_blocks=fnum(nb / elig[s]) if elig[s] else '',
                            multiplicity_mean=fnum(sum(m) / nb), multiplicity_median=quantiles(m)[2], multiplicity_max=m[-1],
                            blocks_with_1_copy=sum(1 for x in m if x == 1), blocks_with_2plus_copies=sum(1 for x in m if x >= 2),
                            copies_mixed_orientation=mixed_of[e]))

    # ---------------------------------------------------------------- pairs (blocks; loci beside them)
    pair_rows = []; cex = []
    for s in strata:
        U = blk[s]; N = len(U); occ = collections.Counter(); both = collections.Counter(); cp = collections.Counter(); ex = collections.defaultdict(list)
        for u in sorted(U):
            cnt = U[u]; es = sorted(cnt)
            for e in es: occ[e] += 1
            for a, b in itertools.combinations(es, 2):
                both[(a, b)] += 1; cp[(a, b)] += cnt[a] * cnt[b]
                if len(ex[(a, b)]) < 3: ex[(a, b)].append(u)
        L = loc[s]; NL = len(L); occL = collections.Counter(); bothL = collections.Counter()
        for u, cnt in L.items():
            es = sorted(cnt)
            for e in es: occL[e] += 1
            for p in itertools.combinations(es, 2): bothL[p] += 1
        chb = collections.Counter()
        for u, cnt in chn[s].items():
            for p in itertools.combinations(sorted(cnt), 2): chb[p] += 1
        n_ent = len(occ); possible = n_ent * (n_ent - 1) // 2
        add_den(s, 'D_blocks_all', allblocks[s], 'all (motif)n blocks of the stratum, with or without a slot')
        add_den(s, 'D_blocks_eligible', elig[s], 'blocks with >= 1 eligible slot (short interruption): where an E copy could be called')
        add_den(s, 'D_blocks_E', N, 'blocks with >= 1 E copy: the units of the incidence table (denominator of the pair expectation)')
        add_den(s, 'D_blocks_multi', sum(1 for c in U.values() if len(c) >= 2), 'blocks with >= 2 distinct entries: the only blocks that can hold a pair')
        add_den(s, 'D_loci_E', NL, 'loci (scan regions) with >= 1 E copy: sensitivity grain')
        add_den(s, 'D_entries', n_ent, 'entries of the stratum with >= 1 copy')
        add_den(s, 'D_pairs_possible', possible, 'unordered pairs of entries = n (n - 1) / 2')
        add_den(s, 'D_pairs_observed', len(both), 'pairs with >= 1 block holding both: rows of n01_pairs.tsv')
        add_den(s, 'D_pairs_zero', possible - len(both), 'pairs never together in a block: not listed, counted here (closure: observed + zero = possible)')
        add_den(s, 'D_incidences', sum(occ.values()), 'entry x block incidences (sum of occupancies)')
        pooled[s[0]].update(blocks_E=N, entries=n_ent, pairs_possible=possible, pairs_observed=len(both), incidences=sum(occ.values()), loci_E=NL)
        top = sorted(both, key=lambda p: (-both[p], p))
        for p in top:
            a, b = p; k = both[p]; e_hg = occ[a] * occ[b] / N
            pair_rows.append(dict(haplotype=s[0], host_motif=s[1], entry_a=a, entry_b=b, state_a=ent[a]['entry_state'], state_b=ent[b]['entry_state'],
                                  blocks_both=k, blocks_a=occ[a], blocks_b=occ[b], denominator_id='D_blocks_E', denominator_blocks=N,
                                  expected_hg=fnum(e_hg), obs_over_exp=fnum(k / e_hg), jaccard=fnum(k / (occ[a] + occ[b] - k)),
                                  hg_p_upper=fnum(float(hypergeom.sf(k - 1, N, occ[a], occ[b])), 3), hg_p_lower=fnum(float(hypergeom.cdf(k, N, occ[a], occ[b])), 3),
                                  hg_scope='marginal reference: preserves the two occupancies only; block sizes not conditioned; no multiplicity correction',
                                  expected_hg_eligible_blocks=fnum(occ[a] * occ[b] / elig[s]) if elig[s] else '',
                                  loci_both=bothL[p], loci_a=occL[a], loci_b=occL[b], denominator_loci=NL, expected_hg_loci=fnum(occL[a] * occL[b] / NL),
                                  chains_both=chb[p], copy_pairs_multiplicity=cp[p], example_blocks=','.join(ex[p])))
        for p in top[:TOP]:
            a, b = p
            ua = sorted(u for u, c in U.items() if a in c and b not in c); ub = sorted(u for u, c in U.items() if b in c and a not in c)
            cex.append(dict(product='pair co-occurrence', haplotype=s[0], host_motif=s[1], object=f'{a} + {b}', statement=f'together in {both[p]} blocks',
                            counterexample=f'{a} without {b}: {len(ua)} blocks; {b} without {a}: {len(ub)} blocks', n_counter=len(ua) + len(ub), examples=','.join(ua[:2] + ub[:2])))

    # ---------------------------------------------------------------- transitions, spacing, orientation
    by_s = collections.defaultdict(list)
    for sg in segs: by_s[sg['stratum']].append(sg)
    lk_s = collections.defaultdict(list)
    for l in links: lk_s[(l['haplotype'], l['host_motif'])].append(l)
    tr_rows, gap_rows, trip_rows = [], [], []
    for s in strata:
        ls = lk_s[s]; cls = collections.Counter(l['link_class'] for l in ls); S = by_s[s]
        for name, d in (('oriented', 'consecutive copies of a chain on one known strand: the transition layer'),
                        ('excluded_mixed_orientation', 'a copy of mixed orientation on one side: no transition (decision Q06)'),
                        ('excluded_strand_switch', 'a + copy next to a - copy: orientation of the pair not defined, no transition')):
            add_den(s, 'D_links_' + name, cls[name], d)
        add_den(s, 'D_links_total', len(ls), 'pairs of consecutive copies of a chain = copies - chains (closure: oriented + excluded = total)')
        ncop = sum(sum(c.values()) for c in blk[s].values())
        add_den(s, 'D_copies', ncop, 'E copies of the stratum')
        add_den(s, 'D_copies_in_segments', sum(len(g['toks']) for g in S), 'copies in an oriented segment (closure: + mixed-orientation copies = copies)')
        add_den(s, 'D_copies_mixed_orientation', ncop - sum(len(g['toks']) for g in S), 'copies of mixed orientation: in the inventory, the pairs and the compositions; not in a transition')
        add_den(s, 'D_segments', len(S), 'oriented segments (a chain without strand change is one segment)')
        add_den(s, 'D_segments_2plus', sum(1 for g in S if len(g['toks']) >= 2), 'oriented segments with >= 2 copies: where a transition exists')
        pooled[s[0]].update(copies=ncop, links_total=len(ls), links_oriented=cls['oriented'], links_excluded=len(ls) - cls['oriented'], segments=len(S))
        ids = sorted({t for g in S for t in g['toks']}); ix = {e: i for i, e in enumerate(ids)}
        E = K.expected_transitions([np.array([ix[t] for t in g['toks']]) for g in S], len(ids)) if ids else None
        agg = collections.defaultdict(lambda: dict(n=0, gaps=[], chains=set(), blocks=set(), loci=set(), pp=0, mm=0, imm=0))
        inter = {}
        for l in ls:
            if l['link_class'] != 'oriented': continue
            a = agg[(l['from_entry'], l['to_entry'])]; a['n'] += 1; a['gaps'].append(l['gap_bp']); a['chains'].add(l['chain_id'])
            a['blocks'].add(l['run_id']); a['loci'].add(l['locus_id']); a['pp'] += l['strand_pair'] == '++'; a['mm'] += l['strand_pair'] == '--'
        outd = collections.Counter(); ind = collections.Counter(); tot = 0
        for (a, b), v in agg.items(): outd[a] += v['n']; ind[b] += v['n']; tot += v['n']
        for (a, b) in sorted(agg, key=lambda p: (-agg[p]['n'], p)):
            v = agg[(a, b)]; q = quantiles(v['gaps']); ex = E[ix[a], ix[b]]; rev = agg[(b, a)]['n'] if (b, a) in agg else 0
            tr_rows.append(dict(haplotype=s[0], host_motif=s[1], from_entry=a, to_entry=b, is_self='yes' if a == b else 'no', n_transitions=v['n'],
                                n_reverse_direction=rev if a != b else '', direction_share=fnum(v['n'] / (v['n'] + rev)) if a != b else '',
                                chains=len(v['chains']), blocks=len(v['blocks']), loci=len(v['loci']),
                                denominator_id='D_links_oriented', denominator_transitions=tot, out_of_from=outd[a], into_to=ind[b],
                                conditional_frequency=fnum(v['n'] / outd[a]), expected_multiset_permutation=fnum(ex),
                                obs_over_exp=fnum(v['n'] / ex) if ex > 0 else '', expectation_null_id='N01B_SEGMENT_MULTISET_PERM_v1 (analytic mean)',
                                gap_bp_min=q[0], gap_bp_q1=q[1], gap_bp_median=q[2], gap_bp_q3=q[3], gap_bp_max=q[4],
                                gap_bp_modal_share=fnum(collections.Counter(v['gaps']).most_common(1)[0][1] / v['n']),
                                strand_plus=v['pp'], strand_minus=v['mm']))
        nself = [(p, agg[p]['n']) for p in agg if p[0] != p[1]]
        for (a, b), n in sorted(nself, key=lambda x: (-x[1], x[0]))[:TOP]:
            rev = agg[(b, a)]['n'] if (b, a) in agg else 0
            exs = sorted(agg[(b, a)]['chains'])[:3] if rev else []
            cex.append(dict(product='directional adjacency', haplotype=s[0], host_motif=s[1], object=f'{a} -> {b}', statement=f'{n} transitions in {len(agg[(a, b)]["chains"])} chains',
                            counterexample=f'reverse {b} -> {a}: {rev}; {a} followed by another entry: {outd[a] - n}', n_counter=rev + outd[a] - n, examples=','.join(exs)))
        # gapped patterns and triplets
        gp = collections.defaultdict(lambda: [0] * (gap_k + 1)); gseg = collections.defaultdict(set)
        tc = collections.Counter(); tseg = collections.defaultdict(set); tblk = collections.defaultdict(set); tloc = collections.defaultdict(set)
        for g in S:
            t = g['toks']
            for i in range(len(t)):
                for k in range(1, gap_k + 1):
                    if i + k < len(t): gp[(t[i], t[i + k])][k] += 1; gseg[(t[i], t[i + k])].add(g['seg_id'])
                if i + 2 < len(t):
                    x = (t[i], t[i + 1], t[i + 2]); tc[x] += 1; tseg[x].add(g['seg_id']); tblk[x].add(g['run_id']); tloc[x].add(g['locus_id'])
        for (a, b) in sorted(gp, key=lambda p: (-sum(gp[p]), p)):
            v = gp[(a, b)]
            row = dict(haplotype=s[0], host_motif=s[1], from_entry=a, to_entry=b, is_self='yes' if a == b else 'no', segments=len(gseg[(a, b)]),
                       n_within_k=sum(v[1:]), k_max=gap_k)
            for k in range(1, gap_k + 1): row[f'n_at_k{k}'] = v[k]
            row['adjacent_share'] = fnum(v[1] / sum(v[1:])); gap_rows.append(row)
        add_den(s, 'D_triplet_windows', sum(max(0, len(g['toks']) - 2) for g in S), 'windows of 3 consecutive copies in oriented segments (closure: sum of the triplet counts)')
        for x in sorted(tc, key=lambda p: (-tc[p], p)):
            rev = tc.get(x[::-1], 0) if x != x[::-1] else ''
            trip_rows.append(dict(haplotype=s[0], host_motif=s[1], entry_1=x[0], entry_2=x[1], entry_3=x[2], distinct_entries=len(set(x)), n=tc[x],
                                  n_reverse_order=rev, segments=len(tseg[x]), blocks=len(tblk[x]), loci=len(tloc[x]), denominator_id='D_triplet_windows'))
        het = [x for x in tc if len(set(x)) == 3]
        for x in sorted(het, key=lambda p: (-tc[p], p))[:TOP]:
            other = [g for g in S if set(x) <= set(g['toks']) and g['seg_id'] not in tseg[x]]
            cex.append(dict(product='ordered triplet', haplotype=s[0], host_motif=s[1], object=' -> '.join(x), statement=f'{tc[x]} times in {len(tseg[x])} segments',
                            counterexample=f'segments holding the three entries without this consecutive order: {len(other)}', n_counter=len(other),
                            examples=','.join(g['chain_id'] for g in other[:3])))

    # ---------------------------------------------------------------- compositions, set signatures, subsets
    comp_out, set_out, sub_out = [], [], []
    order_of = collections.defaultdict(set)
    for g in segs: order_of[g['run_id']].add(' '.join(g['toks']))
    for s in strata:
        for grain, U in (('block', blk[s]), ('chain', chn[s])):
            byms = collections.defaultdict(list)
            for u, cnt in U.items(): byms[K.multiset_signature(cnt)].append(u)
            add_den(s, f'D_compositions_{grain}', len(byms), f'distinct multiset signatures at {grain} grain (closure: their unit counts sum to the {grain}s with E)')
            for ms in sorted(byms, key=lambda m: (-len(byms[m]), m)):
                us = sorted(byms[ms]); cnt = U[us[0]]
                row = dict(haplotype=s[0], host_motif=s[1], grain=grain, multiset_signature=ms, set_signature=K.set_signature(cnt), n_entries=len(cnt),
                           n_copies=sum(cnt.values()), units=len(us), example_units=','.join(us[:3]))
                if grain == 'block':
                    row['loci'] = len({runs[u]['locus_id'] for u in us}); row['chromosomes'] = len({runs[u]['chrom'] for u in us})
                comp_out.append(row)
        bys = collections.defaultdict(list)
        for u, cnt in blk[s].items(): bys[K.set_signature(cnt)].append(u)
        subs = collections.Counter(); occ = collections.Counter(); N = len(blk[s])
        for u, cnt in blk[s].items():
            for e in cnt: occ[e] += 1
            for t in itertools.combinations(sorted(cnt), 3): subs[t] += 1
        add_den(s, 'D_set_signatures', len(bys), 'distinct entry sets of blocks')
        add_den(s, 'D_subsets3_observed', len(subs), 'unordered 3-subsets present in >= 1 block (n01_subsets.tsv lists those in >= 2 blocks)')
        rec = 0
        for ss in sorted(bys, key=lambda m: (-len(bys[m]), m)):
            us = sorted(bys[ss]); k = ss.count(';') + 1; ms = {K.multiset_signature(blk[s][u]) for u in us}; orders = set().union(*[order_of[u] for u in us])
            set_out.append(dict(haplotype=s[0], host_motif=s[1], set_signature=ss, n_entries=k, blocks=len(us), loci=len({runs[u]['locus_id'] for u in us}),
                                chromosomes=len({runs[u]['chrom'] for u in us}), distinct_multisets=len(ms), distinct_segment_orders=len(orders), example_blocks=','.join(us[:3])))
            if k >= 2 and len(us) >= 2:
                rec += 1
                if rec <= TOP:
                    cex.append(dict(product='composition (entry set)', haplotype=s[0], host_motif=s[1], object=ss, statement=f'same entry set in {len(us)} blocks',
                                    counterexample=f'{len(ms)} different multiplicities and {len(orders)} different segment orders among them'
                                    if len(ms) > 1 or len(orders) > 1 else 'none found: one multiplicity and one order', n_counter=len(ms) - 1 + max(0, len(orders) - 1), examples=','.join(us[:3])))
        for t in sorted(subs, key=lambda p: (-subs[p], p)):
            if subs[t] < 2: break
            sub_out.append(dict(haplotype=s[0], host_motif=s[1], entry_1=t[0], entry_2=t[1], entry_3=t[2], blocks_all_three=subs[t], blocks_1=occ[t[0]], blocks_2=occ[t[1]],
                                blocks_3=occ[t[2]], denominator_id='D_blocks_E', denominator_blocks=N, expected_independent_margins=fnum(occ[t[0]] * occ[t[1]] * occ[t[2]] / N ** 2),
                                expectation_scope='descriptive: product of the three occupancies; pairwise association NOT conditioned (the conditional subset test is REVIEW_REQUIRED, N04)'))
    for s in strata:
        top1 = sorted((e for e in occ_blocks if (ent[e]['haplotype'], ent[e]['host_motif']) == s), key=lambda e: (-sum(occ_blocks[e].values()), e))[:TOP]
        for e in top1:
            one = sorted(u for u, n in occ_blocks[e].items() if n == 1)
            cex.append(dict(product='single-entry multiplicity', haplotype=s[0], host_motif=s[1], object=e, statement=f'{sum(occ_blocks[e].values())} copies in {len(occ_blocks[e])} blocks',
                            counterexample=f'blocks with one copy only: {len(one)}', n_counter=len(one), examples=','.join(one[:3])))

    # ---------------------------------------------------------------- write
    o = out_dir; h, _ = manifest_hash(inventory_paths(inv, tokens)); note = [f'stage n01_descriptors; tokens = {entry_set_label(inv, tokens)}; exact counts; input manifest {h}']
    write_tsv(f'{o}/n01_singles.tsv', singles, list(singles[0]), note)
    write_tsv(f'{o}/n01_block_composition.tsv', comp_rows, list(comp_rows[0]), note)
    write_tsv(f'{o}/n01_pairs.tsv', pair_rows, list(pair_rows[0]), note)
    write_tsv(f'{o}/n01_transition_links.tsv.gz', links, list(links[0]))
    write_tsv(f'{o}/n01_transitions.tsv', tr_rows, list(tr_rows[0]), note)
    write_tsv(f'{o}/n01_gapped.tsv', gap_rows, list(gap_rows[0]), note)
    write_tsv(f'{o}/n01_compositions.tsv', comp_out, ['haplotype', 'host_motif', 'grain', 'multiset_signature', 'set_signature', 'n_entries', 'n_copies', 'units', 'loci', 'chromosomes', 'example_units'], note)
    write_tsv(f'{o}/n01_set_signatures.tsv', set_out, list(set_out[0]), note)
    write_tsv(f'{o}/n01_triplets.tsv', trip_rows, list(trip_rows[0]), note)
    write_tsv(f'{o}/n01_subsets.tsv', sub_out, list(sub_out[0]), note)
    write_tsv(f'{o}/n01_counterexamples.tsv', cex, list(cex[0]), note)
    write_tsv(f'{o}/n01_denominators.tsv', den, list(den[0]), note)
    tot = collections.Counter(); prow = []
    for g in sorted(pooled):
        prow += [dict(scope=g, quantity=k, value=v) for k, v in sorted(pooled[g].items())]; tot.update(pooled[g])
    prow += [dict(scope='pooled (entries are per haplotype: sums, not shared ids)', quantity=k, value=v) for k, v in sorted(tot.items())]
    write_tsv(f'{o}/n01_pooled.tsv', prow, ['scope', 'quantity', 'value'], note)
    log(f'n01_descriptors: {len(singles)} entries, {len(pair_rows)} pairs, {len(tr_rows)} directed transitions, {len(trip_rows)} triplets, '
        f'{len(set_out)} entry sets, {len(cex)} counterexample rows')
    return dict(singles=singles, pairs=pair_rows, transitions=tr_rows, den=den, links=links)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('--inv', required=True); ap.add_argument('--out', required=True); ap.add_argument('--out-dir', default='')
    ap.add_argument('--token-label', default='', help='name of the copy groups, written in the outputs')
    ap.add_argument('--copy-tokens', default='', help='TSV copy_id, token_id, token_state, token_reference_bp: groups used in place of the library entries (empty token_id = copy left out)')
    ap.add_argument('--gap-k', type=int, default=4); A = ap.parse_args(); t0 = time.time()
    import net_common; net_common.TOKEN_LABEL = A.token_label
    build(A.inv, A.out_dir or os.path.join(A.out, SUB), A.gap_k, tokens=A.copy_tokens); print(f'done in {time.time() - t0:.0f} s')
