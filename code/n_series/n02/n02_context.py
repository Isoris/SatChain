"""n02_context.py (stage n02_context; 2026-12-17): N02 host and genomic context of the E elements (N02c-g). N02a / N02b (host and
compound terminal enrichment) are ANSWERED on the final data (cmc_terminal): their rows are copied, never recomputed.
READS  the canonical inventory (copies, runs, opportunity tables), the N01 tables (pairs, entry sets, called pairs when present),
       the run root READ ONLY: genome/<G>.sizes.tsv, run/cat59/59_catalogue_<G>.tsv (satellite family of the host run),
       architecture_v50/loci.tsv (architecture class of the host array), epath/module_conservation/cmc_terminal_summary.tsv,
       the TE annotation GFF of every genome (context layer only: never used to call or mask an E copy).
WRITES <out>/n_series/n02/ :
  n02_reused_terminal.tsv          N02a / N02b rows of cmc_terminal_summary.tsv (REUSED)
  n02_opportunities.tsv            host opportunities and callability per stratum (from the inventory opportunity tables)
  n02_copy_context.tsv.gz          copy: chromosome, distance to the chromosome end, host class / period / satellite family, TE context
  n02_entry_context.tsv            entry: the same aggregated + two SEPARATE redraws of its occupied blocks
        label redraw     N02C_LABEL_REDRAW_HOSTCLASS_v1: the entry's blocks redrawn among the E-bearing blocks of its stratum (exact hypergeometric)
        position redraw  N02C_POSITION_REDRAW_SLOTS_v1: redrawn among ALL blocks with a slot, probability proportional to the eligible slots
  n02_pair_context.tsv, n02_composition_context.tsv   the same context for pairs and recurrent entry sets (label redraw only)
  n02_chromosome_sharing.tsv (entry x chromosome), n02_chromosome_sharing_summary.tsv, n02_chromosome_pair_sharing.tsv (the map)
  n02_architecture_by_position.tsv, n02_complexity_by_position.tsv   descriptive (N02e, N02f): no test
  n02_te_context_summary.tsv, n02_host_family_summary.tsv, n02_checks.tsv, n02_null_contracts.json
terminal = midpoint in the first or last tenth of the chromosome (the definition of cmc_terminal).
TE source (context layer only): the JOINT TE library run (settings [paths] te_joint_library, JOINT_RUN_2026-11-28/rm_out/<G>: RepeatMasker
       with one library of the four EDTA libraries on the EDTA input genomes; names and lengths checked against the run genome), or an EDTA GFF3.
usage: python -B -P -X utf8 code/n_series/n02/n02_context.py --inv <inventory> --run <run root> --out <root> --genomes Gar Mac
           --te Gar=<te_joint_library>/JOINT_RUN_2026-11-28/rm_out/Gar Mac=<...> [--B 19999] [--seed 20261217] [--min-occ 5]"""
import argparse, collections, gzip, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [os.path.join(os.path.dirname(HERE), 'graphs')]
import numpy as np
from net_common import load_inventory, read_tsv, write_tsv, write_json, bh, fnum, quantiles, manifest_hash, inventory_paths, entry_set_label

SUB = 'n_series/n02'; TERM = 0.1; ALPHA = 0.05; SHIFT = 0.25
NULLS = {
    'N02C_LABEL_REDRAW_HOSTCLASS_v1': dict(version='1', generator='the blocks of the object redrawn without replacement, uniformly, among the E-bearing blocks of the same haplotype x host motif',
        preserves=['positions of all E-bearing blocks', 'number of blocks of the object', 'host class (haplotype x host motif)'], destroys=['which E-bearing block carries the object'],
        exchangeability_unit='E-bearing block', support='exact (hypergeometric) for the terminal count; Monte Carlo for the number of chromosomes',
        sensitivity='locus grain (locus_label_*): the same redraw over the loci of the stratum; blocks of one locus share their position, so the block-grain P is too small where an entry fills few loci'),
    'N02C_POSITION_REDRAW_SLOTS_v1': dict(version='1', generator='the blocks of the object redrawn without replacement among all blocks of the stratum with >= 1 eligible slot, probability proportional to the eligible slots',
        preserves=['host opportunity (eligible slots per block)', 'number of blocks of the object', 'host class'], destroys=['position of the object among the host opportunities'],
        exchangeability_unit='eligible slot (block weighted by its slots)', support='Monte Carlo, P = (b + 1) / (B + 1), two-sided = 2 min(tail)'),
    'REUSED_cmc_terminal': dict(version='cmc_terminal.py v5.0.2', note='N02a / N02b: compound labels permuted among (motif)n blocks inside chromosome x motif x log2 length bin, 499 permutations; not rerun')}


def _te_features(source, genome):
    """yields (chrom, [(start0, end, class), ...]) one chromosome at a time (bounded RAM). source =
      a RepeatMasker .out folder of the JOINT TE library run (settings [paths] te_joint_library: JOINT_RUN_2026-11-28/rm_out/<G>/<clean>.joint.out,
          sequence names mapped back with genomes_split/GENOME_SPLIT_MAP.tsv; class = column class/family), or
      an EDTA TEanno GFF3(.gz) (class = classification= of column 9)"""
    if os.path.isdir(source):
        mp = {}
        smap = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(source))), 'genomes_split', 'GENOME_SPLIT_MAP.tsv')
        for r in read_tsv(smap): mp[r['clean_id']] = (r['original_id'], int(r['length']))
        for fn in sorted(os.listdir(source)):
            if not fn.endswith('.out'): continue
            feats = []; ch = None
            with open(os.path.join(source, fn), encoding='utf-8', errors='replace') as fh:
                for l in fh:
                    f = l.split()
                    if len(f) < 10 or not f[0].isdigit(): continue
                    # the joint run writes the strand column only for the minus strand ('C'); a plus-strand row has no strand field
                    ch = f[4]; feats.append((int(f[5]) - 1, int(f[6]), f[10] if f[8] == 'C' else f[9]))
            if ch is not None: yield mp.get(ch, (ch, None))[0], feats
        return
    op = gzip.open if source.endswith('.gz') else open; cur = None; feats = []
    with op(source, 'rt', encoding='utf-8', errors='replace') as fh:
        for l in fh:
            if l.startswith('#'): continue
            f = l.rstrip('\n').split('\t')
            if len(f) < 9: continue
            if f[0] != cur:
                if cur is not None: yield cur, feats
                cur, feats = f[0], []
            i = f[8].find('classification='); feats.append((int(f[3]) - 1, int(f[4]), f[8][i + 15:].split(';')[0] if i >= 0 else f[2]))
    if cur is not None: yield cur, feats


def te_lookup(source, genome, queries):
    """queries = {chrom: iterable of 0-based positions}. Returns (hits {(chrom, pos): class of the innermost feature covering pos (latest start)},
    class_bp Counter (raw feature bp, nested features counted twice), n_features, {chrom: largest feature end} for the coordinate check)"""
    hits = {}; cbp = collections.Counter(); n = 0; maxend = {}
    for ch, feats in _te_features(source, genome):
        n += len(feats)
        if not feats: continue
        feats.sort(); st = np.array([x[0] for x in feats], dtype=np.int64); en = np.array([x[1] for x in feats], dtype=np.int64)
        pm = np.maximum.accumulate(en); maxend[ch] = int(en.max())
        for a, b, k in feats: cbp[k] += b - a
        for p in set(queries.get(ch, ())):
            i = int(np.searchsorted(st, p, side='right')) - 1
            while i >= 0 and pm[i] > p:
                if en[i] > p: hits[(ch, p)] = feats[i][2]; break
                i -= 1
    return hits, cbp, n, maxend


def two_sided_hg(k, N, Kt, n):
    from scipy.stats import hypergeom
    return min(1.0, 2 * min(float(hypergeom.cdf(k, N, Kt, n)), float(hypergeom.sf(k - 1, N, Kt, n))))


def hg_power(N, Kt, n, cut, shift=SHIFT):
    """(smallest attainable two-sided P, worst-case power for a terminal share shifted by +-shift where that share exists)"""
    from scipy.stats import hypergeom, binom
    ks = np.arange(n + 1); p = np.minimum(1.0, 2 * np.minimum(hypergeom.cdf(ks, N, Kt, n), hypergeom.sf(ks - 1, N, Kt, n))); p0 = Kt / N; pw = []
    for alt in (p0 + shift, p0 - shift):
        if 0 <= alt <= 1: pw.append(float(binom.pmf(ks, n, alt)[p <= cut].sum()))
    return float(p.min()), (min(pw) if pw else 0.0)


def top_share(counter):
    if not counter: return '', ''
    k, v = sorted(counter.items(), key=lambda x: (-x[1], x[0]))[0]; return k, fnum(v / sum(counter.values()))


def build(inv, run, out_dir, genomes, te_paths, B=19999, seed=20261217, min_occ=5, log=print, tokens=''):
    D = load_inventory(inv, need=('copies', 'entries', 'runs', 'opp_block', 'opp_motif'), tokens=tokens); copies = D['copies']; ent = {e['entry_id']: e for e in D['entries']}
    runs = {r['run_id']: r for r in D['runs']}; checks = []; n01 = os.path.join(os.path.dirname(out_dir), 'n01')
    size = {}; fam = {}; arch = {}
    for G in genomes:
        for l in open(f'{run}/genome/{G}.sizes.tsv', encoding='utf-8'):
            f = l.split()
            if len(f) >= 2 and f[1].isdigit(): size[f[0]] = int(f[1])
        for r in read_tsv(f'{run}/run/cat59/59_catalogue_{G}.tsv'): fam[r['run_id']] = (r['family'], r['element_class'], r['unit_class'], r['array_id'])
    ap = f'{run}/architecture_v50/loci.tsv'
    if os.path.exists(ap):
        for r in read_tsv(ap): arch[r['locus_id']] = r['class_name']
    # combined library (joint satellite monomer library): the record of the host-run family, when the family has one (context only)
    comb = {}
    cp_ = f'{run}/combined_library/COMBINED_LIBRARY.tsv'
    if os.path.exists(cp_):
        for r in read_tsv(cp_, keep=('record_id', 'genome', 'level', 'local_id')):
            if r['level'] == 'family': comb[(r['genome'], r['local_id'])] = r['record_id']
    te = {}; tebp = {}; split_len = {}
    for G in genomes:
        t0 = time.time(); src = te_paths.get(G)
        if not src: te[G] = {}; tebp[G] = collections.Counter(); checks.append(dict(check='TE context layer', genome=G, n_tested=0, n_fail=0, result='NOT_RUN', detail='no TE source given')); continue
        q = collections.defaultdict(set)
        for c in copies:
            if c['haplotype'] != G: continue
            L = size.get(c['chrom'], c['end'] + 1001)
            q[c['chrom']].update(((c['start0'] + c['end']) // 2, max(0, c['start0'] - 1000), min(L - 1, c['end'] + 1000)))
        hits, cbp, n, maxend = te_lookup(src, G, q); te[G] = hits; tebp[G] = cbp
        numc = sorted(k for k in cbp if k.isdigit())
        checks.append(dict(check='TE classes parsed (no numeric class: a shifted column of the RepeatMasker table)', genome=G, n_tested=len(cbp), n_fail=len(numc),
                           result='PASS' if not numc else 'FAIL', detail=f'{len(cbp)} classes; numeric {numc[:5]}'))
        bad = sorted(ch for ch, e in maxend.items() if ch not in size or e > size[ch])
        checks.append(dict(check='TE annotation on the coordinates of the run (every sequence known, no feature beyond the chromosome end)', genome=G, n_tested=len(maxend), n_fail=len(bad),
                           result='PASS' if maxend and not bad else 'FAIL' if bad else 'NOT_RUN', detail=f'{n} TE features from {src}; failing: {bad[:5]}'))
        if os.path.isdir(src):              # the joint run split the EDTA input genomes: lengths of the split map against the run genome
            smap = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(src))), 'genomes_split', 'GENOME_SPLIT_MAP.tsv')
            rows = [r for r in read_tsv(smap) if r['species'] == G]; badl = [r['original_id'] for r in rows if size.get(r['original_id']) != int(r['length'])]
            for r in rows: split_len[r['original_id']] = r['md5_seq_upper']
            checks.append(dict(check='genome of the joint TE run = genome of the run (sequence names and lengths of GENOME_SPLIT_MAP.tsv against genome/<G>.sizes.tsv)', genome=G, n_tested=len(rows),
                               n_fail=len(badl) if rows else 1,
                               result='PASS' if rows and not badl else 'FAIL', detail=f'source FASTA {rows[0]["source_file"] if rows else ""}; length mismatches {badl[:5]}'))
        log(f'  TE {G}: {n} features, {len(hits)} query points inside a feature, {time.time() - t0:.0f} s')
    miss = sum(1 for c in copies if c['chrom'] not in size)
    checks.append(dict(check='every copy on a chromosome with a size', genome='all', n_tested=len(copies), n_fail=miss, result='PASS' if not miss else 'FAIL', detail=''))

    def pos(ch, s, e):
        L = size[ch]; mid = (s + e) / 2; return min(s, L - e), min(mid, L - mid) / L, (mid < TERM * L or mid >= (1 - TERM) * L)

    # ---------------------------------------------------------------- reused N02a / N02b, opportunities
    reused = [dict(r, n02_part='N02a/N02b', status='REUSED (cmc_terminal, final run; not recomputed)') for r in read_tsv(f'{run}/epath/module_conservation/cmc_terminal_summary.tsv')]
    write_tsv(f'{out_dir}/n02_reused_terminal.tsv', reused, list(reused[0]))
    call = collections.Counter((c['haplotype'], c['host_motif'], c['callability']) for c in copies)
    opp = [dict(o, e_copies_callable=call[(o['haplotype'], o['host_motif'], 'callable')], e_copies_not_callable=sum(v for k, v in call.items() if k[:2] == (o['haplotype'], o['host_motif']) and k[2] != 'callable'),
                denominator_note='eligible_slots = where an E copy could be called; host_tract_bp_est = density per bp') for o in D['opp_motif']]
    write_tsv(f'{out_dir}/n02_opportunities.tsv', opp, list(opp[0]))

    # ---------------------------------------------------------------- copy context
    crow = []; e_blocks = collections.defaultdict(set); e_cop = collections.defaultdict(list)
    for c in copies:
        d, rel, term = pos(c['chrom'], c['start0'], c['end']); f = fam.get(c['SAT_run'], ('', '', '', '')); mid = (c['start0'] + c['end']) // 2; G = c['haplotype']
        H = te[G]; t_in = H.get((c['chrom'], mid), ''); t_l = H.get((c['chrom'], max(0, c['start0'] - 1000)), ''); t_r = H.get((c['chrom'], min(size[c['chrom']] - 1, c['end'] + 1000)), '')
        row = dict(copy_id=c['copy_id'], entry_id=c['entry_id'], haplotype=G, host_motif=c['host_motif'], run_id=c['run_id'], chrom=c['chrom'], start0=c['start0'], end=c['end'],
                   chrom_bp=size[c['chrom']], distance_to_chromosome_end_bp=d, relative_distance_to_end=fnum(rel), terminal_tenth='yes' if term else 'no',
                   host_repeat_class=c['host_repeat_class'], host_period_bp=c['host_period_bp'], SAT_run=c['SAT_run'], direct_run_overlap=c['direct_run_overlap'],
                   host_run_family=f[0], host_run_family_combined_record=comb.get((G, f[0]), '') if f[0] else '', host_run_element_class=f[1], host_run_unit_class=f[2], host_array=f[3] or c['SAT_array_by_run'], host_array_architecture_class=arch.get(f[3], ''),
                   te_class_at_copy=t_in or 'none', te_class_1kb_left=t_l or 'none', te_class_1kb_right=t_r or 'none', callability=c['callability'])
        crow.append(row); e_blocks[c['entry_id']].add(c['run_id']); e_cop[c['entry_id']].append(row)
    write_tsv(f'{out_dir}/n02_copy_context.tsv.gz', crow, list(crow[0]))
    nofam = sum(1 for r in crow if not r['host_run_family'])
    checks.append(dict(check='host run of every copy found in the catalogue of record', genome='all', n_tested=len(crow), n_fail=0, result='INFO', detail=f'{nofam} copies whose SAT_run has no catalogue row (family left empty, never guessed)'))

    # ---------------------------------------------------------------- block universe per stratum, redraw orders
    bpos = {}; strat_E = collections.defaultdict(list); strat_el = collections.defaultdict(list)
    for o in D['opp_block']:
        s = (o['haplotype'], o['host_motif'])
        if o['e_copies'] > 0 or o['eligibility'] == 'eligible':
            d, rel, term = pos(o['chrom'], o['start0'], o['end']); bpos[o['run_id']] = (o['chrom'], rel, term, d)
            if o['e_copies'] > 0: strat_E[s].append(o['run_id'])
            if o['eligibility'] == 'eligible': strat_el[s].append((o['run_id'], o['eligible_slots_short_interruptions']))
    has_slot = {x[0] for v in strat_el.values() for x in v}; noslot = sum(1 for s in strat_E for u in strat_E[s] if u not in has_slot)
    checks.append(dict(check='every E-bearing block is a block with an eligible slot (closure of the position-redraw universe)', genome='all', n_tested=sum(len(v) for v in strat_E.values()), n_fail=noslot,
                       result='PASS' if not noslot else 'FAIL', detail=''))
    # the block counts an object can have (entries, pairs, exact entry sets): only these columns of the cumulative table are kept (RAM)
    blk_ent = collections.defaultdict(set); need = collections.defaultdict(set); psrc = os.path.join(n01, 'n01_pairs.tsv')
    for c in copies: blk_ent[c['run_id']].add(c['entry_id'])
    for e, us in e_blocks.items(): need[(ent[e]['haplotype'], ent[e]['host_motif'])].add(len(us))
    n01_pairs = read_tsv(psrc, keep=('haplotype', 'host_motif', 'entry_a', 'entry_b', 'blocks_both')) if os.path.exists(psrc) else []
    for r in n01_pairs: need[(r['haplotype'], r['host_motif'])].add(int(r['blocks_both']))
    bysig = collections.defaultdict(list)
    for u, es in blk_ent.items():
        if len(es) >= 2: bysig[';'.join(sorted(es))].append(u)
    for v in bysig.values(): need[(runs[v[0]]['haplotype'], runs[v[0]]['host_motif'])].add(len(v))
    # loci of a stratum (sensitivity grain): span of its E-bearing blocks, terminal by the midpoint of the span
    lspan = {}
    for r in runs.values():
        k = ((r['haplotype'], r['host_motif']), r['locus_id']); x = lspan.get(k); lspan[k] = (r['chrom'], min(x[1], r['start0']) if x else r['start0'], max(x[2], r['end']) if x else r['end'])
    lterm = {k: pos(*v)[2] for k, v in lspan.items()}; NLoc = collections.Counter(k[0] for k in lterm); KLoc = collections.Counter(k[0] for k, v in lterm.items() if v)
    rng = np.random.default_rng(seed); null = {}
    for s in sorted(strat_E):
        E = strat_E[s]; chE = np.unique([bpos[u][0] for u in E], return_inverse=True)[1]; tE = np.array([bpos[u][2] for u in E])
        el = strat_el[s]; chL = np.unique([bpos[u][0] for u, _ in el], return_inverse=True)[1]; tL = np.array([bpos[u][2] for u, _ in el]); w = np.log(np.array([max(1, x[1]) for x in el], dtype=float))
        cols = np.array(sorted(need[s])); cumT = np.zeros((B, len(cols)), dtype=np.int32); firstL = np.zeros((B, chL.max() + 1), dtype=np.int32); firstE = np.zeros((B, chE.max() + 1), dtype=np.int32)
        for b in range(B):
            o = np.argsort(-(w + rng.gumbel(size=len(el)))); cumT[b] = np.cumsum(tL[o])[cols - 1]; f = np.full(chL.max() + 1, len(el)); np.minimum.at(f, chL[o], np.arange(len(el))); firstL[b] = np.sort(f)
            o = rng.permutation(len(E)); f = np.full(chE.max() + 1, len(E)); np.minimum.at(f, chE[o], np.arange(len(E))); firstE[b] = np.sort(f)
        null[s] = dict(NE=len(E), KE=int(tE.sum()), NL=len(el), slots=sum(x[1] for x in el), col={int(c): i for i, c in enumerate(cols)}, cumT=cumT, firstL=firstL, firstE=firstE,
                       exp_pos=float((np.exp(w) * tL).sum() / np.exp(w).sum()))

    def pos_power(Z, n, cut):
        """(smallest attainable two-sided Monte Carlo P, worst-case power for a terminal share shifted by +-SHIFT) of the position redraw with n blocks"""
        from scipy.stats import binom
        hist = np.bincount(Z['cumT'][:, Z['col'][n]], minlength=n + 1); lo = (np.cumsum(hist) + 1) / (B + 1); up = (np.cumsum(hist[::-1])[::-1] + 1) / (B + 1)
        p = np.minimum(1.0, 2 * np.minimum(lo, up)); pw = [float(binom.pmf(np.arange(n + 1), n, a)[p <= cut].sum()) for a in (Z['exp_pos'] + SHIFT, Z['exp_pos'] - SHIFT) if 0 <= a <= 1]
        return float(p.min()), (min(pw) if pw else 0.0)

    def redraw(s, blocks):
        """context + the two redraws of a set of blocks of stratum s"""
        Z = null[s]; n = len(blocks); t = sum(1 for u in blocks if bpos[u][2]); nch = len({bpos[u][0] for u in blocks})
        p_lab = two_sided_hg(t, Z['NE'], Z['KE'], n); x = Z['cumT'][:, Z['col'][n]]; up = (int((x >= t).sum()) + 1) / (B + 1); lo = (int((x <= t).sum()) + 1) / (B + 1)
        cl = (Z['firstE'] < n).sum(axis=1); cp = (Z['firstL'] < n).sum(axis=1)          # chromosomes reached by the first n blocks of every draw
        lo_ = {(s, runs[u]['locus_id']) for u in blocks}; tl = sum(1 for k in lo_ if lterm[k])
        return dict(blocks=n, terminal_blocks=t, terminal_share=fnum(t / n), chromosomes=nch,
                    label_expected_terminal=fnum(n * Z['KE'] / Z['NE']), label_p_two_sided_exact=fnum(p_lab), label_expected_chromosomes=fnum(float(cl.mean())),
                    label_p_chromosomes_fewer=fnum((int((cl <= nch).sum()) + 1) / (B + 1)),
                    position_expected_terminal=fnum(float(x.mean())), position_p_two_sided=fnum(min(1.0, 2 * min(up, lo))), position_expected_chromosomes=fnum(float(cp.mean())),
                    position_p_chromosomes_fewer=fnum((int((cp <= nch).sum()) + 1) / (B + 1)),
                    loci_occupied=len(lo_), terminal_loci=tl, locus_label_expected_terminal=fnum(len(lo_) * KLoc[s] / NLoc[s]), locus_label_p_two_sided_exact=fnum(two_sided_hg(tl, NLoc[s], KLoc[s], len(lo_))))

    # ---------------------------------------------------------------- entries
    erow = []; share = []; summ = []; pairshare = collections.defaultdict(collections.Counter)
    for e in sorted(ent, key=lambda x: (ent[x]['haplotype'], ent[x]['host_motif'], -len(e_cop[x]), x)):
        rows = e_cop[e]; s = (ent[e]['haplotype'], ent[e]['host_motif']); cc = collections.Counter(r['chrom'] for r in rows); bc = collections.Counter(bpos[u][0] for u in e_blocks[e])
        hc, hcs = top_share(collections.Counter(r['host_repeat_class'] for r in rows)); hf, hfs = top_share(collections.Counter(r['host_run_family'] or 'no catalogue row' for r in rows))
        tin = collections.Counter(r['te_class_at_copy'] for r in rows); tcl, tcs = top_share(collections.Counter({k: v for k, v in tin.items() if k != 'none'}))
        q = quantiles([r['distance_to_chromosome_end_bp'] for r in rows]); tc, tcsh = top_share(cc)
        row = dict(entry_id=e, haplotype=s[0], host_motif=s[1], entry_state=ent[e]['entry_state'], copies=len(rows), top_host_repeat_class=hc, top_host_repeat_class_share=hcs,
                   host_run_families=len({r['host_run_family'] for r in rows if r['host_run_family']}), top_host_run_family=hf, top_host_run_family_share=hfs,
                   copies_inside_te=sum(v for k, v in tin.items() if k != 'none'), share_inside_te=fnum(1 - tin['none'] / len(rows)), top_te_class=tcl, top_te_class_share_of_te_copies=tcs,
                   top_chromosome=tc, top_chromosome_copy_share=tcsh, distance_to_end_bp_median=q[2], distance_to_end_bp_q1=q[1], distance_to_end_bp_q3=q[3],
                   terminal_copy_share=fnum(sum(1 for r in rows if r['terminal_tenth'] == 'yes') / len(rows)),
                   stratum_blocks_with_E=null[s]['NE'], stratum_blocks_eligible=null[s]['NL'], stratum_eligible_slots=null[s]['slots'],
                   stratum_terminal_share_E_blocks=fnum(null[s]['KE'] / null[s]['NE']), stratum_terminal_share_slots=fnum(null[s]['exp_pos']))
        row.update(redraw(s, sorted(e_blocks[e])))
        row['eligibility'] = 'ELIGIBLE' if ent[e]['entry_state'] == 'element' and row['blocks'] >= min_occ else f'INELIGIBLE: not above chance or fewer than {min_occ} blocks'
        erow.append(row)
        for ch in sorted(cc): share.append(dict(entry_id=e, haplotype=s[0], host_motif=s[1], chrom=ch, copies=cc[ch], blocks=bc[ch], copy_share=fnum(cc[ch] / len(rows))))
        cls = ('chromosome-specific (all copies on one chromosome, >= 10 copies)' if len(cc) == 1 and len(rows) >= 10 else 'one chromosome, below the 10-copy floor (not assessed)' if len(cc) == 1
               else 'shared (2-5 chromosomes)' if len(cc) <= 5 else 'shared (6 or more chromosomes)')
        summ.append(dict(entry_id=e, haplotype=s[0], host_motif=s[1], entry_state=ent[e]['entry_state'], copies=len(rows), chromosomes=len(cc), sharing_class=cls,
                         label_expected_chromosomes=row['label_expected_chromosomes'], label_p_chromosomes_fewer=row['label_p_chromosomes_fewer'] if row['eligibility'] == 'ELIGIBLE' else ''))
        for a in cc:
            for b in cc:
                if a <= b: pairshare[s[0]][(a, b)] += 1
    for G in genomes:                                   # one family per haplotype and null; BH; power state
        fam_rows = [r for r in erow if r['haplotype'] == G and r['eligibility'] == 'ELIGIBLE']
        for key, pre in (('label_p_two_sided_exact', 'label'), ('position_p_two_sided', 'position'), ('locus_label_p_two_sided_exact', 'locus_label')):
            ps = [float(r[key]) for r in fam_rows]; qs = bh(ps); called = [p for p, q in zip(ps, qs) if q <= ALPHA]; cut = max(called) if called else (ALPHA / len(ps) if ps else ALPHA)
            for r, q in zip(fam_rows, qs):
                s = (r['haplotype'], r['host_motif']); Z = null[s]
                mp, pw = (hg_power(Z['NE'], Z['KE'], r['blocks'], cut) if pre == 'label' else pos_power(Z, r['blocks'], cut) if pre == 'position' else hg_power(NLoc[s], KLoc[s], r['loci_occupied'], cut))
                r[f'{pre}_q'] = fnum(q); r[f'{pre}_min_attainable_p'] = fnum(mp); r[f'{pre}_power_shift_0_25'] = fnum(pw)
                r[f'{pre}_call'] = ('terminal share differs (called)' if q <= ALPHA else 'insufficient power (the smallest attainable P is above the cut)' if mp > cut
                                    else 'not called, power >= 0.8 for the declared effect' if pw >= 0.8 else 'insufficient power')
    ecols = list(erow[0]) + [c for c in (f'{x}_{y}' for x in ('label', 'position', 'locus_label') for y in ('q', 'call', 'min_attainable_p', 'power_shift_0_25')) if c not in erow[0]]
    h, _ = manifest_hash(inventory_paths(inv, tokens)); note = [f'stage n02_context; tokens = {entry_set_label(inv, tokens)}; input manifest {h}; B {B}; seed {seed}; terminal = midpoint in the first or last {TERM} of the chromosome; families: eligible entries of one haplotype, per null']
    write_tsv(f'{out_dir}/n02_entry_context.tsv', erow, ecols, note)
    write_tsv(f'{out_dir}/n02_chromosome_sharing.tsv', share, list(share[0]), note)
    write_tsv(f'{out_dir}/n02_chromosome_sharing_summary.tsv', summ, list(summ[0]), note + ['chromosome-specific = all copies on one chromosome and >= 10 copies (project definition of 3 Dec)'])
    ps_rows = [dict(haplotype=G, chrom_a=a, chrom_b=b, entries_on_both=n, kind='entries on this chromosome' if a == b else 'entries shared by the two chromosomes') for G in sorted(pairshare) for (a, b), n in sorted(pairshare[G].items())]
    write_tsv(f'{out_dir}/n02_chromosome_pair_sharing.tsv', ps_rows, list(ps_rows[0]), note)

    # ---------------------------------------------------------------- pairs and compositions (label redraw only; own families)
    b_te = collections.defaultdict(collections.Counter); b_fam = collections.defaultdict(collections.Counter)
    for r in crow: b_te[r['run_id']][r['te_class_at_copy']] += 1; b_fam[r['run_id']][r['host_run_family'] or 'no catalogue row'] += 1

    def obj_context(s, blocks):
        f = collections.Counter(); t = collections.Counter()
        for u in blocks: f.update(b_fam[u]); t.update(b_te[u])
        hf, hfs = top_share(f); tcl, _ = top_share(collections.Counter({k: v for k, v in t.items() if k != 'none'})); d = redraw(s, blocks)
        return dict(d, loci=len({runs[u]['locus_id'] for u in blocks}), top_host_run_family=hf, top_host_run_family_share=hfs, share_copies_inside_te=fnum(1 - t['none'] / sum(t.values())), top_te_class=tcl,
                    median_distance_to_end_bp=quantiles([bpos[u][3] for u in blocks])[2], host_block_classes=';'.join(f'{k}:{v}' for k, v in collections.Counter(runs[u]['block_class'] for u in blocks).most_common(3)))

    def finish(rows, path, what):
        for G in genomes:
            fr = [r for r in rows if r['haplotype'] == G and r['blocks'] >= min_occ]
            for key, pre in (('label_p_two_sided_exact', 'label'), ('locus_label_p_two_sided_exact', 'locus_label')):
                ps = [float(r[key]) for r in fr]; qs = bh(ps); called = [p for p, q in zip(ps, qs) if q <= ALPHA]; cut = max(called) if called else (ALPHA / len(ps) if ps else ALPHA)
                for r, q in zip(fr, qs):
                    s = (r['haplotype'], r['host_motif']); Z = null[s]; mp, pw = hg_power(Z['NE'], Z['KE'], r['blocks'], cut) if pre == 'label' else hg_power(NLoc[s], KLoc[s], r['loci_occupied'], cut)
                    r[f'{pre}_q'] = fnum(q); r[f'{pre}_power_shift_0_25'] = fnum(pw)
                    r[f'{pre}_call'] = 'terminal share differs (called)' if q <= ALPHA else 'not called, power >= 0.8 for the declared effect' if pw >= 0.8 and mp <= cut else 'insufficient power'
        for r in rows:
            if 'label_call' not in r: r['label_call'] = r['locus_label_call'] = f'INELIGIBLE: fewer than {min_occ} blocks'
        if rows: write_tsv(path, rows, [c for c in rows[0] if not c.endswith(('_q', '_call', '_power_shift_0_25')) or c == 'n01_association_call'] + [f'{x}_{y}' for x in ('label', 'locus_label') for y in ('q', 'power_shift_0_25', 'call')], note + [what])
        return rows

    prow = []; src = 'n01_pairs.tsv (pairs together in >= 5 blocks)'; called = {}
    cp = os.path.join(n01, 'inference', 'n01_pair_association_called.tsv')
    if os.path.exists(cp): called = {(r['entry_a'], r['entry_b']): r['call'] for r in read_tsv(cp)}
    for r in n01_pairs:
        k = (r['entry_a'], r['entry_b'])
        if int(r['blocks_both']) < min_occ and k not in called: continue
        s = (r['haplotype'], r['host_motif']); bl = sorted(u for u in e_blocks[r['entry_a']] if r['entry_b'] in blk_ent[u])
        prow.append(dict(haplotype=s[0], host_motif=s[1], entry_a=k[0], entry_b=k[1], n01_association_call=called.get(k, 'not called or not in the family'), **obj_context(s, bl)))
    finish(prow, f'{out_dir}/n02_pair_context.tsv', f'pairs from {src} and the called pairs of n01_inference; context of the blocks holding BOTH entries')
    srow = []
    for sig in sorted(bysig, key=lambda x: (-len(bysig[x]), x)):
        bl = sorted(bysig[sig])
        if len(bl) < 3: break
        s = (runs[bl[0]]['haplotype'], runs[bl[0]]['host_motif']); srow.append(dict(haplotype=s[0], host_motif=s[1], set_signature=sig, n_entries=sig.count(';') + 1, **obj_context(s, bl)))
    finish(srow, f'{out_dir}/n02_composition_context.tsv', 'entry sets of >= 2 entries found in >= 3 blocks; context of the blocks with exactly this set')

    # ---------------------------------------------------------------- descriptive: architecture and complexity by position, TE, host family
    arow = []; krow = []; bins = [0, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5001]
    agg = collections.defaultdict(lambda: [0, 0]); comp = collections.defaultdict(list)
    for u, r in runs.items():
        rel, term = bpos[u][1], bpos[u][2]; a = agg[(r['haplotype'], r['host_motif'], r['block_class'])]; a[0] += 1; a[1] += term
        b = next(i for i in range(len(bins) - 1) if bins[i] <= rel < bins[i + 1]); comp[(r['haplotype'], b)].append((r['entries'], r['e_copies']))
    for (G, m, bc), (n, t) in sorted(agg.items()):
        arow.append(dict(haplotype=G, host_motif=m, block_class=bc, blocks=n, terminal_blocks=t, terminal_share=fnum(t / n), stratum_terminal_share_E_blocks=fnum(null[(G, m)]['KE'] / null[(G, m)]['NE']), test='none (descriptive, N02e)'))
    for (G, b), v in sorted(comp.items()):
        ne = [x[0] for x in v]; krow.append(dict(haplotype=G, relative_distance_to_end_bin=f'{bins[b]}-{min(0.5, bins[b + 1])}', blocks=len(v), entries_per_block_mean=fnum(sum(ne) / len(ne)), entries_per_block_median=quantiles(ne)[2],
                                                  share_blocks_2plus_entries=fnum(sum(1 for x in ne if x >= 2) / len(ne)), share_blocks_4plus_entries=fnum(sum(1 for x in ne if x >= 4) / len(ne)),
                                                  copies_per_block_mean=fnum(sum(x[1] for x in v) / len(v)), test='none (descriptive, N02f; host motif not conditioned)'))
    write_tsv(f'{out_dir}/n02_architecture_by_position.tsv', arow, list(arow[0]), note); write_tsv(f'{out_dir}/n02_complexity_by_position.tsv', krow, list(krow[0]), note)
    tsum = collections.Counter(); fsum = collections.defaultdict(lambda: [0, set(), set()]); tot = collections.Counter(r['haplotype'] for r in crow)
    for r in crow:
        tsum[(r['haplotype'], r['te_class_at_copy'])] += 1; x = fsum[(r['haplotype'], r['host_run_family'] or 'no catalogue row', r['host_run_element_class'], r['host_run_unit_class'])]; x[0] += 1; x[1].add(r['entry_id']); x[2].add(r['run_id'])
    gsz = collections.Counter(); chrom_of = {}
    for c in copies: chrom_of[c['chrom']] = c['haplotype']
    for ch, G in chrom_of.items(): gsz[G] += size[ch]
    trow = [dict(haplotype=G, te_class=k, e_copies=n, share_of_e_copies=fnum(n / tot[G]), denominator_e_copies=tot[G], te_annotated_bp_raw=tebp[G].get(k, '') if k != 'none' else '',
                 te_bp_share_of_chromosomes_with_E_raw=fnum(tebp[G][k] / gsz[G]) if k in tebp[G] else '', te_source=te_paths.get(G, ''),
                 note='context only (never used to call or mask a copy); raw feature bp (overlapping features counted twice); no enrichment claim')
            for (G, k), n in sorted(tsum.items(), key=lambda x: (x[0][0], -x[1]))]
    write_tsv(f'{out_dir}/n02_te_context_summary.tsv', trow, list(trow[0]), note)
    frow = [dict(haplotype=k[0], host_run_family=k[1], element_class=k[2], unit_class=k[3], e_copies=v[0], entries=len(v[1]), blocks=len(v[2]), share_of_e_copies=fnum(v[0] / tot[k[0]])) for k, v in sorted(fsum.items(), key=lambda x: (x[0][0], -x[1][0]))]
    write_tsv(f'{out_dir}/n02_host_family_summary.tsv', frow, list(frow[0]), note)
    write_tsv(f'{out_dir}/n02_checks.tsv', checks, ['check', 'genome', 'n_tested', 'n_fail', 'result', 'detail'])
    write_json(f'{out_dir}/n02_null_contracts.json', dict(nulls=NULLS, alpha=ALPHA, B=B, seed=seed, min_occ=min_occ, terminal_fraction=TERM, declared_effect=f'terminal share shifted by {SHIFT}', input_manifest_hash=h, entry_set=entry_set_label(inv, tokens), te_annotation=te_paths))
    log(f'n02_context: {len(crow)} copies, {len(erow)} entries, {len(prow)} pairs, {len(srow)} entry sets; checks ' + ', '.join(f"{c['result']}" for c in checks))
    return 1 if any(c['result'] == 'FAIL' for c in checks) else 0


if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('--inv', required=True); ap.add_argument('--run', required=True); ap.add_argument('--out', required=True); ap.add_argument('--out-dir', default='')
    ap.add_argument('--genomes', nargs='+', default=['Gar', 'Mac']); ap.add_argument('--te', nargs='*', default=[]); ap.add_argument('--B', type=int, default=19999); ap.add_argument('--seed', type=int, default=20261217)
    ap.add_argument('--token-label', default='', help='name of the copy groups, written in the outputs')
    ap.add_argument('--copy-tokens', default='', help='TSV copy_id, token_id, token_state, token_reference_bp: groups used in place of the library entries (empty token_id = copy left out)')
    ap.add_argument('--min-occ', type=int, default=5); A = ap.parse_args(); t0 = time.time()
    import net_common; net_common.TOKEN_LABEL = A.token_label
    rc = build(A.inv, A.run.replace('\\', '/'), A.out_dir or os.path.join(A.out, SUB), A.genomes, dict(x.split('=', 1) for x in A.te), A.B, A.seed, A.min_occ, log=lambda *a: print(*a, flush=True), tokens=A.copy_tokens)
    print(f'done in {time.time() - t0:.0f} s'); sys.exit(rc)
