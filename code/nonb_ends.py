#!/usr/bin/env python3
"""nonb_ends.py (SatChain v5.0, lane F6, NEW 2026-11-30; spec section 5): are predicted non-B motifs of E elements and modules
distributed differently near chromosome ends than inside the chromosomes?
CLAIM TIER: SPATIAL ASSOCIATION of PREDICTED sequence motifs with chromosome position. It is NOT evidence of a formed structure,
of chromosome-end 3D organisation, of a cause or of a function; the wording of every output is "associated with position".

1  EVERY analysed genomic copy (not only the representatives) is linked to its chromosome position: distance to the nearest ASSEMBLY
   end and, where the chain holds a VALIDATED telomere boundary, the distance to it (nonb_compose.load_telomeres: the table format is
   proposed by this lane; the chain has no such table yet). Labels (nonb_compose.position_meta):
     end_proximal                    midpoint in the first / last fraction of a placed chromosome whose end has a validated boundary
     end_proximal_end_not_validated  the same, the end has no validated boundary: never a confident terminal label
     internal | excluded_unplaced_scaffold | excluded_unknown_end (assembly gap within end_gap_bp of that end)
   THE PRIMARY COMPARISON USES ONLY ENDS WITH A VALIDATED TELOMERE BOUNDARY (round F6b; on fClaHyb v1.0.2: 46 of 110 ends, Gar 22 of 56,
   Mac 24 of 54; the other 64 assembly ends carry no telomere and are not confident chromosome ends). Units near an end without a
   validated boundary are left out of it (n_units_excluded). One SENSITIVITY run on ALL ASSEMBLY ENDS is written beside it, labelled in
   label_basis, primary fraction and statistic only, never in a test family and never a call (setting end_assembly_end_sensitivity).
   WITHOUT A VALIDATED BOUNDARY TABLE THE PRIMARY COMPARISON IS NOT RUN: the copy table is written, the test row is NOT_TESTED and the
   stage says so; --allow-assembly-ends then still writes the labelled sensitivity rows.
2  TELOMERIC REPEAT scores as G4 and STR under every G rule: the primary statistic leaves out every candidate that overlaps telomeric
   repeat (its own telomeric tract, or a telomeric array of the chain's table: config key telomere_arrays / --telomere-arrays); the
   unmasked statistic is a second row, never the call.
2b THE TEST FAMILY (round F6b; written in the table header): one test per PRIMARY track (nonb_common.family_tracks) that PASSES its
   fixture control cells, per scope. Left out of the family and reported descriptively (counted P, no q, no call): a track whose rule
   fails its chance control or whose cells were not run; a duplicate (the C-rich reading of the G4Hunter intervals); a nested threshold
   of one score (G4Hunter 1.5 beside the primary 1.2); subsets and variants of another track (cruciform, triplex, unsplit G runs);
   the slipped-strand class is not compared at all. The matched-window rows are descriptive: no multiplicity control, never a call.
3  UNIT OF REPLICATION = the locus (one compound block) x E family: the density of a track among the analysed bp of that family in
   that locus. Copies of one array are never replicates. Tests: within each E family, and over all families with labels permuted
   inside families (hierarchical grouping); slipped-strand tracks are not compared (saturation at array scale).
4  CONTROLS, in the manner of the surveyed studies:
     label permutation inside strata      strata = family x chromosome where that leaves >= 1000 arrangements, else family (written per row)
     dinucleotide-preserving shuffles     statistic excess_over_dinucleotide_shuffle = density - mean density of the shuffled analysed
                                          sequences (Kasinathan and Henikoff 2018: composition-matched background); controls GC and dinucleotides
     same-size matched windows            per end-proximal unit, up to end_matched_windows windows of its size from the internal part of the
                                          same chromosome, GC within end_gc_tolerance where feasible (Smeds et al. 2025: 100 windows,
                                          0.025-0.975 quantiles) -> nonB_chromosome_end_matched_windows.tsv
   Balance of the two sides (GC, analysed bp, copies per unit) is written beside every test: what could not be matched is visible.
5  P = the COUNTED permutation P, (1 + draws at least as extreme) / (1 + draws), at most 499 draws; no tail is fitted. The resolution
   table (number of tests m, smallest P, what BH can certify) is written BEFORE the draws: nonB_chromosome_end_resolution.tsv.
   A call (q_BH <= 0.05, family tests only) is SUPPORTED_PROVISIONAL at most; no call = UNRESOLVED (the test has no validated power), never "no difference".

Outputs (<nonb>): nonB_chromosome_position_copies.tsv, nonB_chromosome_end_resolution.tsv, nonB_chromosome_end_association.tsv,
nonB_chromosome_end_matched_windows.tsv.
usage: nonb_ends.py [--genomes ...] [--nonb DIR] [--telomeres TSV] [--telomere-arrays TSV] [--fasta G=FA] [--gaps G=BED] [--allow-assembly-ends] [--no-shuffles] [--no-windows] [--matched-windows N]"""
import argparse, collections, hashlib, math, os, random, statistics, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import layers_common as LC, checkpoint as CK, nonb_common as NB, nonb_detect as D, nonb_scan as NS, nonb_compose as NC

CLAIM = 'claim tier: SPATIAL ASSOCIATION of predicted sequence motifs with chromosome position (predicted, not confirmed; no formed structure, no chromosome-end 3D organisation, no cause and no function is claimed)'
Q = 0.05; MIN_ARRANGEMENTS = 1000; SHUFFLE_MAX_INTERVALS = 10; MATCHED_MAX_UNITS = 200      # PROPOSAL constants of this stage (cost limits: see the receipt)
POS_COLS = ['occurrence_id', 'genome', 'species', 'chrom', 'start0', 'end', 'entity_type', 'entity_id', 'family_id', 'block', 'source_tiers', 'position_label', 'label_basis'] + NC.META + ['telomeric_repeat_candidate_bp', 'caption']
AS_COLS = ['genome', 'species', 'scope', 'family_id', 'structure_class', 'track', 'statistic', 'end_fraction', 'label_basis', 'unit', 'n_units_end_proximal', 'n_units_internal', 'n_units_excluded', 'n_copies_end_proximal', 'n_copies_internal',
           'median_end_proximal', 'q25_end_proximal', 'q75_end_proximal', 'median_internal', 'q25_internal', 'q75_internal', 'mean_end_proximal', 'mean_internal', 'difference_of_means', 'cliffs_delta', 'null_used', 'strata', 'arrangements',
           'permutations', 'P_empirical_two_sided', 'P_floor', 'q_BH', 'bh_family', 'family_membership', 'call', 'status', 'status_reason', 'balance_GC_end_vs_internal', 'balance_analysed_bp_end_vs_internal', 'balance_copies_per_unit_end_vs_internal', 'matching_achieved',
           'parameter_set', 'tool', 'tool_version', 'method_validation', 'reference_check', 'class_caveat', 'wording', 'caption']
MW_COLS = ['genome', 'chrom', 'block', 'family_id', 'track', 'method_validation', 'window_bp', 'unit_density', 'n_windows', 'n_windows_GC_matched', 'window_density_q025', 'window_density_median', 'window_density_q975', 'unit_against_windows', 'status', 'status_reason', 'caption']


def q(v, f):
    if not v: return ''
    s = sorted(v); i = f * (len(s) - 1); lo = int(math.floor(i)); hi = min(lo + 1, len(s) - 1); return s[lo] + (s[hi] - s[lo]) * (i - lo)


def cliffs(a, b):
    if not a or not b: return None
    return sum((x > y) - (x < y) for x in a for y in b) / (len(a) * len(b))


def arrangements(strata):
    n = 1
    for k, m in strata: n *= math.comb(m, k)
    return n


def perm_test(units, key, strata_of, n_perm, rng):
    """units = [dict(label 1 = end-proximal / 0 = internal, value[key], ...)]. Statistic = difference of means; labels permuted inside the
    strata. -> (difference, counted two-sided P, draws, number of arrangements)"""
    by = collections.defaultdict(list)
    for u in units: by[strata_of(u)].append(u)
    lab = [u['label'] for u in units]; val = [u[key] for u in units]; n1 = sum(lab); n0 = len(lab) - n1
    def diff(l):
        a = sum(v for v, x in zip(val, l) if x); return a / n1 - (sum(val) - a) / n0
    obs = diff(lab); idx = {id(u): i for i, u in enumerate(units)}; groups = [([idx[id(u)] for u in g], sum(u['label'] for u in g)) for g in by.values()]; hits = 0
    for _ in range(n_perm):
        l = [0] * len(units)
        for ids, k in groups:
            for i in rng.sample(ids, k): l[i] = 1
        if abs(diff(l)) >= abs(obs) - 1e-12: hits += 1
    return obs, (1 + hits) / (1 + n_perm), n_perm, arrangements([(k, len(ids)) for ids, k in groups])


def bh(ps):
    m = len(ps); order = sorted(range(m), key=lambda i: ps[i]); out = [1.0] * m; prev = 1.0
    for r in range(m - 1, -1, -1):
        i = order[r]; prev = min(prev, ps[i] * m / (r + 1)); out[i] = prev
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); NS.genome_args(ap)
    for k in ('nonb', 'telomeres', 'telomere-arrays'): ap.add_argument('--' + k, default='')
    ap.add_argument('--allow-assembly-ends', action='store_true', help='write the labelled sensitivity rows on all assembly ends also when no validated telomere boundary table exists')
    ap.add_argument('--no-shuffles', action='store_true'); ap.add_argument('--no-windows', action='store_true'); ap.add_argument('--n-perm', type=int, default=0); ap.add_argument('--matched-windows', type=int, default=0)
    a = ap.parse_args(); import sc5
    R = sc5.run_root() if not a.nonb else ''; OUT = a.nonb or f'{R}/epath/nonb'; t0 = time.time(); p = NB.params(); B = min(499, a.n_perm or int(p['end_permutations'])); fracs = [float(x) for x in p['end_fractions']]
    if not os.path.exists(os.path.join(OUT, 'nonB_analysed_intervals.tsv')): sys.exit(f'!! nonb_ends: {OUT}/nonB_analysed_intervals.tsv is absent (stage nonb_scan): nothing is compared and no table is written.')
    GEN, gens, spp = NS.open_genomes(a); S = NS.Scanner(os.path.join(OUT, '_cache'), p, False, NS.load_validation(OUT)); tracks = [t for t in S.impl if S.T[t]['kind'] == 'interval' and S.T[t]['structure_class'] != 'slipped_strand']
    prim, left_out = NB.family_tracks(p); FAM = [t for t in prim if S.mv(t) == 'VALIDATED']
    why_out = {t: (left_out[t] if t in left_out else f'{NB.FAILS_TEXT} (fixture control cells FAILED_VALIDATION)' if S.mv(t) == 'FAILED_VALIDATION' else 'control cells of the track not run (PROVISIONAL)') for t in tracks if t not in FAM}
    POS = []; TESTS = []; MW = []; RES = []; notes = []; pending = []; W = a.matched_windows or int(p['end_matched_windows'])
    for G in GEN:
        gen = gens[G]; telo = NC.load_telomeres(a.telomeres or (sc5.g(G, 'telomere_boundaries', None) if not a.fasta else ''), G); Lr = NC.Layer(G, OUT)
        have_telo = any(isinstance(v, tuple) and v[1] == 'validated' for v in telo.values()); nval = sum(1 for v in telo.values() if isinstance(v, tuple) and v[1] == 'validated')
        tarr = LC.Index()
        for r in LC.rd(getattr(a, 'telomere_arrays') or (sc5.g(G, 'telomere_arrays', None) if not a.fasta else '') or ''):
            if r.get('genome', G) == G: tarr.add(r['chrom'], int(r['start0']), int(r['end']))
        tarr.finish(); telomeric = lambda c_, x: int(x['telomeric_repeat_overlap_bp'] or 0) > 0 or bool(tarr.q(c_, x['start0'], x['end']))
        BASIS_P = f'ends with a validated telomere boundary only ({nval} ends of this genome)'; BASIS_S = 'SENSITIVITY: ALL ASSEMBLY ENDS, with or without a validated telomere boundary (never a call)'
        # ---- 1 every analysed copy with its position
        occ = collections.OrderedDict()
        for c, v in Lr.ai.items():
            for r in v:
                if not r['occurrence_id'] or r['view'].startswith(('junction_window', 'copy_with_flanks')): continue
                o = occ.setdefault(r['occurrence_id'], dict(r, tiers=set())); o['tiers'].add(r['source_tier'])
        for oid, o in occ.items():
            m = NC.position_meta(gen, o['chrom'], o['start0'], o['end'], telo, p, fracs[0]); o['meta'] = m
            tb = NB.union_bp([(max(x['start0'], o['start0']), min(x['end'], o['end'])) for x in Lr.within(Lr.cand, o['chrom'], o['start0'], o['end']) if telomeric(o['chrom'], x)])
            POS.append(dict(occurrence_id=oid, genome=G, species=spp[G], chrom=o['chrom'], start0=o['start0'], end=o['end'], entity_type=o['entity_type'], entity_id=o['entity_id'], family_id=o['family_id'], block=o['block'], source_tiers='+'.join(sorted(o['tiers'])),
                            position_label=m['label'], label_basis=f'end fraction {fracs[0]:g}; ' + (f'validated telomere boundaries on record for {nval} ends' if have_telo else 'no validated telomere boundary on record'), telomeric_repeat_candidate_bp=tb, caption=NB.CAPTION, **{k: m[k] for k in NC.META}))
        if not have_telo:
            msg = f'{G}: no validated telomere boundary table (config key telomere_boundaries or --telomeres): the primary end-proximal versus internal comparison is NOT RUN; {len(occ)} analysed copies are linked to their assembly position only'
            print('!! nonb_ends: ' + msg, flush=True); notes.append(msg)
            TESTS.append(dict(genome=G, species=spp[G], scope='all', track='ALL', structure_class='ALL', label_basis='none', status='NOT_TESTED', status_reason='no validated telomere boundary table: the primary comparison is not run (never on unvalidated ends)', caption=NB.CAPTION, parameter_set=S.ps, call='not_tested'))
        runs = ([(BASIS_P, f_, False) for f_ in fracs] if have_telo else []) + ([(BASIS_S, fracs[0], True)] if (have_telo and p['end_assembly_end_sensitivity']) or a.allow_assembly_ends else [])
        # ---- 3 units: locus (block) x E family, E elements; density per track among the analysed bp of the family in the locus
        for basis, frac, sens in runs:
            U = collections.OrderedDict()
            for oid, o in occ.items():
                if o['entity_type'] != 'E_element': continue
                u = U.setdefault((o['chrom'], str(o['block']), o['family_id']), dict(chrom=o['chrom'], block=str(o['block']), family=o['family_id'], iv=[], n=0)); u['iv'].append((o['start0'], o['end'])); u['n'] += 1
            units = []; nexc = collections.Counter()
            for (c, b, f), u in U.items():
                s = min(x[0] for x in u['iv']); e = max(x[1] for x in u['iv']); m = NC.position_meta(gen, c, s, e, telo, p, frac); lab = m['label']
                if sens and lab == 'end_proximal_end_not_validated': lab = 'end_proximal'
                if lab not in ('end_proximal', 'internal'): nexc[f] += 1; continue      # primary: an end without a validated boundary, an unknown (gap) end and an unplaced scaffold are left out
                an = NB.merge_iv(u['iv']); abp = sum(y - x for x, y in an); cs = [x for x in Lr.within(Lr.cand, c, s, e) if x['family_id'] == f and x['entity_type'] == 'E_element' and not x['view'].startswith(('junction_window', 'copy_with_flanks'))]
                d = dict(u, label=int(lab == 'end_proximal'), abp=abp, span=(s, e), seqs=[gen.get(c, x, y) for x, y in an])
                d['gc'] = NB.gc_fraction(''.join(d['seqs']))
                for t in tracks:
                    seen = {(x['start0'], x['end'], x['strand']): telomeric(c, x) for x in cs if x['track'] == t}
                    d[('all', t)] = NB.union_bp([(max(k[0], s), min(k[1], e)) for k in seen]) / abp if abp else 0.0
                    d[('masked', t)] = NB.union_bp([(max(k[0], s), min(k[1], e)) for k, tl in seen.items() if not tl]) / abp if abp else 0.0
                units.append(d)
            # ---- 4b dinucleotide-preserving shuffles of the analysed sequences (primary run, primary fraction only)
            first = frac == fracs[0] and not sens; do_sh = not a.no_shuffles and first
            if do_sh:
                K = int(p['end_shuffles'])
                for d in units:
                    rng = random.Random(CK.seed_of(f"{G}|{d['chrom']}|{d['block']}|{d['family']}", 1)); seqs = sorted(d['seqs'], key=lambda s_: hashlib.sha1(s_.encode()).hexdigest())[:SHUFFLE_MAX_INTERVALS]; tot = collections.Counter(); bp = 0
                    for s_ in seqs:
                        for _ in range(K):
                            r = S.scan(NB.dinuc_shuffle(s_, rng)); bp += len(s_)
                            for t, cl in D.by_track(r).items(): tot[t] += NB.union_bp([(c_['s'], c_['e']) for c_ in cl if not c_['tb']])
                    for t in tracks: d[('excess', t)] = d[('masked', t)] - (tot[t] / bp if bp else 0.0)
            stats = [('telomeric_repeat_masked_density', 'masked', True)] + ([] if sens else [('density_all_candidates', 'all', False)]) + ([('excess_over_dinucleotide_shuffle', 'excess', False)] if do_sh else [])
            fams = sorted({u['family'] for u in units}); scopes = [('within_E_family', f, [u for u in units if u['family'] == f]) for f in fams] + [('all_E_families_labels_permuted_within_family', 'ALL', units)]
            for scope, f, us in scopes:
                e_ = [u for u in us if u['label']]; i_ = [u for u in us if not u['label']]; ok = len(e_) >= p['end_min_units'] and len(i_) >= p['end_min_units']
                chrom_strata = lambda u: (u['family'], u['chrom']); fam_strata = lambda u: u['family']; by = collections.Counter((chrom_strata(u), u['label']) for u in us)
                arr_c = arrangements([(by[(k, 1)], by[(k, 1)] + by[(k, 0)]) for k in {chrom_strata(u) for u in us}]); use_c = arr_c >= MIN_ARRANGEMENTS; sf = chrom_strata if use_c else fam_strata
                bal = lambda key: f'{statistics.median([u[key] for u in e_]):.3f} vs {statistics.median([u[key] for u in i_]):.3f}' if e_ and i_ else ''
                for t in tracks:
                    T = S.T[t]
                    for sname, skey, primary in stats:
                        infam = primary and first and t in FAM
                        member = ('in the family' if infam else 'not in the family: ' + ('sensitivity run on all assembly ends' if sens else why_out[t] if t in why_out else 'sensitivity fraction' if primary else 'sensitivity statistic'))
                        row = dict(genome=G, species=spp[G], scope=scope, family_id=f, structure_class=T['structure_class'], track=t, statistic=sname, end_fraction=frac, label_basis=basis, unit='locus (compound block) x E family; copies are not replicates',
                                   n_units_end_proximal=len(e_), n_units_internal=len(i_), n_units_excluded=sum(nexc.values()) if f == 'ALL' else nexc[f], n_copies_end_proximal=sum(u['n'] for u in e_), n_copies_internal=sum(u['n'] for u in i_),
                                   parameter_set=S.ps, tool=NB.TOOL, tool_version=NB.TOOL_VERSION, method_validation=S.mv(t), reference_check=S.ref(t), class_caveat=T['class_caveat'], caption=NB.CAPTION, family_membership=member,
                                   balance_GC_end_vs_internal=bal('gc'), balance_analysed_bp_end_vs_internal=bal('abp'), balance_copies_per_unit_end_vs_internal=bal('n'),
                                   matching_achieved=('family and chromosome (strata of the permutation)' if use_c else f'family only (family x chromosome leaves {arr_c} arrangements, fewer than {MIN_ARRANGEMENTS})') + '; GC, length and copies per unit: not matched, shown in the balance columns; composition: statistic excess_over_dinucleotide_shuffle',
                                   wording=f'predicted {T["structure_class"].replace("_", " ")} motif density (track {t}) of end-proximal against internal loci: a spatial association of predicted sequence motifs')
                        if not ok:
                            row.update(status='NOT_TESTED', status_reason=f"fewer than {p['end_min_units']} units on one side ({len(e_)} end-proximal, {len(i_)} internal)", call='not_tested'); TESTS.append(row); continue
                        x = [u[(skey, t)] for u in e_]; y = [u[(skey, t)] for u in i_]; cd = cliffs(x, y)
                        row.update(median_end_proximal=NB.fmt(statistics.median(x), 6), q25_end_proximal=NB.fmt(q(x, .25), 6), q75_end_proximal=NB.fmt(q(x, .75), 6), median_internal=NB.fmt(statistics.median(y), 6), q25_internal=NB.fmt(q(y, .25), 6),
                                   q75_internal=NB.fmt(q(y, .75), 6), mean_end_proximal=NB.fmt(statistics.mean(x), 6), mean_internal=NB.fmt(statistics.mean(y), 6), difference_of_means=NB.fmt(statistics.mean(x) - statistics.mean(y), 6), cliffs_delta=NB.fmt(cd, 4),
                                   null_used=f'labels permuted among units inside strata ({B} draws); ' + ('statistic already net of dinucleotide-preserving shuffles' if skey == 'excess' else 'no composition null in this statistic'),
                                   strata='family x chromosome' if use_c else 'family', bh_family=f'{G} | end fraction {frac:g} | {sname}' if infam else '')
                        pending.append((row, us, (skey, t), sf, infam, f'{G}|{frac}|{sens}|{scope}|{f}|{t}|{sname}')); TESTS.append(row)
            # ---- 4c same-size matched windows (primary run, primary fraction): DESCRIPTIVE, no multiplicity control, never a call
            if not a.no_windows and first:
                tol = float(p['end_gc_tolerance']); eu = [u for u in units if u['label']]; eu = sorted(eu, key=lambda u: hashlib.sha1(f"{u['chrom']}|{u['block']}|{u['family']}".encode()).hexdigest())[:MATCHED_MAX_UNITS]
                for u in eu:
                    c = u['chrom']; L = gen.length(c); size = min(max(u['abp'], 25), int(p['max_seq_bp_pairwise'])); lo = int(frac * L); hi = int((1 - frac) * L) - size; rng = random.Random(CK.seed_of(f"mw|{G}|{c}|{u['block']}|{u['family']}", 1)); wins = []; ngc = 0; tries = 0
                    while len(wins) < W and tries < 20 * W and hi > lo:
                        tries += 1; s = rng.randrange(lo, hi); w = gen.get(c, s, s + size)
                        if 'N' in w or tarr.q(c, s, s + size): continue
                        m = abs(NB.gc_fraction(w) - u['gc']) <= tol
                        if m or tries > 10 * W: wins.append(w); ngc += int(m)
                    dens = collections.defaultdict(list)
                    for w in wins:
                        bt = D.by_track(S.scan(w))
                        for t in tracks: dens[t].append(NB.union_bp([(x['s'], x['e']) for x in bt.get(t, []) if not x['tb']]) / len(w))
                    for t in tracks:
                        base = dict(genome=G, chrom=c, block=u['block'], family_id=u['family'], track=t, method_validation=S.mv(t), window_bp=size, unit_density=NB.fmt(u[('masked', t)], 6), n_windows=len(wins), n_windows_GC_matched=ngc, caption=NB.CAPTION)
                        if len(wins) < min(20, W): MW.append(dict(base, status='NOT_TESTED', status_reason='fewer than 20 usable windows on the internal part of the chromosome')); continue
                        a_, b_ = q(dens[t], .025), q(dens[t], .975); v = u[('masked', t)]
                        MW.append(dict(base, window_density_q025=NB.fmt(a_, 6), window_density_median=NB.fmt(statistics.median(dens[t]), 6), window_density_q975=NB.fmt(b_, 6), unit_against_windows='above_the_interval' if v > b_ else 'below_the_interval' if v < a_ else 'within_the_interval',
                                       status='UNRESOLVED', status_reason='DESCRIPTIVE, not a call: position of the unit against the 0.025-0.975 interval of same-size internal windows (telomeric repeat masked); one row per unit and track with no multiplicity control; windows are genome sequence, not E elements: this shows whether the E locus differs from ordinary sequence, not an end effect by itself'
                                       + ('' if S.mv(t) == 'VALIDATED' else f'; track: {why_out.get(t, "")}')))
        print(f'{G}: {len(occ)} analysed copies positioned; validated ends {nval}; runs: {[b_[:30] + " @" + str(f_) for b_, f_, s_ in runs] or "none (no validated telomere table)"}', flush=True)
    # ---- 5 resolution table BEFORE any draw, then the draws
    fam_of = collections.Counter(r['bh_family'] for r, *_, infam, _k in pending if infam)
    for famname, m in sorted(fam_of.items()):
        pmin = 1 / (B + 1); need = math.ceil(m * pmin / Q - 1e-9)
        RES.append(dict(bh_family=famname, tests_m=m, tracks_in_family=', '.join(FAM), permutations=B, smallest_P=f'{pmin:.4f}', q_level=Q, smallest_number_of_tests_at_the_floor_for_any_call=need if need <= m else 'none possible',
                        what_BH_can_certify=(f'a call needs at least {need} of the {m} tests at P = {pmin:.4f} (k-th smallest P <= {Q} k / {m}); a single test at the floor has q = {min(1, m * pmin):.3f}' if need <= m else f'nothing: {m} x {pmin:.4f} > {Q} for every k'),
                        note='P is the counted permutation P; no tail is fitted; when the strata leave fewer arrangements than draws the reachable P is larger (column arrangements of each test)'))
    famtext = (f'TEST FAMILY (BH per genome): one test per scope and track of [{", ".join(FAM) or "none"}] on the primary run (validated ends, first end fraction, telomeric-repeat-masked density). '
               'Tracks NOT in the family, reported with their counted P and no q / no call: ' + ('; '.join(f'{t}: {w}' for t, w in why_out.items()) or 'none') + '. Slipped-strand tracks are not compared. Other fractions, statistics and the all-assembly-ends run are sensitivity rows.')
    LC.wr(os.path.join(OUT, 'nonB_chromosome_end_resolution.tsv'), ['bh_family', 'tests_m', 'tracks_in_family', 'permutations', 'smallest_P', 'q_level', 'smallest_number_of_tests_at_the_floor_for_any_call', 'what_BH_can_certify', 'note'], RES,
          [CLAIM, 'resolution of the comparison, written before the permutations are drawn: what the schedule of at most 499 draws can and cannot certify', famtext])
    for row, us, key, sf, infam, name in pending:
        for u in us: u['_v'] = u[key]
        obs, P, nd, arr = perm_test(us, '_v', sf, B, random.Random(CK.seed_of(name, 1))); row.update(permutations=nd, P_empirical_two_sided=f'{P:.4f}', P_floor=f'{max(1 / (nd + 1), 1 / arr if arr else 1):.4f}', arrangements=arr); row['_P'] = P; row['_prim'] = infam
    byf = collections.defaultdict(list)
    for row, *_ in pending:
        if row['_prim']: byf[row['bh_family']].append(row)
    for famname, rows in byf.items():
        for r, qv in zip(rows, bh([r['_P'] for r in rows])): r['q_BH'] = f'{qv:.4f}'
    for row, *_ in pending:
        if row['_prim']:
            called = float(row['q_BH']) <= Q; row['call'] = 'association_called' if called else 'not_called'
            row.update(status='SUPPORTED_PROVISIONAL' if called else 'UNRESOLVED', status_reason=(f'q_BH <= {Q} on the counted permutation P; spatial association only; the track passes its fixture control cells; ' + S.ref(row['track']) if called else 'not called; the comparison has no validated power, so no absence of a difference is stated'))
        else: row.update(call='no_call_(descriptive_row)', status='UNRESOLVED', status_reason='descriptive row, reported with its counted P, never a call: ' + row['family_membership'])
    head = [CLAIM, f'tool {NB.TOOL} {NB.TOOL_VERSION}; parameter set {S.ps}; end fractions {fracs} (PROPOSAL; the first is primary), unknown end = assembly gap within {p["end_gap_bp"]} bp of the end, placed chromosomes = the telomere table\'s own column or names matching {p["placed_chrom_regex"]} (PROPOSAL)',
            'PRIMARY comparison: only ends with a VALIDATED telomere boundary give an end-proximal label (label_basis); units near other ends are left out (n_units_excluded). SENSITIVITY rows on all assembly ends are labelled in label_basis and never called.',
            famtext,
            'unit of replication: locus (compound block) x E family; copies of one array are never replicates. Primary statistic: density with candidates overlapping telomeric repeat (own tract or an array of the telomere table) left out. P = counted permutation P, at most 499 draws, no fitted tail.',
            'a call is an association of PREDICTED motif density with chromosome position; not called = UNRESOLVED (no validated power), never evidence of no difference.']
    LC.wr(os.path.join(OUT, 'nonB_chromosome_end_association.tsv'), AS_COLS, TESTS, head + notes)
    LC.wr(os.path.join(OUT, 'nonB_chromosome_position_copies.tsv'), POS_COLS, POS, ['claim tier: DESCRIPTIVE (chromosome position of every analysed copy; no prediction is compared in this table)', head[1], 'position_label end_proximal = near an end WITH a validated telomere boundary; end_proximal_end_not_validated = near an assembly end without one (not a confident chromosome end)'] + notes)
    LC.wr(os.path.join(OUT, 'nonB_chromosome_end_matched_windows.tsv'), MW_COLS, MW, [CLAIM.replace('SPATIAL ASSOCIATION', 'DESCRIPTIVE (no multiplicity control, never a call):'), f'same-size windows from the internal part of the same chromosome (up to {W} per unit, GC within {p["end_gc_tolerance"]} where feasible; at most {MATCHED_MAX_UNITS} units); interval = 0.025-0.975 quantiles (Smeds et al. 2025 design); every row has status UNRESOLVED or NOT_TESTED'])
    S.cache.close(); nc = sum(1 for r in TESTS if r.get('call') == 'association_called')
    print(f'-> {OUT}/nonB_chromosome_end_association.tsv: {len(TESTS)} rows, {sum(1 for r in TESTS if r.get("status") != "NOT_TESTED")} tested, family tracks {FAM or "none"}, {nc} called; {len(POS)} copies positioned; {len(MW)} matched-window rows; {time.time() - t0:.1f} s', flush=True)


if __name__ == '__main__':
    main()
