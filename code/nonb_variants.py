#!/usr/bin/env python3
"""nonb_variants.py (SatChain v5.0, lane F6, NEW 2026-11-30; spec section 2 point 5, section 4 variant table, section 6 VARIANT tier):
is a motif predicted on a REPRESENTATIVE also present in the real copies? CLAIM TIER: PREDICTED SEQUENCE MOTIF (share of sampled
copies whose sequence carries the predicted motif; predicted, not confirmed; nothing about formed structures).

A representative's motif is never assumed for its copies: a reproducible stratified sample of the real copies of every E family and
of the observed forms of every module group is scanned with the same tracks and parameter set (through the same cache).
SAMPLE (reproducible: order = sha1 of seed and occurrence id, no random generator state). Per family at most variant_sample_per_family
usable copies (PROPOSAL): first one copy of every arrangement of a module group (element_path of module_inventory.tsv, so rare and
missing-slot forms are in the sample), then round-robin over the loci (compound blocks) of the family. eligible = every copy of the
family; usable = sequence present, no unknown base, length equal to its coordinates. The sample is written (nonB_variant_sample.tsv).
RETENTION, two readings kept apart:
  class   the copy has >= 1 candidate of the track (any position)
  motif   the copy has a candidate of the track that overlaps >= 50 % (PROPOSAL) of the representative's candidate after the copy is
          aligned to the representative (edlib, global); without edlib the motif reading is NOT_TESTED (never a zero)
  junction  the copy with variant_flank_bp of genome on each side (clipped at gaps / contig ends) has a candidate that crosses an edge
PROFILE STATES: the set of tracks with a candidate, per copy; every state of a family is a row with its count and loci: several
states of one family are kept, not collapsed to a consensus. Representative against copies: column representative_vs_copies.
The independent unit for any comparison is the locus (loci_with_motif), not the copy: copies of one array are not replicates.

Outputs (<out>): E_module_nonB_variant_support.tsv, nonB_variant_sample.tsv, nonB_variant_genomic_candidates.tsv,
nonB_variant_analysed_intervals.tsv.
usage: nonb_variants.py [--genomes ...] [--library DIR] [--compounds DIR] [--modules DIR] [--out DIR] [--fasta G=FA] [--gaps G=BED] [--sample N] [--fresh]"""
import argparse, collections, hashlib, math, os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import layers_common as LC, nonb_common as NB, nonb_detect as D, nonb_scan as NS

MIN_OVERLAP = 0.5      # PROPOSAL: share of the representative's candidate (mapped onto the copy) that a copy candidate must cover
VS_COLS = ['genome', 'species', 'entity_type', 'family_id', 'representative_id', 'row_type', 'structure_class', 'track', 'representative_candidate', 'profile_state', 'eligible_copies', 'usable_copies', 'sampled_copies',
           'copies_with_motif', 'fraction_retaining', 'ci95_low', 'ci95_high', 'loci_eligible', 'loci_sampled', 'loci_with_motif', 'variant_strata', 'arrangement_strata', 'representative_has_candidate', 'representative_vs_copies',
           'missing_data_flag', 'repeat_ambiguity_flag', 'confidence', 'status', 'status_reason', 'sample_rule', 'sample_seed', 'parameter_set', 'tool', 'tool_version', 'method_validation', 'reference_check', 'promotion_state', 'class_caveat', 'caption']


def wilson(k, n, z=1.96):
    if not n: return '', ''
    p = k / n; d = 1 + z * z / n; c = p + z * z / (2 * n); h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)); return f'{max(0, (c - h) / d):.3f}', f'{min(1, (c + h) / d):.3f}'


def order_key(seed, oid): return hashlib.sha1(f'{seed}|{oid}'.encode()).hexdigest()


def sample(occs, n, seed):
    """the stratified sample of one family (see the docstring): usable copies only, deterministic"""
    us = sorted((o for o in occs if o.get('usable') == 'yes' and o.get('_seq')), key=lambda o: order_key(seed, o['occurrence_id'])); pick = []; seen = set()
    for o in us:      # one copy of every arrangement first
        a = o.get('arrangement', '')
        if a and a not in seen and len(pick) < n: seen.add(a); pick.append(o)
    byb = collections.defaultdict(list)
    for o in us:
        if o not in pick: byb[str(o.get('block', ''))].append(o)
    while len(pick) < n and any(byb.values()):
        for b in sorted(byb):
            if byb[b] and len(pick) < n: pick.append(byb[b].pop(0))
    return pick


def div_bin(o):
    try: d = float(o.get('divergence_pct') or 'nan')
    except ValueError: d = float('nan')
    return 'divergence_unknown' if d != d else 'identical' if d == 0 else 'div_0-5pct' if d <= 5 else 'div_5-10pct' if d <= 10 else 'div_gt10pct'


def rep_to_copy(rep, cp):
    """map positions of the representative onto the copy by a global alignment (edlib). -> list m with m[i] = copy position of
    representative base i (insertion-free positions repeat the last copy position), length len(rep) + 1; None without edlib"""
    try: import edlib
    except ImportError: return None
    if rep == cp: return list(range(len(rep) + 1))
    al = edlib.align(cp, rep, mode='NW', task='path'); m = []; q = 0; num = ''
    for ch in al['cigar']:
        if ch.isdigit(): num += ch; continue
        k = int(num); num = ''
        if ch in '=X': m += list(range(q, q + k)); q += k
        elif ch == 'I': q += k           # extra bases in the copy
        elif ch == 'D': m += [q] * k     # representative bases absent from the copy
    m.append(q); return m


def strata_text(d): return ';'.join(f'{k}:{v[0]}/{v[1]}' for k, v in sorted(d.items()))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); NS.genome_args(ap)
    for k in ('library', 'compounds', 'modules', 'out'): ap.add_argument('--' + k, default='')
    ap.add_argument('--sample', type=int, default=0); ap.add_argument('--fresh', action='store_true')
    a = ap.parse_args(); import sc5
    R = sc5.run_root() if not (a.library and a.compounds and a.out) else ''; LIBD = a.library or f'{R}/epath/library'; CD = a.compounds or f'{R}/epath/compounds'; MD = a.modules or (f'{R}/epath/module_conservation' if R else ''); OUT = a.out or f'{R}/epath/nonb'
    p = dict(NB.params()); NSAMP = a.sample or int(p['variant_sample_per_family']); seed = p['variant_seed']; fl = int(p['variant_flank_bp']); t0 = time.time()
    libp = os.path.join(LIBD, 'E_library.tsv')
    if not os.path.exists(libp): sys.exit(f'!! nonb_variants: {libp} is absent (stages e_library, e_measures): nothing is sampled and no table is written.')
    val = NS.load_validation(OUT)
    GEN, gens, spp = NS.open_genomes(a); lib = LC.rd(libp); S = NS.Scanner(os.path.join(OUT, '_cache'), p, False, val); notes = []; ROWS = []; SAMP = []; GCAND = []; AINT = []
    rule = f'at most {NSAMP} usable copies per family: one per module arrangement, then round-robin over loci; order = sha1(seed | occurrence id)'
    for G in GEN:
        gen = gens[G]; copies = NS.load_copies(os.path.join(CD, f'{G}_element_copies.tsv')); comp = LC.rd(os.path.join(CD, f'{G}_compounds.tsv')); mods = LC.rd(os.path.join(MD, 'module_inventory.tsv')) if MD else []
        units, junc, occ = NS.build_units(G, spp[G], gen, lib, copies, comp, mods, p, notes); fam = collections.defaultdict(list); h0 = S.cache.hits + S.cache.misses
        for o in occ:
            if o['entity_type'] in ('E_element', 'module') and not (o['entity_type'] == 'module' and o['role'] == 'representative_instance' and not o.get('arrangement') and o['family_id'] != o['entity_id'] and o['family_id'].startswith(G + '_E_')): fam[(o['entity_type'], o['family_id'])].append(o)
        reps = collections.defaultdict(list)
        for u in units:
            if u['sequence'] and u['entity_type'] in ('E_element', 'module'): reps[(u['entity_type'], u['family_id'])].append(u)
        for (et, fid), occs in sorted(fam.items()):
            rl = reps.get((et, fid), []); rep = next((u for u in rl if 'reference' in u.get('representative_kind', '')), rl[0] if rl else None)
            pick = sample(occs, NSAMP, seed); elig = len(occs); usable = sum(1 for o in occs if o.get('usable') == 'yes'); loci_e = len({o.get('block', '') for o in occs}); loci_s = {o.get('block', '') for o in pick}
            base = dict(genome=G, species=spp[G], entity_type=et, family_id=fid, representative_id=rep['representative_id'] if rep else '', eligible_copies=elig, usable_copies=usable, sampled_copies=len(pick), loci_eligible=loci_e, loci_sampled=len(loci_s),
                        sample_rule=rule, sample_seed=seed, parameter_set=S.ps, tool=NB.TOOL, tool_version=NB.TOOL_VERSION, promotion_state=(rep or {}).get('promotion_state', occs[0].get('promotion_state', '')), caption=NB.CAPTION,
                        missing_data_flag=('' if usable == elig else f'{elig - usable} of {elig} copies not usable (unknown bases or no sequence)') + ('' if rep else '; no representative sequence for this family'))
            if not pick:
                ROWS.append(dict(base, row_type='class', track='ALL', structure_class='ALL', status='NOT_TESTED', status_reason='no usable copy')); continue
            rres = S.scan(rep['sequence']) if rep else None; rbt = D.by_track(rres) if rres else {}; state = collections.Counter(); state_loci = collections.defaultdict(set)
            per = []      # per sampled copy: (occurrence, tracks with a candidate, by_track, mapping, tracks with a junction-spanning candidate)
            for o in pick:
                seq = o['_seq']; res = S.scan(seq); bt = D.by_track(res); mp = rep_to_copy(rep['sequence'], seq) if rep else None
                u = dict(genome=G, species=spp[G], entity_type=et, entity_id=o['entity_id'], family_id=fid, representative_id=base['representative_id'], view=o['view'], sequence=seq, chrom=o['chrom'], start0=o['start0'], end=o['end'], strand=o['strand'],
                         block=o.get('block', ''), occurrence_id=o['occurrence_id'], tier='VARIANT')
                _, gc, _, nt = NS.unit_rows(S, u); GCAND += gc
                AINT.append(dict(genome=G, chrom=o['chrom'], start0=o['start0'], end=o['end'], source_tier='VARIANT', view=o['view'], entity_type=et, entity_id=o['entity_id'], family_id=fid, block=o.get('block', ''), occurrence_id=o['occurrence_id'], n_bp_N=res['n_N'], tracks_not_tested=';'.join(nt)))
                span = set()
                cl = gen.clip(o['chrom'], o['start0'] - fl, o['end'] + fl, o['start0'], o['end'])
                if cl:
                    lo, hi, why = cl; w = gen.get(o['chrom'], lo, hi); wres = S.scan(w); e0, e1 = o['start0'] - lo, o['end'] - lo
                    for c in wres['cand']:
                        if (c['s'] < e0 < c['e']) or (c['s'] < e1 < c['e']): span.add(c['t'])
                        GCAND.append(dict(genome=G, chrom=o['chrom'], start0=lo + c['s'], end=lo + c['e'], strand=c['d'], track=c['t'], structure_class=S.T[c['t']]['structure_class'], candidate_score=NB.fmt(c['v']), source_tier='VARIANT',
                                          view=f'copy_with_flanks_f{fl}', entity_type=et, entity_id=o['entity_id'], family_id=fid, block=o.get('block', ''), occurrence_id=o['occurrence_id'],
                                          junction_spanning='true' if (c['s'] < e0 < c['e']) or (c['s'] < e1 < c['e']) else 'false', telomeric_repeat_overlap_bp=c['tb'], parameter_set=S.ps))
                    AINT.append(dict(genome=G, chrom=o['chrom'], start0=lo, end=hi, source_tier='VARIANT', view=f'copy_with_flanks_f{fl}', entity_type=et, entity_id=o['entity_id'], family_id=fid, block=o.get('block', ''), occurrence_id=o['occurrence_id'], n_bp_N=wres['n_N'], tracks_not_tested=''))
                tested = {t for t in S.impl if res['cov'].get(t, ['NOT_TESTED'])[0] == 'TESTED'}; has = set(bt)
                st = '+'.join(sorted(has)) or 'no_candidate_in_any_track'; state[st] += 1; state_loci[st].add(o.get('block', ''))
                per.append((o, has, bt, mp, span, tested, cl is not None))
                SAMP.append(dict(genome=G, entity_type=et, family_id=fid, occurrence_id=o['occurrence_id'], chrom=o['chrom'], start0=o['start0'], end=o['end'], block=o.get('block', ''), variant_stratum=div_bin(o), arrangement=o.get('arrangement', ''),
                                 sequence_hash=o['sequence_hash'], profile_state=st, order_key=order_key(seed, o['occurrence_id'])[:12]))
            for track in S.impl:
                t = S.T[track]
                if t['kind'] != 'interval': continue
                tb = dict(base, structure_class=t['structure_class'], track=track, method_validation=S.mv(track), reference_check=S.ref(track), class_caveat=t['class_caveat'])
                tested = [x for x in per if track in x[5]]; n = len(tested); k = sum(1 for x in tested if track in x[1]); lo_, hi_ = wilson(k, n); rhas = bool(rbt.get(track)); vs = collections.defaultdict(lambda: [0, 0]); ar = collections.defaultdict(lambda: [0, 0])
                for x in tested:
                    vs[div_bin(x[0])][1] += 1; vs[div_bin(x[0])][0] += int(track in x[1])
                    if x[0].get('arrangement'): ar[x[0]['arrangement']][1] += 1; ar[x[0]['arrangement']][0] += int(track in x[1])
                if not n: ROWS.append(dict(tb, row_type='class', status='NOT_TESTED', status_reason='the track is not tested on any sampled copy (length limits)')); continue
                frac = k / n; disc = ('no representative' if rep is None else 'concordant' if (rhas and frac >= 0.5) or (not rhas and k == 0) else 'DISCORDANT: on the representative, in fewer than half of the copies' if rhas else 'DISCORDANT: not on the representative, in some copies')
                ROWS.append(dict(tb, row_type='class', copies_with_motif=k, fraction_retaining=f'{frac:.4f}', ci95_low=lo_, ci95_high=hi_, loci_with_motif=len({x[0].get('block', '') for x in tested if track in x[1]}), variant_strata=strata_text(vs),
                                 arrangement_strata=strata_text(ar), representative_has_candidate='yes' if rhas else 'no' if rep else '', representative_vs_copies=disc, confidence=f'Wilson 95 % interval of the share among {n} sampled copies; loci, not copies, are the independent units',
                                 status=S.cand_status(track)[0] if k else 'UNRESOLVED', status_reason=S.cand_status(track)[1] if k else 'no sampled copy carries a candidate of this track; absence is not stated'))
                wj = [x for x in tested if x[6]]; kj = sum(1 for x in wj if track in x[4])
                if wj:
                    lj, hj = wilson(kj, len(wj))
                    ROWS.append(dict(tb, row_type='junction', sampled_copies=len(wj), copies_with_motif=kj, fraction_retaining=f'{kj / len(wj):.4f}', ci95_low=lj, ci95_high=hj, loci_with_motif=len({x[0].get('block', '') for x in wj if track in x[4]}),
                                     representative_candidate=f'candidate crossing an edge of the copy (copy with {fl} bp of genome on each side)', status=S.cand_status(track)[0] if kj else 'UNRESOLVED', status_reason=S.cand_status(track)[1] if kj else 'no sampled copy has a candidate crossing its edge; absence is not stated'))
                for c in rbt.get(track, []):      # motif reading: each candidate of the representative
                    lab = f"{c['s']}-{c['e']}{c['d']}"; amb = ''
                    if et == 'module' and rep.get('features'):
                        tr = sum(min(c['e'], f[1]) - max(c['s'], f[0]) for f in rep['features'] if f[3] != 'E_copy' and min(c['e'], f[1]) > max(c['s'], f[0]))
                        if tr >= 0.5 * (c['e'] - c['s']): amb = 'candidate lies mostly in a primitive tract: its position between copies is ambiguous'
                    mk = 0; mn = 0; ml = set()
                    for x in tested:
                        if x[3] is None: continue
                        mn += 1; a_, b_ = x[3][c['s']], x[3][c['e']]
                        if b_ > a_ and any(min(y['e'], b_) - max(y['s'], a_) >= MIN_OVERLAP * (b_ - a_) for y in x[2].get(track, [])): mk += 1; ml.add(x[0].get('block', ''))
                    if not mn: ROWS.append(dict(tb, row_type='motif', representative_candidate=lab, repeat_ambiguity_flag=amb, status='NOT_TESTED', status_reason='edlib is not importable: the copies cannot be aligned to the representative')); continue
                    lo_, hi_ = wilson(mk, mn)
                    ROWS.append(dict(tb, row_type='motif', representative_candidate=lab, sampled_copies=mn, copies_with_motif=mk, fraction_retaining=f'{mk / mn:.4f}', ci95_low=lo_, ci95_high=hi_, loci_with_motif=len(ml), repeat_ambiguity_flag=amb,
                                     representative_has_candidate='yes', confidence=f'copy aligned to the representative (edlib, global); retained = a copy candidate covers >= {MIN_OVERLAP:g} of the mapped interval', status=S.cand_status(track)[0] if mk else 'UNRESOLVED',
                                     status_reason=S.cand_status(track)[1] if mk else 'no sampled copy retains this motif; absence is not stated'))
            for st, k in sorted(state.items(), key=lambda kv: (-kv[1], kv[0])):
                lo_, hi_ = wilson(k, len(pick))
                ROWS.append(dict(base, row_type='profile_state', track='ALL', structure_class='ALL', profile_state=st, copies_with_motif=k, fraction_retaining=f'{k / len(pick):.4f}', ci95_low=lo_, ci95_high=hi_, loci_with_motif=len(state_loci[st]),
                                 status='SUPPORTED_PROVISIONAL' if any(S.supported(t_) for t_ in st.split('+')) else 'UNRESOLVED',
                                 status_reason=f'{len(state)} profile states in this family, each kept as a row (not collapsed to a consensus); tracks of this state that pass their fixture control cells: ' + (', '.join(t_ for t_ in st.split('+') if S.supported(t_)) or 'none (recorded, not supported)')))
        print(f'{G}: {len(fam)} families, {sum(1 for r in SAMP if r["genome"] == G)} sampled copies, {S.cache.hits + S.cache.misses - h0} sequences through the cache; {time.time() - t0:.1f} s', flush=True)
    S.cache.close(); head = ['claim tier: PREDICTED SEQUENCE MOTIF (share of sampled real copies whose sequence carries the predicted motif; predicted, not confirmed; no formed structure is claimed)',
                             f'tool {NB.TOOL} {NB.TOOL_VERSION}; parameter set {S.ps}; sample: {rule}; seed {seed}; flank of the junction reading {fl} bp (all PROPOSAL)',
                             'row_type class = copies with >= 1 candidate of the track; motif = copies retaining ONE candidate of the representative (aligned position); junction = copies with a candidate crossing an edge; profile_state = the set of tracks with a candidate (every state kept).',
                             f'status: SUPPORTED_PROVISIONAL only where the track passes its fixture control cells; a track whose cells fail ("{NB.FAILS_TEXT}") or were not run has UNRESOLVED rows (the counts stay). ' + NB.COLLAPSE_NOTE,
                             'fractions are among sampled usable copies; a representative motif is never assumed for unsampled copies; loci_with_motif counts independent loci (copies of one array are not replicates).']
    LC.wr(os.path.join(OUT, 'E_module_nonB_variant_support.tsv'), VS_COLS, ROWS, head + notes)
    LC.wr(os.path.join(OUT, 'nonB_variant_sample.tsv'), ['genome', 'entity_type', 'family_id', 'occurrence_id', 'chrom', 'start0', 'end', 'block', 'variant_stratum', 'arrangement', 'sequence_hash', 'profile_state', 'order_key'], SAMP,
          ['claim tier: DESCRIPTIVE (the sampled copies; rerunning with the same seed gives the same sample)', rule])
    LC.wr(os.path.join(OUT, 'nonB_variant_genomic_candidates.tsv'), NS.GC_COLS, GCAND, head[:2] + ['candidates of the sampled copies in genome coordinates; views overlap: aggregate with interval unions per track only'])
    LC.wr(os.path.join(OUT, 'nonB_variant_analysed_intervals.tsv'), NS.AI_COLS, AINT, ['claim tier: DESCRIPTIVE (which genomic intervals the VARIANT tier scanned)'])
    print(f'-> {OUT}/E_module_nonB_variant_support.tsv: {len(ROWS)} rows, {len(SAMP)} sampled copies; {time.time() - t0:.0f} s', flush=True)


if __name__ == '__main__':
    main()
