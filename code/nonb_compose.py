#!/usr/bin/env python3
"""nonb_compose.py (SatChain v5.0, lane F6, NEW 2026-11-30; spec section 4, the two composition tables): predicted non-B motifs per
satellite locus and per satDNA family, joined to the E composition of decision CR2.
CLAIM TIER: PREDICTED SEQUENCE MOTIF, summarised per locus / family (counts and densities of predicted motifs among the ANALYSED
sequence of a locus; predicted, not confirmed). These tables say nothing about formed structures or chromosome organisation.

Inputs: <nonb>/nonB_genomic_candidates.tsv and nonB_analysed_intervals.tsv (FAST tier, nonb_scan.py) and, when present, the same two
tables of the VARIANT tier (nonb_variants.py) and E_module_nonB_variant_support.tsv; the CR2 table of stage run_family
(<run>/run_family/<G>/satDNA_E_composition_by_locus.tsv: one row per satellite run with its E composition); the genome index and
gaps; optionally a table of validated telomere boundaries (see load_telomeres: the chain has none yet).
When the CR2 table of a genome is absent the stage STOPS for that genome with a message (no locus is invented from other tables).

One row per locus (run) and track, and per family and track. Kept in SEPARATE columns (spec): raw counts (n_candidates,
candidate_union_bp), length-normalised densities (per analysed bp, per kb), overlap relationships (overlap_bp_with_other_tracks).
  denominator   analysed_bp = union of the scanned intervals inside the locus, without assembly gaps: the OBSERVABLE DNA. It is not the
                locus length: the FAST tier scans representatives, their identical copies and junction windows, the VARIANT tier a
                sample. run_nonN_bp (CR2) is carried beside it, and analysed_share_of_run says how much of the locus was looked at.
  counting      identical intervals reached through several views are one candidate; candidate_union_bp is an interval union inside
                ONE track (a base once); tracks are never added. junction_spanning_fraction = spanning candidates / candidates.
  slipped-strand tracks are NOT aggregated here (status NOT_TESTED with the reason): the class saturates at array scale.
  status        NOT_TESTED = no analysed sequence in the locus or E layer not scanned (never a zero); UNRESOLVED = analysed, no
                candidate (no absence stated); candidates present = SUPPORTED_PROVISIONAL only for a track that passes its fixture control
                cells, UNRESOLVED with the reason for a track whose cells fail or were not run (the counts stay in the row).
Family table: computed from the candidates and intervals themselves (never by adding locus rows): equal-locus mean / median / sd of
the density AND the abundance-weighted density, with the numbers of loci behind them.
usage: nonb_compose.py [--genomes ...] [--nonb DIR] [--cr2 DIR] [--library DIR] [--telomeres TSV] [--fasta G=FA] [--gaps G=BED]"""
import argparse, collections, os, re, statistics, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import layers_common as LC, nonb_common as NB, nonb_scan as NS

CLAIM = 'claim tier: PREDICTED SEQUENCE MOTIF, summarised (counts and densities of predicted motifs among the analysed sequence of a satellite locus / family; predicted, not confirmed; no structure, 3D organisation or function is claimed)'
META = ['chrom_length_bp', 'placed_chromosome', 'midpoint0', 'relative_distance_to_nearest_end', 'distance_to_nearest_assembly_end_bp', 'nearest_end', 'nearest_end_status', 'distance_to_validated_telomere_boundary_bp']
LOC_COLS = ['genome', 'species', 'chrom', 'run_id', 'array_id', 'start0', 'end', 'catalogue_family', 'structure_class', 'track', 'status', 'status_reason',
            'E_state', 'n_E_instances', 'n_E_families', 'E_family_composition', 'run_total_bp', 'run_nonN_bp',
            'analysed_bp', 'analysed_share_of_run', 'n_analysed_occurrences', 'n_E_copies_analysed', 'source_tiers',
            'n_candidates', 'candidate_union_bp', 'n_junction_spanning', 'junction_spanning_fraction', 'n_candidates_telomeric_repeat', 'candidate_union_bp_telomeric_repeat', 'candidate_union_bp_without_telomeric_repeat',
            'candidates_per_kb_analysed', 'candidate_bp_per_analysed_bp', 'overlap_bp_with_other_tracks', 'E_variant_support'] + META + ['parameter_set', 'tool', 'tool_version', 'method_validation', 'reference_check', 'class_caveat', 'caption']
FAM_COLS = ['genome', 'species', 'catalogue_family', 'structure_class', 'track', 'status', 'status_reason', 'n_loci', 'n_loci_E_scanned', 'n_loci_analysed', 'n_loci_with_candidates', 'E_family_composition', 'chromosomes',
            'run_nonN_bp_sum', 'analysed_bp', 'n_analysed_occurrences', 'n_candidates', 'candidate_union_bp', 'n_junction_spanning', 'junction_spanning_fraction', 'candidate_union_bp_telomeric_repeat',
            'equal_locus_mean_bp_per_analysed_bp', 'equal_locus_median_bp_per_analysed_bp', 'equal_locus_sd_bp_per_analysed_bp', 'equal_locus_min', 'equal_locus_max', 'abundance_weighted_bp_per_analysed_bp', 'candidates_per_kb_analysed',
            'overlap_bp_with_other_tracks', 'E_variant_support', 'n_loci_end_proximal', 'n_loci_internal', 'n_loci_position_excluded', 'median_relative_distance_to_nearest_end', 'median_distance_to_validated_telomere_boundary_bp',
            'parameter_set', 'tool', 'tool_version', 'method_validation', 'reference_check', 'class_caveat', 'caption']


def load_telomeres(path, G):
    """validated telomere boundaries: {(chrom, 'left' | 'right'): (boundary0, status)}. Table format PROPOSED by this lane (the chain
    holds no validated boundary table: config key telomere_blocks is a table of an older run and is not read):
    genome, chrom, chrom_end (left | right), boundary0 (0-based position where the telomeric repeat ends towards the chromosome body), status
    (validated = usable for a confident terminal label; anything else = not validated); optional placed_chromosome (yes | no).
    Since 2026-11-30 the chain holds it: config key telomere_boundaries (lane L08, rule of record of 2026-11-19 on fClaHyb v1.0.2:
    46 of 110 ends carry a capping telomeric array; the other 64 are assembly ends WITHOUT telomere, not confident chromosome ends).
    An end without a validated row has boundary None."""
    out = {}
    for r in LC.rd(path) if path else []:
        if r.get('genome', G) == G and r.get('chrom_end') in ('left', 'right'):
            if r.get('placed_chromosome') in ('yes', 'no'): out[('placed', r['chrom'])] = r['placed_chromosome'] == 'yes'      # the table's own statement wins over the name pattern
            try: out[(r['chrom'], r['chrom_end'])] = (int(r['boundary0']), r.get('status', ''))
            except (KeyError, ValueError): out[(r['chrom'], r['chrom_end'])] = (None, r.get('status', '') if r.get('status') != 'validated' else 'not_validated (no boundary0)')
    return out


def position_meta(gen, chrom, s, e, telo, p, frac=None):
    """chromosome position of [s, e): distance to the nearest ASSEMBLY end, and to a validated telomere boundary when the chain holds one.
    nearest_end_status: validated_telomere_boundary | not_validated (no boundary on record) | unknown_end_assembly_gap (a gap within
    end_gap_bp of that end) | unplaced_scaffold. label (for frac): end_proximal (confident: validated end) | end_proximal_end_not_validated |
    internal | excluded_unplaced_scaffold | excluded_unknown_end."""
    L = gen.length(chrom); mid = (s + e) / 2; placed = telo.get(('placed', chrom), bool(re.search(p['placed_chrom_regex'], chrom))); end = 'left' if mid < L - mid else 'right'; d = min(mid, L - mid); eg = int(p['end_gap_bp'])
    gap_end = any((a < eg) if end == 'left' else (b > L - eg) for a, b in gen.gaps.get(chrom, ()))
    tb = telo.get((chrom, end)); status = 'unplaced_scaffold' if not placed else 'unknown_end_assembly_gap' if gap_end else 'validated_telomere_boundary' if tb and tb[1] == 'validated' else 'not_validated'
    dt = '' if status != 'validated_telomere_boundary' else int(max(0, (s - tb[0]) if end == 'left' else (tb[0] - e)))
    m = dict(chrom_length_bp=L, placed_chromosome='yes' if placed else 'no', midpoint0=int(mid), relative_distance_to_nearest_end=f'{d / (L / 2):.4f}', distance_to_nearest_assembly_end_bp=int(d), nearest_end=end, nearest_end_status=status,
             distance_to_validated_telomere_boundary_bp=dt)
    if frac is not None:
        prox = mid < frac * L or mid >= (1 - frac) * L
        m['label'] = ('excluded_unplaced_scaffold' if not placed else 'internal' if not prox else 'excluded_unknown_end' if status == 'unknown_end_assembly_gap' else 'end_proximal' if status == 'validated_telomere_boundary' else 'end_proximal_end_not_validated')
    return m


class Layer:
    """the candidates and the analysed intervals of one genome, by chromosome"""
    def __init__(self, G, nonb_dir):
        self.cand = collections.defaultdict(list); self.ai = collections.defaultdict(list); self.tiers = set(); self.files = []
        for f, tgt in (('nonB_genomic_candidates.tsv', 'c'), ('nonB_variant_genomic_candidates.tsv', 'c'), ('nonB_analysed_intervals.tsv', 'a'), ('nonB_variant_analysed_intervals.tsv', 'a')):
            pth = os.path.join(nonb_dir, f)
            if not os.path.exists(pth): continue
            self.files.append(f)
            for r in LC.rd(pth):
                if r['genome'] != G: continue
                r['start0'] = int(r['start0']); r['end'] = int(r['end']); (self.cand if tgt == 'c' else self.ai)[r['chrom']].append(r); self.tiers.add(r['source_tier'])
        for d in (self.cand, self.ai):
            for c in d: d[c].sort(key=lambda r: (r['start0'], r['end']))

    def within(self, d, chrom, s, e): return [r for r in d.get(chrom, ()) if r['start0'] < e and r['end'] > s]


def summarise(S_tracks, cands, analysed_iv, gaps, s, e):
    """per track of one region [s, e): counts and unions among the analysed sequence. cands = candidate rows overlapping the region.
    -> (analysed_bp, {track: dict})"""
    an = NB.subtract_iv([(max(a, s), min(b, e)) for a, b in analysed_iv], gaps); abp = sum(b - a for a, b in an); per = {}; uni = {}
    for t in S_tracks:
        seen = {}
        for r in cands:
            if r['track'] != t: continue
            k = (r['start0'], r['end'], r['strand'])
            if k not in seen: seen[k] = [r['junction_spanning'] == 'true', int(r['telomeric_repeat_overlap_bp'] or 0) > 0]
            else: seen[k][0] = seen[k][0] or r['junction_spanning'] == 'true'
        iv = [(max(a, s), min(b, e)) for a, b, _ in seen]; tel = [(max(a, s), min(b, e)) for (a, b, _), v in seen.items() if v[1]]; u = NB.merge_iv(iv); uni[t] = u; ub = sum(b - a for a, b in u)
        per[t] = dict(n=len(seen), ubp=ub, nj=sum(1 for v in seen.values() if v[0]), ntel=len(tel), utel=NB.union_bp(tel), unotel=sum(b - a for a, b in NB.subtract_iv(u, NB.merge_iv(tel))))
    for t in S_tracks: per[t]['ov'] = ';'.join(f'{o}:{sum(NB.overlap_bp(uni[o], a, b) for a, b in uni[t])}' for o in S_tracks if o != t and uni[o] and uni[t] and sum(NB.overlap_bp(uni[o], a, b) for a, b in uni[t]))
    return abp, per


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); NS.genome_args(ap)
    for k in ('nonb', 'cr2', 'library', 'telomeres'): ap.add_argument('--' + k, default='')
    a = ap.parse_args(); import sc5
    R = sc5.run_root() if not (a.nonb and a.cr2) else ''; OUT = a.nonb or f'{R}/epath/nonb'; CR2 = a.cr2 or f'{R}/run_family'; LIBD = a.library or (f'{R}/epath/library' if R else ''); t0 = time.time(); p = NB.params()
    if not os.path.exists(os.path.join(OUT, 'nonB_genomic_candidates.tsv')): sys.exit(f'!! nonb_compose: {OUT}/nonB_genomic_candidates.tsv is absent (stage nonb_scan): no composition table is written.')
    GEN, gens, spp = NS.open_genomes(a); val = NS.load_validation(OUT)
    S = NS.Scanner('', p, False, val); tracks = [t for t in S.impl if S.T[t]['kind'] == 'interval']; lib = LC.rd(os.path.join(LIBD, 'E_library.tsv')) if LIBD else []
    scan2lib = {(r['genome'], r.get('scan_name', '')): r['library_id'] for r in lib if r['entry_type'] == 'E_element'}
    vsup = collections.defaultdict(dict)
    for r in LC.rd(os.path.join(OUT, 'E_module_nonB_variant_support.tsv')):
        if r['row_type'] == 'class' and r['entity_type'] == 'E_element' and r.get('fraction_retaining'): vsup[(r['genome'], r['family_id'])][r['track']] = f"{r['copies_with_motif']}/{r['sampled_copies']}"
    LOC = []; FAM = []; notes = []
    for G in GEN:
        gen = gens[G]; cp = os.path.join(CR2, G, 'satDNA_E_composition_by_locus.tsv')
        if not os.path.exists(cp):
            msg = f'{G}: {cp} is absent (stage run_family, decision CR2): the non-B composition per locus and family is NOT written for this genome'; print('!! nonb_compose: ' + msg, flush=True); notes.append(msg); continue
        telo = load_telomeres(a.telomeres or (sc5.g(G, 'telomere_boundaries', None) if not a.fasta else ''), G); runs = LC.rd(cp); Lr = Layer(G, OUT); byfam = collections.defaultdict(list); frac = float(p['end_fractions'][0])
        if not telo: notes.append(f'{G}: no table of validated telomere boundaries (config key telomere_boundaries absent): distance_to_validated_telomere_boundary_bp is empty and no end is a confident end')
        for r in runs:
            c, s, e = r['chrom'], int(r['start0']), int(r['end'])
            if not gen.has(c): notes.append(f'{G}: run {r.get("run_id")} on {c}: sequence not in the FASTA index'); continue
            ai = Lr.within(Lr.ai, c, s, e); cs = Lr.within(Lr.cand, c, s, e); abp, per = summarise(tracks, cs, [(x['start0'], x['end']) for x in ai], gen.gaps.get(c, []), s, e); meta = position_meta(gen, c, s, e, telo, p, frac)
            occ = {x['occurrence_id'] for x in ai if x['occurrence_id']}; ne = len({x['occurrence_id'] for x in ai if x['entity_type'] == 'E_element' and x['occurrence_id']}); efam = [x.rsplit(':', 1)[0] for x in (r.get('E_family_composition') or '').split(';') if ':' in x]
            nn = int(float(r.get('run_nonN_bp') or 0)); rec = dict(r=r, c=c, s=s, e=e, abp=abp, per=per, meta=meta, nocc=len(occ), ai=ai, cs=cs); byfam[r.get('catalogue_family', '')].append(rec)
            for t in tracks:
                T = S.T[t]; x = per[t]; vs = ';'.join(f"{f}:{vsup[(G, scan2lib.get((G, f), f))][t]}" for f in efam if t in vsup.get((G, scan2lib.get((G, f), f)), {}))
                row = dict(genome=G, species=spp[G], chrom=c, run_id=r.get('run_id', ''), array_id=r.get('array_id', ''), start0=s, end=e, catalogue_family=r.get('catalogue_family', ''), structure_class=T['structure_class'], track=t,
                           E_state=r.get('E_state', ''), n_E_instances=r.get('n_E_instances', ''), n_E_families=r.get('n_E_families', ''), E_family_composition=r.get('E_family_composition', ''), run_total_bp=r.get('run_total_bp', ''), run_nonN_bp=r.get('run_nonN_bp', ''),
                           analysed_bp=abp, analysed_share_of_run=f'{abp / nn:.4f}' if nn else '', n_analysed_occurrences=len(occ), n_E_copies_analysed=ne, source_tiers='+'.join(sorted({x_['source_tier'] for x_ in ai})), E_variant_support=vs,
                           parameter_set=S.ps, tool=NB.TOOL, tool_version=NB.TOOL_VERSION, method_validation=S.mv(t), reference_check=S.ref(t), class_caveat=T['class_caveat'], caption=NB.CAPTION, **{k: meta[k] for k in META})
                if r.get('E_state') == 'not_scanned': row.update(status='NOT_TESTED', status_reason='E layer not scanned in this locus (CR2 E_state not_scanned): not zero')
                elif T['structure_class'] == 'slipped_strand': row.update(status='NOT_TESTED', status_reason='not aggregated per locus: ' + NB.SLIPPED_SCALE_NOTE)
                elif abp == 0: row.update(status='NOT_TESTED', status_reason='no analysed sequence in this locus (the FAST tier scans representatives, identical copies and junction windows; the VARIANT tier a sample): not zero')
                else:
                    row.update(n_candidates=x['n'], candidate_union_bp=x['ubp'], n_junction_spanning=x['nj'], junction_spanning_fraction=f"{x['nj'] / x['n']:.4f}" if x['n'] else '', n_candidates_telomeric_repeat=x['ntel'], candidate_union_bp_telomeric_repeat=x['utel'],
                               candidate_union_bp_without_telomeric_repeat=x['unotel'], candidates_per_kb_analysed=f"{1000 * x['n'] / abp:.4f}", candidate_bp_per_analysed_bp=f"{x['ubp'] / abp:.6f}", overlap_bp_with_other_tracks=x['ov'],
                               status=S.cand_status(t)[0] if x['n'] else 'UNRESOLVED', status_reason=S.cand_status(t)[1] if x['n'] else 'analysed, no candidate of this track; absence is not stated')
                LOC.append(row)
        for fam, recs in sorted(byfam.items()):
            # family level from the candidates and intervals themselves (runs do not overlap, so the union over the family is taken region by region, never from the locus rows)
            vec = collections.Counter()
            for x in recs:
                for y in (x['r'].get('E_family_composition') or '').split(';'):
                    if ':' in y: k, n = y.rsplit(':', 1); vec[k] += int(float(n))
            an = [x for x in recs if x['abp'] > 0]; rel = [float(x['meta']['relative_distance_to_nearest_end']) for x in recs]; dts = [x['meta']['distance_to_validated_telomere_boundary_bp'] for x in recs if x['meta']['distance_to_validated_telomere_boundary_bp'] != '']
            lab = collections.Counter(x['meta']['label'] for x in recs)
            for t in tracks:
                T = S.T[t]; row = dict(genome=G, species=spp[G], catalogue_family=fam, structure_class=T['structure_class'], track=t, n_loci=len(recs), n_loci_E_scanned=sum(1 for x in recs if x['r'].get('E_state') != 'not_scanned'), n_loci_analysed=len(an),
                                       E_family_composition=';'.join(f'{k}:{n}' for k, n in sorted(vec.items(), key=lambda kv: (-kv[1], kv[0]))), chromosomes=';'.join(sorted({x['c'] for x in recs})), run_nonN_bp_sum=sum(int(float(x['r'].get('run_nonN_bp') or 0)) for x in recs),
                                       analysed_bp=sum(x['abp'] for x in an), n_analysed_occurrences=sum(x['nocc'] for x in an), n_loci_end_proximal=lab['end_proximal'] + lab['end_proximal_end_not_validated'], n_loci_internal=lab['internal'],
                                       n_loci_position_excluded=lab['excluded_unplaced_scaffold'] + lab['excluded_unknown_end'], median_relative_distance_to_nearest_end=f'{statistics.median(rel):.4f}' if rel else '',
                                       median_distance_to_validated_telomere_boundary_bp=int(statistics.median(dts)) if dts else '', parameter_set=S.ps, tool=NB.TOOL, tool_version=NB.TOOL_VERSION, method_validation=S.mv(t), reference_check=S.ref(t),
                                       class_caveat=T['class_caveat'], caption=NB.CAPTION,
                                       E_variant_support=';'.join(f"{f}:{vsup[(G, scan2lib.get((G, f), f))][t]}" for f in sorted(vec) if t in vsup.get((G, scan2lib.get((G, f), f)), {})))
                if T['structure_class'] == 'slipped_strand': row.update(status='NOT_TESTED', status_reason='not aggregated per family: ' + NB.SLIPPED_SCALE_NOTE); FAM.append(row); continue
                if not an: row.update(status='NOT_TESTED', status_reason='no analysed sequence in any locus of this family: not zero'); FAM.append(row); continue
                dens = [x['per'][t]['ubp'] / x['abp'] for x in an]; n = sum(x['per'][t]['n'] for x in an); ub = sum(x['per'][t]['ubp'] for x in an); nj = sum(x['per'][t]['nj'] for x in an); ov = collections.Counter()
                for x in an:
                    for y in x['per'][t]['ov'].split(';'):
                        if ':' in y: k, v = y.rsplit(':', 1); ov[k] += int(v)
                row.update(n_loci_with_candidates=sum(1 for x in an if x['per'][t]['n']), n_candidates=n, candidate_union_bp=ub, n_junction_spanning=nj, junction_spanning_fraction=f'{nj / n:.4f}' if n else '',
                           candidate_union_bp_telomeric_repeat=sum(x['per'][t]['utel'] for x in an), equal_locus_mean_bp_per_analysed_bp=f'{statistics.mean(dens):.6f}', equal_locus_median_bp_per_analysed_bp=f'{statistics.median(dens):.6f}',
                           equal_locus_sd_bp_per_analysed_bp=f'{statistics.pstdev(dens):.6f}' if len(dens) > 1 else '', equal_locus_min=f'{min(dens):.6f}', equal_locus_max=f'{max(dens):.6f}', abundance_weighted_bp_per_analysed_bp=f"{ub / row['analysed_bp']:.6f}",
                           candidates_per_kb_analysed=f"{1000 * n / row['analysed_bp']:.4f}", overlap_bp_with_other_tracks=';'.join(f'{k}:{v}' for k, v in sorted(ov.items())),
                           status=S.cand_status(t)[0] if n else 'UNRESOLVED', status_reason=S.cand_status(t)[1] if n else 'analysed, no candidate of this track; absence is not stated')
                FAM.append(row)
        print(f'{G}: {len(runs)} satellite loci, {len(byfam)} families, tiers {sorted(Lr.tiers)}; files {Lr.files}', flush=True)
    head = [CLAIM, f'tool {NB.TOOL} {NB.TOOL_VERSION}; parameter set {S.ps} (PROPOSAL); joined to the CR2 table satDNA_E_composition_by_locus.tsv of stage run_family (E_state, n_E_instances, E_family_composition, run bp are its columns)',
            'raw counts (n_candidates, candidate_union_bp), densities (per analysed bp, per kb analysed) and overlap relationships (overlap_bp_with_other_tracks = bp of this track union also in the union of each other track) are separate columns; tracks are never added.',
            'denominator = analysed_bp (the scanned sequence of the locus without assembly gaps: the observable DNA), never the locus length; analysed_share_of_run tells how much of the run was scanned.',
            f"end-proximal = midpoint in the first or last {float(p['end_fractions'][0]):g} of the chromosome (PROPOSAL); distance_to_validated_telomere_boundary_bp only where a validated boundary is on record; nearest_end_status names unplaced scaffolds and unknown (gap) ends.",
            'slipped-strand tracks: ' + NB.SLIPPED_SCALE_NOTE,
            f'status: SUPPORTED_PROVISIONAL only where the track passes its fixture control cells; a track whose cells fail ("{NB.FAILS_TEXT}") or were not run has UNRESOLVED rows (counts and densities stay). n_candidates counts rows of the candidate tables: one motif reached through views with different coordinates can count more than once (the union bp cannot). ' + NB.COLLAPSE_NOTE]
    LC.wr(os.path.join(OUT, 'satDNA_nonB_composition_by_locus.tsv'), LOC_COLS, LOC, head + notes)
    LC.wr(os.path.join(OUT, 'satDNA_nonB_composition_by_family.tsv'), FAM_COLS, FAM, head + ['family rows are computed from the candidates and scanned intervals of the family (never by adding locus rows): equal-locus statistics and the abundance-weighted density are both given.'] + notes)
    print(f'-> {OUT}/satDNA_nonB_composition_by_locus.tsv ({len(LOC)} rows), satDNA_nonB_composition_by_family.tsv ({len(FAM)} rows); {time.time() - t0:.1f} s', flush=True)


if __name__ == '__main__':
    main()
