"""n_series.inventory.copies: one row per E copy (product E_copies). Inputs are the SatChain E-path compound-scan tables (e_compound_scan.py), the E library
v1.1.0 (e_library.py), the per-copy host table E_PERIOD_TABLE (epm_build.py) and the haplotype FASTA. No paths inside the functions.
SatChain functions used: satutils.io.Fasta (raw=True keeps the case, for the soft-mask count) and satutils.seq.rc, through .inv_io. The copy rule
(short interruption between two host tracts, reading = rc when flank_strand '-') is that of e_compound_scan.py (lines 709-715 at v5.0.2)
and is checked here by re-extraction, not re-implemented. The parent-copy table and the period table are optional inputs: a path that
does not exist gives empty joins and an INFO row in the checks (test trees), never a silent PASS."""
import bisect, collections, hashlib, os
import edlib
from .inv_io import read_tsv, rc, Fasta, check_row

COPY_COLUMNS = ['copy_id', 'copy_uid', 'haplotype', 'chrom', 'start0', 'end', 'length_bp', 'strand', 'sequence_reading', 'sequence_genome_plus', 'extraction_equal',
                'orientation_check', 'boundary_status', 'host_motif', 'host_left_flank_reading', 'host_phase', 'entry_id', 'library_id', 'entry_state', 'variant_id',
                'reference_sequence', 'identity_to_reference_pct', 'edit_distance_to_reference', 'divergence_pct_element_columns', 'variants_vs_reference', 'member_cluster',
                'run_id', 'block', 'module_in_block', 'chain_id', 'chain_pos', 'block_class', 'locus_id', 'SAT_run', 'SAT_array_by_run', 'direct_run_overlap',
                'host_repeat_class', 'host_period_bp', 'parent_arrays_step03', 'parent_monomer_copies', 'callability', 'n_N', 'softmasked_bases', 'period_table_joined']


def load_genome_tables(compounds_dir, genome):
    """the six compound-scan tables of one haplotype: <dir>/<G>_{elements,element_copies,interruptions,compounds,regions,module_boundaries}.tsv"""
    return {t: read_tsv(f'{compounds_dir}/{genome}_{t}.tsv') for t in ('elements', 'element_copies', 'interruptions', 'compounds', 'regions', 'module_boundaries')}


def library_ids(library_tsv):
    """(genome, scan_name) -> library_id for E_element rows of E_library.tsv"""
    return {(r['genome'], r['scan_name']): r['library_id'] for r in read_tsv(library_tsv) if r['entry_type'] == 'E_element'}


def parent_arrays(parent_copies_tsv, genome):
    """feature_id -> set of step-03 array ids, and feature_id -> number of overlapping monomer copies (E_copy_parent_copies.tsv)"""
    par = collections.defaultdict(set); n = collections.Counter()
    if not parent_copies_tsv or not os.path.exists(parent_copies_tsv): return par, n
    for r in read_tsv(parent_copies_tsv):
        if r['genome'] == genome:
            par[r['feature_id']].add(r['array_id']); n[r['feature_id']] += 1
    return par, n


def period_table(period_table_tsv, genome):
    """(entry, chrom, start, end) -> row of E_PERIOD_TABLE for one haplotype; also the number of duplicate keys"""
    pt = {}; dup = 0
    if not period_table_tsv or not os.path.exists(period_table_tsv): return None, 0
    for r in read_tsv(period_table_tsv):
        if r['species'] == genome:
            k = (r['E_family'], r['LG'], r['E_start'], r['E_end']); dup += k in pt; pt[k] = r
    return pt, dup


def region_index(regions):
    ix = collections.defaultdict(list)
    for r in regions:
        ix[(r['motif'], r['chrom'])].append((int(r['start0']), int(r['end']), r['region']))
    for v in ix.values():
        v.sort()
    return ix


def host_phase(fa, chrom, start0, end, strand, motif):
    """rotation index k of the motif whose p bases lie immediately 5' of the copy in the motif reading ('' when the flank is not a rotation)."""
    p = len(motif)
    left = rc(fa.get(chrom, end, end + p).upper()) if strand == '-' else fa.get(chrom, start0 - p, start0).upper()
    rots = [(motif * 2)[k:k + p] for k in range(p)]
    return left, (rots.index(left) if left in rots else '')


def build_copies(genome, tables, fasta_path, lib_ids, parents, parent_n, ptab, mask):
    """-> (copies, checks). tables = load_genome_tables(); parents / parent_n = parent_arrays(); ptab = period_table()[0]; mask = .io.read_mask_bed(). ptab None = the period table is absent."""
    fa = Fasta(fasta_path); has_pt = ptab is not None; ptab = ptab or {}
    eby = {r['element']: r for r in tables['elements']}
    blk = {(r['motif'], r['block']): r for r in tables['compounds']}
    intk = {(r['motif'], r['block'], r['start0'], r['end']): r for r in tables['interruptions']}
    regix = region_index(tables['regions'])
    out = []; seen = set(); c = collections.Counter()
    for r in tables['element_copies']:
        ch, a, b, st = r['chrom'], int(r['start0']), int(r['end']), r['flank_strand']
        cid = f"{r['element']}|{ch}:{a}-{b}"
        c['dup'] += cid in seen; seen.add(cid)
        inb = 0 <= a < b <= fa.length(ch); c['oob'] += not inb
        raw = fa.get(ch, a, b, raw=True) if inb else ''
        up = raw.upper(); reading = rc(up) if st == '-' else up
        tab = r['sequence_motif_reading'].upper(); eq = reading == tab; c['mism'] += not eq
        alt = (up if st == '-' else rc(up)) == tab
        orient = 'consistent' if eq else ('opposite_orientation' if alt else 'no_match'); c['orient'] += orient != 'consistent'
        motif = r['motif']; left, phase = host_phase(fa, ch, a, b, st, motif)
        e = eby.get(r['element']); c['ele'] += e is not None
        ref = e['reference_sequence'].upper() if e else ''
        ed = edlib.align(tab, ref, mode='NW')['editDistance'] if ref else None
        ident = round(100 * (1 - ed / max(len(tab), len(ref))), 2) if ref else ''
        bk = blk.get((motif, r['block'])); c['blk'] += bk is not None
        ik = intk.get((motif, r['block'], r['start0'], r['end'])); c['int'] += ik is not None
        rl = regix.get((motif, ch), []); i = bisect.bisect_right(rl, (a, 10 ** 12, '')) - 1
        region = rl[i][2] if i >= 0 and rl[i][0] <= a and b <= rl[i][1] else ''; c['reg'] += region != ''
        q = ptab.get((r['element'], ch, r['start0'], r['end'])); c['pt'] += q is not None
        pa = sorted(parents.get(cid, ())); c['par'] += bool(pa)
        masked = any(x <= a < y or x < b <= y for x, y in mask.get(ch, ()))
        nN = up.count('N'); soft = sum(x.islower() for x in raw)
        out.append(dict(copy_id=cid, copy_uid=hashlib.sha1(f'{genome}|{cid}'.encode()).hexdigest()[:16], haplotype=genome, chrom=ch, start0=a, end=b, length_bp=b - a,
                        strand=st, sequence_reading=tab, sequence_genome_plus=up, extraction_equal=eq, orientation_check=orient,
                        boundary_status='between_host_tracts_mixed_orientation' if st == 'mixed' else 'between_host_tracts', host_motif=motif,
                        host_left_flank_reading=left, host_phase=phase, entry_id=r['element'], library_id=lib_ids.get((genome, r['element']), ''),
                        entry_state=e['status'] if e else 'MISSING_ENTRY', variant_id=f"{r['element']}.v{hashlib.sha1(tab.encode()).hexdigest()[:8]}",
                        reference_sequence=ref, identity_to_reference_pct=ident, edit_distance_to_reference=ed, divergence_pct_element_columns=r['divergence_pct'],
                        variants_vs_reference=r[[k for k in r if k.startswith('variants_position')][0]], member_cluster=r['cluster'],
                        run_id=f'{genome}_{motif}:{r["block"]}', block=r['block'], module_in_block=ik['module_in_block'] if ik else '',
                        block_class=bk['class'] if bk else '', locus_id=f'{genome}_{motif}_R{region}' if region != '' else '',
                        SAT_run=q['SAT_run'] if q else '', SAT_array_by_run=q['SAT_array'] if q else '', direct_run_overlap=q['direct_run_overlap'] if q else '',
                        host_repeat_class=q['host_repeat_class'] if q else '', host_period_bp=q['host_period_bp'] if q else '',
                        parent_arrays_step03=';'.join(pa), parent_monomer_copies=parent_n.get(cid, 0),
                        callability='masked_interval' if masked else ('contains_N' if nN else 'callable'), n_N=nN, softmasked_bases=soft, period_table_joined=q is not None))
    n = len(out); G = genome
    checks = [check_row('copy_id_unique', G, n, c['dup'], 'copy_id = <entry>|<chrom>:<start0>-<end> (= feature_id of E_copy_parent_copies)'),
              check_row('coordinates_within_assembly', G, n, c['oob'], '0 <= start0 < end <= record length (.fai)'),
              check_row('sequence_reextraction_equal', G, n, c['mism'], 'FASTA slice (rc when flank_strand -) == sequence_motif_reading'),
              check_row('orientation_consistent', G, n, c['orient'], 'reading matches the stated flank_strand and not only the opposite orientation'),
              check_row('parent_join_block', G, n, n - c['blk'], '(motif, block) in <G>_compounds.tsv'),
              check_row('parent_join_entry', G, n, n - c['ele'], 'element in <G>_elements.tsv'),
              check_row('parent_join_interruption', G, n, n - c['int'], '(motif, block, start0, end) in <G>_interruptions.tsv'),
              check_row('parent_join_period_table', G, n, n - c['pt'], '(entry, chrom, start, end) in E_PERIOD_TABLE (host / SAT run layer)') if has_pt else
              check_row('parent_join_period_table', G, n, n, 'E_PERIOD_TABLE absent in this run root (stage e_modules not run): the host / SAT run columns are empty', info=True),
              check_row('parent_join_locus_region', G, n, n - c['reg'], 'copy inside a scan region of its motif'),
              check_row('parent_join_step03_array (informative)', G, n, n - c['par'],
                        f"{c['par']} of {n} copies overlap a step-03 monomer copy (library sources note states the same count); no parent = outside every array, not an error", info=True)]
    return out, checks


def variants(copies):
    """exact-sequence variant classes within entry (product E_variants)."""
    vc = {}
    for c in copies:
        v = vc.setdefault(c['variant_id'], dict(variant_id=c['variant_id'], haplotype=c['haplotype'], entry_id=c['entry_id'], sequence_reading=c['sequence_reading'], copies=0,
                                                identical_to_reference=c['sequence_reading'] == c['reference_sequence'], identity_to_reference_pct=c['identity_to_reference_pct']))
        v['copies'] += 1
    return list(vc.values())


VARIANT_COLUMNS = ['variant_id', 'haplotype', 'entry_id', 'sequence_reading', 'copies', 'identical_to_reference', 'identity_to_reference_pct']
