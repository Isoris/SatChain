"""n_series.inventory.opportunities: host runs with E (product E_runs), loci (E_loci) and eligible host opportunities (eligible_opportunities_by_block / _by_motif).
Eligible slot = one short interruption of a compound block (where the scan can call an E copy); host_tract_bp_est = block length - short-interruption bp - module-junction bp
(point changes stay in the tract bp; the scan writes no per-tract coordinates). Inputs: <G>_compounds / _interruptions / _regions / _module_boundaries rows + copies."""
import collections
from .inv_io import check_row

MOTIF_COLUMNS = ['haplotype', 'host_motif', 'blocks', 'blocks_with_slots', 'blocks_with_E', 'blocks_masked', 'block_bp', 'host_tract_bp_est', 'eligible_slots', 'e_copies',
                 'e_copies_above_chance', 'slot_fill_E']


def build_runs(genome, copies, compounds):
    blk = {(r['motif'], r['block']): r for r in compounds}; per = collections.defaultdict(list)
    for c in copies:
        per[c['run_id']].append(c)
    out = []
    for rid, cs in per.items():
        motif, block = rid.split('_', 1)[1].split(':'); bk = blk[(motif, block)]
        out.append(dict(run_id=rid, haplotype=genome, host_motif=motif, block=block, chrom=bk['chrom'], start0=bk['start0'], end=bk['end'], length_bp=bk['length_bp'],
                        tracts=bk['tracts'], modules=bk['modules'], module_boundaries=bk['module_boundaries'], block_class=bk['class'], compound_type=bk['compound_type'],
                        locus_id=cs[0]['locus_id'], e_copies=len(cs), e_copies_above_chance=sum(1 for c in cs if c['entry_state'] == 'element'),
                        entries=len({c['entry_id'] for c in cs}), SAT_runs=';'.join(sorted({c['SAT_run'] for c in cs if c['SAT_run']})),
                        SAT_arrays_step03=';'.join(sorted({a for c in cs for a in c['parent_arrays_step03'].split(';') if a}))))
    return out


def build_loci(genome, copies, regions, definition='scan region = seed tracts merged within 2 kb, padded 500 bp (e_compound_scan step 0)'):
    rby = {(r['motif'], r['region']): r for r in regions}; per = collections.defaultdict(list)
    for c in copies:
        if c['locus_id']:
            per[c['locus_id']].append(c)
    out = []
    for lid, cs in per.items():
        motif, reg = lid.split('_', 1)[1].rsplit('_R', 1); rr = rby[(motif, reg)]
        out.append(dict(locus_id=lid, haplotype=genome, host_motif=motif, chrom=rr['chrom'], start0=rr['start0'], end=rr['end'], e_copies=len(cs),
                        runs=len({c['run_id'] for c in cs}), entries=len({c['entry_id'] for c in cs}), definition=definition))
    return out


def build_opportunities(genome, copies, compounds, interruptions, module_boundaries, mask):
    ecount = collections.Counter(c['run_id'] for c in copies); eabove = collections.Counter(c['run_id'] for c in copies if c['entry_state'] == 'element')
    ibp = collections.Counter(); jbp = collections.Counter()
    for r in interruptions:
        ibp[(r['motif'], r['block'])] += int(r['end']) - int(r['start0'])
    for r in module_boundaries:
        jbp[(r['motif'], r['block'])] += int(r['length_bp'])
    rows = []; agg = collections.defaultdict(collections.Counter)
    for r in compounds:
        k = (r['motif'], r['block']); rid = f"{genome}_{r['motif']}:{r['block']}"
        slots = int(r['short_interruptions']); tract_bp = int(r['length_bp']) - ibp[k] - jbp[k]
        masked = any(x <= int(r['start0']) < y for x, y in mask.get(r['chrom'], ()))
        rows.append(dict(run_id=rid, haplotype=genome, host_motif=r['motif'], chrom=r['chrom'], start0=r['start0'], end=r['end'], length_bp=r['length_bp'], tracts=r['tracts'],
                         host_tract_bp_est=tract_bp, point_changes=r['point_changes'], eligible_slots_short_interruptions=slots, module_boundaries=r['module_boundaries'],
                         module_boundary_bp=jbp[k], e_copies=ecount[rid], e_copies_above_chance=eabove[rid], block_class=r['class'],
                         eligibility='masked_interval' if masked else ('eligible' if slots > 0 else 'no_slot (plain tract)')))
        a = agg[r['motif']]
        a['blocks'] += 1; a['blocks_with_slots'] += slots > 0; a['eligible_slots'] += slots; a['host_tract_bp_est'] += tract_bp; a['block_bp'] += int(r['length_bp'])
        a['e_copies'] += ecount[rid]; a['e_copies_above_chance'] += eabove[rid]; a['blocks_with_E'] += ecount[rid] > 0; a['blocks_masked'] += masked
    by_motif = [dict(haplotype=genome, host_motif=m, **a, slot_fill_E=round(a['e_copies'] / a['eligible_slots'], 4) if a['eligible_slots'] else '') for m, a in sorted(agg.items())]
    tot = sum(a['eligible_slots'] for a in agg.values()); n = len(copies)
    nint = len({(r['motif'], r['block'], r['start0'], r['end']) for r in interruptions} & {(c['host_motif'], c['block'], str(c['start0']), str(c['end'])) for c in copies})
    checks = [check_row('slots_reconcile_interruptions', genome, len(interruptions), abs(tot - len(interruptions)),
                        f'sum short_interruptions of compounds = {tot}; rows of interruptions = {len(interruptions)}'),
              check_row('E_copies_subset_of_slots', genome, n, n - nint, 'every E copy is one short interruption (eligible slot)')]
    return rows, by_motif, checks
