"""n_series.inventory.entries: one row per E entry (product E_entries) + per-entry count reconciliation checks. Inputs: <G>_elements.tsv rows and the copies of einv.copies."""
import collections
from .inv_io import check_row


def build_entries(genome, elements, copies, lib_ids, library_version='E 1.1.0'):
    by_e = collections.defaultdict(list)
    for c in copies:
        by_e[c['entry_id']].append(c)
    out = []
    for r in elements:
        k = r['element']; cs = by_e.get(k, []); ref = r['reference_sequence'].upper()
        out.append(dict(entry_id=k, haplotype=genome, library_version=library_version, library_id=lib_ids.get((genome, k), ''), host_motif=r['motif'],
                        reference_sequence=r['reference_sequence'], reference_bp=r['reference_bp'], entry_state=r['status'], copies_table=r['copies'], copies_rows=len(cs),
                        variants_exact=len({c['variant_id'] for c in cs}), runs=len({c['run_id'] for c in cs}), loci=len({c['locus_id'] for c in cs}),
                        chromosomes=len({c['chrom'] for c in cs}), copies_identical_sequence_to_reference=sum(1 for c in cs if c['sequence_reading'] == ref),
                        copies_divergence0_element_columns=sum(1 for c in cs if c['divergence_pct_element_columns'] in ('0.0', '0')),
                        copies_not_callable=sum(1 for c in cs if c['callability'] != 'callable'), note=r['note']))
    return out


def entry_checks(genome, elements, copies):
    cc = collections.Counter(c['entry_id'] for c in copies); eby = {r['element']: r for r in elements}
    bad = [k for k, r in eby.items() if int(r['copies']) != cc.get(k, 0)]; orphan = [k for k in cc if k not in eby]
    return [check_row('count_per_entry_equals_elements_tsv', genome, len(eby), len(bad), ('mismatch: ' + ','.join(bad[:10])) if bad else 'copies column == rows in element_copies for every entry'),
            check_row('copies_without_entry_row', genome, len(cc), len(orphan), ','.join(orphan[:10]))]
