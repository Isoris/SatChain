"""n_series.inventory.chains: ordered continuous chains (product E_chains) and directed links between consecutive copies (product E_chain_links).
Policy: chain = E copies of one compound block within one junction-defined module (module_in_block), ordered by start0 on the + strand;
never across a module junction or a block end; non-E short interruptions between copies do not break a chain and are counted; gap_bp = next.start0 - prev.end.
Sets copy['chain_id'] and copy['chain_pos'] in place."""
import bisect, collections

CHAIN_COLUMNS = ['chain_id', 'haplotype', 'run_id', 'module_in_block', 'chrom', 'start0', 'end', 'n_copies', 'n_entries', 'strands', 'tokens_genome_order', 'gaps_bp']
LINK_COLUMNS = ['chain_id', 'haplotype', 'from_copy', 'to_copy', 'from_entry', 'to_entry', 'genome_order', 'gap_bp', 'overlap', 'intervening_nonE_interruptions', 'same_strand', 'strand_pair']


def build_chains(genome, copies, interruptions):
    ints_by_block = collections.defaultdict(list)
    for r in interruptions:
        ints_by_block[(r['motif'], r['block'])].append((int(r['start0']), int(r['end'])))
    for v in ints_by_block.values():
        v.sort()
    per = collections.defaultdict(list)
    for c in copies:
        per[(c['host_motif'], c['block'], c['module_in_block'])].append(c)
    chains, links = [], []
    for (motif, block, mod), cs in per.items():
        cs.sort(key=lambda c: (c['start0'], c['end']))
        iv = ints_by_block[(motif, block)]; ecoord = {(c['start0'], c['end']) for c in cs}
        chid = f'{genome}_{motif}:{block}.M{mod}'
        for j, c in enumerate(cs):
            c['chain_id'] = chid; c['chain_pos'] = j + 1
        for x, y in zip(cs, cs[1:]):
            lo = bisect.bisect_left(iv, (x['end'], -1)); hi = bisect.bisect_left(iv, (y['start0'], -1))
            links.append(dict(chain_id=chid, haplotype=genome, from_copy=x['copy_id'], to_copy=y['copy_id'], from_entry=x['entry_id'], to_entry=y['entry_id'],
                              genome_order='5to3_plus', gap_bp=y['start0'] - x['end'], overlap=y['start0'] < x['end'],
                              intervening_nonE_interruptions=sum(1 for t in iv[lo:hi] if t not in ecoord), same_strand=x['strand'] == y['strand'], strand_pair=f"{x['strand']}{y['strand']}"))
        strands = collections.Counter(c['strand'] for c in cs)
        chains.append(dict(chain_id=chid, haplotype=genome, run_id=f'{genome}_{motif}:{block}', module_in_block=mod, chrom=cs[0]['chrom'], start0=cs[0]['start0'], end=cs[-1]['end'],
                           n_copies=len(cs), n_entries=len({c['entry_id'] for c in cs}), strands=';'.join(f'{k}:{v}' for k, v in sorted(strands.items())),
                           tokens_genome_order=' '.join(c['entry_id'].split('_')[-1] for c in cs), gaps_bp=','.join(str(y['start0'] - x['end']) for x, y in zip(cs, cs[1:]))))
    return chains, links
