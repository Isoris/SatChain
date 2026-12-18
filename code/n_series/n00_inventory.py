"""n00_inventory.py (stage n00_inventory; 2026-12-17, port of WL139 WL01 build_inventory.py): the canonical E-element inventory every N line reads.
Thin CLI over n_series.inventory (one module per product). READS the E path of a run root (compound scan, E library, period table) and the
genome FASTA; WRITES eleven tables under <out>/n_series/n00_inventory (or --out-dir). The run root is never written when --out differs.
  E_copies.tsv.gz  E_entries.tsv  E_variants.tsv  E_runs.tsv  E_loci.tsv  E_chains.tsv  E_chain_links.tsv.gz
  eligible_opportunities_by_block.tsv.gz  eligible_opportunities_by_motif.tsv  STATE_COUNTS.tsv  CHECKS.tsv
Exit 1 when a check FAILS (the stage is a gate for the N lines). Byte-reproducible: gzip mtime 0; run with PYTHONHASHSEED=0 (the driver sets it).
usage: python -B -P -X utf8 code/n_series/n00_inventory.py --run <run root> [--out <root>] --genomes Gar Mac --fasta Gar=<fa> Mac=<fa>
           [--mask <bed>] [--expected-total N] [--out-dir <folder>]"""
import argparse, os, sys, time
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from n_series.inventory.inv_io import write_tsv, read_mask_bed
from n_series.inventory import copies as C, entries as E, chains as CH, opportunities as O, checks as K

SUB = 'n_series/n00_inventory'


def build(run, genomes, fasta, mask_bed, out_dir, expected_total=None, log=print):
    cmp_dir, lib_dir, mod_dir = f'{run}/epath/compounds', f'{run}/epath/library', f'{run}/epath/modules'
    mask = read_mask_bed(mask_bed); lib_ids = C.library_ids(f'{lib_dir}/E_library.tsv')
    allc, ent, var, runs, loci, chains, links, oppb, oppm, checks = [], [], [], [], [], [], [], [], [], []
    for G in genomes:
        t = C.load_genome_tables(cmp_dir, G)
        par, parn = C.parent_arrays(f'{lib_dir}/E_copy_parent_copies.tsv', G)
        pt, dup = C.period_table(f'{mod_dir}/E_PERIOD_TABLE_2026-11-23.tsv.gz', G)
        cp, ck = C.build_copies(G, t, fasta[G], lib_ids, par, parn, pt, mask); checks += ck
        log(G, len(cp), 'copies; period-table duplicate keys', dup)
        ent += E.build_entries(G, t['elements'], cp, lib_ids); checks += E.entry_checks(G, t['elements'], cp)
        ch, lk = CH.build_chains(G, cp, t['interruptions']); chains += ch; links += lk
        runs += O.build_runs(G, cp, t['compounds']); loci += O.build_loci(G, cp, t['regions'])
        ob, om, ok = O.build_opportunities(G, cp, t['compounds'], t['interruptions'], t['module_boundaries'], mask); oppb += ob; oppm += om; checks += ok
        allc += cp; var += C.variants(cp)
    checks += K.global_checks(allc, chains, links, expected_total)
    o = out_dir
    write_tsv(f'{o}/E_copies.tsv.gz', allc, C.COPY_COLUMNS, gz=True)
    write_tsv(f'{o}/E_entries.tsv', ent, list(ent[0].keys()))
    write_tsv(f'{o}/E_variants.tsv', var, C.VARIANT_COLUMNS)
    write_tsv(f'{o}/E_runs.tsv', runs, list(runs[0].keys()))
    write_tsv(f'{o}/E_loci.tsv', loci, list(loci[0].keys()))
    write_tsv(f'{o}/E_chains.tsv', chains, CH.CHAIN_COLUMNS)
    write_tsv(f'{o}/E_chain_links.tsv.gz', links, CH.LINK_COLUMNS, gz=True)
    write_tsv(f'{o}/eligible_opportunities_by_block.tsv.gz', oppb, list(oppb[0].keys()), gz=True)
    write_tsv(f'{o}/eligible_opportunities_by_motif.tsv', oppm, O.MOTIF_COLUMNS)
    write_tsv(f'{o}/STATE_COUNTS.tsv', K.state_counts(allc), ['haplotype', 'field', 'state', 'copies'])
    write_tsv(f'{o}/CHECKS.tsv', checks, K.CHECK_COLUMNS)
    return checks


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--run', required=True); ap.add_argument('--out', default=''); ap.add_argument('--out-dir', default='')
    ap.add_argument('--genomes', nargs='+', required=True); ap.add_argument('--fasta', nargs='+', required=True, help='G=<fasta with .fai>, one per genome')
    ap.add_argument('--mask', default='', help='BED of masked / excluded intervals (a copy inside one is not callable)')
    ap.add_argument('--expected-total', type=int, default=None, help='the copy count of record, when one is known (adds the check count_total_<N>)')
    a = ap.parse_args(argv)
    t0 = time.time(); log = lambda *x: print(f'[{time.time() - t0:7.1f}s]', *x, flush=True)
    run = a.run.replace('\\', '/').rstrip('/'); out_dir = (a.out_dir or f"{(a.out or run).rstrip('/')}/{SUB}").replace('\\', '/')
    fasta = dict(x.split('=', 1) for x in a.fasta); miss = [g for g in a.genomes if g not in fasta]
    if miss: sys.exit(f'!! --fasta lacks {miss}')
    checks = build(run, a.genomes, fasta, a.mask, out_dir, a.expected_total, log)
    for c in checks: print(c['check'], c['genome'], c['n_tested'], c['n_fail'], c['result'])
    nf = sum(c['result'] == 'FAIL' for c in checks); log('done; FAIL rows:', nf, '->', out_dir)
    return 1 if nf else 0


if __name__ == '__main__':
    sys.exit(main())
