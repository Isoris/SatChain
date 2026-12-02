#!/usr/bin/env python3
"""xsp_annotate.py (SatChain v5.0; NEW 2026-12-02, lane L23): the cross-species states joined to the tables of the merge, in NEW tables of
the cross-species layer. The merge is not rewritten (its cross-species columns say NOT_RUN: it belongs to the annotation core).
  locus_table_cross_species.tsv            one row per locus x local family (column families of merge/locus_table.tsv): state and id
  architecture_x_family_cross_species.tsv  merge/architecture_x_family.tsv with the state and the provisional id of the local family
A family without a row in family_states.tsv is NOT_CLASSIFIED, never blank. Streams the locus table.
usage: xsp_annotate.py --merge <run>/merge --lib <run>/xsp/library --out <run>/xsp/annotation"""
import argparse, csv, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import layer_states as LS
csv.field_size_limit(1 << 30)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); ap.add_argument('--merge', required=True); ap.add_argument('--lib', required=True); ap.add_argument('--out', required=True); a = ap.parse_args(argv)
    ps = os.path.join(a.lib, 'family_states.tsv'); pl = os.path.join(a.merge, 'locus_table.tsv'); pa = os.path.join(a.merge, 'architecture_x_family.tsv')
    for p in (ps, pl, pa):
        if not os.path.isfile(p): print(f'!! xsp_annotate: {p} is absent. Nothing was written.', file=sys.stderr); sys.exit(2)
    S = {(r['genome'], r['local_family']): r for r in LS.rd(ps)}; os.makedirs(a.out, exist_ok=True); n = 0
    def st(G, f):
        if not f: return 'NOT_APPLICABLE', ''
        r = S.get((G, f)); return (r['family_state'], r['global_id']) if r else ('NOT_CLASSIFIED', '')
    out = os.path.join(a.out, 'locus_table_cross_species.tsv')
    with open(pl, encoding='utf-8', newline='') as fi, open(out + '.tmp', 'w', encoding='utf-8', newline='\n') as fo:
        fo.write('\t'.join(['genome', 'locus_id', 'local_family', 'cross_species_state', 'global_id_provisional', 'id_status']) + '\n')
        for r in csv.DictReader((l for l in fi if not l.startswith('#')), delimiter='\t'):
            for f in (r['families'].split(';') if r['families'] else ['']):
                s, i = st(r['genome'], f); fo.write('\t'.join([r['genome'], r['locus_id'], f, s, i, 'PROVISIONAL' if i else '']) + '\n'); n += 1
    os.replace(out + '.tmp', out); rows = []
    for r in LS.rd(pa):
        s, i = st(r['genome'], r['local_family']); rows.append(dict(r, cross_species_state=s, global_id_provisional=i, id_status='PROVISIONAL' if i else ''))
    LS.wr(os.path.join(a.out, 'architecture_x_family_cross_species.tsv'), ['genome', 'architecture_class', 'local_family', 'loci', 'cross_species_state', 'global_id_provisional', 'id_status'], rows)
    print(f'{n} locus x family rows, {len(rows)} architecture x family rows -> {a.out}')


if __name__ == '__main__':
    main()
