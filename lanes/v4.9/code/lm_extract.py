"""lm_extract.py (2026-11-21, preproduction audit G2): one streaming pass over the v4.8 and v4.9 step-03 tables of record (existing arrays,
out/fClaHyb_<G>_satellites/; only read) that (1) writes the v4.8 and v4.9 subsets of the 48 validation arrays, as pilot_regression.py's
v48_subset / v49_subset (02 table, 03_monomer_copies, 03_array_consensus, and for v4.9 03_unit_reduction + 03_architecture rows), into
pilot_evidence_2026-11-20/validation50/v48_subset/<G>/ and v49_subset/<G>/, and (2) adds to CONTAINMENT_AUDIT.tsv the v4.9 confidently
tiled share of each suppressed seed's detector stretch (tiles >= 80 % identity; column v49_confident_fraction_of_stretch; also the new03
tables for _NEW arrays). usage: lm_extract.py (no arguments)"""
import csv, collections, os
import numpy as np
V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'; V8 = 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15'
VAL = f'{V9}/pilot_evidence_2026-11-20/validation50'; LM = f'{V9}/run/preproduction_audit_2026-11-21/large_monomers'; TAB = chr(9); NL = chr(10)
csv.field_size_limit(10 ** 9)


def subset(src, dst, ids, files):
    os.makedirs(dst, exist_ok=True)
    for f in files:
        p = f'{src}/{f}'
        if not os.path.exists(p): continue
        with open(p, newline='') as fi, open(f'{dst}/{f}', 'w', newline='') as fo:
            h = fi.readline(); fo.write(h); ia = h.rstrip('\r\n').split(TAB).index('array_id')
            for l in fi:
                if l.split(TAB, ia + 1)[ia] in ids: fo.write(l)
        print('  wrote', f'{dst}/{f}', flush=True)


def main():
    aud = list(csv.DictReader(open(f'{LM}/CONTAINMENT_AUDIT.tsv'), delimiter=TAB)); cols = list(aud[0].keys())
    want = collections.defaultdict(list)                     # (genome, array) -> [(row index, chrom, s, e)]
    for i, r in enumerate(aud):
        if r['outcome'] == 'suppressed_by_containment':
            c, se = r['stretch'].split(':'); s, e = map(int, se.split('-')); want[(r['genome'], r['array_id'])].append((i, s, e))
    tiles = collections.defaultdict(list)
    for G in ('Gar', 'Mac'):
        ids = {l.split(TAB)[0] for l in open(f'{VAL}/inputs/02_arrays_{G}.tsv').readlines()[1:]}
        print(G, len(ids), 'validation arrays', flush=True)
        for tag, root, files in (('v48', V8, ['02_satellite_arrays.tsv', '03_array_consensus.tsv', '03_monomer_copies.tsv']),
                                 ('v49', V9, ['02_satellite_arrays.tsv', '03_array_consensus.tsv', '03_unit_reduction.tsv', '03_architecture.tsv', '03_monomer_copies.tsv'])):
            subset(f'{root}/out/fClaHyb_{G}_satellites', f'{VAL}/{tag}_subset/{G}', ids, files)
        # v4.9 tiles over the suppressed stretches (sat + new tables)
        for d in (f'{V9}/out/fClaHyb_{G}_satellites', f'{V9}/new03_{G}'):
            with open(f'{d}/03_monomer_copies.tsv', newline='') as fh:
                h = fh.readline().rstrip('\r\n').split(TAB); ix = {k: i for i, k in enumerate(h)}; ia = ix['array_id']
                for l in fh:
                    f = l.split(TAB, ia + 1); k = (G, f[ia])
                    if k not in want: continue
                    f = l.rstrip('\r\n').split(TAB)
                    try: idt = float(f[ix['best_alignment_identity']])
                    except ValueError: idt = 0.0
                    if idt >= 80: tiles[k].append((int(f[ix['genomic_start_0based']]), int(f[ix['genomic_end']])))
            print('  tiles read', d, flush=True)
    for k, ws in want.items():
        tv = tiles.get(k, [])
        for i, s, e in ws:
            m = np.zeros(e - s, bool)
            for a, b in tv:
                a, b = max(a, s), min(b, e)
                if b > a: m[a - s:b - s] = True
            aud[i]['v49_confident_fraction_of_stretch'] = round(float(m.mean()), 3)
    if 'v49_confident_fraction_of_stretch' not in cols: cols.insert(cols.index('audit_class'), 'v49_confident_fraction_of_stretch')
    with open(f'{LM}/CONTAINMENT_AUDIT.tsv', 'w', newline='') as fh:
        fh.write(TAB.join(cols) + NL)
        for r in aud: fh.write(TAB.join(str(r.get(c, '')) for c in cols) + NL)


if __name__ == '__main__':
    main()
