#!/usr/bin/env python3
"""combined_library.py (SatChain v5.0; NEW 2026-12-02, lane L23): ONE table and ONE FASTA with every unit of every genome (families,
subfamilies, letters of the per-genome definitions), under their LOCAL names, with provenance. Part of the annotation core.

Author, 2 Dec 2026: "A combined library preserving all sequences, local identifiers and provenance must be possible without assigning
shared cross-species family IDs." So: nothing is merged (two genomes with the same sequence keep two records), nothing is renamed, nothing
is filtered, and there is NO column of shared ids. The cross-species layer (xsp_library.py) is downstream and is not read.

Input   <xsp>/genomes/<G>/units.tsv and units_without_sequence.tsv (stage xsp_export: canonical form of every unit)
Output  <out>/COMBINED_LIBRARY.tsv    one row per unit; sequence_state = present | NO_SEQUENCE_IN_DEFINITIONS (the row is kept, the
                                      sequence columns are empty)
        <out>/COMBINED_LIBRARY.fa     one record per unit with a sequence: >genome:level:local_id, the sequence AS THE DEFINITIONS WROTE IT
        <out>/COMBINED_LIBRARY_canonical.fa   the same records in the strand- and rotation-free form used for comparisons
        <out>/COMBINED_MANIFEST.tsv   per genome and level: units in, units out, bp in, bp out, md5 of the input; and the totals
STOPS (exit 2, nothing written) when an input is absent, a record id occurs twice, a sequence does not give its md5, the form as defined
does not give back the canonical one, or the counts / bp of the output are not the sums of the inputs.
usage: combined_library.py --genomes-dir <xsp>/genomes --out <dir> --genomes G [G ...]"""
import argparse, collections, csv, hashlib, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import layer_states as LS
import xsp_library as X
COLS = ['record_id', 'genome', 'species', 'level', 'local_id', 'parent', 'local_family', 'local_subfamily', 'local_letter', 'sequence_type', 'length_bp', 'confident_bp', 'n_arrays', 'representative', 'motif', 'sequence_state',
        'canon_strand', 'canon_rotation_bp', 'rotation_convention', 'sequence_md5_canonical', 'sequence_md5_as_defined', 'sequence_as_defined', 'sequence_canonical', 'source_stage', 'source_table', 'source_table_md5']
MCOLS = ['genome', 'level', 'units_in', 'units_out', 'units_without_sequence', 'bp_in', 'bp_out', 'fasta_records', 'source_table', 'source_table_md5', 'equal']
CONV = 'canonical = as defined, strand canon_strand, rotated left by canon_rotation_bp (smallest rotation over both strands)'


def die(m): print('!! combined_library: ' + m + ' Nothing was written.', file=sys.stderr); sys.exit(2)
def md5(b): return hashlib.md5(b).hexdigest()


def build(genomes_dir, genomes):
    rows = []; man = []; seen = set()
    for G in genomes:
        p = os.path.join(genomes_dir, G, 'units.tsv'); q = os.path.join(genomes_dir, G, 'units_without_sequence.tsv')
        if not os.path.isfile(p): die(f'{p} is absent (stage xsp_export of {G}).')
        U = LS.rd(p); N = LS.rd(q); m = md5(open(p, 'rb').read()); inn = collections.Counter(); bpi = collections.Counter(); mine = []
        if not U and not N: die(f'{p} holds no unit.')
        for r in U:
            inn[r['level']] += 1; bpi[r['level']] += int(r['length_bp']); c = r['sequence']; o = X.unit_original(r)
            if r['genome'] != G: die(f'{p}: a row of genome {r["genome"]}.')
            if md5(c.encode()) != r['sequence_md5'] or len(c) != int(r['length_bp']): die(f'{G} {r["local_id"]}: the sequence of units.tsv does not give its md5 or its length.')
            if X.canon(o) != c: die(f'{G} {r["local_id"]}: the sequence as defined does not give back the canonical form.')
            lv = r['level']; mine.append(dict(r, record_id=f'{G}:{lv}:{r["local_id"]}', local_family=r['family'], local_subfamily=r['local_id'] if lv == 'subfamily' else r['parent'] if lv == 'letter' else '',
                        local_letter=r['local_id'] if lv == 'letter' else '', sequence_state='present', rotation_convention=CONV, sequence_md5_canonical=r['sequence_md5'], sequence_md5_as_defined=md5(o.encode()), sequence_as_defined=o,
                        sequence_canonical=c, source_stage='xsp_export', source_table=p.replace('\\', '/'), source_table_md5=m))
        for r in N:
            inn[r['level']] += 1
            mine.append(dict(record_id=f'{G}:{r["level"]}:{r["local_id"]}', genome=G, level=r['level'], local_id=r['local_id'], local_family=r['local_id'] if r['level'] == 'family' else '', sequence_state='NO_SEQUENCE_IN_DEFINITIONS', source_stage='xsp_export',
                             source_table=q.replace('\\', '/'), source_table_md5=md5(open(q, 'rb').read())))
        for r in mine:
            if r['record_id'] in seen: die(f'{r["record_id"]} occurs twice: local names must be unique inside a genome and level.')
            seen.add(r['record_id'])
        out = collections.Counter(r['level'] for r in mine); bpo = collections.Counter()
        for r in mine: bpo[r['level']] += len(r.get('sequence_as_defined', ''))
        for lv in X.LEVELS:
            ns = sum(1 for r in mine if r['level'] == lv and r['sequence_state'] != 'present')
            man.append(dict(genome=G, level=lv, units_in=inn[lv], units_out=out[lv], units_without_sequence=ns, bp_in=bpi[lv], bp_out=bpo[lv], fasta_records=out[lv] - ns, source_table=p.replace('\\', '/'), source_table_md5=m,
                            equal='yes' if inn[lv] == out[lv] and bpi[lv] == bpo[lv] else 'no'))
        if set(inn) - set(X.LEVELS): die(f'{G}: unknown level(s) {sorted(set(inn) - set(X.LEVELS))}.')
        rows += mine
    bad = [f'{r["genome"]} {r["level"]}' for r in man if r['equal'] != 'yes']
    if bad: die(f'units or bp of the output are not those of the input: {bad}.')
    man.append(dict(genome='ALL', level='ALL', equal='yes' if sum(r['units_in'] for r in man) == len(rows) else 'no', **{k: sum(r[k] for r in man) for k in ('units_in', 'units_out', 'units_without_sequence', 'bp_in', 'bp_out', 'fasta_records')}))
    if man[-1]['equal'] != 'yes': die('the total of the output is not the sum of the inputs.')
    return rows, man


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); ap.add_argument('--genomes-dir', required=True); ap.add_argument('--out', required=True); ap.add_argument('--genomes', nargs='+', required=True); a = ap.parse_args(argv)
    rows, man = build(a.genomes_dir, a.genomes); os.makedirs(a.out, exist_ok=True)
    LS.wr(os.path.join(a.out, 'COMBINED_LIBRARY.tsv'), COLS, rows)
    for f, k in (('COMBINED_LIBRARY.fa', 'sequence_as_defined'), ('COMBINED_LIBRARY_canonical.fa', 'sequence_canonical')):
        with open(os.path.join(a.out, f + '.tmp'), 'w', encoding='utf-8', newline='\n') as fh:
            for r in rows:
                if r['sequence_state'] == 'present': fh.write(f'>{r["record_id"]}\n{r[k]}\n')
        os.replace(os.path.join(a.out, f + '.tmp'), os.path.join(a.out, f))
    LS.wr(os.path.join(a.out, 'COMBINED_MANIFEST.tsv'), MCOLS, man); t = man[-1]
    print(f'combined library: {t["units_out"]} units of {len(a.genomes)} genomes ({t["units_without_sequence"]} without a sequence, kept), {t["bp_out"]} bp, {t["fasta_records"]} FASTA records; no shared id -> {a.out}')


if __name__ == '__main__':
    main()
